#include "physical_models/BhCycle.h"
#include "support/LogOnceScope.h"
#include "constructive_models/MasMigration.h"
#include "support/FastJsonParse.h"
#include "physical_models/MagnetizingInductance.h"
#include "physical_models/WindingSkinEffectLosses.h"
#include "physical_models/WindingProximityEffectLosses.h"
#include "physical_models/WindingLossesDowellKernels.h"
#include "support/MasAccess.h"
#include "processors/MagneticSimulator.h"
#include "support/Utils.h"
#include "support/RideOverCoreRefusal.h"
#include "constructive_models/CorePiece.h"
#include "support/Logger.h"
#include "json.hpp"

#include <algorithm>
#include <cstring>
#include <string_view>
#include <tuple>
#include <set>
#include <atomic>
#include <math.h>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <cfloat>
#include <limits>
#include <numbers>
#include <streambuf>
#include <vector>
#include <sstream>
#include <cmrc/cmrc.hpp>
#include "support/Utils.h"
#include "support/Settings.h"
#include <typeinfo>
#include <random>
#include <algorithm>
#include <magic_enum.hpp>
#include <rapidfuzz/fuzz.hpp>
#include "support/Exceptions.h"
#include "support/NumberFormat.h"

CMRC_DECLARE(data);

#ifndef M_PI_2
#    define M_PI_2 (1.57079632679)
#endif

using json = nlohmann::json;

static bool _addInternalData = true;

// Helper function to strip trailing carriage return from strings (handles CRLF line endings)
static inline void strip_cr(std::string& s) {
    if (!s.empty() && s.back() == '\r') {
        s.pop_back();
    }
}

// Helper function to normalize micro sign encoding
// Windows-1252 encodes µ as single byte 0xB5, while UTF-8 uses 0xC2 0xB5
// This ensures consistent UTF-8 encoding across platforms
static inline void normalize_micro_sign(std::string& s) {
    std::string result;
    result.reserve(s.size() * 2); // Reserve extra space for potential expansions
    for (size_t i = 0; i < s.size(); ++i) {
        unsigned char c = static_cast<unsigned char>(s[i]);
        // Check for standalone 0xB5 (Windows-1252 micro sign) that's not already part of UTF-8 sequence
        if (c == 0xB5) {
            // Check if this is already a UTF-8 sequence (preceded by 0xC2)
            if (i == 0 || static_cast<unsigned char>(result.back()) != 0xC2) {
                // Convert to UTF-8: 0xC2 0xB5
                result.push_back(static_cast<char>(0xC2));
            }
        }
        result.push_back(s[i]);
    }
    s = std::move(result);
}

// Helper to iterate over NDJSON (newline-delimited JSON) data and call a
// callback for each parsed JSON object. Replaces an earlier O(n²) loop
// that did `database.erase(0, pos + 1)` per line — for a multi-MB file
// that meant O(N²) memmove cost dominating actual parsing.
//
// We now scan the buffer once with a sliding `start` index and parse each
// line directly from a `string_view` into the original buffer. The buffer
// is kept by const reference so callers don't pay an extra copy either.
template<typename Callback>
static void parse_ndjson(const std::string& database, Callback&& callback) {
    const size_t n = database.size();
    size_t start = 0;
    while (start < n) {
        size_t pos = database.find('\n', start);
        size_t end = (pos == std::string::npos) ? n : pos;
        size_t lineEnd = end;
#ifdef _WIN32
        if (lineEnd > start && database[lineEnd - 1] == '\r') {
            --lineEnd;
        }
#endif
        if (lineEnd > start) {
            // simdjson parses the line into the nlohmann::json tree json::parse builds (support/FastJsonParse.h).
            json jf = OpenMagnetics::parse_json_fast(database.data() + start, lineEnd - start);
            OpenMagnetics::compat::migrate_pre_1_0(jf);
            callback(jf);
        }
        if (pos == std::string::npos) break;
        start = pos + 1;
    }
}

// Helper function to load NDJSON from embedded resource or optional file
static std::string load_ndjson_data(const std::string& resourcePath, std::optional<std::string> fileToLoad = std::nullopt) {
    if (fileToLoad) {
        return fileToLoad.value();
    }
    auto fs = cmrc::data::get_filesystem();
    auto data = fs.open(resourcePath);
    return std::string(data.begin(), data.end());
}

namespace OpenMagnetics {

thread_local OpenMagnetics::Settings& settings = OpenMagnetics::Settings::GetInstance();
thread_local std::map<OpenMagnetics::MagneticFilters, std::map<std::string, double>> _scorings;

// ABT #113: freeze flag for the shared read-only catalogs (see the
// THREAD-SAFETY CONTRACT in Utils.h). Atomic so workers can read it without
// synchronization; only the orchestrating thread toggles it.
static std::atomic<bool> _databasesFrozen{false};

bool databases_frozen() {
    return _databasesFrozen.load(std::memory_order_acquire);
}

void set_databases_frozen(bool frozen) {
    _databasesFrozen.store(frozen, std::memory_order_release);
}

static void throw_if_databases_frozen(const char* operation) {
    if (databases_frozen()) {
        throw std::runtime_error(
            std::string("'") + operation +
            "' would mutate a shared catalog while databases are frozen (a parallel "
            "region is active). Call load_all_databases() BEFORE set_databases_frozen(true), "
            "and never lazy-load, reload, or clear catalogs from worker threads.");
    }
}

void load_all_databases() {
    throw_if_databases_frozen("load_all_databases");
    if (coreDatabase.empty()) {
        load_cores();
    }
    if (coreMaterialDatabase.empty()) {
        load_core_materials();
    }
    if (coreShapeDatabase.empty()) {
        load_core_shapes();
    }
    if (wireDatabase.empty()) {
        load_wires();
    }
    if (bobbinDatabase.empty()) {
        load_bobbins();
    }
    if (insulationMaterialDatabase.empty()) {
        load_insulation_materials();
    }
    if (wireMaterialDatabase.empty()) {
        load_wire_materials();
    }
}

void clear_scoring() {
    _scorings.clear();
    _inductanceFluxCache.clear();
}

void cache_inductance_flux(const std::string& magneticRef, size_t operatingPointIndex,
                           double inductance, const MAS::SignalDescriptor& magneticFluxDensity) {
    _inductanceFluxCache[magneticRef][operatingPointIndex] = {inductance, magneticFluxDensity};
}

std::optional<InductanceFluxCacheEntry> get_cached_inductance_flux(
    const std::string& magneticRef, size_t operatingPointIndex) {
    auto magIt = _inductanceFluxCache.find(magneticRef);
    if (magIt == _inductanceFluxCache.end()) return std::nullopt;
    auto opIt = magIt->second.find(operatingPointIndex);
    if (opIt == magIt->second.end()) return std::nullopt;
    return opIt->second;
}

void add_scoring(std::string name, MagneticFilters filter, double scoring) {
    // A NaN score is a filter saying "no meaningful score for this candidate"
    // (it always travels with valid=false, which already rejects the part).
    // It must NOT be recorded: normalize_scoring throws on NaN, so one
    // eliminated candidate would poison the scoring report for every VALID
    // candidate in the run ("scoring cannot be nan in normalize_scoring",
    // ABT #793) — and only on the first run of a session, because the
    // filter-level memo caches mask it afterwards, making the adviser's
    // verdict depend on call history.
    if (std::isnan(scoring)) {
        logEntry("add_scoring: skipping NaN score for '" + name + "'", "AdviserScoring", 2);
        return;
    }
    if (scoring != -1) {
        _scorings[filter][name] = scoring;
    }
}

std::optional<double> get_scoring(std::string name, MagneticFilters filter) {
    if (!_scorings.count(filter)) {
        return std::nullopt;
    }
    if (!_scorings[filter].count(name)) {
        return std::nullopt;
    }
    return _scorings[filter][name];
}
        
namespace {
// Capture sink behind read_log(). Registered lazily on the first read_log()
// call (opt-in), so library users that never read the log don't pay an
// unbounded in-memory buffer. Drained on every read: each caller sees only
// the entries logged since the previous read_log().
std::shared_ptr<StringSink> _readLogSink;
std::once_flag _readLogOnce;
}

std::string read_log() {
    std::call_once(_readLogOnce, [] {
        _readLogSink = std::make_shared<StringSink>();
        // read_log() hands back WARNING and above (logEntry verbosity 1 and 0): statements that
        // something about the design or its data was dropped, relaxed or substituted. Run summaries
        // (INFO, verbosity 2) and step/per-candidate traces (DEBUG, verbosity 3) stay out of it.
        // WARNING is below the logger's default ERROR level, so the sink gets its own WARNING
        // level: lowering the logger's level instead
        // (as this did until ABT #1643) sent WARNING entries to the console and every other sink
        // for the rest of the process, the first time anyone read the log.
        Logger::getInstance().addSink(_readLogSink, LogLevel::WARNING);
    });
    auto contents = _readLogSink->getContents();
    _readLogSink->clear();
    return contents;
}

namespace {

std::string format_material_data_value(MaterialDataAskedQuantity quantity, double value) {
    switch (quantity) {
        case MaterialDataAskedQuantity::FREQUENCY:
            return format_quantity(value, "Hz");
        case MaterialDataAskedQuantity::TEMPERATURE:
            return format_significant(value) + " C";
        case MaterialDataAskedQuantity::MAGNETIC_FLUX_DENSITY_AMPLITUDE:
            return format_quantity(value, "T");
    }
    throw std::logic_error("Unknown MaterialDataAskedQuantity " + std::to_string(static_cast<int>(quantity)));
}

// "asked at 6.4 MHz, above that range" for one value; "asked from 1.2 MHz to 6.4 MHz, above that range" for several.
std::string describe_material_data_asked(MaterialDataAskedQuantity quantity, double minimum, double maximum,
                                         const std::vector<std::string>& wheres) {
    const bool flux = quantity == MaterialDataAskedQuantity::MAGNETIC_FLUX_DENSITY_AMPLITUDE;
    std::string text;
    if (minimum == maximum) {
        text = std::string("asked at ") + (flux ? "a flux amplitude of " : "") + format_material_data_value(quantity, minimum);
    }
    else {
        text = std::string("asked ") + (flux ? "at flux amplitudes " : "") + "from " + format_material_data_value(quantity, minimum) +
               " to " + format_material_data_value(quantity, maximum);
    }
    for (size_t i = 0; i < wheres.size(); ++i) {
        text += (i == 0 ? ", " : " and ") + wheres[i];
    }
    return text;
}

// The notices of the open LogOnceScope on this thread, one per level and summary, logged when it closes (ABT #2410).
struct PendingMaterialDataNotice {
    LogLevel level;
    std::string summary;
    MaterialDataAskedQuantity quantity;
    double minimum;
    double maximum;
    // Where each value asked lies against the data ("below that range"), with the lowest value asked there; they are
    // logged from the lowest value up, so the detail reads in the order of "from X to Y" whatever order they were asked.
    std::vector<std::pair<double, std::string>> wheres;
};
thread_local std::vector<PendingMaterialDataNotice> pendingMaterialDataNotices;

void log_pending_material_data_notices() {
    auto notices = std::move(pendingMaterialDataNotices);
    pendingMaterialDataNotices.clear();
    for (auto& notice : notices) {
        std::sort(notice.wheres.begin(), notice.wheres.end());
        std::vector<std::string> wheres;
        for (const auto& [lowest, where] : notice.wheres) {
            wheres.push_back(where);
        }
        Logger::getInstance().log(notice.level, kMaterialDataExtrapolationModule, notice.summary,
                                  describe_material_data_asked(notice.quantity, notice.minimum, notice.maximum, wheres));
    }
}

void report_material_data_notice(LogLevel level, const std::string& summary, const MaterialDataAsked& asked) {
    if (!LogOnceScope::is_open()) {
        std::vector<std::string> wheres;
        if (!asked.where.empty()) {
            wheres.push_back(asked.where);
        }
        Logger::getInstance().log(level, kMaterialDataExtrapolationModule, summary,
                                  describe_material_data_asked(asked.quantity, asked.value, asked.value, wheres));
        return;
    }
    for (auto& notice : pendingMaterialDataNotices) {
        if (notice.level != level || notice.summary != summary) {
            continue;
        }
        if (notice.quantity != asked.quantity) {
            throw std::logic_error("Material data notice '" + summary + "' was asked for two different quantities");
        }
        notice.minimum = std::min(notice.minimum, asked.value);
        notice.maximum = std::max(notice.maximum, asked.value);
        if (!asked.where.empty()) {
            auto known = std::find_if(notice.wheres.begin(), notice.wheres.end(),
                                      [&](const auto& entry) { return entry.second == asked.where; });
            if (known == notice.wheres.end()) {
                notice.wheres.emplace_back(asked.value, asked.where);
            }
            else {
                known->first = std::min(known->first, asked.value);
            }
        }
        return;
    }
    if (pendingMaterialDataNotices.empty()) {
        LogOnceScope::at_close(log_pending_material_data_notices);
    }
    std::vector<std::pair<double, std::string>> wheres;
    if (!asked.where.empty()) {
        wheres.emplace_back(asked.value, asked.where);
    }
    pendingMaterialDataNotices.push_back({level, summary, asked.quantity, asked.value, asked.value, wheres});
}

} // namespace

bool material_data_extrapolation_allowed(const std::string& summary, const MaterialDataAsked& asked) {
    if (!settings.get_allow_material_data_extrapolation()) {
        return false;
    }
    if (summary.empty()) {
        throw std::invalid_argument("material_data_extrapolation_allowed needs a summary (material and the range its data "
                                    "covers)");
    }
    report_material_data_notice(LogLevel::WARNING, summary, asked);
    return true;
}

bool core_past_magnetisation_curve_allowed(const std::string& summary, const MaterialDataAsked& asked) {
    if (!settings.get_allow_core_past_magnetisation_curve()) {
        return false;
    }
    if (summary.empty()) {
        throw std::invalid_argument("core_past_magnetisation_curve_allowed needs a summary (material and where its "
                                    "magnetisation curve ends)");
    }
    report_material_data_notice(LogLevel::WARNING, summary, asked);
    return true;
}

// Alf, 2026-11-03: an adviser tries hundreds of materials the user never chose, so what it reads outside a material's
// tables is a trace of the search, not a warning about the user's design: while an adviser runs (a
// MaterialDataExtrapolationBarrier exists) these records are DEBUG. The design the user then adopts is evaluated
// outside the adviser, where its own material still warns.
static LogLevel material_data_outside_table_log_level() {
    return MaterialDataExtrapolationBarrier::active_count() > 0 ? LogLevel::DEBUG : LogLevel::WARNING;
}

void warn_if_material_temperature_outside_data(const std::string& materialName, const std::string& propertyName,
                                               double tableMinimum, double tableMaximum, double temperature) {
    if (temperature >= tableMinimum && temperature <= tableMaximum) {
        return;
    }
    // The text is built only when the logger keeps it: formatting it on every out-of-range lookup cost Henry
    // seconds per run for lines the logger then dropped.
    const LogLevel level = material_data_outside_table_log_level();
    if (!Logger::getInstance().keeps(level)) {
        return;
    }
    const std::string range = tableMinimum == tableMaximum
                                  ? "at " + format_significant(tableMinimum) + " C only"
                                  : "from " + format_significant(tableMinimum) + " C to " + format_significant(tableMaximum) + " C";
    const std::string side = temperature < tableMinimum ? "below" : "above";
    report_material_data_notice(level,
                                "Material " + materialName + ": its " + propertyName + " is tabulated " + range +
                                    "; outside that the table is extrapolated",
                                {MaterialDataAskedQuantity::TEMPERATURE, temperature, side + " its data"});
}

void warn_if_material_frequency_outside_data(const std::string& materialName, const std::string& propertyName,
                                             double tableMinimum, double tableMaximum, double frequency) {
    if (frequency >= tableMinimum && frequency <= tableMaximum) {
        return;
    }
    // Built only when the logger keeps it (see warn_if_material_temperature_outside_data).
    const LogLevel level = material_data_outside_table_log_level();
    if (!Logger::getInstance().keeps(level)) {
        return;
    }
    const std::string range = tableMinimum == tableMaximum
                                  ? "at " + format_quantity(tableMinimum, "Hz") + " only"
                                  : "from " + format_quantity(tableMinimum, "Hz") + " to " + format_quantity(tableMaximum, "Hz");
    const std::string side = frequency < tableMinimum ? "below" : "above";
    report_material_data_notice(level,
                                "Material " + materialName + ": its " + propertyName + " is tabulated " + range +
                                    "; outside that range the table is extrapolated",
                                {MaterialDataAskedQuantity::FREQUENCY, frequency, side + " that range"});
}

void logEntry(std::string entry, std::string module, uint8_t entryVerbosity) {
    auto& logger = Logger::getInstance();
    LogLevel level = (entryVerbosity == 0) ? LogLevel::ERROR 
                   : (entryVerbosity == 1) ? LogLevel::WARNING
                   : (entryVerbosity == 2) ? LogLevel::INFO
                   : LogLevel::DEBUG;
    logger.log(level, module, entry);
}

// ABT #1328: with useOnlyCoresInStock set, the stock catalogue is the only acceptable answer. The
// choice used to be "stock if embedded, otherwise the full catalogue", so a build whose resource
// list left cores_stock.ndjson out (PyOpenMagnetics and MKFNet list their own files) silently
// loaded all of cores.ndjson under a setting that says the opposite: 18943 cores instead of 1573,
// each with its geometrical description, ~2.4 GB resident before any advising, and an
// available-cores MagneticAdviser run that grew past 16 GB. Refuse instead.
std::string select_embedded_cores_catalogue(bool useOnlyCoresInStock, bool stockCatalogueEmbedded) {
    if (!useOnlyCoresInStock) {
        return "MAS/data/cores.ndjson";
    }
    if (!stockCatalogueEmbedded) {
        throw InvalidInputException(ErrorCode::MISSING_DATA,
            "settings.useOnlyCoresInStock is set, but this build does not embed MAS/data/cores_stock.ndjson. "
            "Loading MAS/data/cores.ndjson instead would ignore the setting and hand every consumer the full "
            "core catalogue. Embed cores_stock.ndjson in the build's MAS resources (MKF's own CMake does; a "
            "binding with its own resource list must add it), or set useOnlyCoresInStock to false to ask for "
            "the full catalogue explicitly.");
    }
    return "MAS/data/cores_stock.ndjson";
}

void load_cores(std::optional<std::string> fileToLoad) {
    throw_if_databases_frozen("load_cores");
    bump_catalogue_generation();
    bool includeToroidalCores = settings.get_use_toroidal_cores();
    bool includeConcentricCores = settings.get_use_concentric_cores();
    bool useOnlyCoresInStock = settings.get_use_only_cores_in_stock();

    auto fs = cmrc::data::get_filesystem();
    const bool stockCatalogueEmbedded = fs.exists("MAS/data/cores_stock.ndjson");
    const bool stockPath = useOnlyCoresInStock && stockCatalogueEmbedded;
    // A caller-supplied file replaces the embedded catalogue, so only the embedded choice is checked.
    const std::string resourcePath = fileToLoad ? std::string()
                                                : select_embedded_cores_catalogue(useOnlyCoresInStock, stockCatalogueEmbedded);

    // Both branches now use the same NDJSON streaming loader and filter on
    // parse, instead of the previous code that std::regex_replace'd the
    // whole file into a single JSON array, parsed it, then walked it twice.
    // Constructor flags are kept identical to the pre-refactor behaviour
    // (stock path skipped geometricalDescription; main path used defaults).
    std::string database = load_ndjson_data(resourcePath, fileToLoad);
    // ABT #1897: room for the records this load keeps, counted on the text up front (a toroid's record names
    // "toroidal"; the count only sizes the vector, it decides nothing). Core's move constructor is not noexcept, so
    // each growth of the vector copied every core loaded so far, with the old and the new block alive together.
    {
        size_t records = 0;
        size_t toroidalRecords = 0;
        const std::string_view text(database);
        for (size_t start = 0; start < text.size();) {
            size_t end = text.find('\n', start);
            if (end == std::string_view::npos) {
                end = text.size();
            }
            if (end > start) {
                ++records;
                if (text.substr(start, end - start).find("\"toroidal\"") != std::string_view::npos) {
                    ++toroidalRecords;
                }
            }
            start = end + 1;
        }
        coreDatabase.reserve(coreDatabase.size() + (includeToroidalCores ? toroidalRecords : 0) +
                             (includeConcentricCores ? records - toroidalRecords : 0));
    }
    parse_ndjson(database, [includeToroidalCores, includeConcentricCores, stockPath](const json& jf) {
        CoreType type;
        from_json(jf["functionalDescription"]["type"], type);
        const bool keep = (includeToroidalCores  && type == CoreType::TOROIDAL)
                       || (includeConcentricCores && type != CoreType::TOROIDAL);
        if (!keep) return;
        // ABT #407/#1189: a CATALOGUE record whose gapping cannot fit its columns is corrupt, and
        // must not enter the database looking usable. Since ABT #1189 the Core(json) constructor
        // refuses it itself, with a GapException naming the gap and the column height it does not
        // fit — but not the RECORD, and a catalogue loader has to say WHICH of three thousand
        // parts is bad. (Before #1189 the constructor swallowed the failure, and what arrived here
        // was a core carrying gaps with no area; it was that missing area this block used to look
        // for, and it killed the first consumer to sweep the whole catalogue with a bare "Gap Area
        // is not set", naming neither the core nor the reason. That is how the seven Magnetics
        // parts with mil-as-metre gap lengths surfaced.) So the construction failure is re-raised,
        // unchanged in meaning, as the named InvalidInputException load_cores() callers expect:
        // nothing is swallowed, nothing continues, and no half-built core reaches the database.
        try {
            if (stockPath) {
                coreDatabase.emplace_back(jf, false, true, false);
            } else {
                coreDatabase.emplace_back(jf);  // defaults: include geometricalDescription
            }
        }
        catch (const GapException& gapException) {
            std::string coreName = "<unnamed>";
            if (jf.contains("name") && jf["name"].is_string()) {
                coreName = jf["name"].get<std::string>();
            }
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Catalogue core '" + coreName + "' has a gapping that does not fit its columns: " +
                gapException.message() + ". The record is corrupt and cannot be loaded.");
        }
    });
}

void clear_loaded_cores() {
    throw_if_databases_frozen("clear_loaded_cores");
    bump_catalogue_generation();
    coreDatabase.clear();
}

void clear_loaded_core_shapes() {
    throw_if_databases_frozen("clear_loaded_core_shapes");
    bump_catalogue_generation();
    coreShapeDatabase.clear();
    coreShapeFamiliesInDatabase.clear();
}

void clear_databases() {
    throw_if_databases_frozen("clear_databases");
    coreDatabase.clear();
    coreMaterialDatabase.clear();
    coreShapeDatabase.clear();
    coreShapeFamiliesInDatabase.clear();
    wireDatabase.clear();
    bobbinDatabase.clear();
    insulationMaterialDatabase.clear();
    wireMaterialDatabase.clear();
    bump_catalogue_generation();
}

void load_core_materials(std::optional<std::string> fileToLoad) {
    throw_if_databases_frozen("load_core_materials");
    if (!_addInternalData) {
        return;
    }
    bump_catalogue_generation();
    std::string database = load_ndjson_data("MAS/data/core_materials.ndjson", fileToLoad);
    parse_ndjson(database, [](const json& jf) {
        CoreMaterial coreMaterial(jf);
        coreMaterialDatabase[jf["name"]] = coreMaterial;
    });
}

void load_advanced_core_materials(std::string fileToLoad, bool onlyDataFromManufacturer) {
    throw_if_databases_frozen("load_advanced_core_materials");
    parse_ndjson(fileToLoad, [onlyDataFromManufacturer](const json& jf) {
        auto it = coreMaterialDatabase.find(jf["name"]);
        if (it == coreMaterialDatabase.end()) return;
        // Mutate in place — previously this code copied the material out,
        // mutated the copy, and assigned it back, costing two whole-object
        // copies per advanced-material record.
        auto& material = it->second;
        // ABT #2470 (Alf, 2026-11-22): B-H data enters MKF when this file is loaded, as its loss points do, converted
        // and thinned for the magnetisation curve. A record's own loop, the datasheet's, is never replaced.
        if (jf.contains("bhCycle") && !material.get_bh_cycle()) {
            std::vector<BhCycleElement> bhCycle;
            from_json(jf["bhCycle"], bhCycle);
            auto normalised = normalise_bh_cycle(material, bhCycle);
            if (!normalised.empty()) {
                material.set_bh_cycle(normalised);
            }
        }
        if (jf.contains("volumetricLosses")) {
            if (!jf["volumetricLosses"].contains("default") || jf["volumetricLosses"]["default"].empty()) {
                throw std::runtime_error("Advanced core material '" + std::string(jf["name"]) +
                                         "' carries volumetricLosses without a non-empty \"default\" method list");
            }
            for (const auto& methodEntry : jf["volumetricLosses"]["default"]) {
                std::vector<VolumetricLossesPoint> volumetricLosses;
                from_json(methodEntry, volumetricLosses);
                if (onlyDataFromManufacturer) {
                    std::vector<VolumetricLossesPoint> onlyManufacturerVolumetricLosses;
                    for (auto datum : volumetricLosses) {
                        if (datum.get_origin() == "manufacturer") {
                            onlyManufacturerVolumetricLosses.push_back(datum);
                        }
                    }
                    material.get_mutable_volumetric_losses()["default"].push_back(onlyManufacturerVolumetricLosses);
                }
                else {
                    material.get_mutable_volumetric_losses()["default"].push_back(volumetricLosses);
                }
            }
        }
        if (jf.contains("massLosses")) {
            if (!jf["massLosses"].contains("default") || jf["massLosses"]["default"].empty()) {
                throw std::runtime_error("Advanced core material '" + std::string(jf["name"]) +
                                         "' carries massLosses without a non-empty \"default\" method list");
            }
            auto materialMassLosses = material.get_mass_losses().value_or(std::map<std::string, std::vector<MassLossesMethod>>());
            for (const auto& methodEntry : jf["massLosses"]["default"]) {
                std::vector<MassLossesPoint> massLosses;
                from_json(methodEntry, massLosses);
                if (onlyDataFromManufacturer) {
                    std::vector<MassLossesPoint> onlyManufacturerMassLosses;
                    for (auto datum : massLosses) {
                        if (datum.get_origin() == "manufacturer") {
                            onlyManufacturerMassLosses.push_back(datum);
                        }
                    }
                    materialMassLosses["default"].push_back(onlyManufacturerMassLosses);
                }
                else {
                    materialMassLosses["default"].push_back(massLosses);
                }
            }
            material.set_mass_losses(materialMassLosses);
        }
        if (jf.contains("permeability")) {
            if (jf["permeability"].contains("amplitude")) {
                Permeability amplitudePermeability(jf["permeability"]["amplitude"]);
                material.get_mutable_permeability().set_amplitude(amplitudePermeability);
            }
        }
    });
}

// ABT #307: structurally impossible geometry is corrupt data, not a modelling gap — it
// must never reach the catalog. A POCO toroid shipped with an inner diameter larger than
// its outer diameter (T 32.5/78.6/20.3, ABT #306); CorePieceT then derived negative shape
// constants and every adviser sweep that touched it died with a message
// ("IEC 63182 effective parameters cannot be negative or 0") that named nothing useful.
static void check_core_shape_geometry(const CoreShape& coreShape) {
    auto name = coreShape.get_name().value_or("<unnamed>");
    auto dimensions = coreShape.get_dimensions();
    if (!dimensions) {
        return;  // dimensional data is optional in the schema; families that need it throw on their own
    }

    // A dimension that is simply absent is legal (the schema makes dimensions optional and
    // families read only the keys they need); a dimension that IS specified and is not a
    // positive length is not. Distinguish the two rather than letting the resolver's
    // "neither nominal, minimum nor maximum set" throw stand in for both.
    auto specified = [](const Dimension& dimension) -> std::optional<double> {
        if (std::holds_alternative<double>(dimension)) {
            return std::get<double>(dimension);
        }
        auto& withTolerance = std::get<DimensionWithTolerance>(dimension);
        if (!withTolerance.get_nominal() && !withTolerance.get_minimum() && !withTolerance.get_maximum()) {
            return std::nullopt;
        }
        return resolve_dimensional_values(dimension);
    };

    auto resolve = [&](const std::string& key) -> std::optional<double> {
        auto found = dimensions->find(key);
        if (found == dimensions->end()) {
            return std::nullopt;
        }
        return specified(found->second);
    };

    // Only the primary extents A/B/C are checked for positivity. The auxiliary keys are
    // NOT all lengths: EFD's K is a signed offset (-0.2 mm on EFD 10/5/3), and H, r1, R2
    // are legitimately 0 on RM/P/U shapes (no fillet, no recess). Rejecting every
    // non-positive dimension aborts the load on perfectly good catalog records.
    for (auto& key : {"A", "B", "C"}) {
        auto value = resolve(key);
        if (value && (!std::isfinite(*value) || *value <= 0)) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Core shape '" + name + "' has a non-positive principal dimension " + key + " = " +
                std::to_string(*value) + ". The catalog record is corrupt and cannot be loaded.");
        }
    }

    if (coreShape.get_family() == CoreShapeFamily::T) {
        auto outerDiameter = resolve("A");
        auto innerDiameter = resolve("B");
        if (outerDiameter && innerDiameter && *innerDiameter >= *outerDiameter) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Toroidal core shape '" + name + "' has an inner diameter (B = " + std::to_string(*innerDiameter) +
                " m) at least as large as its outer diameter (A = " + std::to_string(*outerDiameter) +
                " m). The catalog record is corrupt and cannot be loaded.");
        }
    }
}

// ABT #924: an alias never overwrites a real shape. Aliases are applied after the whole
// catalog is in the map, and only onto free keys, so a name that another record already
// owns keeps pointing at its own geometry.
static void register_core_shape_aliases(const std::vector<std::pair<std::string, CoreShape>>& aliases) {
    std::vector<std::string> shadowed;
    for (const auto& [alias, coreShape] : aliases) {
        auto [it, inserted] = coreShapeDatabase.emplace(alias, coreShape);
        if (!inserted && it->second.get_name() != coreShape.get_name()) {
            shadowed.push_back(alias);
        }
    }
    if (!shadowed.empty()) {
        std::string summary;
        for (const auto& alias : shadowed) {
            if (!summary.empty()) {
                summary += ", ";
            }
            summary += "'" + alias + "'";
        }
        OM_WARNING_M("CoreCatalogue", "Ignored " + std::to_string(shadowed.size()) + " core shape alias(es) that collide "
                              "with the name of a different shape (" + summary + "). The name resolves to the shape "
                              "that owns it; the aliased shape is still reachable by its own name.");
    }
}

// ABT #924: the shape database doubles as an alias index, so its keys are NOT a catalog.
// Anything that LISTS shapes (the UI dropdowns, the adviser sweeps) must show each shape
// exactly once, under the name the engine will echo back — otherwise picking "EFD 25"
// silently re-labels itself "EFD 25/13/9" and reads as the tool choosing another size.
static bool is_canonical_core_shape_key(const std::string& key, const CoreShape& shape) {
    if (!shape.get_name()) {
        return true;
    }
    return key == shape.get_name().value();
}

void load_core_shapes(bool withAliases, std::optional<std::string> fileToLoad) {
    throw_if_databases_frozen("load_core_shapes");
    if (!_addInternalData) {
        return;
    }
    bump_catalogue_generation();
    bool includeToroidalCores = settings.get_use_toroidal_cores();
    bool includeConcentricCores = settings.get_use_concentric_cores();

    std::string database = load_ndjson_data("MAS/data/core_shapes.ndjson", fileToLoad);
    // ABT #307: one unbuildable record used to abort a whole adviser sweep (a single
    // malformed POCO toroid killed DMC advising, and the dangling UI/PQI records do the
    // same). Two different problems, two different answers: a family whose geometry
    // class does not exist yet is a KNOWN GAP — leave those shapes out of the catalog
    // and say so once — while geometry that cannot exist is CORRUPT DATA and must never
    // load at all.
    std::map<CoreShapeFamily, size_t> skippedPerFamily;
    // ABT #924: aliases are LOOKUP keys, never catalog entries. They are collected here and
    // inserted only after every canonical name is in the map, with emplace rather than
    // operator[], so an alias can never shadow a shape that carries that name for real
    // ("RM 6-S" is both the canonical name of one shape and an alias of "RM 6/I"; the
    // straight-line assignment made "RM 6-S" resolve to RM 6/I, a different gapped part).
    std::vector<std::pair<std::string, CoreShape>> pendingAliases;
    parse_ndjson(database, [withAliases, includeToroidalCores, includeConcentricCores, &skippedPerFamily, &pendingAliases](const json& jf) {
        // Alias families (H -> DRUM, ABT #277) are stored under the family they are modelled as.
        CoreShape coreShape = canonicalize_core_shape_family(CoreShape(jf));
        check_core_shape_geometry(coreShape);
        if (!CorePiece::is_family_supported(coreShape.get_family())) {
            skippedPerFamily[coreShape.get_family()]++;
            return;
        }
        if ((includeToroidalCores && coreShape.get_family() == CoreShapeFamily::T) || (includeConcentricCores && coreShape.get_family() != CoreShapeFamily::T)) {
            if (std::find(coreShapeFamiliesInDatabase.begin(), coreShapeFamiliesInDatabase.end(), coreShape.get_family()) == coreShapeFamiliesInDatabase.end()) {
                coreShapeFamiliesInDatabase.push_back(coreShape.get_family());
            }
            coreShapeDatabase[jf["name"]] = coreShape;
            // jf is CONST here: operator[] on a missing key is UB (no insertion) — with the
            // first alias-less entries (2026-07 vendor toroid batches) it yielded a garbage
            // scalar whose iteration crashed every named-shape lookup with
            // "type must be string, but is number". Guard instead of indexing.
            if (withAliases && jf.contains("aliases")) {
                for (auto& alias : jf.at("aliases")) {
                    pendingAliases.emplace_back(alias.get<std::string>(), coreShape);
                }
            }
        }
    });
    register_core_shape_aliases(pendingAliases);

    if (!skippedPerFamily.empty()) {
        std::string summary;
        size_t total = 0;
        for (auto& [family, count] : skippedPerFamily) {
            if (!summary.empty()) {
                summary += ", ";
            }
            summary += std::string(magic_enum::enum_name(family)) + " x" + std::to_string(count);
            total += count;
        }
        OM_WARNING_M("CoreCatalogue", "Left " + std::to_string(total) + " catalog shape(s) out of the database: no CorePiece "
                              "geometry for their family (" + summary + "). Cores using them cannot be advised or "
                              "built until the family is implemented.");
    }
}

void load_wires(std::optional<std::string> fileToLoad) {
    throw_if_databases_frozen("load_wires");
    if (!_addInternalData) {
        return;
    }
    bump_catalogue_generation();
    std::string database = load_ndjson_data("MAS/data/wires.ndjson", fileToLoad);
    parse_ndjson(database, [](const json& jf) {
        OpenMagnetics::Wire wire(jf);
        wireDatabase[jf["name"]] = wire;
    });
}

// ABT #1175: a catalogue row that declares numberChambers > 1 without the chamber labels is valid
// MAS data (the count is stated, the walls are not transcribed yet), but Bobbin::process_data
// refuses to split its window by invention. The catalogue keeps such a row as functional data, and
// asks BEFORE processing rather than throwing and catching: an exceptionless (WASM) build would
// otherwise lose the whole catalogue to its first untranscribed chamber former. Using the row in a
// design processes it, and that is where the refusal is reported.
static Bobbin load_catalogue_bobbin(const json& jf) {
    // Asked on the raw row, before any parse: the catalogue is loaded on every clear_databases,
    // and a second from_json per row just to ask this question is not free.
    // ABT #1173: a catalogue toroid base (family t, a base, no ring dimensions) holds no ring yet, so it
    // has no winding window to process; it stays functional data until a core is seated in it
    // (Bobbin::create_toroid_bobbin_on_base). Asked on the raw row for the same reason as below.
    if (jf.contains("functionalDescription") && jf["functionalDescription"].contains("base") &&
        jf["functionalDescription"].contains("family") && jf["functionalDescription"]["family"] == "t") {
        Bobbin unprocessed(jf, false);
        if (Bobbin::is_toroid_base_record(unprocessed.get_functional_description().value())) {
            return unprocessed;
        }
    }
    if (jf.contains("functionalDescription") && jf["functionalDescription"].contains("numberChambers") &&
        jf["functionalDescription"]["numberChambers"].get<int64_t>() > 1) {
        Bobbin unprocessed(jf, false);
        if (!Bobbin::has_chamber_geometry(unprocessed.get_functional_description().value())) {
            return unprocessed;
        }
    }
    return Bobbin(jf);
}

void load_bobbins() {
    throw_if_databases_frozen("load_bobbins");
    if (!_addInternalData) {
        return;
    }
    bump_catalogue_generation();
    std::string database = load_ndjson_data("MAS/data/bobbins.ndjson");
    parse_ndjson(database, [](const json& jf) {
        bobbinDatabase[jf["name"]] = load_catalogue_bobbin(jf);
    });
}

void load_insulation_materials() {
    throw_if_databases_frozen("load_insulation_materials");
    if (!_addInternalData) {
        return;
    }
    bump_catalogue_generation();
    std::string database = load_ndjson_data("MAS/data/insulation_materials.ndjson");
    parse_ndjson(database, [](const json& jf) {
        InsulationMaterial insulationMaterial(jf);
        insulationMaterialDatabase[jf["name"]] = insulationMaterial;
    });
}

void load_wire_materials() {
    throw_if_databases_frozen("load_wire_materials");
    if (!_addInternalData) {
        return;
    }
    bump_catalogue_generation();
    std::string database = load_ndjson_data("MAS/data/wire_materials.ndjson");
    parse_ndjson(database, [](const json& jf) {
        WireMaterial wireMaterial(jf);
        wireMaterialDatabase[jf["name"]] = wireMaterial;
    });
}

void load_databases(json data, bool withAliases, bool addInternalData) {
    throw_if_databases_frozen("load_databases");
    bump_catalogue_generation();
    _addInternalData = addInternalData;
    if (addInternalData) {
        if (coreMaterialDatabase.empty()) {
            load_core_materials();
        }
        if (coreShapeDatabase.empty()) {
            load_core_shapes();
        }
        if (wireDatabase.empty()) {
            load_wires();
        }
        if (bobbinDatabase.empty()) {
            load_bobbins();
        }
        if (insulationMaterialDatabase.empty()) {
            load_insulation_materials();
        }
        if (wireMaterialDatabase.empty()) {
            load_wire_materials();
        }
    }

    for (auto& element : data["coreMaterials"].items()) {
        json jf = element.value();
        try {
            CoreMaterial coreMaterial(jf);
            coreMaterialDatabase[jf["name"]] = coreMaterial;
        }
        catch (const std::exception& e) {
            // Malformed catalog entries must not be silently dropped (matches the
            // LibraryContext copy of this loop)
            throw std::runtime_error("Failed to load core material '" + jf.value("name", std::string("<unnamed>")) + "': " + e.what());
        }
    }

    std::vector<std::pair<std::string, CoreShape>> pendingCoreShapeAliases;
    for (auto& element : data["coreShapes"].items()) {
        json jf = element.value();

        int familySubtype = 1;
        if (jf["familySubtype"] != nullptr) {
            familySubtype = jf["familySubtype"];
        }

        jf["familySubtype"] = std::to_string(familySubtype);
        std::string family = jf["family"];
        std::transform(family.begin(), family.end(), family.begin(), ::toupper);
        std::replace(family.begin(), family.end(), ' ', '_');
        jf["family"] = family;
        CoreShape coreShape;
        from_json(jf, coreShape);

        CoreShapeFamily coreShapeFamily;
        from_json(family, coreShapeFamily);
        coreShape.set_family(coreShapeFamily);

        coreShapeDatabase[jf["name"]] = coreShape;

        if (withAliases && jf.contains("aliases")) {
            for (auto& alias : jf.at("aliases")) {
                pendingCoreShapeAliases.emplace_back(alias.get<std::string>(), coreShape);
            }
        }
    }
    register_core_shape_aliases(pendingCoreShapeAliases);

    for (auto& element : data["wires"].items()) {
        json jf = element.value();
        std::string standardName;
        if (jf.contains("standardName")) {
            if (jf["standardName"].is_string()){
                standardName = jf["standardName"];
            }
            else {
                standardName = std::to_string(jf["standardName"].get<int>());
            }
            jf["standardName"] = standardName;
        }
        Wire wire(jf);
        wireDatabase[jf["name"]] = wire;
    }

    for (auto& element : data["bobbins"].items()) {
        json jf = element.value();
        bobbinDatabase[jf["name"]] = load_catalogue_bobbin(jf);
    }

    for (auto& element : data["insulationMaterials"].items()) {
        json jf = element.value();
        InsulationMaterial insulationMaterial(jf);
        insulationMaterialDatabase[jf["name"]] = insulationMaterial;
    }

    for (auto& element : data["wireMaterials"].items()) {
        json jf = element.value();
        WireMaterial wireMaterial(jf);
        wireMaterialDatabase[jf["name"]] = wireMaterial;
    }
}

Core find_core_by_name(std::string name) {
    if (coreDatabase.empty()) {
        load_cores();
    }
    // The name is optional in MAS, so a catalogue record can carry none (four Fair-Rite drum
    // rows did, with their name nested inside functionalDescription instead — fixed in MAS
    // data). This loop used to dereference it unconditionally, so ONE such row turned every
    // core lookup in the process into an opaque "bad optional access" with nothing naming the
    // culprit. A nameless record simply cannot match a name query: skip it, and if the query
    // finds nothing, say how many rows were unnameable so corrupt data is visible.
    size_t namelessRecords = 0;
    for (auto core : coreDatabase) {
        if (!core.get_name()) {
            namelessRecords++;
            continue;
        }
        if (core.get_name().value() == name) {
            return core;
        }
    }
    std::string namelessNote = namelessRecords > 0
        ? " (" + std::to_string(namelessRecords) + " loaded core(s) carry no name and were skipped)"
        : "";
    throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Core not found: " + name + namelessNote);
}

CoreMaterial find_core_material_by_name(std::string name) {
    // Normalize micro sign encoding for cross-platform compatibility
    normalize_micro_sign(name);
    
    if (coreMaterialDatabase.empty()) {
        load_core_materials();
    }
    if (coreMaterialDatabase.count(name)) {
        return coreMaterialDatabase[name];
    }
    else {
        for (auto [materialName, coreMaterial] : coreMaterialDatabase) {
            std::string commercialName;
            if (coreMaterial.get_commercial_name()) {
                commercialName = coreMaterial.get_commercial_name().value();
            }
            else {
                commercialName = coreMaterial.get_manufacturer_info().get_name() + " " + coreMaterial.get_name();
            }

            if (commercialName == name) {
                return coreMaterial;
            }
        }
        throw CoreMaterialNotFoundException(name);
    }
}

// ABT #631: the non-throwing half of find_core_shape_by_name. A catalogue scan that
// legitimately expects some entries not to resolve (the bobbin catalogue carries rows
// pointing at shape families MAS does not ship) must not use an exception to say so:
// wherever the engine is built with exception CATCHING disabled — the Emscripten default,
// and how MVB++'s WASM module is compiled — the surrounding catch is deleted and the
// throw escapes to the caller instead of skipping one row. Ask, don't throw-and-catch.
std::optional<CoreShape> try_find_core_shape_by_name(std::string name) {
    if (coreShapeDatabase.empty()) {
        load_core_shapes();
    }
    if (coreShapeDatabase.count(name)) {
        return coreShapeDatabase[name];
    }
    for (const auto& [key, value] : coreShapeDatabase) {
        std::string dbName = key;
        dbName.erase(remove(dbName.begin(), dbName.end(), ' '), dbName.end());
        if (name == dbName) {
            return value;
        }
    }
    return std::nullopt;
}

bool core_shape_exists(std::string name) {
    return try_find_core_shape_by_name(name).has_value();
}

CoreShape find_core_shape_by_name(std::string name) {
    auto coreShape = try_find_core_shape_by_name(name);
    if (!coreShape) {
        throw CoreShapeNotFoundException(name);
    }
    return coreShape.value();
}

bool is_proprietary_core_material(const CoreMaterial& coreMaterial) {
    const auto& proprietary = Defaults().proprietaryCoreMaterialManufacturers;
    return std::find(proprietary.begin(), proprietary.end(), coreMaterial.get_manufacturer_info().get_name()) != proprietary.end();
}

bool core_material_selectable_by_advisers(const CoreMaterial& coreMaterial) {
    return settings.get_use_proprietary_materials() || !is_proprietary_core_material(coreMaterial);
}

std::vector<std::string> get_core_material_names(std::optional<std::string> manufacturer) {
    if (coreMaterialDatabase.empty()) {
        load_core_materials();
    }

    std::vector<std::string> materialNames;

    for (auto& datum : coreMaterialDatabase) {
        if (!manufacturer) {
            materialNames.push_back(datum.first);
        }
        else {
            if (datum.second.get_manufacturer_info().get_name() == manufacturer.value() || manufacturer.value() == "") {
                materialNames.push_back(datum.first);
            }
        }
    }

    return materialNames;
}

std::vector<std::string> get_core_shape_names(std::string manufacturer) {
    if (coreDatabase.empty()) {
        load_cores();
    }

    if (manufacturer == "") {
        return get_core_shape_names();
    }

    std::vector<std::string> coreNames;

    for (auto& core : coreDatabase) {
        std::string coreShapeName = core.get_shape_name();
        if (!core.get_manufacturer_info()) {
            continue;
        }
        std::string manufacturerName = core.get_manufacturer_info()->get_name();

        if (manufacturerName == manufacturer) {
            if (std::find(coreNames.begin(), coreNames.end(), coreShapeName) == coreNames.end()) {
                coreNames.push_back(coreShapeName);
            }
        }
    }

    return coreNames;
}

std::vector<std::string> get_core_shape_names(CoreShapeFamily family) {
    if (coreShapeDatabase.empty()) {
        load_core_shapes(true);
    }

    std::vector<std::string> shapeNames;
 
    for (auto& [name, shape] : coreShapeDatabase) {
        if (!is_canonical_core_shape_key(name, shape)) {
            continue;
        }
        if (shape.get_family() == family) {
            shapeNames.push_back(name);
        }
    }

    return shapeNames;
}

std::vector<std::string> get_core_shape_names() {
    if (coreShapeDatabase.empty()) {
        load_core_shapes(true);
    }
    bool includeToroidalCores = settings.get_use_toroidal_cores();
    bool includeConcentricCores = settings.get_use_concentric_cores();

    std::vector<std::string> shapeNames;
 
    for (auto& [name, shape] : coreShapeDatabase) {
        if (!is_canonical_core_shape_key(name, shape)) {
            continue;
        }
        if ((includeToroidalCores && shape.get_family() == CoreShapeFamily::T) || (includeConcentricCores && shape.get_family() != CoreShapeFamily::T)) {
            shapeNames.push_back(name);
        }
    }

    return shapeNames;
}


std::vector<CoreShapeFamily> get_core_shape_families() {
    if (coreShapeDatabase.empty()) {
        load_core_shapes(true);
    }

    return coreShapeFamiliesInDatabase;
}

std::vector<std::string> get_core_material_families(std::optional<MaterialType> materialType) {
    if (coreMaterialDatabase.empty()) {
        load_core_materials();
    }
    std::vector<std::string> families;
    for (auto& [name, material] : coreMaterialDatabase) {
        if (material.get_family()) {
            if (!materialType) {
                if (std::find(families.begin(), families.end(), material.get_family().value()) == families.end()) {
                    families.push_back(material.get_family().value());
                }
            }
            else {
                if (materialType.value() == material.get_material()) {
                    if (std::find(families.begin(), families.end(), material.get_family().value()) == families.end()) {
                        families.push_back(material.get_family().value());
                    }
                }
            }
        }
    }

    return families;
}

std::vector<std::string> get_shape_family_dimensions(CoreShapeFamily family, std::optional<std::string> familySubtype) {
    if (coreShapeDatabase.empty()) {
        load_core_shapes(true);
    }

    // What the GEOMETRY needs, which is a property of the CorePiece class and is therefore
    // answerable for every buildable family. Scanning the database alone returned an empty
    // list for the eleven families that ship no bare-core record (ABT #1007), so the builder
    // offered the family and then no dimension fields, and a custom shape could not be made.
    //
    // Family-level ONLY. A subtype query asks a narrower question — which dimensions THIS
    // subtype's published shapes carry — and seeding it with the whole family's requirements
    // answers the wrong one: UR subtype "2" gained a dimension no UR-2 shape has. A family with
    // no catalogue shape has no subtypes either, so the ABT #1007 case is unaffected.
    std::vector<std::string> distinctDimensions;
    if (!familySubtype) {
        distinctDimensions = get_core_shape_family_required_dimensions(family);
        // And the letters the geometry reads when present (drumRing's base plate M/N),
        // so a custom shape can state them.
        for (const auto& optional : get_core_shape_family_optional_dimensions(family)) {
            distinctDimensions.push_back(optional);
        }
    }

    // Plus whatever the published shapes additionally carry. These are real: some are optional
    // geometry the class reads behind a guard (drum's A2, a toroid's R/r0), and some this
    // engine never reads at all but other consumers do — MVB++ renders EC's T and PM's alpha.
    // Dropping them would silently remove input fields that work today.
    for (auto& [name, shape] : coreShapeDatabase) {
        if (shape.get_family() == family) {
            if (familySubtype && shape.get_family_subtype()) {
                if (shape.get_family_subtype().value() != familySubtype.value()) {
                    continue;
                }
            }
            auto dimensions = shape.get_dimensions().value();
            for (auto& [dimensionKey, dimensionValue] : dimensions) {
                if (std::find(distinctDimensions.begin(), distinctDimensions.end(), dimensionKey) == distinctDimensions.end()) {
                    distinctDimensions.push_back(dimensionKey);
                }
            }
        }
    }

    std::sort(distinctDimensions.begin(), distinctDimensions.end(), [](std::string a, std::string b) {return a<b;});

    if (distinctDimensions.empty()) {
        throw std::runtime_error("No dimensions resolved for shape family: " +
                                 std::string{magic_enum::enum_name(family)});
    }

    return distinctDimensions;
}


std::vector<std::string> get_shape_family_subtypes(CoreShapeFamily family) {
    if (coreShapeDatabase.empty()) {
        load_core_shapes(true);
    }

    std::vector<std::string> distinctSubtypes;
 
    for (auto& [name, shape] : coreShapeDatabase) {
        if (shape.get_family() == family) {
            if (shape.get_family_subtype()) {
                std::string familySubtype = shape.get_family_subtype().value();
                if (std::find(distinctSubtypes.begin(), distinctSubtypes.end(), familySubtype) == distinctSubtypes.end()) {
                    distinctSubtypes.push_back(familySubtype);
                }
            }
        }
    }

    std::sort(distinctSubtypes.begin(), distinctSubtypes.end(), [](std::string a, std::string b) {return a<b;});

    return distinctSubtypes;
}

std::vector<std::string> get_wire_names() {
    if (wireDatabase.empty()) {
        load_wires();
    }

    std::vector<std::string> wireNames;

    for (auto& datum : wireDatabase) {
        wireNames.push_back(datum.first);
    }

    return wireNames;
}


std::vector<std::string> get_bobbin_names() {
    if (bobbinDatabase.empty()) {
        load_bobbins();
    }

    std::vector<std::string> bobbinNames;

    for (auto& datum : bobbinDatabase) {
        bobbinNames.push_back(datum.first);
    }

    return bobbinNames;
}


std::vector<std::string> get_insulation_material_names() {
    if (insulationMaterialDatabase.empty()) {
        load_insulation_materials();
    }

    std::vector<std::string> insulationMaterialNames;

    for (auto& datum : insulationMaterialDatabase) {
        insulationMaterialNames.push_back(datum.first);
    }

    return insulationMaterialNames;
}


std::vector<std::string> get_wire_material_names() {
    if (wireMaterialDatabase.empty()) {
        load_wire_materials();
    }

    std::vector<std::string> wireMaterialNames;

    for (auto& datum : wireMaterialDatabase) {
        wireMaterialNames.push_back(datum.first);
    }

    return wireMaterialNames;
}

std::vector<CoreMaterial> get_materials(std::optional<std::string> manufacturer) {
    if (coreMaterialDatabase.empty()) {
        load_core_materials();
    }

    std::vector<CoreMaterial> materials;

    for (auto& datum : coreMaterialDatabase) {
        if (!manufacturer) {
            materials.push_back(datum.second);
        }
        else {
            if (datum.second.get_manufacturer_info().get_name() == manufacturer.value() || manufacturer.value() == "") {
                materials.push_back(datum.second);
            }
        }
    }

    return materials;
}

std::vector<CoreShape> get_shapes(bool includeToroidal) {
    if (coreShapeDatabase.empty()) {
        load_core_shapes(true);
    }

    std::vector<CoreShape> shapes;

    // ABT #1070: coreShapeDatabase is an alias INDEX (ABT #924), so iterating its entries
    // hands back a shape once per alias — 2021 rows for 1581 shapes in the web shape table,
    // and 2-5x redundant work in every bulk consumer. Only canonical keys are catalogue entries.
    for (auto& [key, shape] : coreShapeDatabase) {
        if (!is_canonical_core_shape_key(key, shape)) {
            continue;
        }
        if (includeToroidal || (shape.get_family() != CoreShapeFamily::T)) {
            shapes.push_back(shape);
        }
    }

    return shapes;
}


std::vector<Wire> get_wires(std::optional<WireType> wireType, std::optional<WireStandard> wireStandard) {
    if (wireDatabase.empty()) {
        load_wires();
    }

    // PERF: this function is called per-core inside MagneticFilterCoreMinimumImpedance
    // (via Wire::get_wire_for_conducting_area -> find_wire_by_dimension) when the
    // adviser scans 1000+ candidate cores. Without caching, every call iterates
    // the entire wire database and copy-constructs each Wire (each holds
    // strings, optional materials, etc.), dominating per-core wall time.
    // The wireDatabase is loaded once and immutable, so the filtered+copied
    // list is safe to memoize by (type, standard).
    using CacheKey = std::pair<int, int>;
    // ABT #113: thread_local — per-thread memo over the frozen wireDatabase.
    // ABT #1626: keyed on the catalogue generation (bumped by every clear, load and LibraryContext
    // swap) as well as the size (a direct insertion into wireDatabase does not bump it).
    static thread_local std::map<CacheKey, std::vector<Wire>> filteredWiresCache;
    static thread_local size_t cachedDatabaseSize = 0;
    static thread_local uint64_t cachedCatalogueGeneration = 0;
    static thread_local bool filteredWiresCacheBuilt = false;
    const uint64_t currentCatalogueGeneration = catalogueGeneration.load(std::memory_order_relaxed);
    if (!filteredWiresCacheBuilt || cachedDatabaseSize != wireDatabase.size() || cachedCatalogueGeneration != currentCatalogueGeneration) {
        // Database was reloaded since we last cached; invalidate.
        filteredWiresCache.clear();
        cachedDatabaseSize = wireDatabase.size();
        cachedCatalogueGeneration = currentCatalogueGeneration;
        filteredWiresCacheBuilt = true;
    }
    CacheKey key = {wireType.has_value() ? static_cast<int>(*wireType) : -1,
                    wireStandard.has_value() ? static_cast<int>(*wireStandard) : -1};
    auto cacheIt = filteredWiresCache.find(key);
    if (cacheIt != filteredWiresCache.end()) {
        return cacheIt->second;
    }

    std::vector<Wire> wires;

    for (auto& datum : wireDatabase) {
        if (wireStandard && !datum.second.get_standard()) {
            continue;
        }

        if (wireStandard && datum.second.get_standard().value() != wireStandard) {
            continue;
        }

        if (wireType && datum.second.get_type() != wireType) {
            continue;
        }
        
        wires.push_back(datum.second);
    }

    filteredWiresCache[key] = wires;
    return wires;
}


std::vector<Bobbin> get_bobbins() {
    if (bobbinDatabase.empty()) {
        load_bobbins();
    }

    std::vector<Bobbin> bobbins;

    for (auto& datum : bobbinDatabase) {
        bobbins.push_back(datum.second);
    }

    return bobbins;
}


std::vector<Bobbin> find_toroid_bases_for_core(Core core, std::optional<OrientationEnum> mounting) {
    return find_toroid_bases_for_core(core, get_bobbins(), mounting);
}

std::vector<Bobbin> find_toroid_bases_for_core(Core core, const std::vector<Bobbin>& candidates, std::optional<OrientationEnum> mounting) {
    if (core.get_shape_family() != CoreShapeFamily::T) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "Toroid bases hold toroidal cores; core shape '" + core.get_shape_name() + "' is not toroidal.");
    }
    if (!core.get_processed_description()) {
        core.process_data();
    }
    const auto shapeDimensions = flatten_dimensions(core.resolve_shape().get_dimensions().value());
    for (const auto* label : {"A", "C"}) {
        if (!shapeDimensions.count(label) || !(shapeDimensions.at(label) > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                "Toroidal shape '" + core.get_shape_name() + "' has no dimension '" + label + "'.");
        }
    }
    // The base holds the COATED ring: the coating is what touches the pocket, the boat and the limits.
    // A fit check, so the ring is taken at its largest coated envelope (MAXIMUM).
    const double coating = core.get_coating_thickness(DimensionalValues::MAXIMUM);
    const double ringOuterDiameter = shapeDimensions.at("A") + 2 * coating;
    const double ringHeight = shapeDimensions.at("C") * static_cast<double>(core.get_number_stacks()) + 2 * coating;

    std::vector<Bobbin> bases;
    for (const auto& bobbin : candidates) {
        if (!bobbin.get_functional_description() || !Bobbin::is_toroid_base_record(bobbin.get_functional_description().value())) {
            continue;
        }
        const auto base = bobbin.get_base();
        if (mounting && base.get_mounting() != mounting.value()) {
            continue;
        }
        // Outer diameter: the stated limit, else the pocket a horizontal base drops the ring into. A base
        // that states neither says nothing about which ring fits, and is not offered.
        std::optional<double> outerDiameterLimit;
        if (base.get_maximum_core_outer_diameter()) {
            outerDiameterLimit = base.get_maximum_core_outer_diameter().value();
        }
        else if (base.get_mounting() == OrientationEnum::HORIZONTAL && base.get_pocket_inner_diameter()) {
            outerDiameterLimit = resolve_dimensional_values(base.get_pocket_inner_diameter().value(), DimensionalValues::MINIMUM);
        }
        if (!outerDiameterLimit || ringOuterDiameter > outerDiameterLimit.value()) {
            continue;
        }
        // Height: the stated limit, and on a vertical base the boat the ring stands in.
        if (base.get_maximum_core_height() && ringHeight > base.get_maximum_core_height().value()) {
            continue;
        }
        if (base.get_mounting() == OrientationEnum::VERTICAL && base.get_boat_width() &&
            ringHeight > resolve_dimensional_values(base.get_boat_width().value(), DimensionalValues::MINIMUM)) {
            continue;
        }
        bases.push_back(bobbin);
    }
    return bases;
}

std::vector<InsulationMaterial> get_insulation_materials() {
    if (insulationMaterialDatabase.empty()) {
        load_insulation_materials();
    }

    std::vector<InsulationMaterial> insulationMaterials;

    for (auto& datum : insulationMaterialDatabase) {
        insulationMaterials.push_back(datum.second);
    }

    return insulationMaterials;
}


std::vector<WireMaterial> get_wire_materials() {
    if (wireMaterialDatabase.empty()) {
        load_wire_materials();
    }

    std::vector<WireMaterial> wireMaterials;

    for (auto& datum : wireMaterialDatabase) {
        wireMaterials.push_back(datum.second);
    }

    return wireMaterials;
}

Wire find_wire_by_name(std::string name) {
    if (wireDatabase.empty()) {
        load_wires();
    }
    if (wireDatabase.count(name)) {
        return wireDatabase[name];
    }
    else {
        throw WireNotFoundException(name);
    }
}


static Wire find_wire_by_dimension_in_database(double dimension, std::optional<WireType> wireType, std::optional<WireStandard> wireStandard, bool obfuscate, std::optional<InsulationWireCoatingType> coatingType);

// ABT #1897: the impedance filter of the core adviser asks for the wire of the same conducting area once per
// candidate core (thousands per advise), and each answer walks the whole wire catalogue. The answer depends only
// on the arguments and on the catalogue, so it is memoized per thread, keyed on every argument (the dimension by
// its bits) and invalidated like get_wires(): by the catalogue generation (bumped by every clear, load and
// LibraryContext swap) and the database size. Only answers are stored: a search that throws is searched (and
// throws) again on every call.
Wire find_wire_by_dimension(double dimension, std::optional<WireType> wireType, std::optional<WireStandard> wireStandard, bool obfuscate, std::optional<InsulationWireCoatingType> coatingType) {
    if (wireDatabase.empty()) {
        load_wires();
    }
    using Key = std::tuple<uint64_t, int, int, bool, int>;
    static thread_local std::map<Key, Wire> answers;
    static thread_local size_t answersDatabaseSize = 0;
    static thread_local uint64_t answersCatalogueGeneration = 0;
    static thread_local bool answersBuilt = false;
    const uint64_t currentCatalogueGeneration = catalogueGeneration.load(std::memory_order_relaxed);
    if (!answersBuilt || answersDatabaseSize != wireDatabase.size() || answersCatalogueGeneration != currentCatalogueGeneration
        || answers.size() >= 4096) {
        answers.clear();
        answersDatabaseSize = wireDatabase.size();
        answersCatalogueGeneration = currentCatalogueGeneration;
        answersBuilt = true;
    }
    uint64_t dimensionBits;
    std::memcpy(&dimensionBits, &dimension, sizeof(dimensionBits));
    Key key{dimensionBits,
            wireType ? static_cast<int>(*wireType) : -1,
            wireStandard ? static_cast<int>(*wireStandard) : -1,
            obfuscate,
            coatingType ? static_cast<int>(*coatingType) : -1};
    auto it = answers.find(key);
    if (it != answers.end()) {
        return it->second;
    }
    Wire wire = find_wire_by_dimension_in_database(dimension, wireType, wireStandard, obfuscate, coatingType);
    answers.emplace(key, wire);
    return wire;
}

static Wire find_wire_by_dimension_in_database(double dimension, std::optional<WireType> wireType, std::optional<WireStandard> wireStandard, bool obfuscate, std::optional<InsulationWireCoatingType> coatingType) {

    // PERF: avoid the get_wires() copy. This function is called per-core
    // inside MagneticFilterCoreMinimumImpedance and the previous get_wires()
    // call copy-constructed every Wire (large objects with strings/optionals)
    // into a fresh vector on every call. Iterate the database directly.
    double minimumDistance = DBL_MAX;
    bool found = false;
    Wire chosenWire;
    std::vector<const Wire*> possibleWires;

    for (const auto& datum : wireDatabase) {
        const Wire& wire = datum.second;

        if (wireStandard && !wire.get_standard()) {
            continue;
        }
        if (wireStandard && wire.get_standard().value() != wireStandard) {
            continue;
        }
        if (wireType && wire.get_type() != wireType) {
            continue;
        }
        if (coatingType) {
            auto coating = Wire::resolve_coating(wire);
            if (!coating || coating->get_type() != coatingType.value()) {
                continue;
            }
        }

        double distance = 0;

        switch (wire.get_type()) {
            case WireType::LITZ:
                continue;
            case WireType::ROUND:
                {
                    if (!wire.get_conducting_diameter()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting diameter in round wire");
                    }
                    auto conductingDiameter = resolve_dimensional_values(wire.get_conducting_diameter().value());
                    distance = fabs(conductingDiameter - dimension) / dimension;
                    break;
                }
            case WireType::PLANAR:
            case WireType::RECTANGULAR:
                {
                    if (!wire.get_conducting_height()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting height in rectangular wire");
                    }
                    auto conductingHeight = resolve_dimensional_values(wire.get_conducting_height().value());
                    distance = fabs(conductingHeight - dimension) / dimension;
                    break;
                }
            case WireType::FOIL:
                {
                    if (!wire.get_conducting_width()) {
                        throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Missing conducting width in foil wire");
                    }
                    auto conductingWidth = resolve_dimensional_values(wire.get_conducting_width().value());
                    distance = fabs(conductingWidth - dimension) / dimension;
                    break;
                }
            default:
                throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Unknown type of wire");
        }

        if (distance < minimumDistance) {
            found = true;
            possibleWires.clear();
            minimumDistance = distance;
            chosenWire = wire;
        }
        else if (distance == minimumDistance) {
            possibleWires.push_back(&wire);
        }
    }

    if (!found) {
        throw WireNotFoundException(WireNotFoundException::Reason{}, "No catalogue wire has a dimension of " +
                                    format_quantity(dimension, "m") + " with the requested type, standard and coating. "
                                    "Choose another size, or relax the type, standard or coating");
    }

    double minimumOuterDimension = DBL_MAX;
    if (!possibleWires.empty()) {
        // The wire that set the current minimum distance is not in possibleWires,
        // so seed the tie-break with its outer dimension or it would always lose
        Wire chosenCopy = chosenWire;
        minimumOuterDimension = chosenCopy.get_maximum_outer_dimension();
    }

    for (const Wire* wirePtr : possibleWires) {
        Wire wireCopy = *wirePtr;  // get_maximum_outer_dimension is non-const
        double dim = wireCopy.get_maximum_outer_dimension();
        if (minimumOuterDimension > dim) {
            minimumOuterDimension = dim;
            chosenWire = wireCopy;
        }
    }

    if (obfuscate) {
        chosenWire.set_name(std::nullopt);
        chosenWire.set_coating(std::nullopt);
    }

    return chosenWire;
}

Bobbin find_bobbin_by_name(std::string name) {
    if (bobbinDatabase.empty()) {
        load_bobbins();
    }
    if (bobbinDatabase.count(name)) {
        return bobbinDatabase[name];
    }
    if (name == "basic" || name == "Basic" || name == "Dummy" || name == "None") {
        // Documented sentinel names: an unresolved placeholder bobbin that
        // magnetic_autocomplete later replaces with a quick bobbin built from
        // the core (it has neither functional nor processed description)
        return json::parse("{}");
    }
    throw InvalidInputException(ErrorCode::MISSING_DATA, "Bobbin not found in database: " + name);
}

InsulationMaterial find_insulation_material_by_name(std::string name) {
    if (insulationMaterialDatabase.empty()) {
        load_insulation_materials();
    }
    if (insulationMaterialDatabase.count(name)) {
        return insulationMaterialDatabase[name];
    }
    else {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Insulation material not found in database: " + name);
    }
}

WireMaterial find_wire_material_by_name(std::string name) {
    if (wireMaterialDatabase.empty()) {
        load_wire_materials();
    }
    if (wireMaterialDatabase.count(name)) {
        return wireMaterialDatabase[name];
    }
    else {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Wire material not found in database: " + name);
    }
}

std::pair<MAS::CoreShape, double> find_closest_core_shape(std::vector<std::string> coreShapeCandidates, MagneticCoreSearchElement magneticCoreSearchElement) {
    double lowestError = DBL_MAX;
    MAS::CoreShape lowestErrorCoreShape;

    for (auto candidate : coreShapeCandidates) {
        auto coreShape = OpenMagnetics::find_core_shape_by_name(candidate);
        double error = 0;
        if (magneticCoreSearchElement.get_area_product()) {
            error += OpenMagnetics::get_error_by_area_product(coreShape, magneticCoreSearchElement.get_area_product().value());
        }
        if (magneticCoreSearchElement.get_winding_window_area()) {
            error += OpenMagnetics::get_error_by_winding_window_area(coreShape, magneticCoreSearchElement.get_winding_window_area().value());
        }
        if (magneticCoreSearchElement.get_winding_width() && magneticCoreSearchElement.get_winding_height()) {
            error += OpenMagnetics::get_error_by_winding_window_dimensions(coreShape, magneticCoreSearchElement.get_winding_width().value(), magneticCoreSearchElement.get_winding_height().value());
        }
        if (magneticCoreSearchElement.get_effective_length() && magneticCoreSearchElement.get_effective_area() && magneticCoreSearchElement.get_effective_volume()) {
            error += OpenMagnetics::get_error_by_effective_parameters(coreShape, magneticCoreSearchElement.get_effective_length().value(), magneticCoreSearchElement.get_effective_area().value(), magneticCoreSearchElement.get_effective_volume().value());
        }

        if (error < lowestError) {
            lowestError = error;
            lowestErrorCoreShape = coreShape;
        }
    }

    return {lowestErrorCoreShape, lowestError};
}

double get_error_by_winding_window_perimeter(CoreShape shape, double desiredPerimeter) {
    auto corePiece = CorePiece::factory(shape);
    auto mainColumn = corePiece->get_columns()[0];
    double perimeter;
    if (mainColumn.get_shape() == ColumnShape::RECTANGULAR || mainColumn.get_shape() == ColumnShape::IRREGULAR) {
        perimeter = 2 * (mainColumn.get_width() + mainColumn.get_depth());
    }
    else if (mainColumn.get_shape() == ColumnShape::ROUND) {
        perimeter = std::numbers::pi * mainColumn.get_width();
    }
    else if (mainColumn.get_shape() == ColumnShape::OBLONG) {
        perimeter = std::numbers::pi * mainColumn.get_width() + 2 * (mainColumn.get_depth() - mainColumn.get_width());
    }
    else {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Unsupported column shape");
    }

    double error = fabs(perimeter - desiredPerimeter) / desiredPerimeter;
    return error;
}

CoreShape find_core_shape_by_winding_window_perimeter(double desiredPerimeter, std::optional<CoreShapeFamily> family) {
    if (coreShapeDatabase.empty()) {
        load_core_shapes();
    }

    double minimumError = DBL_MAX;
    CoreShape closestShape;
    for (auto [name, shape] : coreShapeDatabase) {
        // UI and PQI stay out of the shape-SEARCH helpers even though both now have geometry
        // (ABT #274/#275): these feed core SELECTION, and MAS holds 0 cores for either family, so
        // returning one yields a shape no core can be built from. Revisit when cores are added.
        if (shape.get_family() != CoreShapeFamily::UT && shape.get_family() != CoreShapeFamily::PQI
            && shape.get_family() != CoreShapeFamily::UI && shape.get_family() != CoreShapeFamily::DRUM
            && shape.get_family() != CoreShapeFamily::ROD) {
            if (family) {
                if (family.value() != shape.get_family()) {
                    continue;
                }
            }
            auto error = get_error_by_winding_window_perimeter(shape, desiredPerimeter);

            if (error < minimumError) {
                minimumError = error;
                closestShape = shape;
            }
        }
    }
    return closestShape;
}
double get_error_by_area_product(CoreShape shape, double desiredAreaProduct) {
    Core core(shape);
    core.process_data();
    auto mainColumn = core.get_columns()[0];
    auto columnArea = mainColumn.get_area();
    auto windingWindow = core.get_winding_window();
    if (!windingWindow.get_area()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Column area is missing");
    }
    auto windingWindowArea = windingWindow.get_area().value();
    double areaProduct = columnArea * windingWindowArea;

    double error = fabs(areaProduct - desiredAreaProduct) / desiredAreaProduct;
    return error;
}

CoreShape find_core_shape_by_area_product(double desiredAreaProduct, std::optional<CoreShapeFamily> family) {
    if (coreShapeDatabase.empty()) {
        load_core_shapes();
    }

    double minimumError = DBL_MAX;
    CoreShape closestShape;
    for (auto [name, shape] : coreShapeDatabase) {
        // UI and PQI stay out of the shape-SEARCH helpers even though UI now has geometry
        // (ABT #274): these feed core selection, and MAS holds 0 cores for either family, so
        // returning one yields a shape no core can be built from. Letting UI in re-pointed
        // Test_Find_By_Perimeter away from UR 46/21/11. Revisit when UI cores are added.
        if (shape.get_family() != CoreShapeFamily::UT && shape.get_family() != CoreShapeFamily::PQI
            && shape.get_family() != CoreShapeFamily::UI && shape.get_family() != CoreShapeFamily::DRUM
            && shape.get_family() != CoreShapeFamily::ROD) {
            if (family) {
                if (family.value() != shape.get_family()) {
                    continue;
                }
            }
            auto error = get_error_by_area_product(shape, desiredAreaProduct);
            if (error < minimumError) {
                minimumError = error;
                closestShape = shape;
            }
        }
    }
    return closestShape;
}

double get_error_by_winding_window_area(CoreShape shape, double desiredWindingWindowArea) {
    Core core(shape);
    core.process_data();
    auto windingWindow = core.get_winding_window();
    if (!windingWindow.get_area()) {
        throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Column area is missing");
    }
    auto windingWindowArea = windingWindow.get_area().value();

    double error = fabs(windingWindowArea - desiredWindingWindowArea) / desiredWindingWindowArea;
    return error;
}

CoreShape find_core_shape_by_winding_window_area(double desiredWindingWindowArea, std::optional<CoreShapeFamily> family) {
    if (coreShapeDatabase.empty()) {
        load_core_shapes();
    }

    double minimumError = DBL_MAX;
    CoreShape closestShape;
    for (auto [name, shape] : coreShapeDatabase) {
        // UI and PQI stay out of the shape-SEARCH helpers even though UI now has geometry
        // (ABT #274): these feed core selection, and MAS holds 0 cores for either family, so
        // returning one yields a shape no core can be built from. Letting UI in re-pointed
        // Test_Find_By_Perimeter away from UR 46/21/11. Revisit when UI cores are added.
        if (shape.get_family() != CoreShapeFamily::UT && shape.get_family() != CoreShapeFamily::PQI
            && shape.get_family() != CoreShapeFamily::UI && shape.get_family() != CoreShapeFamily::DRUM
            && shape.get_family() != CoreShapeFamily::ROD) {
            if (family) {
                if (family.value() != shape.get_family()) {
                    continue;
                }
            }

            auto error = get_error_by_winding_window_area(shape, desiredWindingWindowArea);
            if (error < minimumError) {
                minimumError = error;
                closestShape = shape;
            }
        }
    }
    return closestShape;
}

double get_error_by_winding_window_dimensions(CoreShape shape, double desiredWidthOrRadius, double desiredHeight) {
    Core core(shape);
    core.process_data();
    auto windingWindow = core.get_winding_window();
    auto errors = std::vector<double>(2, 0);
    if (windingWindow.get_width()) {
        auto windingWindowWidth = windingWindow.get_width().value();
        errors[0] = fabs(windingWindowWidth - desiredWidthOrRadius) / desiredWidthOrRadius;
    }
    if (windingWindow.get_radial_height()) {
        auto windingWindowRadialHeight = windingWindow.get_radial_height().value();
        errors[0] = fabs(windingWindowRadialHeight - desiredWidthOrRadius) / desiredWidthOrRadius;
    }
    if (windingWindow.get_height()) {
        auto windingWindowHeight = windingWindow.get_height().value();
        errors[1] = fabs(windingWindowHeight - desiredHeight) / desiredHeight;
    }

    double error = sqrt(pow(errors[0], 2) + pow(errors[1], 2));
    return error;
}

CoreShape find_core_shape_by_winding_window_dimensions(double desiredWidthOrRadius, double desiredHeight, std::optional<CoreShapeFamily> family) {
    if (coreShapeDatabase.empty()) {
        load_core_shapes();
    }

    double minimumError = DBL_MAX;
    CoreShape closestShape;
    for (auto [name, shape] : coreShapeDatabase) {
        // UI and PQI stay out of the shape-SEARCH helpers even though UI now has geometry
        // (ABT #274): these feed core selection, and MAS holds 0 cores for either family, so
        // returning one yields a shape no core can be built from. Letting UI in re-pointed
        // Test_Find_By_Perimeter away from UR 46/21/11. Revisit when UI cores are added.
        if (shape.get_family() != CoreShapeFamily::UT && shape.get_family() != CoreShapeFamily::PQI
            && shape.get_family() != CoreShapeFamily::UI && shape.get_family() != CoreShapeFamily::DRUM
            && shape.get_family() != CoreShapeFamily::ROD) {
            if (family) {
                if (family.value() != shape.get_family()) {
                    continue;
                }
            }

            auto error = get_error_by_winding_window_dimensions(shape, desiredWidthOrRadius, desiredHeight);
            if (error < minimumError) {
                minimumError = error;
                closestShape = shape;
            }
        }
    }
    return closestShape;
}

double get_error_by_effective_parameters(CoreShape shape, double desiredEffectiveLength, double desiredEffectiveArea, double desiredEffectiveVolume) {
    Core core(shape);
    core.process_data();
    auto effectiveLength = core.get_effective_length();
    auto effectiveArea = core.get_effective_area();
    auto effectiveVolume = core.get_effective_volume();
    auto errors = std::vector<double>(3, 0);
    errors[0] = fabs(effectiveLength - desiredEffectiveLength) / desiredEffectiveLength;
    errors[1] = fabs(effectiveArea - desiredEffectiveArea) / desiredEffectiveArea;
    errors[2] = fabs(effectiveVolume - desiredEffectiveVolume) / desiredEffectiveVolume;

    double error = sqrt(pow(errors[0], 2) + pow(errors[1], 2) + pow(errors[2], 2));
    return error;
}

CoreShape find_core_shape_by_effective_parameters(double desiredEffectiveLength, double desiredEffectiveArea, double desiredEffectiveVolume, std::optional<CoreShapeFamily> family) {
    if (coreShapeDatabase.empty()) {
        load_core_shapes();
    }

    double minimumError = DBL_MAX;
    CoreShape closestShape;
    for (auto [name, shape] : coreShapeDatabase) {
        // UI and PQI stay out of the shape-SEARCH helpers even though UI now has geometry
        // (ABT #274): these feed core selection, and MAS holds 0 cores for either family, so
        // returning one yields a shape no core can be built from. Letting UI in re-pointed
        // Test_Find_By_Perimeter away from UR 46/21/11. Revisit when UI cores are added.
        if (shape.get_family() != CoreShapeFamily::UT && shape.get_family() != CoreShapeFamily::PQI
            && shape.get_family() != CoreShapeFamily::UI && shape.get_family() != CoreShapeFamily::DRUM
            && shape.get_family() != CoreShapeFamily::ROD) {
            if (family) {
                if (family.value() != shape.get_family()) {
                    continue;
                }
            }

            auto error = get_error_by_effective_parameters(shape, desiredEffectiveLength, desiredEffectiveArea, desiredEffectiveVolume);
            if (error < minimumError) {
                minimumError = error;
                closestShape = shape;
            }
        }
    }
    return closestShape;
}


bool check_requirement(DimensionWithTolerance requirement, double value){
    // A bound is INCLUSIVE unless the requirement says otherwise: MAS carries
    // excludeMinimum / excludeMaximum for an open bound. The one-sided branches
    // used to be strict (value > minimum, value < maximum) while every two-sided
    // branch was inclusive — so a value exactly AT a maximum-only requirement
    // failed. NumberTurns aims a maximum-only turns ratio (a ceiling, e.g. the
    // Weinberg's secondaries, "<= 0.5") exactly at that maximum, realised it
    // exactly, and was rejected every time: "NumberTurns did not converge" for
    // every core, and no core could be advised.
    const bool excludeMinimum = requirement.get_exclude_minimum().value_or(false);
    const bool excludeMaximum = requirement.get_exclude_maximum().value_or(false);
    auto aboveMinimum = [&](double minimum) { return excludeMinimum ? value > minimum : value >= minimum; };
    auto belowMaximum = [&](double maximum) { return excludeMaximum ? value < maximum : value <= maximum; };

    if (requirement.get_minimum() && requirement.get_maximum()) {
        if (requirement.get_maximum().value() < requirement.get_minimum().value()) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Minimum requirement cannot be larger than maximum");
        }
        if (requirement.get_nominal()) {
            if (requirement.get_maximum().value() < requirement.get_nominal().value()) {
                throw InvalidInputException(ErrorCode::INVALID_INPUT, "Nominal requirement cannot be larger than maximum");
            }
        }
        return aboveMinimum(requirement.get_minimum().value()) && belowMaximum(requirement.get_maximum().value());
    }
    else if (!requirement.get_minimum() && requirement.get_nominal() && requirement.get_maximum()) {
        if (requirement.get_maximum().value() < requirement.get_nominal().value()) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Nominal requirement cannot be larger than maximum");
        }
        return requirement.get_nominal().value() <= value && belowMaximum(requirement.get_maximum().value());
    }
    else if (requirement.get_minimum() && requirement.get_nominal() && !requirement.get_maximum()) {
        if (requirement.get_nominal().value() < requirement.get_minimum().value()) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT, "Minimum requirement cannot be larger than nominal");
        }
        return aboveMinimum(requirement.get_minimum().value()) && value <= requirement.get_nominal().value();
    }
    else if (!requirement.get_minimum() && requirement.get_nominal() && !requirement.get_maximum()) {
        return requirement.get_nominal().value() * (1 - defaults.magnetizingInductanceThresholdValidity) <= value &&
        value <= requirement.get_nominal().value() * (1 + defaults.magnetizingInductanceThresholdValidity);
    }
    else if (requirement.get_minimum() && !requirement.get_nominal() && !requirement.get_maximum()) {
        return aboveMinimum(requirement.get_minimum().value());
    }
    else if (!requirement.get_minimum() && !requirement.get_nominal() && requirement.get_maximum()) {
        return belowMaximum(requirement.get_maximum().value());
    }

    return false;
}

double roundFloat(double value, int64_t decimals) {
    return round(value * pow(10, decimals)) / pow(10, decimals);
}

CoreShape flatten_dimensions(CoreShape shape) {
    CoreShape flattenedShape(shape);
    std::map<std::string, Dimension> dimensions = shape.get_dimensions().value();
    std::map<std::string, Dimension> flattenedDimensions;
    for (auto& dimension : dimensions) {
        double value = resolve_dimensional_values(dimension.second);
        flattenedDimensions[dimension.first] = value;
    }
    flattenedShape.set_dimensions(flattenedDimensions);
    return flattenedShape;
}

double round_post_lateral_leg_aperture(const std::map<std::string, double>& dimensions) {
    for (const std::string key : {"C", "E"}) {
        if (!dimensions.contains(key) || !(dimensions.at(key) > 0)) {
            throw InvalidInputException(ErrorCode::INVALID_CORE_DATA,
                                        "round_post_lateral_leg_aperture: the shape states no positive dimension " + key);
        }
    }
    const auto g = dimensions.find("G");
    if (g != dimensions.end() && g->second > 0) {
        return g->second / 2;
    }
    return dimensions.at("E") / 2 * cos(asin(dimensions.at("C") / dimensions.at("E")));
}

std::map<std::string, double> flatten_dimensions(std::map<std::string, Dimension> dimensions) {
    std::map<std::string, double> flattenedDimensions;
    for (auto& dimension : dimensions) {
        double value = resolve_dimensional_values(dimension.second);
        flattenedDimensions[dimension.first] = value;
    }
    return flattenedDimensions;
}

bool check_collisions(std::map<std::string, std::vector<double>> dimensionsByName, std::map<std::string, std::vector<double>> coordinatesByName, bool roundWindingWinw){
    for (auto& leftDimension : dimensionsByName) {
        std::string leftName = leftDimension.first;
        std::vector<double> leftDimensions = leftDimension.second;
        std::vector<double> leftCoordinates = coordinatesByName[leftName];
        for (auto& rightDimension : dimensionsByName) {
            std::string rightName = rightDimension.first;
            if (rightName == leftName) {
                continue;
            }
            std::vector<double> rightDimensions = rightDimension.second;
            std::vector<double> rightCoordinates = coordinatesByName[rightName];
            double distanceBetweenCenters = roundFloat(sqrt(pow(fabs(leftCoordinates[0] - rightCoordinates[0]), 2) + pow(fabs(leftCoordinates[1] - rightCoordinates[1]), 2)), 9);

            if (roundWindingWinw) {
                if (distanceBetweenCenters - roundFloat(leftDimensions[0] / 2 + rightDimensions[0] / 2, 9) < -1e-8) {
                    std::cerr << "leftName: " << leftName << std::endl;
                    std::cerr << "rightName: " << rightName << std::endl;
                    std::cerr << "distanceBetweenCenters: " << distanceBetweenCenters << std::endl;
                    std::cerr << "(distanceBetweenCenters - roundFloat(leftDimensions[0] / 2 + rightDimensions[0] / 2, 9)): " << (distanceBetweenCenters - roundFloat(leftDimensions[0] / 2 + rightDimensions[0] / 2, 9)) << std::endl;
                    std::cerr << "(leftDimensions[0] / 2 + rightDimensions[0] / 2): " << (leftDimensions[0] / 2 + rightDimensions[0] / 2) << std::endl;
                    return true;
                }
            }
            else {
                // Require the overlap to exceed a small tolerance on BOTH axes, mirroring the
                // round-window branch above (which already uses < -1e-8). Turns wound tightly sit
                // at pitch == wire diameter, i.e. exactly tangent; the pitch and the turn dimension
                // are resolved through slightly different roundings, so a strict "<" flags tangent
                // turns as colliding on sub-nanometre (~1e-9 m) differences. 1e-8 m = 10 nm is far
                // below any real manufacturing/geometry scale, so it only discards tangency noise.
                double overlapX = roundFloat(leftDimensions[0] / 2 + rightDimensions[0] / 2, 9) - roundFloat(fabs(leftCoordinates[0] - rightCoordinates[0]), 9);
                double overlapY = roundFloat(leftDimensions[1] / 2 + rightDimensions[1] / 2, 9) - roundFloat(fabs(leftCoordinates[1] - rightCoordinates[1]), 9);
                if (overlapX > 1e-8 && overlapY > 1e-8) {
                    std::cerr << "leftName: " << leftName << std::endl;
                    std::cerr << "rightName: " << rightName << std::endl;
                    std::cerr << "roundFloat(fabs(leftCoordinates[0] - rightCoordinates[0]), 9): " << roundFloat(fabs(leftCoordinates[0] - rightCoordinates[0]), 9) << std::endl;
                    std::cerr << "roundFloat(leftDimensions[0] / 2 + rightDimensions[0] / 2, 9): " << roundFloat(leftDimensions[0] / 2 + rightDimensions[0] / 2, 9) << std::endl;
                    std::cerr << "roundFloat(fabs(leftCoordinates[1] - rightCoordinates[1]), 9): " << roundFloat(fabs(leftCoordinates[1] - rightCoordinates[1]), 9) << std::endl;
                    std::cerr << "roundFloat(leftDimensions[1] / 2 + rightDimensions[1] / 2, 9): " << roundFloat(leftDimensions[1] / 2 + rightDimensions[1] / 2, 9) << std::endl;
                    return true;
                }
            }
        }
    }
    return false;
}

// ============================================================================
// Fast Real-Valued Bessel Functions with Asymptotic Approximations
// ============================================================================
// These are optimized for speed over the complex-valued versions.
// For large arguments, asymptotic expansions are used instead of series.
// Accuracy is ~1e-6 relative error for all x > 0.

// Pre-computed coefficients for polynomial approximations
namespace {
    constexpr double pi = 3.14159265358979323846;
    
    // Chebyshev polynomial coefficients for J0(x), x in [0, 8]
    // Based on Abramowitz & Stegun approximations
    constexpr double J0_coeff[] = {
        1.0, -2.2499997, 1.2656208, -0.3163866, 0.0444479, -0.0039444, 0.0002100
    };
    
    // Chebyshev polynomial coefficients for J1(x), x in [0, 8]
    constexpr double J1_coeff[] = {
        0.5, -0.56249985, 0.21093573, -0.03954289, 0.00443319, -0.00031761, 0.00001109
    };
}

double bessel_j0_fast(double x) {
    if (x < 0) x = -x;  // J0 is even
    
    if (x < 8.0) {
        // Polynomial approximation for small x
        double y = x * x;
        double result = J0_coeff[6];
        for (int i = 5; i >= 0; --i) {
            result = result * y + J0_coeff[i];
        }
        return result;
    } else {
        // Asymptotic expansion for large x
        // J0(x) ~ sqrt(2/(pi*x)) * cos(x - pi/4)
        double y = 8.0 / x;
        double y2 = y * y;
        double theta = x - 0.785398163397448;  // x - pi/4
        
        // P0 and Q0 polynomials for the asymptotic expansion
        double P0 = 1.0 - 0.1098628627e-2 * y2 + 0.2734510407e-4 * y2 * y2 
                    - 0.2073370639e-5 * y2 * y2 * y2;
        double Q0 = -0.1562499995e-1 * y + 0.1430488765e-3 * y * y2 
                    - 0.6911147651e-5 * y * y2 * y2;
        
        double factor = std::sqrt(0.636619772367581 / x);  // sqrt(2/(pi*x))
        return factor * (P0 * std::cos(theta) - Q0 * std::sin(theta));
    }
}

double bessel_j1_fast(double x) {
    double sign = 1.0;
    if (x < 0) { x = -x; sign = -1.0; }  // J1 is odd
    
    if (x < 8.0) {
        // Polynomial approximation for small x
        double y = x * x;
        double result = J1_coeff[6];
        for (int i = 5; i >= 0; --i) {
            result = result * y + J1_coeff[i];
        }
        return sign * x * result;
    } else {
        // Asymptotic expansion for large x
        // J1(x) ~ sqrt(2/(pi*x)) * cos(x - 3*pi/4)
        double y = 8.0 / x;
        double y2 = y * y;
        double theta = x - 2.356194490192345;  // x - 3*pi/4
        
        // P1 and Q1 polynomials
        double P1 = 1.0 + 0.183105e-2 * y2 - 0.3516396496e-4 * y2 * y2 
                    + 0.2457520174e-5 * y2 * y2 * y2;
        double Q1 = 0.04687499995 * y - 0.2002690873e-3 * y * y2 
                    + 0.8449199096e-5 * y * y2 * y2;
        
        double factor = std::sqrt(0.636619772367581 / x);
        return sign * factor * (P1 * std::cos(theta) - Q1 * std::sin(theta));
    }
}

double bessel_y0_fast(double x) {
    if (x <= 0) {
        return -std::numeric_limits<double>::infinity();  // Y0(0) = -inf, Y0(x<0) undefined
    }
    
    if (x < 8.0) {
        // For small x, Y0(x) = (2/pi) * J0(x) * ln(x/2) + polynomial
        double y = x * x;
        double J0 = bessel_j0_fast(x);
        double log_term = 0.636619772367581 * J0 * std::log(x / 2.0);  // 2/pi = 0.6366...
        
        // Polynomial part
        double poly = 0.36746691 + 0.60559366 * y - 0.74350384 * y * y 
                     + 0.25300117 * y * y * y - 0.04261214 * y * y * y * y
                     + 0.00427916 * y * y * y * y * y - 0.00024846 * y * y * y * y * y * y;
        
        return log_term + poly;
    } else {
        // Asymptotic expansion for large x
        // Y0(x) ~ sqrt(2/(pi*x)) * sin(x - pi/4)
        double y = 8.0 / x;
        double y2 = y * y;
        double theta = x - 0.785398163397448;  // x - pi/4
        
        double P0 = 1.0 - 0.1098628627e-2 * y2 + 0.2734510407e-4 * y2 * y2;
        double Q0 = -0.1562499995e-1 * y + 0.1430488765e-3 * y * y2;
        
        double factor = std::sqrt(0.636619772367581 / x);
        return factor * (P0 * std::sin(theta) + Q0 * std::cos(theta));
    }
}

double bessel_y1_fast(double x) {
    if (x <= 0) {
        return -std::numeric_limits<double>::infinity();
    }
    
    if (x < 8.0) {
        // For small x, Y1(x) = (2/pi) * J1(x) * ln(x/2) - 1/(pi*x) + polynomial
        double y = x * x;
        double J1 = bessel_j1_fast(x);
        double log_term = 0.636619772367581 * J1 * std::log(x / 2.0);
        double inv_term = -0.636619772367581 / x;
        
        // Polynomial correction (simplified)
        double poly = x * (0.073735577 - 0.00176182 * y + 0.0000374 * y * y);
        
        return log_term + inv_term + poly;
    } else {
        // Asymptotic expansion for large x
        // Y1(x) ~ sqrt(2/(pi*x)) * sin(x - 3*pi/4)
        double y = 8.0 / x;
        double y2 = y * y;
        double theta = x - 2.356194490192345;  // x - 3*pi/4
        
        double P1 = 1.0 + 0.183105e-2 * y2 - 0.3516396496e-4 * y2 * y2;
        double Q1 = 0.04687499995 * y - 0.2002690873e-3 * y * y2;
        
        double factor = std::sqrt(0.636619772367581 / x);
        return factor * (P1 * std::sin(theta) + Q1 * std::cos(theta));
    }
}

std::complex<double> modified_bessel_first_kind(double order, std::complex<double> z) {
    // Check for invalid input
    if (!std::isfinite(z.real()) || !std::isfinite(z.imag())) {
        return std::complex<double>(0.0, 0.0);
    }
    
    // ABT #1130: this had the same defect as bessel_first_kind (ABT #1127). The terms were
    // formed as pow(aux, k) / (tgammaf(k+1) * tgammaf(order+k+1)) and the loop broke as soon
    // as that divider overflowed. tgammaf is SINGLE precision, so the PRODUCT of the two
    // factorials passes 3.4e38 around k = 21 for order 0, REGARDLESS of the argument. Every
    // term of I_n is positive, so the sum only grows and truncating it always returns a
    // number that is too small. Measured against mpmath: the old code returned 97.8% of
    // I_0(30) and 11.2% of I_0(50) -- once |z| is past ~23 the cut lands on the rising terms
    // and the answer is not I_n(z) at all. Its one hot path was shielded by
    // modified_bessel_ratio_I1_I0 switching to an asymptotic expansion above |z| = 20, so
    // nothing observable was wrong -- but any new caller reaching here with a large argument
    // got silently wrong numbers and no error.
    //
    // Same fix as the sibling: build each term from the previous one by recurrence, so no
    // factorial is ever formed and nothing overflows, and gate the convergence test on
    // k > |z| so a small early term cannot stop a sum whose terms are still growing.
    std::complex<double> aux = 0.25 * z * z;
    std::complex<double> term = std::complex<double>(1.0 / std::tgamma(order + 1.0), 0.0);
    std::complex<double> sum = term;
    size_t limitK = 10000;
    for (size_t k = 0; k < limitK; ++k)
    {
        term *= aux / ((k + 1.0) * (order + k + 1.0));
        if (!std::isfinite(term.real()) || !std::isfinite(term.imag())) {
            break;
        }
        sum += term;
        if (k > std::abs(z) && std::abs(term) < std::abs(sum) * 0.0001){
            break;
        }
    }

    // Check if sum is valid before final multiplication
    if (!std::isfinite(sum.real()) || !std::isfinite(sum.imag())) {
        return std::complex<double>(0.0, 0.0);
    }
    
    auto scale = pow(0.5 * z, order);
    // Check if scale factor is valid
    if (!std::isfinite(scale.real()) || !std::isfinite(scale.imag())) {
        return std::complex<double>(0.0, 0.0);
    }
    
    auto bessel = sum * scale;
    
    // Final NaN check
    if (!std::isfinite(bessel.real()) || !std::isfinite(bessel.imag())) {
        return std::complex<double>(0.0, 0.0);
    }
    
    return bessel;
}

std::complex<double> bessel_first_kind(double order, std::complex<double> z) {
    // ABT #1127: the terms used to be formed as pow(aux, k) / (tgammaf(k+1) * tgammaf(order+k+1))
    // and the loop broke as soon as that divider overflowed. tgammaf is SINGLE precision, so it
    // reaches inf at 35! -- i.e. around k = 33..35 REGARDLESS of the argument. For |z| above
    // roughly 23 the series is still on its rising terms there, so the sum was truncated in the
    // middle of the peak and the returned value is not J_n(z) at all: it swings sign and then
    // settles on a wrong small number. Through the Kelvin functions that is what produced the
    // vertical notch in Sweeper::sweep_resistance_over_frequency (Ferreira's round-conductor
    // proximity factor went NEGATIVE around 30 MHz). It is the same defect that was already
    // diagnosed for the modified-Bessel sibling in modified_bessel_ratio_I1_I0 below.
    //
    // Build each term from the previous one by recurrence instead: no factorial is ever formed,
    // so nothing overflows and the loop can only end on real convergence. The convergence test
    // is additionally gated on k > |z| so that a small early term cannot stop the sum while the
    // terms are still growing.
    std::complex<double> aux = 0.25 * z * z;
    std::complex<double> term = std::complex<double>(1.0 / std::tgamma(order + 1.0), 0.0);
    std::complex<double> sum = term;
    size_t limitK = 10000;
    for (size_t k = 0; k < limitK; ++k)
    {
        term *= -aux / ((k + 1.0) * (order + k + 1.0));
        if (!std::isfinite(term.real()) || !std::isfinite(term.imag())) {
            break;
        }
        sum += term;
        if (k > std::abs(z) && std::abs(term) < std::abs(sum) * 0.0001){
            break;
        }
    }
    auto bessel = sum * pow(0.5 * z, order);
    return bessel;
}

/**
 * @brief Bessel function of the second kind (Neumann function) Y_n(z)
 * 
 * Computed using the relation:
 *   Y_n(z) = [J_n(z) * cos(n*pi) - J_{-n}(z)] / sin(n*pi)
 * 
 * For integer orders, we use the limiting form with logarithmic terms.
 * For non-integer orders, the formula is applied directly.
 */
std::complex<double> bessel_second_kind(double order, std::complex<double> z) {
    const double epsilon = 1e-10;
    
    // Check if order is close to an integer
    double nearestInt = std::round(order);
    bool isIntegerOrder = std::abs(order - nearestInt) < epsilon;
    
    if (isIntegerOrder) {
        int n = static_cast<int>(nearestInt);
        // For integer orders, use series expansion with logarithmic term
        // Y_n(z) = (2/pi) * J_n(z) * ln(z/2) - (1/pi) * sum terms
        
        std::complex<double> Jn = bessel_first_kind(n, z);
        std::complex<double> logTerm = (2.0 / std::numbers::pi) * Jn * std::log(z / 2.0);
        
        // Compute the negative power series part
        std::complex<double> negSum = 0.0;
        if (n > 0) {
            for (int k = 0; k < n; ++k) {
                double factorial_n_minus_k_minus_1 = tgamma(n - k);
                double factorial_k = tgamma(k + 1);
                negSum += factorial_n_minus_k_minus_1 / factorial_k * pow(z / 2.0, 2 * k - n);
            }
            negSum /= std::numbers::pi;
        }
        
        // Compute the positive power series part with digamma functions
        // Using harmonic number approximation for digamma
        auto harmonic = [](int m) -> double {
            double h = 0.0;
            for (int i = 1; i <= m; ++i) {
                h += 1.0 / i;
            }
            return h;
        };
        
        std::complex<double> posSum = 0.0;
        std::complex<double> aux = 0.25 * pow(z, 2);
        for (int k = 0; k < 100; ++k) {
            double factorial_k = tgamma(k + 1);
            double factorial_n_plus_k = tgamma(n + k + 1);
            if (std::isinf(factorial_n_plus_k)) break;
            
            double psi_k = harmonic(k) - 0.5772156649015329;  // Euler-Mascheroni
            double psi_n_plus_k = harmonic(n + k) - 0.5772156649015329;
            
            std::complex<double> term = pow(-1, k) * pow(aux, k) / (factorial_k * factorial_n_plus_k);
            term *= (psi_k + psi_n_plus_k);
            posSum += term;
            
            if (std::abs(term) < std::abs(posSum) * 1e-10) break;
        }
        posSum *= pow(z / 2.0, n) / std::numbers::pi;
        
        return logTerm - negSum - posSum;
    }
    else {
        // For non-integer orders: Y_v(z) = [J_v(z)*cos(v*pi) - J_{-v}(z)] / sin(v*pi)
        std::complex<double> Jv = bessel_first_kind(order, z);
        std::complex<double> Jmv = bessel_first_kind(-order, z);
        double cosTerm = std::cos(order * std::numbers::pi);
        double sinTerm = std::sin(order * std::numbers::pi);
        
        return (Jv * cosTerm - Jmv) / sinTerm;
    }
}

/**
 * @brief Modified Bessel function of the second kind K_n(z)
 * 
 * Computed using the relation:
 *   K_n(z) = (pi/2) * [I_{-n}(z) - I_n(z)] / sin(n*pi)
 * 
 * For integer orders, we use the limiting form.
 */
std::complex<double> modified_bessel_second_kind(double order, std::complex<double> z) {
    const double epsilon = 1e-10;
    
    // Check if order is close to an integer
    double nearestInt = std::round(order);
    bool isIntegerOrder = std::abs(order - nearestInt) < epsilon;
    
    if (isIntegerOrder) {
        int n = static_cast<int>(std::abs(nearestInt));
        
        // For integer orders, use series expansion
        // K_n(z) = (1/2) * (z/2)^{-n} * sum_{k=0}^{n-1} ...
        //        + (-1)^{n+1} * ln(z/2) * I_n(z)
        //        + (-1)^n * (1/2) * (z/2)^n * sum_{k=0}^{inf} ...
        
        std::complex<double> In = modified_bessel_first_kind(n, z);
        
        // Logarithmic term
        std::complex<double> logTerm = pow(-1, n + 1) * std::log(z / 2.0) * In;
        
        // First sum (negative powers)
        std::complex<double> negSum = 0.0;
        if (n > 0) {
            for (int k = 0; k < n; ++k) {
                double factorial_n_minus_k_minus_1 = tgamma(n - k);
                double factorial_k = tgamma(k + 1);
                negSum += pow(-1, k) * factorial_n_minus_k_minus_1 / factorial_k * pow(z / 2.0, 2 * k);
            }
            negSum *= 0.5 * pow(z / 2.0, -n);
        }
        
        // Second sum (positive powers) with digamma
        auto harmonic = [](int m) -> double {
            double h = 0.0;
            for (int i = 1; i <= m; ++i) {
                h += 1.0 / i;
            }
            return h;
        };
        
        std::complex<double> posSum = 0.0;
        std::complex<double> aux = 0.25 * pow(z, 2);
        for (int k = 0; k < 100; ++k) {
            double factorial_k = tgamma(k + 1);
            double factorial_n_plus_k = tgamma(n + k + 1);
            if (std::isinf(factorial_n_plus_k)) break;
            
            double psi_k = harmonic(k) - 0.5772156649015329;
            double psi_n_plus_k = harmonic(n + k) - 0.5772156649015329;
            
            std::complex<double> term = pow(aux, k) / (factorial_k * factorial_n_plus_k);
            term *= (psi_k + psi_n_plus_k);
            posSum += term;
            
            if (std::abs(term) < std::abs(posSum) * 1e-10) break;
        }
        posSum *= pow(-1, n) * 0.5 * pow(z / 2.0, n);
        
        return negSum + logTerm + posSum;
    }
    else {
        // For non-integer orders: K_v(z) = (pi/2) * [I_{-v}(z) - I_v(z)] / sin(v*pi)
        std::complex<double> Iv = modified_bessel_first_kind(order, z);
        std::complex<double> Imv = modified_bessel_first_kind(-order, z);
        double sinTerm = std::sin(order * std::numbers::pi);
        
        return (std::numbers::pi / 2.0) * (Imv - Iv) / sinTerm;
    }
}

double kelvin_function_real(double order, double x) {
    return bessel_first_kind(order, x * exp(3.0 / 4 * std::numbers::pi * std::complex<double>{0.0, 1.0})).real();
}

double kelvin_function_imaginary(double order, double x) {
    return bessel_first_kind(order, x * exp(3.0 / 4 * std::numbers::pi * std::complex<double>{0.0, 1.0})).imag();
}

double derivative_kelvin_function_real(double order, double x) {
    return (kelvin_function_real(order + 1.0, x) + kelvin_function_imaginary(order + 1.0, x)) / sqrt(2) + order / x * kelvin_function_real(order, x);
}

double derivative_kelvin_function_imaginary(double order, double x) {
    return (kelvin_function_imaginary(order + 1.0, x) - kelvin_function_real(order + 1.0, x)) / sqrt(2) + order / x * kelvin_function_imaginary(order, x);
}

IsolationSide get_isolation_side_from_index(size_t index) {
    auto orderedIsolationSide = static_cast<OrderedIsolationSide>(index);
    auto orderedIsolationSideString = to_string(orderedIsolationSide);
    IsolationSide isolationSide;
    from_json(orderedIsolationSideString, isolationSide);
    return isolationSide;
}

std::string get_isolation_side_name_from_index(size_t index) {
    auto isolationSide = get_isolation_side_from_index(index);
    std::string isolationSideString = to_string(isolationSide);
    std::transform(isolationSideString.begin(), isolationSideString.end(), isolationSideString.begin(), ::tolower);
    return isolationSideString;
}

std::vector<IsolationSide> get_ordered_isolation_sides() {
    std::vector<IsolationSide> orderedIsolationSides;
    for (size_t index = 0; index < magic_enum::enum_count<OrderedIsolationSide>(); ++index) {
        orderedIsolationSides.push_back(get_isolation_side_from_index(index));
    }
    return orderedIsolationSides;
}

double comp_ellint_1(double x) {
    double k;      // modulus
    double m;      // the parameter of the elliptic function m = modulus^2
    double a;      // arithmetic mean
    double g;      // geometric mean
    double a_old;  // previous arithmetic mean
    double g_old;  // previous geometric mean
    double two_n;  // power of 2

    if ( x == 0.0 ) { return M_PI_2;    }
    k = fabs(x);
    m = k * k;
    if ( m == 1.0 ) { return std::numeric_limits<double>::quiet_NaN();    }

    a = 1.0;
    g = sqrt(1.0 - m);
    two_n = 1.0;
    for (int i=0;i<100;i++) 
    {
        g_old = g;
        a_old = a;
        a = 0.5 * (g_old + a_old);
        g = g_old * a_old;
        two_n += two_n;
        if ( fabs(a_old - g_old) <= (a_old * DBL_EPSILON) ) break;
        g = sqrt(g);
    } 
    return std::numbers::pi / 2 / a;
}

double comp_ellint_2(double x) {
    double k;      // modulus
    double m;      // the parameter of the elliptic function m = modulus^2
    double a;      // arithmetic mean
    double g;      // geometric mean
    double a_old;  // previous arithmetic mean
    double g_old;  // previous geometric mean
    double two_n;  // power of 2
    double sum;

    if ( x == 0.0 ) { return M_PI_2;    }
    k = fabs(x);
    m = k * k;
    if ( m == 1.0 ) { return 1.0;    }

    a = 1.0;
    g = sqrt(1.0 - m);
    two_n = 1.0;
    sum = 2.0 - m;
    for (int i=0;i<100;i++) 
    {
        g_old = g;
        a_old = a;
        a = 0.5 * (g_old + a_old);
        g = g_old * a_old;
        two_n += two_n;
        sum -= two_n * (a * a - g);
        if ( fabs(a_old - g_old) <= (a_old * DBL_EPSILON) ) break;
        g = sqrt(g);
    } 
    return (std::numbers::pi / 4 / a) * sum;
}


double ceilFloat(double value, size_t decimals) {
    return std::ceil(value * pow(10, decimals)) / pow(10, decimals);
}


double floorFloat(double value, size_t decimals) {
    return std::floor(value * pow(10, decimals)) / pow(10, decimals);
}

std::string to_title_case(std::string text) {
    
    std::string titleText = "";

    size_t pos = 0;
    size_t pre_pos = 0;

    pos = text.find(' ', pre_pos);

    while (pos != std::string::npos)
    {
        std::string sub = "";

        sub = text.substr(pre_pos, (pos - pre_pos));

        if (pre_pos != pos)
        {
            sub = text.substr(pre_pos, (pos - pre_pos));
        }
        else 
        {
            sub = text.substr(pre_pos, 1);
        }
        
        sub[0] = std::toupper(sub[0]);
        titleText += sub + text[pos];

        if (pos < (text.length() - 1))
        {
            pre_pos = (pos + 1);
        }
        else
        {
            pre_pos = pos;
            break;
        }

        pos = text.find(' ', pre_pos);

    }

    std::string sub = text.substr(pre_pos, std::string::npos);
    sub[0] = std::toupper(sub[0]);
    titleText += sub;
    
    return titleText;
}

std::complex<double> modified_bessel_ratio_I1_I0(std::complex<double> z) {
    // This branch was introduced to dodge the truncated series in
    // modified_bessel_first_kind. That defect is fixed (ABT #1130), but the branch stays,
    // for a reason that is now the real one: above |z| ~ 20 the ASCENDING SERIES is
    // unusable for a COMPLEX argument however exactly it is summed. Its terms peak near
    // exp(|z|) while the sum is only exp(Re z), so on the ray these callers pass --
    // alpha = (1 + j) r / delta, arg = pi/4 -- the cancellation is exp(0.29 |z|) and eats
    // the mantissa. The asymptotic expansion
    //   I1(z)/I0(z) = 1 - 1/(2z) - 1/(8z^2) - ...
    // is the right tool there: measured against mpmath at 30 dps on that ray it agrees to
    // 1.7e-5 relative at |z| = 20 and 4.9e-6 at |z| = 30, which is under 0.001% on the skin
    // factor built from it.
    if (std::abs(z) < 20.0) {
        return modified_bessel_first_kind(1, z) / modified_bessel_first_kind(0, z);
    }
    // ...but only inside |arg z| < pi/2. Past that the subdominant exp(-z) branch takes over
    // and the expansion returns +1.02 where the true ratio is -0.99: plausible magnitude,
    // wrong sign. No caller goes there today (every one passes arg = pi/4), and neither tool
    // works there, so refuse rather than hand a future caller a number that looks fine.
    if (std::abs(std::arg(z)) >= std::numbers::pi / 2) {
        throw InvalidInputException(
            ErrorCode::INVALID_INPUT,
            "modified_bessel_ratio_I1_I0: |z| = " + std::to_string(std::abs(z)) + " with arg z = " +
            std::to_string(std::arg(z)) + " rad lies outside the sector where either the ascending "
            "series or the asymptotic expansion can be evaluated");
    }
    return std::complex<double>(1.0, 0) - 1.0 / (2.0 * z) - 1.0 / (8.0 * z * z);
}

double wound_distance_to_angle(double distance, double radius) {
    double angle = 2 * asin((distance / 2) / radius) * 180 / std::numbers::pi;
    if (std::isnan(angle)) {
        // DOCUMENTED CONVENTION: a chord can subtend at most 180 degrees, so 360
        // is an out-of-band "this distance does not fit on this circumference"
        // sentinel. Toroidal capacity math and adviser exploration rely on it to
        // reject candidates without exception-driven control flow.
        return 360;
    }
    return angle;
}

double angle_to_wound_distance(double angle, double radius) {
    return 2 * sin(angle / 2 / 180 * std::numbers::pi) * radius;
}

bool is_size_power_of_2(const std::vector<double>& data) {
    return data.size() > 0 && ((data.size() & (data.size() - 1)) == 0);
}

size_t round_up_size_to_power_of_2(const std::vector<double>& data) {
    return pow(2, ceil(log(data.size()) / log(2)));
}

size_t round_up_size_to_power_of_2(size_t size) {
    return pow(2, ceil(log(size) / log(2)));
}


std::vector<size_t> get_main_harmonic_indexes(OperatingPointExcitation excitation, double windingLossesHarmonicAmplitudeThreshold, std::string signal, std::optional<size_t> mainHarmonicIndex) {
    std::vector<size_t> mainHarmonicIndexes;
    double mainOrMaximumHarmonicAmplitudeTimesRootFrequency = 0;
    SignalDescriptor signalDescriptor;
    if (signal == "current") {
        if (!excitation.get_current()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing current");
        }
        signalDescriptor = excitation.get_current().value();
    }
    else if (signal == "voltage") {
        if (!excitation.get_voltage()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing voltage");
        }
        signalDescriptor = excitation.get_voltage().value();
    }
    else if (signal == "magnetizingCurrent") {
        if (!excitation.get_magnetizing_current()) {
            return mainHarmonicIndexes;
        }
        signalDescriptor = excitation.get_magnetizing_current().value();
    }
    else {
         throw InvalidInputException(ErrorCode::INVALID_INPUT, "Not supported harmonic common index extraction for " + signal);
    }
    if (!signalDescriptor.get_harmonics()) {
        if (!signalDescriptor.get_waveform()) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Missing harmonics");
        }
        double frequency = excitation.get_frequency();
        auto sampledWaveform = Inputs::calculate_sampled_waveform(signalDescriptor.get_waveform().value(), frequency);
        signalDescriptor.set_harmonics(Inputs::calculate_harmonics_data(signalDescriptor.get_waveform().value(), sampledWaveform, frequency));
    }
    auto harmonics = signalDescriptor.get_harmonics().value();
    size_t maximumCommonIndex = harmonics.get_amplitudes().size();
    if (!mainHarmonicIndex) {
        for (size_t harmonicIndex = 1; harmonicIndex < harmonics.get_amplitudes().size(); ++harmonicIndex) {
            mainOrMaximumHarmonicAmplitudeTimesRootFrequency = std::max(harmonics.get_amplitudes()[harmonicIndex] * sqrt(harmonics.get_frequencies()[harmonicIndex]), mainOrMaximumHarmonicAmplitudeTimesRootFrequency);
        }
    }
    else {
        mainOrMaximumHarmonicAmplitudeTimesRootFrequency = harmonics.get_amplitudes()[mainHarmonicIndex.value()] * sqrt(harmonics.get_frequencies()[mainHarmonicIndex.value()]);
    }

    if (mainOrMaximumHarmonicAmplitudeTimesRootFrequency == 0) {
        return mainHarmonicIndexes;
    }

    for (size_t harmonicIndex = 1; harmonicIndex < maximumCommonIndex; ++harmonicIndex) {

        if ((harmonics.get_amplitudes()[harmonicIndex] * sqrt(harmonics.get_frequencies()[harmonicIndex])) < mainOrMaximumHarmonicAmplitudeTimesRootFrequency * windingLossesHarmonicAmplitudeThreshold) {
            continue;
        }
        if (std::find(mainHarmonicIndexes.begin(), mainHarmonicIndexes.end(), harmonicIndex) == mainHarmonicIndexes.end()) {

            mainHarmonicIndexes.push_back(harmonicIndex);
        }
    }

    return mainHarmonicIndexes;
}

std::vector<size_t> get_main_harmonic_indexes(OperatingPoint operatingPoint, double windingLossesHarmonicAmplitudeThreshold, std::string signal, std::optional<size_t> mainHarmonicIndex) {
    std::vector<size_t> mainHarmonicIndexesInOperatingPoint;
    for (size_t windingIndex = 0; windingIndex < operatingPoint.get_excitations_per_winding().size(); ++windingIndex) {
        auto mainHarmonicIndexes = get_main_harmonic_indexes(operatingPoint.get_excitations_per_winding()[windingIndex], windingLossesHarmonicAmplitudeThreshold, signal, mainHarmonicIndex);

        for (auto index : mainHarmonicIndexes) {
            if (std::find(mainHarmonicIndexesInOperatingPoint.begin(), mainHarmonicIndexesInOperatingPoint.end(), index) == mainHarmonicIndexesInOperatingPoint.end()) {
                mainHarmonicIndexesInOperatingPoint.push_back(index);
            }
        }
    }

    return mainHarmonicIndexesInOperatingPoint;
}


bool is_same_harmonic_frequency(double frequency, double otherFrequency) {
    return std::abs(frequency - otherFrequency) <= harmonicFrequencyMatchRelativeTolerance * std::max(std::abs(frequency), std::abs(otherFrequency));
}

std::optional<size_t> find_harmonic_index(const Harmonics& harmonics, double frequency) {
    const auto& frequencies = harmonics.get_frequencies();
    for (size_t harmonicIndex = 0; harmonicIndex < frequencies.size(); ++harmonicIndex) {
        if (is_same_harmonic_frequency(frequencies[harmonicIndex], frequency)) {
            return harmonicIndex;
        }
    }
    return std::nullopt;
}

double calculate_winding_loss_harmonic_weight_factor(const Wire& wire, double effectiveNumberLayers, double frequency) {
    // Dowell's F_R = M' + (m^2 - 1) / 3 D' (Eq. 10), both terms from MKF's Dowell models: the skin model's M' and the
    // proximity model's D'. At the reference temperature, so every step of a calculation weighs alike whatever the
    // temperature it runs at; a harmonic's weight relative to another's moves little with it (delta ~ sqrt(rho)).
    const double temperature = defaults.ambientTemperature;
    double skinFactor = WindingSkinEffectLossesDowellModel().calculate_skin_factor(wire, frequency, temperature);
    double proximityFunction = WindingProximityEffectLossesDowellModel::calculate_proximity_function(wire, frequency, temperature);
    double factor = skinFactor + (effectiveNumberLayers * effectiveNumberLayers - 1) / 3 * proximityFunction;
    if (!std::isfinite(factor) || factor < 0) {
        throw NaNResultException("Winding-loss harmonic weight: F_R " + std::to_string(factor) + " at " + std::to_string(frequency) + " Hz");
    }
    return factor;
}

double calculate_winding_loss_harmonic_effective_number_layers(const Coil& coil, size_t windingIndex, const Wire& wire) {
    const auto& layers = mas_access::layers_description_ref(coil);
    if (!layers) {
        throw CoilNotProcessedException("Winding-loss harmonic selection: the coil has no layers description to weigh its harmonics with");
    }
    const auto& windingName = coil.get_functional_description()[windingIndex].get_name();
    double numberLayers = 0;
    for (const auto& layer : layers.value()) {
        if (layer.get_type() != ElectricalType::CONDUCTION) {
            continue;
        }
        for (const auto& partialWinding : layer.get_partial_windings()) {
            if (partialWinding.get_winding() == windingName) {
                numberLayers += 1;
                break;
            }
        }
    }
    if (numberLayers == 0) {
        throw CoilNotProcessedException("Winding-loss harmonic selection: winding " + windingName + " lies in no conduction layer");
    }
    if (wire.get_type() == WireType::LITZ) {
        if (!wire.get_number_conductors()) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA, "Winding-loss harmonic selection: litz wire of winding " + windingName + " has no number of strands");
        }
        numberLayers *= std::sqrt(static_cast<double>(wire.get_number_conductors().value()));
    }
    return numberLayers;
}

namespace {

// One winding's input to the harmonic selection, resolved as get_winding_loss_harmonic_frequencies always resolved it:
// its harmonics (listed, or computed from the waveform), and, from its first harmonic that carries loss, its wire and
// the effective number of layers Dowell's F_R weighs it with.
struct HarmonicSelectionWinding {
    std::optional<Harmonics> computedHarmonics;
    const Harmonics* harmonics = nullptr;
    std::optional<Wire> wire;
    double effectiveNumberLayers = 0;
    // What the weights read besides the harmonics and the layers, serialised for the memo (only when wire is set): the
    // resolved wire (type, conductor and strand dimensions) and its resolved conductor material (resistivity, permeability).
    std::string wireKey;
    std::string materialKey;
};

// Throws as the selection always threw, in the same order: the harmonics are read, then the wire and the layers are
// resolved at the first harmonic that carries loss.
HarmonicSelectionWinding resolve_harmonic_selection_winding(const Coil& coil, const OperatingPoint& operatingPoint, size_t windingIndex) {
    HarmonicSelectionWinding winding;
    const auto& excitation = operatingPoint.get_excitations_per_winding()[windingIndex];
    const auto& current = mas_access::current_ref(excitation);
    if (!current) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Winding-loss harmonic selection: winding " + std::to_string(windingIndex) + " has no current");
    }
    if (!mas_access::harmonics_ref(*current)) {
        if (!mas_access::waveform_ref(*current)) {
            throw InvalidInputException(ErrorCode::MISSING_DATA, "Winding-loss harmonic selection: winding " + std::to_string(windingIndex) + " has no current harmonics or waveform");
        }
        auto sampledWaveform = Inputs::calculate_sampled_waveform(current->get_waveform().value(), excitation.get_frequency());
        winding.computedHarmonics = Inputs::calculate_harmonics_data(current->get_waveform().value(), sampledWaveform, excitation.get_frequency());
    }
    winding.harmonics = winding.computedHarmonics ? &winding.computedHarmonics.value() : &mas_access::harmonics_ref(*current).value();
    const auto& amplitudes = winding.harmonics->get_amplitudes();
    const auto& frequencies = winding.harmonics->get_frequencies();
    if (amplitudes.size() != frequencies.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Winding-loss harmonic selection: winding " + std::to_string(windingIndex) + " lists " +
                                    std::to_string(amplitudes.size()) + " amplitudes and " + std::to_string(frequencies.size()) + " frequencies");
    }
    for (size_t harmonicIndex = 0; harmonicIndex < amplitudes.size(); ++harmonicIndex) {
        if (frequencies[harmonicIndex] <= 0 || amplitudes[harmonicIndex] == 0) {
            continue;
        }
        winding.wire = Coil::resolve_wire(coil.get_functional_description()[windingIndex]);
        winding.effectiveNumberLayers = calculate_winding_loss_harmonic_effective_number_layers(coil, windingIndex, winding.wire.value());
        break;
    }
    return winding;
}

// Each harmonic's weight I_h^2 F_R(f_h) as calculate_winding_loss_harmonic_weight_factor computes it, with the material
// and the conductor heights resolved once for all of the winding's frequencies.
void weigh_winding_harmonics(const HarmonicSelectionWinding& winding, std::vector<std::pair<double, double>>& weightAndFrequency, double& total) {
    const auto& amplitudes = winding.harmonics->get_amplitudes();
    const auto& frequencies = winding.harmonics->get_frequencies();
    const double temperature = defaults.ambientTemperature;
    std::optional<WireMaterial> material;
    double skinConductorHeight = 0;
    double proximityConductorHeight = 0;
    bool conductorHeightsResolved = false;
    for (size_t harmonicIndex = 0; harmonicIndex < amplitudes.size(); ++harmonicIndex) {
        if (frequencies[harmonicIndex] <= 0 || amplitudes[harmonicIndex] == 0) {
            continue;  // DC is ohmic; a harmonic without current carries no loss
        }
        const Wire& wire = winding.wire.value();
        const double frequency = frequencies[harmonicIndex];
        // calculate_skin_factor and calculate_proximity_function each resolve the material and compute the skin depth,
        // then their conductor height: the same steps, in that order, the material and the heights at the first frequency.
        if (!material) {
            material = wire.resolve_material();
        }
        double skinDepth = dowell_kernels::skin_depth_of_material(material.value(), frequency, temperature);
        if (!conductorHeightsResolved) {
            skinConductorHeight = dowell_kernels::skin_factor_conductor_height(wire);
        }
        double skinFactor = dowell_kernels::skin_factor_of_conductor(skinConductorHeight, skinDepth);
        if (!conductorHeightsResolved) {
            proximityConductorHeight = dowell_kernels::proximity_function_conductor_height(wire);
            conductorHeightsResolved = true;
        }
        double proximityFunction = dowell_kernels::proximity_function_of_conductor(proximityConductorHeight, skinDepth);
        double effectiveNumberLayers = winding.effectiveNumberLayers;
        double factor = skinFactor + (effectiveNumberLayers * effectiveNumberLayers - 1) / 3 * proximityFunction;
        if (!std::isfinite(factor) || factor < 0) {
            throw NaNResultException("Winding-loss harmonic weight: F_R " + std::to_string(factor) + " at " + std::to_string(frequency) + " Hz");
        }
        double weight = amplitudes[harmonicIndex] * amplitudes[harmonicIndex] * factor;
        weightAndFrequency.push_back({weight, frequency});
        total += weight;
    }
}

// Weighs one winding's harmonics and keeps them, heaviest first, until the rest carries at most the tolerance of its loss.
// keptSorted holds kept's values: a frequency matches a kept one only within harmonicFrequencyMatchRelativeTolerance of it,
// so only the kept frequencies in a window a little wider than that are tested, with is_same_harmonic_frequency itself.
void keep_winding_harmonics(const HarmonicSelectionWinding& winding, double tolerance, std::vector<double>& kept, std::multiset<double>& keptSorted) {
    std::vector<std::pair<double, double>> weightAndFrequency;
    double total = 0;
    weigh_winding_harmonics(winding, weightAndFrequency, total);
    // Descending weight; equal weights by ascending frequency, so the selection does not depend on the list's order.
    std::sort(weightAndFrequency.begin(), weightAndFrequency.end(), [](const auto& a, const auto& b) {
        return a.first != b.first ? a.first > b.first : a.second < b.second;
    });
    double keptWeight = 0;
    for (const auto& [weight, frequency] : weightAndFrequency) {
        if (total - keptWeight <= tolerance * total) {
            break;
        }
        keptWeight += weight;
        // Every weighed frequency is positive. is_same_harmonic_frequency(k, f) needs |k - f| <= 1e-9 max(k, f), so k lies in
        // [f (1 - 1e-9), f / (1 - 1e-9)], inside the window [f (1 - 4e-9), f (1 + 4e-9)] searched here.
        static_assert(harmonicFrequencyMatchRelativeTolerance <= 1e-9);
        bool matchesKept = false;
        for (auto candidate = keptSorted.lower_bound(frequency * (1 - 4 * harmonicFrequencyMatchRelativeTolerance));
             candidate != keptSorted.end() && *candidate <= frequency * (1 + 4 * harmonicFrequencyMatchRelativeTolerance); ++candidate) {
            if (is_same_harmonic_frequency(*candidate, frequency)) {
                matchesKept = true;
                break;
            }
        }
        if (!matchesKept) {
            kept.push_back(frequency);
            keptSorted.insert(frequency);
        }
    }
}

// The selection's memo (per thread). The selection is a pure function of the tolerance and, per winding, of its
// harmonics, its resolved wire and conductor material and its effective number of layers: the key holds all of them. It
// reads no Settings, and weighs at a constant reference temperature. A design evaluated at several temperatures, or
// several times by one loss solve, is selected once.
struct HarmonicSelectionMemoWinding {
    std::vector<double> amplitudes;
    std::vector<double> frequencies;
    bool weighed;
    std::string wireKey;
    std::string materialKey;
    double effectiveNumberLayers;
};
struct HarmonicSelectionMemoEntry {
    double tolerance;
    std::vector<HarmonicSelectionMemoWinding> windings;
    std::vector<double> kept;
};

bool harmonic_selection_memo_matches(const HarmonicSelectionMemoEntry& entry, double tolerance, const std::vector<HarmonicSelectionWinding>& windings) {
    if (entry.tolerance != tolerance || entry.windings.size() != windings.size()) {
        return false;
    }
    for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
        const auto& stored = entry.windings[windingIndex];
        const auto& winding = windings[windingIndex];
        if (stored.weighed != winding.wire.has_value()) {
            return false;
        }
        if (stored.weighed && (stored.effectiveNumberLayers != winding.effectiveNumberLayers || stored.wireKey != winding.wireKey ||
                               stored.materialKey != winding.materialKey)) {
            return false;
        }
        if (stored.amplitudes != winding.harmonics->get_amplitudes() || stored.frequencies != winding.harmonics->get_frequencies()) {
            return false;
        }
    }
    return true;
}

constexpr size_t harmonicSelectionMemoCapacity = 8;
thread_local std::vector<HarmonicSelectionMemoEntry> harmonicSelectionMemo;

}  // namespace

std::vector<double> get_winding_loss_harmonic_frequencies(const Coil& coil, const OperatingPoint& operatingPoint, double tolerance) {
    if (!std::isfinite(tolerance) || tolerance < 0 || tolerance >= 1) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Winding-loss harmonic selection: the tolerance is a loss share in [0, 1), got " + std::to_string(tolerance));
    }
    const auto& excitations = operatingPoint.get_excitations_per_winding();
    const size_t numberWindings = coil.get_functional_description().size();
    if (excitations.size() < numberWindings) {
        throw InvalidInputException(ErrorCode::MISSING_DATA, "Winding-loss harmonic selection: " + std::to_string(excitations.size()) +
                                    " excitations for a coil with " + std::to_string(numberWindings) + " windings");
    }
    // The memo's key: every winding resolved, its wire and material serialised. The selection resolves and weighs one
    // winding after the other, so a weight that throws comes before a later winding's resolution error. When building
    // the key throws, the selection runs unmemoised in that order, and throws (or returns) exactly as it always did.
    std::vector<HarmonicSelectionWinding> windings;
    bool keyed = true;
    try {
        windings.reserve(numberWindings);
        for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
            windings.push_back(resolve_harmonic_selection_winding(coil, operatingPoint, windingIndex));
            auto& winding = windings.back();
            if (winding.wire) {
                winding.wireKey = nlohmann::json(static_cast<const MAS::Wire&>(winding.wire.value())).dump();
                winding.materialKey = nlohmann::json(winding.wire->resolve_material()).dump();
            }
        }
    }
    catch (...) {
        keyed = false;
    }
    if (!keyed) {
        std::vector<double> kept;
        std::multiset<double> keptSorted;
        for (size_t windingIndex = 0; windingIndex < numberWindings; ++windingIndex) {
            keep_winding_harmonics(resolve_harmonic_selection_winding(coil, operatingPoint, windingIndex), tolerance, kept, keptSorted);
        }
        std::sort(kept.begin(), kept.end());
        return kept;
    }
    for (const auto& entry : harmonicSelectionMemo) {
        if (harmonic_selection_memo_matches(entry, tolerance, windings)) {
            return entry.kept;
        }
    }
    std::vector<double> kept;
    std::multiset<double> keptSorted;
    for (const auto& winding : windings) {
        keep_winding_harmonics(winding, tolerance, kept, keptSorted);
    }
    std::sort(kept.begin(), kept.end());
    HarmonicSelectionMemoEntry entry{tolerance, {}, kept};
    for (const auto& winding : windings) {
        entry.windings.push_back({winding.harmonics->get_amplitudes(), winding.harmonics->get_frequencies(), winding.wire.has_value(),
                                  winding.wireKey, winding.materialKey, winding.effectiveNumberLayers});
    }
    if (harmonicSelectionMemo.size() >= harmonicSelectionMemoCapacity) {
        harmonicSelectionMemo.erase(harmonicSelectionMemo.begin());
    }
    harmonicSelectionMemo.push_back(std::move(entry));
    return kept;
}

std::vector<size_t> get_operating_point_harmonic_indexes(OperatingPoint operatingPoint, double windingLossesHarmonicAmplitudeThreshold, std::optional<size_t> mainHarmonicIndex) {
    std::vector<size_t> commonHarmonicIndexes;
    auto currentCommonHarmonicIndexes = get_main_harmonic_indexes(operatingPoint, windingLossesHarmonicAmplitudeThreshold, "current", mainHarmonicIndex);
    auto voltageCommonHarmonicIndexes = get_main_harmonic_indexes(operatingPoint, windingLossesHarmonicAmplitudeThreshold, "voltage", mainHarmonicIndex);
    auto magnetizingCurrentCommonHarmonicIndexes = get_main_harmonic_indexes(operatingPoint, windingLossesHarmonicAmplitudeThreshold, "magnetizingCurrent", mainHarmonicIndex);

    for (auto index : currentCommonHarmonicIndexes) {
        if (std::find(commonHarmonicIndexes.begin(), commonHarmonicIndexes.end(), index) == commonHarmonicIndexes.end()) {
            commonHarmonicIndexes.push_back(index);
        }
    }
    for (auto index : voltageCommonHarmonicIndexes) {
        if (std::find(commonHarmonicIndexes.begin(), commonHarmonicIndexes.end(), index) == commonHarmonicIndexes.end()) {
            commonHarmonicIndexes.push_back(index);
        }
    }
    for (auto index : magnetizingCurrentCommonHarmonicIndexes) {
        if (std::find(commonHarmonicIndexes.begin(), commonHarmonicIndexes.end(), index) == commonHarmonicIndexes.end()) {
            commonHarmonicIndexes.push_back(index);
        }
    }
    return commonHarmonicIndexes;
}
std::vector<size_t> get_excitation_harmonic_indexes(OperatingPointExcitation excitation, double windingLossesHarmonicAmplitudeThreshold, std::optional<size_t> mainHarmonicIndex) {
    std::vector<size_t> commonHarmonicIndexes;
    auto currentCommonHarmonicIndexes = get_main_harmonic_indexes(excitation, windingLossesHarmonicAmplitudeThreshold, "current", mainHarmonicIndex);
    auto voltageCommonHarmonicIndexes = get_main_harmonic_indexes(excitation, windingLossesHarmonicAmplitudeThreshold, "voltage", mainHarmonicIndex);
    auto magnetizingCurrentCommonHarmonicIndexes = get_main_harmonic_indexes(excitation, windingLossesHarmonicAmplitudeThreshold, "magnetizingCurrent", mainHarmonicIndex);

    for (auto index : currentCommonHarmonicIndexes) {
        if (std::find(commonHarmonicIndexes.begin(), commonHarmonicIndexes.end(), index) == commonHarmonicIndexes.end()) {
            commonHarmonicIndexes.push_back(index);
        }
    }
    for (auto index : voltageCommonHarmonicIndexes) {
        if (std::find(commonHarmonicIndexes.begin(), commonHarmonicIndexes.end(), index) == commonHarmonicIndexes.end()) {
            commonHarmonicIndexes.push_back(index);
        }
    }
    for (auto index : magnetizingCurrentCommonHarmonicIndexes) {
        if (std::find(commonHarmonicIndexes.begin(), commonHarmonicIndexes.end(), index) == commonHarmonicIndexes.end()) {
            commonHarmonicIndexes.push_back(index);
        }
    }
    return commonHarmonicIndexes;
}

std::vector<size_t> get_main_harmonic_indexes(Harmonics harmonics, double windingLossesHarmonicAmplitudeThreshold, std::optional<size_t> mainHarmonicIndex) {
    double mainOrMaximumHarmonicAmplitudeTimesRootFrequency = 0;
    if (!mainHarmonicIndex) {
        for (size_t harmonicIndex = 1; harmonicIndex < harmonics.get_amplitudes().size(); ++harmonicIndex) {
            mainOrMaximumHarmonicAmplitudeTimesRootFrequency = std::max(harmonics.get_amplitudes()[harmonicIndex] * sqrt(harmonics.get_frequencies()[harmonicIndex]), mainOrMaximumHarmonicAmplitudeTimesRootFrequency);
        }
    }
    else {
        mainOrMaximumHarmonicAmplitudeTimesRootFrequency = harmonics.get_amplitudes()[mainHarmonicIndex.value()] * sqrt(harmonics.get_frequencies()[mainHarmonicIndex.value()]);
    }

    std::vector<size_t> mainHarmonicIndexes;
    for (size_t harmonicIndex = 1; harmonicIndex < harmonics.get_amplitudes().size(); ++harmonicIndex) {
        if ((harmonics.get_amplitudes()[harmonicIndex] * sqrt(harmonics.get_frequencies()[harmonicIndex])) < mainOrMaximumHarmonicAmplitudeTimesRootFrequency * windingLossesHarmonicAmplitudeThreshold) {
            continue;
        }

        if (std::find(mainHarmonicIndexes.begin(), mainHarmonicIndexes.end(), harmonicIndex) == mainHarmonicIndexes.end()) {
            mainHarmonicIndexes.push_back(harmonicIndex);
        }
    }
    return mainHarmonicIndexes;
}

std::vector<std::string> split(std::string s, std::string delimiter) {
    std::vector<std::string> tokens;
    size_t pos = 0;
    std::string token;
    while ((pos = s.find(delimiter)) != std::string::npos) {
        token = s.substr(0, pos);
        tokens.push_back(token);
        s.erase(0, pos + delimiter.length());
    }
    tokens.push_back(s);

    return tokens;
}

std::vector<double> linear_spaced_array(double a, double b, size_t N) {
    double h = (b - a) / static_cast<double>(N-1);
    std::vector<double> xs(N);
    std::vector<double>::iterator x;
    double val;
    for (x = xs.begin(), val = a; x != xs.end(); ++x, val += h) {
        *x = val;
    }
    return xs;
}


std::vector<double> logarithmic_spaced_array(double a, double b, size_t N) {
    if (N < 2) {
        return N == 0 ? std::vector<double>{} : std::vector<double>{a};
    }
    double logmin = log10(a);
    double logmax = log10(b);

    double h = (logmax - logmin) / static_cast<double>(N-1);
    std::vector<double> xs(N);
    for (size_t i = 0; i < N; ++i) {
        xs[i] = pow(10, logmin + h * static_cast<double>(i));
    }
    // The ends are the requested a and b, not pow(10, log10(.)) of them: the round trip can
    // land one ulp outside, which puts a sweep ending at a material's last tabulated
    // frequency just past it (and complex permeability throws there).
    xs.front() = a;
    xs.back() = b;
    return xs;
}


double decibels_to_amplitude(double decibels) {
    return pow(10, decibels / 20);
}
double amplitude_to_decibels(double amplitude) {
    return 20 * log10(amplitude);
}

std::string require_single_line_text(const std::string& text, const std::string& where) {
    for (unsigned char c : text) {
        if (c < 0x20 || c == 0x7f) {
            throw InvalidInputException(ErrorCode::INVALID_INPUT,
                "The " + where + " contains a control character (code " + std::to_string(int(c)) +
                "); a line break there would end the generated comment and be read as netlist or script");
        }
    }
    return text;
}

std::string require_plecs_quoted_text(const std::string& text, const std::string& where) {
    require_single_line_text(text, where);
    if (text.find_first_of("\"\\") != std::string::npos) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT,
            "The " + where + " contains a double quote or a backslash, which would end the PLECS quoted string it is written into");
    }
    return text;
}

std::string escape_xml(const std::string& text) {
    std::string escaped;
    escaped.reserve(text.size());
    for (char c : text) {
        switch (c) {
            case '&': escaped += "&amp;"; break;
            case '<': escaped += "&lt;"; break;
            case '>': escaped += "&gt;"; break;
            case '"': escaped += "&quot;"; break;
            case '\'': escaped += "&apos;"; break;
            default: escaped += c;
        }
    }
    return escaped;
}

std::string fix_filename(std::string filename) {
    // Sanitize to an identifier/filename-safe token: any character outside [A-Za-z0-9_] becomes '_'.
    // This subsumes the previous space/comma/./:/ replacements AND covers the hyphen (and any other
    // stray character). It matters for spice subcircuit names: ngspice/LTspice parse a '-' (or '.')
    // in a .subckt name as an operator, corrupting the X-instance line that references it.
    return std::regex_replace(filename, std::regex("[^A-Za-z0-9_]"), "_");
}

SignalDescriptor standardize_signal_descriptor(SignalDescriptor signalDescriptor, double frequency) {
    // ABT #1330: autocomplete rebuilds a signal given by processed parameters only; it must not
    // let create_waveform assume the duty cycle or dead time that the MAS did not give.
    if (!signalDescriptor.get_waveform() && signalDescriptor.get_processed()) {
        Inputs::throw_if_processed_cannot_define_waveform(signalDescriptor.get_processed().value(), "signal");
    }

    auto standardSignalDescriptor = Inputs::standardize_waveform(signalDescriptor, frequency);
    if (standardSignalDescriptor.get_harmonics()) {
        auto processed = Inputs::calculate_processed_data(standardSignalDescriptor.get_harmonics().value(), standardSignalDescriptor.get_waveform().value(), true);
        standardSignalDescriptor.set_processed(processed);
    }
    else {
        auto processed = Inputs::calculate_processed_data(standardSignalDescriptor.get_waveform().value(), frequency, true);
        standardSignalDescriptor.set_processed(processed);
    }

    return standardSignalDescriptor;
}

// ABT #1849: magnetic_autocomplete completes a winding that states no turns, no parallels or no
// wire with a placeholder so the geometry can be drawn: 1 turn, 1 parallel, and the wire "Dummy",
// which Winding::resolve_wire turns into "Round 0.01 - Grade 1" (10 um of copper). That is a
// stand-in, not the design. Simulating it publishes the placeholder's losses and temperature as
// the design's (PQ 32/30 with one such winding at 2 A rms: 12 Ohm, 48.3 W, 5880 C), so a
// simulation is refused, naming each winding and what it lacks. After magnetic_autocomplete the
// placeholder is a resolved wire like any other, so this reads the magnetic BEFORE completion.
static void throw_if_a_winding_would_be_invented(const Magnetic& magnetic) {
    const auto windings = magnetic.get_coil().get_functional_description();
    std::string invented;
    for (size_t windingIndex = 0; windingIndex < windings.size(); ++windingIndex) {
        const auto& winding = windings[windingIndex];
        std::vector<std::string> lacks;
        if (winding.get_number_turns() == 0) {
            lacks.push_back("numberTurns is 0");
        }
        if (winding.get_number_parallels() == 0) {
            lacks.push_back("numberParallels is 0");
        }
        const auto wire = winding.get_wire();
        if (std::holds_alternative<std::string>(wire)) {
            const auto wireName = std::get<std::string>(wire);
            if (wireName.empty()) {
                lacks.push_back("it names no wire");
            }
            else if (wireName == DUMMY_SENTINEL_NAME) {
                lacks.push_back(std::string("its wire is the placeholder '") + DUMMY_SENTINEL_NAME + "'");
            }
        }
        if (lacks.empty()) {
            continue;
        }
        if (!invented.empty()) {
            invented += "; ";
        }
        invented += describe_winding_for_people(winding.get_name(), windingIndex) + ": ";
        for (size_t lackIndex = 0; lackIndex < lacks.size(); ++lackIndex) {
            invented += (lackIndex == 0 ? "" : ", ") + lacks[lackIndex];
        }
    }
    if (!invented.empty()) {
        throw InvalidInputException(ErrorCode::INVALID_COIL_CONFIGURATION,
            "mas_autocomplete cannot simulate this magnetic: it would have to invent a winding (1 turn, 1 parallel "
            "of a 10 um placeholder wire) and publish that stand-in's losses and temperature as the design's. " +
            invented + ". Give each winding its turns, parallels and wire, or call mas_autocomplete with "
            "simulate = false to complete the geometry only.");
    }
}

namespace {
// ABT #2052: the magnetizing inductance the given magnetizing-model call returns, or none when at the operating
// point's ambient temperature its flux density lies past the end of the material's magnetisation curve
// (SaturationException above B_sat, MagnetisationCurveExhaustedException below it). Any other error propagates.
template <typename MagnetizingModelCall>
std::optional<double> magnetizing_inductance_unless_past_magnetisation_curve(MagnetizingModelCall call) {
    try {
        return call().get_magnetizing_inductance().get_nominal().value();
    }
    catch (const SaturationException&) {
        return std::nullopt;
    }
    catch (const MagnetisationCurveExhaustedException&) {
        return std::nullopt;
    }
}
} // namespace

Mas mas_autocomplete(Mas mas, bool simulate, json configuration) {
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per autocomplete (ABT #2160)

    if (simulate) {
        throw_if_a_winding_would_be_invented(mas.get_magnetic());
    }

    // ABT #620: thread the design's own requirements into the coil so a re-wind here
    // (the common case for a file that only carries functionalDescription + bobbin)
    // honours the declared insulation standard instead of falling back to bare
    // mechanical spacing.
    auto magnetic = magnetic_autocomplete(mas.get_magnetic(), configuration, mas.get_inputs());
    mas.set_magnetic(magnetic);
    auto inputs = inputs_autocomplete(mas.get_inputs(), mas.get_magnetic(), configuration);
    mas.set_inputs(inputs);
    size_t numberWindings = inputs.get_design_requirements().get_turns_ratios().size() + 1;

    if (simulate) {
        // Outputs
        mas = MagneticSimulator().simulate(mas.get_inputs(), mas.get_magnetic());
    }

    MagnetizingInductance magnetizingInductanceObj;
    // Because Simulation may remove some processed data, and we are in no rush here
    for (size_t operatingPointIndex = 0; operatingPointIndex < mas.get_inputs().get_operating_points().size(); operatingPointIndex++) {
        // ABT #2052: a point whose flux density lies past the end of the magnetisation curve at its ambient temperature has
        // no magnetizing inductance; it keeps its operating point as given (no magnetizing current is derived for it),
        // and simulate / analyze_results report it (CORE_SATURATES). Autocomplete never refuses a design for it.
        // The model stamps its iterate's magnetizing current on the operating point it is given before it reads the
        // curve, so it works on a copy that replaces the point only when the model reads it.
        OperatingPoint modelledOperatingPoint = mas.get_inputs().get_operating_points()[operatingPointIndex];
        auto magnetizingInductance = magnetizing_inductance_unless_past_magnetisation_curve([&]() {
            return magnetizingInductanceObj.calculate_inductance_from_number_turns_and_gapping(mas.get_magnetic(), &modelledOperatingPoint);
        });
        if (!magnetizingInductance) {
            continue;
        }
        mas.get_mutable_inputs().get_mutable_operating_points()[operatingPointIndex] = modelledOperatingPoint;
        auto coilTurnsRatios = mas.get_magnetic().get_coil().get_turns_ratios();
        mas.get_mutable_inputs().get_mutable_operating_points()[operatingPointIndex] = Inputs::process_operating_point(mas.get_inputs().get_operating_points()[operatingPointIndex], magnetizingInductance.value(),
                                                                                                                     coilTurnsRatios, false, mas.get_magnetic().get_coil().get_isolation_sides());
        // The decision process_operating_point makes, compressed (ABT #1467).
        auto processedOperatingPoint = mas.get_inputs().get_operating_points()[operatingPointIndex];
        for (size_t windingIndex = 0; windingIndex < numberWindings; windingIndex++) {
            auto magnetizingCurrent = Inputs::calculate_magnetizing_current(processedOperatingPoint, windingIndex, magnetizingInductance.value(), coilTurnsRatios, true);
            auto processed = Inputs::calculate_processed_data(magnetizingCurrent.get_waveform().value(), mas.get_inputs().get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex].get_frequency(), true);
            magnetizingCurrent.set_processed(processed);
            mas.get_mutable_inputs().get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].set_magnetizing_current(magnetizingCurrent);
        }
    }

    return mas;
}

Inputs inputs_autocomplete(Inputs inputs, std::optional<Magnetic> magnetic, json configuration) {
    //Inputs
    size_t numberWindings = inputs.get_design_requirements().get_turns_ratios().size() + 1;
    if (!inputs.get_design_requirements().get_isolation_sides()) {
        std::vector<IsolationSide> isolationSides;
        for (size_t i = 0; i < numberWindings; i++) {
            isolationSides.push_back(get_isolation_side_from_index(i));
        }
        inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
    }
    else {
        std::vector<IsolationSide> isolationSides;
        std::vector<IsolationSide> currentIsolationSides = inputs.get_design_requirements().get_isolation_sides().value();
        for (size_t i = 0; i < numberWindings; i++) {
            if (currentIsolationSides.size() <= i) {
                isolationSides.push_back(get_isolation_side_from_index(i));
            }
            else {
                isolationSides.push_back(currentIsolationSides[i]);
            }
        }
        inputs.get_mutable_design_requirements().set_isolation_sides(isolationSides);
    }

    auto [result, resultDescription] = inputs.check_integrity();

    for (size_t operatingPointIndex = 0; operatingPointIndex <  inputs.get_mutable_operating_points().size(); operatingPointIndex++) {
        for (size_t windingIndex = 0; windingIndex < numberWindings; windingIndex++) {
            if (inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].get_current()) {
                auto current = inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].get_current().value();
                if (!current.get_waveform() ||
                    !current.get_processed()) {
                    current = standardize_signal_descriptor(inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].get_current().value(),  inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].get_frequency());
                }
                if (!current.get_harmonics()) {
                    auto sampledCurrentWaveform = Inputs::calculate_sampled_waveform(current.get_waveform().value(), inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].get_frequency());
                    auto harmonics = Inputs::calculate_harmonics_data(current.get_waveform().value(), sampledCurrentWaveform, inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].get_frequency());
                    current.set_harmonics(harmonics);
                }
                inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].set_current(current);
            }
            if (inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].get_voltage()) {
                auto voltage = inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].get_voltage().value();
                if (!voltage.get_waveform() ||
                    !voltage.get_processed()) {
                    voltage = standardize_signal_descriptor(inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].get_voltage().value(),  inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].get_frequency());
                }
                if (!voltage.get_harmonics()) {
                    auto sampledvoltageWaveform = Inputs::calculate_sampled_waveform(voltage.get_waveform().value(), inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].get_frequency());
                    auto harmonics = Inputs::calculate_harmonics_data(voltage.get_waveform().value(), sampledvoltageWaveform, inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].get_frequency());
                    voltage.set_harmonics(harmonics);
                }
                inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].set_voltage(voltage);
            }
        }
    }

    // Magnetizing current

    MagnetizingInductance magnetizingInductanceObj;
    for (size_t operatingPointIndex = 0; operatingPointIndex <  inputs.get_operating_points().size(); operatingPointIndex++) {
        for (size_t windingIndex = 0; windingIndex < numberWindings; windingIndex++) {
            auto operatingPoint = inputs.get_operating_points()[operatingPointIndex];
            std::optional<double> magnetizingInductance;
            if (magnetic) {
                // ABT #2052: none for a point past the end of the magnetisation curve at its ambient temperature: that
                // point gets no magnetizing current here (it is the core's flux that cannot be read), the rest of it is
                // completed as for any other point.
                magnetizingInductance = magnetizing_inductance_unless_past_magnetisation_curve([&]() {
                    return magnetizingInductanceObj.calculate_inductance_from_number_turns_and_gapping(magnetic->get_core(), magnetic->get_coil(), &operatingPoint);
                });
            }
            else {
                magnetizingInductance = OpenMagnetics::resolve_dimensional_values(inputs.get_design_requirements().get_magnetizing_inductance());
            }
            auto excitation = inputs.get_operating_points()[operatingPointIndex].get_excitations_per_winding()[windingIndex];

            // The decision Inputs::process_operating_point makes, compressed (ABT #1467): a
            // single-winding inductor's current (ABT #1585), else Faraday on the voltage, which
            // throws when the winding has none.
            std::vector<double> requiredTurnsRatios;
            for (auto& turnsRatio : inputs.get_design_requirements().get_turns_ratios()) {
                requiredTurnsRatios.push_back(resolve_dimensional_values(turnsRatio));
            }
            if (magnetizingInductance) {
                auto magnetizingCurrent = Inputs::calculate_magnetizing_current(operatingPoint, windingIndex, magnetizingInductance.value(), requiredTurnsRatios, true,
                                                                                std::nullopt, nullptr, inputs.get_design_requirements().get_isolation_sides());

                if (excitation.get_voltage() && excitation.get_voltage()->get_processed() && excitation.get_voltage()->get_processed()->get_duty_cycle()) {
                    auto processed = magnetizingCurrent.get_processed().value();
                    processed.set_duty_cycle(excitation.get_voltage()->get_processed()->get_duty_cycle().value());
                    magnetizingCurrent.set_processed(processed);
                }
                inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[windingIndex].set_magnetizing_current(magnetizingCurrent);
            }

            if (windingIndex == 0 && numberWindings == 2 && inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding().size() == 1) {
                double turnRatioPrimary = 0;
                if (magnetic) {
                    turnRatioPrimary = magnetic->get_turns_ratios()[0];
                }
                else {
                    turnRatioPrimary = OpenMagnetics::resolve_dimensional_values(inputs.get_design_requirements().get_turns_ratios()[0]);
                }
                std::optional<std::string> secondaryName;
                if (magnetic && magnetic->get_coil().get_functional_description().size() > 1) {
                    secondaryName = magnetic->get_coil().get_functional_description()[1].get_name() + " winding excitation";
                }
                auto secondaryExcitation = Inputs::calculate_reflected_secondary(inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding()[0], turnRatioPrimary, secondaryName);
                inputs.get_mutable_operating_points()[operatingPointIndex].get_mutable_excitations_per_winding().push_back(secondaryExcitation);
            }
        }
    }

    return inputs;
}

bool magnetic_coil_needs_winding(Magnetic& magnetic) {
    // ABT #646: real winding is a LAYOUT setting, not a drawing one — wind() reserves the
    // slots the connection leads route through and shortens every layer they cross. A coil
    // that arrives already wound was laid out WITHOUT those corridors, and magnetic_autocomplete
    // used to keep it verbatim, so switching real winding on changed nothing: the stored layout
    // still put a turn in the corridor, and everything downstream (the Painter's connection
    // views, MVB++'s conductor router) worked from geometry that had never reserved anything.
    // Measured on a 12-turn 2-layer litz design: as stored, layer 1 spans the full 10.2 mm
    // window and turn 6 sits EXACTLY on the input connection's reserved rectangle (100%
    // penetration); re-wound with the flag on, layer 1 is one wire slot shorter at the bottom
    // (9.345 mm) and the turns clear the corridor. Downstream, that stale layout is what made
    // the entrance lead and a dragback coincident and unroutable.
    //
    // So re-wind when real winding is asked for. This CHANGES turn coordinates for a coil that
    // already had them — deliberately: with the flag on, a layout that ignores the corridors is
    // not the design being asked for. (It is also the only way a deserialized coil can report
    // its real-winding blocking truthfully: that flag is a runtime member set inside wind(),
    // never serialized into MAS — ABT #849.)
    //
    // NOT for planar: real winding (leads, blocking, connection routing) is not implemented for
    // PCB constructions and MKF refuses it at the machinery that would engage — wind(), the
    // connection-resistance path. There are no lead corridors to reserve on a planar layout, so
    // re-winding one would buy nothing and would turn the refusal into a hard failure of
    // autocomplete itself, i.e. a global display setting would stop every planar design from
    // rendering at all. The gates that own the ruling still fire wherever routing is attempted.
    auto& coil = magnetic.get_mutable_coil();
    const bool rewindForRealWinding = settings.get_coil_use_real_winding_geometry() && !coil.is_planar();
    return !coil.get_turns_description() || coil.get_turns_description()->empty() || rewindForRealWinding;
}

bool wind_magnetic_coil_as_described(Magnetic& magnetic, json configuration, std::optional<Inputs> inputs) {
    // Multi-column winding support: give the coil the core columns so turn lengths
    // around non-main columns can be computed when placement uses non-main windows. A coil
    // deserialized from MAS does not carry them (runtime state), so set them before winding.
    if (magnetic.get_mutable_core().get_processed_description()) {
        magnetic.get_mutable_coil().set_core_columns(magnetic.get_mutable_core().get_processed_description()->get_columns());
        // ABT #1487 (R3): and the core itself, for the room its outline leaves around the build.
        magnetic.get_mutable_coil().set_core_geometry(magnetic.get_mutable_core());
        // ABT #2893: and the opening a pot core or an RS set leaves for the terminal leads (ABT #2904). magnetic_autocomplete
        // handed it over, this wind did not, so real_winding_refusal accepted P and RS designs whose leads do not fit the
        // slot, and the same design was then refused when drawn.
        magnetic.get_mutable_coil().set_core_lead_slot(magnetic.get_mutable_core().get_lead_slot());
    }
    const bool rewindForRealWinding = settings.get_coil_use_real_winding_geometry()
                                   && !magnetic.get_mutable_coil().is_planar();
    // ABT #620: without this, wind() below has no design requirements to check
    // and falls back to calculate_mechanical_insulation() (0 margin, a single
    // bare mechanical layer) even when the design declares an insulation
    // standard — a file that carries only functionalDescription + bobbin (no
    // sectionsDescription) re-wound here for painter/3D/simulation otherwise
    // silently loses its declared creepage/clearance/DTI requirements.
    if (inputs) {
        magnetic.get_mutable_coil().set_inputs(inputs.value());
    }
    // ABT #1487: a stored design keeps the way its parallels were wound through the
    // real-winding re-wind (see Coil::preload_winding_style_overrides_from_stored_sections).
    if (rewindForRealWinding) {
        magnetic.get_mutable_coil().preload_winding_style_overrides_from_stored_sections();
        // ABT #1487 (R5): and the heights of its axially stacked sections, which a customer
        // may have corrected (see Coil::preload_stored_section_heights_from_sections). They
        // hold for THIS re-wind only: the guard ends them however the wind leaves.
        magnetic.get_mutable_coil().preload_stored_section_heights_from_sections();
    }
    struct StoredSectionHeightsGuard {
        Coil& coil;
        ~StoredSectionHeightsGuard() { coil.clear_stored_section_heights(); }
    } storedSectionHeightsGuard{magnetic.get_mutable_coil()};
    if (configuration.contains("interleavingLevel")) {
        uint8_t interleavingLevel = configuration["interleavingLevel"];
        magnetic.get_mutable_coil().set_interleaving_level(interleavingLevel);
    }
    if (configuration.contains("layersOrientation")) {
        // Read FROM the configuration: this was to_json(configuration[...], value), which writes the
        // CONTIGUOUS seed into the configuration, so every requested orientation wound CONTIGUOUS.
        const auto layersOrientation = configuration.at("layersOrientation").get<WindingOrientation>();
        magnetic.get_mutable_coil().set_layers_orientation(layersOrientation);
    }
    // ABT #2071 (Alf, 2026-10-25): a stored design is wound with the layers orientation its sections
    // state; the coil-wide default (OVERLAPPING) re-wound a stored CONTIGUOUS section OVERLAPPING. Only
    // when the caller does not ask for an orientation itself, and only for THIS wind: the guard hands
    // the coil back its own per-section orientations however the wind leaves. A coil without stored
    // sections has nothing to preload and keeps the orientation the winder chooses.
    struct LayersOrientationGuard {
        Coil& coil;
        std::optional<std::map<std::string, WindingOrientation>> before;
        ~LayersOrientationGuard() {
            if (before) {
                coil.restore_layers_orientation_per_section(before.value());
            }
        }
    } layersOrientationGuard{magnetic.get_mutable_coil(), std::nullopt};
    if (!configuration.contains("layersOrientation")) {
        layersOrientationGuard.before = magnetic.get_mutable_coil().preload_layers_orientation_from_stored_sections();
    }
    // ABT #2899 (Alf, 2026-12-05): a stored design keeps the layer count its sections were forced to
    // (sections[].numberLayers), as it keeps their orientation above; only for THIS wind, like the orientations.
    struct NumberLayersGuard {
        Coil& coil;
        std::map<std::string, size_t> before;
        ~NumberLayersGuard() { coil.restore_number_layers_per_section(before); }
    } numberLayersGuard{magnetic.get_mutable_coil(), magnetic.get_mutable_coil().preload_number_layers_from_stored_sections()};
    if (configuration.contains("turnsAlignment")) {
        // Read FROM the configuration, as layersOrientation above: this was to_json(configuration[...],
        // value), which writes the SPREAD seed into the configuration, so every requested alignment
        // wound SPREAD.
        const auto turnsAlignment = configuration.at("turnsAlignment").get<CoilAlignment>();
        magnetic.get_mutable_coil().set_turns_alignment(turnsAlignment);
    }
    else {
        if (magnetic.get_mutable_core().get_type() == CoreType::TWO_PIECE_SET) {
            magnetic.get_mutable_coil().set_turns_alignment(CoilAlignment::SPREAD);
        }
        else {
            magnetic.get_mutable_coil().set_turns_alignment(CoilAlignment::CENTERED);
        }
    }

    if (configuration.contains("interleavingPattern")) {
        std::vector<size_t> pattern = configuration["interleavingPattern"];
        return magnetic.get_mutable_coil().wind(pattern);
    }
    else {
        // ABT #610: a MAS file that carries a sectionsDescription has already SAID its winding
        // pattern — the conduction sections' winding sequence IS the interleaving (P,S,P,S =
        // pattern {0,1} x 2). MAS has no other field for it (deliberately: the sections are
        // the description), and winding with the default pattern here silently UN-interleaved
        // such files: 09_planar declares P,S,P,S,P,S and was rebuilt P,S. Derive the pattern
        // from the given sections — the smallest repeating unit and its count map onto wind's
        // (pattern, repetitions) form — and fall back to the default wind for anything the
        // derivation cannot express (sections sharing partial windings, unknown winding
        // names). Data first, never invented: this reads the file's own structure.
        std::vector<size_t> sequence;
        bool derivable = false;
        bool sharedSections = false;   // some section holds windings wound together
        if (magnetic.get_coil().get_sections_description()) {
            derivable = true;
            auto sections = magnetic.get_coil().get_sections_description().value();
            auto windings = magnetic.get_coil().get_functional_description();
            for (const auto& section : sections) {
                if (section.get_type() != ElectricalType::CONDUCTION) {
                    continue;
                }
                // ABT #3536: windings wound together share their sections: such a section is their group's one entry in
                // the pattern, by the group's first winding (Coil::virtualize_pattern). Read as "cannot be derived", an
                // interleaved centre-tapped coil was wound again with the default pattern, without its interleaving.
                std::set<size_t> held;
                for (const auto& partialWinding : section.get_partial_windings()) {
                    size_t index = windings.size();
                    for (size_t w = 0; w < windings.size(); ++w) {
                        if (windings[w].get_name() == partialWinding.get_winding()) {
                            index = w;
                            break;
                        }
                    }
                    held.insert(index);
                }
                const bool oneEntry = !held.empty() && *held.rbegin() < windings.size() &&
                    std::all_of(held.begin(), held.end(), [&](size_t index) {
                        return magnetic.get_mutable_coil().get_winding_group_minimum_index(index) == *held.begin(); });
                if (!oneEntry) {
                    derivable = false;
                    break;
                }
                sharedSections = sharedSections || held.size() > 1;
                sequence.push_back(*held.begin());
            }
        }
        if (derivable && !sequence.empty()) {
            // Smallest repeating unit: sequence = unit repeated k times.
            size_t unitLength = sequence.size();
            for (size_t u = 1; u <= sequence.size() / 2; ++u) {
                if (sequence.size() % u != 0) {
                    continue;
                }
                bool repeats = true;
                for (size_t i = u; i < sequence.size() && repeats; ++i) {
                    repeats = sequence[i] == sequence[i % u];
                }
                if (repeats) {
                    unitLength = u;
                    break;
                }
            }
            std::vector<size_t> pattern(sequence.begin(), sequence.begin() + unitLength);

            // STATED SECTIONS. A coil that arrives with a sectionsDescription but no turns has
            // stated where each section is and how big it is (MAS requires both), and which turns
            // it holds. The winder used to re-stack such sections evenly over the whole window: four
            // 1.8 mm sections of a WE-FC choke, spaced 0.8 / 3.0 / 0.8 mm apart along the column,
            // came back as four 2.95 mm sections end to end, with turns in the spacing and no
            // error. The stated rects and turn splits are imposed on the wind as hand-drawn section
            // rects are (apply_custom_section_rects: after placement, layers and turns re-flowed
            // inside each, judged for fit).
            //
            // Only here, where the pattern is derived from the stated sections themselves: the wind
            // then builds the same sequence of conduction sections, so the i-th wound section is
            // the i-th stated one. The winder names a section "<winding> section <k>" with k
            // counting that winding's sections; a stated file may number them otherwise (El
            // Magnetic's 750370900_00 says "SEC section 2" for the first SEC section), so each
            // stated rect is keyed by the name the wind will give its section.
            //
            // Not under real winding: there the stored sections are owned by ABT #1487 R5 (stored
            // heights above), which keeps each stored height unless the section's crossing
            // stations need more -- a crossing station is a wire slot the stated rect never held.
            // Not where windings wound together share a section: the wind builds such a section for the group and gives
            // each winding its part afterwards, and the stated parts are the windings' own.
            // Not in a round window: there a section is [radial height, angle], and the drawn-rect
            // re-flow only measures rectangles; a toroid's stored sections are wound by
            // wind_by_round_sections from their own margins, order and turn split.
            //
            // A stated layout that does not fit is reported exactly as any other wind that does
            // not fit (ABT #930, #1322, #1487): wind() returns false and the reason is in
            // get_last_fit_failure, and the turns are laid out in the stated sections as far as
            // they go. This function only reports it; magnetic_autocomplete keeps a stated layout
            // as it was laid out and logs the reason as a WARNING (ABT #1496).
            auto& coil = magnetic.get_mutable_coil();
            bool rectangularWindows = true;
            {
                auto bobbin = coil.resolve_bobbin();
                if (!bobbin.get_processed_description()) {
                    throw CoilException(ErrorCode::INVALID_COIL_CONFIGURATION,
                        "The coil states its sections but its bobbin has no processed description to place them in");
                }
                // ABT #988: bind the optional first. get_processed_description() returns it BY
                // VALUE, so ranging over ->get_winding_windows() of that temporary iterates a
                // vector destroyed before the loop body runs (GCC does not diagnose the -> form).
                auto bobbinProcessedDescription = bobbin.get_processed_description().value();
                for (const auto& window : bobbinProcessedDescription.get_winding_windows()) {
                    if (window.get_shape() != WindingWindowShape::RECTANGULAR) {
                        rectangularWindows = false;
                    }
                }
            }
            std::vector<std::pair<std::string, Section>> statedSections;   // {wound name, stated}
            if (!coil.get_turns_description() && !coil.is_planar() && !rewindForRealWinding && rectangularWindows && !sharedSections) {
                std::map<std::string, std::pair<std::vector<double>, std::vector<double>>> statedRects;
                std::map<std::string, std::vector<PartialWinding>> statedPartialWindings;
                std::map<std::string, size_t> sectionsSoFarPerWinding;
                const auto givenSections = coil.get_sections_description().value();
                for (const auto& section : givenSections) {
                    if (section.get_type() != ElectricalType::CONDUCTION) {
                        continue;
                    }
                    const std::string winding = section.get_partial_windings()[0].get_winding();
                    const std::string woundName = winding + " section " + std::to_string(sectionsSoFarPerWinding[winding]++);
                    statedRects[woundName] = {section.get_coordinates(), section.get_dimensions()};
                    statedPartialWindings[woundName] = section.get_partial_windings();
                    statedSections.push_back({woundName, section});
                }
                coil.preload_custom_section_rects(statedRects);
                coil.preload_custom_section_partial_windings(statedPartialWindings);
            }
            // Transient: the stated rects belong to THIS wind; a later wind of the returned coil
            // must place its sections afresh.
            struct StatedSectionsGuard {
                Coil& coil;
                ~StatedSectionsGuard() {
                    coil.preload_custom_section_rects({});
                    coil.preload_custom_section_partial_windings({});
                }
            } statedSectionsGuard{coil};

            const bool wound = coil.wind(pattern, sequence.size() / unitLength);
            if (wound) {
                // A wind that fits has imposed every stated rect (apply_custom_section_rects runs
                // last on a fitting wind); one it did not keep is a winder defect, not a verdict.
                const auto woundSections = coil.get_sections_description().value();
                for (const auto& [woundName, stated] : statedSections) {
                    auto found = std::find_if(woundSections.begin(), woundSections.end(),
                                              [&](const Section& section) { return section.get_name() == woundName; });
                    if (found == woundSections.end()) {
                        throw CoilException(ErrorCode::COIL_WINDING_ERROR,
                            "Stated section '" + stated.get_name() + "' has no counterpart '" + woundName +
                            "' in the wound coil, so its rect was not kept");
                    }
                    // ABT #2899 (Alf, 2026-12-04): a stated section forced to more layers than its rect holds is
                    // grown to hold them, never shrunk (and moved only as far as the window needs), so that one
                    // is kept when it is no smaller than the stated rect along either axis.
                    if (stated.get_number_layers() &&
                        found->get_dimensions()[0] >= stated.get_dimensions()[0] - 1e-12 &&
                        found->get_dimensions()[1] >= stated.get_dimensions()[1] - 1e-12) {
                        continue;
                    }
                    for (size_t axis = 0; axis < 2; ++axis) {
                        if (std::abs(found->get_coordinates()[axis] - stated.get_coordinates()[axis]) > 1e-12 ||
                            std::abs(found->get_dimensions()[axis] - stated.get_dimensions()[axis]) > 1e-12) {
                            throw CoilException(ErrorCode::COIL_WINDING_ERROR,
                                "Stated section '" + stated.get_name() + "' was not kept by the wind");
                        }
                    }
                }
            }
            return wound;
        }
        else {
            return magnetic.get_mutable_coil().wind();
        }
    }
}

std::optional<std::string> real_winding_refusal(const Magnetic& woundMagnetic, std::optional<Inputs> inputs) {
    json magneticJson;
    to_json(magneticJson, woundMagnetic);
    magneticJson.at("coil").erase("layersDescription");
    Magnetic rebuilt;
    rebuilt.set_core(woundMagnetic.get_core());
    rebuilt.set_coil(Coil(magneticJson.at("coil"), false));
    SettingsGuard<bool> realWindingGuard(settings,
                                         &Settings::get_coil_use_real_winding_geometry,
                                         &Settings::set_coil_use_real_winding_geometry, true);
    bool wound = false;
    try {
        wound = wind_magnetic_coil_as_described(rebuilt, json{}, inputs);
    }
    catch (const CoilException& e) {
        if (e.code() != ErrorCode::COIL_WINDING_ERROR) {
            throw;
        }
        return std::string(e.what());
    }
    auto& coil = rebuilt.get_mutable_coil();
    if (!wound) {
        return "real winding does not fit: " + (coil.get_last_fit_failure().empty()
                                                ? std::string("the winder returned no fitting layout")
                                                : coil.get_last_fit_failure());
    }
    if (!coil.get_turns_description() || coil.get_turns_description()->empty()) {
        return std::string("real winding built no turns");
    }
    if (!coil.is_real_winding_blocking_applied()) {
        return std::string("real winding did not apply connection blocking");
    }
    if (!coil.are_turns_inside_winding_window()) {
        return "real winding puts turns outside the winding window: " + coil.get_last_fit_failure();
    }
    // Spec section 17 (Alf, 2026-10-26): the winder draws and reports a lead that collides or does not
    // fit; an adviser never accepts such a design. It reads the same reports: each route's findings (a
    // tangent lead's turn collisions included, fed from TangentDeparture::collisions) and the drawn
    // copper's overlaps. A condition the route does not model (ROUTE_NOT_MODELLED) is refused too: an
    // adviser accepts only what it can show fits.
    for (const auto& route : coil.get_connection_layout().routes) {
        for (const auto& finding : route.findings) {
            const char* kind = "";
            switch (finding.kind) {
                case LeadFindingKind::TURN_COLLISION: kind = "a turn is wound across it"; break;
                case LeadFindingKind::ROUTE_NOT_MODELLED: kind = "its route is not modelled, so it cannot be shown to fit"; break;
                case LeadFindingKind::CROSSES_FAR_SIDE: kind = "it crosses the far side of its turn"; break;
                case LeadFindingKind::NO_RADIAL_RUN: kind = "it has no radial run"; break;
                case LeadFindingKind::MEETS_CORE_LEG: kind = "it meets the core's outer leg"; break;
                case LeadFindingKind::LEADS_TOO_CLOSE: kind = "it comes too close to another lead"; break;
                case LeadFindingKind::TIED_LEADS_COLLIDE: kind = "no order of its tied leads clears"; break;
                case LeadFindingKind::LANES_COLLIDE: kind = "its lane collides with another lead"; break;
                case LeadFindingKind::PIN_RUN_COLLIDES: kind = "its run to the pin collides"; break;
                case LeadFindingKind::LIFT_TOO_SHORT: kind = "its lift off the face has no room for its bend"; break;
                case LeadFindingKind::NO_CONSISTENT_RAMP: kind = "no ramp is consistent with its lane and no standoff moves it"; break;
                case LeadFindingKind::LANE_TRAVEL_NO_ROOM: kind = "its wire has no room on its way to its return's lane"; break;
                case LeadFindingKind::LEADS_WIDER_THAN_CORE_SLOT: kind = "the terminal leads do not fit the slot in the core's wall"; break;
                case LeadFindingKind::LEAD_OUTSIDE_CORE_OPENING: kind = "it leaves the window where the core has no opening"; break;
                case LeadFindingKind::LAYER_STEPS_COLLIDE: kind = "it changes layer through another wire"; break;
            }
            return "real winding: the terminal lead of winding '" + route.winding + "' parallel " + std::to_string(route.parallel) +
                   " does not fit (" + kind + "): " + finding.witness;
        }
    }
    for (const auto& overlap : coil.judge_copper_overlaps()) {
        std::ostringstream out;
        out << "real winding: the copper of " << overlap.first << " (winding '" << overlap.firstWinding << "') overlaps "
            << overlap.second << " (winding '" << overlap.secondWinding << "') by " << overlap.overlap * 1e3 << " mm";
        return out.str();
    }
    // ABT #2274 (Alf, 2026-11-05: "MKF counts the bump"): the turns lifted over the returns must fit the
    // core too. An adviser accepts only what it can show fits.
    return ride_over_core_refusal(coil);
}

RideOverCoreJudgement judge_ride_over_core(Coil& coil) {
    std::vector<RideOverCoreContact> contacts;
    try {
        contacts = coil.judge_ride_over_core_contacts();
    }
    catch (const CoilException& e) {
        if (e.code() != ErrorCode::COIL_WINDING_ERROR) {
            throw;
        }
        return {RideOverCoreVerdict::NOT_KNOWN, e.what()};
    }
    if (contacts.empty()) {
        return {RideOverCoreVerdict::FITS, ""};
    }
    // The contact of the turn lifted furthest: the one the bump drives deepest into the leg.
    const auto worst = std::max_element(contacts.begin(), contacts.end(),
                                        [](const RideOverCoreContact& a, const RideOverCoreContact& b) { return a.ride < b.ride; });
    return {RideOverCoreVerdict::MEETS_CORE,
            "real winding: the turns lifted over the returns do not fit the core: " + worst->witness + " (" +
                std::to_string(contacts.size()) + " turn" + (contacts.size() == 1 ? "" : "s") + " meet the core this way)"};
}

std::optional<std::string> ride_over_core_refusal(Coil& coil) {
    const auto judgement = judge_ride_over_core(coil);
    if (judgement.verdict == RideOverCoreVerdict::FITS) {
        return std::nullopt;
    }
    return judgement.reason;
}

Magnetic magnetic_autocomplete(Magnetic magnetic, json configuration, std::optional<Inputs> inputs) {
    LogOnceScope logOnceScope;  // a warning about an excitation is logged once per autocomplete (ABT #2160)
    // A datasheet-only catalogue part (neither core nor coil, see Magnetic.h) has no construction
    // to complete: it is returned as it is, so a catalogue mixing such parts with constructed ones
    // can be loaded with expansion on. A part with only one of the two is still refused below.
    if (!magnetic.has_core() && !magnetic.has_coil()) {
        return magnetic;
    }

    // Core
    auto shape = magnetic.get_mutable_core().resolve_shape();
    // ABT #2372: the type is checked against the family, never rewritten. This used to re-type the
    // core from its family in place, behind the back of a processed description already built from
    // the stated type, and it was the third copy of the family -> type rule.
    check_core_type_follows_shape_family(magnetic.get_core().get_functional_description().get_type(), shape,
                                         magnetic.get_core().get_name());

    const auto coreType = core_type_for_shape_family(shape.get_family());
    if (coreType == CoreType::TOROIDAL) {
        shape.set_magnetic_circuit(MagneticCircuit::CLOSED);
        magnetic.get_mutable_core().get_mutable_functional_description().get_mutable_gapping().clear();
    }
    else if (coreType == CoreType::OPEN_SHAPE) {
        // Open-circuit single piece (drum ABT #331, rod ABT #933): honest type, and gapping is
        // meaningless — the return path is already air. Drop it like the toroid branch does:
        // a core carried over from a gapped two-piece set (the web builder swaps the shape and
        // keeps the rest) otherwise reaches the inductance model with that stale gap and is
        // refused as "an open-circuit core cannot be gapped" (ABT #1071).
        shape.set_magnetic_circuit(MagneticCircuit::OPEN);
        magnetic.get_mutable_core().get_mutable_functional_description().get_mutable_gapping().clear();
    }
    else if (coreType == CoreType::CLOSED_SHAPE) {
        // Molded composite body (ABT #357): single pressed solid, closed in-material —
        // the distributed gap lives in the material law, so discrete gapping is meaningless.
        shape.set_magnetic_circuit(MagneticCircuit::CLOSED);
    }
    else if (coreType == CoreType::PIECE_AND_PLATE) {
        // Piece-and-plate: the record already describes the whole assembly, so it is "closed" in
        // the MAS sense of having to be used by itself (ABT #274/#275; drumRing per ABT #366 —
        // its two structural annular gaps are synthesized by Core::process_gap, not listed here).
        //
        // This branch used to carry its own family list, which lacked UT, EI and DRUM_PLATE: an
        // explicit pieceAndPlate core of those families was re-typed TWO_PIECE_SET and mirrored
        // (le 50.6 -> 101.3 mm on an ET 20). It now follows core_type_for_shape_family.
        shape.set_magnetic_circuit(MagneticCircuit::CLOSED);
    }
    else {
        shape.set_magnetic_circuit(MagneticCircuit::OPEN);
        for (size_t i = 0; i < magnetic.get_core().get_functional_description().get_gapping().size(); i++) {
            double gapLength = magnetic.get_core().get_functional_description().get_gapping()[i].get_length();
            if (gapLength < 0) {
                throw InvalidInputException(ErrorCode::INVALID_CORE_DATA, "Gap " + std::to_string(i) + " has a negative length: " + std::to_string(gapLength));
            }
            magnetic.get_mutable_core().get_mutable_functional_description().get_mutable_gapping()[i].set_length(gapLength);
        }
    }
    magnetic.get_mutable_core().get_mutable_functional_description().set_shape(shape);

    // A core of several grades (a drum and its shell or ring, a moulded body's pressings) keeps its list, each name resolved
    // to its record: the primary grade alone is not that core (ABT #4218).
    auto& materialField = magnetic.get_mutable_core().get_mutable_functional_description().get_mutable_material();
    if (std::holds_alternative<std::vector<MaterialElement>>(materialField)) {
        for (auto& materialElement : std::get<std::vector<MaterialElement>>(materialField)) {
            if (!Core::is_non_magnetic_region(materialElement)) {
                materialElement = Core::resolve_material(Core::material_element_to_union(materialElement));
            }
        }
    }
    else {
        auto material = magnetic.get_mutable_core().resolve_material();
        magnetic.get_mutable_core().get_mutable_functional_description().set_material(material);
    }

    if (!magnetic.get_core().get_processed_description()) {
        magnetic.get_mutable_core().process_data();
        magnetic.get_mutable_core().process_gap_or_throw();
    }

    if (!magnetic.get_core().get_geometrical_description()) {
        auto geometricalDescription = magnetic.get_mutable_core().create_geometrical_description();
        magnetic.get_mutable_core().set_geometrical_description(geometricalDescription);
    }

    // Coil

    for (size_t i = 0; i < magnetic.get_coil().get_functional_description().size(); i++) {
        if (magnetic.get_coil().get_functional_description().size() <= i) {
            Winding dummyWinding;
            dummyWinding.set_name(get_isolation_side_name_from_index(i));
            dummyWinding.set_number_turns(1);
            dummyWinding.set_number_parallels(1);
            dummyWinding.set_isolation_side(get_isolation_side_from_index(i));
            dummyWinding.set_wire("Dummy");
            magnetic.get_mutable_coil().get_mutable_functional_description().push_back(dummyWinding);
        }
        else {
            if (magnetic.get_coil().get_functional_description()[i].get_name() == "") {
                magnetic.get_mutable_coil().get_mutable_functional_description()[i].set_name(get_isolation_side_name_from_index(i));
            }
            if (magnetic.get_coil().get_functional_description()[i].get_number_turns() == 0) {
                magnetic.get_mutable_coil().get_mutable_functional_description()[i].set_number_turns(1);
            }
            if (magnetic.get_coil().get_functional_description()[i].get_number_parallels() == 0) {
                magnetic.get_mutable_coil().get_mutable_functional_description()[i].set_number_parallels(1);
            }
            if (std::holds_alternative<std::string>(magnetic.get_coil().get_functional_description()[i].get_wire())) {
                auto wireName = std::get<std::string>(magnetic.get_coil().get_functional_description()[i].get_wire());
                if (wireName == "") {
                    magnetic.get_mutable_coil().get_mutable_functional_description()[i].set_wire("Dummy");
                }
            }
        }
    }

    for (size_t i = 0; i < magnetic.get_coil().get_functional_description().size(); i++) {
        auto wire = magnetic.get_mutable_coil().resolve_wire(i);
        auto coating = wire.resolve_coating();
        InsulationWireCoating insulationWireCoating;
        if (coating) {
            insulationWireCoating = wire.resolve_coating().value();
        }
        else {
            // A FOIL FIRST (2026-09-04; moved ahead of the ABT #902 check below 2026-09-23). "No coating stated" reads as BARE for a wire whose
            // insulation is a coating ON the conductor -- enamel, serving, extrusion -- because
            // then the record would have said so. A foil's insulation is not on the foil: it is
            // a separate film wound in with it, one per turn interval, and no foil record states
            // it (all 35 in the database carry no coating). Stamping BARE on a foil therefore
            // asserts something no source supports and something that cannot be built: a stack
            // of bare sheets touching each other is a shorted winding. Leave the coating unset
            // and let the foil's own rule apply (Wire::get_foil_interlayer_insulation, which
            // uses the standard polyester unless the wire declares otherwise). A foil that
            // really is bare -- anodised aluminium carries its own oxide -- says so explicitly,
            // and that declaration is still honoured.
            // It must come BEFORE the outer-vs-conductor check: before ABT #1151 autocomplete gave a
            // foil outerWidth = thickness + film (0.2 mm "Foil 0.2" -> 0.225 mm) and no coating, and
            // designs stored then still carry it; a re-autocomplete tripped that check on the 25 um
            // film and threw INVALID_WIRE_DATA (two_switch_forward_transformer_complete, OMFEM corpus
            // C1). Now a foil's outerWidth is its conductor (normalised here for such stored
            // designs) and the film is counted in its wound width (Wire::get_maximum_outer_width).
            if (wire.get_type() == WireType::FOIL) {
                // ABT #1151: MKF used to write an uncoated foil's outerWidth as conductor + the
                // default interleaf film. A stored design carrying that value is brought to the
                // conductor here; the film stays counted, once, in the wound width
                // (Wire::get_maximum_outer_width). Any other outerWidth is left for that function
                // to refuse.
                if (wire.get_outer_width() && wire.get_conducting_width()) {
                    const double outer = resolve_dimensional_values(wire.get_outer_width().value());
                    const double conducting = resolve_dimensional_values(wire.get_conducting_width().value());
                    const double legacyOuter = conducting + Wire::get_foil_interlayer_insulation(wire);
                    const double tolerance = 1e-9 + 1e-9 * conducting;
                    if (std::abs(outer - conducting) > tolerance && std::abs(outer - legacyOuter) <= tolerance) {
                        DimensionWithTolerance conductorWidth;
                        conductorWidth.set_nominal(conducting);
                        wire.set_outer_width(conductorWidth);
                    }
                }
                magnetic.get_mutable_coil().get_mutable_functional_description()[i].set_wire(wire);
                continue;
            }
            // ABT #902: "no coating stated" may be read as BARE only while the wire's own
            // geometry agrees with it. A wire whose outer size EXCEEDS its conductor has a
            // dielectric between those two surfaces by construction; stamping BARE on it is
            // not completing the wire, it is overwriting what the geometry says with a guess,
            // and a wrong one. That guess is how ABT #898's uncoated wire reached the netlist
            // wearing an insulation MATERIAL (the block below hands every coating one) while
            // still reporting zero thickness -- self-contradictory data that surfaced far
            // downstream as an infinite turn-to-turn capacitance, or worse, as a finite
            // capacitance computed with no dielectric at all.
            double conductorToOuterGap = std::numeric_limits<double>::lowest();
            if (wire.get_type() == WireType::ROUND || wire.get_type() == WireType::LITZ) {
                if (wire.get_outer_diameter() && wire.get_conducting_diameter()) {
                    conductorToOuterGap = resolve_dimensional_values(wire.get_outer_diameter().value()) -
                                          resolve_dimensional_values(wire.get_conducting_diameter().value());
                }
            }
            else {
                if (wire.get_outer_width() && wire.get_conducting_width()) {
                    conductorToOuterGap = std::max(conductorToOuterGap,
                                                   resolve_dimensional_values(wire.get_outer_width().value()) -
                                                       resolve_dimensional_values(wire.get_conducting_width().value()));
                }
                if (wire.get_outer_height() && wire.get_conducting_height()) {
                    conductorToOuterGap = std::max(conductorToOuterGap,
                                                   resolve_dimensional_values(wire.get_outer_height().value()) -
                                                       resolve_dimensional_values(wire.get_conducting_height().value()));
                }
            }
            // One nanometre: the same contact tolerance StrayCapacitance's shorted-turns guard
            // uses, far below any real dielectric and far above the rounding of millimetre-scale
            // dimensions.
            if (conductorToOuterGap > 1e-9) {
                std::string windingName = magnetic.get_coil().get_functional_description()[i].get_name();
                throw InvalidInputException(
                    ErrorCode::INVALID_WIRE_DATA,
                    "The wire on winding " + std::to_string(i) + " ('" + windingName + "') states no coating, but its"
                    " outer size exceeds its conductor by " + std::to_string(conductorToOuterGap) + " m, so it is not"
                    " bare: something insulates those two surfaces and the wire does not say what. Give the coating"
                    " (a type with a thickness, or a grade the standard's table can resolve); it cannot be inferred"
                    " from the outer size alone, and calling the wire bare would delete the only dielectric its"
                    " turns have.");
            }
            insulationWireCoating.set_type(InsulationWireCoatingType::BARE);
        }

        if (!insulationWireCoating.get_material()) {
            auto coatingType = insulationWireCoating.get_type().value();
            if (coatingType == InsulationWireCoatingType::ENAMELLED) {
                insulationWireCoating.set_material(Defaults().defaultEnamelledInsulationMaterial);
            }
            else {
                insulationWireCoating.set_material(Defaults().defaultInsulationMaterial);
            }
        }

        // Resolve THIS coating's own material, not the wire's "insulating" coating. Since
        // 749296b3 Wire::resolve_coating_insulation_material(wire) answers with the STRAND's
        // coating for litz (the enamel between strands, correct for thermal/dielectric use).
        // Writing that answer here replaced a litz's outer jacket material with its strands'
        // enamel -- an FEP-insulated litz came back as "insulated / Polyurethane 155", which
        // the Painter then rejected ("Unknown insulated wire material") and every plot of the
        // imported design went blank (ABT #1483). A named material that is not in the
        // database still throws from find_insulation_material_by_name.
        auto insulationWireCoatingMaterial = Wire::resolve_coating_insulation_material(insulationWireCoating);
        insulationWireCoating.set_material(insulationWireCoatingMaterial);
        wire.set_coating(insulationWireCoating);

        if (wire.get_strand()) {
            auto strand = wire.resolve_strand();
            wire.set_strand(strand);
        }

        // ABT #823: complete the outer dimensions before the coil is wound. A wire
        // given inline carries the conductor and its coating but often no outer size,
        // and its name ("Round 1 - Grade 1") need not exist in the wire database, so
        // nothing filled them in. wind() below then read the empty optional and the
        // whole load died with a bare "bad optional access" that named neither the
        // part, the winding, nor the field — 49 of asgard's 236 common-mode chokes,
        // and the first one killed the batch.
        //
        // The conductor plus its coating IS the outer size, and MKF already computes
        // it, so derive it here rather than demanding the caller precompute geometry.
        // If a wire genuinely cannot be completed, fail naming the winding and what
        // is missing — never an anonymous optional access.
        auto describe_winding = [&](size_t windingIndex) {
            std::string windingName = magnetic.get_coil().get_functional_description()[windingIndex].get_name();
            std::string reference;
            if (magnetic.get_manufacturer_info() && magnetic.get_manufacturer_info()->get_reference()) {
                reference = " of magnetic '" + magnetic.get_manufacturer_info()->get_reference().value() + "'";
            }
            return describe_winding_for_people(windingName, windingIndex) + reference;
        };

        auto as_dimension = [](double value) {
            DimensionWithTolerance dimensionWithTolerance;
            dimensionWithTolerance.set_nominal(value);
            return dimensionWithTolerance;
        };

        try {
            switch (wire.get_type()) {
                case WireType::ROUND:
                case WireType::LITZ: {
                    if (!wire.get_outer_diameter()) {
                        wire.set_outer_diameter(as_dimension(wire.calculate_outer_diameter()));
                    }
                    break;
                }
                case WireType::RECTANGULAR: {
                    if (!wire.get_outer_width()) {
                        wire.set_outer_width(as_dimension(wire.calculate_outer_width()));
                    }
                    if (!wire.get_outer_height()) {
                        wire.set_outer_height(as_dimension(wire.calculate_outer_height()));
                    }
                    break;
                }
                case WireType::FOIL:
                case WireType::PLANAR: {
                    // ABT #967: a database FOIL carries only its thickness (conductingWidth) --
                    // the turn is as tall as its section and wind() cuts it to that height
                    // (Wire::cut_foil_wire_to_section), which is when conductingHeight and the
                    // outer sizes appear. A PLANAR is the mirror case (its width is cut to the
                    // section). So derive here only the dimension the wire already states;
                    // asking for the other one before winding dereferenced an empty optional and
                    // refused every design that names a database foil ("Foil 0.2").
                    if (!wire.get_outer_width() && wire.get_conducting_width()) {
                        wire.set_outer_width(as_dimension(wire.calculate_outer_width()));
                    }
                    if (!wire.get_outer_height() && wire.get_conducting_height()) {
                        wire.set_outer_height(as_dimension(wire.calculate_outer_height()));
                    }
                    break;
                }
            }
        }
        catch (const std::exception& e) {
            throw InvalidInputException(ErrorCode::INVALID_WIRE_DATA,
                                        "Cannot determine the outer dimensions of the wire on " + describe_winding(i) +
                                        ": the wire gives no outer size and one cannot be derived from its conductor and"
                                        " coating (" + std::string(e.what()) + ")");
        }

        magnetic.get_mutable_coil().get_mutable_functional_description()[i].set_wire(wire);
    }

    Bobbin bobbin;
    // ABT #1220: a quick bobbin built here carries synthesised pins only when the setting asks.
    std::optional<OrientationEnum> quickBobbinPins;
    if (settings.get_coil_quick_bobbin_generate_pins()) {
        quickBobbinPins = settings.get_coil_quick_bobbin_pins_orientation();
    }

    // A UI core is a U with its return leg closed by a plate (PIECE_AND_PLATE), wound on a former around one leg
    // exactly as a U two-piece set is (Alf, 2026-11-29). The planar E+plate sets that share the core type are not.
    const bool woundLikeTwoPieceSet = magnetic.get_mutable_core().get_type() == CoreType::TWO_PIECE_SET ||
                                      magnetic.get_mutable_core().get_shape_family() == CoreShapeFamily::UI;
    // A rectangular or planar winding is not put on a quick former: an edgewise or flat coil is wound on the bare
    // window (Alf, 2026-11-30), whichever way the former was asked for.
    auto flatWire = [&magnetic]() {
        return magnetic.get_wire(0).get_type() == WireType::RECTANGULAR || magnetic.get_wire(0).get_type() == WireType::PLANAR;
    };

    if (std::holds_alternative<std::string>(magnetic.get_mutable_coil().get_bobbin())) {
        // "basic" and "Basic" are the same request, the fitted quick former (Alf, 2026-11-29): the lowercase
        // spelling used to fall through to the per-core-type default below. A flat winding keeps the bare window.
        if (std::get<std::string>(magnetic.get_mutable_coil().get_bobbin()) == "Basic" ||
            std::get<std::string>(magnetic.get_mutable_coil().get_bobbin()) == "basic") {
            bobbin = Bobbin::create_quick_bobbin(magnetic.get_mutable_core(), flatWire(), quickBobbinPins);
        }
        else if (std::get<std::string>(magnetic.get_mutable_coil().get_bobbin()) == "Dummy" || std::get<std::string>(magnetic.get_mutable_coil().get_bobbin()) == "None") {
            bobbin = Bobbin::create_quick_bobbin(magnetic.get_mutable_core(), true, quickBobbinPins);
        }
        else {
            bobbin = magnetic.get_mutable_coil().resolve_bobbin();
        }
    }
    else {
        bobbin = magnetic.get_mutable_coil().resolve_bobbin();
    }

    if (!bobbin.get_functional_description() && !bobbin.get_processed_description()) {
        if (woundLikeTwoPieceSet && !flatWire()) {
            bobbin = Bobbin::create_quick_bobbin(magnetic.get_mutable_core(), false, quickBobbinPins);
        }
        else {
            bobbin = Bobbin::create_quick_bobbin(magnetic.get_mutable_core(), true, quickBobbinPins);
        }

    }

    if (!bobbin.get_processed_description()->get_mutable_winding_windows()[0].get_sections_orientation()) {
        auto processedDescription = bobbin.get_processed_description().value();
        if (configuration.contains("windingOrientation")) {
            // Read FROM the configuration: to_json(configuration[...], value) wrote the CONTIGUOUS
            // seed into it, so every requested sections orientation wound CONTIGUOUS.
            const auto windingOrientation = configuration.at("windingOrientation").get<WindingOrientation>();
            processedDescription.get_mutable_winding_windows()[0].set_sections_orientation(windingOrientation);
        }
        else if (magnetic.get_mutable_coil().is_edge_wound_coil()) {
            // An edge-wound coil is a flat spiral: its turns advance RADIALLY, which is what
            // CONTIGUOUS means. That is a property of the winding, not of the core, so it is
            // asked first and holds whatever the core is.
            processedDescription.get_mutable_winding_windows()[0].set_sections_orientation(WindingOrientation::CONTIGUOUS);
        }
        else {
            // ABT #998: this used to switch on the CORE TYPE -- TWO_PIECE_SET got OVERLAPPING
            // and EVERYTHING ELSE fell through to CONTIGUOUS. Core type does not decide which way
            // a coil is wound; the WINDOW does. A round window (a toroid) is wound contiguously
            // because its turns really do advance around the bore, and a rectangular window is
            // wound overlapping because its layers build radially off the former.
            //
            // The old rule swept up every non-two-piece core: drums, rods, molded parts, and the
            // whole PIECE_AND_PLATE family (UI, UT, PQI, drum-ring, drum-semishielded) are all
            // bobbin-wound in a rectangular window and were all being told to wind as spirals.
            // Downstream that seats the winding by the TURN-axis alignment instead of on the
            // former, so a narrow winding floated in the middle of its window -- visible in the
            // browser, and the reason this was found (a 0,191 mm layer centred in a 0,3 mm window
            // at 0,7045 mm instead of resting on the former at 0,650 mm).
            //
            // It is also a latent trap for reclassification: any core moved out of TWO_PIECE_SET
            // silently changed winding orientation as a side effect. Measured, UT and EI do NOT
            // reach this branch today (their catalogue bobbins already carry an orientation, so
            // the guard above skips it) — but that is luck of the data, not a property of the
            // rule, and it is why the rule should not depend on core type at all.
            //
            // Bobbin::get_winding_window_sections_orientation already IS this rule, backed by
            // defaultRoundWindowSectionsOrientation / defaultRectangularWindowSectionsOrientation.
            // Call it rather than restate it.
            processedDescription.get_mutable_winding_windows()[0].set_sections_orientation(
                bobbin.get_winding_window_sections_orientation(0));
        }

        if (configuration.contains("sectionAlignment")) {
            // Read FROM the configuration: to_json(configuration[...], value) wrote the SPREAD seed
            // into it, so every requested sections alignment wound SPREAD.
            const auto coilAlignment = configuration.at("sectionAlignment").get<CoilAlignment>();
            processedDescription.get_mutable_winding_windows()[0].set_sections_alignment(coilAlignment);
        }
        else {
            // A UI on its former stacks its sections on the leg as a U does; a UI without one (the bobbinless WE
            // flat-cable products) keeps the spread alignment of a bare window.
            const bool onFormer = processedDescription.get_wall_thickness() > 0 || processedDescription.get_column_thickness() > 0;
            if (magnetic.get_mutable_core().get_type() == CoreType::TWO_PIECE_SET ||
                (magnetic.get_mutable_core().get_shape_family() == CoreShapeFamily::UI && onFormer)) {
                if (magnetic.get_mutable_coil().is_edge_wound_coil()) {
                    processedDescription.get_mutable_winding_windows()[0].set_sections_alignment(CoilAlignment::SPREAD);
                }
                else {
                    processedDescription.get_mutable_winding_windows()[0].set_sections_alignment(CoilAlignment::CENTERED);
                }
            }
            else {
                processedDescription.get_mutable_winding_windows()[0].set_sections_alignment(CoilAlignment::SPREAD);
            }
        }

        bobbin.set_processed_description(processedDescription);
    }
    // A catalogue former that does not state its column corner gets the one its bore follows:
    // the core column's corner carried out by the wall (Bobbin::set_column_corner_radius_from_core).
    // A declared corner is kept.
    bobbin.set_column_corner_radius_from_core(magnetic.get_mutable_core());
    magnetic.get_mutable_coil().set_bobbin(bobbin);
    // Multi-column winding support: give the coil the core columns so turn lengths
    // around non-main columns can be computed when placement uses non-main windows.
    if (magnetic.get_mutable_core().get_processed_description()) {
        magnetic.get_mutable_coil().set_core_columns(magnetic.get_mutable_core().get_processed_description()->get_columns());
        // ABT #1487 (R3): and the core itself, for the room its outline leaves around the build.
        magnetic.get_mutable_coil().set_core_geometry(magnetic.get_mutable_core());
    }
    // A CLOSED core (drum + seated ring, molded body) has no free azimuth for the
    // terminal leads; its lead exit is part of its construction. Handed to the coil BEFORE wind(),
    // so the leads are laid on the plate-side edge and the reservations carry their runs.
    // A catalogue drumRing (no base plate M) has NO lead exit: the coil carries that refusal and
    // Coil::get_connection_layout -- the 3D/route contract -- throws it. Autocomplete itself, the
    // magnetics and the in-window reservations are untouched, as they were before, so a catalogue
    // drumRing part keeps its inductance and losses; only drawing its leads is refused.
    if (magnetic.get_mutable_core().get_processed_description()) {
        auto& autocompletedCore = magnetic.get_mutable_core();
        if (auto refusal = autocompletedCore.get_lead_exit_refusal()) {
            magnetic.get_mutable_coil().set_core_lead_exit_refusal(refusal.value());
        }
        else {
            magnetic.get_mutable_coil().set_core_lead_exit(autocompletedCore.get_lead_exit_geometry());
        }
        // ABT #2904: a pot core's leads leave through a slot in its wall; the terminal lanes are planned to fit it.
        magnetic.get_mutable_coil().set_core_lead_slot(autocompletedCore.get_lead_slot());
    }

    // ABT #646: real winding is a LAYOUT setting, not a drawing one — wind() reserves the
    // slots the connection leads route through and shortens every layer they cross. A coil
    // that arrives already wound was laid out WITHOUT those corridors, and this function used
    // to keep it verbatim, so switching real winding on changed nothing: the stored layout
    // still put a turn in the corridor, and everything downstream (the Painter's connection
    // views, MVB++'s conductor router) worked from geometry that had never reserved anything.
    // Measured on a 12-turn 2-layer litz design: as stored, layer 1 spans the full 10.2 mm
    // window and turn 6 sits EXACTLY on the input connection's reserved rectangle (100%
    // penetration); re-wound with the flag on, layer 1 is one wire slot shorter at the bottom
    // (9.345 mm) and the turns clear the corridor. Downstream, that stale layout is what made
    // the entrance lead and a dragback coincident and unroutable.
    //
    // So re-wind when real winding is asked for. This CHANGES turn coordinates for a coil that
    // already had them — deliberately: with the flag on, a layout that ignores the corridors is
    // not the design being asked for.
    //
    // NOT for planar: real winding (leads, blocking, connection routing) is not implemented for
    // PCB constructions and MKF refuses it at the machinery that would engage — wind(), the
    // connection-resistance path. There are no lead corridors to reserve on a planar layout, so
    // re-winding one would buy nothing and would turn the refusal into a hard failure of
    // autocomplete itself, i.e. a global display setting would stop every planar design from
    // rendering at all. The gates that own the ruling still fire wherever routing is attempted.
    // ABT #930 / #1496 (Alf, 2026-10-10): a wind that does not fit is never handed back silently.
    // Before, the bool was discarded, with only a warning when no turns came back at all, and
    // layouts with copper outside the window reached the 2D and 3D views and the simulation: with
    // real winding on, 24 of the 107 tests/testData designs the web autocompletes came back that
    // way (LLC_trafo_first: turn 0 10.6 mm below the window floor), and nothing said so.
    //  - A layout MKF planned itself (the coil arrived with no sections, layers or turns) that does
    //    not fit is an error: autocomplete throws COIL_WINDING_ERROR with the reason.
    //  - A layout the design STATES (it arrived with sections, layers or turns of its own) is the
    //    customer's: it is laid out in full as stated, so the views can show where it overflows
    //    (Painter::paint_winding_fit_problems rings every turn outside the window), and the reason
    //    is logged as a WARNING, which a caller collecting the log (Logger::enableCollector) reads.
    //    That holds for a stated layout kept as it is, without a wind, too (planar, or real winding
    //    off): it is judged the same way.
    // The per-candidate wind() callers (CoilAdviser, Impedance, StrayCapacitance) cull on wind()'s
    // false themselves and do not come through here.
    auto& coilToComplete = magnetic.get_mutable_coil();
    const bool layoutIsStated = coilToComplete.get_sections_description() || coilToComplete.get_layers_description() ||
                                (coilToComplete.get_turns_description() && !coilToComplete.get_turns_description()->empty());
    if (magnetic_coil_needs_winding(magnetic)) {
        // ABT #2096 (Alf, 2026-10-26): a stated layout is GIVEN, so its wind may, as a last resort,
        // overflow the window along the turn axis where a planned one is refused (see
        // Coil::preload_layout_is_given). Only for this wind: the guard ends it however it leaves.
        coilToComplete.preload_layout_is_given(layoutIsStated);
        struct LayoutGivenGuard {
            Magnetic& magnetic;
            ~LayoutGivenGuard() { magnetic.get_mutable_coil().clear_layout_is_given(); }
        } layoutGivenGuard{magnetic};
        const bool wound = wind_magnetic_coil_as_described(magnetic, configuration, inputs);
        if (!wound) {
            auto& coil = magnetic.get_mutable_coil();
            const std::string reason = coil.get_last_fit_failure();
            const std::string what =
                std::string("the winding does not fit its window") +
                (settings.get_coil_use_real_winding_geometry() && !coil.is_planar() ? " with real winding geometry" : "") +
                (coil.get_turns_description() ? "" : " (no turns were produced)") +
                (reason.empty() ? std::string(", and the winder did not narrow the reason further") : ": " + reason);
            if (!layoutIsStated) {
                throw CoilException(ErrorCode::COIL_WINDING_ERROR, "Autocomplete could not wind this magnetic: " + what);
            }
            OM_WARNING_M("WindingLayout", "The stated winding layout is laid out as stated, but " + what);
        }
    }
    else if (layoutIsStated) {
        auto& coil = magnetic.get_mutable_coil();
        const bool inside = coil.are_turns_inside_winding_window();
        // are_turns_inside_winding_window names the escaping turn; keep that reason when both fail.
        const std::string outsideReason = inside ? std::string() : coil.get_last_fit_failure();
        const bool fitting = !coil.get_sections_description() || !coil.get_layers_description() ||
                             coil.are_sections_and_layers_fitting();
        if (!inside || !fitting) {
            const std::string reason = !inside ? outsideReason : coil.get_last_fit_failure();
            OM_WARNING_M("WindingLayout", std::string("The stated winding layout is kept as stated, but it does not fit its window") +
                                  (reason.empty() ? std::string(" (its sections or layers overflow)") : ": " + reason));
        }
    }

    // ABT #1172 (WP3, MAS RFC 0013): winding ends terminate on the bobbin's pins. After winding,
    // when the turn positions are final, and before anything reads a connection length; only
    // when the bobbin carries pins[] and some winding end is not on a pin yet. A bobbin without
    // pins keeps today's behaviour (leads end at the window border). assign_pins never overrides
    // a pinName the design gave, and throws on a plan that breaks the rows or the creepage.
    // `bobbin` is the one set on the coil above; winding does not move its pins.
    // ABT #1237: only when Settings coil_connect_leads_to_pins asks for it (off by default).
    // ABT #2268: this writes the assignment into MAS only; the leads' 3D runs to the pins are parked.
    if (settings.get_coil_connect_leads_to_pins() &&
        magnetic.get_mutable_coil().get_turns_description() && bobbin.get_processed_description() &&
        bobbin.get_processed_description()->get_pins() && !bobbin.get_processed_description()->get_pins()->empty() &&
        !magnetic.get_mutable_coil().has_complete_pin_connections()) {
        if (inputs) {
            magnetic.get_mutable_coil().set_inputs(inputs.value());
        }
        magnetic.get_mutable_coil().assign_pins(bobbin, magnetic.get_mutable_core());
    }

    if (magnetic.get_mutable_coil().get_layers_description()) {
        magnetic.get_mutable_coil().resolve_layers_insulation_materials();
    }

    return magnetic;
}

std::map<std::string, double> normalize_scoring(std::map<std::string, double> scoring, double weight, std::map<std::string, bool> filterConfiguration) {
    return normalize_scoring(scoring, weight, filterConfiguration["invert"], filterConfiguration["log"]);
}

std::map<std::string, double> normalize_scoring(std::map<std::string, double> scoring, OpenMagnetics::MagneticFilterOperation filterConfiguration) {
    return normalize_scoring(scoring, filterConfiguration.get_weight(), filterConfiguration.get_invert(), filterConfiguration.get_log());
}

std::map<std::string, double> normalize_scoring(std::map<std::string, double> scoring, double weight, bool invert, bool log) {
    if (scoring.empty()) {
        return {};
    }
    using pair_type = decltype(scoring)::value_type;
    double maximumScoring = (*std::max_element(
        std::begin(scoring), std::end(scoring),
        [] (const pair_type & p1, const pair_type & p2) {return p1.second < p2.second; }
    )).second;
    double minimumScoring = (*std::min_element(
        std::begin(scoring), std::end(scoring),
        [] (const pair_type & p1, const pair_type & p2) {return p1.second < p2.second; }
    )).second;
    std::map<std::string, double> normalizedScorings;

    if (log && minimumScoring == 0) {
        minimumScoring = 1e-10;
    }

    double difference;
    if (log) {
        difference = std::log10(maximumScoring) - std::log10(minimumScoring);
    }
    else {
        difference = maximumScoring - minimumScoring;
    }

    for (auto [key, value] : scoring) {
        if (std::isnan(value)) {
            throw std::invalid_argument("scoring cannot be nan in normalize_scoring");
        }
        // A raw score of exactly 0 under log would be log10(0) = -inf; clamp to the
        // same floor as minimumScoring so the batch stays finite.
        if (log && value == 0) {
            value = 1e-10;
        }
        double normalizedScoring = 0;
        if (maximumScoring != minimumScoring) {

            if (log){
                if (invert) {
                    normalizedScoring += weight * (1 - (std::log10(value) - std::log10(minimumScoring)) / difference);
                }
                else {
                    normalizedScoring += weight * (std::log10(value) - std::log10(minimumScoring)) / difference;
                }
            }
            else {
                if (invert) {
                    normalizedScoring += weight * (1 - (value - minimumScoring) / difference);
                }
                else {
                    normalizedScoring += weight * (value - minimumScoring) / difference;
                }
            }
        }
        else {
            normalizedScoring += weight;
        }
        normalizedScorings[key] = normalizedScoring;
    }

    return normalizedScorings;
}

std::vector<double> normalize_scoring(std::vector<double> scoring, double weight, std::map<std::string, bool> filterConfiguration) {
    return normalize_scoring(scoring, weight, filterConfiguration["invert"], filterConfiguration["log"]);
}

std::vector<double> normalize_scoring(std::vector<double> scoring, OpenMagnetics::MagneticFilterOperation filterConfiguration) {
    return normalize_scoring(scoring, filterConfiguration.get_weight(), filterConfiguration.get_invert(), filterConfiguration.get_log());
}

std::vector<double> normalize_scoring(std::vector<double> scoring, double weight, bool invert, bool log) {
    if (scoring.empty()) {
        return {};
    }
    double maximumScoring = *std::max_element(scoring.begin(), scoring.end());
    double minimumScoring = *std::min_element(scoring.begin(), scoring.end());
    std::vector<double> normalizedScorings;

    // Same log-of-zero clamp as the map overload above: without it one raw score of
    // exactly 0 under log makes the whole batch -inf/NaN and silently poisons the sort.
    if (log && minimumScoring == 0) {
        minimumScoring = 1e-10;
    }

    for (size_t i = 0; i < scoring.size(); ++i) {
        double normalizedScoring = 0;
        if (std::isnan(scoring[i])) {
            throw std::invalid_argument("scoring cannot be nan in normalize_scoring");
        }
        double value = scoring[i];
        if (log && value == 0) {
            value = 1e-10;
        }
        if (maximumScoring != minimumScoring) {

            if (log){
                if (invert) {
                    normalizedScoring += weight * (1 - (std::log10(value) - std::log10(minimumScoring)) / (std::log10(maximumScoring) - std::log10(minimumScoring)));
                }
                else {
                    normalizedScoring += weight * (std::log10(value) - std::log10(minimumScoring)) / (std::log10(maximumScoring) - std::log10(minimumScoring));
                }
            }
            else {
                if (invert) {
                    normalizedScoring += weight * (1 - (value - minimumScoring) / (maximumScoring - minimumScoring));
                }
                else {
                    normalizedScoring += weight * (value - minimumScoring) / (maximumScoring - minimumScoring);
                }
            }
        }
        else {
            normalizedScoring += weight;
        }
        normalizedScorings.push_back(normalizedScoring);
    }

    return normalizedScorings;
}


void normalize_scoring(std::vector<std::pair<Mas, double>>* masesWithScoring, std::vector<double> scoring, double weight, std::map<std::string, bool> filterConfiguration) {
    auto normalizedScorings = OpenMagnetics::normalize_scoring(scoring, weight, filterConfiguration);

    for (size_t i = 0; i < (*masesWithScoring).size(); ++i) {
        (*masesWithScoring)[i].second += normalizedScorings[i];
    }
}

void normalize_scoring(std::vector<std::pair<Mas, double>>* masesWithScoring, std::vector<double> scoring, MagneticFilterOperation filterConfiguration) {
    auto normalizedScorings = OpenMagnetics::normalize_scoring(scoring, filterConfiguration);

    for (size_t i = 0; i < (*masesWithScoring).size(); ++i) {
        (*masesWithScoring)[i].second += normalizedScorings[i];
    }
}

std::string generate_random_string(size_t length) {
    std::mt19937 generator(std::random_device{}());
    std::string characters = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz";

    std::shuffle(characters.begin(), characters.end(), generator);
    return characters.substr(0, length);
}

size_t find_closest_index(std::vector<double> vector, double value) {
    // Corner cases
    if (value <= vector.front())
        return 0;
    if (value >= vector.back())
        return vector.size() - 1;

    // Doing binary search
    size_t i = 0, j = vector.size(), mid = 0;
    while (i < j) {
        mid = (i + j) / 2;

        if (vector[mid] == value)
            return mid;

        /* If value is less than vectoray element,
            then search in left */

        if (value < vector[mid]) {

            // If value is greater than previous
            // to mid, return closest of two
            if (mid > 0 && value > vector[mid - 1])
                if (value - vector[mid - 1] >= vector[mid] - value) {
                    return mid;
                }

            /* Repeat for left half */
            j = mid;
        }

        // If value is greater than mid
        else {
            if (mid < vector.size() - 1 && value < vector[mid + 1])
                if (value - vector[mid] >= vector[mid + 1] - value) {
                    return mid + 1;
                }
            // update i
            i = mid + 1; 
        }
    }

    // Only single element left after search
    return mid;
}

double get_closest(double val1, double val2, double value) {
    if (value - val1 >= val2 - value)
        return val2;
    else
        return val1;
}


template <typename Sentence1,
                    typename Iterable, typename Sentence2 = typename Iterable::value_type>
std::vector<std::pair<Sentence2, double>>
extract(const Sentence1& query, const Iterable& choices, const double score_cutoff = 0.0)
{
    std::vector<std::pair<Sentence2, double>> results;

    rapidfuzz::fuzz::CachedRatio<typename Sentence1::value_type> scorer(query);

    for (const auto& choice : choices) {
        double score = scorer.similarity(choice, score_cutoff);

        if (score >= score_cutoff) {
            results.emplace_back(choice, score);
        }
    }

    return results;
}

template <typename Sentence1, typename Iterable, typename Sentence2 = typename Iterable::value_type>
std::optional<std::pair<Sentence2, double>>
extractOne(const Sentence1& query, const Iterable& choices, const double score_cutoff = 0.0)
{
    bool match_found = false;
    double best_score = score_cutoff;
    Sentence2 best_match;

    rapidfuzz::fuzz::CachedRatio<typename Sentence1::value_type> scorer(query);

    for (const auto& choice : choices) {
        double score = scorer.similarity(choice, best_score);

        if (score >= best_score) {
            match_found = true;
            best_score = score;
            best_match = choice;
        }
    }

    if (!match_found) {
        return std::nullopt;
    }

    return std::make_pair(best_match, best_score);
}


std::vector<std::string> try_extract_core_shape_names(std::string coreShapeText) {
    auto coreShapeNames = OpenMagnetics::get_core_shape_names();
    auto results = extract(coreShapeText, coreShapeNames, 80);
    if (results.size() == 0) {
        results = extract(coreShapeText, coreShapeNames, 50);
    }
    sort(results.begin(), results.end(), [](std::pair<std::string, double>& b1, std::pair<std::string, double>& b2) {
        return b1.second > b2.second;
    });

    std::vector<std::string> coreShapeCandidates;
    for (auto [coreShapeName, score] : results) {
        coreShapeCandidates.push_back(coreShapeName);
    }

    return coreShapeCandidates;
}

std::optional<MAS::CoreShape> try_extract_core_shape(std::string coreShapeText) {
    auto coreShapeCandidates = try_extract_core_shape_names(coreShapeText);
    if (coreShapeCandidates.size() == 0) {
        return std::nullopt;
    }
    auto coreShape = OpenMagnetics::find_core_shape_by_name(coreShapeCandidates[0]);

    return coreShape;
}

std::vector<std::string> try_extract_core_material_names(std::string coreMaterialText) {

    std::vector<std::string> coreMaterialsNames;
    std::vector<std::string> coreMaterialsCandidates = OpenMagnetics::split(coreMaterialText, " ");
    auto coreMaterialsNamesInMAS = OpenMagnetics::get_core_material_names();
    for (auto coreMaterialsCandidate : coreMaterialsCandidates) {
        auto result = extractOne(coreMaterialsCandidate, coreMaterialsNamesInMAS, 90);
        if (result) {
            coreMaterialsNames.push_back(result->first);
        }
    }

    return coreMaterialsNames;
}

std::optional<MAS::CoreMaterial> try_extract_core_material(std::string coreMaterialText) {

    auto coreMaterialsNames = try_extract_core_material_names(coreMaterialText);
    if (coreMaterialsNames.size() == 0) {
        return std::nullopt;
    }

    MAS::CoreMaterial coreMaterial;
    coreMaterial.set_name("Dummy");
    for (auto coreMaterialsName : coreMaterialsNames) {
        if (coreMaterial.get_name() == "Dummy") {
            coreMaterial = OpenMagnetics::find_core_material_by_name(coreMaterialsName);
        }
        else {
            std::vector<std::string> alternatives;
            if (coreMaterial.get_alternatives()) {
                alternatives = coreMaterial.get_alternatives().value();
            }
            alternatives.push_back(coreMaterialsName);
            coreMaterial.set_alternatives(alternatives);
        }
    }
    return coreMaterial;
}

std::vector<MAS::CoreGap> extract_core_gapping(OpenMagnetics::Core ungappedCore, int64_t numberTurns, double inductance) {
    OpenMagnetics::Coil coil;
    OpenMagnetics::Winding winding;
    winding.set_number_turns(numberTurns);
    coil.get_mutable_functional_description().push_back(winding);

    OpenMagnetics::MagnetizingInductance magnetizingInductanceModel("ZHANG");  // hardcoded
    ungappedCore.process_data();
    OpenMagnetics::Inputs inputs;
    MAS::DesignRequirements designRequirements;
    DimensionWithTolerance inductanceWithTolerance;
    inductanceWithTolerance.set_nominal(OpenMagnetics::roundFloat(inductance, 10));
    designRequirements.set_magnetizing_inductance(inductanceWithTolerance);
    inputs.set_design_requirements(designRequirements);

    if (ungappedCore.get_shape_family() != CoreShapeFamily::T) {
        auto gapping =  magnetizingInductanceModel.calculate_gapping_from_number_turns_and_inductance(ungappedCore, coil, &inputs, OpenMagnetics::GappingType::GROUND);
        ungappedCore.get_mutable_functional_description().set_gapping(gapping);
        ungappedCore.process_gap_or_throw();
    }

    return ungappedCore.get_functional_description().get_gapping();
}


Inputs get_defaults_inputs(OpenMagnetics::Magnetic magnetic) {
    OpenMagnetics::Inputs inputs;
    MAS::DesignRequirements designRequirements;
    designRequirements.set_name("Default Requirements");
    designRequirements.get_mutable_turns_ratios().clear();
    auto turnsRatios = magnetic.get_turns_ratios();
    for (auto turnsRatio : turnsRatios) {
        MAS::DimensionWithTolerance turnsRatioWithTolerance;
        // Floor (not round) the realized turns ratio to 2 decimals: the reflected secondary voltage and
        // hence the required duty RISE with the turns ratio, so a maximum-duty-constrained design sits at
        // the largest ratio meeting D <= maximumDutyCycle. Rounding UP would push the recomputed duty past
        // the ceiling and trip the duty check; flooring keeps the realized design within the ceiling.
        turnsRatioWithTolerance.set_nominal(OpenMagnetics::floorFloat(turnsRatio, 2));
        designRequirements.get_mutable_turns_ratios().push_back(turnsRatioWithTolerance);
    }
    auto operatingPoint = OpenMagnetics::Inputs::create_quick_operating_point_only_current(100000, 100e-6, 25, MAS::WaveformLabel::SINUSOIDAL, 0.01, 0.5, 0, turnsRatios).get_operating_points()[0];

    OpenMagnetics::MagnetizingInductance magnetizingInductanceModel("ZHANG");  // hardcoded
    auto core = magnetic.get_core();
    auto coil = magnetic.get_coil();
    magnetic.set_core(core);
    auto aux = magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(magnetic, &operatingPoint);
    double magnetizingInductance = magnetizingInductanceModel.calculate_inductance_from_number_turns_and_gapping(core, coil).get_magnetizing_inductance().get_nominal().value();

    MAS::DimensionWithTolerance inductanceWithTolerance;
    inductanceWithTolerance.set_nominal(OpenMagnetics::roundFloat(magnetizingInductance, 10));
    designRequirements.set_magnetizing_inductance(inductanceWithTolerance);
    std::vector<IsolationSide> isolationSides;
    for (size_t windingIndex = 0; windingIndex < turnsRatios.size() + 1; ++windingIndex) {
        isolationSides.push_back(OpenMagnetics::get_isolation_side_from_index(windingIndex));
    }
    designRequirements.set_isolation_sides(isolationSides);


    inputs.set_design_requirements(designRequirements);
    inputs.set_operating_points({operatingPoint});
    return inputs;
}

std::string describe_turn_for_people(const Coil& coil, size_t turnIndex) {
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("the coil has no turns to name turn " + std::to_string(turnIndex + 1) + " by");
    }
    const auto turns = coil.get_turns_description().value();   // bound: never index a temporary
    if (turnIndex >= turns.size()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "The coil has " + std::to_string(turns.size()) +
                                    " turns, so it has no turn " + std::to_string(turnIndex + 1));
    }
    const auto& turn = turns[turnIndex];
    size_t position = 0;
    for (size_t index = 0; index <= turnIndex; ++index) {
        if (turns[index].get_winding() == turn.get_winding() && turns[index].get_parallel() == turn.get_parallel()) {
            ++position;
        }
    }
    std::string description = "turn " + std::to_string(position);
    const auto& windings = coil.get_functional_description();
    auto winding = std::find_if(windings.begin(), windings.end(),
                                [&](const auto& candidate) { return candidate.get_name() == turn.get_winding(); });
    if (winding == windings.end()) {
        throw InvalidInputException(ErrorCode::INVALID_INPUT, "Turn " + std::to_string(turnIndex + 1) + " of the coil belongs to winding '" +
                                    turn.get_winding() + "', which the coil does not have");
    }
    if (winding->get_number_parallels() > 1) {
        description += " of parallel " + std::to_string(turn.get_parallel() + 1);
    }
    return description + " of winding '" + turn.get_winding() + "'";
}

std::string describe_turn_for_people(const Coil& coil, const std::string& turnName) {
    if (!coil.get_turns_description()) {
        throw CoilNotProcessedException("the coil has no turns to name turn '" + turnName + "' by");
    }
    const auto turns = coil.get_turns_description().value();
    for (size_t index = 0; index < turns.size(); ++index) {
        if (turns[index].get_name() == turnName) {
            return describe_turn_for_people(coil, index);
        }
    }
    throw InvalidInputException(ErrorCode::INVALID_INPUT, "The coil has no turn named '" + turnName + "'");
}

std::string describe_lead_for_people(const Coil& coil, const std::string& leadName) {
    for (const std::string kind : {"entrance", "exit"}) {
        const std::string prefix = kind + " lead of '";
        if (leadName.size() > prefix.size() + 1 && leadName.compare(0, prefix.size(), prefix) == 0 && leadName.back() == '\'') {
            const std::string turnName = leadName.substr(prefix.size(), leadName.size() - prefix.size() - 1);
            return kind + " lead of " + describe_turn_for_people(coil, turnName);
        }
    }
    throw InvalidInputException(ErrorCode::INVALID_INPUT, "'" + leadName + "' is not a lead's name: a lead is named "
                                "\"entrance lead of '<turn>'\" or \"exit lead of '<turn>'\"");
}

std::string describe_operating_point_for_people(const OperatingPoint& operatingPoint, size_t operatingPointIndex) {
    if (operatingPoint.get_name() && !operatingPoint.get_name()->empty()) {
        return "operating point '" + operatingPoint.get_name().value() + "'";
    }
    return "operating point " + std::to_string(operatingPointIndex + 1);
}

std::string describe_winding_for_people(const std::string& windingName, size_t windingIndex) {
    if (!windingName.empty()) {
        return "winding '" + windingName + "'";
    }
    return "winding " + std::to_string(windingIndex + 1);
}

} // namespace OpenMagnetics
