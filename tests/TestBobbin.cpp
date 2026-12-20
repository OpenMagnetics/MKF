#include <source_location>
#include <algorithm>
#include "constructive_models/Bobbin.h"
#include "constructive_models/BobbinFamilyGeometry.h"
#include "constructive_models/Coil.h"
#include "support/Settings.h"
#include "constructive_models/Core.h"
#include "support/Utils.h"
#include "TestingUtils.h"
#include "json.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <filesystem>
#include <functional>
#include <optional>
#include <cmath>
#include <fstream>
#include <iostream>
#include <magic_enum.hpp>
#include <numbers>
#include <thread>
#include <vector>
using json = nlohmann::json;
#include <typeinfo>

using namespace MAS;
using namespace OpenMagnetics;

namespace {
const auto masPath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("MAS/").string();
const double max_error = 0.05;

// ABT #107: every named-catalogue bobbin family must store the winding-window
// x-coordinate as the window CENTRE (consumers compute left = coords[0] - width/2,
// matching create_quick_bobbin). This regression test locks that convention across
// both historical bug classes so the three coexisting conventions can never return:
//   - inner-edge families (E/EP/PM/RM/EFD) that stored only the column surface, and
//   - full-diameter families (ETD/PQ/EC) that stored 2× the inner radius (the centre
//     ended up beyond the window's own outer edge).
// The invariant checked for each: coords[0] - width/2 == the column-surface inner
// edge (positive, sane), i.e. coords[0] is the true centre. Values captured from the
// datasheet dimensions of the named bobbins below.
TEST_CASE("Bobbin winding window coordinate is the window centre (ABT #107)",
          "[constructive-model][bobbin][abt107]") {
    struct Case { std::string name; double expectedInnerEdge; };
    // RM 10  (round, inner-edge family): D2/2 = 0.0062, width (D1-D2)/2 = 0.00425
    // EC 35  (round, full-diameter family): D2/2 = 0.0061, width (D1-D2)/2 = 0.004675
    const std::vector<Case> cases = {
        {"Bobbin RM 10", 0.0062},
        {"Bobbin EC 35", 0.0061},
    };
    for (const auto& c : cases) {
        auto bobbin = OpenMagnetics::find_bobbin_by_name(c.name);
        auto proc = bobbin.get_processed_description().value();
        auto windingWindows = proc.get_winding_windows();
        REQUIRE(!windingWindows.empty());
        REQUIRE(windingWindows[0].get_coordinates().has_value());
        REQUIRE(windingWindows[0].get_width().has_value());
        double centre = windingWindows[0].get_coordinates().value()[0];
        double width = windingWindows[0].get_width().value();
        double leftEdge = centre - width / 2;
        INFO("bobbin=" << c.name << " centre=" << centre << " width=" << width << " leftEdge=" << leftEdge);
        // Left edge sits at the column surface, not inside the column or at 2× it.
        REQUIRE_THAT(leftEdge, Catch::Matchers::WithinRel(c.expectedInnerEdge, 1e-6));
        // Centre is strictly outside the column surface (the historical inner-edge bug
        // put the centre AT the surface; the full-diameter bug put it past the far edge).
        REQUIRE(centre > leftEdge);
        REQUIRE(centre < leftEdge + width);
    }
}

// The E19_5 sample (rectangular E family) exercises the third processor path.
TEST_CASE("Bobbin E sample winding window is centred (ABT #107)",
          "[constructive-model][bobbin][abt107]") {
    auto wireFilePath = masPath + "samples/magnetic/bobbin/bobbin_E19_5.json";
    std::ifstream json_file(wireFilePath);
    auto bobbinJson = json::parse(json_file);
    OpenMagnetics::Bobbin bobbin(bobbinJson);
    auto proc = bobbin.get_processed_description().value();
    auto windingWindows = proc.get_winding_windows();
    double centre = windingWindows[0].get_coordinates().value()[0];
    double width = windingWindows[0].get_width().value();
    // Inner edge = f/2 + s1 = 0.00485/2 + 0.0008 = 0.003225 (column surface).
    REQUIRE_THAT(centre - width / 2, Catch::Matchers::WithinRel(0.003225, 1e-6));
}

// ABT #107: the CORE winding-window coordinate must also be the window CENTRE.
// The E-family core pieces stored only the inner edge (F/2); consumers (PainterImpl,
// create_quick_bobbin sign check) and the U/Ur/C pieces expect the centre. Invariant:
// window left edge (coords[0] - width/2) == central-column half-width (the column surface).
TEST_CASE("Core winding window coordinate is the window centre (ABT #107)",
          "[constructive-model][core][abt107]") {
    auto core = OpenMagnetics::Core::create_quick_core("E 42/21/15", "3C97");
    auto processed = core.get_processed_description().value();
    auto windingWindows = processed.get_winding_windows();
    auto columns = processed.get_columns();
    REQUIRE(!windingWindows.empty());
    REQUIRE(!columns.empty());
    double centre = windingWindows[0].get_coordinates().value()[0];
    double width = windingWindows[0].get_width().value();
    double columnHalfWidth = columns[0].get_width() / 2;   // F/2, the central-column surface
    INFO("centre=" << centre << " width=" << width << " columnHalfWidth=" << columnHalfWidth);
    REQUIRE_THAT(centre - width / 2, Catch::Matchers::WithinRel(columnHalfWidth, 1e-6));
    REQUIRE(centre > columnHalfWidth);   // strictly outside the column surface (was AT it before the fix)
}

TEST_CASE("Sample_Bobbin", "[constructive-model][bobbin]") {
    auto wireFilePath = masPath + "samples/magnetic/bobbin/bobbin_E19_5.json";
    std::ifstream json_file(wireFilePath);
    auto bobbinJson = json::parse(json_file);

    OpenMagnetics::Bobbin bobbin(bobbinJson);

    double expectedColumnThickness = 0.00080;
    double expectedWallThickness = 0.00080;

    REQUIRE_THAT(expectedColumnThickness, Catch::Matchers::WithinAbs(bobbin.get_processed_description().value().get_column_thickness(), max_error * expectedColumnThickness));
    REQUIRE_THAT(expectedWallThickness, Catch::Matchers::WithinAbs(bobbin.get_processed_description().value().get_wall_thickness(), max_error * expectedWallThickness));
}

TEST_CASE("Get_Filling_Factors_Bobbin_Medium", "[constructive-model][bobbin]") {
    auto fillingFactor = OpenMagnetics::Bobbin::get_filling_factor(0.009, 0.0275);

    // ABT #1582, re-pinned with Alf's approval (2026-11-01): 0.715 dated from the 2023-24 bobbin catalogue. Since
    // MAS c201a3b (18 TDK/Ferroxcube bobbins) the fits run through more formers, and a knot where formers tie on
    // window width or height now takes the former with the smallest catalogue name (Bobbin::select_tied_samples)
    // instead of whichever came first in an unstable sort: 0.722 here (the keep-first fit read 0.600).
    double expectedValue = 0.722;

    REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(fillingFactor, max_error * expectedValue));
}

// ABT #1582: when catalogue formers tie on a fit's x, the knot takes the former with the lexicographically smallest
// catalogue name (then the smallest y), never an average, and the knots do not depend on the order the catalogue
// lists the formers in. The fits used to keep the FIRST former of each tie after an unstable sort, so adding
// unrelated rows to the catalogue changed which tied former a knot took.
TEST_CASE("Bobbin interpolator knots take the tied former with the smallest name, whatever their order", "[constructive-model][bobbin]") {
    std::vector<OpenMagnetics::Bobbin::FitSample> samples = {
        {0.003, "C", 0.70}, {0.0275, "EER 42L vertical", 0.489}, {0.009, "M", 0.1}, {0.0275, "EER 42L horizontal", 0.734},
        {0.009, "Z", 0.2}, {0.009 + 5e-10, "B", 0.7}, {0.001, "A", 0.5}};
    auto [x, y] = OpenMagnetics::Bobbin::select_tied_samples(samples);
    REQUIRE(x.size() == 4);
    CHECK(x[0] == 0.001);
    CHECK(x[1] == 0.003);
    CHECK(x[2] == 0.009 + 5e-10);
    CHECK(x[3] == 0.0275);
    CHECK(y[0] == 0.5);
    CHECK(y[1] == 0.70);
    CHECK(y[2] == 0.7);
    CHECK(y[3] == 0.734);

    // The same samples in every other order give the same knots, bit for bit.
    auto byAll = [](const OpenMagnetics::Bobbin::FitSample& a, const OpenMagnetics::Bobbin::FitSample& b) {
        return std::tie(a.x, a.formerName, a.y) < std::tie(b.x, b.formerName, b.y);
    };
    std::sort(samples.begin(), samples.end(), byAll);
    do {
        auto [permutedX, permutedY] = OpenMagnetics::Bobbin::select_tied_samples(samples);
        REQUIRE(permutedX == x);
        REQUIRE(permutedY == y);
    } while (std::next_permutation(samples.begin(), samples.end(), byAll));
}

TEST_CASE("Get_Filling_Factors_Bobbin_Small", "[constructive-model][bobbin]") {
    auto fillingFactor = OpenMagnetics::Bobbin::get_filling_factor(0.002, 0.005);

    double expectedValue = 0.53;

    REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(fillingFactor, max_error * expectedValue));
}

TEST_CASE("Get_Filling_Factors_Bobbin_Large", "[constructive-model][bobbin]") {
    auto fillingFactor = OpenMagnetics::Bobbin::get_filling_factor(0.019, 0.057);

    double expectedValue = 0.725;

    REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(fillingFactor, max_error * expectedValue));
}

TEST_CASE("Get_Filling_Factors_Bobbin_Outside_Above", "[constructive-model][bobbin]") {
    auto fillingFactor = OpenMagnetics::Bobbin::get_filling_factor(1, 1);

    double expectedValue = 0.79;

    REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(fillingFactor, max_error * expectedValue));
}

TEST_CASE("Get_Filling_Factors_Bobbin_Outside_Below", "[constructive-model][bobbin]") {
    auto fillingFactor = OpenMagnetics::Bobbin::get_filling_factor(0, 0);

    double expectedValue = 0.377;

    REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(fillingFactor, max_error * expectedValue));
}

TEST_CASE("Get_Winding_Window_Dimensions_Medium", "[constructive-model][bobbin]") {
    auto windingWindowDimensions = OpenMagnetics::Bobbin::get_winding_window_dimensions(0.012, 0.027);

    double expectedWidthValue = 0.00985;
    double expectedHeightValue = 0.02335;
    double width = windingWindowDimensions[0];
    double height = windingWindowDimensions[1];

    REQUIRE_THAT(expectedWidthValue, Catch::Matchers::WithinAbs(width, max_error * expectedWidthValue));
    REQUIRE_THAT(expectedHeightValue, Catch::Matchers::WithinAbs(height, max_error * expectedHeightValue));
}

TEST_CASE("Get_Winding_Window_Dimensions_Too_Small", "[constructive-model][bobbin]") {
    auto windingWindowDimensions = OpenMagnetics::Bobbin::get_winding_window_dimensions(0.001, 0.002);

    // ABT #1582, re-pinned with Alf's approval (2026-10-31) to what the fits give since MAS c201a3b's 18 bobbins:
    // 0.669 mm x 1.448 mm inside a 1 mm x 2 mm core window (0.5 mm x 1.1 mm dated from the 2023-24 catalogue).
    // The tied-former tiebreak (Bobbin::select_tied_samples, smallest catalogue name) does not move these.
    double expectedWidthValue = 0.000669;
    double expectedHeightValue = 0.001448;
    double width = windingWindowDimensions[0];
    double height = windingWindowDimensions[1];

    REQUIRE_THAT(expectedWidthValue, Catch::Matchers::WithinAbs(width, max_error * expectedWidthValue));
    REQUIRE_THAT(expectedHeightValue, Catch::Matchers::WithinAbs(height, max_error * expectedHeightValue));
}

TEST_CASE("Get_Winding_Window_Dimensions_Too_Large", "[constructive-model][bobbin][smoke-test]") {
    auto windingWindowDimensions = OpenMagnetics::Bobbin::get_winding_window_dimensions(0.1, 0.1);

    double expectedWidthValue = 0.0951;
    double expectedHeightValue = 0.0943;
    double width = windingWindowDimensions[0];
    double height = windingWindowDimensions[1];

    REQUIRE_THAT(expectedWidthValue, Catch::Matchers::WithinAbs(width, max_error * expectedWidthValue));
    REQUIRE_THAT(expectedHeightValue, Catch::Matchers::WithinAbs(height, max_error * expectedHeightValue));
}

TEST_CASE("Get_Winding_Window_Dimensions_Ei_Lamination_Uses_Its_Own_Former", "[constructive-model][bobbin]") {
    // An EI lamination (M 55/21: E piece closed by an I bar) holds the whole 10.5 mm x 38 mm window in its E.
    // The bobbin fit used to double every piece's window as for a two-piece set, so the Norwe M formers were
    // filed against a 76 mm window and this call threw INVALID_BOBBIN_DATA for every M core with a former.
    json coreJson = {{"name", "M 55/21"},
                     {"functionalDescription", {{"type", "piece and plate"}, {"material", "3C95"}, {"shape", "M 55/21"},
                                                {"gapping", json::array()}, {"numberStacks", 1}}}};
    OpenMagnetics::Core core(coreJson);
    auto windingWindowDimensions = OpenMagnetics::Bobbin::get_winding_window_dimensions(core);
    REQUIRE(windingWindowDimensions[0] > 0);
    REQUIRE(windingWindowDimensions[0] < 0.0105);
    REQUIRE(windingWindowDimensions[1] > 0.5 * 0.038);
    REQUIRE(windingWindowDimensions[1] < 0.038);
}

TEST_CASE("Get_Winding_Window_Dimensions_Error", "[constructive-model][bobbin]") {
    auto windingWindowDimensions = OpenMagnetics::Bobbin::get_winding_window_dimensions(0.003325, 0.0108);

    double expectedWidthValue =  0.00245;
    double expectedHeightValue = 0.0094;
    double width = windingWindowDimensions[0];
    double height = windingWindowDimensions[1];

    REQUIRE_THAT(expectedWidthValue, Catch::Matchers::WithinAbs(width, max_error * expectedWidthValue));
    REQUIRE_THAT(expectedHeightValue, Catch::Matchers::WithinAbs(height, max_error * expectedHeightValue));
}

TEST_CASE("Get_Winding_Window_Dimensions_E_51", "[constructive-model][bobbin]") {
    auto core = OpenMagneticsTesting::get_quick_core("ER 51/10/38", json::parse("[]"), 1, "Dummy");
    auto coreWindingWindow = core.get_processed_description()->get_winding_windows()[0];
    auto windingWindowDimensions = OpenMagnetics::Bobbin::get_winding_window_dimensions(coreWindingWindow.get_width().value(), coreWindingWindow.get_height().value());

    auto widthThickness = coreWindingWindow.get_width().value() - windingWindowDimensions[0];
    auto heightThickness = (coreWindingWindow.get_height().value() - windingWindowDimensions[1]) / 2;

    REQUIRE(heightThickness <= widthThickness * 1.2);
}

TEST_CASE("Get_Winding_Window_Dimensions_All_Shapes_With_Bobbin", "[constructive-model][bobbin]") {
    settings.set_use_toroidal_cores(true);
    auto shapeNames = get_core_shape_names();
    for (auto shapeName : shapeNames) {
        if (shapeName.contains("PQI") || shapeName.contains("R ") || shapeName.contains("T ") || shapeName.contains("UI ")) {
            continue;
        }
        auto core = OpenMagneticsTesting::get_quick_core(shapeName, json::parse("[]"), 1, "Dummy");
        auto coreWindingWindow = core.get_processed_description()->get_winding_windows()[0];
        auto windingWindowDimensions = OpenMagnetics::Bobbin::get_winding_window_dimensions(coreWindingWindow.get_width().value(), coreWindingWindow.get_height().value());

        // The bobbin winding window must be positive and fit inside the core winding window.
        INFO("Shape: " << shapeName);
        REQUIRE(windingWindowDimensions.size() == 2);
        CHECK(windingWindowDimensions[0] > 0);
        CHECK(windingWindowDimensions[0] <= coreWindingWindow.get_width().value());
        CHECK(windingWindowDimensions[1] > 0);
        CHECK(windingWindowDimensions[1] <= coreWindingWindow.get_height().value());
    }
}

TEST_CASE("Create_Bobbin_With_Thickness", "[constructive-model][bobbin]") {
    settings.set_use_toroidal_cores(true);
    auto shapeNames = get_core_shape_names();
    for (auto shapeName : shapeNames) {
        if (shapeName.contains("PQI") || shapeName.contains("R ") || shapeName.contains("T ") || shapeName.contains("UI ")) {
            continue;
        }
        auto core = OpenMagneticsTesting::get_quick_core(shapeName, json::parse("[]"), 1, "Dummy");
        auto coreWindingWindow = core.get_processed_description()->get_winding_windows()[0];
        double wallThickness = coreWindingWindow.get_height().value() * 0.1;
        double columnThickness = coreWindingWindow.get_width().value() * 0.1;
        auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, wallThickness, columnThickness);
        REQUIRE_THAT(wallThickness, Catch::Matchers::WithinAbs(bobbin.get_processed_description().value().get_wall_thickness(), max_error * wallThickness));
        REQUIRE_THAT(columnThickness, Catch::Matchers::WithinAbs(bobbin.get_processed_description().value().get_column_thickness(), max_error * columnThickness));
    }
}

// ABT #631: a bobbin catalogue row that points at a core shape MAS does not ship (34 of
// the 504 shipped bobbins do: 10 "EI …", 24 "M …") must be SKIPPED by the interpolator
// fit, and the skip must not be spelled as throw-and-catch. Wherever MKF is compiled with
// exception catching disabled — the Emscripten default, and how MVB++'s WASM module builds
// it — a catch handler is deleted outright, so a throw-and-catch skip becomes a fatal error
// that escapes to the caller: in the browser the first such row ("Bobbin EI 101/50") took
// down every design whose bobbin or core shape was given by NAME. The load must also SAY
// what it dropped; a bare `continue` is how 34 dangling references went unnoticed.
TEST_CASE("Unresolvable bobbin catalogue rows are skipped without throwing (ABT #631)",
          "[constructive-model][bobbin][abt631]" "[smoke-test]") {
    SECTION("core shape lookup can be asked instead of thrown at") {
        CHECK(OpenMagnetics::core_shape_exists("ETD 49/25/16"));
        CHECK(OpenMagnetics::try_find_core_shape_by_name("ETD 49/25/16").has_value());
        // The name the browser build died on. It is a real bobbin's shape reference and
        // NOT a shape MAS ships; asking must answer "no", not throw.
        CHECK_FALSE(OpenMagnetics::core_shape_exists("EI 101/50"));
        CHECK_FALSE(OpenMagnetics::try_find_core_shape_by_name("EI 101/50").has_value());
        CHECK_THROWS_AS(OpenMagnetics::find_core_shape_by_name("EI 101/50"), OpenMagnetics::CoreException);
    }

    SECTION("the shipped catalogue still carries the dangling references it always did") {
        auto bobbin = OpenMagnetics::find_bobbin_by_name("Bobbin EI 101/50");
        REQUIRE(bobbin.get_functional_description());
        CHECK(bobbin.get_functional_description()->get_shape() == "EI 101/50");
        CHECK_FALSE(OpenMagnetics::core_shape_exists(bobbin.get_functional_description()->get_shape()));
    }

    SECTION("an injected dangling row is skipped, reported, and does not break the fit") {
        // Poison the shared catalogue with a row pointing at a shape that cannot exist,
        // then fit the interpolators from scratch. The interpolators are thread_local
        // (ABT #113), so a FRESH thread is what guarantees a real fit here: this thread's
        // splines are already warm from the tests above and would not be refitted.
        auto poison = OpenMagnetics::find_bobbin_by_name("Bobbin ETD 49");
        auto functionalDescription = poison.get_functional_description().value();
        functionalDescription.set_shape("Shape That Does Not Exist 631");
        poison.set_functional_description(functionalDescription);
        const std::string poisonName = "Bobbin ABT631 Poison";
        OpenMagnetics::bobbinDatabase[poisonName] = poison;
        // The skip is an INFO entry (catalogue data, not the user's design), so it is collected at INFO;
        // read_log() only hands back WARNING and above. Restarting the collector drains it, so the
        // assertions below see only this fit.
        OpenMagnetics::Logger::getInstance().disableCollector();
        OpenMagnetics::Logger::getInstance().enableCollector(OpenMagnetics::LogLevel::INFO);

        double fillingFactor = 0;
        std::string threadError;
        std::thread fitter([&] {
            try {
                fillingFactor = OpenMagnetics::Bobbin::get_filling_factor(0.01, 0.01);
            }
            catch (const std::exception& e) {
                threadError = e.what();
            }
        });
        fitter.join();
        OpenMagnetics::bobbinDatabase.erase(poisonName);

        // The whole point: one unresolvable row must not take the fit down with it.
        INFO("fit threw: " << threadError);
        CHECK(threadError.empty());
        CHECK(fillingFactor > 0);

        std::string log;
        for (const auto& record : OpenMagnetics::Logger::getInstance().drainCollected()) {
            log += record.message + "\n";
        }
        OpenMagnetics::Logger::getInstance().disableCollector();
        // The skip is visible and names the row and the reason, so a dangling reference
        // can be found and fixed instead of silently shrinking the fit sample.
        CHECK(log.find(poisonName) != std::string::npos);
        CHECK(log.find("Shape That Does Not Exist 631") != std::string::npos);
    }

    SECTION("an unresolved placeholder bobbin says so instead of reading uninitialised memory") {
        // find_bobbin_by_name returns a bobbin with NEITHER description for the documented
        // placeholder names, and Coil::resolve_bobbin hands that straight to callers. This
        // used to dereference the disengaged functionalDescription optional — undefined
        // behaviour that read whatever the returned-by-value optional's storage held.
        for (const auto& placeholder : {"basic", "Basic", "Dummy", "None"}) {
            auto bobbin = OpenMagnetics::find_bobbin_by_name(placeholder);
            REQUIRE_FALSE(bobbin.get_processed_description());
            REQUIRE_FALSE(bobbin.get_functional_description());
            CHECK_THROWS_AS(bobbin.get_winding_window_shape(), OpenMagnetics::InvalidInputException);
        }
    }
}

// ABT #986: MAS makes a rectangular winding window's `area` OPTIONAL -- width and height are
// what define it. A catalogue former that declares width and height but omits the area is a
// legal record, and the interpolator fit must USE it (deriving the area as width * height,
// the same as Bobbin::get_winding_window_area), not throw bad_optional_access and not drop it
// into the "could not be used" list.
TEST_CASE("A catalogue bobbin whose window omits the optional area still feeds the fit (ABT #986)",
          "[constructive-model][bobbin][abt986]") {
    auto arealess = OpenMagnetics::find_bobbin_by_name("Bobbin ETD 49");
    REQUIRE(arealess.get_processed_description());
    auto processedDescription = arealess.get_processed_description().value();
    auto windingWindows = processedDescription.get_winding_windows();
    REQUIRE(!windingWindows.empty());
    REQUIRE(windingWindows[0].get_width());
    REQUIRE(windingWindows[0].get_height());
    windingWindows[0].set_area(std::nullopt);
    processedDescription.set_winding_windows(windingWindows);
    arealess.set_processed_description(processedDescription);
    REQUIRE_FALSE(arealess.get_processed_description()->get_winding_windows()[0].get_area());

    const std::string arealessName = "Bobbin ABT986 Arealess";
    OpenMagnetics::bobbinDatabase[arealessName] = arealess;
    OpenMagnetics::read_log();  // drain, so the assertions below see only this fit

    // Fresh thread: the interpolators are thread_local (ABT #113), so only a new thread refits.
    double fillingFactor = 0;
    std::string threadError;
    std::thread fitter([&] {
        try {
            fillingFactor = OpenMagnetics::Bobbin::get_filling_factor(0.01, 0.01);
        }
        catch (const std::exception& e) {
            threadError = e.what();
        }
    });
    fitter.join();
    OpenMagnetics::bobbinDatabase.erase(arealessName);

    INFO("fit threw: " << threadError);
    CHECK(threadError.empty());
    CHECK(fillingFactor > 0);
    auto log = OpenMagnetics::read_log();
    INFO(log);
    // The row was usable, so the fit must not report it as dropped.
    CHECK(log.find(arealessName) == std::string::npos);
}

// ABT #763: Bobbin::process_data() used to be non-deterministic on a bobbin json that
// carries no functionalDescription. BobbinDataProcessor::factory dereferenced the
// disengaged optional (`get_functional_description()->get_family()`), reading the
// optional's UNINITIALISED storage as a BobbinFamily: undefined behaviour whose outcome is
// decided by whatever the stack happened to hold. Through PyOpenMagnetics 1.7.0 the same
// unmodified catalogue row therefore threw the misleading "Unknown bobbin family" on 14 of
// 15 fresh processes, SEGFAULTED on others (reproducible on demand by padding the
// environment, which shifts the stack), and on the surviving run returned a
// 0.0 x 0.0 m winding window — a plausible zero, which is worse than the throw.
//
// The stack-scribbling below is what makes this catch the bug IN-PROCESS: a tight loop
// would otherwise keep re-reading the same benign leftover bytes and the UB would hide.
[[gnu::noinline]] void scribble_stack() {
    volatile unsigned char pattern[16384];
    for (size_t index = 0; index < sizeof(pattern); ++index) {
        pattern[index] = static_cast<unsigned char>(0xA5u + (index % 251u));
    }
}

TEST_CASE("process_data on a bobbin with no functionalDescription throws, deterministically (ABT #763)",
          "[constructive-model][bobbin][abt763]") {
    // Every one of these arrives at Bobbin(json) as an empty bobbin: get_stack_optional
    // finds nothing, so both descriptions stay disengaged. The first is the exact mistake
    // that surfaced this — a caller passing json.dumps(row), i.e. a json *string*, where a
    // json object is expected.
    const std::vector<json> notBobbinObjects = {
        json("{\"name\": \"Bobbin EER 48L horizontal 20-pin (Norwe N0037-186)\"}"),
        json::object(),
        json::array(),
        json(42),
        json({{"name", "no functional description here"}}),
    };

    SECTION("the refusal is stable across many stack states, and never returns a zero window") {
        for (const auto& notABobbin : notBobbinObjects) {
            for (int attempt = 0; attempt < 200; ++attempt) {
                scribble_stack();
                OpenMagnetics::Bobbin bobbin(notABobbin);
                REQUIRE_FALSE(bobbin.get_functional_description());
                // Pre-fix this threw "Unknown bobbin family" (most attempts), crashed, or
                // silently returned a 0 x 0 window. The message is the assertion: it is what
                // distinguishes "I read garbage" from "I know what is wrong with your input".
                CHECK_THROWS_WITH(bobbin.process_data(),
                                  Catch::Matchers::ContainsSubstring("no functionalDescription"));
                CHECK_THROWS_AS(bobbin.process_data(), OpenMagnetics::InvalidInputException);
                // Nothing may have been written: no plausible zero left behind.
                CHECK_FALSE(bobbin.get_processed_description());
            }
        }
    }

    SECTION("BobbinDataProcessor::factory refuses it too, not only the process_data wrapper") {
        for (int attempt = 0; attempt < 200; ++attempt) {
            scribble_stack();
            OpenMagnetics::Bobbin bobbin(json::object());
            CHECK_THROWS_WITH(OpenMagnetics::BobbinDataProcessor::factory(bobbin),
                              Catch::Matchers::ContainsSubstring("no functionalDescription"));
        }
    }

    SECTION("a real catalogue row processes to the SAME non-zero window on every evaluation") {
        // The determinism half: 200 fresh evaluations of one unmodified MAS row, each with a
        // freshly poisoned stack underneath, must agree bit for bit and must not be zero.
        auto reference = OpenMagnetics::find_bobbin_by_name("Bobbin ETD 49");
        REQUIRE(reference.get_functional_description());
        MAS::Bobbin referenceBase = reference;
        json referenceJson;
        to_json(referenceJson, referenceBase);
        referenceJson.erase("processedDescription");

        std::optional<double> firstWidth;
        std::optional<double> firstHeight;
        std::optional<double> firstArea;
        for (int attempt = 0; attempt < 200; ++attempt) {
            scribble_stack();
            OpenMagnetics::Bobbin bobbin(referenceJson);
            REQUIRE(bobbin.get_processed_description());
            auto windingWindows = bobbin.get_processed_description()->get_winding_windows();
            REQUIRE(windingWindows.size() == 1);
            REQUIRE(windingWindows[0].get_width());
            REQUIRE(windingWindows[0].get_height());
            REQUIRE(windingWindows[0].get_area());
            double width = windingWindows[0].get_width().value();
            double height = windingWindows[0].get_height().value();
            double area = windingWindows[0].get_area().value();
            CHECK(width > 0);
            CHECK(height > 0);
            CHECK(area > 0);
            if (!firstWidth) {
                firstWidth = width;
                firstHeight = height;
                firstArea = area;
            }
            INFO("attempt " << attempt);
            CHECK(width == firstWidth.value());
            CHECK(height == firstHeight.value());
            CHECK(area == firstArea.value());
        }
    }

    SECTION("a family whose processor finds none of its dimensions is an error, not a zero window") {
        // ABT #634's silent-zero mechanism, now loud: the E dimension set {e,f,s1,s2,l2}
        // read by the ETD processor, which asks for {d1,d2,d3,h1,h2}. flatten_dimensions
        // returns 0 for every missing key without complaining, so this used to produce a
        // perfectly plausible 0 x 0 winding window.
        auto eBobbin = OpenMagnetics::find_bobbin_by_name("Bobbin E13/4");
        REQUIRE(eBobbin.get_functional_description());
        REQUIRE(eBobbin.get_functional_description()->get_family() == BobbinFamily::E);
        auto functionalDescription = eBobbin.get_functional_description().value();
        functionalDescription.set_family(BobbinFamily::ETD);
        eBobbin.set_functional_description(functionalDescription);
        // ABT #1210: the processors now ask for each label they read, so the refusal comes one step
        // earlier than the zero-area guard and names a missing label instead (which one comes first
        // depends on operand evaluation order, so the assertion does not name it).
        CHECK_THROWS_WITH(eBobbin.process_data(),
                          Catch::Matchers::ContainsSubstring("(family 'etd') has no dimension 'd") &&
                          Catch::Matchers::ContainsSubstring("the record declares {c, e, f, l2, s1, s2}"));
    }
}

}  // namespace

// ============================================================================
// ABT #1171 / WP2 — Bobbin::expand_pinout
//
// The catalogue's 342 pinouts were pin COUNTS: nothing downstream could place a
// pin, so no bobbin ever drew one. These lock the placement, the numbering and —
// just as importantly — the refusals: a count without a pitch, a pitch without
// pin dimensions, and an odd row asked to straddle a centralPitch all throw
// instead of producing a plausible-looking footprint nobody can trust.
// ============================================================================

namespace {

// The Miles-Platts PQ 20/16 footprint as data/bobbins.ndjson states it, and as the
// PC-B2016-14 datasheet draws it: 14 pins, 6 on one row and 8 on the other, rows
// 10.16 mm (0.4 in) apart, 3.81 mm and 2.54 mm pitches, 5.08 mm across the middle pair.
MAS::Pinout miles_platts_pq2016_pinout() {
    json pinout = json::parse(R"({
        "numberPins": 14,
        "numberPinsPerRow": [6, 8],
        "rowDistance": 0.02032,
        "pitch": [0.00381, 0.00254],
        "centralPitch": 0.00508,
        "pinDescription": {"shape": "round", "type": "tht", "dimensions": [0.00071, 0.00071, 0.00508]}
    })");
    MAS::Pinout parsed;
    MAS::from_json(pinout, parsed);
    return parsed;
}

double pin_x(const std::vector<MAS::Pin>& pins, const std::string& name) {
    for (const auto& pin : pins) {
        if (pin.get_name() && pin.get_name().value() == name) {
            return pin.get_coordinates().value()[0];
        }
    }
    throw std::runtime_error("no pin named " + name);
}

}  // namespace

TEST_CASE("expand_pinout places the Miles-Platts PQ 20/16 footprint (ABT #1171)",
          "[constructive-model][bobbin][pins][abt1171]") {
    // The record itself must still say what the test was written against.
    auto catalogueBobbin = OpenMagnetics::find_bobbin_by_name("Bobbin PQ 20/16");
    REQUIRE(catalogueBobbin.get_functional_description());
    REQUIRE(catalogueBobbin.get_functional_description()->get_pinout());
    auto cataloguePinout = catalogueBobbin.get_functional_description()->get_pinout().value();
    CHECK(cataloguePinout.get_number_pins() == 14);
    REQUIRE(cataloguePinout.get_number_pins_per_row());
    CHECK(cataloguePinout.get_number_pins_per_row().value() == std::vector<int64_t>({6, 8}));
    REQUIRE(cataloguePinout.get_row_distance());
    // ABT #1209: the Miles-Platts PQ0010 drawing (manufacturerInfo.datasheetUrl, top view) dimensions
    // the two pin rows 0.800 in = 20.32 mm apart, centre to centre. MAS stored half of that
    // (10.16 mm) until MAS 901af03; rowDistance is the FULL row-to-row distance.
    CHECK_THAT(cataloguePinout.get_row_distance().value(),
               Catch::Matchers::WithinAbs(0.02032, 1e-9));
    REQUIRE(cataloguePinout.get_central_pitch());
    CHECK_THAT(cataloguePinout.get_central_pitch().value(),
               Catch::Matchers::WithinAbs(0.00508, 1e-9));
    REQUIRE(cataloguePinout.get_pitch());
    REQUIRE(std::holds_alternative<std::vector<double>>(cataloguePinout.get_pitch().value()));
    auto cataloguePitches = std::get<std::vector<double>>(cataloguePinout.get_pitch().value());
    REQUIRE(cataloguePitches.size() == 2);
    CHECK_THAT(cataloguePitches[0], Catch::Matchers::WithinAbs(0.00381, 1e-9));
    CHECK_THAT(cataloguePitches[1], Catch::Matchers::WithinAbs(0.00254, 1e-9));

    // ABT #1249: the pins start at the record's own pin rail, H1/2 + H3 below the column centre:
    // 0.00973/2 + 0.00548 = 0.010345 m (H3 measured on the PQ0010 drawing). Was c - H1/2 =
    // 0.013375 m (ABT #1207), which added the 2.95 mm core-retaining tabs (c = H4 + H1 + H3).
    // The rail only moves the pins along the column axis, so the row/pitch assertions below do
    // not depend on it.
    const double pinRailDistance = OpenMagnetics::Bobbin::get_pin_rail_distance(
        catalogueBobbin.get_functional_description().value());
    CHECK_THAT(pinRailDistance, Catch::Matchers::WithinAbs(0.010345, 1e-12));
    auto pins = OpenMagnetics::Bobbin::expand_pinout(miles_platts_pq2016_pinout(),
                                                     MAS::OrientationEnum::VERTICAL,
                                                     pinRailDistance);

    REQUIRE(pins.size() == 14);
    for (size_t index = 0; index < pins.size(); ++index) {
        REQUIRE(pins[index].get_name());
        CHECK(pins[index].get_name().value() == std::to_string(index + 1));
        REQUIRE(pins[index].get_coordinates());
        CHECK(pins[index].get_coordinates()->size() == 3);
        CHECK(pins[index].get_shape() == MAS::PinShape::ROUND);
        CHECK(pins[index].get_type() == MAS::PinDescriptionType::THT);
    }

    // Row 0 (6 pins, pitch 3.81, middle pair 5.08 apart) at z = -rowDistance/2, numbered
    // along +X; row 1 (8 pins, pitch 2.54) at +rowDistance/2, numbered back along -X.
    const std::vector<double> expectedRow0({-0.01016, -0.00635, -0.00254, 0.00254, 0.00635, 0.01016});
    for (size_t index = 0; index < expectedRow0.size(); ++index) {
        CHECK_THAT(pin_x(pins, std::to_string(index + 1)),
                   Catch::Matchers::WithinAbs(expectedRow0[index], 1e-9));
        CHECK_THAT(pins[index].get_coordinates().value()[2],
                   Catch::Matchers::WithinAbs(-0.01016, 1e-9));
    }
    const std::vector<double> expectedRow1({0.01016, 0.00762, 0.00508, 0.00254,
                                            -0.00254, -0.00508, -0.00762, -0.01016});
    for (size_t index = 0; index < expectedRow1.size(); ++index) {
        CHECK_THAT(pin_x(pins, std::to_string(index + 7)),
                   Catch::Matchers::WithinAbs(expectedRow1[index], 1e-9));
        CHECK_THAT(pins[6 + index].get_coordinates().value()[2],
                   Catch::Matchers::WithinAbs(0.01016, 1e-9));
    }

    // Vertical: the pins hang from the pin rail's outer face, centred half a pin lower:
    // -(0.010345 + 0.00508/2) = -0.012885 (ABT #1249; was -0.015915 with c - H1/2).
    const double expectedY = -0.012885;
    for (const auto& pin : pins) {
        CHECK_THAT(pin.get_coordinates().value()[1], Catch::Matchers::WithinAbs(expectedY, 1e-9));
        CHECK_FALSE(pin.get_rotation());
    }
}

TEST_CASE("expand_pinout refuses a pinout that is only a pin count (ABT #1171)",
          "[constructive-model][bobbin][pins][abt1171]") {
    SECTION("a pin count with no pitch and no row distance") {
        // 342 of the 504 catalogue records looked exactly like this before WP2.
        json onlyCount = json::parse(R"({"numberPins": 6})");
        MAS::Pinout pinout;
        MAS::from_json(onlyCount, pinout);
        CHECK_THROWS_AS(OpenMagnetics::Bobbin::expand_pinout(pinout, MAS::OrientationEnum::VERTICAL,
                                                             0.0134),
                        OpenMagnetics::InvalidInputException);
        CHECK_THROWS_WITH(OpenMagnetics::Bobbin::expand_pinout(pinout, MAS::OrientationEnum::VERTICAL,
                                                               0.0134),
                          Catch::Matchers::ContainsSubstring("no pitch"));
    }

    SECTION("a pitch with no row distance is still no footprint") {
        json noRowDistance = json::parse(R"({"numberPins": 6, "pitch": 0.00254})");
        MAS::Pinout pinout;
        MAS::from_json(noRowDistance, pinout);
        CHECK_THROWS_WITH(OpenMagnetics::Bobbin::expand_pinout(pinout, MAS::OrientationEnum::VERTICAL,
                                                               0.0134),
                          Catch::Matchers::ContainsSubstring("no rowDistance"));
    }

    SECTION("geometry without pin dimensions cannot become a solid") {
        json noPinDescription = json::parse(
            R"({"numberPins": 12, "numberRows": 2, "rowDistance": 0.02032, "pitch": 0.00508})");
        MAS::Pinout pinout;
        MAS::from_json(noPinDescription, pinout);
        CHECK_THROWS_WITH(OpenMagnetics::Bobbin::expand_pinout(pinout, MAS::OrientationEnum::VERTICAL,
                                                               0.0134),
                          Catch::Matchers::ContainsSubstring("no pinDescription"));
    }

    SECTION("an odd row cannot straddle a centralPitch") {
        json oddRow = json::parse(R"({
            "numberPins": 10, "numberPinsPerRow": [5, 5], "rowDistance": 0.02032,
            "pitch": 0.00508, "centralPitch": 0.00254,
            "pinDescription": {"shape": "round", "type": "tht", "dimensions": [0.0007, 0.0007, 0.004]}
        })");
        MAS::Pinout pinout;
        MAS::from_json(oddRow, pinout);
        CHECK_THROWS_WITH(OpenMagnetics::Bobbin::expand_pinout(pinout, MAS::OrientationEnum::VERTICAL,
                                                               0.0134),
                          Catch::Matchers::ContainsSubstring("two MIDDLE pins"));
    }

    SECTION("a pin count that does not divide over its rows") {
        json odd = json::parse(R"({
            "numberPins": 13, "numberRows": 2, "rowDistance": 0.02032, "pitch": 0.00508,
            "pinDescription": {"shape": "round", "type": "tht", "dimensions": [0.0007, 0.0007, 0.004]}
        })");
        MAS::Pinout pinout;
        MAS::from_json(odd, pinout);
        CHECK_THROWS_WITH(OpenMagnetics::Bobbin::expand_pinout(pinout, MAS::OrientationEnum::VERTICAL,
                                                               0.0134),
                          Catch::Matchers::ContainsSubstring("numberPinsPerRow"));
    }
}

TEST_CASE("expand_pinout matches the hand computation for a scraped ETD 29 pinout (ABT #1171)",
          "[constructive-model][bobbin][pins][abt1171]") {
    // The geometry the WP2 enrichment writes onto "Bobbin ETD 29 vertical 12-pin
    // (Norwe 90641-186)" from the Shulin row TF-2902: 12 pins, two rows, 20 mm apart,
    // 5 mm pitch. The scrape publishes no pin diameter or length, so the dimensions here
    // are the test's own, stated explicitly rather than defaulted anywhere in the code.
    json scraped = json::parse(R"({
        "numberPins": 12, "numberRows": 2, "rowDistance": 0.02, "pitch": 0.005,
        "pinDescription": {"shape": "round", "type": "tht", "dimensions": [0.0008, 0.0008, 0.0045]}
    })");
    MAS::Pinout pinout;
    MAS::from_json(scraped, pinout);

    // The rail distance is the test's own too (an ETD record carries none, ABT #1207): 15 mm.
    const double pinRailDistance = 0.015;

    SECTION("vertical: pins under the bottom flange, rows across the depth") {
        auto pins = OpenMagnetics::Bobbin::expand_pinout(pinout, MAS::OrientationEnum::VERTICAL,
                                                         pinRailDistance);
        REQUIRE(pins.size() == 12);
        // Six pins to a row, 5 mm apart, centred: -0.0125 .. +0.0125 by hand.
        const std::vector<double> expectedRow0({-0.0125, -0.0075, -0.0025, 0.0025, 0.0075, 0.0125});
        for (size_t index = 0; index < 6; ++index) {
            CHECK_THAT(pins[index].get_coordinates().value()[0],
                       Catch::Matchers::WithinAbs(expectedRow0[index], 1e-12));
            CHECK_THAT(pins[index].get_coordinates().value()[2],
                       Catch::Matchers::WithinAbs(-0.01, 1e-12));
            // -(0.015 + 0.0045/2)
            CHECK_THAT(pins[index].get_coordinates().value()[1],
                       Catch::Matchers::WithinAbs(-0.01725, 1e-12));
        }
        // Pin 7 turns the corner: same end of the board as pin 6, on the other row.
        CHECK_THAT(pins[6].get_coordinates().value()[0], Catch::Matchers::WithinAbs(0.0125, 1e-12));
        CHECK_THAT(pins[6].get_coordinates().value()[2], Catch::Matchers::WithinAbs(0.01, 1e-12));
        CHECK_THAT(pins[11].get_coordinates().value()[0], Catch::Matchers::WithinAbs(-0.0125, 1e-12));
        CHECK_THAT(pins[11].get_coordinates().value()[2], Catch::Matchers::WithinAbs(0.01, 1e-12));
    }

    SECTION("horizontal: pins off the two end flanges, rows along the column axis") {
        auto pins = OpenMagnetics::Bobbin::expand_pinout(pinout, MAS::OrientationEnum::HORIZONTAL,
                                                         pinRailDistance);
        REQUIRE(pins.size() == 12);
        for (size_t index = 0; index < 6; ++index) {
            CHECK_THAT(pins[index].get_coordinates().value()[1],
                       Catch::Matchers::WithinAbs(-0.01, 1e-12));
        }
        for (size_t index = 6; index < 12; ++index) {
            CHECK_THAT(pins[index].get_coordinates().value()[1],
                       Catch::Matchers::WithinAbs(0.01, 1e-12));
        }
        // -(0.015 + 0.0045/2): the same rail distance, now along -Z.
        for (const auto& pin : pins) {
            CHECK_THAT(pin.get_coordinates().value()[2],
                       Catch::Matchers::WithinAbs(-0.01725, 1e-12));
            REQUIRE(pin.get_rotation());
            CHECK(pin.get_rotation().value() == std::vector<double>({90, 0, 0}));
        }
    }
}

TEST_CASE("A processed bobbin carries its pins and can be asked for one by name (ABT #1171)",
          "[constructive-model][bobbin][pins][abt1171]" "[smoke-test]") {
    // A record with the full footprint, the mounting orientation AND the dimensions that
    // locate its pin rail (ABT #1207): everything process_data needs before it places a pin.
    // The Miles-Platts PQ 26/25 former's own numbers.
    json bobbinJson = json::parse(R"({
        "name": "Bobbin WP2 Fixture",
        "functionalDescription": {
            "type": "standard", "family": "pq", "shape": "PQ 26/25",
            "orientation": "vertical",
            "dimensions": {"a": {"nominal": 0.02649}, "b": {"nominal": 0.02921}, "c": {"nominal": 0.02624},
                           "H2": {"nominal": 0.01359}, "H1": {"nominal": 0.01547}, "H3": {"nominal": 0.00643},
                           "D1": {"nominal": 0.02159}, "D2": {"nominal": 0.0142}, "D3": {"nominal": 0.0125}},
            "pinout": {
                "numberPins": 12, "numberRows": 2, "rowDistance": 0.02032, "pitch": 0.00508,
                "pinDescription": {"shape": "round", "type": "tht",
                                   "dimensions": [0.0008, 0.0008, 0.0045]}
            }
        }
    })");
    OpenMagnetics::Bobbin bobbin(bobbinJson);
    REQUIRE(bobbin.get_processed_description());
    REQUIRE(bobbin.get_processed_description()->get_pins());
    CHECK(bobbin.get_processed_description()->get_pins()->size() == 12);

    auto pin = bobbin.get_pin("7");
    REQUIRE(pin.get_coordinates());
    CHECK_THAT(pin.get_coordinates().value()[2], Catch::Matchers::WithinAbs(0.01016, 1e-12));
    // -(H1/2 + H3 + L/2) = -(0.007735 + 0.00643 + 0.00225) = -0.016415 (ABT #1249; was
    // -(c - H1/2 + L/2) = -0.020755, the tab height H4 = 4.31 mm too low).
    CHECK_THAT(pin.get_coordinates().value()[1], Catch::Matchers::WithinAbs(-0.016415, 1e-12));
    CHECK_THROWS_WITH(bobbin.get_pin("13"), Catch::Matchers::ContainsSubstring("no pin named '13'"));

    SECTION("the same record without an orientation places nothing rather than guessing") {
        json noOrientation = bobbinJson;
        noOrientation["functionalDescription"].erase("orientation");
        OpenMagnetics::Bobbin unoriented(noOrientation);
        REQUIRE(unoriented.get_processed_description());
        CHECK_FALSE(unoriented.get_processed_description()->get_pins());
        CHECK_THROWS_WITH(unoriented.get_pin("1"), Catch::Matchers::ContainsSubstring("has no pins"));
    }

    SECTION("the same record without 'H3' has no rail, places nothing, and says which label is missing") {
        json noRail = bobbinJson;
        noRail["functionalDescription"]["dimensions"].erase("H3");
        OpenMagnetics::Bobbin railless(noRail);
        REQUIRE(railless.get_processed_description());
        CHECK_FALSE(railless.get_processed_description()->get_pins());
        CHECK_THROWS_WITH(railless.get_pin("1"), Catch::Matchers::ContainsSubstring("the record has no 'H3'"));
        CHECK_THROWS_AS(OpenMagnetics::Bobbin::get_pin_rail_distance(railless.get_functional_description().value()),
                        OpenMagnetics::InvalidInputException);
        CHECK_THROWS_WITH(OpenMagnetics::Bobbin::get_pin_rail_distance(railless.get_functional_description().value()),
                          Catch::Matchers::ContainsSubstring("the record has no 'H3'"));
    }
}

// ============================================================================
// ABT #1207 — pins start at the pin RAIL and clear the core by construction
//
// expand_pinout used to hang a vertical pin from the bottom flange's outer face,
// -(windowHeight/2 + wall): that face is INSIDE the core window, so every pin of
// the PQ 26/25 former ran ~2.9 mm^3 into the core's back plate (MVB++ [pins] gate).
// ============================================================================

TEST_CASE("Catalogue PQ 26/25 pins lie wholly outside the PQ 26/25 core (ABT #1207)",
          "[constructive-model][bobbin][pins][abt1207]") {
    auto bobbin = OpenMagnetics::find_bobbin_by_name("Bobbin PQ 26/25");
    REQUIRE(bobbin.get_processed_description());
    REQUIRE(bobbin.get_processed_description()->get_pins());
    const auto pins = bobbin.get_processed_description()->get_pins().value();
    REQUIRE(pins.size() == 12);

    // Rail from the record: H1/2 + H3 = 0.01547/2 + 0.00643 = 0.014165 m below the column centre
    // (ABT #1249; ABT #1207's c - H1/2 = 0.018505 m included the 4.31 mm tabs of the PQ0040 drawing).
    const double pinRailDistance = OpenMagnetics::Bobbin::get_pin_rail_distance(
        bobbin.get_functional_description().value());
    CHECK_THAT(pinRailDistance, Catch::Matchers::WithinAbs(0.014165, 1e-12));

    // The core, from MKF's own processed dimensions. Its bounding volume is centred on the main
    // column: |x| <= width/2, |y| <= height/2, |z| <= depth/2. Nominal PQ 26/25: 26.5 x 24.75 x 19.
    auto core = OpenMagneticsTesting::get_quick_core("PQ 26/25", OpenMagneticsTesting::get_ground_gap(0.001), 1, "3C97");
    const double coreHalfWidth = core.get_width() / 2;
    const double coreHalfHeight = core.get_height() / 2;
    const double coreHalfDepth = core.get_depth() / 2;
    CHECK_THAT(coreHalfWidth, Catch::Matchers::WithinAbs(0.01325, 1e-6));
    CHECK_THAT(coreHalfHeight, Catch::Matchers::WithinAbs(0.012375, 1e-6));
    CHECK_THAT(coreHalfDepth, Catch::Matchers::WithinAbs(0.0095, 1e-6));
    // Even the TOLERANCE-MAXIMUM core (B max 12.5 mm) ends above the rail.
    CHECK(pinRailDistance > 0.0125);

    // x and names as before ABT #1207. z: the rows sit at -+ rowDistance/2 = -+12.7 mm, from the
    // Miles-Platts PQ0040 drawing's 1.000 in (25.4 mm) row-to-row dimension (ABT #1209; MAS held
    // half of it, 12.7 mm, which put the rows at -+6.35 mm, inside the core's depth).
    const std::vector<double> expectedX({-0.01143, -0.00762, -0.00381, 0.00381, 0.00762, 0.01143,
                                          0.01143, 0.00762, 0.00381, -0.00381, -0.00762, -0.01143});
    for (size_t index = 0; index < pins.size(); ++index) {
        const auto& pin = pins[index];
        REQUIRE(pin.get_name());
        CHECK(pin.get_name().value() == std::to_string(index + 1));
        const auto coordinates = pin.get_coordinates().value();
        const auto dimensions = pin.get_dimensions();
        CHECK_THAT(coordinates[0], Catch::Matchers::WithinAbs(expectedX[index], 1e-9));
        CHECK_THAT(coordinates[2], Catch::Matchers::WithinAbs(index < 6 ? -0.0127 : 0.0127, 1e-9));
        // The rows lie outside the core's depth as well: the pin's near edge |z| - d/2 =
        // 12.7 - 0.455 = 12.245 mm against C/2 = 9.5 mm, a 2.745 mm margin.
        CHECK(std::abs(coordinates[2]) - dimensions[0] / 2 > coreHalfDepth + 0.0025);
        // Old: y = -(H2/2 + wall + L/2) = -0.01142, hung from the bottom flange inside the core
        // window. New:
        // -(0.014165 + 0.00737/2) = -0.01785 (ABT #1249; ABT #1207 had -0.02219).
        CHECK_THAT(coordinates[1], Catch::Matchers::WithinAbs(-0.01785, 1e-9));
        CHECK_FALSE(pin.get_rotation());

        // Extent of the vertical pin: its length runs along Y.
        const double pinTop = coordinates[1] + dimensions[2] / 2;
        const double pinBottom = coordinates[1] - dimensions[2] / 2;
        INFO("pin " << pin.get_name().value() << " spans y [" << pinBottom << ", " << pinTop
             << "], core spans y [" << -coreHalfHeight << ", " << coreHalfHeight << "]");
        CHECK_THAT(pinTop, Catch::Matchers::WithinAbs(-pinRailDistance, 1e-12));
        // Both centre and the whole extent lie outside the core's bounding volume.
        CHECK(coordinates[1] < -coreHalfHeight);
        CHECK(pinTop < -coreHalfHeight);
        CHECK(pinBottom < -coreHalfHeight);
    }
}

TEST_CASE("Catalogue ETD 59/31/22 horizontal pinout has no rail datum and says so (ABT #1207)",
          "[constructive-model][bobbin][pins][abt1207]") {
    // The Swarm SW-59A drawing locates its rail only through dimensions MAS does not carry
    // (H = 23.2 core cavity, U = 7.0, F = 12.0); the record's a/b/c/d1/d2/d3/h1/h2 do not put
    // the standoff anywhere relative to the column axis. So: no pins, and a loud reason.
    auto bobbin = OpenMagnetics::find_bobbin_by_name("Bobbin ETD 59/31/22");
    REQUIRE(bobbin.get_functional_description());
    REQUIRE(bobbin.get_functional_description()->get_orientation());
    CHECK(bobbin.get_functional_description()->get_orientation().value() == MAS::OrientationEnum::HORIZONTAL);
    REQUIRE(bobbin.get_functional_description()->get_pinout());
    REQUIRE(bobbin.get_functional_description()->get_pinout()->get_pin_description());
    REQUIRE(bobbin.get_processed_description());
    CHECK_FALSE(bobbin.get_processed_description()->get_pins());
    CHECK_THROWS_WITH(OpenMagnetics::Bobbin::get_pin_rail_distance(bobbin.get_functional_description().value()),
                      Catch::Matchers::ContainsSubstring("horizontal former needs the distance from the column axis "
                                                         "to the pin standoff"));
    CHECK_THROWS_WITH(bobbin.get_pin("1"),
                      Catch::Matchers::ContainsSubstring("no dimension in the record locates the pin rail"));
}

TEST_CASE("A horizontal pin clears a core by construction when its rail is given (ABT #1207)",
          "[constructive-model][bobbin][pins][abt1207]") {
    // The mirrored branch: the same rail distance, along -Z. ETD 59/31/22 core, depth C max 22.1
    // mm; a rail 27.7 mm from the column axis (the test's own, scaled off the SW-59A drawing), 4.4 mm
    // pins. rowDistance 50.8 mm is the drawing's 50.8(M), pin 12 centre to pin 13 centre (ABT #1209).
    json footprint = json::parse(R"({
        "numberPins": 24, "numberPinsPerRow": [12, 12], "rowDistance": 0.0508, "pitch": 0.00508,
        "pinDescription": {"shape": "round", "type": "tht", "dimensions": [0.001, 0.001, 0.0044]}
    })");
    MAS::Pinout pinout;
    MAS::from_json(footprint, pinout);
    auto core = OpenMagneticsTesting::get_quick_core("ETD 59/31/22", OpenMagneticsTesting::get_ground_gap(0.001), 1, "3C97");
    const double coreHalfDepth = core.get_depth() / 2;
    const double pinRailDistance = 0.0277;
    auto pins = OpenMagnetics::Bobbin::expand_pinout(pinout, MAS::OrientationEnum::HORIZONTAL, pinRailDistance);
    REQUIRE(pins.size() == 24);
    for (const auto& pin : pins) {
        const auto coordinates = pin.get_coordinates().value();
        CHECK_THAT(coordinates[2], Catch::Matchers::WithinAbs(-(0.0277 + 0.0022), 1e-12));
        CHECK_THAT(std::abs(coordinates[1]), Catch::Matchers::WithinAbs(0.0254, 1e-12));
        // Horizontal pins run along Z: the extent nearest the core is the rail face.
        const double pinNearEnd = coordinates[2] + pin.get_dimensions()[2] / 2;
        CHECK(pinNearEnd < -coreHalfDepth);
    }
    CHECK_THROWS_WITH(OpenMagnetics::Bobbin::expand_pinout(pinout, MAS::OrientationEnum::HORIZONTAL, 0.0),
                      Catch::Matchers::ContainsSubstring("must be positive"));
}

// ABT #1210: the E and EFD processors (and ER/EL/P/U, which read the E label set) set the column
// width but never the column depth, a plain double in the generated description, so every turn on
// those bobbins read an indeterminate depth (observed 0). References below are the catalogue
// labels themselves (MAS bobbins.ndjson), with the core column they wrap as a physical sanity
// bound. Asserted against the hand value, not "non-zero": an uninitialised read can land anywhere.
namespace {
json bobbin_json_as_family(const std::string& catalogueName, const std::string& family, const std::string& newName) {
    auto bobbin = OpenMagnetics::find_bobbin_by_name(catalogueName);
    json functionalDescription;
    to_json(functionalDescription, bobbin.get_functional_description().value());
    functionalDescription["family"] = family;
    functionalDescription.erase("pinout");
    json bobbinJson;
    bobbinJson["name"] = newName;
    bobbinJson["functionalDescription"] = functionalDescription;
    return bobbinJson;
}
}  // namespace

TEST_CASE("An EI former reads as an E former around a rectangular column", "[constructive-model][bobbin][ei-bobbin]") {
    // MAS bobbin family 'ei' (formers of the ET 20 / ET 35 cores, an E piece closed by a flat plate)
    // was refused as an unknown family. CorePieceEi inherits CorePieceE's rectangular central column,
    // so the former reads the E labels around that rectangle. The catalogue has no EI former; this
    // uses the E42/15 labels (c = 15.7 mm, f = 12.6 mm, s1 = 0.9 mm) under the EI family.
    OpenMagnetics::Bobbin bobbin(bobbin_json_as_family("Bobbin E42/15", "ei", "E42/15 labels as EI"));
    auto processed = bobbin.get_processed_description().value();
    CHECK(processed.get_column_shape() == ColumnShape::RECTANGULAR);
    CHECK_THAT(processed.get_column_width().value(), Catch::Matchers::WithinAbs(0.0126 / 2 + 0.0009, 1e-12));
    CHECK_THAT(processed.get_column_depth(), Catch::Matchers::WithinAbs(0.0157 / 2 + 0.0009, 1e-12));
}

TEST_CASE("Catalogue E-family bobbins carry the column depth of their own labels (ABT #1210)",
          "[constructive-model][bobbin][abt1210]") {
    SECTION("E: Bobbin E42/15, depth c/2 + s1 differs from width f/2 + s1") {
        // c = 15.7 mm, f = 12.6 mm, s1 = 0.9 mm; core E 42/21/15 column C = 14.95 mm, F = 11.95 mm.
        auto processed = OpenMagnetics::find_bobbin_by_name("Bobbin E42/15").get_processed_description().value();
        CHECK(processed.get_column_shape() == ColumnShape::RECTANGULAR);
        CHECK_THAT(processed.get_column_width().value(), Catch::Matchers::WithinAbs(0.0126 / 2 + 0.0009, 1e-12));
        CHECK_THAT(processed.get_column_depth(), Catch::Matchers::WithinAbs(0.0157 / 2 + 0.0009, 1e-12));
        CHECK(processed.get_column_depth() > 0.01495 / 2);
    }
    SECTION("EFD: Bobbin EFD 20/10/7, a flat column, depth f3/2 + S1") {
        // f1 = 9.2 mm, f3 = 3.8 mm, S1 = 0.4 mm; core EFD 20/10/7 column F = 8.9 mm, F2 = 3.6 mm.
        auto processed = OpenMagnetics::find_bobbin_by_name("Bobbin EFD 20/10/7").get_processed_description().value();
        CHECK(processed.get_column_shape() == ColumnShape::RECTANGULAR);
        CHECK_THAT(processed.get_column_width().value(), Catch::Matchers::WithinAbs(0.0092 / 2 + 0.0004, 1e-12));
        CHECK_THAT(processed.get_column_depth(), Catch::Matchers::WithinAbs(0.0038 / 2 + 0.0004, 1e-12));
        CHECK(processed.get_column_depth() > 0.0036 / 2);
    }
    SECTION("ER via E: a round column, one tube radius both ways") {
        // c = f = 11.6 mm, s1 = 1.0 mm; core EER 35 column C = F = 11.3 mm (CorePieceEr: ROUND).
        // s1 was 0.5 mm until MAS 2acaf9b (ABT #1244) re-read the Norwe 90298-186 drawing, which gives
        // s1 = 1.0 mm; c and f are unchanged.
        auto processed = OpenMagnetics::find_bobbin_by_name("Bobbin EER 35 horizontal 16-pin (Norwe 90298-186)").get_processed_description().value();
        CHECK(processed.get_column_shape() == ColumnShape::ROUND);
        CHECK_THAT(processed.get_column_width().value(), Catch::Matchers::WithinAbs(0.0116 / 2 + 0.001, 1e-12));
        CHECK_THAT(processed.get_column_depth(), Catch::Matchers::WithinAbs(0.0116 / 2 + 0.001, 1e-12));
    }
    // The catalogue has no EL, P or U bobbin; these use the E42/15 labels under those families.
    SECTION("EL via E: an oblong column, depth is the long axis c") {
        OpenMagnetics::Bobbin bobbin(bobbin_json_as_family("Bobbin E42/15", "el", "E42/15 labels as EL"));
        auto processed = bobbin.get_processed_description().value();
        CHECK(processed.get_column_shape() == ColumnShape::OBLONG);
        CHECK_THAT(processed.get_column_width().value(), Catch::Matchers::WithinAbs(0.0126 / 2 + 0.0009, 1e-12));
        CHECK_THAT(processed.get_column_depth(), Catch::Matchers::WithinAbs(0.0157 / 2 + 0.0009, 1e-12));
    }
    SECTION("U via E: a rectangular leg") {
        OpenMagnetics::Bobbin bobbin(bobbin_json_as_family("Bobbin E42/15", "u", "E42/15 labels as U"));
        auto processed = bobbin.get_processed_description().value();
        CHECK(processed.get_column_shape() == ColumnShape::RECTANGULAR);
        CHECK_THAT(processed.get_column_depth(), Catch::Matchers::WithinAbs(0.0157 / 2 + 0.0009, 1e-12));
    }
    SECTION("P via E: a round column whose openings differ is not round, and says so") {
        CHECK_THROWS_WITH(OpenMagnetics::Bobbin(bobbin_json_as_family("Bobbin E42/15", "p", "E42/15 labels as P")),
                          Catch::Matchers::ContainsSubstring("round central column"));
    }
}

TEST_CASE("A family bobbin without its column depth label throws, naming the label (ABT #1210)",
          "[constructive-model][bobbin][abt1210]") {
    SECTION("E without c") {
        auto bobbinJson = bobbin_json_as_family("Bobbin E42/15", "e", "E42/15 without c");
        bobbinJson["functionalDescription"]["dimensions"].erase("c");
        CHECK_THROWS_WITH(OpenMagnetics::Bobbin(bobbinJson), Catch::Matchers::ContainsSubstring("has no dimension 'c'"));
    }
    SECTION("EFD without f3") {
        auto bobbinJson = bobbin_json_as_family("Bobbin EFD 20/10/7", "efd", "EFD 20/10/7 without f3");
        bobbinJson["functionalDescription"]["dimensions"].erase("f3");
        CHECK_THROWS_WITH(OpenMagnetics::Bobbin(bobbinJson), Catch::Matchers::ContainsSubstring("has no dimension 'f3'"));
    }
    SECTION("a processor that leaves the depth unset cannot return a description") {
        OpenMagnetics::BobbinFamilyGeometry geometry;
        geometry.columnShape = ColumnShape::RECTANGULAR;
        geometry.columnThickness = 0.0009;
        geometry.wallThickness = 0.001;
        geometry.columnWidth = 0.0072;
        WindingWindowElement window;
        window.set_width(0.008);
        window.set_height(0.027);
        window.set_area(0.008 * 0.027);
        window.set_coordinates(std::vector<double>({0.0112, 0}));
        geometry.windingWindow = window;
        CHECK_THROWS_WITH(OpenMagnetics::assemble_bobbin_processed_description(geometry, "e", "forgetful"),
                          Catch::Matchers::ContainsSubstring("without setting columnDepth"));
        geometry.columnDepth = 0.00875;
        CHECK_THAT(OpenMagnetics::assemble_bobbin_processed_description(geometry, "e", "complete").get_column_depth(),
                   Catch::Matchers::WithinAbs(0.00875, 1e-15));
    }
}

TEST_CASE("A turn on a catalogue E bobbin wraps the whole column (ABT #1210)",
          "[constructive-model][coil][bobbin][abt1210]") {
    auto& settings = OpenMagnetics::Settings::GetInstance();
    settings.reset();
    REQUIRE_FALSE(settings.get_coil_use_real_winding_geometry());
    json coilJson;
    coilJson["bobbin"] = "Bobbin E42/15";
    coilJson["functionalDescription"] = json::array({json{{"name", "Primary"}, {"numberTurns", 10}, {"numberParallels", 1},
                                                          {"isolationSide", "primary"}, {"wire", "Round 0.5 - Grade 1"}}});
    OpenMagnetics::Coil coil(coilJson, false);
    REQUIRE(coil.wind());
    // Column half-extents from the labels: w = f/2 + s1 = 7.2 mm, d = c/2 + s1 = 8.75 mm.
    const double w = 0.0126 / 2 + 0.0009;
    const double d = 0.0157 / 2 + 0.0009;
    auto turns = coil.get_turns_description().value();
    REQUIRE(!turns.empty());
    // Classic model (Coil::get_turn_length_in_frame): a rectangle of 2w x 2d whose corners are
    // quarter circles of the turn's standoff r = x - w, i.e. 2*(2w + 2d) + 2*pi*r.
    const auto& turn = turns.front();
    const double x = turn.get_coordinates()[0];
    const double standoff = x - w;
    INFO("x = " << x << " m, standoff = " << standoff << " m, length = " << turn.get_length() << " m");
    // The first turn sits on the column: its standoff is about half the wire's outer diameter.
    CHECK(standoff > 0.0002);
    CHECK(standoff < 0.0005);
    const double handLength = 4 * w + 4 * d + 2 * std::numbers::pi * standoff;
    CHECK_THAT(turn.get_length(), Catch::Matchers::WithinRel(handLength, 1e-9));
    // The column perimeter alone, 2 * (14.4 + 17.5) mm = 63.8 mm, is a floor no turn can go under.
    CHECK(turn.get_length() > 2 * (2 * w + 2 * d));
    settings.reset();
}

// ============================================================================
// ABT #1249 — the pin rails: the plastic bars under the bottom flange that hold the pins
//
// Labels (MAS docs/magnetic/coil.md "Pin rail labels"), measured at scale on the Miles-Platts
// PQ0040 drawing for Bobbin PQ 26/25: a = 1.043 in = 26.49 mm (stated), b = 1.150 in = 29.21 mm
// (stated), H1 = 0.609 in = 15.47 mm (stated), H3 = 6.43 mm, b1 = 4.70 mm, a1 = 3.56 mm.
// ============================================================================

namespace {

// Block bounds {min, max} along one axis.
std::pair<double, double> rail_bounds(const OpenMagnetics::Bobbin::PinRailBlock& block, size_t axis) {
    return {block.centre[axis] - block.halfExtents[axis], block.centre[axis] + block.halfExtents[axis]};
}

// Every pin passes through exactly one rail block: its circle inside the block footprint (X, Z)
// and its top end on the block underside.
void check_pins_held_by_rails(const std::vector<MAS::Pin>& pins, const std::vector<OpenMagnetics::Bobbin::PinRailBlock>& rails) {
    for (const auto& pin : pins) {
        const auto coordinates = pin.get_coordinates().value();
        const double radius = pin.get_dimensions()[0] / 2;
        const double top = coordinates[1] + pin.get_dimensions()[2] / 2;
        size_t holders = 0;
        for (const auto& rail : rails) {
            const auto [x0, x1] = rail_bounds(rail, 0);
            const auto [y0, y1] = rail_bounds(rail, 1);
            const auto [z0, z1] = rail_bounds(rail, 2);
            if (coordinates[0] - radius >= x0 && coordinates[0] + radius <= x1 &&
                coordinates[2] - radius >= z0 && coordinates[2] + radius <= z1 && std::abs(top - y0) < 1e-9) {
                ++holders;
            }
        }
        INFO("pin " << pin.get_name().value() << " at {" << coordinates[0] << ", " << coordinates[1] << ", " << coordinates[2] << "}");
        CHECK(holders == 1);
        // The pin goes down from the rail: its whole length is below the underside.
        CHECK(coordinates[1] - pin.get_dimensions()[2] / 2 < top);
    }
}

// A rail block and the core's bounding volume (|x| <= halfWidth, |y| <= halfHeight, |z| <= halfDepth)
// are disjoint: separated along at least one axis.
bool rail_clears_core_box(const OpenMagnetics::Bobbin::PinRailBlock& rail, double halfWidth, double halfHeight, double halfDepth) {
    const double half[3] = {halfWidth, halfHeight, halfDepth};
    for (size_t axis = 0; axis < 3; ++axis) {
        const auto [lo, hi] = rail_bounds(rail, axis);
        if (lo >= half[axis] || hi <= -half[axis]) {
            return true;
        }
    }
    return false;
}

}  // namespace

TEST_CASE("Catalogue PQ 26/25 pin rails hang from the bottom flange to the pin standoff and hold every pin (ABT #1249)",
          "[constructive-model][bobbin][pins][pinrail][abt1249]") {
    auto bobbin = OpenMagnetics::find_bobbin_by_name("Bobbin PQ 26/25");
    const auto pins = bobbin.get_processed_description()->get_pins().value();
    REQUIRE(pins.size() == 12);
    const auto rails = bobbin.get_pin_rails();
    REQUIRE(rails.size() == 4);
    CHECK(rails[0].name == "rail 0 block 0");
    CHECK(rails[1].name == "rail 0 block 1");
    CHECK(rails[2].name == "rail 1 block 0");
    CHECK(rails[3].name == "rail 1 block 1");

    const double flangeFace = -0.01547 / 2;          // -H1/2
    const double standoff = -(0.01547 / 2 + 0.00643); // -(H1/2 + H3) = -14.165 mm
    CHECK_THAT(-OpenMagnetics::Bobbin::get_pin_rail_distance(bobbin.get_functional_description().value()),
               Catch::Matchers::WithinAbs(standoff, 1e-12));
    for (const auto& rail : rails) {
        INFO(rail.name);
        const auto [x0, x1] = rail_bounds(rail, 0);
        const auto [y0, y1] = rail_bounds(rail, 1);
        const auto [z0, z1] = rail_bounds(rail, 2);
        // Between the bottom flange's outer face and the rail face.
        CHECK_THAT(y1, Catch::Matchers::WithinAbs(flangeFace, 1e-12));
        CHECK_THAT(y0, Catch::Matchers::WithinAbs(standoff, 1e-12));
        // Along the row: a1/2 = 1.78 mm to a/2 = 13.245 mm on the block's side.
        const bool positive = rail.name.back() == '1';
        CHECK_THAT(positive ? x0 : -x1, Catch::Matchers::WithinAbs(0.00178, 1e-12));
        CHECK_THAT(positive ? x1 : -x0, Catch::Matchers::WithinAbs(0.013245, 1e-12));
        // Across: b/2 - b1 = 14.605 - 4.70 = 9.905 mm to b/2 = 14.605 mm on the row's side.
        CHECK_THAT(rail.row == 1 ? z0 : -z1, Catch::Matchers::WithinAbs(0.009905, 1e-12));
        CHECK_THAT(rail.row == 1 ? z1 : -z0, Catch::Matchers::WithinAbs(0.014605, 1e-12));
    }
    check_pins_held_by_rails(pins, rails);

    // The PQ 26/25 core from MKF's processed dimensions: nominal 26.5 x 24.75 x 19 mm, and its
    // tolerance-maximum depth C = 19.45 mm. The rails sit outside the depth by 0.405 / 0.18 mm.
    auto core = OpenMagneticsTesting::get_quick_core("PQ 26/25", OpenMagneticsTesting::get_ground_gap(0.001), 1, "3C97");
    for (const auto& rail : rails) {
        INFO(rail.name);
        CHECK(rail_clears_core_box(rail, core.get_width() / 2, core.get_height() / 2, core.get_depth() / 2));
        CHECK(rail_clears_core_box(rail, core.get_width() / 2, core.get_height() / 2, 0.01945 / 2));
    }
}

TEST_CASE("Every Miles-Platts PQ former builds rails that hold its pins and clear its core (ABT #1249)",
          "[constructive-model][bobbin][pins][pinrail][abt1249]" "[smoke-test]") {
    for (const std::string shape : {"PQ 20/16", "PQ 20/20", "PQ 26/20", "PQ 26/25", "PQ 32/20", "PQ 32/30", "PQ 35/35", "PQ 40/40"}) {
        INFO(shape);
        auto bobbin = OpenMagnetics::find_bobbin_by_name("Bobbin " + shape);
        REQUIRE(bobbin.get_processed_description()->get_pins());
        const auto rails = bobbin.get_pin_rails();
        REQUIRE(rails.size() == 4);
        check_pins_held_by_rails(bobbin.get_processed_description()->get_pins().value(), rails);
        auto core = OpenMagneticsTesting::get_quick_core(shape, OpenMagneticsTesting::get_ground_gap(0.001), 1, "3C97");
        for (const auto& rail : rails) {
            INFO(rail.name);
            CHECK(rail_clears_core_box(rail, core.get_width() / 2, core.get_height() / 2, core.get_depth() / 2));
        }
    }
}

TEST_CASE("A quick E 42/21/15 bobbin's rails come from the table and hold its synthesised pins (ABT #1249)",
          "[constructive-model][bobbin][pins][pinrail][abt1249][abt1220]") {
    settings.reset();
    auto core = OpenMagneticsTesting::get_quick_core("E 42/21/15", json::parse("[]"), 1, "N87");
    auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, false, MAS::OrientationEnum::VERTICAL);
    const auto pins = bobbin.get_processed_description()->get_pins().value();
    REQUIRE(pins.size() == 16);
    const auto rails = bobbin.get_pin_rails();
    REQUIRE(rails.size() == 2);
    CHECK(rails[0].name == "rail 0 block 0");
    CHECK(rails[1].name == "rail 1 block 0");

    const auto processed = bobbin.get_processed_description().value();
    const double flangeFace = -(processed.get_winding_windows()[0].get_height().value() / 2 + processed.get_wall_thickness());
    for (const auto& rail : rails) {
        INFO(rail.name);
        const auto [x0, x1] = rail_bounds(rail, 0);
        const auto [y0, y1] = rail_bounds(rail, 1);
        const auto [z0, z1] = rail_bounds(rail, 2);
        CHECK_THAT(y1, Catch::Matchers::WithinAbs(flangeFace, 1e-12));
        // Pins start 42.0/2 + 2.372 = 23.372 mm below the column centre.
        CHECK_THAT(y0, Catch::Matchers::WithinAbs(-0.023372, 1e-9));
        // Along the row: outermost pins at -+3.5 x 5.08 = 17.78 mm, + 0.44 + 1.467 = 19.687 mm (pin table rederived from MAS 3.1, approved by Alf 2026-12-16, ABT #3622).
        CHECK_THAT(x0, Catch::Matchers::WithinAbs(-0.019687, 1e-9));
        CHECK_THAT(x1, Catch::Matchers::WithinAbs(0.019687, 1e-9));
        // Across: row at 12.7 mm; inner edge 12.7 - 0.44 - 2.83 = 9.43, outer 12.7 + 0.44 + 1.325 = 14.465 mm.
        CHECK_THAT(rail.row == 1 ? z0 : -z1, Catch::Matchers::WithinAbs(0.00943, 1e-9));
        CHECK_THAT(rail.row == 1 ? z1 : -z0, Catch::Matchers::WithinAbs(0.014465, 1e-9));
        CHECK(y0 < y1);
        CHECK(rail_clears_core_box(rail, core.get_width() / 2, core.get_height() / 2, core.get_depth() / 2));
    }
    check_pins_held_by_rails(pins, rails);
}

TEST_CASE("Pin rails: no pins -> none; pins but a missing or contradicting rail label -> throws (ABT #1249)",
          "[constructive-model][bobbin][pins][pinrail][abt1249]" "[smoke-test]") {
    SECTION("a bobbin without pins has no rails") {
        auto core = OpenMagneticsTesting::get_quick_core("E 42/21/15", json::parse("[]"), 1, "N87");
        CHECK(OpenMagnetics::Bobbin::create_quick_bobbin(core).get_pin_rails().empty());
    }
    json record;
    to_json(record, static_cast<MAS::Bobbin>(OpenMagnetics::find_bobbin_by_name("Bobbin PQ 26/25")));
    record.erase("processedDescription");
    SECTION("the PQ 26/25 record without 'b1' still places its pins but cannot build their rails") {
        record["functionalDescription"]["dimensions"].erase("b1");
        OpenMagnetics::Bobbin bobbin(record);
        REQUIRE(bobbin.get_processed_description()->get_pins());
        CHECK_THROWS_AS(bobbin.get_pin_rails(), OpenMagnetics::InvalidInputException);
        CHECK_THROWS_WITH(bobbin.get_pin_rails(), Catch::Matchers::ContainsSubstring("the record has no 'b1'"));
    }
    SECTION("a centre gap wider than the middle pair contradicts the pinout") {
        record["functionalDescription"]["dimensions"]["a1"] = {{"nominal", 0.008}};
        OpenMagnetics::Bobbin bobbin(record);
        CHECK_THROWS_WITH(bobbin.get_pin_rails(), Catch::Matchers::ContainsSubstring("the rail labels contradict the pinout"));
    }
    SECTION("horizontal quick-bobbin pins have no rail drawing to follow") {
        auto core = OpenMagneticsTesting::get_quick_core("ETD 34/17/11", json::parse("[]"), 1, "N87");
        auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core, false, MAS::OrientationEnum::HORIZONTAL);
        CHECK_THROWS_WITH(bobbin.get_pin_rails(), Catch::Matchers::ContainsSubstring("horizontal pins"));
    }
}

// A horizontal former: the Ferroxcube CPH-ETD29-1S-13P as gpitel/MAS holds it. Labels (MAS
// docs/magnetic/coil.md, "Pin rail labels for a horizontal former") from Fig. 2 of the ETD29/16/10
// datasheet: a = b = 35.2 mm max (stated), pin 0.7 mm square (stated); r1 = 11.33, r3 = 5.00 and
// b1 = 7.0 mm measured at scale on the vector drawing.
namespace {

json etd29_horizontal_former() {
    return json::parse(R"json({
        "name": "Bobbin ETD 29 13-pin (Ferroxcube CPH-ETD29-1S-13P)",
        "functionalDescription": {
            "type": "standard", "family": "etd", "shape": "ETD 29/16/10", "orientation": "horizontal", "material": "PBT",
            "dimensions": {
                "d1": {"minimum": 0.0216, "maximum": 0.0218}, "d2": {"minimum": 0.01155, "maximum": 0.0118},
                "d3": {"minimum": 0.01, "maximum": 0.0103}, "h1": {"minimum": 0.02095, "maximum": 0.0212},
                "h2": {"minimum": 0.0194}, "a": {"maximum": 0.0352}, "b": {"maximum": 0.0352}, "b1": {"nominal": 0.007},
                "r1": {"nominal": 0.01133}, "r2": {"nominal": 0.01429}, "r3": {"nominal": 0.005}},
            "pinout": {
                "numberPins": 13, "numberRows": 2, "numberPinsPerRow": [7, 6], "pitch": 0.00508,
                "centralPitch": 0.01016, "rowDistance": 0.0254,
                "pinDescription": {"shape": "rectangular", "type": "tht", "dimensions": [0.0007, 0.0007, 0.00636]}}}
    })json");
}

}  // namespace

TEST_CASE("A horizontal former's pins leave from r1, and its rails stand outboard of the end flanges from r3 down to r1",
          "[constructive-model][bobbin][pins][pinrail][horizontal-pinrail]") {
    OpenMagnetics::Bobbin bobbin(etd29_horizontal_former());
    const double r1 = 0.01133;
    const double r3 = 0.005;
    CHECK_THAT(OpenMagnetics::Bobbin::get_pin_rail_distance(bobbin.get_functional_description().value()),
               Catch::Matchers::WithinAbs(r1, 1e-12));

    REQUIRE(bobbin.get_processed_description()->get_pins());
    const auto pins = bobbin.get_processed_description()->get_pins().value();
    REQUIRE(pins.size() == 13);
    for (const auto& pin : pins) {
        INFO("pin " << pin.get_name().value());
        // Lying on its side, each pin leaves along -Z from the rail underside, r1 below the column axis.
        REQUIRE(pin.get_rotation());
        const auto coordinates = pin.get_coordinates().value();
        CHECK_THAT(coordinates[2] + pin.get_dimensions()[2] / 2, Catch::Matchers::WithinAbs(-r1, 1e-12));
        // One row outboard of each end flange: y = -+ rowDistance / 2.
        CHECK_THAT(std::abs(coordinates[1]), Catch::Matchers::WithinAbs(0.0127, 1e-12));
    }
    // The 7-pin row steps by the 5.08 mm pitch from its middle pin; the 6-pin row skips its centre,
    // so its middle pair stands centralPitch = 10.16 mm apart.
    std::vector<double> sevenRow;
    std::vector<double> sixRow;
    for (size_t index = 0; index < pins.size(); ++index) {
        (index < 7 ? sevenRow : sixRow).push_back(pins[index].get_coordinates().value()[0]);
    }
    std::sort(sevenRow.begin(), sevenRow.end());
    std::sort(sixRow.begin(), sixRow.end());
    const std::vector<double> sevenExpected = {-0.01524, -0.01016, -0.00508, 0.0, 0.00508, 0.01016, 0.01524};
    const std::vector<double> sixExpected = {-0.01524, -0.01016, -0.00508, 0.00508, 0.01016, 0.01524};
    for (size_t index = 0; index < 7; ++index) {
        CHECK_THAT(sevenRow[index], Catch::Matchers::WithinAbs(sevenExpected[index], 1e-12));
    }
    for (size_t index = 0; index < 6; ++index) {
        CHECK_THAT(sixRow[index], Catch::Matchers::WithinAbs(sixExpected[index], 1e-12));
    }

    const auto rails = bobbin.get_pin_rails();
    REQUIRE(rails.size() == 2);
    CHECK(rails[0].name == "rail 0 block 0");
    CHECK(rails[1].name == "rail 1 block 0");
    const auto processed = bobbin.get_processed_description().value();
    const double flangeOuterFace = processed.get_winding_windows()[0].get_height().value() / 2 + processed.get_wall_thickness();
    // The rail starts at the processed flange face; b/2 - b1 = 10.6 mm is where the drawing puts it,
    // and the processed flange (the middle of h1's tolerance) is within 0.1 mm of that.
    CHECK_THAT(flangeOuterFace, Catch::Matchers::WithinAbs(0.0352 / 2 - 0.007, 1e-4));
    auto core = OpenMagneticsTesting::get_quick_core("ETD 29/16/10", OpenMagneticsTesting::get_ground_gap(0.001), 1, "3C97");
    for (const auto& rail : rails) {
        INFO(rail.name);
        const auto [x0, x1] = rail_bounds(rail, 0);
        const auto [y0, y1] = rail_bounds(rail, 1);
        const auto [z0, z1] = rail_bounds(rail, 2);
        // Across the axis: -+ a/2.
        CHECK_THAT(x0, Catch::Matchers::WithinAbs(-0.0176, 1e-12));
        CHECK_THAT(x1, Catch::Matchers::WithinAbs(0.0176, 1e-12));
        // Along the axis, on the row's side: from the end flange's outer face out to b/2.
        CHECK_THAT(rail.row == 1 ? y0 : -y1, Catch::Matchers::WithinAbs(flangeOuterFace, 1e-12));
        CHECK_THAT(rail.row == 1 ? y1 : -y0, Catch::Matchers::WithinAbs(0.0176, 1e-12));
        // Below the column: from the pin standoff up to the rail top.
        CHECK_THAT(z0, Catch::Matchers::WithinAbs(-r1, 1e-12));
        CHECK_THAT(z1, Catch::Matchers::WithinAbs(-r3, 1e-12));
        // The core's back plate passes over the rail top, through the pocket above it.
        CHECK(rail_clears_core_box(rail, core.get_width() / 2, core.get_height() / 2, core.get_depth() / 2));
    }
    // Every pin passes through exactly one block, inside its footprint (X, Y), and leaves from its underside.
    for (const auto& pin : pins) {
        const auto coordinates = pin.get_coordinates().value();
        const double radius = pin.get_dimensions()[0] / 2;
        size_t holders = 0;
        for (const auto& rail : rails) {
            const auto [x0, x1] = rail_bounds(rail, 0);
            const auto [y0, y1] = rail_bounds(rail, 1);
            const auto [z0, z1] = rail_bounds(rail, 2);
            if (coordinates[0] - radius >= x0 && coordinates[0] + radius <= x1 && coordinates[1] - radius >= y0 &&
                coordinates[1] + radius <= y1 && std::abs(coordinates[2] + pin.get_dimensions()[2] / 2 - z0) < 1e-9) {
                ++holders;
            }
        }
        INFO("pin " << pin.get_name().value());
        CHECK(holders == 1);
    }
}

TEST_CASE("A horizontal former without 'r1' keeps no pins, and one without 'r3' keeps its pins but builds no rails",
          "[constructive-model][bobbin][pins][pinrail][horizontal-pinrail]") {
    auto record = etd29_horizontal_former();
    SECTION("no 'r1': no rail datum, so no pins, and get_pin names the label") {
        record["functionalDescription"]["dimensions"].erase("r1");
        OpenMagnetics::Bobbin bobbin(record);
        const auto pins = bobbin.get_processed_description()->get_pins();
        CHECK((!pins || pins->empty()));
        CHECK_THROWS_WITH(bobbin.get_pin("1"), Catch::Matchers::ContainsSubstring("standoff ('r1'"));
        CHECK(bobbin.get_pin_rails().empty());
    }
    SECTION("no 'r3': the pins are placed, the rails are refused naming 'r3'") {
        record["functionalDescription"]["dimensions"].erase("r3");
        OpenMagnetics::Bobbin bobbin(record);
        REQUIRE(bobbin.get_processed_description()->get_pins());
        CHECK_THROWS_WITH(bobbin.get_pin_rails(), Catch::Matchers::ContainsSubstring("the record has no 'r3'"));
    }
    SECTION("a rail narrower than the pin row contradicts the pinout") {
        record["functionalDescription"]["dimensions"]["a"] = {{"maximum", 0.025}};
        OpenMagnetics::Bobbin bobbin(record);
        CHECK_THROWS_WITH(bobbin.get_pin_rails(), Catch::Matchers::ContainsSubstring("the rail labels contradict the pinout"));
    }
}

// A two-chamber horizontal former: the Ferroxcube CSH-EP13-2S-10P as gpitel/MAS holds it (MAS #9).
// Labels from Fig. 2 of the EP13 coil-former page (Ferroxcube Data Handbook, p. 453): a = b = 13.6 mm
// max, r3 = 2.5, r1 = 2.5 + 2.7 = 5.2 and the pin 0.6 mm round, all printed. Its two chambers sit at
// y = -+2.1 mm, 3.4 mm each, so window 0 alone ends 1.7 mm from the axis, not at the end flange.
TEST_CASE("A chambered horizontal former's rails hang from its end flanges, not from its first chamber",
          "[constructive-model][bobbin][pins][pinrail][horizontal-pinrail]") {
    OpenMagnetics::Bobbin bobbin(json::parse(R"json({
        "name": "Bobbin EP 13 10-pin 2.54mm 2-chamber (Ferroxcube CSH-EP13-2S-10P)",
        "functionalDescription": {
            "type": "standard", "family": "ep", "shape": "EP 13", "orientation": "horizontal", "material": "PF",
            "variant": "2-chamber", "numberChambers": 2,
            "dimensions": {
                "d1": {"minimum": 0.0094, "maximum": 0.0096}, "d2": {"minimum": 0.0057, "maximum": 0.0058},
                "d3": {"minimum": 0.0045, "maximum": 0.0047}, "h": {"minimum": 0.0088, "maximum": 0.009},
                "s": {"nominal": 0.0006}, "w1": {"nominal": 0.0008}, "c1": {"minimum": 0.0034}, "c2": {"minimum": 0.0034},
                "a": {"maximum": 0.0136}, "b": {"maximum": 0.0136},
                "r1": {"nominal": 0.0052}, "r2": {"nominal": 0.0062}, "r3": {"nominal": 0.0025}},
            "pinout": {
                "numberPins": 10, "numberRows": 2, "numberPinsPerRow": [5, 5], "rowDistance": 0.01016, "pitch": 0.00254,
                "pinDescription": {"shape": "round", "type": "tht", "dimensions": [0.0006, 0.0006, 0.0048]}}}
    })json"));
    const auto processed = bobbin.get_processed_description().value();
    REQUIRE(processed.get_winding_windows().size() == 2);
    REQUIRE(processed.get_pins());
    REQUIRE(processed.get_pins()->size() == 10);
    // The end flange: the chambers' outer edge (2.1 + 3.4 / 2 = 3.8 mm) plus the 0.6 mm wall.
    const double flangeOuterFace = 0.0044;

    const auto rails = bobbin.get_pin_rails();
    REQUIRE(rails.size() == 2);
    for (const auto& rail : rails) {
        INFO(rail.name);
        const auto [x0, x1] = rail_bounds(rail, 0);
        const auto [y0, y1] = rail_bounds(rail, 1);
        const auto [z0, z1] = rail_bounds(rail, 2);
        CHECK_THAT(x0, Catch::Matchers::WithinAbs(-0.0068, 1e-12));
        CHECK_THAT(x1, Catch::Matchers::WithinAbs(0.0068, 1e-12));
        CHECK_THAT(rail.row == 1 ? y0 : -y1, Catch::Matchers::WithinAbs(flangeOuterFace, 1e-12));
        CHECK_THAT(rail.row == 1 ? y1 : -y0, Catch::Matchers::WithinAbs(0.0068, 1e-12));
        CHECK_THAT(z0, Catch::Matchers::WithinAbs(-0.0052, 1e-12));
        CHECK_THAT(z1, Catch::Matchers::WithinAbs(-0.0025, 1e-12));
    }
}

// ABT #761: a molded core with a SQUARE footprint (A == C, the norm for WE-MAPI/MXGI 1610 ...
// 6060) was reported to get a zero-width bobbin winding window. A zero-width (or zero-height)
// window is never a valid answer -- MAS rejects the magnetic -- so create_quick_bobbin must
// either return the molded cavity (width (E - F)/2, height D, both > 0) or THROW, never clamp a
// negative leftover to 0 and return it.
TEST_CASE("A square-footprint molded core never gets a zero-size quick bobbin window (ABT #761)",
          "[constructive-model][bobbin][molded][abt761]") {
    settings.reset();
    // The reporter's IndMAPI 744383130033 reconstruction: A = C = 1.6 mm.
    json shapeJson = {
        {"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "molded"},
        {"aliases", json::array()}, {"name", "MAPI-like 1610 square"},
        {"dimensions", {
            {"A", {{"nominal", 0.0016}}}, {"B", {{"nominal", 0.0009}}}, {"C", {{"nominal", 0.0016}}},
            {"D", {{"nominal", 0.00024}}}, {"E", {{"nominal", 0.001219}}}, {"F", {{"nominal", 0.000899}}}}}
    };
    json coreJson;
    coreJson["functionalDescription"] = {
        {"type", "closedShape"}, {"material", "Kool Mµ 26"}, {"shape", shapeJson},
        {"gapping", json::array()}, {"numberStacks", 1}};
    OpenMagnetics::Core core(coreJson);
    core.process_data();

    // MKF's own molded window is the cavity annulus, whatever the footprint.
    auto coreWindow = core.get_processed_description()->get_winding_windows()[0];
    CHECK_THAT(coreWindow.get_width().value(), Catch::Matchers::WithinAbs((0.001219 - 0.000899) / 2, 1e-12));
    CHECK_THAT(coreWindow.get_height().value(), Catch::Matchers::WithinAbs(0.00024, 1e-12));

    // nullDimensions (the "Dummy"/"None" path): the bobbin IS the cavity.
    auto dummy = OpenMagnetics::Bobbin::create_quick_bobbin(core, true);
    auto dummyWindow = dummy.get_processed_description()->get_winding_windows()[0];
    CHECK_THAT(dummyWindow.get_width().value(), Catch::Matchers::WithinAbs((0.001219 - 0.000899) / 2, 1e-12));
    CHECK_THAT(dummyWindow.get_height().value(), Catch::Matchers::WithinAbs(0.00024, 1e-12));

    // The "Basic" path (create_simple_bobbin_from_core): either a real window or a throw.
    auto checkNonZeroOrThrow = [](const std::function<OpenMagnetics::Bobbin()>& make) {
        std::optional<OpenMagnetics::Bobbin> bobbin;
        try {
            bobbin = make();
        }
        catch (const OpenMagnetics::InvalidInputException& e) {
            INFO("threw: " << e.what());
            SUCCEED();
            return;
        }
        auto window = bobbin->get_processed_description()->get_winding_windows()[0];
        INFO("width " << window.get_width().value() << " height " << window.get_height().value());
        CHECK(window.get_width().value() > 0);
        CHECK(window.get_height().value() > 0);
        REQUIRE(window.get_area());
        CHECK(window.get_area().value() > 0);
    };
    checkNonZeroOrThrow([&] { return OpenMagnetics::Bobbin::create_quick_bobbin(core); });
    // Explicit thicknesses that eat the whole cavity width must throw, not return width 0.
    checkNonZeroOrThrow([&] { return OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.00001, 0.0002); });
    CHECK_THROWS_AS(OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.00001, 0.0002), OpenMagnetics::InvalidInputException);
    // ... and so must walls that eat the whole cavity height.
    CHECK_THROWS_AS(OpenMagnetics::Bobbin::create_quick_bobbin(core, 0.00013, 0.00001), OpenMagnetics::InvalidInputException);
}

// ABT #761 (Alf, 2026-10-03): "drum and drum rings never have a bobbin, the whole point of this
// shape is that the wire can be wound on top of the core, as the drum looks like a bobbin." The
// quick bobbin of EVERY drum family, at every size, is the bobbinless one: the core's own winding
// window, zero wall and column thickness -- the same representation nullDimensions builds. (An
// EXPLICIT wall/column thickness is still honoured: that is the caller asking for one.)
TEST_CASE("Drum families never take a bobbin: the quick bobbin is the core's own window (ABT #761)",
          "[constructive-model][bobbin][drum][abt761]") {
    settings.reset();
    for (const std::string shapeName : {"DR 3.5x1.0", "DR 10/18/5/2.75/12.5/2.75", "DRH-18X22-4C",
                                        "DR 2.3 + SRI 3.0", "DRS 8/3.9/3.75/1/1.9/1/8/8/4.2"}) {
        INFO("Shape: " << shapeName);
        auto core = OpenMagneticsTesting::get_quick_core(shapeName, json::parse("[]"), 1, "Dummy");
        auto family = core.get_shape_family();
        REQUIRE((family == MAS::CoreShapeFamily::DRUM || family == MAS::CoreShapeFamily::DRUM_RING ||
                 family == MAS::CoreShapeFamily::DRUM_SEMISHIELDED));
        auto coreWindow = core.get_processed_description()->get_winding_windows()[0];

        auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core);
        auto processed = bobbin.get_processed_description().value();
        CHECK(processed.get_wall_thickness() == 0);
        CHECK(processed.get_column_thickness() == 0);
        auto window = processed.get_winding_windows()[0];
        CHECK_THAT(window.get_width().value(), Catch::Matchers::WithinAbs(coreWindow.get_width().value(), 1e-12));
        CHECK_THAT(window.get_height().value(), Catch::Matchers::WithinAbs(coreWindow.get_height().value(), 1e-12));

        // Identical to the explicit bobbinless ("Dummy") bobbin.
        auto dummy = OpenMagnetics::Bobbin::create_quick_bobbin(core, true);
        auto dummyWindow = dummy.get_processed_description()->get_winding_windows()[0];
        CHECK(window.get_width().value() == dummyWindow.get_width().value());
        CHECK(window.get_height().value() == dummyWindow.get_height().value());
        CHECK(window.get_coordinates().value() == dummyWindow.get_coordinates().value());

    }
    // A family that does take a former is unaffected.
    auto etd = OpenMagneticsTesting::get_quick_core("ETD 49/25/16", json::parse("[]"), 1, "Dummy");
    CHECK(OpenMagnetics::Bobbin::create_quick_bobbin(etd).get_processed_description()->get_wall_thickness() > 0);
}

// ABT #761 (Alf, 2026-10-03): molded cores are wound before pressing and never take a former, and
// the tiny standard UI/EI shapes that are specific bobbinless Wurth products (WE-FLAT / FeFlat /
// FeSplit flat-cable ferrites, e.g. 7427807 = UI 56/5/12; WE-HCM 4035 = EI 3.02/...) never take
// one either. Their quick bobbin is the core's own window with zero wall and column thickness,
// identical to the explicit bobbinless ("Dummy") bobbin. Regular E/ETD/UI cores keep their walls.
TEST_CASE("Molded cores and the bobbinless WE UI/EI products never take a bobbin (ABT #761)",
          "[constructive-model][bobbin][molded][abt761]") {
    settings.reset();
    auto checkBobbinless = [](OpenMagnetics::Core& core) {
        auto coreWindow = core.get_processed_description()->get_winding_windows()[0];
        auto bobbin = OpenMagnetics::Bobbin::create_quick_bobbin(core);
        auto processed = bobbin.get_processed_description().value();
        CHECK(processed.get_wall_thickness() == 0);
        CHECK(processed.get_column_thickness() == 0);
        auto window = processed.get_winding_windows()[0];
        CHECK(window.get_width().value() > 0);
        CHECK(window.get_height().value() > 0);
        CHECK_THAT(window.get_width().value(), Catch::Matchers::WithinAbs(coreWindow.get_width().value(), 1e-12));
        CHECK_THAT(window.get_height().value(), Catch::Matchers::WithinAbs(coreWindow.get_height().value(), 1e-12));
        auto dummy = OpenMagnetics::Bobbin::create_quick_bobbin(core, true);
        auto dummyWindow = dummy.get_processed_description()->get_winding_windows()[0];
        CHECK(window.get_width().value() == dummyWindow.get_width().value());
        CHECK(window.get_height().value() == dummyWindow.get_height().value());
        CHECK(window.get_coordinates().value() == dummyWindow.get_coordinates().value());
    };

    SECTION("Molded: the reporter's square-footprint 1610 cavity") {
        json shapeJson = {
            {"magneticCircuit", "closed"}, {"type", "custom"}, {"family", "molded"},
            {"aliases", json::array()}, {"name", "MAPI-like 1610 square"},
            {"dimensions", {
                {"A", {{"nominal", 0.0016}}}, {"B", {{"nominal", 0.0009}}}, {"C", {{"nominal", 0.0016}}},
                {"D", {{"nominal", 0.00024}}}, {"E", {{"nominal", 0.001219}}}, {"F", {{"nominal", 0.000899}}}}}
        };
        json coreJson;
        coreJson["functionalDescription"] = {
            {"type", "closedShape"}, {"material", "Kool Mµ 26"}, {"shape", shapeJson},
            {"gapping", json::array()}, {"numberStacks", 1}};
        OpenMagnetics::Core core(coreJson);
        core.process_data();
        REQUIRE(core.get_shape_family() == MAS::CoreShapeFamily::MOLDED);
        checkBobbinless(core);
    }

    SECTION("The bobbinless WE UI/EI products") {
        for (const std::string shapeName : {"UI 56/5/12", "UI 13.5/2/4", "UI 40/3.3/12", "UI 16/5/19",
                                            "EI 3.02/1.95/1.35/4.87/1/2.5/2.3"}) {
            INFO("Shape: " << shapeName);
            auto core = OpenMagneticsTesting::get_quick_core(shapeName, json::parse("[]"), 1, "Dummy");
            checkBobbinless(core);
        }
    }

    SECTION("Regular cores with a former keep their walls") {
        for (const std::string shapeName : {"ETD 49/25/16", "E 42/21/15", "UI 93/76/30"}) {
            INFO("Shape: " << shapeName);
            auto core = OpenMagneticsTesting::get_quick_core(shapeName, json::parse("[]"), 1, "Dummy");
            auto processed = OpenMagnetics::Bobbin::create_quick_bobbin(core).get_processed_description().value();
            CHECK(processed.get_wall_thickness() > 0);
            CHECK(processed.get_column_thickness() > 0);
        }
    }
}

// ABT #867: MVB++ read the winding windows of the bobbin's processedDescription after
// magnetic_autocomplete_safe (Core(json), Coil(json, false), then MKF's magnetic_autocomplete)
// and found uninitialised coordinates. MKF must hand back every window with a position.
TEST_CASE("Test_Autocompleted_Bobbin_Winding_Windows_Carry_Coordinates", "[constructive-model][bobbin][abt-867]") {
    settings.reset();
    clear_databases();
    for (std::string example : {"01_simple_inductor_etd34_n87.json", "01_simple_inductor_etd34_n87_1Hz.json"}) {
        INFO(example);
        std::ifstream file(std::string(__FILE__).substr(0, std::string(__FILE__).rfind('/')) + "/../MAS/examples/" + example);
        REQUIRE(file.good());
        json masJson = json::parse(file);
        json magneticJson = masJson.at("magnetic");
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(OpenMagnetics::Core(magneticJson.at("core")));
        magnetic.set_coil(OpenMagnetics::Coil(magneticJson.at("coil"), false));
        auto completed = OpenMagnetics::magnetic_autocomplete(magnetic);
        auto bobbin = completed.get_mutable_coil().resolve_bobbin();
        REQUIRE(bobbin.get_processed_description());
        auto windingWindows = bobbin.get_processed_description()->get_winding_windows();
        REQUIRE(!windingWindows.empty());
        for (auto& windingWindow : windingWindows) {
            REQUIRE(windingWindow.get_coordinates());
            auto coordinates = windingWindow.get_coordinates().value();
            REQUIRE(coordinates.size() >= 2);
            CHECK(std::isfinite(coordinates[0]));
            CHECK(std::isfinite(coordinates[1]));
            // The centre of the window lies between the column and the window's outer edge.
            CHECK(coordinates[0] > 0);
            CHECK(coordinates[0] < 0.1);
        }
    }
    settings.reset();
}

// ABT #3622: Norwe formers draw their pin rail in pinout.railBlocks (MAS 3.0), and the pins
// start where they leave their tower (Alf, 2026-12-14: "pin from the tower"), so the wire is
// wrapped on the visible piece between the tower and the standoff, as on the real part.
// Expected values are read off Norwe's drawings 90644a01 and 90575a01, not from the code.
namespace {
struct DrawnRailCase {
    std::string name;
    bool vertical;
    double towerFace;   // distance from the column centre to where a pin leaves its tower, m
    double tip;         // standoff + stated pin length, m
    size_t blocks;      // 16 towers + the other types repeated by their placement
};

double pin_top_distance(const MAS::Pin& pin, bool vertical) {
    const auto c = pin.get_coordinates().value();
    return -(vertical ? c[1] : c[2]) - pin.get_dimensions()[2] / 2;
}

double pin_tip_distance(const MAS::Pin& pin, bool vertical) {
    const auto c = pin.get_coordinates().value();
    return -(vertical ? c[1] : c[2]) + pin.get_dimensions()[2] / 2;
}

json catalogue_record_without_processing(const std::string& name) {
    json record;
    to_json(record, static_cast<MAS::Bobbin>(OpenMagnetics::find_bobbin_by_name(name)));
    record.erase("processedDescription");
    return record;
}
}  // namespace

TEST_CASE("Pin rails as drawn: Norwe formers place their pins from their towers and get the drawn blocks (ABT #3622)",
          "[constructive-model][bobbin][pins][pinrail][abt3622]") {
    const std::vector<DrawnRailCase> cases = {
        {"Bobbin ETD 39 vertical 16-pin (Norwe 90644-186)", true, 0.0256, 0.02873 + 0.0045, 16 + 2 + 2 + 2 + 2},
        {"Bobbin ETD 39 horizontal lr 16-pin (Norwe 90575-186)", false, 0.0130, 0.0165 + 0.0045, 16 + 2 + 2 + 4},
    };
    for (const auto& c : cases) {
        INFO(c.name);
        auto bobbin = OpenMagnetics::find_bobbin_by_name(c.name);
        REQUIRE(bobbin.get_processed_description());
        REQUIRE(bobbin.get_processed_description()->get_pins());
        const auto pins = bobbin.get_processed_description()->get_pins().value();
        REQUIRE(pins.size() == 16);
        const auto rails = bobbin.get_pin_rails();
        CHECK(rails.size() == c.blocks);
        const size_t along = c.vertical ? 1 : 2;
        const size_t across = c.vertical ? 2 : 1;
        for (const auto& pin : pins) {
            INFO("pin " << pin.get_name().value());
            CHECK_THAT(pin_top_distance(pin, c.vertical), Catch::Matchers::WithinAbs(c.towerFace, 1e-6));
            CHECK_THAT(pin_tip_distance(pin, c.vertical), Catch::Matchers::WithinAbs(c.tip, 1e-6));
            // The pin leaves the underside of a block whose footprint holds its axis.
            const auto p = pin.get_coordinates().value();
            bool held = false;
            for (const auto& rail : rails) {
                const bool inside = std::abs(p[0] - rail.centre[0]) <= rail.halfExtents[0] &&
                                    std::abs(p[across] - rail.centre[across]) <= rail.halfExtents[across];
                if (inside && std::abs(-(rail.centre[along] - rail.halfExtents[along]) - c.towerFace) < 1e-6) {
                    held = true;
                }
            }
            CHECK(held);
        }
        // Lying formers no longer refuse their rails because the pins are rotated.
        CHECK(pins.front().get_rotation().has_value() == !c.vertical);
    }
}

TEST_CASE("Pin rails as drawn: what the record does not draw places no pins, and contradictions throw (ABT #3622)",
          "[constructive-model][bobbin][pins][pinrail][abt3622]") {
    auto record = catalogue_record_without_processing("Bobbin ETD 39 horizontal lr 16-pin (Norwe 90575-186)");
    SECTION("a standoff without a drawn rail places no pins, and get_pin says the rail is missing") {
        record["functionalDescription"]["pinout"].erase("railBlocks");
        OpenMagnetics::Bobbin bobbin(record);
        CHECK_FALSE(bobbin.get_processed_description()->get_pins());
        CHECK_THROWS_WITH(bobbin.get_pin("1"), Catch::Matchers::ContainsSubstring("pinout.railBlocks"));
    }
    SECTION("a rail with no block where a pin is throws") {
        record["functionalDescription"]["pinout"]["railBlocks"] =
            json::parse(R"([{"placement": "single", "dimensions": [0.002, 0.002, 0.002], "coordinates": [0.0, 0.03, -0.01]}])");
        CHECK_THROWS_AS(OpenMagnetics::Bobbin(record), OpenMagnetics::InvalidInputException);
        CHECK_THROWS_WITH(OpenMagnetics::Bobbin(record), Catch::Matchers::ContainsSubstring("no block of pinout.railBlocks holds pin"));
    }
    SECTION("a vertical PQ whose railDistance disagrees with H1/2 + H3 throws") {
        auto pq = catalogue_record_without_processing("Bobbin PQ 26/25");
        REQUIRE(pq["functionalDescription"]["pinout"].contains("railDistance"));
        pq["functionalDescription"]["pinout"]["railDistance"] = pq["functionalDescription"]["pinout"]["railDistance"].get<double>() + 0.001;
        CHECK_THROWS_WITH(OpenMagnetics::Bobbin(pq), Catch::Matchers::ContainsSubstring("put the pin standoff in two places"));
    }
}
