#include <source_location>
#include <chrono>
#include "support/Painter.h"
#include "support/Utils.h"
#include "physical_models/MagnetizingInductance.h"
#include "support/Settings.h"
#include "constructive_models/CorePiece.h"
#include "TestingUtils.h"
#include "json.hpp"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <catch2/matchers/catch_matchers_string.hpp>
#include <catch2/matchers/catch_matchers_exception.hpp>
#include <filesystem>
#include <cfloat>
#include <limits>
#include <fstream>
#include <iostream>
#include <magic_enum.hpp>
#include <set>
#include <vector>
using json = nlohmann::json;
#include <typeinfo>
#include <cmath>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

using namespace MAS;
using namespace OpenMagnetics;

namespace {
    TEST_CASE("CeilFloat", "[support][utils]") {
        double value = 1.263;
        double calculatedValue = ceilFloat(value, 2);
        double expectedValue = 1.27;
        REQUIRE(expectedValue == calculatedValue);
    }

    TEST_CASE("FloorFloat", "[support][utils][smoke-test]") {
        double value = 1.263;
        double calculatedValue = floorFloat(value, 2);
        double expectedValue = 1.26;
        REQUIRE(expectedValue == calculatedValue);
    }

    TEST_CASE("Modified_Bessel", "[support][utils]") {
        double calculatedValue = modified_bessel_first_kind(0.0, std::complex<double>{1.0, 0.0}).real();
        double expectedValue = 1.2660658777520084;
        REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(calculatedValue, expectedValue * 0.001));
    }

    // ABT #1130: modified_bessel_first_kind carried the same defect as its sibling
    // bessel_first_kind (ABT #1127) — each term was divided by tgammaf(k+1)*tgammaf(order+k+1)
    // and the loop broke as soon as that SINGLE-precision product reached inf, which happens
    // around k = 21 for order 0 whatever the argument. Every term of I_n is positive, so a
    // truncated sum is always too SMALL, and past |z| ~ 23 the cut lands on the rising terms:
    // measured against mpmath, the old code returned 97.8% of I_0(30) and 11.2% of I_0(50).
    // Nothing observable was wrong because the one hot path,
    // modified_bessel_ratio_I1_I0, switches to an asymptotic expansion above |z| = 20 — this
    // pins the function itself so a new caller cannot inherit the defect.
    //
    // Reference values from mpmath at 25 dps. z = 30 and 50 are past the old break point,
    // z = 1 and 5 are controls that were always right.
    TEST_CASE("Modified Bessel of a large argument", "[support][utils][abt1130]") {
        struct Reference { double z; double i0; double i1; };
        const std::vector<Reference> references = {
            {1.0,  1.2660658777520083,  0.56515910399248503},
            {5.0,  27.239871823604447,  24.335642142450527},
            {20.0, 43558282.559553533,  42454973.385127770},
            {25.0, 5774560606.4663103,  5657865129.8787014},
            {30.0, 781672297823.97749,  768532038938.95700},
            {50.0, 2.9325537838493363e20, 2.9030785901035568e20},
        };

        for (const auto& reference : references) {
            INFO("z = " << reference.z);
            auto i0 = modified_bessel_first_kind(0.0, std::complex<double>{reference.z, 0.0});
            auto i1 = modified_bessel_first_kind(1.0, std::complex<double>{reference.z, 0.0});
            // 1e-5 relative, not tighter: the series stops when a term falls below 1e-4 of
            // the running sum, which leaves about six significant digits (measured: I_1(1)
            // lands 1.2e-6 low). That is the pre-existing convergence criterion, shared with
            // bessel_first_kind, and this test is not the place to change it. It is still
            // far tighter than the defect, which was an 89% shortfall at z = 50.
            REQUIRE_THAT(i0.real(), Catch::Matchers::WithinRel(reference.i0, 1e-5));
            REQUIRE_THAT(i1.real(), Catch::Matchers::WithinRel(reference.i1, 1e-5));
            // I_n of a real argument is real and strictly positive; the truncated series
            // stayed positive but shrank, so the magnitude check above is what catches it.
            REQUIRE(i0.imag() == 0.0);
            REQUIRE(i0.real() > i1.real());
        }
    }

    TEST_CASE("Bessel", "[support][utils]") {
        double calculatedValue = bessel_first_kind(0.0, std::complex<double>{1.0, 0.0}).real();
        double expectedValue = 0.7651976865579666;
        REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(calculatedValue, expectedValue * 0.001));

        double calculatedBerValue = kelvin_function_real(0.0, 1.0);
        double expectedBerValue = 0.98438178;
        REQUIRE_THAT(expectedBerValue, Catch::Matchers::WithinAbs(calculatedBerValue, expectedBerValue * 0.001));

        double calculatedBeiValue = kelvin_function_imaginary(0.0, 1.0);
        double expectedBeiValue = 0.24956604;
        REQUIRE_THAT(expectedBeiValue, Catch::Matchers::WithinAbs(calculatedBeiValue, expectedBeiValue * 0.001));

        double calculatedBerpValue = derivative_kelvin_function_real(0.0, 1.0);
        double expectedBerpValue = -0.06244575217903096;
        REQUIRE_THAT(expectedBerpValue, Catch::Matchers::WithinAbs(calculatedBerpValue, fabs(expectedBerpValue) * 0.001));

        double calculatedBeipValue = derivative_kelvin_function_imaginary(0.0, 1.0);
        double expectedBeipValue = 0.49739651146809727;
        REQUIRE_THAT(expectedBeipValue, Catch::Matchers::WithinAbs(calculatedBeipValue, expectedBeipValue * 0.001));
    }

    // ABT #605: Ferreira's ROUND-wire proximity factor is built from ORDER-2 Kelvin
    // functions — kelvin_function_real(2, gamma) and kelvin_function_imaginary(2, gamma) —
    // and until now only ORDER 0 was pinned anywhere. That gap mattered: the #605
    // investigation named order-2 as the most likely locus of a 10000x disagreement
    // between proximity models, specifically because bessel_first_kind divides by
    // tgammaf (the FLOAT gamma function), which is the same 'float truncating a Bessel
    // series' class that has bitten this codebase before.
    //
    // Measured, not assumed: a faithful port of bessel_first_kind including tgammaf,
    // compared against J_n(x*e^{i3pi/4}) at 30 significant digits, agrees to 3e-6
    // relative or better for orders 0 and 2 over x = 0.5..5. The float gamma costs
    // about a part in 1e6 and nothing more, so order-2 was NOT the bug. Pinning it so
    // that stays true, and so the next person does not have to re-derive it.
    //
    // Reference values from mpmath at 30 dps via ber_n(x) + i*bei_n(x) = J_n(x*e^{i3pi/4}),
    // the identity checked against Abramowitz & Stegun's order-0 pair at x = 1
    // (0.98438178 / 0.24956604) before being trusted at order 2.
    TEST_CASE("Kelvin functions of order 2", "[support][utils]") {
        struct Reference { double x; double ber2; double bei2; };
        const std::vector<Reference> references = {
            {1.0,  0.0104112417231, -0.124674535679},
            {2.0,  0.16527943067,   -0.479224502597},
            {3.5,  1.44233885257,   -0.948359035325},
        };

        for (const auto& reference : references) {
            INFO("x = " << reference.x);
            double calculatedBer2 = kelvin_function_real(2.0, reference.x);
            double calculatedBei2 = kelvin_function_imaginary(2.0, reference.x);
            // 1e-5 relative: tight enough to catch a wrong recurrence, a sign error or a
            // dropped term, loose enough for the tgammaf precision measured above.
            REQUIRE_THAT(calculatedBer2, Catch::Matchers::WithinRel(reference.ber2, 1e-5));
            REQUIRE_THAT(calculatedBei2, Catch::Matchers::WithinRel(reference.bei2, 1e-5));
        }
    }

    TEST_CASE("Test_Complete_Ellipitical_1_0", "[support][utils]") {
        double calculatedValue = comp_ellint_1(0);
        double expectedValue = M_PI / 2.0;
        REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(calculatedValue, expectedValue * 0.001));
    }

    TEST_CASE("Test_Complete_Ellipitical_1_1", "[support][utils]") {
        double calculatedValue = comp_ellint_1(1);
        double expectedValue = std::numeric_limits<double>::infinity();
        // Our implementation returns NaN, standard library may return NaN or infinity
        REQUIRE(std::isnan(calculatedValue));
        // MSVC returns infinity, GCC/Clang return NaN - both are valid for the singularity at k=1
        REQUIRE((std::isnan(expectedValue) || std::isinf(expectedValue)));
    }

    TEST_CASE("Test_Complete_Ellipitical_1_2", "[support][utils]") {
        double calculatedValue = comp_ellint_1(std::sin(M_PI / 18 / 2));
        double expectedValue = 1.573792;
        REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(calculatedValue, expectedValue * 0.01));
    }

    TEST_CASE("Test_Complete_Ellipitical_2_0", "[support][utils][smoke-test]") {
        double calculatedValue = comp_ellint_2(0);
        double expectedValue = M_PI / 2.0;
        REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(calculatedValue, expectedValue * 0.001));
    }

    TEST_CASE("Test_Complete_Ellipitical_2_1", "[support][utils]") {
        double calculatedValue = comp_ellint_2(1);
        double expectedValue = 1.0;
        REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(calculatedValue, expectedValue * 0.001));
    }

    TEST_CASE("Test_Complete_Ellipitical_2_2", "[support][utils]") {
        double calculatedValue = comp_ellint_2(std::sin(M_PI / 18 / 2));
        double expectedValue = 1.567809;
        REQUIRE_THAT(expectedValue, Catch::Matchers::WithinAbs(calculatedValue, expectedValue * 0.01));
    }

    TEST_CASE("Test_Find_By_Area_Product", "[support][utils][smoke-test]") {
        clear_databases();
        settings.set_use_toroidal_cores(false);
        settings.set_use_concentric_cores(true);

        auto shape = find_core_shape_by_area_product(0.00000003568, MAS::CoreShapeFamily::PQ);

        REQUIRE("PQ 35/35" == shape.get_name().value());
    }

    TEST_CASE("Test_Find_By_Winding_Window_Area", "[support][utils][smoke-test]") {
        clear_databases();
        settings.set_use_toroidal_cores(false);
        settings.set_use_concentric_cores(true);

        auto shape = find_core_shape_by_winding_window_area(0.00022062, MAS::CoreShapeFamily::PQ);

        REQUIRE("PQ 35/35" == shape.get_name().value());
    }

    TEST_CASE("Test_Find_By_Winding_Window_Dimensions", "[support][utils][smoke-test]") {
        clear_databases();
        settings.set_use_toroidal_cores(false);
        settings.set_use_concentric_cores(true);
        auto shape = find_core_shape_by_winding_window_dimensions(0.008825, 0.025, MAS::CoreShapeFamily::PQ);

        REQUIRE("PQ 35/35" == shape.get_name().value());
    }

    TEST_CASE("Test_Find_By_Effective_Parameters", "[support][utils][smoke-test]") {
        clear_databases();
        settings.set_use_toroidal_cores(false);
        settings.set_use_concentric_cores(true);
        auto shape = find_core_shape_by_effective_parameters(0.079, 0.000171, 0.000014, MAS::CoreShapeFamily::PQ);

        REQUIRE("PQ 35/35" == shape.get_name().value());
    }

    // ABT #334: these used to pin the RESULT NAME ("UR 46/21/11", "T 22/12.4/12.8"). Those pins
    // captured whatever the catalogue happened to contain at the time and broke the moment MAS
    // commit 3f8bd6f added 207 shapes, because the search then found genuinely closer matches.
    // Re-pinning would only defer the same break to the next data batch, so what is asserted now
    // is the PROPERTY the function actually promises: it returns the CLOSEST eligible shape.
    // That is stable under catalogue growth and is a stronger statement than any single name.
    // The search scans coreShapeDatabase, and get_shapes(true) returns exactly that database, so
    // the two see the same candidate set. clear_databases() plus the toroidal/concentric settings
    // filter it at load time, which is why no family filtering is needed here beyond the search's
    // own exclusions.
    static void require_closest_shape_by_perimeter(double desiredPerimeter) {
        auto shape = find_core_shape_by_winding_window_perimeter(desiredPerimeter);
        REQUIRE(shape.get_name());
        double returnedError = get_error_by_winding_window_perimeter(shape, desiredPerimeter);

        size_t candidatesChecked = 0;
        for (const auto& candidate : get_shapes(true)) {
            // Mirror the search's own exclusions: families with no cores to build from.
            if (candidate.get_family() == CoreShapeFamily::UT
                || candidate.get_family() == CoreShapeFamily::UI
                || candidate.get_family() == CoreShapeFamily::PQI) {
                continue;
            }
            double candidateError = get_error_by_winding_window_perimeter(candidate, desiredPerimeter);
            if (candidateError < returnedError - 1e-12) {
                UNSCOPED_INFO("returned " << shape.get_name().value() << " (error " << returnedError
                              << ") but " << candidate.get_name().value_or("?")
                              << " is closer at " << candidateError);
            }
            CHECK(candidateError >= returnedError - 1e-12);
            candidatesChecked++;
        }
        REQUIRE(candidatesChecked > 0);
    }

    TEST_CASE("Test_Find_By_Perimeter", "[support][utils]") {
        clear_databases();
        settings.set_use_toroidal_cores(true);
        settings.set_use_concentric_cores(true);

        require_closest_shape_by_perimeter(0.03487);
    }

    TEST_CASE("Test_Find_By_Perimeter_Only_Toroids", "[support][utils][smoke-test]") {
        clear_databases();
        settings.set_use_toroidal_cores(true);
        settings.set_use_concentric_cores(false);

        // With concentric cores disabled the answer must be a toroid, and still the closest one.
        auto shape = find_core_shape_by_winding_window_perimeter(0.03487);
        REQUIRE(shape.get_name());
        REQUIRE(shape.get_family() == CoreShapeFamily::T);
        require_closest_shape_by_perimeter(0.03487);
    }

    TEST_CASE("Test_Get_Shapes", "[support][utils]") {
        clear_databases();
        settings.reset();
        auto allShapeNames = get_core_shape_names();

        REQUIRE(allShapeNames.size() > 900);
    }

    TEST_CASE("Test_Get_Shapes_By_Manufacturer", "[support][utils][smoke-test]") {
        clear_databases();
        settings.reset();
        auto allShapeNames = get_core_shape_names();
        auto magneticsShapeNames = get_core_shape_names("Magnetics");
        auto ferroxcubeShapeNames = get_core_shape_names("Ferroxcube");

        REQUIRE(allShapeNames.size() > magneticsShapeNames.size());
        REQUIRE(allShapeNames.size() > ferroxcubeShapeNames.size());
    }

    // ABT #924: the shape listing is a CATALOG, the shape database is an alias INDEX.
    // Listing the index's keys put every aliased shape in the UI dropdown twice — once as
    // "EFD 25", once as "EFD 25/13/9" — and picking the alias row re-labelled itself to the
    // canonical name, which reads as the tool silently choosing a different core size.
    TEST_CASE("Test_Get_Shapes_Lists_Canonical_Names_Only", "[support][utils]") {
        clear_databases();
        settings.reset();
        auto allShapeNames = get_core_shape_names();

        std::set<std::string> listed(allShapeNames.begin(), allShapeNames.end());
        REQUIRE(listed.size() == allShapeNames.size());  // no name listed twice

        for (const auto& name : allShapeNames) {
            auto shape = find_core_shape_by_name(name);
            REQUIRE(shape.get_name());
            // Every listed name is the name the engine echoes back for that shape, so the
            // selection the user makes is the selection the UI keeps showing.
            REQUIRE(shape.get_name().value() == name);
        }

        // Aliases stay resolvable — they are just not offered as separate catalog entries.
        REQUIRE(listed.count("EFD 25/13/9") == 1);
        REQUIRE(listed.count("EFD 25") == 0);
        REQUIRE(find_core_shape_by_name("EFD 25").get_name().value() == "EFD 25/13/9");
    }

    // ABT #1070: get_shapes() iterated the alias index too, so a shape with N aliases came
    // back N+1 times (the web shape table showed "E 22/6/16" five times) and bulk consumers
    // such as calculate_all_core_data_from_shapes processed every aliased shape repeatedly.
    TEST_CASE("Test_Get_Shapes_Returns_Each_Shape_Once", "[support][utils]") {
        clear_databases();
        settings.reset();
        auto shapes = get_shapes(true);
        auto listedNames = get_core_shape_names();

        std::set<std::string> seen;
        for (const auto& shape : shapes) {
            REQUIRE(shape.get_name());
            REQUIRE(seen.insert(shape.get_name().value()).second);  // no shape twice
        }
        // Same catalogue as the name listing: every listed name, nothing but listed names.
        std::set<std::string> listed(listedNames.begin(), listedNames.end());
        REQUIRE(seen == listed);
        REQUIRE(seen.count("EFD 25/13/9") == 1);
        REQUIRE(seen.count("EFD 25") == 0);  // an alias, still resolvable, not a catalogue entry
    }

    // ABT #924: "RM 6-S" is the real name of one shape AND an alias of "RM 6/I". The alias
    // used to overwrite the canonical entry, so asking for RM 6-S handed back RM 6/I —
    // a part without the centre hole.
    TEST_CASE("Test_Core_Shape_Alias_Never_Shadows_A_Real_Shape", "[support][utils]") {
        clear_databases();
        settings.reset();

        REQUIRE(find_core_shape_by_name("RM 6-S").get_name().value() == "RM 6-S");
        REQUIRE(find_core_shape_by_name("RM 6/I").get_name().value() == "RM 6/I");
        // Since MAS 5158b4f "RM 6" is an alias of RM 6-S (one record): it resolves to its owner, and
        // the other RM 6 aliases still resolve to theirs.
        REQUIRE(find_core_shape_by_name("RM 6").get_name().value() == "RM 6-S");
        REQUIRE(find_core_shape_by_name("RM 6S/I").get_name().value() == "RM 6/I");
        REQUIRE(find_core_shape_by_name("ER 28L").get_name().value() == "ER 28L");
        REQUIRE(find_core_shape_by_name("EER 35/21/11").get_name().value() == "EER 35/21/11");
    }

    TEST_CASE("Test_Wire_Names_With_Types", "[support][utils][smoke-test]") {
        clear_databases();
        settings.reset();
        auto allWireNames = get_wire_names();
        for (auto wire : allWireNames) {
            REQUIRE((
                wire.starts_with("Round ") ||
                wire.starts_with("Litz ") ||
                wire.starts_with("Rectangular ") ||
                wire.starts_with("Planar ") ||
                wire.starts_with("Foil ")
                ));
        }
    }

    TEST_CASE("Test_Wires_With_Type_And_Standard", "[support][utils]") {
        clear_databases();
        settings.reset();
        auto allWires = get_wires();
        auto someWires = get_wires(WireType::ROUND, WireStandard::IEC_60317);
        REQUIRE(someWires.size() < allWires.size());
    }

    TEST_CASE("Test_Load_Toroidal_Cores", "[support][utils]") {
        clear_databases();
        settings.reset();
        settings.set_use_toroidal_cores(true);
        settings.set_use_concentric_cores(false);
        load_cores();

        auto allCores = coreDatabase;
        REQUIRE(allCores.size() > 0);
        for (auto core : allCores) {
            REQUIRE(core.get_type() == CoreType::TOROIDAL);
        }
    }

    TEST_CASE("Test_Load_Two_Piece_Set_Cores", "[support][utils]") {
        clear_databases();
        settings.reset();
        settings.set_use_toroidal_cores(false);
        settings.set_use_concentric_cores(true);
        load_cores();

        auto allCores = coreDatabase;
        REQUIRE(allCores.size() > 0);
        for (auto core : allCores) {
            REQUIRE(core.get_type() == CoreType::TWO_PIECE_SET);
        }
    }

    TEST_CASE("Test_Load_Cores_In_Stock", "[support][utils][abt-1168]") {
        // ABT #1168: this test ends with the stock-only catalogue loaded. The settings listener
        // resets the setting before the next test but not the catalogue, so a next test that asks
        // for the full catalogue (Test_Mas_Autocomplete: PQ 32/30 - 3C90 - Gapped 0.492 mm) found
        // the stock one already loaded and threw "Core not found". Drop the catalogues on every
        // exit, a failed REQUIRE included.
        struct ClearDatabasesOnExit {
            ~ClearDatabasesOnExit() { clear_databases(); }
        } clearDatabasesOnExit;
        clear_databases();
        settings.reset();
        settings.set_use_only_cores_in_stock(false);
        load_cores();

        auto allCores = coreDatabase;

        clear_databases();
        settings.reset();
        settings.set_use_only_cores_in_stock(true);
        load_cores();

        auto onlyCoresInStock = coreDatabase;
        REQUIRE(allCores.size() > onlyCoresInStock.size());
    }

    TEST_CASE("Test_Get_Wires_Memo_Follows_A_Catalogue_Of_The_Same_Size", "[support][utils][abt-1626]") {
        // ABT #1626: get_wires() memoised its filtered copy on the wire database SIZE, so a
        // catalogue swapped for another of the same size returned the old wires.
        clear_databases();
        load_wires();
        const auto originalWires = wireDatabase;
        const size_t roundWiresBefore = get_wires(WireType::ROUND, std::nullopt).size();
        const auto round = std::find_if(originalWires.begin(), originalWires.end(), [](const auto& entry) { return entry.second.get_type() == WireType::ROUND; });
        const auto rectangular = std::find_if(originalWires.begin(), originalWires.end(), [](const auto& entry) { return entry.second.get_type() == WireType::RECTANGULAR; });
        REQUIRE(round != originalWires.end());
        REQUIRE(rectangular != originalWires.end());

        auto swappedWires = originalWires;
        swappedWires.erase(round->first);
        swappedWires[rectangular->first + " (copy)"] = rectangular->second;
        REQUIRE(swappedWires.size() == originalWires.size());
        clear_databases();
        wireDatabase = swappedWires;
        CHECK(get_wires(WireType::ROUND, std::nullopt).size() == roundWiresBefore - 1);
        clear_databases();
    }

    TEST_CASE("Test_Core_Materials_External", "[support][utils]") {
        auto external_core_materials_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "external_core_materials.ndjson");

        std::ifstream file(external_core_materials_path, std::ios_base::binary | std::ios_base::in);
        if(!file.is_open())
            throw std::runtime_error("Failed to open " + external_core_materials_path.string());
        using Iterator = std::istreambuf_iterator<char>;
        std::string external_core_materials(Iterator{file}, Iterator{});

        clear_databases();
        load_core_materials(external_core_materials);

        auto allCoreMaterials = coreMaterialDatabase;
        REQUIRE(allCoreMaterials.size() == 4);
    }

    TEST_CASE("Test_Core_Materials_External_And_Internal", "[support][utils]") {
        auto external_core_materials_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "external_core_materials.ndjson");

        std::ifstream file(external_core_materials_path, std::ios_base::binary | std::ios_base::in);
        if(!file.is_open())
            throw std::runtime_error("Failed to open " + external_core_materials_path.string());
        using Iterator = std::istreambuf_iterator<char>;
        std::string external_core_materials(Iterator{file}, Iterator{});

        clear_databases();
        load_core_materials();

        auto allCoreMaterials = coreMaterialDatabase;

        load_core_materials(external_core_materials);

        auto allCoreMaterialsWithExternal = coreMaterialDatabase;

        REQUIRE(allCoreMaterialsWithExternal.size() > allCoreMaterials.size());
    }

    TEST_CASE("Test_Load_Advanced_Core_Materials", "[support][utils][smoke-test]") {
        // ABT #184: massLosses must merge like volumetricLosses, and a losses block
        // without a non-empty "default" method list must throw instead of UB
        auto makePoints = [](const std::string& lossesKey, const std::string& origin) {
            json points = json::array();
            for (auto [frequency, peak, value] : {std::tuple{100000.0, 0.05, 0.3}, {100000.0, 0.1, 1.2},
                                                  {200000.0, 0.05, 0.7}, {200000.0, 0.1, 2.9}}) {
                json point;
                point["magneticFluxDensity"]["frequency"] = frequency;
                point["magneticFluxDensity"]["magneticFluxDensity"]["processed"]["label"] = "sinusoidal";
                point["magneticFluxDensity"]["magneticFluxDensity"]["processed"]["peak"] = peak;
                point["magneticFluxDensity"]["magneticFluxDensity"]["processed"]["offset"] = 0;
                point["temperature"] = 25;
                point["value"] = value;
                point["origin"] = origin;
                points.push_back(point);
            }
            json record;
            record["name"] = "3C90";
            record[lossesKey]["default"] = json::array({points});
            return record;
        };

        clear_databases();
        load_core_materials();
        auto baseMaterial = coreMaterialDatabase["3C90"];
        REQUIRE(!baseMaterial.get_mass_losses());
        size_t baseVolumetricMethods = baseMaterial.get_volumetric_losses().at("default").size();

        json database = json::array({makePoints("volumetricLosses", "manufacturer"),
                                     makePoints("massLosses", "manufacturer")});
        std::string ndjson;
        for (auto& record : database) {
            ndjson += record.dump() + "\n";
        }
        load_advanced_core_materials(ndjson);

        auto material = coreMaterialDatabase["3C90"];
        REQUIRE(material.get_volumetric_losses().at("default").size() == baseVolumetricMethods + 1);
        REQUIRE(material.get_mass_losses());
        auto massLossesMethods = material.get_mass_losses().value()["default"];
        REQUIRE(massLossesMethods.size() == 1);
        REQUIRE(std::get<std::vector<MassLossesPoint>>(massLossesMethods[0]).size() == 4);
        REQUIRE(std::get<std::vector<MassLossesPoint>>(massLossesMethods[0])[0].get_origin() == "manufacturer");

        // onlyDataFromManufacturer (the default) must filter non-manufacturer mass points
        clear_databases();
        load_core_materials();
        json obfuscatedDatabase = json::array({makePoints("massLosses", "MagNet")});
        load_advanced_core_materials(obfuscatedDatabase[0].dump() + "\n");
        auto filteredMethods = coreMaterialDatabase["3C90"].get_mass_losses().value()["default"];
        REQUIRE(filteredMethods.size() == 1);
        REQUIRE(std::get<std::vector<MassLossesPoint>>(filteredMethods[0]).empty());

        // a losses block without a non-empty "default" method list must throw loudly
        clear_databases();
        load_core_materials();
        json noDefault;
        noDefault["name"] = "3C90";
        noDefault["volumetricLosses"] = json::object();
        REQUIRE_THROWS_WITH(load_advanced_core_materials(noDefault.dump() + "\n"),
                            Catch::Matchers::ContainsSubstring("non-empty \"default\""));
        json emptyDefault;
        emptyDefault["name"] = "3C90";
        emptyDefault["massLosses"]["default"] = json::array();
        REQUIRE_THROWS_WITH(load_advanced_core_materials(emptyDefault.dump() + "\n"),
                            Catch::Matchers::ContainsSubstring("non-empty \"default\""));
        clear_databases();
    }

    TEST_CASE("Test_Core_Shapes_Families", "[support][utils][smoke-test]") {
        REQUIRE(get_core_shape_families().size() > 0);
    }

    TEST_CASE("Test_Core_Shapes_Dimensions_PQ", "[support][utils][smoke-test]") {
        auto dimensions = get_shape_family_dimensions(CoreShapeFamily::PQ);
        REQUIRE(dimensions.size() == 9);
        REQUIRE(dimensions[0] == "A");
        REQUIRE(dimensions[1] == "B");
        REQUIRE(dimensions[2] == "C");
        REQUIRE(dimensions[3] == "D");
        REQUIRE(dimensions[4] == "E");
        REQUIRE(dimensions[5] == "F");
        REQUIRE(dimensions[6] == "G");
        REQUIRE(dimensions[7] == "J");
        REQUIRE(dimensions[8] == "L");
    }

    TEST_CASE("Test_Core_Shapes_Dimensions_UR", "[support][utils]") {
        auto dimensions = get_shape_family_dimensions(CoreShapeFamily::UR, "2");
        REQUIRE(dimensions.size() == 7);
        REQUIRE(dimensions[0] == "A");
        REQUIRE(dimensions[1] == "B");
        REQUIRE(dimensions[2] == "C");
        REQUIRE(dimensions[3] == "D");
        REQUIRE(dimensions[4] == "E");
        REQUIRE(dimensions[5] == "H");
        REQUIRE(dimensions[6] == "S");
    }

    TEST_CASE("Test_Core_Shapes_Dimensions_PM", "[support][utils]") {
        auto dimensions = get_shape_family_dimensions(CoreShapeFamily::PM, "1");
        REQUIRE(dimensions.size() == 12);
        REQUIRE(dimensions[0] == "A");
        REQUIRE(dimensions[1] == "B");
        REQUIRE(dimensions[2] == "C");
        REQUIRE(dimensions[3] == "D");
        REQUIRE(dimensions[4] == "E");
        REQUIRE(dimensions[5] == "F");
        REQUIRE(dimensions[6] == "G");
        REQUIRE(dimensions[7] == "H");
        REQUIRE(dimensions[8] == "alpha");
        REQUIRE(dimensions[9] == "b");
        REQUIRE(dimensions[10] == "e");
        REQUIRE(dimensions[11] == "t");
    }

    TEST_CASE("Test_Core_Shapes_Dimensions_UR_No_Subtype", "[support][utils]") {
        auto dimensions = get_shape_family_dimensions(CoreShapeFamily::UR);
        REQUIRE(dimensions.size() == 9);
        REQUIRE(dimensions[0] == "A");
        REQUIRE(dimensions[1] == "B");
        REQUIRE(dimensions[2] == "C");
        REQUIRE(dimensions[3] == "D");
        REQUIRE(dimensions[4] == "E");
        REQUIRE(dimensions[5] == "F");
        REQUIRE(dimensions[6] == "G");
        REQUIRE(dimensions[7] == "H");
        REQUIRE(dimensions[8] == "S");
    }

    TEST_CASE("Test_Core_Shapes_Family_Subtypes_UR", "[support][utils][smoke-test]") {
        auto subtypes = get_shape_family_subtypes(CoreShapeFamily::UR);
        REQUIRE(subtypes.size() == 4);
        REQUIRE(subtypes[0] == "1");
        REQUIRE(subtypes[1] == "2");
        REQUIRE(subtypes[2] == "3");
        REQUIRE(subtypes[3] == "4");
    }

    TEST_CASE("Test_Core_Shapes_Family_Subtypes_E", "[support][utils]") {
        auto subtypes = get_shape_family_subtypes(CoreShapeFamily::E);
        REQUIRE(subtypes.size() == 0);
    }

    TEST_CASE("Test_Core_Shapes_External", "[support][utils]") {
        auto external_core_shapes_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "external_core_shapes.ndjson");

        std::ifstream file(external_core_shapes_path, std::ios_base::binary | std::ios_base::in);
        if(!file.is_open())
            throw std::runtime_error("Failed to open " + external_core_shapes_path.string());
        using Iterator = std::istreambuf_iterator<char>;
        std::string external_core_shapes(Iterator{file}, Iterator{});
        settings.reset();
        settings.set_use_toroidal_cores(true);
        settings.set_use_concentric_cores(true);

        clear_databases();
        load_core_shapes(false, external_core_shapes);

        auto allCoreShapes = coreShapeDatabase;
        REQUIRE(allCoreShapes.size() == 10);
    }

    TEST_CASE("Test_Core_Shapes_External_And_Internal", "[support][utils]") {
        auto external_core_shapes_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "external_core_shapes.ndjson");

        std::ifstream file(external_core_shapes_path, std::ios_base::binary | std::ios_base::in);
        if(!file.is_open())
            throw std::runtime_error("Failed to open " + external_core_shapes_path.string());
        using Iterator = std::istreambuf_iterator<char>;
        std::string external_core_shapes(Iterator{file}, Iterator{});
        settings.reset();
        settings.set_use_toroidal_cores(true);
        settings.set_use_concentric_cores(true);

        clear_databases();
        load_core_shapes(false);

        auto allCoreShapes = coreShapeDatabase;

        load_core_shapes(false, external_core_shapes);

        auto allCoreShapesWithExternal = coreShapeDatabase;

        REQUIRE(allCoreShapesWithExternal.size() > allCoreShapes.size());
    }

    TEST_CASE("Test_Wires_External", "[support][utils]") {
        auto external_wires_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "external_wires.ndjson");

        std::ifstream file(external_wires_path, std::ios_base::binary | std::ios_base::in);
        if(!file.is_open())
            throw std::runtime_error("Failed to open " + external_wires_path.string());
        using Iterator = std::istreambuf_iterator<char>;
        std::string external_wires(Iterator{file}, Iterator{});

        clear_databases();
        load_wires(external_wires);

        auto allCoreWires = wireDatabase;
        REQUIRE(allCoreWires.size() == 24);
    }

    TEST_CASE("Test_Wires_External_And_Internal", "[support][utils]") {
        auto external_wires_path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "external_wires.ndjson");

        std::ifstream file(external_wires_path, std::ios_base::binary | std::ios_base::in);
        if(!file.is_open())
            throw std::runtime_error("Failed to open " + external_wires_path.string());
        using Iterator = std::istreambuf_iterator<char>;
        std::string external_wires(Iterator{file}, Iterator{});

        clear_databases();
        load_wires();

        auto allCoreWires = wireDatabase;

        load_wires(external_wires);

        auto allCoreWiresWithExternal = wireDatabase;

        REQUIRE(allCoreWiresWithExternal.size() > allCoreWires.size());
    }

    TEST_CASE("Test_Low_And_High_Harmonics", "[support][utils]") {
        Harmonics harmonics = json::parse(R"({"amplitudes":[2.8679315866586563e-15,2.3315003998761155,1.1284261163900786],"frequencies":[0,50,400000000]})");
        auto mainHarmonicIndexes = get_main_harmonic_indexes(harmonics, 0.05, 1);

        REQUIRE(mainHarmonicIndexes.size() == 2);
    }

    TEST_CASE("Test_Mas_Autocomplete", "[support][utils]") {
        settings.set_use_only_cores_in_stock(false);
        auto core = find_core_by_name("PQ 32/30 - 3C90 - Gapped 0.492 mm");
        OpenMagnetics::Coil coil;
        // A real winding (ABT #1849: mas_autocomplete refuses to simulate the placeholder it
        // would invent for a winding with no turns, no parallels and no wire).
        OpenMagnetics::Winding winding;
        winding.set_name("Primary");
        winding.set_number_turns(10);
        winding.set_number_parallels(1);
        winding.set_wire("Round 1.00 - Grade 1");
        coil.get_mutable_functional_description().push_back(winding);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        OpenMagnetics::Inputs inputs = OpenMagnetics::Inputs::create_quick_operating_point(100000, 42e-6, 42, WaveformLabel::SINUSOIDAL, 10, 0.5, 2);

        OpenMagnetics::Mas mas;
        mas.set_inputs(inputs);
        mas.set_magnetic(magnetic);

        auto autocompletedMas = mas_autocomplete(mas);

        REQUIRE(autocompletedMas.get_magnetic().get_core().get_geometrical_description());
        REQUIRE(autocompletedMas.get_magnetic().get_core().get_processed_description());
        REQUIRE(std::holds_alternative<CoreShape>(autocompletedMas.get_magnetic().get_core().get_functional_description().get_shape()));
        REQUIRE(std::holds_alternative<CoreMaterial>(autocompletedMas.get_magnetic().get_core().get_functional_description().get_material()));
        REQUIRE(std::holds_alternative<OpenMagnetics::Bobbin>(autocompletedMas.get_magnetic().get_coil().get_bobbin()));
        REQUIRE(autocompletedMas.get_mutable_magnetic().get_mutable_coil().resolve_bobbin().get_processed_description());
        REQUIRE(autocompletedMas.get_magnetic().get_coil().get_sections_description());
        REQUIRE(autocompletedMas.get_magnetic().get_coil().get_layers_description());
        REQUIRE(autocompletedMas.get_magnetic().get_coil().get_turns_description());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_processed());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_processed()->get_rms());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_waveform());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_harmonics());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current()->get_processed());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current()->get_processed()->get_rms());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current()->get_waveform());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current()->get_harmonics());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage()->get_processed());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage()->get_processed()->get_rms());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage()->get_waveform());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage()->get_harmonics());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points().size() == autocompletedMas.get_outputs().size());
        REQUIRE(autocompletedMas.get_outputs()[0].get_core_losses());
        REQUIRE(autocompletedMas.get_outputs()[0].get_winding_losses());
        REQUIRE(autocompletedMas.get_outputs()[0].get_inductance());
    }

    // ABT #1849: a winding that states no turns, no parallels or no wire is completed by
    // magnetic_autocomplete with a placeholder (1 turn, 1 parallel of the 10 um "Dummy" wire) so
    // the geometry can be drawn. mas_autocomplete used to simulate that stand-in as the design:
    // 12 Ohm, 48.3 W and 5880 C published for a PQ 32/30. It must refuse, naming the winding,
    // still complete the geometry when asked not to simulate, and still simulate a real winding.
    TEST_CASE("ABT1849_Mas_Autocomplete_Refuses_To_Simulate_An_Invented_Winding", "[support][utils][abt-1849]") {
        settings.reset();
        clear_databases();
        settings.set_use_only_cores_in_stock(false);
        auto core = find_core_by_name("PQ 32/30 - 3C90 - Gapped 0.492 mm");
        OpenMagnetics::Inputs inputs = OpenMagnetics::Inputs::create_quick_operating_point(100000, 42e-6, 42, WaveformLabel::SINUSOIDAL, 10, 0.5, 2);
        auto buildMas = [&](const std::string& name, int64_t numberTurns, int64_t numberParallels, const std::string& wire) {
            OpenMagnetics::Coil coil;
            OpenMagnetics::Winding winding;
            winding.set_name(name);
            winding.set_number_turns(numberTurns);
            winding.set_number_parallels(numberParallels);
            winding.set_wire(wire);
            coil.get_mutable_functional_description().push_back(winding);
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(core);
            magnetic.set_coil(coil);
            OpenMagnetics::Mas mas;
            mas.set_inputs(inputs);
            mas.set_magnetic(magnetic);
            return mas;
        };

        SECTION("a winding with no turns, no parallels and no wire is not simulated") {
            auto mas = buildMas("", 0, 0, "");
            REQUIRE_THROWS_MATCHES(mas_autocomplete(mas), OpenMagnetics::InvalidInputException,
                Catch::Matchers::MessageMatches(Catch::Matchers::ContainsSubstring("winding 1: ")
                    && Catch::Matchers::ContainsSubstring("numberTurns is 0")
                    && Catch::Matchers::ContainsSubstring("numberParallels is 0")
                    && Catch::Matchers::ContainsSubstring("it names no wire")));
        }
        SECTION("a real turn count on the placeholder wire is not simulated either") {
            auto mas = buildMas("Primary", 10, 1, "Dummy");
            REQUIRE_THROWS_MATCHES(mas_autocomplete(mas), OpenMagnetics::InvalidInputException,
                Catch::Matchers::MessageMatches(Catch::Matchers::ContainsSubstring("winding 'Primary': ")
                    && Catch::Matchers::ContainsSubstring("placeholder 'Dummy'")));
        }
        SECTION("the geometry is still completed when no simulation is asked for") {
            auto mas = buildMas("", 0, 0, "");
            auto completed = mas_autocomplete(mas, false);
            REQUIRE(completed.get_magnetic().get_coil().get_turns_description());
            REQUIRE(completed.get_magnetic().get_coil().get_functional_description()[0].get_number_turns() == 1);
            REQUIRE(completed.get_outputs().empty());
        }
        SECTION("a real winding is simulated") {
            auto mas = buildMas("Primary", 10, 1, "Round 1.00 - Grade 1");
            auto completed = mas_autocomplete(mas);
            REQUIRE(completed.get_outputs().size() == 1);
            REQUIRE(completed.get_outputs()[0].get_winding_losses());
            const double windingLosses = completed.get_outputs()[0].get_winding_losses()->get_winding_losses();
            INFO("winding losses " << windingLosses << " W");
            // Ten turns of 1 mm copper carrying a few amperes: a fraction of a watt, not the
            // placeholder's 48 W.
            REQUIRE(windingLosses > 0);
            REQUIRE(windingLosses < 5);
        }
        settings.reset();
    }

    // ABT #1071 / #2372: the web builder swaps the SHAPE of an existing core and keeps everything
    // else, so a drum picked after a gapped PQ arrives typed as the PQ's two-piece set. That type
    // contradicts the drum family. Autocomplete used to re-type it silently (the retired
    // Test_Magnetic_Autocomplete_Drum_Drops_Stale_Gap); by decision (Alf, 2026-11-13) it now throws
    // and names the family and the type, so the caller fixes the input.
    TEST_CASE("Test_Magnetic_Autocomplete_Drum_Typed_Two_Piece_Set_Throws", "[support][utils][drum][open-core][abt-2372]") {
        settings.reset();
        clear_databases();

        auto staleGap = json::array();
        staleGap.push_back(json{{"type", "subtractive"}, {"length", 0.0005}});
        auto core = OpenMagneticsTesting::get_quick_core("Bobbin 9677182209", staleGap, 1, "77");
        // Mimic the builder: the type is still the previous core's.
        core.get_mutable_functional_description().set_type(CoreType::TWO_PIECE_SET);

        OpenMagnetics::Coil coil;
        OpenMagnetics::Winding winding;
        winding.set_name("Primary");
        winding.set_number_turns(95);
        winding.set_number_parallels(1);
        winding.set_wire("Round 0.5 - Grade 1");
        coil.get_mutable_functional_description().push_back(winding);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        REQUIRE_THROWS_MATCHES(OpenMagnetics::magnetic_autocomplete(magnetic), InvalidInputException,
                               Catch::Matchers::MessageMatches(Catch::Matchers::ContainsSubstring("'twoPieceSet'") &&
                                                               Catch::Matchers::ContainsSubstring("'drum'") &&
                                                               Catch::Matchers::ContainsSubstring("'openShape'")));
        settings.reset();
    }

    TEST_CASE("Test_Mas_Autocomplete_Json", "[support][utils][bug][smoke-test]") {
        std::string masString = R"({"outputs": [], "inputs": {"designRequirements": {"isolationSides": ["primary" ], "magnetizingInductance": {"nominal": 0.00039999999999999996 }, "name": "My Design Requirements", "turnsRatios": [{"nominal": 1} ] }, "operatingPoints": [{"conditions": {"ambientTemperature": 42 }, "excitationsPerWinding": [{"frequency": 100000, "current": {"processed": {"label": "triangular", "peakToPeak": 0.5, "offset": 0, "dutyCycle": 0.5 } }, "voltage": {"processed": {"label": "rectangular", "peakToPeak": 20, "offset": 0, "dutyCycle": 0.5 } } } ], "name": "Operating Point No. 1" } ] }, "magnetic": {"coil": {"bobbin": "basic", "functionalDescription":[{"name": "Primary", "numberTurns": 4, "numberParallels": 1, "isolationSide": "primary", "wire": "Round 1.00 - Grade 1" }, {"name": "Secondary", "numberTurns": 4, "numberParallels": 1, "isolationSide": "secondary", "wire": "Round 1.00 - Grade 1" } ] }, "core": {"name": "core_E_19_8_5_N87_substractive", "functionalDescription": {"type": "twoPieceSet", "material": "N87", "shape": "PQ 32/20", "gapping": [{"type": "residual", "length": 0.000005 }], "numberStacks": 1 } }, "manufacturerInfo": {"name": "", "reference": "Example" } } })";
        json masJson = json::parse(masString);
        OpenMagnetics::Mas mas(masJson);

        auto autocompletedMas = mas_autocomplete(mas);

        REQUIRE(autocompletedMas.get_magnetic().get_core().get_geometrical_description());
        REQUIRE(autocompletedMas.get_magnetic().get_core().get_processed_description());
        REQUIRE(std::holds_alternative<CoreShape>(autocompletedMas.get_magnetic().get_core().get_functional_description().get_shape()));
        REQUIRE(std::holds_alternative<CoreMaterial>(autocompletedMas.get_magnetic().get_core().get_functional_description().get_material()));
        REQUIRE(std::holds_alternative<OpenMagnetics::Bobbin>(autocompletedMas.get_magnetic().get_coil().get_bobbin()));
        REQUIRE(autocompletedMas.get_mutable_magnetic().get_mutable_coil().resolve_bobbin().get_processed_description());
        REQUIRE(autocompletedMas.get_magnetic().get_coil().get_sections_description());
        REQUIRE(autocompletedMas.get_magnetic().get_coil().get_layers_description());
        REQUIRE(autocompletedMas.get_magnetic().get_coil().get_turns_description());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_processed());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_processed()->get_rms());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_waveform());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_harmonics());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current()->get_processed());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current()->get_processed()->get_rms());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current()->get_waveform());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current()->get_harmonics());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage()->get_processed());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage()->get_processed()->get_rms());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage()->get_waveform());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage()->get_harmonics());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points().size() == autocompletedMas.get_outputs().size());
        REQUIRE(autocompletedMas.get_outputs()[0].get_core_losses());
        REQUIRE(autocompletedMas.get_outputs()[0].get_winding_losses());
        REQUIRE(autocompletedMas.get_outputs()[0].get_inductance());
    }

    TEST_CASE("Test_Mas_Autocomplete_Json_2", "[support][utils][bug][smoke-test]") {
        auto json_path_548 = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "test_mas_autocomplete_json_2_548.json");
        std::ifstream json_file_548(json_path_548);
        std::string masString((std::istreambuf_iterator<char>(json_file_548)), std::istreambuf_iterator<char>());
        json masJson = json::parse(masString);
        OpenMagnetics::Mas mas(masJson);

        auto autocompletedMas = mas_autocomplete(mas);

        REQUIRE(autocompletedMas.get_magnetic().get_core().get_geometrical_description());
        REQUIRE(autocompletedMas.get_magnetic().get_core().get_processed_description());
        REQUIRE(std::holds_alternative<CoreShape>(autocompletedMas.get_magnetic().get_core().get_functional_description().get_shape()));
        REQUIRE(std::holds_alternative<CoreMaterial>(autocompletedMas.get_magnetic().get_core().get_functional_description().get_material()));
        REQUIRE(std::holds_alternative<OpenMagnetics::Bobbin>(autocompletedMas.get_magnetic().get_coil().get_bobbin()));
        REQUIRE(autocompletedMas.get_mutable_magnetic().get_mutable_coil().resolve_bobbin().get_processed_description());
        REQUIRE(autocompletedMas.get_magnetic().get_coil().get_sections_description());
        REQUIRE(autocompletedMas.get_magnetic().get_coil().get_layers_description());
        REQUIRE(autocompletedMas.get_magnetic().get_coil().get_turns_description());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_processed());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_processed()->get_rms());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_waveform());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_current()->get_harmonics());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current()->get_processed());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current()->get_processed()->get_rms());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current()->get_waveform());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_magnetizing_current()->get_harmonics());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage()->get_processed());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage()->get_processed()->get_rms());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage()->get_waveform());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points()[0].get_excitations_per_winding()[0].get_voltage()->get_harmonics());
        REQUIRE(autocompletedMas.get_inputs().get_operating_points().size() == autocompletedMas.get_outputs().size());
        REQUIRE(autocompletedMas.get_outputs()[0].get_core_losses());
        REQUIRE(autocompletedMas.get_outputs()[0].get_winding_losses());
        REQUIRE(autocompletedMas.get_outputs()[0].get_inductance());
    }

    TEST_CASE("Test_Mas_Autocomplete_Only_Magnetic", "[support][utils]") {
        settings.set_use_only_cores_in_stock(false);
        auto core = find_core_by_name("PQ 32/30 - 3C90 - Gapped 0.492 mm");
        OpenMagnetics::Coil coil;
        OpenMagnetics::Winding dummyWinding;
        dummyWinding.set_name("");
        dummyWinding.set_number_turns(0);
        dummyWinding.set_number_parallels(0);
        dummyWinding.set_wire("");
        coil.get_mutable_functional_description().push_back(dummyWinding);
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto autocompletedMagnetic = magnetic_autocomplete(magnetic);

        REQUIRE(autocompletedMagnetic.get_core().get_geometrical_description());
        REQUIRE(autocompletedMagnetic.get_core().get_processed_description());
        REQUIRE(std::holds_alternative<CoreShape>(autocompletedMagnetic.get_core().get_functional_description().get_shape()));
        REQUIRE(std::holds_alternative<CoreMaterial>(autocompletedMagnetic.get_core().get_functional_description().get_material()));
        REQUIRE(std::holds_alternative<OpenMagnetics::Bobbin>(autocompletedMagnetic.get_coil().get_bobbin()));
        REQUIRE(autocompletedMagnetic.get_mutable_coil().resolve_bobbin().get_processed_description());
        REQUIRE(autocompletedMagnetic.get_coil().get_sections_description());
        REQUIRE(autocompletedMagnetic.get_coil().get_layers_description());
        REQUIRE(autocompletedMagnetic.get_coil().get_turns_description());
    }

    TEST_CASE("Test_Mas_Autocomplete_Only_Magnetic_Edge_Wound", "[support][utils]") {
        settings.set_use_only_cores_in_stock(false);
        auto core = find_core_by_name("PQ 32/30 - 3C90 - Gapped 0.492 mm");
        OpenMagnetics::Coil coil;
        {
            OpenMagnetics::Winding winding;
            winding.set_name("");
            winding.set_number_turns(12);
            winding.set_number_parallels(1);
            OpenMagnetics::Wire wire;
            wire.set_nominal_value_conducting_width(0.0048);
            wire.set_nominal_value_conducting_height(0.00076);
            wire.set_nominal_value_outer_width(0.0048076);
            wire.set_nominal_value_outer_height(0.0007676);
            wire.set_number_conductors(1);
            wire.set_material("copper");
            wire.set_type(WireType::RECTANGULAR);
            // ABT #908: since ABT #902 a wire whose outer size exceeds its conductor must
            // state what insulates those surfaces. These fixtures are enamelled rectangular
            // wire: 3.8 um of enamel per face, so the outer sizes are exactly
            // conducting + 2 x 3.8 um on both axes (the previous outer widths carried an
            // arbitrary 100 um of undeclared margin, which the guard rightly rejected).
            InsulationWireCoating coating;
            coating.set_type(InsulationWireCoatingType::ENAMELLED);
            DimensionWithTolerance coatingThickness;
            coatingThickness.set_nominal(3.8e-6);
            coating.set_thickness(coatingThickness);
            wire.set_coating(coating);
            winding.set_wire(wire);
            coil.get_mutable_functional_description().push_back(winding);
        }
        {
            OpenMagnetics::Winding winding;
            winding.set_name("");
            winding.set_number_turns(1);
            winding.set_number_parallels(12);
            OpenMagnetics::Wire wire;
            wire.set_nominal_value_conducting_width(0.0038);
            wire.set_nominal_value_conducting_height(0.00076);
            wire.set_nominal_value_outer_width(0.0038076);
            wire.set_nominal_value_outer_height(0.0007676);
            wire.set_number_conductors(1);
            wire.set_material("copper");
            wire.set_type(WireType::RECTANGULAR);
            // ABT #908: enamelled, 3.8 um per face — see the first fixture wire above.
            InsulationWireCoating coating;
            coating.set_type(InsulationWireCoatingType::ENAMELLED);
            DimensionWithTolerance coatingThickness;
            coatingThickness.set_nominal(3.8e-6);
            coating.set_thickness(coatingThickness);
            wire.set_coating(coating);
            winding.set_wire(wire);
            coil.get_mutable_functional_description().push_back(winding);
        }
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        auto autocompletedMagnetic = magnetic_autocomplete(magnetic);

        REQUIRE(autocompletedMagnetic.get_core().get_geometrical_description());
        REQUIRE(autocompletedMagnetic.get_core().get_processed_description());
        REQUIRE(std::holds_alternative<CoreShape>(autocompletedMagnetic.get_core().get_functional_description().get_shape()));
        REQUIRE(std::holds_alternative<CoreMaterial>(autocompletedMagnetic.get_core().get_functional_description().get_material()));
        REQUIRE(std::holds_alternative<OpenMagnetics::Bobbin>(autocompletedMagnetic.get_coil().get_bobbin()));
        REQUIRE(autocompletedMagnetic.get_mutable_coil().resolve_bobbin().get_processed_description());
        REQUIRE(autocompletedMagnetic.get_coil().get_sections_description());
        REQUIRE(autocompletedMagnetic.get_coil().get_layers_description());
        REQUIRE(autocompletedMagnetic.get_coil().get_turns_description());


        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("Test_Mas_Autocomplete_Only_Magnetic_Edge_Wound.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);

        painter.paint_core(autocompletedMagnetic);
        painter.paint_coil_turns(autocompletedMagnetic);
        painter.export_svg();
    }

    TEST_CASE("Test_Mas_Autocomplete_Only_Magnetic_Edge_Wound_Configured", "[support][utils]") {
        settings.set_use_only_cores_in_stock(false);
        auto core = find_core_by_name("PQ 32/30 - 3C90 - Gapped 0.492 mm");
        OpenMagnetics::Coil coil;
        {
            OpenMagnetics::Winding winding;
            winding.set_name("");
            winding.set_number_turns(12);
            winding.set_number_parallels(1);
            OpenMagnetics::Wire wire;
            wire.set_nominal_value_conducting_width(0.0048);
            wire.set_nominal_value_conducting_height(0.00056);
            wire.set_nominal_value_outer_width(0.0048076);
            wire.set_nominal_value_outer_height(0.0005676);
            wire.set_number_conductors(1);
            wire.set_material("copper");
            wire.set_type(WireType::RECTANGULAR);
            // ABT #908: enamelled, 3.8 um per face — see the first fixture wire above.
            InsulationWireCoating coating;
            coating.set_type(InsulationWireCoatingType::ENAMELLED);
            DimensionWithTolerance coatingThickness;
            coatingThickness.set_nominal(3.8e-6);
            coating.set_thickness(coatingThickness);
            wire.set_coating(coating);
            winding.set_wire(wire);
            coil.get_mutable_functional_description().push_back(winding);
        }
        {
            OpenMagnetics::Winding winding;
            winding.set_name("");
            winding.set_number_turns(1);
            winding.set_number_parallels(12);
            OpenMagnetics::Wire wire;
            wire.set_nominal_value_conducting_width(0.0038);
            wire.set_nominal_value_conducting_height(0.00056);
            wire.set_nominal_value_outer_width(0.0038076);
            wire.set_nominal_value_outer_height(0.0005676);
            wire.set_number_conductors(1);
            wire.set_material("copper");
            wire.set_type(WireType::RECTANGULAR);
            // ABT #908: enamelled, 3.8 um per face — see the first fixture wire above.
            InsulationWireCoating coating;
            coating.set_type(InsulationWireCoatingType::ENAMELLED);
            DimensionWithTolerance coatingThickness;
            coatingThickness.set_nominal(3.8e-6);
            coating.set_thickness(coatingThickness);
            wire.set_coating(coating);
            winding.set_wire(wire);
            coil.get_mutable_functional_description().push_back(winding);
        }
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(core);
        magnetic.set_coil(coil);

        json configuration;

        configuration["windingOrientation"] = "contiguous";
        configuration["sectionAlignment"] = "spread";
        configuration["interleavingPattern"] = std::vector<size_t>{0, 1, 0, 1, 0, 1, 0, 1, 0, 1, 0, 1};
        configuration["turnsAlignment"] = "spread";

        auto autocompletedMagnetic = magnetic_autocomplete(magnetic, configuration);

        REQUIRE(autocompletedMagnetic.get_core().get_geometrical_description());
        REQUIRE(autocompletedMagnetic.get_core().get_processed_description());
        REQUIRE(std::holds_alternative<CoreShape>(autocompletedMagnetic.get_core().get_functional_description().get_shape()));
        REQUIRE(std::holds_alternative<CoreMaterial>(autocompletedMagnetic.get_core().get_functional_description().get_material()));
        REQUIRE(std::holds_alternative<OpenMagnetics::Bobbin>(autocompletedMagnetic.get_coil().get_bobbin()));
        REQUIRE(autocompletedMagnetic.get_mutable_coil().resolve_bobbin().get_processed_description());
        REQUIRE(autocompletedMagnetic.get_coil().get_sections_description());
        REQUIRE(autocompletedMagnetic.get_coil().get_layers_description());
        REQUIRE(autocompletedMagnetic.get_coil().get_turns_description());


        auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
        auto outFile = outputFilePath;
        outFile.append("Test_Mas_Autocomplete_Only_Magnetic_Edge_Wound_Configured.svg");
        std::filesystem::remove(outFile);
        Painter painter(outFile);

        painter.paint_core(autocompletedMagnetic);
        painter.paint_coil_turns(autocompletedMagnetic);
        painter.export_svg();
    }

    // magnetic_autocomplete reads the turns alignment, the sections orientation and the sections
    // alignment its configuration asks for. All three were read with to_json(configuration[...], value),
    // which writes the seed INTO the configuration: every requested turns alignment wound SPREAD, every
    // sections orientation CONTIGUOUS and every sections alignment SPREAD (the layersOrientation read
    // had the same fault, fixed with ABT #2071).
    TEST_CASE("Test_Mas_Autocomplete_Reads_Requested_Alignments_And_Orientation", "[support][utils][abt-2086]") {
        settings.reset();
        settings.set_use_only_cores_in_stock(false);
        auto autocompleteWith = [](const json& configuration) {
            OpenMagnetics::Magnetic magnetic;
            magnetic.set_core(find_core_by_name("PQ 32/30 - 3C90 - Gapped 0.492 mm"));
            OpenMagnetics::Coil coil;
            for (const std::string name : {"Primary", "Secondary"}) {
                OpenMagnetics::Winding winding;
                winding.set_name(name);
                winding.set_number_turns(5);
                winding.set_number_parallels(1);
                winding.set_isolation_side(IsolationSide::PRIMARY);
                winding.set_wire(find_wire_by_name("Round 0.4 - Grade 1"));
                coil.get_mutable_functional_description().push_back(winding);
            }
            magnetic.set_coil(coil);
            return magnetic_autocomplete(magnetic, configuration);
        };
        // The mean height of a winding's turns: a part-filled layer of 5 turns of 0.4 mm in the
        // PQ 32/30 window sits at the top or the bottom as its alignment says.
        auto meanHeight = [](const OpenMagnetics::Magnetic& magnetic, const std::string& winding) {
            const auto turns = magnetic.get_coil().get_turns_description().value();
            double sum = 0;
            size_t count = 0;
            for (const auto& turn : turns) {
                if (turn.get_winding() == winding) {
                    sum += turn.get_coordinates()[1];
                    ++count;
                }
            }
            REQUIRE(count > 0);
            return sum / double(count);
        };

        auto top = autocompleteWith(json{{"turnsAlignment", "innerOrTop"}});
        auto bottom = autocompleteWith(json{{"turnsAlignment", "outerOrBottom"}});
        CHECK(top.get_coil().get_turns_alignment() == CoilAlignment::INNER_OR_TOP);
        CHECK(bottom.get_coil().get_turns_alignment() == CoilAlignment::OUTER_OR_BOTTOM);
        CHECK(meanHeight(top, "Primary") > meanHeight(bottom, "Primary") + 1e-3);

        auto contiguous = autocompleteWith(json{{"windingOrientation", "contiguous"}});
        auto overlapping = autocompleteWith(json{{"windingOrientation", "overlapping"}});
        auto sectionsOrientation = [](OpenMagnetics::Magnetic& magnetic) {
            const auto bobbin = magnetic.get_mutable_coil().resolve_bobbin();
            const auto processed = bobbin.get_processed_description().value();
            const auto windows = processed.get_winding_windows();
            REQUIRE(windows[0].get_sections_orientation());
            return windows[0].get_sections_orientation().value();
        };
        CHECK(sectionsOrientation(contiguous) == WindingOrientation::CONTIGUOUS);
        CHECK(sectionsOrientation(overlapping) == WindingOrientation::OVERLAPPING);

        auto centered = autocompleteWith(json{{"sectionAlignment", "centered"}});
        const auto centeredBobbin = centered.get_mutable_coil().resolve_bobbin();
        const auto centeredProcessed = centeredBobbin.get_processed_description().value();
        const auto centeredWindows = centeredProcessed.get_winding_windows();
        REQUIRE(centeredWindows[0].get_sections_alignment());
        CHECK(centeredWindows[0].get_sections_alignment().value() == CoilAlignment::CENTERED);
        settings.reset();
    }

    TEST_CASE("Test_Mas_Autocomplete_Web_0", "[support][utils][bug]") {
        auto path = OpenMagneticsTesting::get_test_data_path(std::source_location::current(), "geometricalDescriptionDebug.mas");
        auto mas = OpenMagneticsTesting::mas_loader(path.string());
        auto magnetic = mas.get_magnetic();

        auto autocompletedMagnetic = magnetic_autocomplete(magnetic);

        REQUIRE(autocompletedMagnetic.get_core().get_geometrical_description().value()[0].get_machining());
        REQUIRE(autocompletedMagnetic.get_core().get_geometrical_description().value()[0].get_machining().value()[0].get_length() > 0);
        REQUIRE(!autocompletedMagnetic.get_core().get_geometrical_description().value()[1].get_machining());
    }

    TEST_CASE("Test_Mas_Autocomplete_Inline_Wire_Without_Outer_Diameter", "[support][utils][bug]") {
        // ABT #823: a wire given inline carries its conductor and coating but often no outer
        // size, and its name ("Round 1 - Grade 1") need not exist in the wire database. The
        // coil here is not pre-wound, so autocomplete winds it — and wind() used to read the
        // absent outer diameter straight out of the optional, killing the load with a bare
        // "bad optional access" that named neither the part, the winding, nor the field.
        // 49 of the 236 common-mode chokes in asgard's catalogue were exactly this shape, and
        // because the loader stops at the first bad record, the first one took the batch with it.
        //
        // The failing population is precisely "inline wire without an outer size AND coil not
        // pre-wound": the other 58 inline-wire records arrive already wound, so nothing ever
        // asks for the outer size. That is why it looked like a bobbin or shape problem.
        std::string magneticString = R"({"manufacturerInfo": {"name": "Test", "reference": "ABT823_CMC"}, "core": {"functionalDescription": {"type": "toroidal", "material": "3C90", "gapping": [], "numberStacks": 1, "shape": {"name": "T 36.0/23.45/15.0", "family": "t", "type": "custom", "magneticCircuit": "closed", "aliases": [], "dimensions": {"A": {"nominal": 0.036}, "B": {"nominal": 0.02345}, "C": {"nominal": 0.015}}}}}, "coil": {"bobbin": "Basic", "functionalDescription": [{"name": "primary", "numberTurns": 27, "numberParallels": 1, "isolationSide": "primary", "wire": {"type": "round", "name": "Round 1 - Grade 1", "conductingDiameter": {"nominal": 0.001}, "coating": {"type": "enamelled", "grade": 1}, "material": "copper"}}, {"name": "secondary", "numberTurns": 27, "numberParallels": 1, "isolationSide": "secondary", "wire": {"type": "round", "name": "Round 1 - Grade 1", "conductingDiameter": {"nominal": 0.001}, "coating": {"type": "enamelled", "grade": 1}, "material": "copper"}}]}})";
        json magneticJson = json::parse(magneticString);
        OpenMagnetics::Magnetic magnetic(magneticJson);

        auto autocompletedMagnetic = magnetic_autocomplete(magnetic);

        // Every winding's wire must come out with an outer size, and it must be the size MKF
        // itself derives from the conductor and its coating — not a placeholder.
        for (size_t windingIndex = 0; windingIndex < autocompletedMagnetic.get_coil().get_functional_description().size(); ++windingIndex) {
            auto wire = autocompletedMagnetic.get_mutable_coil().resolve_wire(windingIndex);
            REQUIRE(wire.get_outer_diameter());
            double outerDiameter = resolve_dimensional_values(wire.get_outer_diameter().value());
            double conductingDiameter = resolve_dimensional_values(wire.get_conducting_diameter().value());
            REQUIRE_THAT(outerDiameter, Catch::Matchers::WithinRel(wire.calculate_outer_diameter(), 1e-9));
            // Enamel adds thickness: strictly larger than the conductor, and grade 1 on a
            // 1 mm conductor is 1.062 mm in IEC 60317, so nothing pathological either way.
            REQUIRE(outerDiameter > conductingDiameter);
            REQUIRE(outerDiameter < conductingDiameter * 1.2);
        }

        // And the coil actually winds now, which is the thing that used to throw.
        REQUIRE(autocompletedMagnetic.get_coil().get_sections_description());
        REQUIRE(autocompletedMagnetic.get_coil().get_layers_description());
        REQUIRE(autocompletedMagnetic.get_coil().get_turns_description());
    }

    TEST_CASE("Test_Mas_Autocomplete_Wire_Outer_Diameter_Underivable_Names_The_Winding", "[support][utils][bug][smoke-test]") {
        // ABT #823: when the outer size genuinely cannot be derived — here a round wire with
        // no conductor diameter to derive it from — the failure must say which winding and
        // why, instead of the anonymous "bad optional access" this used to be.
        std::string magneticString = R"({"manufacturerInfo": {"name": "Test", "reference": "ABT823_UNDERIVABLE"}, "core": {"functionalDescription": {"type": "toroidal", "material": "3C90", "gapping": [], "numberStacks": 1, "shape": {"name": "T 36.0/23.45/15.0", "family": "t", "type": "custom", "magneticCircuit": "closed", "aliases": [], "dimensions": {"A": {"nominal": 0.036}, "B": {"nominal": 0.02345}, "C": {"nominal": 0.015}}}}}, "coil": {"bobbin": "Basic", "functionalDescription": [{"name": "primary", "numberTurns": 27, "numberParallels": 1, "isolationSide": "primary", "wire": {"type": "round", "coating": {"type": "enamelled", "grade": 1}, "material": "copper"}}]}})";
        json magneticJson = json::parse(magneticString);
        OpenMagnetics::Magnetic magnetic(magneticJson);

        bool threw = false;
        std::string message;
        try {
            magnetic_autocomplete(magnetic);
        }
        catch (const std::exception& e) {
            threw = true;
            message = e.what();
        }

        REQUIRE(threw);
        // Names the winding, the part, and what could not be determined. The underlying
        // cause may still appear in parentheses — that is detail, not the whole message;
        // what must never happen again is the bare optional access on its own.
        REQUIRE(message.find("winding 'primary' of magnetic") != std::string::npos);
        REQUIRE(message.find("ABT823_UNDERIVABLE") != std::string::npos);
        REQUIRE(message.find("outer dimensions") != std::string::npos);
        REQUIRE(message != "bad optional access");
    }

}  // namespace

TEST_CASE("Autocomplete picks the winding orientation from the WINDOW, not the core type", "[support][utils][abt998]") {
    // ABT #998. magnetic_autocomplete used to choose the sections orientation by CORE TYPE:
    // TWO_PIECE_SET got OVERLAPPING and everything else fell through to CONTIGUOUS. Core type
    // does not decide how a coil is wound — the window does. A round window (a toroid) is wound
    // contiguously because its turns really do advance around the bore; a rectangular window is
    // wound overlapping because its layers build radially off the former.
    //
    // The old rule swept up drums, rods, molded parts and the whole PIECE_AND_PLATE family, all
    // of which are bobbin-wound in a rectangular window, and told them to wind as flat spirals.
    // Downstream that seats the winding by the TURN-axis alignment rather than on the former, so
    // a narrow winding floats in the middle of its window instead of resting on the bobbin.
    //
    // It is also a latent trap for reclassification: moving a core OUT of TWO_PIECE_SET flipped
    // its orientation as a side effect. UT and ET below pass BOTH before and after this fix —
    // their catalogue bobbins already carry an orientation so the guard skips them — and they are
    // kept as the cores that would have been caught had the data not shielded them.
    auto orientationAfterAutocomplete = [](const std::string& shapeName) {
        json coilJson;
        coilJson["bobbin"] = "Dummy";
        coilJson["functionalDescription"] = json::array({{
            {"name", "winding 0"}, {"numberTurns", 12}, {"numberParallels", 1},
            {"isolationSide", "primary"}, {"wire", "Round 0.1 - Grade 1"}}});
        OpenMagnetics::Magnetic magnetic;
        magnetic.set_core(OpenMagnetics::Core(OpenMagnetics::find_core_shape_by_name(shapeName),
                                              OpenMagnetics::find_core_material_by_name("3C95")));
        magnetic.set_coil(OpenMagnetics::Coil(coilJson, false));
        auto completed = OpenMagnetics::magnetic_autocomplete(magnetic);
        auto bobbin = completed.get_mutable_coil().resolve_bobbin();
        auto processed = bobbin.get_processed_description().value();
        return processed.get_winding_windows()[0].get_sections_orientation().value();
    };

    // Round window: turns advance around the bore, so contiguous is right and must not change.
    CHECK(orientationAfterAutocomplete("T 25/15/10") == WindingOrientation::CONTIGUOUS);

    // Rectangular windows, all bobbin-wound, all previously told to wind as spirals.
    CHECK(orientationAfterAutocomplete("DR 2.3 + SRI 3.0") == WindingOrientation::OVERLAPPING);  // drumRing
    CHECK(orientationAfterAutocomplete("UT 20") == WindingOrientation::OVERLAPPING);             // pieceAndPlate
    CHECK(orientationAfterAutocomplete("ET 20") == WindingOrientation::OVERLAPPING);             // EI

    // The two-piece case this rule always got right, as a control: it must not have moved.
    CHECK(orientationAfterAutocomplete("E 55/28/21") == WindingOrientation::OVERLAPPING);
}

TEST_CASE("Autocomplete keeps a piece-and-plate ET/UT core and its catalogue effective length", "[support][utils][piece-and-plate-autocomplete]") {
    // magnetic_autocomplete re-typed EI and UT cores TWO_PIECE_SET even when the input said
    // pieceAndPlate, mirroring the E/U piece: le doubled and the common-mode inductance of the
    // WE-FC (ET 20, UT 20) and WE-FCL (ET 35) chokes came out at exactly 0.5x.
    //
    // References, independent of MKF:
    //   ET 20: le 50.6 mm, ET 35: le 86.7 mm -- TDK "Ferrite for Switching Power Supplies, ET, UU
    //          and FT Series" (001-01 / 20070122 / e147), table "ET Cores", HS72ET20 / HS72ET35.
    //   UT 20: le 53 mm -- the WE-FC UT20 list of parameters (Cenker LoP_IndFC_UT20_v.2, core
    //          Ae 13 mm^2 / le 53 mm), the value the supplier catalogues quote for a UT 20 set.
    // Each catalogue quotes le to its last printed digit, so the tolerance is half of that digit:
    // 0.05 mm for TDK, 0.5 mm for the LoP. A mirrored core (2x) is far outside either.
    auto autocompletedCore = [](const std::string& shapeName) {
        json coilJson;
        coilJson["bobbin"] = "Dummy";
        coilJson["functionalDescription"] = json::array({{
            {"name", "winding 0"}, {"numberTurns", 12}, {"numberParallels", 1},
            {"isolationSide", "primary"}, {"wire", "Round 0.1 - Grade 1"}}});
        json coreJson;
        coreJson["functionalDescription"] = {{"type", "pieceAndPlate"}, {"material", "3C95"},
                                             {"shape", shapeName}, {"gapping", json::array()},
                                             {"numberStacks", 1}};
        OpenMagnetics::Magnetic magnetic;
        // Functional description only, as a catalogue part arrives: autocomplete is the one
        // that processes the core, so the type it settles on decides le.
        magnetic.set_core(OpenMagnetics::Core(coreJson, false, false, false));
        magnetic.set_coil(OpenMagnetics::Coil(coilJson, false));
        return OpenMagnetics::magnetic_autocomplete(magnetic).get_core();
    };

    struct Reference { std::string shape; double le; double halfDigit; };
    for (const auto& reference : {Reference{"ET 20", 50.6e-3, 0.05e-3},
                                  Reference{"ET 35", 86.7e-3, 0.05e-3},
                                  Reference{"UT 20", 53e-3, 0.5e-3}}) {
        INFO(reference.shape);
        auto core = autocompletedCore(reference.shape);
        CHECK(core.get_functional_description().get_type() == CoreType::PIECE_AND_PLATE);
        double le = core.get_processed_description()->get_effective_parameters().get_effective_length();
        // The catalogue le is the vendor's IEC 60205 le (C1^2 / C2, corners booked as quarter circles); since ABT #1766
        // the processed le carries the field-exact corners. Compare like with like, as Test_Core_Effective_Permeability
        // does: the processed le scaled by the piece's IEC-to-exact ratio (a mirrored, doubled le stays doubled).
        auto corePiece = CorePiece::factory(std::get<CoreShape>(core.get_functional_description().get_shape()));
        auto [c1, c2, minimumArea] = corePiece->get_shape_constants();
        double pieceIecToExactLengthRatio = (c1 * c1 / c2) / corePiece->get_partial_effective_parameters().get_effective_length();
        double iecLe = le * pieceIecToExactLengthRatio;
        CHECK_THAT(iecLe, Catch::Matchers::WithinAbs(reference.le, reference.halfDigit));
    }
}

// ABT #1471: magnetic_autocomplete resolved every layer's insulation material through the static
// resolve_insulation_layer_insulation_material(Coil, name), which copied the whole coil (and twice its
// layer vector) per layer: quadratic in the layer count. A 23,600-layer plan grew a process to 24 GB.
namespace {
    OpenMagnetics::Coil coil_with_synthetic_layers(size_t numberLayers) {
        std::vector<MAS::Layer> layers;
        layers.reserve(numberLayers);
        for (size_t layerIndex = 0; layerIndex < numberLayers; ++layerIndex) {
            MAS::Layer layer;
            // Every 7th name repeats an earlier one: a name resolves to its FIRST layer.
            layer.set_name("layer " + std::to_string(layerIndex % 7 == 6 ? layerIndex - 3 : layerIndex));
            switch (layerIndex % 4) {
                case 0: break;                                              // no material: the default
                case 1: layer.set_insulation_material(std::string("FEP")); break;
                case 2: layer.set_insulation_material(std::string("ETFE")); break;
                case 3: layer.set_insulation_material(MAS::InsulationMaterial(find_insulation_material_by_name("Kapton HN"))); break;
            }
            layer.set_type(ElectricalType::INSULATION);
            layers.push_back(layer);
        }
        OpenMagnetics::Coil coil;
        coil.set_layers_description(layers);
        return coil;
    }
}

TEST_CASE("Resolving the layers' insulation materials matches the per-name path", "[support][utils][magnetic-autocomplete][abt-1471]") {
    auto coil = coil_with_synthetic_layers(300);
    const auto layersBefore = coil.get_layers_description().value();
    std::vector<json> expected;
    for (const auto& layer : layersBefore) {
        json material;
        to_json(material, OpenMagnetics::Coil::resolve_insulation_layer_insulation_material(coil, layer.get_name()));
        expected.push_back(material);
    }
    coil.resolve_layers_insulation_materials();
    const auto layersAfter = coil.get_layers_description().value();
    REQUIRE(layersAfter.size() == layersBefore.size());
    for (size_t layerIndex = 0; layerIndex < layersAfter.size(); ++layerIndex) {
        INFO(layersAfter[layerIndex].get_name());
        REQUIRE(layersAfter[layerIndex].get_insulation_material());
        json actual;
        to_json(actual, std::get<MAS::InsulationMaterial>(layersAfter[layerIndex].get_insulation_material().value()));
        CHECK(actual == expected[layerIndex]);
    }
}

TEST_CASE("Resolving the layers' insulation materials is linear in the layer count", "[support][utils][magnetic-autocomplete][abt-1471]") {
    // 20,000 layers: one pass takes milliseconds; a copy of the coil per layer takes minutes.
    auto coil = coil_with_synthetic_layers(20000);
    auto start = std::chrono::steady_clock::now();
    coil.resolve_layers_insulation_materials();
    double seconds = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
    INFO(seconds << " s");
    CHECK(seconds < 10);
    CHECK(coil.get_layers_description()->size() == 20000);
}

TEST_CASE("Autocomplete of a large wound coil keeps the per-name insulation materials", "[support][utils][magnetic-autocomplete][abt-1471]" "[smoke-test]") {
    settings.reset();
    // Two interleaved windings of fine wire on an E core: hundreds of conduction and insulation layers.
    auto core = OpenMagnetics::Core(json{{"name", "E 65/32/27"}, {"functionalDescription", {{"type", "two-piece set"}, {"shape", "E 65/32/27"},
                                         {"material", "3C95"}, {"gapping", json::array()}, {"numberStacks", 1}}}});
    json bobbinJson;
    to_json(bobbinJson, OpenMagnetics::Bobbin::create_quick_bobbin(core));
    OpenMagnetics::Coil coil(json{{"bobbin", bobbinJson}, {"functionalDescription", {
        {{"name", "Primary"}, {"numberTurns", 600}, {"numberParallels", 1}, {"isolationSide", "primary"}, {"wire", "Round 0.2 - Grade 1"}},
        {{"name", "Secondary"}, {"numberTurns", 600}, {"numberParallels", 1}, {"isolationSide", "secondary"}, {"wire", "Round 0.2 - Grade 1"}}}}}, false);
    REQUIRE(coil.wind(12));
    std::vector<json> expected;
    const auto woundLayers = coil.get_layers_description().value();
    for (const auto& layer : woundLayers) {
        json material;
        to_json(material, OpenMagnetics::Coil::resolve_insulation_layer_insulation_material(coil, layer.get_name()));
        expected.push_back(material);
    }
    INFO(expected.size() << " layers");
    CHECK(expected.size() > 40);

    OpenMagnetics::Magnetic magnetic;
    magnetic.set_core(core);
    magnetic.set_coil(coil);
    auto autocompleted = magnetic_autocomplete(magnetic);
    auto layers = autocompleted.get_coil().get_layers_description().value();
    REQUIRE(layers.size() == expected.size());
    for (size_t layerIndex = 0; layerIndex < layers.size(); ++layerIndex) {
        INFO(layers[layerIndex].get_name());
        json actual;
        to_json(actual, std::get<MAS::InsulationMaterial>(layers[layerIndex].get_insulation_material().value()));
        CHECK(actual == expected[layerIndex]);
    }
    settings.reset();
}

TEST_CASE("Test_Autocomplete_Keeps_The_Declared_Material_Of_A_Litz_Outer_Coating", "[support][utils][wire][litz][regression]") {
    // ABT #1483: a litz whose outer jacket is "insulated" with an inline FEP material came back
    // from magnetic_autocomplete as "insulated / Polyurethane 155". The coating-completion block
    // resolved the material through the wire-level resolver, which for litz answers with the
    // STRANDS' enamel (defaulted to Polyurethane 155 when the strand coating names none) and
    // wrote that onto the outer jacket. The Painter then rejected the jacket ("Unknown
    // insulated wire material") and every plot of the imported design came back empty.
    settings.reset();
    clear_databases();
    auto mas = OpenMagneticsTesting::mas_loader(std::string(__FILE__).substr(0, std::string(__FILE__).find_last_of("/\\"))
                                                + "/../MAS/examples/04_forward_xfmr_e3216_n87.json");
    auto magneticIn = mas.get_magnetic();
    auto& windings = magneticIn.get_mutable_coil().get_mutable_functional_description();
    REQUIRE(windings.size() >= 1);

    // The winding-0 wire of the reported file, verbatim in shape: strands whose enamel names no
    // material, an outer jacket with an inline FEP record.
    json litzJson = json::parse(R"({
        "type": "litz", "material": "copper", "numberConductors": 20, "standard": "IEC 60317",
        "strand": {"type": "round", "material": "copper", "numberConductors": 1, "standard": "IEC 60317",
                   "name": "Round 0.1 - Grade 1",
                   "conductingDiameter": {"nominal": 0.0001, "minimum": 9.7e-05, "maximum": 0.000103},
                   "outerDiameter": {"minimum": 0.000108, "maximum": 0.000117},
                   "coating": {"type": "enamelled", "grade": 1, "breakdownVoltage": 500}},
        "coating": {"type": "insulated", "numberLayers": 1, "thicknessLayers": 5.08e-05, "breakdownVoltage": 3000,
                    "temperatureRating": 155,
                    "material": {"name": "FEP", "aliases": ["Teflon FEP"], "composition": "Fluorinated Ethylene Propylene",
                                 "manufacturerInfo": {"name": "Chemours"}, "meltingPoint": 255, "relativePermittivity": 2,
                                 "specificHeat": 1172, "temperatureClass": 200, "thermalConductivity": 0.195,
                                 "dielectricStrength": [{"temperature": 23, "thickness": 2.5e-05, "value": 260000000},
                                                        {"temperature": 23, "thickness": 0.0005, "value": 70000000}],
                                 "resistivity": [{"temperature": -40, "value": 1e16}, {"temperature": 240, "value": 1e16}]}}
    })");
    OpenMagnetics::Wire litz(litzJson);
    windings[0].set_wire(litz);
    magneticIn.get_mutable_coil().set_turns_description(std::nullopt);
    magneticIn.get_mutable_coil().set_layers_description(std::nullopt);
    magneticIn.get_mutable_coil().set_sections_description(std::nullopt);

    auto magnetic = OpenMagnetics::magnetic_autocomplete(magneticIn);
    auto wire = magnetic.get_mutable_coil().resolve_wire(0);
    REQUIRE(wire.get_type() == WireType::LITZ);
    auto coating = wire.resolve_coating();
    REQUIRE(coating);
    REQUIRE(coating->get_type() == InsulationWireCoatingType::INSULATED);
    REQUIRE(coating->get_material());
    auto material = OpenMagnetics::Wire::resolve_coating_insulation_material(coating.value());
    CHECK(material.get_name() == "FEP");
    // The Painter must accept the completed jacket: this threw "Unknown insulated wire material".
    auto outFile = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output").append("Test_Autocomplete_Litz_FEP_Outer_Coating.svg");
    std::filesystem::remove(outFile);
    OpenMagnetics::Painter painter(outFile);
    CHECK_NOTHROW(painter.paint_wire(wire));
    settings.reset();
}

TEST_CASE("Test_Autocomplete_Throws_On_An_Unknown_Litz_Outer_Coating_Material", "[support][utils][wire][litz][regression]") {
    // The counterpart of the test above: a jacket naming a material the database does not know
    // must fail loudly, never be completed with another material.
    settings.reset();
    clear_databases();
    auto mas = OpenMagneticsTesting::mas_loader(std::string(__FILE__).substr(0, std::string(__FILE__).find_last_of("/\\"))
                                                + "/../MAS/examples/04_forward_xfmr_e3216_n87.json");
    auto magneticIn = mas.get_magnetic();
    auto& windings = magneticIn.get_mutable_coil().get_mutable_functional_description();
    json litzJson = json::parse(R"({
        "type": "litz", "material": "copper", "numberConductors": 20,
        "strand": {"type": "round", "material": "copper", "numberConductors": 1,
                   "conductingDiameter": {"nominal": 0.0001},
                   "outerDiameter": {"nominal": 0.000112},
                   "coating": {"type": "enamelled", "grade": 1}},
        "coating": {"type": "insulated", "numberLayers": 1, "thicknessLayers": 5.08e-05,
                    "material": "Not A Real Insulation Material"}
    })");
    OpenMagnetics::Wire litz(litzJson);
    windings[0].set_wire(litz);
    magneticIn.get_mutable_coil().set_turns_description(std::nullopt);
    magneticIn.get_mutable_coil().set_layers_description(std::nullopt);
    magneticIn.get_mutable_coil().set_sections_description(std::nullopt);
    REQUIRE_THROWS_WITH(OpenMagnetics::magnetic_autocomplete(magneticIn),
                        Catch::Matchers::ContainsSubstring("Not A Real Insulation Material"));
    settings.reset();
}

// ABT #1643: the first read_log() lowered the global logger level to WARNING for good, so every sink
// (the console included) got WARNING entries from then on. The capture sink now has its own level.
TEST_CASE("Test_Read_Log_Captures_Warnings_Without_Changing_The_Logger_Level", "[support][utils][abt-1643]" "[smoke-test]") {
    auto& logger = Logger::getInstance();
    const LogLevel levelBefore = logger.getLevel();
    read_log();  // starts the capture on first use, and drains it
    CHECK(logger.getLevel() == levelBefore);
    logEntry("abt-1643 read_log probe", "Coil", 1);  // verbosity 1 = WARNING
    CHECK_THAT(read_log(), Catch::Matchers::ContainsSubstring("abt-1643 read_log probe"));
    CHECK(logger.getLevel() == levelBefore);
}

// A Python user's own entries (PyOpenMagnetics.log_message) are labelled as theirs; the engine's rule stays strict.
TEST_CASE("Test_Log_Entries_From_A_Script_Are_Labelled_As_Such", "[support][utils][logger][smoke-test]") {
    auto& logger = Logger::getInstance();
    logger.disableCollector();
    logger.enableCollector(LogLevel::TRACE);
    logger.log_from_script(LogLevel::INFO, "", "Starting calculation");
    logger.log_from_script(LogLevel::DEBUG, "MyModule", "Value computed");
    logger.log_from_script(LogLevel::DEBUG, "Coil", "Not the engine's winding code");
    auto records = logger.drainCollected();
    REQUIRE(records.size() == 3);
    CHECK(records[0].moduleOfOrigin == "Your script");
    CHECK(records[0].message == "Starting calculation");
    CHECK(records[1].moduleOfOrigin == "Your script: MyModule");
    CHECK(records[2].moduleOfOrigin == "Your script: Coil");
    CHECK_THROWS_AS(logger.log(LogLevel::INFO, "MyModule", "engine entry"), std::invalid_argument);
    logger.disableCollector();
}

// Log records reach the web's Engine log with their module as the source a design engineer reads:
// MKF identifiers are translated, the translated names are kept, and an entry without a module, or
// with one nobody named, is refused loudly at any level, never shown with a blank or generic source.
TEST_CASE("Test_Log_Module_Is_Named_For_People_And_Required", "[support][utils][logger]") {
    auto& logger = Logger::getInstance();
    logger.disableCollector();
    logger.enableCollector(LogLevel::TRACE);

    logEntry("translated", "Coil", 1);
    logEntry("kept", "Operating points", 1);
    logger.warning("extrapolated", kMaterialDataExtrapolationModule);
    auto records = logger.drainCollected();
    REQUIRE(records.size() == 3);
    CHECK(records[0].moduleOfOrigin == "Winding");
    CHECK(records[1].moduleOfOrigin == "Operating points");
    CHECK(records[2].moduleOfOrigin == "Material data extrapolation");

    CHECK(user_facing_log_module("Inputs", "") == "Operating points");
    CHECK(user_facing_log_module("CoreAdviser", "") == "Core adviser");
    CHECK(user_facing_log_module("Temperature", "") == "Thermal model");

    // Refused whatever the level, including one no sink or collector would keep.
    CHECK_THROWS_WITH(logEntry("no module", "", 1), Catch::Matchers::ContainsSubstring("has no module"));
    CHECK_THROWS_WITH(logEntry("no module", "", 3), Catch::Matchers::ContainsSubstring("has no module"));
    CHECK_THROWS_WITH(logger.log(LogLevel::TRACE, "", "no module"), Catch::Matchers::ContainsSubstring("has no module"));
    CHECK_THROWS_WITH(logger.error("unnamed", "Utils"),
                      Catch::Matchers::ContainsSubstring("Log module 'Utils' has no user-facing name"));
    CHECK(logger.drainCollected().empty());
    logger.disableCollector();
}
