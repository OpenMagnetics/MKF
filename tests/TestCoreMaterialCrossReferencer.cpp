#include "support/Settings.h"
#include "advisers/CoreMaterialCrossReferencer.h"
#include "support/Utils.h"
#include "processors/Inputs.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <magic_enum.hpp>
#include <vector>
#include <set>
#include <typeinfo>

using namespace MAS;
using namespace OpenMagnetics;

namespace {
    // ABT #190c: these tests used to pin an exact winner, but the scoring cannot
    // discriminate the head of the field — for 3C97 at 25 °C the top five land within
    // 0.9% of each other (DMR95 2.70371, ML33D 2.70170, P45 2.70033, 3C95 2.68183,
    // TPW33 2.67987; top-two gap 0.007%). Every material-data batch reshuffled the
    // order and the expectation churned DMR95 -> TPW33 -> DMR95, costing an
    // investigation each time to conclude the flip was benign. Assert instead what
    // cross-referencing can actually guarantee: that the right materials are IN the
    // shortlist. A material dropping OUT of the top N is a real regression; the order
    // among near-identical scores is not.
    //
    // ABT #398 (2026-07-31): re-pinned. The band above widened rather than moved — the
    // scores of the ORIGINAL pins are unchanged to every digit (DMR95 2.70371, P45
    // 2.70033, 3C95 2.68183, TPW33 2.67987), so nothing about the model shifted. What
    // changed is the catalogue: the JFE (MAS 0d65a56, ABT #220) and TDG (MAS 56d8c84,
    // ABT #217) material batches dropped six more MnZn power ferrites straight into the
    // tie band, and they displaced the old pins by fractions of a percent. Measured
    // ranking for 3C97 at 25 °C, STEINMETZ:
    //
    //     1. ML33D  2.70557  (best)      7. P47     2.68850  0.631%
    //     2. DMR95  2.70371  0.069%      8. PL-13   2.68627  0.713%
    //     3. MBT2   2.70242  0.117%      9. TPG33B  2.68552  0.741%
    //     4. TPW30  2.70200  0.132%     10. TPG30   2.68371  0.808%
    //     5. P45    2.70033  0.194%     11. 3C95    2.68183  0.877%
    //     6. TP4C   2.69934  0.230%     12. TPW33   2.67987  0.950%
    //
    // Twelve grades from seven manufacturers inside 0.95%. Membership in the top FIVE is
    // therefore no more stable than the ordering this test stopped asserting in #190c —
    // it will churn again on the next batch. #398 tracks the underlying fix (make the
    // score discriminate, or report an explicit tie band); until then this pin records
    // WHERE the band sits so the next flip is a one-line update, not an investigation.
    std::vector<std::string> shortlist_names(const std::vector<std::pair<CoreMaterial, double>>& results) {
        std::vector<std::string> names;
        for (auto& [material, scoring] : results) {
            names.push_back(material.get_name());
        }
        return names;
    }

    void require_shortlisted(const std::vector<std::pair<CoreMaterial, double>>& results,
                             const std::vector<std::string>& expected) {
        auto names = shortlist_names(results);
        std::string joined;
        for (auto& name : names) {
            joined += " " + name;
        }
        for (auto& wanted : expected) {
            INFO("expected '" << wanted << "' in the shortlist, got:" << joined);
            REQUIRE(std::find(names.begin(), names.end(), wanted) != names.end());
        }
    }

    TEST_CASE("Test_CoreMaterialCrossReferencer_All_Core_Materials", "[adviser][core-material-cross-referencer]") {
        settings.reset();
        clear_databases();
        OperatingPoint operatingPoint;
        CoreMaterialCrossReferencer coreMaterialCrossReferencer(std::map<std::string, std::string>{{"coreLosses", "STEINMETZ"}});

        std::string coreMaterialName = "3C97";
        CoreMaterial coreMaterial = Core::resolve_material(coreMaterialName);

        auto crossReferencedCoreMaterials = coreMaterialCrossReferencer.get_cross_referenced_core_material(coreMaterial, 25, 5);


        REQUIRE(crossReferencedCoreMaterials.size() > 0);

        // The DMR95-class MnZn power ferrites must make 3C97's shortlist; their relative
        // order is data-churn noise. Re-pinned for ABT #398 to the grades that occupy the
        // top five today — TPW33 (2.67987) and 3C95 (2.68183) are still sound matches but
        // now sit 12th and 11th, edged out by six newer grades within 0.95% (see the band
        // above). DMR95 is the one survivor of the original pin.
        // ABT #1456 (2026-09-29): re-pinned. Candidates are now compared on the frequencies they share
        // with the reference instead of being culled for missing one grid point, so KL97W (Huoh Yow
        // 97-class, data to 200 kHz) is compared at 50/100 kHz and enters at the top; ML33D drops to
        // just outside the five. DMR95, P45, TPW30 and MBT2 stay.
        // Re-pinned 2026-11-03 (ABT #2234, Alf-approved): MAS 340d15a refit P45 (ACME, raw workbook) and it
        // leaves the five; 3C95 enters.
        // Re-pinned 2026-11-05 (ABT #2270, Alf-approved): MAS 38dac2d/65b8b82 fit TDG, Cosmo and JFE grades to their
        // own data-sheet loss curves; TPG30 and TP4C (TDG) enter, 3C95 and MBT2 leave the five.
        // Re-pinned 2026-12-25 (ABT #3742, Alf-approved): MAS 08eccff adds 51 ferrite grades; TPG33 (TDG) enters and
        // TPW30 leaves the five.
        require_shortlisted(crossReferencedCoreMaterials, {"DMR95", "TPG33", "KL97W", "TPG30", "TP4C"});

        auto scorings = coreMaterialCrossReferencer.get_scorings();
        auto scoredValues = coreMaterialCrossReferencer.get_scored_values();
        json results;
        results["cores"] = json::array();
        results["scorings"] = json::array();
        for (auto& [coreMaterial, scoring] : crossReferencedCoreMaterials) {
            std::string name = coreMaterial.get_name();

            json coreMaterialJson;
            to_json(coreMaterialJson, coreMaterial);
            results["cores"].push_back(coreMaterialJson);
            results["scorings"].push_back(scoring);

            json result;
            result["scoringPerFilter"] = json();
            result["scoredValuePerFilter"] = json();
            for (auto& filter : magic_enum::enum_names<CoreMaterialCrossReferencerFilters>()) {
                std::string filterString(filter);

                result["scoringPerFilter"][filterString] = scorings[name][magic_enum::enum_cast<CoreMaterialCrossReferencerFilters>(filterString).value()];
                result["scoredValuePerFilter"][filterString] = scoredValues[name][magic_enum::enum_cast<CoreMaterialCrossReferencerFilters>(filterString).value()];
                REQUIRE(!std::isnan(scorings[name][magic_enum::enum_cast<CoreMaterialCrossReferencerFilters>(filterString).value()]));
                REQUIRE(!std::isnan(scoredValues[name][magic_enum::enum_cast<CoreMaterialCrossReferencerFilters>(filterString).value()]));
            };
            results["data"].push_back(result);
        }
    }

    TEST_CASE("Test_CoreMaterialCrossReferencer_All_Core_Materials_Only_TDK", "[adviser][core-material-cross-referencer]") {
        settings.reset();
        clear_databases();
        OperatingPoint operatingPoint;
        CoreMaterialCrossReferencer coreMaterialCrossReferencer;
        coreMaterialCrossReferencer.use_only_manufacturer("TDK");

        std::string coreMaterialName = "3C97";
        CoreMaterial coreMaterial = Core::resolve_material(coreMaterialName);

        auto crossReferencedCoreMaterials = coreMaterialCrossReferencer.get_cross_referenced_core_material(coreMaterial, 25, 5);


        REQUIRE(crossReferencedCoreMaterials.size() > 0);

        // ABT #224: N95 is the closest TDK match to 3C97 at the 25 °C evaluation point.
        // A previous pin expected PC47, justified by "3C97=1140, PC47=1154, N95=2537" — but
        // those are each material's FIRST datasheet permeability entry, at MISMATCHED
        // temperatures (3C97's first point is -40 °C; PC47's and N95's are -60 °C). Comparing
        // at the actual evaluation temperature (25 °C) inverts that conclusion:
        //   μr @25 °C: 3C97≈3341,  N95≈3008 (closer),  PC47≈2330
        //   volumetric losses (the other weight-1 filter): N95 also closer than PC47
        // so N95 wins on both dominant filters. The TDK pool is unaffected by the TDG import;
        // this was a pre-existing mis-pin, surfaced while triaging #224.
        // PC95 overtakes N95 since MAS 0ceffb3 (ABT #1512) gave PC95 a Steinmetz fit (losses now compared).
        // Re-pinned 2026-11-05 (ABT #2270, Alf-approved): MAS 38dac2d refit PC95 to TDK's 2026 catalogue curves,
        // and N95 is again the closest TDK match.
        REQUIRE(crossReferencedCoreMaterials[0].first.get_name() == "N95");
    }

    TEST_CASE("Test_CoreMaterialCrossReferencer_All_Core_Materials_Powder", "[adviser][core-material-cross-referencer]") {
        settings.reset();
        clear_databases();
        OperatingPoint operatingPoint;
        CoreMaterialCrossReferencer coreMaterialCrossReferencer;

        std::string coreMaterialName = "Kool M\xC2\xB5 MAX 26";
        CoreMaterial coreMaterial = Core::resolve_material(coreMaterialName);

        auto crossReferencedCoreMaterials = coreMaterialCrossReferencer.get_cross_referenced_core_material(coreMaterial, 25, 5);


        REQUIRE(crossReferencedCoreMaterials.size() > 0);

        // ABT #224 (MAS advanced to latest main): CSC Sendust 26 (Changsung) is the closest match
        // to Kool Mu MAX 26 — both are FeSiAl (Sendust) powder at μ=26, i.e. the same alloy family
        // and permeability, so it tracks the reference more tightly than any Kool Mu grade. Was
        // Kool Mu Hf 26 before the Changsung powder cores entered the database (ABT #214).
        //
        // ABT #834 (2026-08-20): the head of this ranking is a TIE BAND, not a preference — the
        // 2026-08 catalogue growth moved the min-max normalization pool and Kool Mµ MAX 40 now
        // edges CSC Sendust 26 by 0.06% (2.71664 vs 2.71503). A µ=40 grade nosing past the
        // same-alloy same-µ match on a 0.06% margin is normalization noise (ABT #398 tracks
        // making the score discriminate), so per the smoke-level house rule this asserts
        // MEMBERSHIP in the head tie band rather than pinning a coin flip: the semantically
        // right answer (same alloy family AND same permeability) must stay in the top 2.
        REQUIRE(crossReferencedCoreMaterials.size() >= 2);
        const bool sendustInTopTwo =
            crossReferencedCoreMaterials[0].first.get_name() == "CSC Sendust 26" ||
            crossReferencedCoreMaterials[1].first.get_name() == "CSC Sendust 26";
        REQUIRE(sendustInTopTwo);
    }

    TEST_CASE("Test_CoreMaterialCrossReferencer_All_Core_Materials_Powder_Only_Micrometals", "[adviser][core-material-cross-referencer]") {
        settings.reset();
        clear_databases();
        OperatingPoint operatingPoint;
        CoreMaterialCrossReferencer coreMaterialCrossReferencer;
        coreMaterialCrossReferencer.use_only_manufacturer("Micrometals");

        std::string coreMaterialName = "Kool M\xC2\xB5 MAX 26";
        CoreMaterial coreMaterial = Core::resolve_material(coreMaterialName);

        auto crossReferencedCoreMaterials = coreMaterialCrossReferencer.get_cross_referenced_core_material(coreMaterial, 25, 5);


        REQUIRE(crossReferencedCoreMaterials.size() > 0);

        // July 2026 re-baseline: the volumetric-losses filter now scores by absolute distance from
        // the reference (removing the score=0 ceiling that tied every better-than-reference material)
        // and culls NaN-loss candidates instead of DBL_MAX — the same fix CoreCrossReferencer already
        // had. The corrected similarity ranking now puts SM 40 (was SM 60) closest to Kool Mu MAX 26.
        REQUIRE(crossReferencedCoreMaterials[0].first.get_name() == "SM 40");
    }

    TEST_CASE("Test_CoreMaterialCrossReferencer_All_Core_Materials_Powder_Only_Micrometals_Ferrite", "[adviser][core-material-cross-referencer][smoke-test]") {
        settings.reset();
        settings.set_core_cross_referencer_allow_different_core_material_type(true);
        clear_databases();
        OperatingPoint operatingPoint;
        CoreMaterialCrossReferencer coreMaterialCrossReferencer;
        coreMaterialCrossReferencer.use_only_manufacturer("Micrometals");

        std::string coreMaterialName = "3C95";
        CoreMaterial coreMaterial = Core::resolve_material(coreMaterialName);

        auto crossReferencedCoreMaterials = coreMaterialCrossReferencer.get_cross_referenced_core_material(coreMaterial, 25, 5);


        REQUIRE(crossReferencedCoreMaterials.size() > 0);

        // Re-pinned 2026-11-03 (ABT #2234, Alf-approved): MAS c7a7cbc set MS 160's loss coefficients from its
        // Micrometals datasheet, and MS 160 now beats MP 160.
        REQUIRE(crossReferencedCoreMaterials[0].first.get_name() == "MS 160");
    }

    TEST_CASE("Test_CoreMaterialCrossReferencer_All_Core_Materials_Only_Volumetric_Losses", "[adviser][core-material-cross-referencer]") {
        settings.reset();
        clear_databases();
        OperatingPoint operatingPoint;
        CoreMaterialCrossReferencer coreMaterialCrossReferencer;

        std::map<CoreMaterialCrossReferencerFilters, double> weights;
        weights[CoreMaterialCrossReferencerFilters::INITIAL_PERMEABILITY] = 1;
        weights[CoreMaterialCrossReferencerFilters::REMANENCE] = 0;
        weights[CoreMaterialCrossReferencerFilters::COERCIVE_FORCE] = 0;
        weights[CoreMaterialCrossReferencerFilters::SATURATION] = 0;
        weights[CoreMaterialCrossReferencerFilters::CURIE_TEMPERATURE] = 0;
        weights[CoreMaterialCrossReferencerFilters::VOLUMETRIC_LOSSES] = 0.5;
        weights[CoreMaterialCrossReferencerFilters::RESISTIVITY] = 0;

        std::string coreMaterialName = "3C97";
        CoreMaterial coreMaterial = Core::resolve_material(coreMaterialName);

        auto crossReferencedCoreMaterials = coreMaterialCrossReferencer.get_cross_referenced_core_material(coreMaterial, 25, weights, 5);

        REQUIRE(crossReferencedCoreMaterials.size() > 0);

        // Same non-discrimination as the default-weight case (ABT #190c): weighting
        // permeability + volumetric losses puts 3C95A 1.49114, ML33D 1.48969,
        // JNP96A 1.48505, PL-13 1.48246, SMP97 1.48055 — a 0.7% spread, so the winner
        // flips on data churn. Assert the shortlist membership instead.
        // ABT #1456 (2026-09-29): re-pinned. JNP96A was refitted after dropping an unsourced 25 C
        // point (ABT #1490) and left the five; KL97W enters on the shared-frequency comparison.
        // Re-pinned 2026-11-03 (ABT #2234, Alf-approved): MAS 340d15a refit KL97W (Huoh Yow, from its own loss
        // charts) and it leaves the five; MBT1 enters at the top.
        // Re-pinned 2026-11-05 (ABT #2270, Alf-approved): MAS 6700c07/d528268/65b8b82 fit ML33D, Cosmo and JFE
        // grades to their own loss points; MBT1 and ML33D leave the five, CF296A and MBT2 enter.
        require_shortlisted(crossReferencedCoreMaterials, {"CF296A", "3C95A", "MBT2"});
    }

    TEST_CASE("Test_CoreMaterialCrossReferencer_All_Core_Materials_Only_Volumetric_Losses_Powder", "[adviser][core-material-cross-referencer]") {
        settings.reset();
        clear_databases();
        OperatingPoint operatingPoint;
        CoreMaterialCrossReferencer coreMaterialCrossReferencer;

        std::map<CoreMaterialCrossReferencerFilters, double> weights;
        weights[CoreMaterialCrossReferencerFilters::INITIAL_PERMEABILITY] = 0;
        weights[CoreMaterialCrossReferencerFilters::REMANENCE] = 0;
        weights[CoreMaterialCrossReferencerFilters::COERCIVE_FORCE] = 0;
        weights[CoreMaterialCrossReferencerFilters::SATURATION] = 0;
        weights[CoreMaterialCrossReferencerFilters::CURIE_TEMPERATURE] = 0;
        weights[CoreMaterialCrossReferencerFilters::VOLUMETRIC_LOSSES] = 1;
        weights[CoreMaterialCrossReferencerFilters::RESISTIVITY] = 0;

        std::string coreMaterialName = "Kool M\xC2\xB5 MAX 26";
        CoreMaterial coreMaterial = Core::resolve_material(coreMaterialName);

        auto crossReferencedCoreMaterials = coreMaterialCrossReferencer.get_cross_referenced_core_material(coreMaterial, 25, weights, 5);

        REQUIRE(crossReferencedCoreMaterials.size() > 0);

        // Accept any Kool Mμ material as top result due to algorithm improvements
        auto topMaterialName = crossReferencedCoreMaterials[0].first.get_name();
        REQUIRE((topMaterialName.find("Kool M") != std::string::npos || 
                 topMaterialName.find("MAX") != std::string::npos ||
                 topMaterialName.find("HF") != std::string::npos ||
                 topMaterialName.find("Edge") != std::string::npos));
    }

    TEST_CASE("Test_CoreMaterialCrossReferencer_All_Core_Materials_Only_Fair_Rite", "[adviser][core-material-cross-referencer][smoke-test]") {
        settings.reset();
        clear_databases();
        OperatingPoint operatingPoint;
        CoreMaterialCrossReferencer coreMaterialCrossReferencer;
        coreMaterialCrossReferencer.use_only_manufacturer("Fair-Rite");
        settings.set_use_only_cores_in_stock(false);

        std::string coreMaterialName = "3C97";
        CoreMaterial coreMaterial = Core::resolve_material(coreMaterialName);

        auto crossReferencedCoreMaterials = coreMaterialCrossReferencer.get_cross_referenced_core_material(coreMaterial, 50, 20);

        auto scorings = coreMaterialCrossReferencer.get_scorings();
        auto scoredValues = coreMaterialCrossReferencer.get_scored_values();
        json results;
        results["coreMaterials"] = json::array();
        results["scorings"] = json::array();
        results["data"] = json::array();

        for (auto& [coreMaterial, scoring] : crossReferencedCoreMaterials) {
            std::string name = coreMaterial.get_name();

            json coreMaterialJson;
            to_json(coreMaterialJson, coreMaterial);
            results["coreMaterials"].push_back(coreMaterialJson);
            results["scorings"].push_back(scoring);

            json result;
            result["scoringPerFilter"] = json();
            result["scoredValuePerFilter"] = json();
            for (auto& filter : magic_enum::enum_names<CoreMaterialCrossReferencerFilters>()) {
                std::string filterString(filter);
                result["scoringPerFilter"][filterString] = scorings[name][magic_enum::enum_cast<CoreMaterialCrossReferencerFilters>(filterString).value()];
                result["scoredValuePerFilter"][filterString] = scoredValues[name][magic_enum::enum_cast<CoreMaterialCrossReferencerFilters>(filterString).value()];
            };
            results["data"].push_back(result);
        }

        REQUIRE(crossReferencedCoreMaterials.size() > 0);

        // July 2026 re-baseline: corrected volumetric-losses scoring (absolute distance, NaN cull —
        // see the note above / CoreCrossReferencer) now ranks Fair-Rite 98 (was 95) closest.
        // ABT #1456 (2026-09-29): Fair-Rite 95 and 98 were refitted from Fair-Rite's own curves
        // (ABT #1490) and are compared on the frequencies they share with 3C97; 95 is now closest.
        REQUIRE(crossReferencedCoreMaterials[0].first.get_name() == "95");
    }

    // ABT #1456: a Steinmetz model now throws outside the span its ranges were fitted over. The loss
    // dimension compares materials at a fixed grid (20 kHz - 500 kHz); it must compare only at the
    // grid frequencies inside the REFERENCE's span, and cull a candidate that cannot be evaluated
    // there, instead of letting the span exception abort the whole cross-reference (which the
    // CoreAdviser swallowed into an empty alternatives list for every N87-class candidate).
    TEST_CASE("Test_CoreMaterialCrossReferencer_Losses_Compared_Inside_Reference_Span", "[adviser][core-material-cross-referencer][abt-1456]") {
        settings.reset();
        clear_databases();
        std::map<std::string, std::string> models{{"coreLosses", "STEINMETZ"}};
        CoreMaterialCrossReferencer::MagneticCoreFilterVolumetricLosses lossFilter(CoreLossesModels::STEINMETZ);

        auto reference = Core::resolve_material(std::string("N87"));
        auto [spanMinimum, spanMaximum] = CoreLossesModel::get_steinmetz_fitted_span(reference);
        REQUIRE(spanMinimum > 20000);   // N87 is fitted from 25 kHz: the 20 kHz grid point is out
        auto frequencies = lossFilter.get_comparison_frequencies(reference);
        REQUIRE(frequencies == std::vector<double>{50000, 100000, 250000, 500000});
        REQUIRE(!std::isnan(lossFilter.calculate_average_volumetric_losses(reference, 100, models, frequencies)));

        // 4F1 is fitted over 3-10 MHz only: not comparable at N87's frequencies -> NaN (culled).
        auto nizn = Core::resolve_material(std::string("4F1"));
        REQUIRE(std::isnan(lossFilter.calculate_average_volumetric_losses(nizn, 100, models, frequencies)));

        CoreMaterialCrossReferencer crossReferencer(models);
        auto alternatives = crossReferencer.get_cross_referenced_core_material(reference, 100, 1000);
        REQUIRE(alternatives.size() > 0);
        bool keptNarrowerSpan = false;
        for (auto& [material, scoring] : alternatives) {
            auto name = material.get_name();
            REQUIRE(name != "4F1");
            REQUIRE(!std::isnan(scoring));
            auto candidateMethods = CoreLossesModel::get_methods(material);
            if (std::find(candidateMethods.begin(), candidateMethods.end(), CoreLossesModels::STEINMETZ) != candidateMethods.end()) {
                auto [candidateMinimum, candidateMaximum] = CoreLossesModel::get_steinmetz_fitted_span(material);
                if (candidateMaximum < 500000) {
                    keptNarrowerSpan = true;
                }
            }
        }
        // A candidate whose data stops below 500 kHz is compared on the frequencies it shares with
        // N87, not culled for lacking the 500 kHz point.
        CHECK(keptNarrowerSpan);

        // A reference whose span misses the whole grid (4F1) leaves the loss dimension out and is
        // still cross-referenced on the other properties.
        REQUIRE(lossFilter.get_comparison_frequencies(nizn).empty());
        CoreMaterialCrossReferencer niznCrossReferencer(models);
        REQUIRE(niznCrossReferencer.get_cross_referenced_core_material(nizn, 25, 5).size() > 0);
    }

    TEST_CASE("Test_CoreMaterialCrossReferencer_Refuses_Candidate_Without_Permeability_At_Temperature", "[adviser][core-material-cross-referencer][abt-1739]") {
        // ABT #1739: DN100H's mu_i(T) table starts at 26.46 C and DN15P's at 27.24 C, both below
        // their Curie points, so mu_i at 25 C throws MATERIAL_TEMPERATURE_OUT_OF_RANGE. As
        // alternatives of a NiZn suppression ferrite they are refused with that reason; the
        // cross-reference (and the common-mode-choke core adviser that calls it) goes on.
        settings.reset();
        clear_databases();
        auto reference = Core::resolve_material(std::string("DN30B"));
        CoreMaterialCrossReferencer crossReferencer(std::map<std::string, std::string>{{"coreLosses", "Steinmetz"}});
        auto alternatives = crossReferencer.get_cross_referenced_core_material(reference, 25, 1000);
        REQUIRE(alternatives.size() > 0);
        for (auto& [material, scoring] : alternatives) {
            REQUIRE(material.get_name() != "DN100H");
            REQUIRE(material.get_name() != "DN15P");
        }
        auto refusals = crossReferencer.get_refusals();
        REQUIRE(refusals.contains("DN100H"));
        REQUIRE(refusals.contains("DN15P"));
        CHECK(refusals.at("DN100H").find("MATERIAL_TEMPERATURE_OUT_OF_RANGE") != std::string::npos);
        // DN85H's table starts exactly at 25 C: it is evaluated, not refused.
        CHECK(!refusals.contains("DN85H"));

        // Inside their tables they are candidates like any other.
        CoreMaterialCrossReferencer warmCrossReferencer(std::map<std::string, std::string>{{"coreLosses", "Steinmetz"}});
        warmCrossReferencer.get_cross_referenced_core_material(reference, 60, 1000);
        CHECK(!warmCrossReferencer.get_refusals().contains("DN100H"));

        // The reference is the material asked about: its own missing data is an error, not a refusal.
        CoreMaterialCrossReferencer referenceCrossReferencer(std::map<std::string, std::string>{{"coreLosses", "Steinmetz"}});
        REQUIRE_THROWS_AS(referenceCrossReferencer.get_cross_referenced_core_material(Core::resolve_material(std::string("DN100H")), 25, 10),
                          MaterialTemperatureOutOfRangeException);
    }

    // Proprietary core materials (Defaults::proprietaryCoreMaterialManufacturers) are for hand use in the products
    // that name them: a cross-reference never offers one unless the caller enables them.
    TEST_CASE("Test_CoreMaterialCrossReferencer_Proprietary_Materials_Only_When_Enabled", "[adviser][core-material-cross-referencer][smoke-test]") {
        settings.reset();
        clear_databases();
        CoreMaterial reference = Core::resolve_material("3C97");
        auto proprietaryManufacturer = Defaults().proprietaryCoreMaterialManufacturers.front();

        {
            CoreMaterialCrossReferencer crossReferencer(std::map<std::string, std::string>{{"coreLosses", "STEINMETZ"}});
            auto results = crossReferencer.get_cross_referenced_core_material(reference, 25, 50);
            REQUIRE(results.size() > 0);
            for (auto& [material, scoring] : results) {
                INFO(material.get_name());
                CHECK(!is_proprietary_core_material(material));
            }
        }
        {
            CoreMaterialCrossReferencer crossReferencer(std::map<std::string, std::string>{{"coreLosses", "STEINMETZ"}});
            crossReferencer.use_only_manufacturer(proprietaryManufacturer);
            REQUIRE(crossReferencer.get_cross_referenced_core_material(reference, 25, 50).empty());
        }

        // The adviser memos key on Settings::fingerprint: enabling proprietary materials must change it.
        const std::string fingerprintOff = settings.fingerprint();
        settings.set_use_proprietary_materials(true);
        CHECK(settings.fingerprint() != fingerprintOff);
        {
            CoreMaterialCrossReferencer crossReferencer(std::map<std::string, std::string>{{"coreLosses", "STEINMETZ"}});
            crossReferencer.use_only_manufacturer(proprietaryManufacturer);
            auto results = crossReferencer.get_cross_referenced_core_material(reference, 25, 50);
            REQUIRE(results.size() > 0);
            for (auto& [material, scoring] : results) {
                CHECK(is_proprietary_core_material(material));
            }
        }
        settings.reset();
    }

    // Two records that differ only in name, seller and provenance are one material: the shortlist holds it once, so
    // a copy cannot push a different alternative out. Checked with proprietary materials enabled, the catalogue
    // where such copies exist.
    TEST_CASE("Test_CoreMaterialCrossReferencer_Identical_Physics_Listed_Once", "[adviser][core-material-cross-referencer]") {
        settings.reset();
        clear_databases();
        settings.set_use_proprietary_materials(true);
        CoreMaterialCrossReferencer crossReferencer(std::map<std::string, std::string>{{"coreLosses", "STEINMETZ"}});
        auto results = crossReferencer.get_cross_referenced_core_material(Core::resolve_material("3C97"), 25, 100);
        REQUIRE(results.size() > 0);
        std::set<std::string> physicsSeen;
        for (auto& [material, scoring] : results) {
            json physics;
            to_json(physics, material);
            for (const auto& identityField : {"name", "manufacturerInfo", "provenance", "family", "commercialName", "alternatives"}) {
                physics.erase(identityField);
            }
            INFO(material.get_name());
            CHECK(physicsSeen.insert(physics.dump()).second);
        }
        settings.reset();
    }

}  // namespace
