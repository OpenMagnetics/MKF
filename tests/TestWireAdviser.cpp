#include <source_location>
#include "support/Painter.h"
#include "advisers/CoreAdviser.h"
#include "advisers/CoilAdviser.h"
#include "support/Settings.h"
#include "advisers/WireAdviser.h"
#include "advisers/MagneticFilter.h"
#include "processors/Inputs.h"
#include "support/Utils.h"
#include "physical_models/WindingSkinEffectLosses.h"
#include "physical_models/WindingLosses.h"
#include "TestingUtils.h"

#include <catch2/catch_test_macros.hpp>
#include <catch2/matchers/catch_matchers_floating_point.hpp>
#include <vector>
#include <numbers>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <future>
#include <iostream>
#include <sstream>

using namespace MAS;
using namespace OpenMagnetics;

namespace {
    OpenMagnetics::Winding coilFunctionalDescription;
    Section section;
    SignalDescriptor current;

    int64_t numberTurns = 42;
    double windingWindowWidth = 0.005;
    double windingWindowHeight = 0.015;
    double currentRms = 2;
    double currentEffectiveFrequency = 13456;
    double temperature = 22;
    uint8_t numberSections = 1;
    size_t maximumNumberResults = 1;

    void setup() {
        coilFunctionalDescription.set_isolation_side(IsolationSide::PRIMARY);
        coilFunctionalDescription.set_name("primary");
        coilFunctionalDescription.set_number_parallels(1);
        coilFunctionalDescription.set_number_turns(numberTurns);
        coilFunctionalDescription.set_wire("Dummy");

        section.set_dimensions({windingWindowWidth, windingWindowHeight});
        section.set_coordinate_system(CoordinateSystem::CARTESIAN);
        // layersOrientation is required by MAS; left unset it is an uninitialised enum, which the
        // area filter's whole-turn layer packing (ABT #1446) reads. Concentric layers, as wound.
        section.set_layers_orientation(WindingOrientation::OVERLAPPING);

        // `current` is shared by the file's tests: without this, the waveform and harmonics Test_Planar_2 gives its 0.5 A,
        // 100 kHz current stay in the next test's, and rank its wires (ABT #1098).
        current = SignalDescriptor();
        ProcessedWaveform processed;
        processed.set_peak_to_peak(currentRms * 2 * 1.4142);
        processed.set_rms(currentRms);
        processed.set_effective_frequency(currentEffectiveFrequency);
        processed.set_offset(0);
        processed.set_label(MAS::WaveformLabel::TRIANGULAR);
        current.set_processed(processed);
    }

    // The winding loss of these turns of a wire wound on an ETD 34 (a window near the tests' 5 x 15 mm section), for a sine
    // of the tests' RMS current at their effective frequency: MKF's loss of the wound coil, not the adviser's estimate.
    double wound_losses(const OpenMagnetics::Wire& wire, int64_t numberParallels) {
        auto magnetic = OpenMagneticsTesting::get_quick_magnetic("ETD 34/17/11", OpenMagneticsTesting::get_ground_gap(0.001), {numberTurns}, 1, "N87");
        auto& coil = magnetic.get_mutable_coil();
        coil.get_mutable_functional_description()[0].set_wire(wire);
        coil.get_mutable_functional_description()[0].set_number_parallels(numberParallels);
        coil.set_turns_description(std::nullopt);
        coil.set_layers_description(std::nullopt);
        coil.set_sections_description(std::nullopt);
        INFO(wire.get_name().value_or("unnamed wire") << " x" << numberParallels);
        REQUIRE(coil.wind());
        auto inputs = OpenMagnetics::Inputs::create_quick_operating_point_only_current(currentEffectiveFrequency, 10e-6, 25, WaveformLabel::SINUSOIDAL, currentRms * 2 * std::numbers::sqrt2, 0.5, 0);
        return WindingLosses().calculate_losses(magnetic, inputs.get_operating_points()[0], 25).get_winding_losses();
    }

    // The adviser's first wire loses no more than the one it chose before it ranked by losses (ABT #3612, Alf 2026-12-13).
    void check_loses_no_more_than(const OpenMagnetics::Winding& advised, const std::string& formerWire, int64_t formerParallels) {
        auto wire = OpenMagnetics::Coil::resolve_wire(advised);
        const double advisedLosses = wound_losses(wire, advised.get_number_parallels());
        const double formerLosses = wound_losses(find_wire_by_name(formerWire), formerParallels);
        INFO(wire.get_name().value_or("unnamed wire") << " x" << advised.get_number_parallels() << " loses " << advisedLosses << " W, " << formerWire << " " << formerLosses << " W");
        CHECK(advisedLosses <= formerLosses);
    }

    TEST_CASE("Test_Round", "[constructive-model][wire-adviser]") {
        settings.reset();
        clear_databases();
        numberTurns = 2;
        currentRms = 10;
        currentEffectiveFrequency = 134567;
        setup();
        WireAdviser wireAdviser;
        settings.set_wire_adviser_include_foil(false);
        settings.set_wire_adviser_include_rectangular(false);
        settings.set_wire_adviser_include_litz(false);
        settings.set_wire_adviser_include_round(true);
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription, section, current, temperature, numberSections, maximumNumberResults);
        auto masMagneticWithCoil = masMagneticsWithCoil[0].first;

        REQUIRE(masMagneticsWithCoil.size() > 0);

        REQUIRE(WireType::ROUND == OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_type());
    }

    TEST_CASE("Test_Round_IEC_60317", "[constructive-model][wire-adviser]") {
        settings.reset();
        clear_databases();
        numberTurns = 2;
        currentRms = 10;
        currentEffectiveFrequency = 134567;
        setup();
        WireAdviser wireAdviser;
        wireAdviser.set_common_wire_standard(WireStandard::IEC_60317);
        settings.set_wire_adviser_include_foil(false);
        settings.set_wire_adviser_include_rectangular(false);
        settings.set_wire_adviser_include_litz(false);
        settings.set_wire_adviser_include_round(true);
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription, section, current, temperature, numberSections, maximumNumberResults);
        auto masMagneticWithCoil = masMagneticsWithCoil[0].first;

        REQUIRE(OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_standard().value() == WireStandard::IEC_60317);
        REQUIRE(masMagneticsWithCoil.size() > 0);
        REQUIRE(WireType::ROUND == OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_type());
    }

    TEST_CASE("Test_Round_NEMA_MW_1000_C", "[constructive-model][wire-adviser]") {
        settings.reset();
        clear_databases();
        numberTurns = 2;
        currentRms = 10;
        currentEffectiveFrequency = 134567;
        setup();
        WireAdviser wireAdviser;
        wireAdviser.set_common_wire_standard(WireStandard::NEMA_MW_1000_C);
        settings.set_wire_adviser_include_foil(false);
        settings.set_wire_adviser_include_rectangular(false);
        settings.set_wire_adviser_include_litz(false);
        settings.set_wire_adviser_include_round(true);
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription, section, current, temperature, numberSections, maximumNumberResults);
        auto masMagneticWithCoil = masMagneticsWithCoil[0].first;

        REQUIRE(OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_standard().value() == WireStandard::NEMA_MW_1000_C);
        REQUIRE(masMagneticsWithCoil.size() > 0);
        REQUIRE(WireType::ROUND == OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_type());
    }

    // ABT #1110: the preferred wire standard comes from Settings (the web sets it from the
    // profile unit system), so an adviser built after the setting only offers that standard.
    TEST_CASE("Test_Round_Preferred_Standard_From_Settings", "[constructive-model][wire-adviser][wire-standard]") {
        settings.reset();
        clear_databases();
        numberTurns = 2;
        currentRms = 10;
        currentEffectiveFrequency = 134567;
        setup();
        settings.set_wire_adviser_include_foil(false);
        settings.set_wire_adviser_include_rectangular(false);
        settings.set_wire_adviser_include_litz(false);
        settings.set_wire_adviser_include_round(true);

        settings.set_preferred_wire_standard(WireStandard::IEC_60317);
        {
            WireAdviser wireAdviser;
            REQUIRE(wireAdviser.get_common_wire_standard() == WireStandard::IEC_60317);
            auto advised = wireAdviser.get_advised_wire(coilFunctionalDescription, section, current, temperature, numberSections, maximumNumberResults);
            REQUIRE(advised.size() > 0);
            for (auto& [winding, score] : advised) {
                REQUIRE(OpenMagnetics::Coil::resolve_wire(winding).get_standard().value() == WireStandard::IEC_60317);
            }
        }
        settings.set_preferred_wire_standard(WireStandard::NEMA_MW_1000_C);
        {
            WireAdviser wireAdviser;
            auto advised = wireAdviser.get_advised_wire(coilFunctionalDescription, section, current, temperature, numberSections, maximumNumberResults);
            REQUIRE(advised.size() > 0);
            for (auto& [winding, score] : advised) {
                REQUIRE(OpenMagnetics::Coil::resolve_wire(winding).get_standard().value() == WireStandard::NEMA_MW_1000_C);
            }
        }
        settings.set_preferred_wire_standard(std::nullopt);
        {
            WireAdviser wireAdviser;
            REQUIRE(!wireAdviser.get_common_wire_standard().has_value());
        }
        settings.reset();
    }

    TEST_CASE("Test_Litz", "[constructive-model][wire-adviser]") {
        settings.reset();
        clear_databases();
        numberTurns = 2;
        currentRms = 10;
        currentEffectiveFrequency = 134567;
        setup();
        WireAdviser wireAdviser;
        settings.set_wire_adviser_include_foil(false);
        settings.set_wire_adviser_include_rectangular(false);
        settings.set_wire_adviser_include_litz(true);
        settings.set_wire_adviser_include_round(false);
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription, section, current, temperature, numberSections, maximumNumberResults);
        auto masMagneticWithCoil = masMagneticsWithCoil[0].first;

        REQUIRE(masMagneticsWithCoil.size() > 0);
        REQUIRE(WireType::LITZ == OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_type());
    }

    // ABT #2883: a synthesized litz (ABT #5) takes its strand from the preferred wire standard and carries
    // it. Its strand used to be the nearest round wire of any standard (IEC), and the bundle had no standard,
    // so under NEMA MW 1000 C (the web's imperial units) the adviser offered IEC litz.
    TEST_CASE("Test_Synthesized_Litz_Follows_Preferred_Standard", "[constructive-model][wire-adviser][wire-standard][litz]") {
        settings.reset();
        clear_databases();
        numberTurns = 2;
        currentRms = 10;
        currentEffectiveFrequency = 134567;
        setup();
        settings.set_wire_adviser_include_foil(false);
        settings.set_wire_adviser_include_rectangular(false);
        settings.set_wire_adviser_include_litz(true);
        settings.set_wire_adviser_include_round(false);

        for (auto standard : {WireStandard::NEMA_MW_1000_C, WireStandard::IEC_60317}) {
            WireAdviser wireAdviser;
            wireAdviser.set_common_wire_standard(standard);
            wireAdviser.set_synthesize_litz(true);
            auto advised = wireAdviser.get_advised_wire(coilFunctionalDescription, section, current, temperature, numberSections, 100000);
            size_t synthesized = 0;
            for (auto& [winding, score] : advised) {
                auto wire = OpenMagnetics::Coil::resolve_wire(winding);
                if (wire.get_name().value_or("").rfind("Synthesized Litz", 0) != 0) {
                    continue;
                }
                ++synthesized;
                REQUIRE(wire.get_standard() == standard);
                auto strand = OpenMagnetics::Wire::resolve_strand(wire);
                REQUIRE(strand.get_standard() == standard);
            }
            REQUIRE(synthesized > 0);
        }
        settings.reset();
    }

    TEST_CASE("Test_Rectangular", "[constructive-model][wire-adviser]") {
        settings.reset();
        clear_databases();
        numberTurns = 2;
        currentRms = 10;
        currentEffectiveFrequency = 134567;
        setup();
        WireAdviser wireAdviser;
        settings.set_wire_adviser_include_foil(false);
        settings.set_wire_adviser_include_rectangular(true);
        settings.set_wire_adviser_include_litz(false);
        settings.set_wire_adviser_include_round(false);
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription, section, current, temperature, numberSections, maximumNumberResults);
        auto masMagneticWithCoil = masMagneticsWithCoil[0].first;

        REQUIRE(masMagneticsWithCoil.size() > 0);
        REQUIRE(WireType::RECTANGULAR == OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_type());
    }

    TEST_CASE("Test_Foil", "[constructive-model][wire-adviser][smoke-test]") {
        settings.reset();
        clear_databases();
        numberTurns = 2;
        currentRms = 10;
        currentEffectiveFrequency = 134567;
        setup();
        WireAdviser wireAdviser;
        settings.set_wire_adviser_include_foil(true);
        settings.set_wire_adviser_include_rectangular(false);
        settings.set_wire_adviser_include_litz(false);
        settings.set_wire_adviser_include_round(false);
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription, section, current, temperature, numberSections, maximumNumberResults);
        auto masMagneticWithCoil = masMagneticsWithCoil[0].first;

        REQUIRE(masMagneticsWithCoil.size() > 0);
        REQUIRE(WireType::FOIL == OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_type());
    }

    TEST_CASE("Test_WireAdviser_Foil_Candidates_Carry_The_Lead_Conductor_The_Adviser_Sized_With_Real_Winding", "[constructive-model][wire-adviser][real-winding][abt-1496]") {
        // ABT #1496 (Alf, 2026-10-11): with real winding geometry on, a foil end that leaves across
        // the layers wound over it needs a conductor of its own joined to the sheet, or the real
        // winder throws. The adviser sizes it by its own rules: the smallest outer section among the
        // round and rectangular wires it may use here that carries one parallel's current alone
        // within the maximum effective current density; it writes it on both ends, leaving radially.
        // The real-winder probe of the area filter (ABT #1699) then lays the candidate out; the same
        // foil with no lead stated is refused. With the setting off no connection is written.
        settings.reset();
        clear_databases();
        numberTurns = 4;
        currentRms = 10;
        currentEffectiveFrequency = 134567;
        setup();
        section.set_name("primary section 0");
        section.set_type(ElectricalType::CONDUCTION);
        section.set_coordinates({0.01, 0, 0});
        settings.set_wire_adviser_include_foil(true);
        settings.set_wire_adviser_include_round(true);
        settings.set_wire_adviser_include_rectangular(false);
        settings.set_wire_adviser_include_litz(false);
        settings.set_wire_adviser_include_planar(false);
        load_wires();
        std::vector<OpenMagnetics::Wire> wires;
        for (auto& [name, wire] : wireDatabase) {
            if (wire.get_type() == WireType::FOIL || wire.get_type() == WireType::ROUND) {
                wires.push_back(wire);
            }
        }
        WireAdviser wireAdviser;
        const double maximumDensity = wireAdviser.get_maximum_effective_current_density();

        settings.set_coil_use_real_winding_geometry(false);
        auto idealDataset = wireAdviser.create_dataset(coilFunctionalDescription, &wires, section, current, temperature);
        size_t idealFoils = 0;
        for (auto& [winding, scoring] : idealDataset) {
            if (OpenMagnetics::Coil::resolve_wire(winding).get_type() == WireType::FOIL) {
                ++idealFoils;
                CHECK(!winding.get_connections());
            }
        }
        REQUIRE(idealFoils > 0);

        settings.set_coil_use_real_winding_geometry(true);
        auto dataset = wireAdviser.create_dataset(coilFunctionalDescription, &wires, section, current, temperature);
        size_t foils = 0;
        size_t probed = 0;
        MagneticFilterAreaWithParallels filter;
        const double sectionArea = section.get_dimensions()[0] * section.get_dimensions()[1];
        for (auto& [winding, scoring] : dataset) {
            if (OpenMagnetics::Coil::resolve_wire(winding).get_type() != WireType::FOIL) {
                continue;
            }
            ++foils;
            REQUIRE(winding.get_connections());
            const auto connections = winding.get_connections().value();
            REQUIRE(connections.size() == 2);
            std::optional<OpenMagnetics::Wire> lead;
            for (const auto& connection : connections) {
                REQUIRE(connection.get_end());
                CHECK(!connection.get_parallel());
                REQUIRE(connection.get_lead_conductor());
                REQUIRE(std::holds_alternative<MAS::Wire>(connection.get_lead_conductor().value()));
                REQUIRE(connection.get_exit());
                CHECK(connection.get_exit().value() == LeadExit::RADIAL);
                OpenMagnetics::Wire thisLead(std::get<MAS::Wire>(connection.get_lead_conductor().value()));
                if (lead) {
                    CHECK(thisLead.get_name() == lead->get_name());
                }
                lead = thisLead;
            }
            CHECK(lead->get_type() == WireType::ROUND);
            const double parallels = static_cast<double>(winding.get_number_parallels());
            CHECK(lead->calculate_effective_current_density(current, temperature) <= parallels * maximumDensity);
            // No smaller allowed wire would carry it.
            const double leadSection = lead->get_maximum_outer_width() * lead->get_maximum_outer_height();
            for (auto& wire : wires) {
                if (wire.get_type() != WireType::ROUND) {
                    continue;
                }
                if (wire.get_maximum_outer_width() * wire.get_maximum_outer_height() < leadSection) {
                    CHECK(wire.calculate_effective_current_density(current, temperature) > parallels * maximumDensity);
                }
            }
            if (probed < 2) {
                ++probed;
                INFO(OpenMagnetics::Coil::resolve_wire(winding).get_name().value_or("") << " x" << winding.get_number_parallels());
                auto accepted = filter.evaluate_magnetic(winding, section, 1, sectionArea, false);
                INFO(filter.get_first_real_winding_refusal());
                CHECK(accepted.first);
                auto withoutLead = winding;
                withoutLead.set_connections(std::nullopt);
                MagneticFilterAreaWithParallels refusingFilter;
                CHECK(!refusingFilter.evaluate_magnetic(withoutLead, section, 1, sectionArea, false).first);
                CHECK(refusingFilter.get_first_real_winding_refusal().find("leadConductor") != std::string::npos);
            }
        }
        CHECK(foils > 0);
        CHECK(probed > 0);
        settings.reset();
    }

    TEST_CASE("Test_Planar_2", "[constructive-model][wire-adviser][smoke-test]") {
        settings.reset();
        clear_databases();
        numberTurns = 4;  // Reduced turns to fit in available space
        currentRms = 0.5;  // Reduced current to match planar wire capacity
        currentEffectiveFrequency = 134567;
        setup();
        WireAdviser wireAdviser;
        // Use larger section height to accommodate planar wires (70um copper + clearance)
        section.set_dimensions({windingWindowWidth, 0.0002});  // 200µm height

        current = OpenMagnetics::Inputs::standardize_waveform(current, 100000);
        auto waveform = current.get_waveform().value();
        auto sampledWaveform = OpenMagnetics::Inputs::calculate_sampled_waveform(waveform, 100000);
        current.set_harmonics(OpenMagnetics::Inputs::calculate_harmonics_data(sampledWaveform, 100000));

        auto masMagneticsWithCoil = wireAdviser.get_advised_planar_wire(coilFunctionalDescription, section, current, temperature, 3, 1000);
        REQUIRE(masMagneticsWithCoil.size() > 0);
        auto masMagneticWithCoil = masMagneticsWithCoil[0].first;
        REQUIRE(WireType::PLANAR == OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_type());
    }

    TEST_CASE("Test_WireAdviser_Low_Frequency_Few_Turns", "[constructive-model][wire-adviser]") {
        settings.reset();
        clear_databases();
        numberTurns = 2;
        currentRms = 100;
        currentEffectiveFrequency = 13456;
        setup();
        WireAdviser wireAdviser;
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription, section, current, temperature, numberSections, maximumNumberResults);
        auto masMagneticWithCoil = masMagneticsWithCoil[0].first;

        REQUIRE(masMagneticsWithCoil.size() > 0);
        // For high current and few turns, rectangular, foil, or litz are all valid choices
        auto wireType = OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_type();
        REQUIRE((wireType == WireType::RECTANGULAR || wireType == WireType::FOIL || wireType == WireType::LITZ));
    }

    TEST_CASE("Test_WireAdviser_Low_Frequency_Many_Turns", "[constructive-model][wire-adviser]") {
        settings.reset();
        clear_databases();
        numberTurns = 42;
        currentRms = 2;
        currentEffectiveFrequency = 13456;
        setup();
        WireAdviser wireAdviser;
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription,
                                                                 section,
                                                                 current,
                                                                 temperature,
                                                                 numberSections,
                                                                 maximumNumberResults);
        auto masMagneticWithCoil = masMagneticsWithCoil[0].first;

        REQUIRE(masMagneticsWithCoil.size() > 0);
        // Round or Litz are both valid choices for low frequency with many turns
        auto wireType = OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_type();
        REQUIRE((wireType == WireType::ROUND || wireType == WireType::LITZ));
    }

    TEST_CASE("Test_WireAdviser_Low_Frequency_Gazillion_Turns", "[constructive-model][wire-adviser]") {
        settings.reset();
        clear_databases();
        numberTurns = 666;
        currentRms = 0.2;
        currentEffectiveFrequency = 13456;
        setup();
        WireAdviser wireAdviser;
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription,
                                                                 section,
                                                                 current,
                                                                 temperature,
                                                                 numberSections,
                                                                 maximumNumberResults);
        auto masMagneticWithCoil = masMagneticsWithCoil[0].first;

        REQUIRE(masMagneticsWithCoil.size() > 0);
        // Round or Litz are both valid choices for low frequency with gazillion turns
        auto wireType = OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_type();
        REQUIRE((wireType == WireType::ROUND || wireType == WireType::LITZ));
    }

    TEST_CASE("Test_WireAdviser_Medium_Frequency_Few_Turns", "[constructive-model][wire-adviser]") {
        settings.reset();
        clear_databases();
        numberTurns = 2;
        currentRms = 2;
        currentEffectiveFrequency = 213456;
        setup();
        WireAdviser wireAdviser;
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription,
                                                                 section,
                                                                 current,
                                                                 temperature,
                                                                 numberSections,
                                                                 maximumNumberResults);
        auto masMagneticWithCoil = masMagneticsWithCoil[0].first;

        REQUIRE(masMagneticsWithCoil.size() > 0);
        REQUIRE(WireType::LITZ == OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_type());
        check_loses_no_more_than(masMagneticWithCoil, "Litz 35x0.5 - Grade 1 - Unserved", 1);
    }

    TEST_CASE("Test_WireAdviser_Medium_High_Frequency_Many_Turns", "[constructive-model][wire-adviser]") {
        settings.reset();
        clear_databases();
        numberTurns = 42;
        currentRms = 2;
        currentEffectiveFrequency = 613456;
        setup();
        WireAdviser wireAdviser;
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription,
                                                                 section,
                                                                 current,
                                                                 temperature,
                                                                 numberSections,
                                                                 maximumNumberResults);
        auto masMagneticWithCoil = masMagneticsWithCoil[0].first;

        REQUIRE(masMagneticsWithCoil.size() > 0);
        REQUIRE(WireType::LITZ == OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_type());
        check_loses_no_more_than(masMagneticWithCoil, "Litz 20x0.2 - Grade 1 - Unserved", 1);
    }

    TEST_CASE("Test_WireAdviser_High_Frequency_Few_Turns_High_Current", "[constructive-model][wire-adviser][smoke-test]") {
        settings.reset();
        clear_databases();
        numberTurns = 5;
        currentRms = 50;
        currentEffectiveFrequency = 4613456;
        setup();
        WireAdviser wireAdviser;
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription,
                                                                 section,
                                                                 current,
                                                                 temperature,
                                                                 numberSections,
                                                                 maximumNumberResults);
        auto masMagneticWithCoil = masMagneticsWithCoil[0].first;

        REQUIRE(masMagneticsWithCoil.size() > 0);
        REQUIRE(WireType::LITZ == OpenMagnetics::Coil::resolve_wire(masMagneticWithCoil).get_type());
    }

    // 2D OMFEM (fa0ecdf, omfem_mas) of these four wires, 5 turns at 50 A rms and 4.613 MHz on an ETD 34 (ABT #3612, run dir
    // .mkf-triage-runs/wa3612): 68 W, 292 W, 342 W and 2785 W. The section's estimate must put them in that order.
    TEST_CASE("Test_MagneticFilterSectionLosses_Orders_Wires_As_OMFEM", "[adviser][wire-adviser][magnetic-filter][abt-3612]" "[smoke-test]") {
        settings.reset();
        clear_databases();
        numberTurns = 5;
        currentRms = 50;
        currentEffectiveFrequency = 4613456;
        setup();
        const std::vector<std::pair<std::string, int64_t>> wires = {{"Litz 180x0.02 - Grade 2 - Double Served", 8}, {"Rectangular 4.75x0.80 - Grade 2", 2},
                                                                    {"Rectangular 4.75x2.80 - Grade 1", 1}, {"Litz 225x0.071 - Grade 1 - Double Served", 5}};
        double previousLosses = 0;
        for (const auto& [name, parallels] : wires) {
            auto winding = coilFunctionalDescription;
            winding.set_wire(find_wire_by_name(name));
            winding.set_number_parallels(parallels);
            const double losses = MagneticFilterSectionLosses().evaluate_magnetic(winding, section, 1, current, temperature).second;
            INFO(name << " x" << parallels << ": " << losses << " W/m, after " << previousLosses << " W/m");
            CHECK(losses > previousLosses);
            previousLosses = losses;
        }

        // Two sections share the turns, so each stands in half the field; a polar section has no field path to read.
        auto winding = coilFunctionalDescription;
        winding.set_wire(find_wire_by_name(wires[3].first));
        winding.set_number_parallels(5);
        CHECK(MagneticFilterSectionLosses().evaluate_magnetic(winding, section, 2, current, temperature).second < 0.5 * previousLosses);
        auto polarSection = section;
        polarSection.set_coordinate_system(CoordinateSystem::POLAR);
        CHECK_THROWS_AS(MagneticFilterSectionLosses().evaluate_magnetic(winding, polarSection, 1, current, temperature), InvalidInputException);
    }

    // Among wires within 10 % of the lowest estimated loss the one with the fewest strands goes first (ABT #3612, Alf 2026-12-13).
    // 42 turns at 2 A and 613 kHz: about 2000 wires stay within the current density limit, 14 of them within 10 % of the
    // lowest loss. (At 50 A and 4.6 MHz only 6 wires stay within it, too few to rank.)
    TEST_CASE("Test_WireAdviser_Fewest_Strands_Among_Wires_With_Equal_Losses", "[adviser][wire-adviser][abt-3612]" "[smoke-test]") {
        settings.reset();
        clear_databases();
        numberTurns = 42;
        currentRms = 2;
        currentEffectiveFrequency = 613456;
        setup();
        auto advised = WireAdviser().get_advised_wire(coilFunctionalDescription, section, current, temperature, numberSections, 1000000);
        REQUIRE(advised.size() > 10);
        auto losses = [&](const OpenMagnetics::Winding& winding) { return MagneticFilterSectionLosses().evaluate_magnetic(winding, section, numberSections, current, temperature).second; };
        auto strands = [](const OpenMagnetics::Winding& winding) {
            auto wire = OpenMagnetics::Coil::resolve_wire(winding);
            return winding.get_number_parallels() * (wire.get_type() == WireType::LITZ ? wire.get_number_conductors().value() : 1);
        };
        double lowestLosses = std::numeric_limits<double>::max();
        for (const auto& candidate : advised) {
            lowestLosses = std::min(lowestLosses, losses(candidate.first));
        }
        CHECK(losses(advised[0].first) <= 1.1 * lowestLosses);
        size_t equals = 0;
        for (const auto& candidate : advised) {
            if (losses(candidate.first) <= 1.1 * lowestLosses) {
                ++equals;
                CHECK(strands(advised[0].first) <= strands(candidate.first));
            }
        }
        CHECK(equals > 1);
    }

    TEST_CASE("Test_WireAdviser_High_Frequency_High_Current", "[constructive-model][wire-adviser]") {
        settings.reset();
        clear_databases();
        numberTurns = 10;
        currentRms = 50;
        currentEffectiveFrequency = 1613456;
        setup();
        WireAdviser wireAdviser;
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription,
                                                                 section,
                                                                 current,
                                                                 temperature,
                                                                 numberSections,
                                                                 1000000);
        REQUIRE(masMagneticsWithCoil.size() > 0);
        // The coil adviser refuses any coil whose wire carries more than the effective current density limit, so no wire over
        // it is offered, a rectangular one included (ABT #3612, Alf 2026-12-17). At 50 A and 1.6 MHz that leaves thick-strand
        // litz only: Rectangular 4.75x0.80, the choice before, is over the limit.
        const double maximumEffectiveCurrentDensity = Defaults().maximumEffectiveCurrentDensity;
        for (const auto& [winding, scoring] : masMagneticsWithCoil) {
            auto wire = OpenMagnetics::Coil::resolve_wire(winding);
            const double effectiveCurrentDensity = wire.calculate_effective_current_density(current, temperature) / winding.get_number_parallels();
            INFO(wire.get_name().value_or("unnamed wire") << " x" << winding.get_number_parallels() << ": " << effectiveCurrentDensity << " A/m2");
            CHECK(effectiveCurrentDensity <= maximumEffectiveCurrentDensity);
        }
    }

    TEST_CASE("Test_WireAdviser_Web_0", "[constructive-model][wire-adviser]") {
        settings.reset();
        clear_databases();
        settings.set_painter_simple_litz(false);

        WireAdviser wireAdviser;
        OpenMagnetics::Winding coilFunctionalDescription(json::parse(R"({"connections":null,"isolationSide":"primary","name":"Primary","numberParallels":1,"numberTurns":1,"wire":"Dummy"})"));
        Section section(json::parse(R"({"coordinateSystem":"cartesian","coordinates":[0.010311213441920776,0,0],"dimensions":[0.001395915,0.017288338192419827],"fillingFactor":0.0000064745233637820475,"layersAlignment":null,"layersOrientation":"overlapping","margin":[0,0],"name":"Primary section 0","partialWindings":[{"connections":null,"parallelsProportion":[1],"winding":"Primary"}],"type":"conduction","windingStyle":"windByConsecutiveParallels"})"));
        SignalDescriptor current(json::parse(R"({"waveform":{"ancillaryLabel":null,"data":[-5,5,-5],"numberPeriods":null,"time":[0,0.000005,0.00001]},"processed":{"dutyCycle":0.5,"peakToPeak":10,"offset":0,"label":"triangular","acEffectiveFrequency":110746.40291779551,"effectiveFrequency":110746.40291779551,"peak":5,"rms":2.8874560332150576,"thd":0.12151487440704967},"harmonics":{"amplitudes":[1.1608769501236793e-14,4.05366124583194,1.787369544444173e-15,0.4511310569983995,9.749053004706756e-16,0.16293015292554872,4.036157626725542e-16,0.08352979924600704,3.4998295008010614e-16,0.0508569581336163,3.1489164048780735e-16,0.034320410449418075,3.142469873118059e-16,0.024811988673843106,2.3653352035940994e-16,0.018849001010678823,2.9306524147249266e-16,0.014866633059596499,1.796485796132569e-16,0.012077180559557785,1.6247782523152451e-16,0.010049063750920609,1.5324769149805092e-16,0.008529750975091871,1.0558579733068502e-16,0.007363501410705499,7.513269775674661e-17,0.006450045785294609,5.871414177162291e-17,0.005722473794997712,9.294731722001391e-17,0.005134763398167541,1.194820309200107e-16,0.004654430423785411,8.2422739080512e-17,0.004258029771397032,9.5067306351894e-17,0.0039283108282380024,1.7540347128474968e-16,0.0036523670873925395,9.623794010508822e-17,0.0034204021424253787,1.4083470894369491e-16,0.0032248884817922927,1.4749333016985644e-16,0.0030599828465501895,1.0448590642474364e-16,0.002921112944200383,7.575487373767413e-18,0.002804680975178716,7.419510610361002e-17,0.0027078483284668376,3.924741709073613e-17,0.0026283777262804953,2.2684279102637236e-17,0.0025645167846443107,8.997077625295079e-17,0.0025149120164513483,7.131074184849219e-17,0.0024785457043284276,9.354417496250849e-17,0.0024546904085875065,1.2488589642405877e-16,0.0024428775264784264],"frequencies":[0,100000,200000,300000,400000,500000,600000,700000,800000,900000,1000000,1100000,1200000,1300000,1400000,1500000,1600000,1700000,1800000,1900000,2000000,2100000,2200000,2300000,2400000,2500000,2600000,2700000,2800000,2900000,3000000,3100000,3200000,3300000,3400000,3500000,3600000,3700000,3800000,3900000,4000000,4100000,4200000,4300000,4400000,4500000,4600000,4700000,4800000,4900000,5000000,5100000,5200000,5300000,5400000,5500000,5600000,5700000,5800000,5900000,6000000,6100000,6200000,6300000]}})"));
        auto masMagneticsWithCoil = wireAdviser.get_advised_wire(coilFunctionalDescription,
                                                                 section,
                                                                 current,
                                                                 25,
                                                                 1,
                                                                 1);
        // Repro point: the wire adviser must return at least one wire (indexing [0] below was UB on empty).
        REQUIRE(masMagneticsWithCoil.size() > 0);

        {
            auto outputFilePath = std::filesystem::path{ std::source_location::current().file_name() }.parent_path().append("..").append("output");
            auto outFile = outputFilePath;
            outFile.append("Test_WireAdviser_Web_0.svg");
            std::filesystem::remove(outFile);
            Painter painter(outFile);
            auto wire = OpenMagnetics::Coil::resolve_wire(masMagneticsWithCoil[0].first);
            InsulationWireCoating newCoating;
            newCoating.set_type(InsulationWireCoatingType::INSULATED);
            newCoating.set_number_layers(2);
            newCoating.set_thickness_layers(5.08e-05);
            wire.set_coating(newCoating);

            painter.paint_wire(wire);
            painter.export_svg();
            OpenMagneticsTesting::check_svg(outFile);
        }
    }

    // Repro for the Wire Configuration -> Advise All hang (was TestWireAdviserHangRepro.cpp).
    // Fixture: tests/payloads/wire_adviser_hang.json (captured from the frontend Magnetic
    // Builder before mkf.calculate_advised_coil). Mirrors WebLibMKF libMKF.cpp
    // calculate_advised_coil: wires forced to "Dummy", coil descriptions cleared, then
    // CoilAdviser::get_advised_coil(mas, 1). 60 s watchdog so a true hang doesn't block the
    // suite. The adviser MUST return at least one design within the window.
    TEST_CASE("Test_CoilAdviser_WireAdviser_Hang_Repro",
              "[adviser][coil-adviser][wire-adviser][hang][bug-repro]") {
        clear_databases();

        auto path = std::filesystem::path{std::source_location::current().file_name()}
                        .parent_path()
                        .append("payloads")
                        .append("wire_adviser_hang.json");
        std::ifstream f(path);
        if (!f.is_open()) {
            // The captured frontend payload is not checked into the repo; this is a
            // data-dependent repro, so skip (not fail) where the fixture is absent.
            SKIP("wire_adviser_hang.json fixture not present; skipping captured-payload repro");
        }
        std::stringstream buf;
        buf << f.rdbuf();
        auto raw = buf.str();

        json masJson = json::parse(raw);

        // Mirror libMKF::calculate_advised_coil(...): wires "Dummy", clear coil descriptions.
        auto& functional = masJson["magnetic"]["coil"]["functionalDescription"];
        for (auto& winding : functional) {
            winding["wire"] = "Dummy";
        }
        masJson["magnetic"]["coil"]["sectionsDescription"] = nullptr;
        masJson["magnetic"]["coil"]["layersDescription"]   = nullptr;
        masJson["magnetic"]["coil"]["turnsDescription"]    = nullptr;

        OpenMagnetics::Mas mas(masJson);

        auto& settings = Settings::GetInstance();
        CoilAdviser coilAdviser;

        auto start = std::chrono::steady_clock::now();

        // Watchdog: run on a separate thread, kill the test if it's still grinding after 60 s.
        std::vector<OpenMagnetics::Mas> results;
        auto fut = std::async(std::launch::async, [&]() {
            results = coilAdviser.get_advised_coil(mas, 1);
        });

        auto status = fut.wait_for(std::chrono::seconds(60));
        auto elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(
            std::chrono::steady_clock::now() - start).count();

        std::cout << "[HANG_REPRO] elapsed = " << elapsed << " ms" << std::endl;

        auto log = read_log();
        std::cout << "[HANG_REPRO] MKF log size = " << log.size() << std::endl;
        if (!log.empty()) {
            std::cout << "[HANG_REPRO] MKF log:\n" << log << std::endl;
        }

        if (status != std::future_status::ready) {
            std::cout << "[HANG_REPRO] WATCHDOG TIMEOUT — adviser did not return in 60 s"
                      << std::endl;
            // Detach the future; the std::async destructor would otherwise block on the
            // still-running task. We abort via REQUIRE next, so leaking for abort is fine.
            std::quick_exit(124);  // 124 == GNU timeout sentinel
        }

        fut.get();
        std::cout << "[HANG_REPRO] results.size = " << results.size() << std::endl;
        REQUIRE(results.size() > 0);

        settings.reset();
    }

    TEST_CASE("Test_WireAdviser_Proximity_Factor_Reads_The_Skin_Depth_Of_The_Wire_Material", "[constructive-model][wire-adviser][abt-3476]") {
        // ABT #3476: WireAdviser::filter_by_proximity_factor handed the current's effective frequency to
        // MagneticFilterProximityFactor, whose argument is the conductor's skin depth. Every candidate got the same
        // wrong length scale, so a copper and an aluminium wire of the same size scored alike. The filter scores
        // d / delta * (conductors * parallels * turns)^2, lower is better, normalised over the candidates; here the skin
        // depth is each wire's own, at 100 kHz and 22 C: aluminium's is sqrt(rho_Al / rho_Cu) ~ 1.28 times copper's.
        settings.reset();
        clear_databases();
        numberTurns = 10;
        currentRms = 2;
        currentEffectiveFrequency = 100000;
        setup();

        auto copperWire = find_wire_by_name("Round 0.5 - Grade 1");
        auto thinCopperWire = find_wire_by_name("Round 0.4 - Grade 1");
        auto aluminiumWire = copperWire;
        aluminiumWire.set_name("Round 0.5 - Grade 1, aluminium");
        aluminiumWire.set_material(std::string("aluminium"));

        std::vector<std::pair<OpenMagnetics::Winding, double>> coils;
        for (auto wire : {copperWire, aluminiumWire, thinCopperWire}) {
            auto winding = coilFunctionalDescription;
            winding.set_wire(wire);
            coils.push_back({winding, 0});
        }

        WireAdviser wireAdviser;
        auto scored = wireAdviser.filter_by_proximity_factor(&coils, current, temperature);
        REQUIRE(scored.size() == 3);
        std::map<std::string, double> scoreByWire;
        for (auto& [winding, score] : scored) {
            scoreByWire[OpenMagnetics::Coil::resolve_wire(winding).get_name().value()] = score;
        }
        REQUIRE(scoreByWire.size() == 3);

        double copperSkinDepth = WindingSkinEffectLosses::calculate_skin_depth("copper", currentEffectiveFrequency, temperature);
        double aluminiumSkinDepth = WindingSkinEffectLosses::calculate_skin_depth("aluminium", currentEffectiveFrequency, temperature);
        REQUIRE(aluminiumSkinDepth > 1.2 * copperSkinDepth);
        double copperFactor = copperWire.get_minimum_conducting_dimension() / copperSkinDepth;
        double aluminiumFactor = aluminiumWire.get_minimum_conducting_dimension() / aluminiumSkinDepth;
        double thinCopperFactor = thinCopperWire.get_minimum_conducting_dimension() / copperSkinDepth;
        // The aluminium wire is the least susceptible of the three (0.5 / 1.28 < 0.4), the 0.5 mm copper one the most.
        REQUIRE(aluminiumFactor < thinCopperFactor);
        REQUIRE(thinCopperFactor < copperFactor);

        CHECK_THAT(scoreByWire.at("Round 0.5 - Grade 1, aluminium"), Catch::Matchers::WithinAbs(1, 1e-9));
        CHECK_THAT(scoreByWire.at("Round 0.5 - Grade 1"), Catch::Matchers::WithinAbs(0, 1e-9));
        CHECK_THAT(scoreByWire.at("Round 0.4 - Grade 1"),
                   Catch::Matchers::WithinAbs(1 - (thinCopperFactor - aluminiumFactor) / (copperFactor - aluminiumFactor), 1e-9));
        settings.reset();
    }

}  // namespace
