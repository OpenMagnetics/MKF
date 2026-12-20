#pragma once
// The pieces of Dowell's skin factor M' and proximity function D' (WindingSkinEffectLossesDowellModel::calculate_skin_factor,
// WindingProximityEffectLossesDowellModel::calculate_proximity_function), for a caller that weighs many frequencies of one
// wire (the winding-loss harmonic selection, get_winding_loss_harmonic_frequencies): the material and the conductor heights
// resolved once, then each frequency's skin depth and the two factors. Each is the same computation those functions make.
#include "constructive_models/Wire.h"

namespace OpenMagnetics::dowell_kernels {
// WindingSkinEffectLosses::calculate_skin_depth for a material already resolved.
double skin_depth_of_material(const WireMaterial& wireMaterial, double frequency, double temperature);
// The conductor height Dowell's M' reads (round and litz strands as the square of the same area), and M' for a skin depth.
double skin_factor_conductor_height(const Wire& wire);
double skin_factor_of_conductor(double conductorHeight, double skinDepth);
// Dowell's conductor height h of the wire for D', and D' for a skin depth (throws on NaN, as calculate_proximity_function).
double proximity_function_conductor_height(const Wire& wire);
double proximity_function_of_conductor(double conductorHeight, double skinDepth);
}  // namespace OpenMagnetics::dowell_kernels
