// SPDX-License-Identifier: GPL-2.0-or-later
#pragma once
#include "jewel/core.hpp"
#include <optional>

namespace jewel {
struct AntennaPlaneConfig {
 double v2{};
 double qhat_ref{1.}; // GeV^2/fm at T = 0.4 GeV, per lab-frame flight length.
 bool positive_control{}, trace{};
 bool tracks_lineage() const {return v2!=0 || trace;}
};
enum class AntennaInteraction { none, resolved, unclassified };
struct AntennaPlaneSample {
 ParticleId dipole{}, prong{};
 double exposure{}, k_perp{}, v2{}, axis{}, phi{}, time{};
 AntennaInteraction history{};
 bool harder{};
};
class ShowerState;

// Compute the QGP response in the parent-aligned frame without taking RNG draws.
// The raw azimuth is the draw the stock splitting would have used.
std::optional<AntennaPlaneSample> sample_antenna_plane(
 const ShowerState&,ParticleId,const Medium&,AntennaPlaneConfig,
 Momentum lab_momentum,double theta,double azimuth,double kt_squared,double raw_phi);
}
