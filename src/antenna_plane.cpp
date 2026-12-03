// SPDX-License-Identifier: GPL-2.0-or-later
#include "jewel/antenna_plane.hpp"
#include "jewel/kinematics.hpp"
#include "jewel/shower_state.hpp"
#include <algorithm>
#include <cmath>
#include <stdexcept>

namespace jewel {
namespace {
constexpr double reference_temperature=.4;
constexpr double two_pi=2*3.141592653589793;

// Midpoint quadrature on the chord from the original prong birth to the
// successor vertex. The scalar qhat profile is phenomenological.
double formation_exposure(const Medium& medium,SpaceTime begin,SpaceTime end,double qhat_ref){
 const double length=std::hypot(end.x-begin.x,end.y-begin.y,end.z-begin.z);
 if(end.t<=begin.t||length==0||qhat_ref==0)return 0;
 const int steps=static_cast<int>(std::clamp(std::ceil((end.t-begin.t)/.05),1.,512.));
 double temperature_cubed=0;
 for(int i=0;i<steps;++i){
  const double f=(i+.5)/steps;
  const double temperature=medium.sample({begin.x+f*(end.x-begin.x),begin.y+f*(end.y-begin.y),
    begin.z+f*(end.z-begin.z),begin.t+f*(end.t-begin.t)}).temperature/reference_temperature;
  temperature_cubed+=temperature*temperature*temperature;
 }
 const double exposure=qhat_ref*(length/steps)*temperature_cubed;
 if(!std::isfinite(exposure))throw std::domain_error("nonfinite antenna formation exposure");
 return exposure;
}

// Invert the monotone CDF in the reference-plane frame using a single draw.
double biased_azimuth(double raw,double axis,double v2){
 if(v2==0)return raw;
 double low=0,high=two_pi;
 for(int i=0;i<48;++i){
  const double angle=(low+high)/2;
  if(angle+v2*std::sin(2*angle)<raw)low=angle;else high=angle;
 }
 return std::remainder(axis+(low+high)/2,two_pi);
}
}

std::optional<AntennaPlaneSample> sample_antenna_plane(
 const ShowerState& state,ParticleId id,const Medium& medium,AntennaPlaneConfig config,
 Momentum lab,double theta,double az,double kt_squared,double raw_phi){
 const auto& parent=state.at(id);
 if(!parent.antenna_prong||kt_squared<=0)return {};
 const auto& prong=state.at(parent.antenna_prong);
 const auto& dipole=state.at(prong.parent);
 if(dipole.daughters[0]!=prong.particle.id&&dipole.daughters[1]!=prong.particle.id)return {};
 const ParticleId other=dipole.daughters[dipole.daughters[0]==prong.particle.id?1:0];
 if(!other)return {};
 const auto& sister=state.at(other);
 if(prong.particle.status<=0||sister.particle.status<=0)return {};
 auto axis=sister.particle.momentum;
 rotate_boost(axis,nullptr,0,-az,{0,0,0});
 rotate_boost(axis,nullptr,-theta,0,{0,0,0});
 if(std::hypot(axis.px,axis.py)<1e-12*axis.energy)return {};

 AntennaPlaneSample sample;
 sample.dipole=dipole.particle.id;
 sample.prong=prong.particle.id;
 sample.harder=prong.particle.momentum.energy>=sister.particle.momentum.energy;
 sample.k_perp=std::sqrt(kt_squared);
 sample.axis=azimuth(axis);
 sample.time=parent.decay_time;
 auto inspect=[&](const ShowerParticle& p){
  if(p.antenna_interaction==AntennaInteraction::none||p.particle.status<=0||
     p.particle.production.t<prong.particle.production.t||p.particle.production.t>=sample.time)return;
  if(state.at(p.antenna_prong).parent!=sample.dipole)return;
  if(p.antenna_interaction==AntennaInteraction::resolved||sample.history==AntennaInteraction::none)
   sample.history=p.antenna_interaction;
 };
 for(const auto& p:state.particles())inspect(p);
 for(const auto& [key,p]:state.archived())inspect(p);

 auto end=parent.particle.production;
 const double dt=(sample.time-end.t)/std::max(lab.energy,momentum_magnitude(lab));
 end={end.x+dt*lab.px,end.y+dt*lab.py,end.z+dt*lab.pz,sample.time};
 sample.exposure=formation_exposure(medium,prong.particle.production,end,config.qhat_ref);
 if(sample.history==AntennaInteraction::none&&sample.exposure>0)
  sample.v2=config.positive_control?config.v2:config.v2*(1/(1+kt_squared/sample.exposure));
 sample.phi=biased_azimuth(raw_phi,sample.axis,sample.v2);
 return sample;
}
}
