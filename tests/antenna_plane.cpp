// SPDX-License-Identifier: GPL-2.0-or-later
#include "jewel/antenna_plane.hpp"
#include "jewel/shower_state.hpp"
#include <cmath>
#include <stdexcept>

using namespace jewel;
namespace {
class UniformMedium : public Medium {
 double temperature_;
public:
 explicit UniformMedium(double temperature):temperature_(temperature){}
 MediumSample sample(SpaceTime) const override {return {temperature_,0,0,0};}
};
void check(bool condition,const char* message){
 if(!condition)throw std::runtime_error(message);
}
}

int main(){
 ShowerState state;
 ShowerParticle original,harder,softer;
 original.particle.status=11;
 const auto dipole=state.append(original);
 harder.parent=softer.parent=dipole;
 harder.particle.status=softer.particle.status=1;
 harder.particle.momentum={0,0,20,20};
 softer.particle.momentum={3,0,8,9};
 harder.particle.production=softer.particle.production={0,0,0,1};
 harder.decay_time=3;
 const auto first=state.append(harder),second=state.append(softer);
 state.connect(dipole,first,second);
 state.at(first).antenna_prong=first;
 state.at(second).antenna_prong=second;
 UniformMedium hot(.4),vacuum(0.);
 AntennaPlaneConfig config;
 config.v2=.4;
 config.qhat_ref=2.;
 auto sample=[&](const Medium& medium,double raw,double kt2){
  return sample_antenna_plane(state,first,medium,config,harder.particle.momentum,0,0,kt2,raw).value();
 };
 auto plane=sample(hot,1.,4.);
 check(std::abs(plane.exposure-4.)<1e-12&&std::abs(plane.v2-.2)<1e-12,"formation exposure and kT dilution");
 check(sample(vacuum,1.,4.).phi==1.,"vacuum keeps the uniform draw");
 config.positive_control=true;
 constexpr int draws=2048;
 double harmonic=0;
 for(int i=0;i<draws;++i){
  auto p=sample(hot,(i+.5)*6.283185307179586/draws,4.);
  harmonic+=std::cos(2*(p.phi-p.axis));
 }
 check(std::abs(harmonic/draws-.4)<1e-6,"positive control recovers the input harmonic");
 const auto unrotated=sample(hot,1.,4.);
 state.at(second).particle.momentum={0,3,8,9};
 const auto rotated=sample(hot,1.,4.);
 check(std::abs(rotated.axis-unrotated.axis-1.5707963267948966)<1e-12,"sister defines the plane");
 check(std::abs((rotated.phi-rotated.axis)-(unrotated.phi-unrotated.axis))<1e-12,"rotation preserves the relative angle");

 ShowerParticle outgoing=softer;
 outgoing.parent=second;
 outgoing.particle.production.t=2.;
 outgoing.antenna_prong=second;
 outgoing.antenna_interaction=AntennaInteraction::resolved;
 const auto interaction=state.append(outgoing);
 const auto resolved=sample(hot,1.,4.);
 check(resolved.v2==0&&resolved.history==AntennaInteraction::resolved,"sister resolution disables modulation");
 state.at(interaction).particle.production.t=4.;
 check(sample(hot,1.,4.).v2==.4,"later interaction cannot disable modulation");
 state.at(interaction).particle.production.t=2.;
 state.at(interaction).particle.status=-1;
 check(sample(hot,1.,4.).v2==.4,"invalidated collision is excluded");
 state.at(interaction).particle.status=1;
 state.at(interaction).antenna_interaction=AntennaInteraction::unclassified;
 check(sample(hot,1.,4.).v2==0,"unclassified color exchange cannot retain the antenna");
}
