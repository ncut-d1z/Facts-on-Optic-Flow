#include "fof/experiments.hpp"
#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <random>
#include <stdexcept>

namespace fof {
namespace {
std::uint64_t mix(std::uint64_t x) {
  x += UINT64_C(0x9E3779B97F4A7C15);
  x = (x ^ (x >> 30)) * UINT64_C(0xBF58476D1CE4E5B9);
  x = (x ^ (x >> 27)) * UINT64_C(0x94D049BB133111EB);
  return x ^ (x >> 31);
}
std::pair<Vec3,Vec3> tangent_basis(const Vec3& d) {
  Eigen::Index axis = 0;
  d.cwiseAbs().minCoeff(&axis);
  Vec3 e = Vec3::Zero();
  e[axis] = 1.0;
  Vec3 b1 = e - d[axis] * d;
  b1 /= b1.stableNorm();
  return {b1,d.cross(b1)};
}
long double norm2_ld(const Vec3& x) {
  long double result = 0;
  for (int k=0;k<3;++k) result += static_cast<long double>(x[k])*x[k];
  return result;
}
}

double uniform_open_from_bits(std::uint64_t bits) {
  return std::ldexp(static_cast<double>(bits >> 12) + 0.5, -52);
}

std::uint64_t derive_seed(std::uint64_t master, std::uint64_t group,
                          std::uint64_t scan, std::uint64_t trial,
                          std::uint64_t stream) {
  for (auto value : {group,scan,trial,stream}) master = mix(master ^ value);
  return master;
}

Sample generate_sample(const SceneConfig& config, std::uint64_t scene_seed,
                       std::uint64_t noise_seed) {
  if (!config.translation.allFinite() || !config.rotation.allFinite() ||
      !config.view_center.allFinite() || config.view_center.stableNorm()==0 ||
      config.points==0 || !std::isfinite(config.rho_min) ||
      !std::isfinite(config.rho_max) || !(config.rho_min>0) ||
      config.rho_max<config.rho_min || !std::isfinite(config.fov_deg) ||
      !(config.fov_deg>0 && config.fov_deg<=360) ||
      !std::isfinite(config.noise_relative) || config.noise_relative<0)
    throw std::invalid_argument("invalid synthetic scene parameters");
  Sample sample;
  sample.config=config;
  sample.config.view_center /= sample.config.view_center.stableNorm();
  sample.scene_seed=scene_seed;
  sample.noise_seed=noise_seed;
  sample.noise_relative_requested=config.noise_relative;
  sample.truth.translation=config.translation;
  sample.truth.rotation=config.rotation;
  sample.observations.reserve(config.points);
  sample.truth.features.reserve(config.points);
  std::mt19937_64 scene_rng(scene_seed), noise_rng(noise_seed);
  const auto center_basis=tangent_basis(sample.config.view_center);
  const double sin_quarter=std::sin(config.fov_deg*pi/720);
  if(sin_quarter==0) throw std::invalid_argument("field of view is too small to represent");
  const double speed=config.translation.stableNorm();
  if (!std::isfinite(speed)) throw std::invalid_argument("translation speed out of numeric range");
  long double flow_energy=0,noise_energy=0;
  for (std::size_t i=0;i<config.points;++i) {
    const double u=uniform_open_from_bits(scene_rng());
    const double v=uniform_open_from_bits(scene_rng());
    const double depth_u=uniform_open_from_bits(scene_rng());
    const double z=1-2*u*sin_quarter*sin_quarter, azimuth=2*pi*v;
    const double transverse=2*std::sqrt(u)*sin_quarter*
      std::sqrt(std::max(0.0,1-u*sin_quarter*sin_quarter));
    Vec3 d=z*sample.config.view_center+transverse*
      (std::cos(azimuth)*center_basis.first+std::sin(azimuth)*center_basis.second);
    d /= d.stableNorm();
    const double rho=config.rho_min==config.rho_max?config.rho_min:
      (1-depth_u)*config.rho_min+depth_u*config.rho_max;
    const double mu=speed/rho;
    // Direct velocity form also handles zero translation without inventing t.
    const Vec3 p=-(config.translation-d.dot(config.translation)*d)/rho-
      config.rotation.cross(d);
    const auto basis=tangent_basis(d);
    const double u1=uniform_open_from_bits(noise_rng());
    const double u2=uniform_open_from_bits(noise_rng());
    const double radius=std::sqrt(-2*std::log(u1));
    const double z1=radius*std::cos(2*pi*u2),z2=radius*std::sin(2*pi*u2);
    const double noise_scale=(config.noise_relative/std::sqrt(2.0))*p.stableNorm();
    const Vec3 noise=noise_scale*(z1*basis.first+z2*basis.second);
    const Vec3 measured=p+noise;
    if (!std::isfinite(mu) || !p.allFinite() || !measured.allFinite())
      throw std::invalid_argument("synthetic optical flow outside numeric range");
    sample.observations.push_back({static_cast<std::uint64_t>(i),d,measured});
    // rho=0 is an internal absent-distance sentinel for pure rotation; writers
    // emit a blank and NotApplicable, never a fabricated zero physical distance.
    sample.truth.features.push_back({static_cast<std::uint64_t>(i),speed>0?rho:0.0,mu,p});
    flow_energy+=norm2_ld(p);
    noise_energy+=norm2_ld(noise);
  }
  if (flow_energy>0) sample.noise_relative_realized=
      static_cast<double>(std::sqrt(noise_energy/flow_energy));
  return sample;
}
} // namespace fof
