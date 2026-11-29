#include "fof/solver.hpp"

#include <Eigen/Geometry>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

namespace {

void require(bool condition, const std::string& message) {
  if (!condition) throw std::runtime_error(message);
}

struct Fixture {
  fof::ObservationSet observations;
  fof::Vec3 t = fof::Vec3(-0.8, 0.4, 0.2).normalized();
  fof::Vec3 R = fof::Vec3(0.0007, -0.0012, 0.0015);
  std::vector<double> mu;
};

Fixture general_scene() {
  Fixture fixture;
  constexpr std::size_t points = 96;
  for (std::size_t i = 0; i < points; ++i) {
    const double z = 1.0 - 2.0 * (static_cast<double>(i) + 0.5) / static_cast<double>(points);
    const double azimuth = static_cast<double>(i) * 2.39996322972865332;
    const double radius = std::sqrt(1.0 - z * z);
    const fof::Vec3 d(radius * std::cos(azimuth), radius * std::sin(azimuth), z);
    const double mu = 1.0 / (10.0 + 0.3 * static_cast<double>(i % 11));
    fixture.mu.push_back(mu);
    fixture.observations.push_back({static_cast<std::uint64_t>(i + 1), d,
                                   fof::predict_flow(d, mu, fixture.t, fixture.R)});
  }
  return fixture;
}

void test_model_and_joint_estimation() {
  const fof::Vec3 expected(0.0, -5.0, 0.0);
  require((fof::predict_flow(fof::Vec3::UnitX(), 2.0, fof::Vec3::UnitY(),
                            3.0 * fof::Vec3::UnitZ()) - expected).norm() == 0.0,
          "Analytic spherical-flow sign check failed.");
  const Fixture fixture = general_scene();
  for (const auto& observation : fixture.observations) {
    require(std::abs(observation.d.dot(observation.p)) < 1e-14,
            "Generated flow must be tangent.");
  }
  const auto estimate = fof::solve(fixture.observations);
  require(estimate.status == "Converged", "General noiseless scene: " + estimate.status + ": " + estimate.message);
  require(estimate.orientation_status == "Resolved", "Global sign should be physically resolved.");
  require((estimate.t - fixture.t).norm() < 1e-7, "Directed translation should recover its negative initial canonical sign.");
  require((estimate.R - fixture.R).norm() < 1e-8, "Mixed-motion rotation estimate is inaccurate.");
  require(estimate.mu.size() == fixture.mu.size(), "Nearness output count mismatch.");
  double near_error = 0.0;
  for (std::size_t i = 0; i < fixture.mu.size(); ++i) {
    const double relative = (estimate.mu[i] - fixture.mu[i]) / fixture.mu[i];
    near_error += relative * relative;
  }
  require(std::sqrt(near_error / static_cast<double>(fixture.mu.size())) < 1e-6,
          "Noiseless nearness estimates are inaccurate.");
  require(estimate.diagnostics.stationarity <= 1e-8, "Stationarity gate was bypassed.");
  require(estimate.trace.size() == estimate.iterations + 1, "Full trace should include initialization and completed rounds.");
  require(estimate.iterations >= 3, "Convergence must require consecutive stable iterations.");
  std::cout << "joint noiseless: " << estimate.iterations << " iterations, relative RMS "
            << std::sqrt(estimate.diagnostics.fit_mse_work) << '\n';
}

void test_working_scale_and_trace() {
  const Fixture fixture = general_scene();
  const auto reference = fof::solve(fixture.observations);
  for (const double factor : {1e-200, 1e200}) {
    auto observations = fixture.observations;
    for (auto& observation : observations) observation.p *= factor;
    fof::SolverOptions options;
    options.record_trace = false;
    const auto estimate = fof::solve(observations, options);
    require(estimate.success(), "Representable tiny/large flows must not become zero/nonfinite: " + estimate.status);
    require((estimate.t - reference.t).norm() < 1e-7, "Global input scaling changed the translation estimate.");
    require((estimate.R / factor - reference.R).norm() < 1e-8, "Rotation unscaling is inconsistent.");
    require(estimate.diagnostics.flow_scale > 0.0 && std::isfinite(estimate.diagnostics.flow_scale),
            "Stable RMS normalization failed.");
    require(estimate.trace.size() == 1 && estimate.trace.front().iteration == estimate.iterations,
            "Compact trace must retain only the last completed round.");
    require(!estimate.diagnostics.fit_mse_raw.has_value() && estimate.diagnostics.fit_mse_status == "NumericRange",
            "Unrepresentable raw MSE must not silently become zero or infinity.");
  }
}

void test_rotation_only_and_zero_flow() {
  auto observations = general_scene().observations;
  const fof::Vec3 true_R(0.2, -0.3, 0.7);
  for (auto& observation : observations) observation.p = -true_R.cross(observation.d);
  fof::SolverOptions options;
  options.model = "rotation-only";
  const auto result = fof::solve(observations, options);
  require(result.status == "RotationOnlySolved" && result.rotation_available,
          "Rotation-only linear solution failed.");
  require((result.R - true_R).norm() < 1e-12, "Rotation-only exact estimate is inaccurate.");
  require(!result.t_available && result.mu.empty() && result.orientation_status == "NotApplicable",
          "Rotation-only mode must not report reconstructed translation/depth.");
  for (auto& observation : observations) observation.p.setZero();
  const auto zero_rotation = fof::solve(observations, options);
  require(zero_rotation.status == "RotationOnlySolved" && zero_rotation.R.norm() == 0.0,
          "Known pure rotation permits a zero angular velocity solution.");
  require(fof::solve(observations).status == "ZeroFlow", "Zero flow must not identify joint translation.");
}

void test_failures_and_candidate_retention() {
  const auto fixture = general_scene();
  fof::SolverOptions options;
  options.init = "printed-dyad";
  require(fof::solve(fixture.observations, options).status == "InitAmbiguous",
          "Printed dyad must explicitly expose its multiple minimum eigenspace.");
  options = {};
  options.max_iterations = 1;
  const auto limit = fof::solve(fixture.observations, options);
  require(limit.status == "IterationLimit" && !limit.success() && limit.iterations == 1,
          "Iteration-limit failure must not be reported as convergence.");
  require(limit.t_available && limit.rotation_available && !limit.mu_work.empty(),
          "Iteration-limit failure should retain its last complete candidate.");

  auto bad = fixture.observations;
  bad[1].id = bad[0].id;
  require(fof::solve(bad).status == "InvalidInput", "Duplicate observation IDs must fail.");
  bad = fixture.observations;
  bad[0].p += bad[0].d;
  require(fof::solve(bad).status == "InvalidInput", "Radial flow must not be silently repaired.");
  bad = fixture.observations;
  for (auto& observation : bad) {
    observation.d = fof::Vec3::UnitZ();
    observation.p = fof::Vec3::UnitX();
  }
  require(fof::solve(bad).status == "DegenerateGeometry", "Coincident directions must expose singular H.");

  fof::ObservationSet poles;
  const fof::Vec3 directions[] = {fof::Vec3::UnitX(), -fof::Vec3::UnitX(),
                                 fof::Vec3::UnitY(), -fof::Vec3::UnitY(),
                                 fof::Vec3::UnitZ(), -fof::Vec3::UnitZ()};
  for (std::size_t i = 0; i < 6; ++i) {
    poles.push_back({static_cast<std::uint64_t>(i), directions[i],
                     fof::predict_flow(directions[i], 0.1, fof::Vec3::UnitX(), fof::Vec3::Zero())});
  }
  const auto pole = fof::solve(poles);
  require(pole.status == "NearnessUnobservable" && pole.diagnostics.bad_point_id.has_value(),
          "An exact translation-pole point must not acquire an epsilon-regularized distance.");
}

} // namespace

int main() {
  try {
    test_model_and_joint_estimation();
    test_working_scale_and_trace();
    test_rotation_only_and_zero_flow();
    test_failures_and_candidate_retention();
    std::cout << "solver tests passed\n";
    return 0;
  } catch (const std::exception& error) {
    std::cerr << "solver test failure: " << error.what() << '\n';
    return 1;
  }
}
