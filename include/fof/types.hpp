#pragma once
#include <Eigen/Core>
#include <array>
#include <cstddef>
#include <cstdint>
#include <filesystem>
#include <limits>
#include <map>
#include <optional>
#include <string>
#include <vector>

namespace fof {
using Vec3 = Eigen::Vector3d;
using Mat3 = Eigen::Matrix3d;
inline constexpr const char* schema_version = "1";
inline constexpr const char* algorithm_version = "paper-fixed-point-v1";
inline constexpr const char* noise_version = "relative-tangent-gaussian-v1";
inline constexpr const char* random_version = "mt19937-64-midpoint52-boxmuller-v1";
inline constexpr double pi = 3.141592653589793238462643383279502884;

struct Observation {
  std::uint64_t id = 0;
  Vec3 d = Vec3::UnitZ();
  Vec3 p = Vec3::Zero();
};
using ObservationSet = std::vector<Observation>;

struct SolverOptions {
  std::string model = "joint";
  std::string init = "second-moment";
  std::size_t max_iterations = 2000;
  std::size_t stable_iterations = 3;
  double objective_tolerance = 1e-10;
  double step_tolerance = 1e-10;
  double stationarity_tolerance = 1e-8;
  double geometry_rcond_min = 1e-12;
  double init_gap_min = 1e-12;
  double near_pole_min = 1e-12;
  double unit_tolerance = 1e-10;
  double tangent_tolerance = 1e-10;
  bool record_trace = true;
};

struct IterationRecord {
  std::size_t iteration = 0;
  double objective_work = 0.0;
  double e_E = 0.0;
  double e_t = 0.0;
  double e_R = 0.0;
  double e_mu = 0.0;
  double e_g = 0.0;
};

struct SolverDiagnostics {
  double flow_scale = 0.0;
  std::optional<double> fit_mse_raw;
  double fit_mse_work = 0.0;
  std::string fit_mse_status = "NotAvailable";
  double stationarity = 0.0;
  double geometry_rcond = 0.0;
  double init_gap = 0.0;
  double min_nearness_denominator = 0.0;
  std::array<double,3> h_eigenvalues{};
  std::array<double,3> m_eigenvalues{};
  std::size_t corrected_d_count = 0;
  std::size_t corrected_p_count = 0;
  double max_d_correction = 0.0;
  double max_p_correction = 0.0;
  std::optional<std::uint64_t> bad_point_id;
  SolverOptions effective_options;
};

struct Estimate {
  std::string status = "NotRun";
  std::string message;
  std::string orientation_status = "NotAvailable";
  Vec3 t = Vec3::Zero();
  Vec3 R = Vec3::Zero();
  Vec3 R_work = Vec3::Zero();
  bool t_available = false;
  bool rotation_available = false;
  std::vector<double> mu;
  std::vector<double> mu_work;
  std::vector<std::string> mu_status;
  std::size_t iterations = 0;
  double positive_mu_fraction = 0.0;
  SolverDiagnostics diagnostics;
  std::vector<IterationRecord> trace;
  bool success() const {
    return status == "Converged" || status == "RotationOnlySolved";
  }
};

struct SceneConfig {
  Vec3 translation = Vec3(1.0,0.0,0.0);
  Vec3 rotation = Vec3::Zero();
  std::size_t points = 100;
  double rho_min = 10.0;
  double rho_max = 11.0;
  double fov_deg = 360.0;
  Vec3 view_center = Vec3::UnitZ();
  double noise_relative = 0.05;
};

struct TruthFeature {
  std::uint64_t id = 0;
  double rho = 0.0;
  double mu = 0.0;
  Vec3 p = Vec3::Zero();
};
struct SceneTruth {
  Vec3 translation = Vec3::Zero();
  Vec3 rotation = Vec3::Zero();
  std::vector<TruthFeature> features;
};
struct Sample {
  ObservationSet observations;
  SceneTruth truth;
  SceneConfig config;
  std::uint64_t scene_seed = 0;
  std::uint64_t noise_seed = 0;
  double noise_relative_requested = 0.0;
  std::optional<double> noise_relative_realized;
};
struct Metric {
  std::string name;
  std::optional<double> value;
  std::string unit;
  std::string status = "NotAvailable";
};
using Metrics = std::map<std::string,Metric>;

struct ExperimentOptions {
  std::vector<int> figures{1,2,3,4,5,6,7,8};
  std::string preset = "paper-v1";
  std::size_t trials = 200;
  std::uint64_t seed = 19870601;
  std::filesystem::path output_dir;
  std::string failure_policy = "record";
};
struct RunSummary {
  std::string status;
  std::size_t n_attempted = 0;
  std::size_t n_success = 0;
  std::size_t n_failed = 0;
  int exit_code = 0;
};
} // namespace fof
