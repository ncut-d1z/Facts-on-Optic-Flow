#include "fof/solver.hpp"

#include <Eigen/Eigenvalues>
#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <limits>
#include <unordered_set>
#include <utility>

namespace fof {
namespace {

constexpr double precision_floor = 64.0 * std::numeric_limits<double>::epsilon();

// LAPACK-style scaled sum of squares: finite small flows must not become ZeroFlow
// merely because their squares underflow.
class SumSquares {
 public:
  void add(double value) {
    const double a = std::abs(value);
    if (a == 0.0) return;
    if (!std::isfinite(a)) {
      finite_ = false;
      return;
    }
    if (scale_ < a) {
      const double ratio = scale_ / a;
      sum_ = 1.0 + sum_ * ratio * ratio;
      scale_ = a;
    } else {
      const double ratio = a / scale_;
      sum_ += ratio * ratio;
    }
  }
  void add(const Vec3& value) {
    for (int j = 0; j < 3; ++j) add(value[j]);
  }
  double rms(std::size_t count) const {
    if (!finite_ || count == 0) return std::numeric_limits<double>::infinity();
    if (scale_ == 0.0) return 0.0;
    return scale_ * std::sqrt(sum_ / static_cast<double>(count));
  }
 private:
  double scale_ = 0.0;
  double sum_ = 1.0;
  bool finite_ = true;
};

double rms(const std::vector<double>& values) {
  SumSquares accumulator;
  for (const double value : values) accumulator.add(value);
  return accumulator.rms(values.size());
}

double frobenius_norm(const Mat3& matrix) {
  SumSquares accumulator;
  for (int row = 0; row < 3; ++row) {
    for (int column = 0; column < 3; ++column) accumulator.add(matrix(row, column));
  }
  return accumulator.rms(1);
}

double difference_rms(const std::vector<double>& a, const std::vector<double>& b) {
  SumSquares accumulator;
  for (std::size_t i = 0; i < a.size(); ++i) accumulator.add(a[i] - b[i]);
  return accumulator.rms(a.size());
}

void set_failure(Estimate& result, const std::string& status, const std::string& message) {
  result.status = status;
  result.message = message;
}

bool valid_positive(double value) { return std::isfinite(value) && value > 0.0; }

bool prepare_options(const SolverOptions& requested, Estimate& result) {
  auto effective = requested;
  if ((effective.model != "joint" && effective.model != "rotation-only") ||
      (effective.init != "second-moment" && effective.init != "printed-dyad") ||
      effective.max_iterations == 0 || effective.stable_iterations == 0) {
    set_failure(result, "InvalidOptions", "Invalid model, initialization, or iteration count.");
    return false;
  }
  const double* thresholds[] = {
      &requested.objective_tolerance, &requested.step_tolerance,
      &requested.stationarity_tolerance, &requested.geometry_rcond_min,
      &requested.init_gap_min, &requested.near_pole_min,
      &requested.unit_tolerance, &requested.tangent_tolerance};
  for (const double* threshold : thresholds) {
    if (!valid_positive(*threshold)) {
      set_failure(result, "InvalidOptions", "Numerical tolerances must be finite and positive.");
      return false;
    }
  }
  if (requested.geometry_rcond_min >= 1.0 || requested.init_gap_min >= 1.0 ||
      requested.near_pole_min >= 1.0 || requested.unit_tolerance >= 1.0 ||
      requested.tangent_tolerance >= 1.0) {
    set_failure(result, "InvalidOptions", "Dimensionless geometry and input tolerances must be below one.");
    return false;
  }
  double* effective_thresholds[] = {
      &effective.objective_tolerance, &effective.step_tolerance,
      &effective.stationarity_tolerance, &effective.geometry_rcond_min,
      &effective.init_gap_min, &effective.near_pole_min,
      &effective.unit_tolerance, &effective.tangent_tolerance};
  for (double* threshold : effective_thresholds) *threshold = std::max(*threshold, precision_floor);
  result.diagnostics.effective_options = effective;
  return true;
}

bool prepare_observations(const ObservationSet& input, ObservationSet& work,
                          Estimate& result, bool& zero_flow) {
  const auto& options = result.diagnostics.effective_options;
  const std::size_t minimum = options.model == "joint" ? 5 : 2;
  if (input.size() < minimum) {
    set_failure(result, "InvalidInput", "Too few observations for the selected model.");
    return false;
  }
  std::unordered_set<std::uint64_t> ids;
  ids.reserve(input.size());
  work.reserve(input.size());
  zero_flow = true;
  SumSquares flow_sum;
  for (const auto& observation : input) {
    if (!ids.insert(observation.id).second || !observation.d.allFinite() ||
        !observation.p.allFinite()) {
      result.diagnostics.bad_point_id = observation.id;
      set_failure(result, "InvalidInput", "Observation IDs must be unique and components finite.");
      return false;
    }
    const double d_norm = observation.d.stableNorm();
    if (!std::isfinite(d_norm) || d_norm == 0.0 ||
        std::abs(d_norm - 1.0) > options.unit_tolerance) {
      result.diagnostics.bad_point_id = observation.id;
      set_failure(result, "InvalidInput", "Viewing direction is not a unit vector within tolerance.");
      return false;
    }
    Observation corrected = observation;
    corrected.d /= d_norm;
    const double d_correction = (corrected.d - observation.d).stableNorm();
    if (d_correction > 0.0) ++result.diagnostics.corrected_d_count;
    result.diagnostics.max_d_correction = std::max(result.diagnostics.max_d_correction, d_correction);

    const double max_p = observation.p.cwiseAbs().maxCoeff();
    if (max_p != 0.0) {
      zero_flow = false;
      const Vec3 scaled_p = observation.p / max_p;
      const double radial = corrected.d.dot(scaled_p);
      const double relative_radial = std::abs(radial) / scaled_p.stableNorm();
      if (relative_radial > options.tangent_tolerance) {
        result.diagnostics.bad_point_id = observation.id;
        set_failure(result, "InvalidInput", "Measured flow has an excessive radial component.");
        return false;
      }
      corrected.p = max_p * (scaled_p - radial * corrected.d);
      if (!corrected.p.allFinite()) {
        result.diagnostics.bad_point_id = observation.id;
        set_failure(result, "NumericRange", "Input projection is outside the representable range.");
        return false;
      }
      const double p_correction = ((corrected.p / max_p) - scaled_p).stableNorm() /
                                  scaled_p.stableNorm();
      if (p_correction > 0.0) ++result.diagnostics.corrected_p_count;
      // The flow correction is relative; direction correction is dimensionless.
      result.diagnostics.max_p_correction = std::max(result.diagnostics.max_p_correction, p_correction);
    }
    flow_sum.add(corrected.p);
    work.push_back(corrected);
  }
  if (zero_flow) return true;
  const double scale = flow_sum.rms(work.size());
  if (!std::isfinite(scale) || scale == 0.0) {
    set_failure(result, "NumericRange", "Nonzero input flow has an unrepresentable RMS scale.");
    return false;
  }
  result.diagnostics.flow_scale = scale;
  for (auto& observation : work) {
    observation.p /= scale;
    if (!observation.p.allFinite()) {
      set_failure(result, "NumericRange", "Working-scale normalization is outside the representable range.");
      return false;
    }
  }
  return true;
}

bool update_nearness(const ObservationSet& observations, const Vec3& t, const Vec3& R,
                     std::vector<double>& mu, Estimate& result) {
  mu.resize(observations.size());
  double minimum = 1.0;
  for (std::size_t i = 0; i < observations.size(); ++i) {
    const auto& observation = observations[i];
    const double q = observation.d.cross(t).squaredNorm();
    minimum = std::min(minimum, q);
    if (!std::isfinite(q) || q <= result.diagnostics.effective_options.near_pole_min) {
      result.diagnostics.bad_point_id = observation.id;
      result.diagnostics.min_nearness_denominator = minimum;
      set_failure(result, "NearnessUnobservable", "A viewing direction is at or too close to the translation pole.");
      return false;
    }
    mu[i] = -t.dot(observation.p - observation.d.cross(R)) / q;
    if (!std::isfinite(mu[i])) {
      result.diagnostics.bad_point_id = observation.id;
      set_failure(result, "NonFinite", "Nearness update produced a nonfinite value.");
      return false;
    }
  }
  result.diagnostics.min_nearness_denominator = minimum;
  return true;
}

bool objective_and_stationarity(const ObservationSet& observations, const Vec3& t,
                                const Vec3& R, const std::vector<double>& mu,
                                double& objective, double& stationarity) {
  SumSquares residual_sum;
  SumSquares mu_gradient_sum;
  Vec3 R_gradient = Vec3::Zero();
  Vec3 t_gradient = Vec3::Zero();
  const double inverse_count = 1.0 / static_cast<double>(observations.size());
  const bool rotation_only = mu.empty();
  for (std::size_t i = 0; i < observations.size(); ++i) {
    const auto& observation = observations[i];
    const Vec3 tangent_t = t - observation.d * observation.d.dot(t);
    const double near = rotation_only ? 0.0 : mu[i];
    const Vec3 residual = observation.p + near * tangent_t + R.cross(observation.d);
    if (!residual.allFinite()) return false;
    residual_sum.add(residual);
    R_gradient += inverse_count * observation.d.cross(residual);
    if (!rotation_only) {
      mu_gradient_sum.add(tangent_t.dot(residual));
      t_gradient += inverse_count * near * residual;
    }
  }
  const double residual_rms = residual_sum.rms(observations.size());
  objective = residual_rms * residual_rms;
  stationarity = R_gradient.stableNorm();
  if (!rotation_only) {
    t_gradient -= t * t.dot(t_gradient);
    const double mu_rms = rms(mu);
    stationarity = std::max({stationarity, mu_gradient_sum.rms(observations.size()),
                            t_gradient.stableNorm() / std::max(1.0, mu_rms)});
  }
  return std::isfinite(objective) && std::isfinite(stationarity) &&
         R_gradient.allFinite() && t_gradient.allFinite();
}

bool representable_product(double a, double b, double& output) {
  output = a * b;
  return std::isfinite(output) && (output != 0.0 || a == 0.0 || b == 0.0);
}

void unscale_mse(Estimate& result) {
  const double work = result.diagnostics.fit_mse_work;
  const double scale = result.diagnostics.flow_scale;
  if (work == 0.0) {
    result.diagnostics.fit_mse_raw = 0.0;
    result.diagnostics.fit_mse_status = "Valid";
    return;
  }
  int work_exponent = 0;
  int scale_exponent = 0;
  const double work_mantissa = std::frexp(work, &work_exponent);
  const double scale_mantissa = std::frexp(scale, &scale_exponent);
  const double raw = std::ldexp(work_mantissa * scale_mantissa * scale_mantissa,
                              work_exponent + 2 * scale_exponent);
  if (!std::isfinite(raw) || raw == 0.0) {
    result.diagnostics.fit_mse_raw.reset();
    result.diagnostics.fit_mse_status = "NumericRange";
  } else {
    result.diagnostics.fit_mse_raw = raw;
    result.diagnostics.fit_mse_status = "Valid";
  }
}

void finalize_candidate(Estimate& result, Vec3 t, const Vec3& R,
                        std::vector<double> mu, double objective, double stationarity) {
  result.diagnostics.fit_mse_work = objective;
  result.diagnostics.stationarity = stationarity;
  result.R_work = R;
  const bool joint = result.diagnostics.effective_options.model == "joint";
  if (joint) {
    std::vector<double> ordered = mu;
    std::sort(ordered.begin(), ordered.end());
    const std::size_t middle = ordered.size() / 2;
    const double median = ordered.size() % 2 != 0 ? ordered[middle]
        : 0.5 * ordered[middle - 1] + 0.5 * ordered[middle];
    const double threshold = precision_floor * std::max(1.0, rms(mu));
    if (std::abs(median) <= threshold) {
      result.orientation_status = "SignAmbiguous";
    } else {
      result.orientation_status = "Resolved";
      if (median < 0.0) {
        t = -t;
        for (double& value : mu) value = -value;
      }
    }
    result.t = t;
    result.t_available = true;
    result.mu_work = mu;
    result.mu.resize(mu.size());
    result.mu_status.resize(mu.size());
    std::size_t positives = 0;
    bool all_mu_representable = true;
    for (std::size_t i = 0; i < mu.size(); ++i) {
      if (mu[i] > 0.0) ++positives;
      if (!representable_product(result.diagnostics.flow_scale, mu[i], result.mu[i])) {
        all_mu_representable = false;
        result.mu_status[i] = "NumericRange";
      } else if (std::abs(mu[i]) <= threshold) {
        result.mu_status[i] = "NearZero";
      } else {
        result.mu_status[i] = mu[i] > 0.0 ? "Valid" : "Negative";
      }
    }
    result.positive_mu_fraction = static_cast<double>(positives) / static_cast<double>(mu.size());
    if (!all_mu_representable) {
      result.mu.clear();
      set_failure(result, "NumericRange", "Nearness cannot be represented in original units; working candidate retained.");
    }
  } else {
    result.orientation_status = "NotApplicable";
  }
  bool R_representable = true;
  for (int j = 0; j < 3; ++j) {
    if (!representable_product(result.diagnostics.flow_scale, R[j], result.R[j])) R_representable = false;
  }
  result.rotation_available = R_representable;
  if (!R_representable) {
    result.R = Vec3::Zero();
    set_failure(result, "NumericRange", "Rotation cannot be represented in original units; working candidate retained.");
  }
  unscale_mse(result);
  if (!result.success()) result.message += " Last complete candidate only.";
}

} // namespace

Vec3 predict_flow(const Vec3& d, double mu, const Vec3& t, const Vec3& R) {
  return -mu * (t - d.dot(t) * d) - R.cross(d);
}

Estimate solve(const ObservationSet& observations, const SolverOptions& requested) {
  Estimate result;
  if (!prepare_options(requested, result)) return result;
  const auto& options = result.diagnostics.effective_options;
  ObservationSet work;
  bool zero_flow = false;
  if (!prepare_observations(observations, work, result, zero_flow)) return result;
  const double inverse_count = 1.0 / static_cast<double>(work.size());
  Mat3 H = Mat3::Zero();
  Vec3 c = Vec3::Zero();
  Mat3 M = Mat3::Zero();
  for (const auto& observation : work) {
    H += inverse_count * (Mat3::Identity() - observation.d * observation.d.transpose());
    const Vec3 perpendicular = observation.p.cross(observation.d);
    c += inverse_count * perpendicular;
    M += inverse_count * perpendicular * perpendicular.transpose();
  }
  Eigen::SelfAdjointEigenSolver<Mat3> geometry(H);
  if (geometry.info() != Eigen::Success || !geometry.eigenvalues().allFinite()) {
    set_failure(result, "NonFinite", "Geometry eigendecomposition failed.");
    return result;
  }
  for (int j = 0; j < 3; ++j) result.diagnostics.h_eigenvalues[static_cast<std::size_t>(j)] = geometry.eigenvalues()[j];
  const double maximum = geometry.eigenvalues()[2];
  result.diagnostics.geometry_rcond = maximum > 0.0 ? geometry.eigenvalues()[0] / maximum : 0.0;
  if (!std::isfinite(result.diagnostics.geometry_rcond) ||
      result.diagnostics.geometry_rcond <= options.geometry_rcond_min) {
    set_failure(result, "DegenerateGeometry", "The rotation normal matrix is singular or too ill-conditioned.");
    return result;
  }
  const auto solve_H = [&geometry](const Vec3& rhs) -> Vec3 {
    const Vec3 transformed = geometry.eigenvectors().transpose() * rhs;
    return geometry.eigenvectors() * transformed.cwiseQuotient(geometry.eigenvalues());
  };
  if (zero_flow) {
    if (options.model == "joint") {
      set_failure(result, "ZeroFlow", "All input flow components are zero; joint translation is unobservable.");
      return result;
    }
    result.status = "RotationOnlySolved";
    result.message = "Zero angular velocity under the explicit pure-rotation prior.";
    result.orientation_status = "NotApplicable";
    result.rotation_available = true;
    result.diagnostics.fit_mse_raw = 0.0;
    result.diagnostics.fit_mse_status = "Valid";
    return result;
  }

  Vec3 R = solve_H(c);
  if (!R.allFinite()) {
    set_failure(result, "NonFinite", "Initial rotation solve produced a nonfinite value.");
    return result;
  }
  if (options.model == "rotation-only") {
    double objective = 0.0;
    double stationarity = 0.0;
    if (!objective_and_stationarity(work, Vec3::Zero(), R, {}, objective, stationarity)) {
      set_failure(result, "NonFinite", "Pure-rotation residual evaluation is nonfinite.");
      return result;
    }
    result.status = "RotationOnlySolved";
    result.message = "Solved under the explicit pure-rotation prior.";
    finalize_candidate(result, Vec3::Zero(), R, {}, objective, stationarity);
    return result;
  }

  if (options.init == "printed-dyad") M = c * c.transpose();
  Eigen::SelfAdjointEigenSolver<Mat3> initial(M);
  if (initial.info() != Eigen::Success || !initial.eigenvalues().allFinite()) {
    set_failure(result, "NonFinite", "Initialization eigendecomposition failed.");
    return result;
  }
  for (int j = 0; j < 3; ++j) result.diagnostics.m_eigenvalues[static_cast<std::size_t>(j)] = initial.eigenvalues()[j];
  const double energy = initial.eigenvalues()[2];
  if (energy > 0.0) result.diagnostics.init_gap = (initial.eigenvalues()[1] - initial.eigenvalues()[0]) / energy;
  if (options.init == "printed-dyad") {
    set_failure(result, "InitAmbiguous", "The printed outer product has a multiple minimum eigenvalue; no arbitrary null-space direction is selected.");
    return result;
  }
  if (energy <= 0.0 || !std::isfinite(result.diagnostics.init_gap) ||
      result.diagnostics.init_gap <= options.init_gap_min) {
    set_failure(result, "InitAmbiguous", "The second-moment minimum eigenvector is not separated.");
    return result;
  }
  Vec3 t = initial.eigenvectors().col(0);
  Eigen::Index largest = 0;
  t.cwiseAbs().maxCoeff(&largest);
  if (t[largest] < 0.0) t = -t;
  std::vector<double> mu;
  if (!update_nearness(work, t, R, mu, result)) return result;
  double objective = 0.0;
  double stationarity = 0.0;
  if (!objective_and_stationarity(work, t, R, mu, objective, stationarity)) {
    set_failure(result, "NonFinite", "Initial residual evaluation is nonfinite.");
    return result;
  }
  result.trace.push_back({0, objective, 0.0, 0.0, 0.0, 0.0, stationarity});
  std::size_t stable = 0;
  result.status = "IterationLimit";
  result.message = "The fixed-point iteration did not satisfy all stopping conditions within the limit.";
  std::vector<double> next_mu;
  for (std::size_t iteration = 1; iteration <= options.max_iterations; ++iteration) {
    Vec3 a = Vec3::Zero();
    Vec3 b = Vec3::Zero();
    Mat3 C = Mat3::Zero();
    for (std::size_t i = 0; i < work.size(); ++i) {
      a += inverse_count * mu[i] * work[i].p;
      b += inverse_count * mu[i] * work[i].d;
      C += inverse_count * mu[i] * mu[i] * work[i].d * work[i].d.transpose();
    }
    const Vec3 rotation_term = R.cross(b);
    const Vec3 w = C * t - a - rotation_term;
    const double w_norm = w.stableNorm();
    const double w_scale = frobenius_norm(C) + a.stableNorm() + rotation_term.stableNorm();
    if (!a.allFinite() || !b.allFinite() || !C.allFinite() || !w.allFinite() ||
        !std::isfinite(w_norm) || !std::isfinite(w_scale)) {
      set_failure(result, "NonFinite", "Direction update produced a nonfinite intermediate.");
      break;
    }
    if (w_scale == 0.0 || w_norm <= precision_floor * w_scale) {
      set_failure(result, "ZeroDirectionUpdate", "The fixed-point direction normalization is unresolved at working precision.");
      break;
    }
    const Vec3 next_t = w / w_norm;
    const Vec3 next_R = solve_H(c + next_t.cross(b));
    if (!next_R.allFinite()) {
      set_failure(result, "NonFinite", "Rotation update produced a nonfinite intermediate.");
      break;
    }
    if (!update_nearness(work, next_t, next_R, next_mu, result)) break;
    double next_objective = 0.0;
    double next_stationarity = 0.0;
    if (!objective_and_stationarity(work, next_t, next_R, next_mu, next_objective, next_stationarity)) {
      set_failure(result, "NonFinite", "Residual or stationarity evaluation is nonfinite.");
      break;
    }
    const double e_E = std::abs(next_objective - objective) / std::max(objective, precision_floor);
    const double e_t = (next_t - t).stableNorm();
    const double e_R = (next_R - R).stableNorm() / std::max(1.0, R.stableNorm());
    const double e_mu = difference_rms(next_mu, mu) / std::max(1.0, rms(mu));
    if (!std::isfinite(e_E) || !std::isfinite(e_t) || !std::isfinite(e_R) || !std::isfinite(e_mu)) {
      set_failure(result, "NonFinite", "A stopping diagnostic is nonfinite.");
      break;
    }
    t = next_t;
    R = next_R;
    mu.swap(next_mu);
    objective = next_objective;
    stationarity = next_stationarity;
    result.iterations = iteration;
    const IterationRecord record{iteration, objective, e_E, e_t, e_R, e_mu, stationarity};
    if (options.record_trace) result.trace.push_back(record);
    else result.trace.front() = record;
    if (e_E <= options.objective_tolerance && e_t <= options.step_tolerance &&
        e_R <= options.step_tolerance && e_mu <= options.step_tolerance &&
        stationarity <= options.stationarity_tolerance) {
      ++stable;
    } else {
      stable = 0;
    }
    if (stable >= options.stable_iterations) {
      result.status = "Converged";
      result.message = "The fixed-point objective, parameter steps, and stationarity checks converged.";
      break;
    }
  }
  finalize_candidate(result, t, R, std::move(mu), objective, stationarity);
  return result;
}

} // namespace fof
