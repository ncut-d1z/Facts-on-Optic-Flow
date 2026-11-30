#include "fof/io.hpp"
#include "fof/solver.hpp"
#include <chrono>
#include <filesystem>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>

// Diagnostic entry point only: the frozen solver and evaluator are linked from
// the original static libraries. Truth is read AFTER solve() returns and is used
// only by the original writer/evaluator, never by initialization or optimization.
int main(int argc, char** argv) {
  try {
    if (argc != 7 || std::string(argv[1]) != "--source-dir" ||
        std::string(argv[3]) != "--output-dir" ||
        std::string(argv[5]) != "--max-iterations")
      throw std::invalid_argument("usage: budget_audit_driver --source-dir DIR --output-dir DIR --max-iterations N");
    const std::filesystem::path source(argv[2]), output(argv[4]);
    const auto observations = fof::read_observations(source / "observations.csv");
    fof::SolverOptions options;
    options.max_iterations = std::stoull(argv[6]);
    options.record_trace = false;
    const auto start = std::chrono::steady_clock::now();
    const auto estimate = fof::solve(observations, options);
    const auto stop = std::chrono::steady_clock::now();

    fof::Sample sample;
    sample.observations = observations;
    const auto motion = fof::read_ini(source / "truth_motion.ini");
    for (int index = 0; index < 3; ++index) {
      const std::string axis = std::string(1, "xyz"[index]);
      sample.truth.translation[index] = std::stod(motion.at("truth.T_" + axis));
      sample.truth.rotation[index] = std::stod(motion.at("truth.R_" + axis));
    }
    std::ifstream input(source / "truth_features.csv");
    std::string line;
    if (!std::getline(input, line) || line != "id,rho_true,mu_true,p_true_x,p_true_y,p_true_z,rho_status")
      throw std::runtime_error("unexpected original truth_features.csv schema");
    while (std::getline(input, line)) {
      if (line.empty()) continue;
      std::istringstream fields(line);
      std::vector<std::string> values;
      std::string value;
      while (std::getline(fields, value, ',')) values.push_back(value);
      if (values.size() != 7 || values[6] != "Valid")
        throw std::runtime_error("invalid original truth feature row");
      fof::TruthFeature feature;
      feature.id = std::stoull(values[0]);
      feature.rho = std::stod(values[1]);
      feature.mu = std::stod(values[2]);
      for (int k = 0; k < 3; ++k) feature.p[k] = std::stod(values[3 + k]);
      sample.truth.features.push_back(feature);
    }
    if (sample.truth.features.size() != observations.size())
      throw std::runtime_error("unaligned original observations and truth");
    for (std::size_t i = 0; i < observations.size(); ++i)
      if (observations[i].id != sample.truth.features[i].id)
        throw std::runtime_error("unaligned original point ids");
    const auto original = fof::read_ini(source / "status.ini");
    sample.scene_seed = std::stoull(original.at("sample.scene_seed"));
    sample.noise_seed = std::stoull(original.at("sample.noise_seed"));
    sample.config.translation = sample.truth.translation;
    sample.config.rotation = sample.truth.rotation;
    sample.config.points = observations.size();
    sample.config.rho_min = std::stod(original.at("sample.rho_min"));
    sample.config.rho_max = std::stod(original.at("sample.rho_max"));
    sample.config.fov_deg = std::stod(original.at("sample.fov_deg"));
    sample.config.noise_relative = std::stod(original.at("sample.noise_relative_requested"));
    sample.noise_relative_requested = sample.config.noise_relative;
    sample.noise_relative_realized = std::stod(original.at("sample.noise_relative_realized"));
    std::istringstream center(original.at("sample.view_center"));
    for (int k = 0; k < 3; ++k) {
      std::string value;
      if (!std::getline(center, value, ',')) throw std::runtime_error("invalid view center");
      sample.config.view_center[k] = std::stod(value);
    }
    fof::write_single_run(output, observations, estimate, options, std::nullopt, &sample);
    // The orchestrator records immutable relative references and SHA-256 for
    // these original inputs. Avoid duplicating the existing 2,000 input/truth sets.
    for (const auto* name : {"observations.csv", "truth_features.csv", "truth_motion.ini"})
      std::filesystem::remove(output / name);
    std::cout << "status,iterations,solve_seconds,objective_work,stationarity\n"
              << estimate.status << ',' << estimate.iterations << ','
              << fof::number(std::chrono::duration<double>(stop - start).count()) << ','
              << fof::number(estimate.diagnostics.fit_mse_work) << ','
              << fof::number(estimate.diagnostics.stationarity) << '\n';
    if (estimate.success()) return 0;
    return estimate.status == "IterationLimit" ? 5 : 4;
  } catch (const std::exception& error) {
    std::cerr << error.what() << '\n';
    return 70;
  }
}
