#pragma once
#include "fof/types.hpp"
#include <utility>

namespace fof {
double uniform_open_from_bits(std::uint64_t bits);
std::uint64_t derive_seed(std::uint64_t master, std::uint64_t group,
                          std::uint64_t scan, std::uint64_t trial,
                          std::uint64_t stream);
Sample generate_sample(const SceneConfig& config, std::uint64_t scene_seed,
                       std::uint64_t noise_seed);
const std::vector<std::pair<std::string,std::string>>& metric_schema();
Metrics evaluate(const Sample& sample, const Estimate& estimate);
RunSummary run_experiments(const ExperimentOptions& options,
                           const SolverOptions& solver_options);
} // namespace fof
