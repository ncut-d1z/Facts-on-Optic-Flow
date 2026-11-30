#pragma once
#include "fof/types.hpp"
#include <stdexcept>

namespace fof {
class IoError : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

// INI keys are returned as "section.key"; syntax and duplicates are checked here,
// while the caller validates its allowed sections/keys and typed values.
std::map<std::string,std::string> read_ini(const std::filesystem::path& path);
ObservationSet read_observations(const std::filesystem::path& path);
void ensure_empty_output_directory(const std::filesystem::path& path);
std::string csv_quote(const std::string& value);
std::string number(double value);
std::string number(const std::optional<double>& value);
void atomic_write_text(const std::filesystem::path& path, const std::string& text);
std::string environment_ini();

// A single run is staged next to output_dir and atomically installed. Nonempty
// output directories are rejected. Batch sparse_trace retains first, every 100th,
// and final available iteration; the chosen policy is recorded in status.ini.
void write_single_run(const std::filesystem::path& output_dir,
                      const ObservationSet& observations,
                      const Estimate& estimate,
                      const SolverOptions& solver_options,
                      std::optional<double> speed_prior = std::nullopt,
                      const Sample* sample = nullptr,
                      bool sparse_trace = false);
} // namespace fof
