#include "fof/io.hpp"
#include "fof/solver.hpp"
#include <chrono>
#include <iostream>
#include <stdexcept>

// This driver calls the frozen library without changing the algorithm, its
// initialization, or any stopping threshold. Only the iteration cap differs.
// The final trace record is retained; no large per-iteration trace is emitted.
int main(int argc,char** argv) {
  try {
    if(argc!=7 || std::string(argv[1])!="--input" ||
       std::string(argv[3])!="--output-dir" ||
       std::string(argv[5])!="--max-iterations")
      throw std::invalid_argument("usage: diagnostic_driver --input FILE --output-dir DIR --max-iterations N");
    const auto observations=fof::read_observations(argv[2]);
    fof::SolverOptions options;
    options.max_iterations=std::stoull(argv[6]);
    options.record_trace=false;
    const auto start=std::chrono::steady_clock::now();
    const auto estimate=fof::solve(observations,options);
    const auto stop=std::chrono::steady_clock::now();
    fof::write_single_run(argv[4],observations,estimate,options);
    const double elapsed=std::chrono::duration<double>(stop-start).count();
    std::cout<<"status,iterations,solve_seconds,objective_work,stationarity\n"
      <<estimate.status<<','<<estimate.iterations<<','<<fof::number(elapsed)<<','
      <<fof::number(estimate.diagnostics.fit_mse_work)<<','
      <<fof::number(estimate.diagnostics.stationarity)<<'\n';
    if(estimate.success()) return 0;
    return estimate.status=="IterationLimit"?5:4;
  } catch(const std::exception& error) {std::cerr<<error.what()<<'\n';return 70;}
}
