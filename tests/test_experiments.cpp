#include "fof/experiments.hpp"
#include "fof/io.hpp"
#include "fof/solver.hpp"
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <chrono>

namespace {
void check(bool condition,const std::string& message) {
  if(!condition) throw std::runtime_error(message);
}
void close(double value,double expected,double tolerance,const std::string& message) {
  check(std::isfinite(value) && std::abs(value-expected)<=tolerance,message);
}
template<class E,class F> void rejects(F action,const std::string& message) {
  bool rejected=false;try {action();} catch(const E&) {rejected=true;}check(rejected,message);
}
std::string contents(const std::filesystem::path& path) {
  std::ifstream file(path);check(bool(file),"cannot read test result");
  std::ostringstream result;result<<file.rdbuf();return result.str();
}
struct TemporaryDirectory {
  std::filesystem::path path=std::filesystem::temp_directory_path()/
    ("fof-experiment-tests-"+std::to_string(std::chrono::steady_clock::now().time_since_epoch().count()));
  TemporaryDirectory(){std::filesystem::create_directory(path);}
  ~TemporaryDirectory(){std::error_code ignored;std::filesystem::remove_all(path,ignored);}
};
fof::Estimate exact_estimate(const fof::Sample& sample) {
  fof::Estimate estimate;estimate.status="Converged";estimate.orientation_status="Resolved";
  estimate.t_available=true;estimate.rotation_available=true;estimate.t=sample.truth.translation.normalized();
  estimate.R=sample.truth.rotation;estimate.diagnostics.flow_scale=1;
  estimate.diagnostics.fit_mse_raw=0;estimate.diagnostics.fit_mse_status="Valid";
  for(const auto& feature:sample.truth.features) {estimate.mu.push_back(feature.mu);estimate.mu_work.push_back(feature.mu);}
  return estimate;
}
void sampling_tests() {
  close(fof::uniform_open_from_bits(0),std::ldexp(1.0,-53),0,"lower open midpoint");
  close(fof::uniform_open_from_bits(UINT64_MAX),1-std::ldexp(1.0,-53),0,"upper open midpoint");
  check(fof::uniform_open_from_bits(UINT64_MAX)<1,"uniform endpoint must stay below one");
  const auto scene_seed=fof::derive_seed(19870601,123,0,0,0);
  const auto noise_seed=fof::derive_seed(19870601,123,0,0,1);
  check(scene_seed!=noise_seed,"independent random streams");
  fof::SceneConfig config;config.points=20000;config.rho_max=100;
  const auto sample=fof::generate_sample(config,scene_seed,noise_seed);
  fof::Vec3 mean=fof::Vec3::Zero(),second=fof::Vec3::Zero();
  for(std::size_t i=0;i<sample.observations.size();++i) {
    const auto& o=sample.observations[i];mean+=o.d;second+=o.d.cwiseProduct(o.d);
    close(o.d.norm(),1,1e-14,"unit sphere sample");
    check(std::abs(o.d.dot(o.p))<1e-12*o.p.norm()+1e-15,"noise remains tangent");
    check(sample.truth.features[i].rho>=10 && sample.truth.features[i].rho<=100,"distance support");
  }
  mean/=config.points;second/=config.points;
  check(mean.norm()<0.04,"uniform solid-angle mean");
  check((second-fof::Vec3::Constant(1.0/3)).cwiseAbs().maxCoeff()<0.015,"uniform sphere second moment");
  close(*sample.noise_relative_realized,0.05,0.002,"relative Gaussian energy");
  config.points=128;config.fov_deg=60;config.view_center=fof::Vec3(1,1,0);
  auto cap=fof::generate_sample(config,scene_seed,noise_seed);
  auto repeated=fof::generate_sample(config,scene_seed,noise_seed);
  for(std::size_t i=0;i<cap.observations.size();++i) {
    check(cap.observations[i].d.dot(config.view_center.normalized())>=std::cos(fof::pi/6)-1e-14,"sphere cap support");
    check(cap.observations[i].d==repeated.observations[i].d && cap.observations[i].p==repeated.observations[i].p,"fixed seed replay");
  }
  config.rho_max=config.rho_min;
  const auto constant=fof::generate_sample(config,scene_seed,noise_seed);
  for(const auto& feature:constant.truth.features) check(feature.rho==config.rho_min,"constant radius stays exact");
}
void metric_tests() {
  fof::SceneConfig config;config.points=2;config.noise_relative=0;
  auto sample=fof::generate_sample(config,1,2);
  sample.truth.features[0].mu=1;sample.truth.features[1].mu=2;
  auto estimate=exact_estimate(sample);estimate.mu={1,1};estimate.mu_work=estimate.mu;
  auto metrics=fof::evaluate(sample,estimate);
  close(*metrics.at("paper_nearness_scatter_pct").value,100.0/3,1e-12,"paper ratio CV hand example");
  close(*metrics.at("nearness_relative_rmse_pct").value,100/std::sqrt(8.0),1e-12,"relative RMSE independent definition");
  check(metrics.at("paper_nearness_correlation_pct").status=="UndefinedVariance","constant estimate correlation undefined");
  estimate.mu={2,4};estimate.mu_work=estimate.mu;
  metrics=fof::evaluate(sample,estimate);
  close(*metrics.at("paper_nearness_scatter_pct").value,0,0,"common scale invisible to scatter");
  close(*metrics.at("paper_nearness_correlation_pct").value,100,1e-12,"common positive scale correlation");
  close(*metrics.at("nearness_relative_rmse_pct").value,100,1e-12,"auxiliary error sees common scale");
  estimate.mu={-1,-2};estimate.mu_work=estimate.mu;
  metrics=fof::evaluate(sample,estimate);
  check(metrics.at("paper_nearness_scatter_pct").status=="NonphysicalRatio","negative ratio not silently absolutized");
  close(*metrics.at("paper_nearness_correlation_pct").value,-100,1e-12,"negative correlation retained");
  estimate.orientation_status="SignAmbiguous";
  metrics=fof::evaluate(sample,estimate);
  check(metrics.at("translation_angle_deg").status=="UndefinedOrientation","ambiguous directed heading");
  check(metrics.at("paper_nearness_correlation_pct").status=="UndefinedOrientation","ambiguous nearness sign");
  check(metrics.at("translation_axis_angle_deg").status=="Valid","axis survives sign ambiguity");
  estimate.status="MaxIterations";
  metrics=fof::evaluate(sample,estimate);
  for(const auto& item:metrics) check(!item.second.value && item.second.status=="NotEvaluatedSolverFailure","failed candidates excluded");
  config.translation=fof::Vec3::Zero();config.rotation=fof::Vec3::UnitZ();
  sample=fof::generate_sample(config,1,2);
  fof::SolverOptions solver;solver.model="rotation-only";
  estimate=fof::solve(sample.observations,solver);metrics=fof::evaluate(sample,estimate);
  check(metrics.at("translation_angle_deg").status=="NotApplicable","pure rotation has no heading");
  check(metrics.at("paper_nearness_scatter_pct").status=="NotApplicable","pure rotation has no depth metric");
}
void io_and_batch_tests() {
  TemporaryDirectory temporary;
  fof::SceneConfig config;config.points=12;config.noise_relative=0;
  auto sample=fof::generate_sample(config,1,2);
  auto estimate=exact_estimate(sample);fof::SolverOptions solver;
  const auto output=temporary.path/"single";
  fof::write_single_run(output,sample.observations,estimate,solver,std::nullopt,&sample);
  const auto loaded=fof::read_observations(output/"observations.csv");
  check(loaded.size()==sample.observations.size(),"CSV point count roundtrip");
  for(std::size_t i=0;i<loaded.size();++i)
    check(loaded[i].p==sample.observations[i].p && loaded[i].d==sample.observations[i].d,"max_digits10 exact roundtrip");
  rejects<fof::IoError>([&]{fof::write_single_run(output,loaded,estimate,solver);},"nonempty output protection");
  fof::atomic_write_text(temporary.path/"bad.csv","id,d_x,d_y,d_z,p_x,p_y,p_z\n1,1,0,0,nan,0,0\n");
  rejects<std::invalid_argument>([&]{fof::read_observations(temporary.path/"bad.csv");},"reject nonfinite CSV");
  fof::atomic_write_text(temporary.path/"bad.ini","[solver]\nmodel=joint\nmodel=rotation-only\n");
  rejects<std::invalid_argument>([&]{fof::read_ini(temporary.path/"bad.ini");},"duplicate INI keys");
  fof::ExperimentOptions options;options.figures={4};options.trials=1;options.output_dir=temporary.path/"rotation";
  auto run=fof::run_experiments(options,solver);
  check(run.n_attempted==9 && run.n_success==9 && run.n_failed==0,"rotation batch completes all scans");
  check(fof::read_ini(options.output_dir/"manifest.ini").at("run.completion")=="complete","batch completion manifest");
  options.figures={1,2,3};options.failure_policy="strict";options.output_dir=temporary.path/"shared";solver.max_iterations=1;
  run=fof::run_experiments(options,solver);
  check(run.n_attempted==13 && run.n_failed==13 && run.exit_code==6,"shared group and strict failure semantics");
  for(int figure:{1,2,3}) check(std::filesystem::exists(options.output_dir/("fig0"+std::to_string(figure))/"summary.csv"),"all shared views have summaries");
  const auto summary=contents(options.output_dir/"fig01"/"summary.csv");
  check(summary.find(",1,0,1,1,0,0,0,0,0,0\n")!=std::string::npos,
        "iteration-limit failure must be counted as nonconvergence, not other failure");
  check(contents(options.output_dir/"fig01"/"trials.csv").find("NotEvaluatedSolverFailure")!=std::string::npos,"failures preserved in trial CSV");
}
}
int main() {
  try {sampling_tests();metric_tests();io_and_batch_tests();std::cout<<"experiment and I/O tests passed\n";return 0;}
  catch(const std::exception& error) {std::cerr<<error.what()<<'\n';return 1;}
}
