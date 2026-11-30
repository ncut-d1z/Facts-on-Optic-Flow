#include "fof/experiments.hpp"
#include "fof/io.hpp"
#include "fof/solver.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <ctime>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <set>
#include <sstream>
#include <stdexcept>

namespace fof {
namespace {
struct Trial {
  std::size_t scan=0,index=0;
  double scan_value=0;
  std::string scan_name,scan_unit;
  std::uint64_t scene_seed=0,noise_seed=0;
  std::filesystem::path relative_dir;
  std::string solver_status,orientation_status;
  bool success=false;
  std::size_t iterations=0,points=0;
  double milliseconds=0,fov=0,geometry_rcond=0,init_gap=0,noise_requested=0;
  std::optional<double> noise_realized;
  Metrics metrics;
};
struct Group {
  int id=0;
  std::vector<int> figures;
  std::vector<double> scans;
  std::string scan_name,scan_unit;
};
const std::vector<double> noise_grid={1e-5,3e-5,1e-4,3e-4,1e-3,3e-3,1e-2,3e-2,0.1,0.3,1,3,10};
std::string padded(std::size_t number_value,std::size_t width) {
  std::ostringstream out;out<<std::setw(static_cast<int>(width))<<std::setfill('0')<<number_value;return out.str();
}
std::vector<Group> groups_for(const std::vector<int>& figures) {
  std::map<int,Group> groups;
  for(int figure:figures) {
    const int group_id=figure<=3?123:(figure==6 || figure==7?67:figure);
    auto& group=groups[group_id];group.id=group_id;group.figures.push_back(figure);
  }
  for(auto& item:groups) {
    auto& g=item.second;
    if(g.id==123) {g.scans=noise_grid;g.scan_name="noise_relative";g.scan_unit="ratio";}
    else if(g.id==4) {
      g.scans={1e-4,3e-4,1e-3,3e-3,1e-2,3e-2,0.1,0.3,1};
      g.scan_name="noise_relative";g.scan_unit="ratio";
    } else if(g.id==5) {g.scans={5,10,30,100,300,1000,3000,10000};g.scan_name="points";g.scan_unit="count";}
    else if(g.id==67) {g.scans={0.001,0.003,0.01,0.03,0.1,0.3,1};g.scan_name="rotation_modulus";g.scan_unit="rad/s";}
    else {g.scans={2,4,8,16,32,64,128,180,256,360};g.scan_name="fov_deg";g.scan_unit="deg";}
  }
  // Stable group order is explicit, independent of the list of requested views.
  std::vector<Group> result;
  for(int id:{123,4,5,67,8}) if(groups.count(id)) result.push_back(groups.at(id));
  return result;
}
SceneConfig scene_for(const Group& group,double value) {
  SceneConfig scene;
  if(group.id==123) scene.noise_relative=value;
  else if(group.id==4) {scene.translation=Vec3::Zero();scene.rotation=Vec3::UnitZ();scene.noise_relative=value;}
  else {
    scene.rho_max=100;scene.noise_relative=0.05;
    if(group.id==5) {scene.points=static_cast<std::size_t>(value);scene.rotation=Vec3(0,0.001,0.005);}
    else if(group.id==67) scene.rotation=Vec3(value,0,0);
    else {scene.fov_deg=value;scene.view_center=Vec3(1,1,0).normalized();}
  }
  return scene;
}
std::vector<std::pair<std::string,std::string>> figure_metrics(int figure) {
  switch(figure) {
    case 1:return {{"fit_rms_relative_pct","rms"}};
    case 2:return {{"translation_angle_deg","rms"}};
    case 3:case 7:return {{"paper_nearness_correlation_pct","mean"}};
    case 4:return {{"rotation_vector_error_pct","rms"}};
    case 5:return {{"rotation_vector_error_pct","rms"},{"translation_vector_error_pct","rms"},{"paper_nearness_scatter_pct","mean"}};
    case 6:return {{"translation_vector_error_pct","rms"}};
    default:return {{"paper_nearness_scatter_pct","mean"},{"paper_nearness_correlation_pct","mean"}};
  }
}
std::string trial_header() {
  std::string header="schema_version,figure_id,group_id,scan_index,scan_name,scan_value,scan_unit,trial_index,scene_seed,noise_seed,observation_path,truth_path,truth_motion_path,estimate_path,solver_status,orientation_status,iterations,solve_time_ms";
  for(const auto& metric:metric_schema()) header+=','+metric.first+','+metric.first+"_status";
  return header+",noise_relative_requested,noise_relative_realized,points,fov_deg,geometry_rcond,init_gap\n";
}
std::string trial_row(const Trial& t,int figure,int group_id) {
  std::ostringstream out;
  out<<schema_version<<','<<figure<<','<<group_id<<','<<t.scan<<','<<t.scan_name<<','<<number(t.scan_value)<<','
    <<t.scan_unit<<','<<t.index<<','<<t.scene_seed<<','<<t.noise_seed<<','
    <<csv_quote((t.relative_dir/"observations.csv").generic_string())<<','
    <<csv_quote((t.relative_dir/"truth_features.csv").generic_string())<<','
    <<csv_quote((t.relative_dir/"truth_motion.ini").generic_string())<<','
    <<csv_quote((t.relative_dir/"estimate.csv").generic_string())<<','
    <<t.solver_status<<','<<t.orientation_status<<','<<t.iterations<<','<<number(t.milliseconds);
  for(const auto& item:metric_schema()) {
    const auto& metric=t.metrics.at(item.first);
    out<<','<<number(metric.value)<<','<<metric.status;
  }
  out<<','<<number(t.noise_requested)<<','<<number(t.noise_realized)<<','<<t.points<<','<<number(t.fov)
    <<','<<number(t.geometry_rcond)<<','<<number(t.init_gap)<<'\n';
  return out.str();
}
double quantile(const std::vector<double>& values,double p) {
  const double position=(values.size()-1)*p;
  const auto left=static_cast<std::size_t>(std::floor(position));
  const auto right=std::min(left+1,values.size()-1);
  const double f=position-left;
  return (1-f)*values[left]+f*values[right];
}
std::string summary_csv(const Group& group,int figure,const std::vector<Trial>& records) {
  std::ostringstream out;
  out<<"schema_version,figure_id,scan_index,scan_value,scan_unit,metric,metric_unit,aggregate_kind,value,mean,median,q05,q95,n_attempted,n_solver_success,n_solver_failed,n_nonconverged,n_geometry_failed,n_init_failed,n_other_failed,n_valid,n_undefined,n_nonphysical\n";
  for(std::size_t scan=0;scan<group.scans.size();++scan) {
    for(const auto& field:figure_metrics(figure)) {
      std::size_t attempts=0,successes=0,failures=0,nonconverged=0,geometry=0,init=0,other=0,undefined=0,nonphysical=0;
      std::vector<double> values;std::string unit;
      for(const auto& trial:records) {
        if(trial.scan!=scan) continue;
        ++attempts;
        const auto& metric=trial.metrics.at(field.first);unit=metric.unit;
        if(!trial.success) {
          ++failures;
          if(trial.solver_status=="IterationLimit" || trial.solver_status=="MaxIterations") ++nonconverged;
          else if(trial.solver_status=="DegenerateGeometry" || trial.solver_status=="NearnessUnobservable") ++geometry;
          else if(trial.solver_status=="InitAmbiguous") ++init;
          else ++other;
          continue;
        }
        ++successes;
        if(metric.status=="Valid" && metric.value && std::isfinite(*metric.value)) values.push_back(*metric.value);
        else if(metric.status=="NonphysicalRatio") ++nonphysical;
        else ++undefined;
      }
      std::sort(values.begin(),values.end());
      std::optional<double> value,mean,median,q05,q95;
      if(!values.empty()) {
        long double sum=0,squared=0;
        for(double v:values) {sum+=v;squared+=static_cast<long double>(v)*v;}
        mean=static_cast<double>(sum/values.size());
        value=field.second=="rms"?static_cast<double>(std::sqrt(squared/values.size())):*mean;
        median=quantile(values,0.5);q05=quantile(values,0.05);q95=quantile(values,0.95);
      }
      out<<schema_version<<','<<figure<<','<<scan<<','<<number(group.scans[scan])<<','<<group.scan_unit<<','
        <<field.first<<','<<unit<<','<<field.second<<','<<number(value)<<','<<number(mean)<<','<<number(median)<<','
        <<number(q05)<<','<<number(q95)<<','<<attempts<<','<<successes<<','<<failures<<','<<nonconverged<<','
        <<geometry<<','<<init<<','<<other<<','<<values.size()<<','<<undefined<<','<<nonphysical<<'\n';
    }
  }
  return out.str();
}
std::string timestamp() {
  const std::time_t time=std::chrono::system_clock::to_time_t(std::chrono::system_clock::now());
  std::ostringstream text;text<<std::put_time(std::gmtime(&time),"%Y-%m-%dT%H:%M:%SZ");return text.str();
}
std::string manifest(const ExperimentOptions& options,const SolverOptions& solver,
                     const RunSummary& run,const std::string& start,bool complete) {
  std::ostringstream out;
  out<<"[run]\nschema_version="<<schema_version<<"\npreset="<<options.preset<<"\ntrials="<<options.trials
    <<"\nseed="<<options.seed<<"\nstatus="<<run.status<<"\ncompletion="<<(complete?"complete":"partial")
    <<"\nrequested_figures=";
  for(std::size_t i=0;i<options.figures.size();++i) out<<(i?",":"")<<options.figures[i];
  out<<"\nrun_kind="<<(options.trials==200?"formal":(options.trials<=5?"smoke":"custom_trials"))
    <<"\nfailure_policy="<<options.failure_policy<<"\nstarted_utc="<<start<<"\nlast_update_utc="<<timestamp()
    <<"\nn_attempted="<<run.n_attempted<<"\nn_success="<<run.n_success<<"\nn_failed="<<run.n_failed
    <<"\nexit_code="<<run.exit_code<<"\n\n[protocol]\nalgorithm="<<algorithm_version
    <<"\nnoise="<<noise_version<<"\nrandom="<<random_version<<"\ninit="<<solver.init
    <<"\ntrace_policy="<<(solver.record_trace?"first_every100_final":"final_only")
    <<"\ntruth_access=generator_and_evaluator_only\n"
    <<"direction_distribution=uniform_solid_angle\ndistance_distribution=uniform_radius\n"
    <<"figure4_prior=rotation-only\nrho_representative=geometric_midpoint\n"
    <<"figure8_center=0.7071067811865475244,0.7071067811865475244,0\n"
    <<"figure8_center_translation_angle_deg=45\nraw_trial_layout=groups/g<id>/trials/s<scan>/t<trial>\n\n"
    <<"[solver]\nmodel="<<solver.model<<"\nmax_iterations="<<solver.max_iterations
    <<"\nstable_iterations="<<solver.stable_iterations<<"\nobjective_tolerance="<<number(solver.objective_tolerance)
    <<"\nstep_tolerance="<<number(solver.step_tolerance)<<"\nstationarity_tolerance="<<number(solver.stationarity_tolerance)
    <<"\ngeometry_rcond_min="<<number(solver.geometry_rcond_min)<<"\ninit_gap_min="<<number(solver.init_gap_min)
    <<"\nnear_pole_min="<<number(solver.near_pole_min)<<"\nunit_tolerance="<<number(solver.unit_tolerance)
    <<"\ntangent_tolerance="<<number(solver.tangent_tolerance)<<"\nrecord_trace="<<(solver.record_trace?"true":"false")
    <<"\n\n"<<environment_ini();
  for(const auto& group:groups_for(options.figures)) {
    out<<"\n[group_"<<group.id<<"]\nscan_name="<<group.scan_name<<"\nscan_unit="<<group.scan_unit<<"\nscan_values=";
    for(std::size_t i=0;i<group.scans.size();++i) out<<(i?",":"")<<number(group.scans[i]);
    out<<"\nmodel="<<(group.id==4?"rotation-only":"joint")<<'\n';
    const auto base=scene_for(group,group.scans.front());
    out<<"translation="<<number(base.translation.x())<<','<<number(base.translation.y())<<','<<number(base.translation.z())
      <<"\nrotation_initial="<<number(base.rotation.x())<<','<<number(base.rotation.y())<<','<<number(base.rotation.z())
      <<"\nrho_min="<<number(base.rho_min)<<"\nrho_max="<<number(base.rho_max)<<"\npoints_initial="<<base.points
      <<"\nfov_deg_initial="<<number(base.fov_deg)<<"\nnoise_relative_initial="<<number(base.noise_relative)<<'\n';
  }
  return out.str();
}
} // namespace

RunSummary run_experiments(const ExperimentOptions& options,const SolverOptions& solver_options) {
  if(options.preset!="paper-v1") throw std::invalid_argument("only preset paper-v1 is implemented");
  if(options.trials==0 || options.figures.empty()) throw std::invalid_argument("trials and requested figures must not be empty");
  if(options.failure_policy!="record" && options.failure_policy!="strict")
    throw std::invalid_argument("failure policy must be record or strict");
  std::set<int> unique;
  for(int figure:options.figures) if(figure<1 || figure>8 || !unique.insert(figure).second)
    throw std::invalid_argument("figures must be unique integers from 1 to 8");
  if(solver_options.model!="joint" || solver_options.init!="second-moment")
    throw std::invalid_argument("paper-v1 fixes joint/second-moment, with a documented rotation-only exception for Fig.4");
  SolverOptions batch_options=solver_options;
  batch_options.record_trace=false;
  ensure_empty_output_directory(options.output_dir);
  RunSummary run;run.status="Running";
  const auto started=timestamp();
  atomic_write_text(options.output_dir/"manifest.ini",manifest(options,batch_options,run,started,false));
  try {
    for(const auto& group:groups_for(options.figures)) {
      std::map<int,std::ofstream> trial_streams;
      std::vector<Trial> records;records.reserve(group.scans.size()*options.trials);
      for(int figure:group.figures) {
        const auto directory=options.output_dir/("fig"+padded(figure,2));
        std::filesystem::create_directories(directory);
        auto& stream=trial_streams[figure];stream.open(directory/"trials.csv.partial",std::ios::binary);
        if(!stream) throw IoError("cannot create trial log");
        stream<<trial_header();stream.flush();
      }
      SolverOptions solver=batch_options;solver.model=group.id==4?"rotation-only":"joint";
      for(std::size_t scan=0;scan<group.scans.size();++scan) {
        std::size_t scan_success=0;
        for(std::size_t index=0;index<options.trials;++index) {
          Trial trial;trial.scan=scan;trial.index=index;trial.scan_value=group.scans[scan];
          trial.scan_name=group.scan_name;trial.scan_unit=group.scan_unit;
          trial.scene_seed=derive_seed(options.seed,group.id,scan,index,0);
          trial.noise_seed=derive_seed(options.seed,group.id,scan,index,1);
          auto sample=generate_sample(scene_for(group,trial.scan_value),trial.scene_seed,trial.noise_seed);
          const auto begin=std::chrono::steady_clock::now();
          const auto estimate=solve(sample.observations,solver);
          const auto end=std::chrono::steady_clock::now();
          trial.milliseconds=std::chrono::duration<double,std::milli>(end-begin).count();
          trial.success=estimate.success();trial.solver_status=estimate.status;
          trial.orientation_status=estimate.orientation_status;trial.iterations=estimate.iterations;
          trial.metrics=evaluate(sample,estimate);trial.points=sample.config.points;trial.fov=sample.config.fov_deg;
          trial.noise_requested=sample.noise_relative_requested;trial.noise_realized=sample.noise_relative_realized;
          trial.geometry_rcond=estimate.diagnostics.geometry_rcond;trial.init_gap=estimate.diagnostics.init_gap;
          trial.relative_dir=std::filesystem::path("groups")/("g"+std::to_string(group.id))/"trials"/
            ("s"+padded(scan,3))/("t"+padded(index,6));
          write_single_run(options.output_dir/trial.relative_dir,sample.observations,estimate,solver,
                           std::nullopt,&sample,true);
          ++run.n_attempted;
          if(trial.success) {++run.n_success;++scan_success;} else ++run.n_failed;
          for(int figure:group.figures) {
            auto& stream=trial_streams.at(figure);stream<<trial_row(trial,figure,group.id);stream.flush();
            if(!stream) throw IoError("failed writing trial log");
          }
          records.push_back(std::move(trial));
        }
        std::cerr<<"group "<<group.id<<" scan "<<(scan+1)<<'/'<<group.scans.size()<<" value="
          <<group.scans[scan]<<": "<<scan_success<<'/'<<options.trials<<" solver successes\n";
        atomic_write_text(options.output_dir/"manifest.ini",manifest(options,batch_options,run,started,false));
      }
      for(int figure:group.figures) {
        auto& stream=trial_streams.at(figure);stream.close();
        if(!stream) throw IoError("failed closing trial log");
        const auto directory=options.output_dir/("fig"+padded(figure,2));
        std::filesystem::rename(directory/"trials.csv.partial",directory/"trials.csv");
        atomic_write_text(directory/"summary.csv",summary_csv(group,figure,records));
      }
    }
    run.status=run.n_failed?"CompletedWithFailures":"Completed";
    run.exit_code=(run.n_failed && options.failure_policy=="strict")?6:0;
    atomic_write_text(options.output_dir/"manifest.ini",manifest(options,batch_options,run,started,true));
    return run;
  } catch(const std::filesystem::filesystem_error& error) {throw IoError(error.what());}
}
} // namespace fof
