#include "fof/experiments.hpp"
#include "fof/io.hpp"
#include "fof/solver.hpp"
#include "fof/build_info.hpp"
#include <algorithm>
#include <charconv>
#include <cmath>
#include <iostream>
#include <locale>
#include <map>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

namespace {
using Arguments = std::map<std::string,std::string>;

const std::set<std::string> solver_keys{
  "model","init","max-iterations","stable-iterations","objective-tol","step-tol",
  "stationarity-tol","geometry-rcond-min","init-gap-min","near-pole-min",
  "unit-tolerance","tangent-tolerance"
};

void help(const std::string& command = {}) {
  std::cout <<
    "Facts on Optic Flow -- instantaneous spherical-flow reproduction\n"
    "Usage: fof <solve|simulate|reproduce> [--key value ...]\n\n"
    "solve --input observations.csv --output-dir DIR [--model joint|rotation-only]\n"
    "simulate --output-dir DIR [--translation 1,0,0 --rotation 0,0,0]\n"
    "         [--points 100 --distance-min 10 --distance-max 11 --fov-deg 360]\n"
    "         [--view-center 0,0,1 --noise-relative 0.05 --seed 19870601]\n"
    "reproduce --output-dir DIR [--figure all|1..8 --preset paper-v1]\n"
    "          [--trials 200 --seed 19870601 --failure-policy record|strict]\n\n"
    "solve/simulate solver options:\n"
    "  --model joint|rotation-only       joint by default\n"
    "  --init second-moment|printed-dyad (joint; printed-dyad is diagnostic)\n"
    "  --max-iterations 2000 --stable-iterations 3\n"
    "  --objective-tol 1e-10 --step-tol 1e-10 --stationarity-tol 1e-8\n"
    "  --geometry-rcond-min 1e-12 --init-gap-min 1e-12 --near-pole-min 1e-12\n"
    "  --unit-tolerance 1e-10 --tangent-tolerance 1e-10\n"
    "  --config FILE.ini                 restricted [solver] configuration\n"
    "  --speed-prior VALUE               positive external speed; output only\n\n"
    "Units: angular velocity rad/s; field-of-view full diameter degrees;\n"
    "noise-relative is a fraction (0.05 means 5%). Input is unit-bearing and\n"
    "tangent angular-flow CSV, not image pixels or finite-frame displacements.\n"
    "Output directories must be empty. Logs go to stderr; stdout is CSV.\n"
    "Exit codes: 0 complete, 2 input/options, 3 I/O, 4 numerical failure,\n"
    "5 nonconvergence, 6 strict batch failures, 70 unexpected error.\n"
    "A record batch can exit 0 with numerical failures; inspect the counts.\n";
  if (!command.empty()) std::cout << "\nSelected command: " << command << "\n";
}

Arguments parse_args(int argc, char** argv) {
  Arguments values;
  for (int i=2;i<argc;++i) {
    std::string key=argv[i];
    if (key.rfind("--",0)!=0 || key.size()==2)
      throw std::invalid_argument("Expected --key value, received: "+key);
    key=key.substr(2);
    if (i+1>=argc || std::string(argv[i+1]).rfind("--",0)==0)
      throw std::invalid_argument("Missing value for --"+key);
    if (!values.emplace(key,argv[++i]).second)
      throw std::invalid_argument("Duplicate option --"+key);
  }
  return values;
}

std::string required(const Arguments& values,const std::string& key) {
  auto it=values.find(key);
  if(it==values.end() || it->second.empty())
    throw std::invalid_argument("Required option --"+key+" is missing");
  return it->second;
}

double real(const std::string& text,const std::string& key) {
  double x=0;
  const auto r=std::from_chars(text.data(),text.data()+text.size(),x,
                             std::chars_format::general);
  if(r.ec!=std::errc{} || r.ptr!=text.data()+text.size() || !std::isfinite(x))
    throw std::invalid_argument("--"+key+" must be a finite decimal number");
  return x;
}

std::uint64_t integer(const std::string& text,const std::string& key) {
  std::uint64_t x=0;
  const auto r=std::from_chars(text.data(),text.data()+text.size(),x);
  if(r.ec!=std::errc{} || r.ptr!=text.data()+text.size())
    throw std::invalid_argument("--"+key+" must be an unsigned integer");
  return x;
}

std::size_t count(const std::string& text,const std::string& key) {
  auto x=integer(text,key);
  if(x==0 || x>std::numeric_limits<std::size_t>::max())
    throw std::invalid_argument("--"+key+" must be a positive supported count");
  return static_cast<std::size_t>(x);
}

fof::Vec3 vector3(const std::string& text,const std::string& key) {
  fof::Vec3 value;
  std::size_t start=0;
  for(int j=0;j<3;++j) {
    const auto end=text.find(',',start);
    if((j<2 && end==std::string::npos) || (j==2 && end!=std::string::npos))
      throw std::invalid_argument("--"+key+" must contain exactly x,y,z");
    value[j]=real(text.substr(start,end==std::string::npos?end:end-start),key);
    start=end==std::string::npos?text.size():end+1;
  }
  return value;
}

void validate_keys(const Arguments& values,const std::string& command) {
  std::set<std::string> allowed{"output-dir"};
  if(command=="solve" || command=="simulate") {
    allowed.insert(solver_keys.begin(),solver_keys.end());
    allowed.insert({"config","speed-prior"});
    if(command=="solve") allowed.insert("input");
    else allowed.insert({"translation","rotation","points","distance-min",
      "distance-max","fov-deg","view-center","noise-relative","seed"});
  } else if(command=="reproduce") {
    allowed.insert({"figure","preset","trials","seed","failure-policy"});
  } else {
    throw std::invalid_argument("Unknown command: "+command);
  }
  for(const auto& [key,value]:values) {
    (void)value;
    if(!allowed.count(key)) throw std::invalid_argument("Unknown option --"+key+" for "+command);
  }
}

Arguments merge_config(const Arguments& explicit_values) {
  auto merged=explicit_values;
  auto it=explicit_values.find("config");
  if(it==explicit_values.end()) return merged;
  const std::map<std::string,std::string> aliases{
    {"objective_tolerance","objective-tol"},{"step_tolerance","step-tol"},
    {"stationarity_tolerance","stationarity-tol"}
  };
  for(const auto& [raw,value]:fof::read_ini(it->second)) {
    if(raw.rfind("solver.",0)!=0)
      throw std::invalid_argument("Only [solver] keys are accepted by --config: "+raw);
    std::string key=raw.substr(7);
    auto alias=aliases.find(key);
    if(alias!=aliases.end()) key=alias->second;
    else std::replace(key.begin(),key.end(),'_','-');
    if(!solver_keys.count(key))
      throw std::invalid_argument("Unknown INI solver key: "+raw);
    if(!explicit_values.count(key)) merged[key]=value;
  }
  return merged;
}

fof::SolverOptions solver_options(const Arguments& values) {
  fof::SolverOptions o;
  auto set_string=[&](const std::string& key,std::string& target) {
    auto it=values.find(key);if(it!=values.end()) target=it->second;
  };
  auto set_real=[&](const std::string& key,double& target) {
    auto it=values.find(key);if(it!=values.end()) target=real(it->second,key);
    if(!(target>0.0)) throw std::invalid_argument("--"+key+" must be positive");
  };
  auto set_count=[&](const std::string& key,std::size_t& target) {
    auto it=values.find(key);if(it!=values.end()) target=count(it->second,key);
  };
  set_string("model",o.model);set_string("init",o.init);
  if(o.model!="joint" && o.model!="rotation-only")
    throw std::invalid_argument("--model must be joint or rotation-only");
  if(o.init!="second-moment" && o.init!="printed-dyad")
    throw std::invalid_argument("--init must be second-moment or printed-dyad");
  set_count("max-iterations",o.max_iterations);
  set_count("stable-iterations",o.stable_iterations);
  set_real("objective-tol",o.objective_tolerance);
  set_real("step-tol",o.step_tolerance);
  set_real("stationarity-tol",o.stationarity_tolerance);
  set_real("geometry-rcond-min",o.geometry_rcond_min);
  set_real("init-gap-min",o.init_gap_min);
  set_real("near-pole-min",o.near_pole_min);
  set_real("unit-tolerance",o.unit_tolerance);
  set_real("tangent-tolerance",o.tangent_tolerance);
  if(o.geometry_rcond_min>=1 || o.init_gap_min>=1 || o.near_pole_min>=1)
    throw std::invalid_argument("Geometry, spectral-gap and near-pole thresholds must be < 1");
  if(o.unit_tolerance>=1 || o.tangent_tolerance>=1)
    throw std::invalid_argument("Input tolerances must be < 1");
  if(o.model=="rotation-only") {
    for(const auto& key:{"init","max-iterations","stable-iterations",
                        "init-gap-min","near-pole-min","speed-prior"}) {
      if(values.count(key))
        throw std::invalid_argument("--"+std::string(key)+" is not applicable to rotation-only");
    }
  }
  return o;
}

void summary(const std::string& command,const std::string& status,
             const std::string& dir,std::size_t n,std::size_t ok,std::size_t fail) {
  std::cout << "schema_version,command,status,output_dir,n_attempted,n_success,n_failed\n"
            << fof::schema_version << ',' << fof::csv_quote(command) << ','
            << fof::csv_quote(status) << ',' << fof::csv_quote(dir)
            << ',' << n << ',' << ok << ',' << fail << '\n';
}

int estimate_exit(const fof::Estimate& e) {
  if(e.success()) return 0;
  if(e.status=="InvalidInput" || e.status=="InvalidOptions") return 2;
  if(e.status=="IterationLimit" || e.status=="MaxIterations") return 5;
  return 4;
}
} // namespace

int main(int argc,char** argv) {
  std::locale::global(std::locale::classic());
  std::string command=argc>1?argv[1]:"";
  std::string output;
  if(argc==1 || command=="--help") {
    help();return argc==1?2:0;
  }
  if(command=="--version") {
    std::cout << "fof " << fof::build_info::project_version
              << "\nalgorithm=" << fof::algorithm_version
              << "\nsource_revision=" << fof::build_info::source_revision
              << "\nsource_dirty=" << fof::build_info::source_dirty
              << "\ncompiler=" << fof::build_info::compiler << '\n';
    return 0;
  }
  if(argc==3 && std::string(argv[2])=="--help") {help(command);return 0;}
  try {
    auto values=parse_args(argc,argv);
    validate_keys(values,command);
    output=required(values,"output-dir");
    if(command=="reproduce") {
      fof::ExperimentOptions options;
      options.output_dir=output;
      if(values.count("figure") && values.at("figure")!="all") {
        auto n=integer(values.at("figure"),"figure");
        if(n<1 || n>8) throw std::invalid_argument("--figure must be all or 1..8");
        options.figures={static_cast<int>(n)};
      }
      if(values.count("preset")) options.preset=values.at("preset");
      if(options.preset!="paper-v1")
        throw std::invalid_argument("Only the frozen paper-v1 preset is supported");
      if(values.count("trials")) options.trials=count(values.at("trials"),"trials");
      if(values.count("seed")) options.seed=integer(values.at("seed"),"seed");
      if(values.count("failure-policy")) options.failure_policy=values.at("failure-policy");
      if(options.failure_policy!="record" && options.failure_policy!="strict")
        throw std::invalid_argument("--failure-policy must be record or strict");
      auto result=fof::run_experiments(options,fof::SolverOptions{});
      summary(command,result.status,output,result.n_attempted,result.n_success,result.n_failed);
      return result.exit_code;
    }

    values=merge_config(values);
    const auto options=solver_options(values);
    std::optional<double> speed;
    if(values.count("speed-prior")) {
      speed=real(values.at("speed-prior"),"speed-prior");
      if(!(*speed>0)) throw std::invalid_argument("--speed-prior must be positive");
    }
    fof::ensure_empty_output_directory(output);
    if(command=="solve") {
      const auto observations=fof::read_observations(required(values,"input"));
      auto result=fof::solve(observations,options);
      fof::write_single_run(output,observations,result,options,speed);
      if(!result.success()) std::cerr << result.status << ": " << result.message << '\n';
      summary(command,result.status,output,1,result.success()?1:0,result.success()?0:1);
      return estimate_exit(result);
    }

    fof::SceneConfig scene;
    if(options.model=="rotation-only") scene.translation.setZero();
    if(values.count("translation")) scene.translation=vector3(values.at("translation"),"translation");
    if(values.count("rotation")) scene.rotation=vector3(values.at("rotation"),"rotation");
    if(values.count("view-center")) scene.view_center=vector3(values.at("view-center"),"view-center");
    if(values.count("points")) scene.points=count(values.at("points"),"points");
    if(values.count("distance-min")) scene.rho_min=real(values.at("distance-min"),"distance-min");
    if(values.count("distance-max")) scene.rho_max=real(values.at("distance-max"),"distance-max");
    if(values.count("fov-deg")) scene.fov_deg=real(values.at("fov-deg"),"fov-deg");
    if(values.count("noise-relative")) scene.noise_relative=real(values.at("noise-relative"),"noise-relative");
    if(options.model=="rotation-only" && !scene.translation.isZero(0.0))
      throw std::invalid_argument("rotation-only simulation requires zero translation");
    const auto seed=values.count("seed")?integer(values.at("seed"),"seed"):19870601ULL;
    auto sample=fof::generate_sample(scene,fof::derive_seed(seed,0,0,0,0),
                                    fof::derive_seed(seed,0,0,0,1));
    auto result=fof::solve(sample.observations,options);
    fof::write_single_run(output,sample.observations,result,options,speed,&sample);
    if(!result.success()) std::cerr << result.status << ": " << result.message << '\n';
    summary(command,result.status,output,1,result.success()?1:0,result.success()?0:1);
    return estimate_exit(result);
  } catch(const fof::IoError& e) {
    std::cerr << "I/O error: " << e.what() << '\n';
    summary(command,"IoError",output,0,0,0);return 3;
  } catch(const std::filesystem::filesystem_error& e) {
    std::cerr << "Filesystem error: " << e.what() << '\n';
    summary(command,"IoError",output,0,0,0);return 3;
  } catch(const std::invalid_argument& e) {
    std::cerr << "Input error: " << e.what() << '\n';
    summary(command,"InvalidArguments",output,0,0,0);return 2;
  } catch(const std::exception& e) {
    std::cerr << "Unexpected error: " << e.what() << '\n';
    summary(command,"InternalError",output,0,0,0);return 70;
  }
}
