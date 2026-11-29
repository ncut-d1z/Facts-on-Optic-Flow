#include "fof/io.hpp"
#include "fof/experiments.hpp"
#include <Eigen/Geometry>
#include <algorithm>
#include <charconv>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <locale>
#include <set>
#include <sstream>
#include <system_error>
#if __has_include("fof/build_info.hpp")
#include "fof/build_info.hpp"
#define FOF_HAVE_BUILD_INFO 1
#endif

namespace fof {
namespace {
std::string trim(std::string s) {
  const auto first=s.find_first_not_of(" \t\r\n");
  if(first==std::string::npos) return {};
  return s.substr(first,s.find_last_not_of(" \t\r\n")-first+1);
}
std::string ini_value(std::string s) {
  std::replace(s.begin(),s.end(),'\n',' ');
  std::replace(s.begin(),s.end(),'\r',' ');
  return s;
}
std::vector<std::vector<std::string>> read_csv(std::istream& input) {
  std::vector<std::vector<std::string>> rows;
  std::vector<std::string> row;
  std::string field;
  bool quoted=false,closed=false,touched=false;
  char c;
  while(input.get(c)) {
    touched=true;
    if(quoted) {
      if(c=='"') {
        if(input.peek()=='"') {input.get(c);field+='"';}
        else {quoted=false;closed=true;}
      } else field+=c;
      continue;
    }
    if(c=='"') {
      if(closed || !field.empty()) throw std::invalid_argument("invalid CSV quoting");
      quoted=true;
    } else if(c==',' || c=='\n' || c=='\r') {
      row.push_back(field);field.clear();closed=false;
      if(c!=',') {
        if(c=='\r' && input.peek()=='\n') input.get(c);
        rows.push_back(row);row.clear();touched=false;
      }
    } else {
      if(closed) throw std::invalid_argument("unexpected character after CSV quote");
      field+=c;
    }
  }
  if(input.bad()) throw IoError("failed while reading CSV");
  if(quoted) throw std::invalid_argument("unterminated CSV quote");
  if(touched || !row.empty() || !field.empty()) {row.push_back(field);rows.push_back(row);}
  return rows;
}
double parse_finite(const std::string& text) {
  const std::string clean=trim(text);
  if(clean.empty()) throw std::invalid_argument("empty numeric observation");
  std::istringstream stream(clean);stream.imbue(std::locale::classic());
  double value=0;stream>>value;
  if(!stream || !stream.eof() || !std::isfinite(value))
    throw std::invalid_argument("invalid finite observation number: "+clean);
  return value;
}
std::uint64_t parse_id(const std::string& text) {
  const std::string clean=trim(text);
  std::uint64_t id=0;
  const auto parsed=std::from_chars(clean.data(),clean.data()+clean.size(),id);
  if(clean.empty() || parsed.ec!=std::errc() || parsed.ptr!=clean.data()+clean.size())
    throw std::invalid_argument("invalid unsigned point id");
  return id;
}
std::string vec_csv(const Vec3& v,bool available=true) {
  if(!available) return ",,";
  return number(v.x())+","+number(v.y())+","+number(v.z());
}
void solver_ini(std::ostream& out,const std::string& section,const SolverOptions& o) {
  out<<'['<<section<<"]\nmodel="<<o.model<<"\ninit="<<o.init
    <<"\nmax_iterations="<<o.max_iterations<<"\nstable_iterations="<<o.stable_iterations
    <<"\nobjective_tolerance="<<number(o.objective_tolerance)
    <<"\nstep_tolerance="<<number(o.step_tolerance)
    <<"\nstationarity_tolerance="<<number(o.stationarity_tolerance)
    <<"\ngeometry_rcond_min="<<number(o.geometry_rcond_min)
    <<"\ninit_gap_min="<<number(o.init_gap_min)<<"\nnear_pole_min="<<number(o.near_pole_min)
    <<"\nunit_tolerance="<<number(o.unit_tolerance)<<"\ntangent_tolerance="<<number(o.tangent_tolerance)
    <<"\nrecord_trace="<<(o.record_trace?"true":"false")<<"\n\n";
}
void write_contents(const std::filesystem::path& dir,const ObservationSet& observations,
                    const Estimate& estimate,const SolverOptions& options,
                    std::optional<double> speed_prior,const Sample* sample,bool sparse) {
  std::ostringstream obs;obs<<"id,d_x,d_y,d_z,p_x,p_y,p_z\n";
  for(const auto& o:observations) obs<<o.id<<','<<vec_csv(o.d)<<','<<vec_csv(o.p)<<'\n';
  atomic_write_text(dir/"observations.csv",obs.str());
  const auto& d=estimate.diagnostics;
  std::ostringstream est;
  est<<"schema_version,solver_status,orientation_status,t_x,t_y,t_z,R_x,R_y,R_z,fit_mse_raw,fit_mse_status,fit_mse_work,flow_scale,iterations,stationarity,positive_mu_fraction,candidate_only,R_work_x,R_work_y,R_work_z\n"
    <<schema_version<<','<<csv_quote(estimate.status)<<','<<csv_quote(estimate.orientation_status)<<','
    <<vec_csv(estimate.t,estimate.t_available)<<','<<vec_csv(estimate.R,estimate.rotation_available)<<','
    <<number(d.fit_mse_raw)<<','<<csv_quote(d.fit_mse_status)<<','
    <<(d.fit_mse_status!="NotAvailable"?number(d.fit_mse_work):"")<<','
    <<number(d.flow_scale)<<','<<estimate.iterations<<','
    <<(d.fit_mse_status!="NotAvailable"?number(d.stationarity):"")<<','
    <<(!estimate.mu_work.empty()?number(estimate.positive_mu_fraction):"")<<','<<(estimate.success()?"false":"true")<<','
    <<vec_csv(estimate.R_work,d.flow_scale>0 || estimate.status=="RotationOnlySolved")<<'\n';
  atomic_write_text(dir/"estimate.csv",est.str());
  std::ostringstream features;
  features<<"id,mu_est,mu_status,rho_calibrated,rho_status,p_hat_x,p_hat_y,p_hat_z,residual_norm,mu_work\n";
  long double mu_energy=0;
  for(double mu:estimate.mu) mu_energy+=static_cast<long double>(mu)*mu;
  const long double threshold=estimate.mu.empty()?0:
    64*std::numeric_limits<double>::epsilon()*std::sqrt(mu_energy/estimate.mu.size());
  for(std::size_t i=0;i<observations.size();++i) {
    const auto& o=observations[i];
    const bool have_mu=i<estimate.mu.size() && std::isfinite(estimate.mu[i]);
    const bool rotation_only=options.model=="rotation-only";
    const std::string mu_status=i<estimate.mu_status.size()?estimate.mu_status[i]:
      (rotation_only?"NotApplicable":(estimate.success()?"Unavailable":"CandidateOnly"));
    std::optional<double> rho;
    std::string rho_status="NotCalibrated";
    if(rotation_only) rho_status="NotApplicable";
    else if(!estimate.success()) rho_status="CandidateOnly";
    else if(estimate.orientation_status!="Resolved") rho_status="UndefinedOrientation";
    else if(speed_prior) {
      if(have_mu && estimate.mu[i]>threshold) {
        const long double value=static_cast<long double>(*speed_prior)/estimate.mu[i];
        const double converted=static_cast<double>(value);
        if(std::isfinite(converted) && converted>0) {rho=converted;rho_status="CalibratedFromSpeedPrior";}
        else rho_status="NumericRange";
      } else rho_status="NonpositiveOrNearZeroNearness";
    }
    Vec3 prediction=Vec3::Zero();bool have_prediction=false;
    if(estimate.rotation_available && (rotation_only || (have_mu && estimate.t_available))) {
      prediction=-estimate.R.cross(o.d);
      if(!rotation_only) prediction-=estimate.mu[i]*(estimate.t-o.d.dot(estimate.t)*o.d);
      have_prediction=prediction.allFinite();
    }
    features<<o.id<<','<<(have_mu?number(estimate.mu[i]):"")<<','<<csv_quote(mu_status)<<','
      <<number(rho)<<','<<rho_status<<','<<vec_csv(prediction,have_prediction)<<','
      <<(have_prediction?number((o.p-prediction).stableNorm()):"")<<','
      <<(i<estimate.mu_work.size()?number(estimate.mu_work[i]):"")<<'\n';
  }
  atomic_write_text(dir/"features.csv",features.str());
  std::ostringstream trace;
  trace<<"iteration,objective_work,e_E,e_t,e_R,e_mu,e_g\n";
  for(std::size_t i=0;i<estimate.trace.size();++i) {
    const auto& t=estimate.trace[i];
    if(sparse && i!=0 && i+1!=estimate.trace.size() && t.iteration%100!=0) continue;
    trace<<t.iteration<<','<<number(t.objective_work)<<','<<number(t.e_E)<<','<<number(t.e_t)<<','
      <<number(t.e_R)<<','<<number(t.e_mu)<<','<<number(t.e_g)<<'\n';
  }
  atomic_write_text(dir/"iterations.csv",trace.str());
  Metrics metrics;
  if(sample) metrics=evaluate(*sample,estimate);
  else metrics.emplace("fit_mse_raw",Metric{"fit_mse_raw",d.fit_mse_raw,"s^-2",d.fit_mse_status});
  std::ostringstream metric_text;metric_text<<"metric,value,unit,metric_status\n";
  for(const auto& item:metrics) metric_text<<item.first<<','<<number(item.second.value)<<','
    <<csv_quote(item.second.unit)<<','<<csv_quote(item.second.status)<<'\n';
  atomic_write_text(dir/"metrics.csv",metric_text.str());
  std::ostringstream status;
  status<<"[run]\nschema_version="<<schema_version<<"\nsolver_status="<<estimate.status
    <<"\norientation_status="<<estimate.orientation_status<<"\nmessage="<<ini_value(estimate.message)
    <<"\ncandidate_only="<<(estimate.success()?"false":"true")
    <<"\ntrace_policy="<<(!options.record_trace?"final_only":(sparse?"first_every100_final":"full"))<<"\n\n";
  solver_ini(status,"solver_requested",options);
  solver_ini(status,"solver_effective",d.effective_options);
  status<<"[diagnostics]\nflow_scale="<<number(d.flow_scale)<<"\nfit_mse_work="<<(d.fit_mse_status!="NotAvailable"?number(d.fit_mse_work):"")
    <<"\nfit_mse_raw="<<number(d.fit_mse_raw)<<"\nfit_mse_status="<<d.fit_mse_status
    <<"\nstationarity="<<(d.fit_mse_status!="NotAvailable"?number(d.stationarity):"")<<"\ngeometry_rcond="<<number(d.geometry_rcond)
    <<"\ninit_gap="<<number(d.init_gap)<<"\nmin_nearness_denominator="<<number(d.min_nearness_denominator)
    <<"\ncorrected_d_count="<<d.corrected_d_count<<"\ncorrected_p_count="<<d.corrected_p_count
    <<"\nmax_d_correction="<<number(d.max_d_correction)<<"\nmax_p_correction="<<number(d.max_p_correction)
    <<"\nbad_point_id="<<(d.bad_point_id?std::to_string(*d.bad_point_id):"")<<"\n";
  for(int k=0;k<3;++k) status<<"h_eigenvalue_"<<k<<'='<<number(d.h_eigenvalues[k])<<'\n'
    <<"m_eigenvalue_"<<k<<'='<<number(d.m_eigenvalues[k])<<'\n';
  status<<"\n[scale]\nspeed_prior="<<number(speed_prior)<<"\nsource="
    <<(speed_prior?"external_cli":"none")<<"\n\n"<<environment_ini();
  if(sample) {
    std::ostringstream truth;
    truth<<"id,rho_true,mu_true,p_true_x,p_true_y,p_true_z,rho_status\n";
    for(const auto& f:sample->truth.features) truth<<f.id<<','<<(f.rho>0?number(f.rho):"")<<','
      <<number(f.mu)<<','<<vec_csv(f.p)<<','<<(f.rho>0?"Valid":"NotApplicable")<<'\n';
    atomic_write_text(dir/"truth_features.csv",truth.str());
    std::ostringstream motion;motion<<"[truth]\n";
    for(int k=0;k<3;++k) motion<<"T_"<<"xyz"[k]<<'='<<number(sample->truth.translation[k])<<'\n'
      <<"R_"<<"xyz"[k]<<'='<<number(sample->truth.rotation[k])<<'\n';
    motion<<"coordinate_frame=observer_right_handed\ntranslation_unit=length_unit/s\nrotation_unit=rad/s\n";
    atomic_write_text(dir/"truth_motion.ini",motion.str());
    const auto& c=sample->config;
    status<<"\n[sample]\nscene_seed="<<sample->scene_seed<<"\nnoise_seed="<<sample->noise_seed
      <<"\npoints="<<c.points<<"\nrho_min="<<number(c.rho_min)<<"\nrho_max="<<number(c.rho_max)
      <<"\nfov_deg="<<number(c.fov_deg)<<"\nview_center="<<vec_csv(c.view_center)
      <<"\nnoise_relative_requested="<<number(sample->noise_relative_requested)
      <<"\nnoise_relative_realized="<<number(sample->noise_relative_realized)<<'\n';
  }
  atomic_write_text(dir/"status.ini",status.str());
}
} // namespace

std::string number(double value) {
  if(!std::isfinite(value)) return {};
  std::ostringstream out;out.imbue(std::locale::classic());
  out<<std::setprecision(std::numeric_limits<double>::max_digits10)<<value;return out.str();
}
std::string number(const std::optional<double>& value) {return value?number(*value):std::string{};}
std::string csv_quote(const std::string& value) {
  if(value.find_first_of(",\"\r\n")==std::string::npos) return value;
  std::string result="\"";
  for(char c:value) {result+=c;if(c=='"') result+='"';}
  return result+'"';
}
std::map<std::string,std::string> read_ini(const std::filesystem::path& path) {
  std::ifstream input(path);if(!input) throw IoError("cannot open INI: "+path.string());
  std::map<std::string,std::string> result;
  std::set<std::string> sections;
  std::string section,line;std::size_t lineno=0;
  while(std::getline(input,line)) {
    ++lineno;line=trim(line);if(line.empty() || line.front()=='#') continue;
    if(line.front()=='[') {
      if(line.size()<3 || line.back()!=']') throw std::invalid_argument("invalid INI section at line "+std::to_string(lineno));
      section=trim(line.substr(1,line.size()-2));
      if(section.empty() || section.find_first_of("[]=.\r\n")!=std::string::npos || !sections.insert(section).second)
        throw std::invalid_argument("invalid or repeated INI section: "+section);
      continue;
    }
    const auto equal=line.find('=');
    if(section.empty() || equal==std::string::npos) throw std::invalid_argument("INI requires [section] and key=value");
    const auto key=trim(line.substr(0,equal));const auto value=trim(line.substr(equal+1));
    if(key.empty() || key.find_first_of("[] .\t")!=std::string::npos)
      throw std::invalid_argument("invalid INI key");
    if(!result.emplace(section+'.'+key,value).second) throw std::invalid_argument("duplicate INI key: "+section+'.'+key);
  }
  if(input.bad()) throw IoError("failed while reading INI: "+path.string());
  return result;
}
ObservationSet read_observations(const std::filesystem::path& path) {
  std::ifstream input(path,std::ios::binary);if(!input) throw IoError("cannot open observations: "+path.string());
  auto rows=read_csv(input);
  const std::vector<std::string> header={"id","d_x","d_y","d_z","p_x","p_y","p_z"};
  if(rows.empty() || rows.front()!=header) throw std::invalid_argument("observation CSV header must be id,d_x,d_y,d_z,p_x,p_y,p_z");
  ObservationSet observations;observations.reserve(rows.size()-1);std::set<std::uint64_t> ids;
  for(std::size_t i=1;i<rows.size();++i) {
    if(rows[i].size()!=header.size()) throw std::invalid_argument("incorrect column count in observation CSV");
    Observation o;o.id=parse_id(rows[i][0]);
    if(!ids.insert(o.id).second) throw std::invalid_argument("duplicate point id in observation CSV");
    for(int k=0;k<3;++k) {o.d[k]=parse_finite(rows[i][1+k]);o.p[k]=parse_finite(rows[i][4+k]);}
    observations.push_back(o);
  }
  if(observations.empty()) throw std::invalid_argument("empty observation set");
  return observations;
}
void ensure_empty_output_directory(const std::filesystem::path& path) {
  if(path.empty()) throw std::invalid_argument("output directory is required");
  try {
    if(std::filesystem::exists(path)) {
      if(!std::filesystem::is_directory(path) || !std::filesystem::is_empty(path))
        throw IoError("output directory already contains data: "+path.string());
    } else std::filesystem::create_directories(path);
  } catch(const std::filesystem::filesystem_error& error) {throw IoError(error.what());}
}
void atomic_write_text(const std::filesystem::path& path,const std::string& text) {
  const auto temporary=std::filesystem::path(path.string()+".tmp");
  try {
    if(!path.parent_path().empty()) std::filesystem::create_directories(path.parent_path());
    if(std::filesystem::exists(temporary)) throw IoError("unfinished temporary output exists: "+temporary.string());
    std::ofstream output(temporary,std::ios::binary|std::ios::trunc);
    if(!output) throw IoError("cannot create output: "+temporary.string());
    output.write(text.data(),static_cast<std::streamsize>(text.size()));output.flush();
    if(!output) throw IoError("failed writing output: "+temporary.string());
    output.close();if(!output) throw IoError("failed closing output: "+temporary.string());
    std::filesystem::rename(temporary,path);
  } catch(const std::filesystem::filesystem_error& error) {throw IoError(error.what());}
}
std::string environment_ini() {
  std::ostringstream out;out<<"[environment]\n";
#ifdef FOF_HAVE_BUILD_INFO
  out<<"project_version="<<build_info::project_version<<"\nsource_revision="<<build_info::source_revision
    <<"\nsource_dirty="<<build_info::source_dirty<<"\ncompiler="<<build_info::compiler
    <<"\nbuild_type="<<build_info::build_type<<"\ncmake_version="<<build_info::cmake_version
    <<"\nsystem="<<build_info::system<<'\n';
#else
  out<<"project_version=unconfigured\nsource_revision=unknown\nsource_dirty=unknown\ncompiler="<<__VERSION__<<"\nbuild_type=unknown\ncmake_version=unknown\nsystem=unknown\n";
#endif
  out<<"cpp_standard="<<__cplusplus<<'\n';return out.str();
}
void write_single_run(const std::filesystem::path& output_dir,const ObservationSet& observations,
                      const Estimate& estimate,const SolverOptions& solver_options,
                      std::optional<double> speed_prior,const Sample* sample,bool sparse_trace) {
  if(speed_prior && (!std::isfinite(*speed_prior) || *speed_prior<=0))
    throw std::invalid_argument("speed prior must be finite and positive");
  if(sample && sample->observations.size()!=observations.size())
    throw std::invalid_argument("sample does not match written observations");
  ensure_empty_output_directory(output_dir);
  const auto staging=std::filesystem::path(output_dir.string()+".partial");
  try {
    if(std::filesystem::exists(staging)) throw IoError("unfinished run already exists: "+staging.string());
    std::filesystem::create_directories(staging);
    write_contents(staging,observations,estimate,solver_options,speed_prior,sample,sparse_trace);
    std::filesystem::remove(output_dir); // Only the verified empty destination.
    std::filesystem::rename(staging,output_dir);
  } catch(const std::filesystem::filesystem_error& error) {throw IoError(error.what());}
}
} // namespace fof
