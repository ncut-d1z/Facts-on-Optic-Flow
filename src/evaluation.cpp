#include "fof/experiments.hpp"
#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace fof {
namespace {
long double norm2(const Vec3& a) {
  long double value=0;
  for (int k=0;k<3;++k) value+=static_cast<long double>(a[k])*a[k];
  return value;
}
long double error2(const Vec3& a,const Vec3& b) {
  long double value=0;
  for(int k=0;k<3;++k) {
    const long double d=static_cast<long double>(a[k])-b[k];
    value+=d*d;
  }
  return value;
}
void assign(Metrics& metrics,const std::string& name,long double value,
            const std::string& status="Valid") {
  auto& metric=metrics.at(name);
  const double converted=static_cast<double>(value);
  if (!std::isfinite(value) || !std::isfinite(converted) || (value!=0 && converted==0)) {
    metric.value.reset(); metric.status="NumericRange";
  } else { metric.value=converted; metric.status=status; }
}
void mark(Metrics& metrics,const std::vector<std::string>& names,
          const std::string& status) {
  for(const auto& name:names) {metrics.at(name).value.reset();metrics.at(name).status=status;}
}
}

const std::vector<std::pair<std::string,std::string>>& metric_schema() {
  static const std::vector<std::pair<std::string,std::string>> schema={
    {"fit_mse_raw","s^-2"},{"fit_rms_relative_pct","%"},
    {"translation_angle_deg","deg"},{"translation_axis_angle_deg","deg"},
    {"translation_vector_error_pct","%"},{"rotation_vector_error_pct","%"},
    {"rotation_abs_error_rad_s","rad/s"},{"rotation_modulus_error_pct","%"},
    {"rotation_axis_angle_deg","deg"},{"paper_nearness_scatter_pct","%"},
    {"paper_nearness_correlation_pct","%"},{"nearness_relative_rmse_pct","%"},
    {"nearness_ratio_mean","ratio"},{"negative_mu_count","count"},
    {"near_zero_mu_count","count"}};
  return schema;
}

Metrics evaluate(const Sample& sample,const Estimate& estimate) {
  Metrics metrics;
  for(const auto& item:metric_schema())
    metrics.emplace(item.first,Metric{item.first,std::nullopt,item.second,
      estimate.success()?"NotApplicable":"NotEvaluatedSolverFailure"});
  if(!estimate.success()) return metrics;
  const auto count=sample.observations.size();
  if(count==0 || sample.truth.features.size()!=count)
    throw std::invalid_argument("evaluation requires aligned observations and truth");
  long double true_flow_energy=0;
  for(std::size_t i=0;i<count;++i) {
    if(sample.observations[i].id!=sample.truth.features[i].id)
      throw std::invalid_argument("evaluation truth ids are not aligned");
    true_flow_energy+=norm2(sample.truth.features[i].p);
  }
  if(estimate.diagnostics.fit_mse_raw)
    assign(metrics,"fit_mse_raw",*estimate.diagnostics.fit_mse_raw);
  else metrics.at("fit_mse_raw").status=estimate.diagnostics.fit_mse_status;
  if(true_flow_energy>0) {
    const long double true_rms=std::sqrt(true_flow_energy/count);
    assign(metrics,"fit_rms_relative_pct",100*
      std::sqrt(static_cast<long double>(estimate.diagnostics.fit_mse_work))*
      static_cast<long double>(estimate.diagnostics.flow_scale)/true_rms);
  } else metrics.at("fit_rms_relative_pct").status="UndefinedDenominator";

  const long double speed=std::sqrt(norm2(sample.truth.translation));
  const long double rotation=std::sqrt(norm2(sample.truth.rotation));
  if(estimate.rotation_available) {
    const long double err=std::sqrt(error2(estimate.R,sample.truth.rotation));
    assign(metrics,"rotation_abs_error_rad_s",err);
    if(rotation>0) {
      assign(metrics,"rotation_vector_error_pct",100*err/rotation);
      const long double est_rotation=std::sqrt(norm2(estimate.R));
      assign(metrics,"rotation_modulus_error_pct",100*std::abs(est_rotation-rotation)/rotation);
      if(est_rotation>0) {
        const Vec3 r=sample.truth.rotation/static_cast<double>(rotation);
        const Vec3 re=estimate.R/static_cast<double>(est_rotation);
        assign(metrics,"rotation_axis_angle_deg",std::atan2(re.cross(r).stableNorm(),
          re.dot(r))*180/pi);
      } else metrics.at("rotation_axis_angle_deg").status="UndefinedZeroAxis";
    }
  }
  if(speed>0 && estimate.t_available) {
    const Vec3 t=sample.truth.translation/static_cast<double>(speed);
    const double cosine=std::clamp(estimate.t.dot(t),-1.0,1.0);
    assign(metrics,"translation_axis_angle_deg",std::atan2(
      estimate.t.cross(t).stableNorm(),std::abs(cosine))*180/pi);
    if(estimate.orientation_status=="Resolved") {
      assign(metrics,"translation_angle_deg",std::atan2(
        estimate.t.cross(t).stableNorm(),cosine)*180/pi);
      assign(metrics,"translation_vector_error_pct",100*std::sqrt(error2(estimate.t,t)));
    } else mark(metrics,{"translation_angle_deg","translation_vector_error_pct"},"UndefinedOrientation");
  }
  const std::vector<std::string> nearness_metrics={"paper_nearness_scatter_pct",
    "paper_nearness_correlation_pct","nearness_relative_rmse_pct","nearness_ratio_mean"};
  if(speed==0 || estimate.status=="RotationOnlySolved") return metrics;
  if(estimate.mu.size()!=count) {
    mark(metrics,nearness_metrics,"UndefinedEstimate"); return metrics;
  }
  long double mean_true=0,mean_est=0,est_energy=0;
  const long double true_origin=sample.truth.features.front().mu;
  const long double estimate_origin=estimate.mu.front();
  std::size_t negative_count=0;
  for(std::size_t i=0;i<count;++i) {
    if(!std::isfinite(estimate.mu[i]) || !std::isfinite(sample.truth.features[i].mu)) {
      mark(metrics,nearness_metrics,"NumericRange"); return metrics;
    }
    mean_true+=static_cast<long double>(sample.truth.features[i].mu)-true_origin;
    mean_est+=static_cast<long double>(estimate.mu[i])-estimate_origin;
    est_energy+=static_cast<long double>(estimate.mu[i])*estimate.mu[i];
    if(estimate.mu[i]<0) ++negative_count;
  }
  const long double est_rms=std::sqrt(est_energy/count);
  const long double near_zero=64*std::numeric_limits<double>::epsilon()*est_rms;
  std::size_t near_zero_count=0;
  for(double mu:estimate.mu) if(std::abs(static_cast<long double>(mu))<=near_zero) ++near_zero_count;
  assign(metrics,"negative_mu_count",negative_count);
  assign(metrics,"near_zero_mu_count",near_zero_count);
  if(estimate.orientation_status!="Resolved") {
    mark(metrics,nearness_metrics,"UndefinedOrientation"); return metrics;
  }
  mean_true=true_origin+mean_true/count;
  mean_est=estimate_origin+mean_est/count;
  long double variance_true=0,variance_est=0,covariance=0,relative_error_energy=0;
  bool true_positive=true;
  for(std::size_t i=0;i<count;++i) {
    const long double mt=sample.truth.features[i].mu,me=estimate.mu[i];
    const long double dt=mt-mean_true,de=me-mean_est;
    variance_true+=dt*dt;variance_est+=de*de;covariance+=dt*de;
    if(mt<=0) true_positive=false;
    else {const long double err=(me-mt)/mt;relative_error_energy+=err*err;}
  }
  if(variance_true>0 && variance_est>0) {
    long double correlation=covariance/std::sqrt(variance_true)/std::sqrt(variance_est);
    if(std::abs(correlation)<=1+64*std::numeric_limits<double>::epsilon())
      assign(metrics,"paper_nearness_correlation_pct",100*std::clamp(correlation,-1.0L,1.0L));
    else metrics.at("paper_nearness_correlation_pct").status="NumericRange";
  } else metrics.at("paper_nearness_correlation_pct").status="UndefinedVariance";
  if(true_positive) assign(metrics,"nearness_relative_rmse_pct",100*std::sqrt(relative_error_energy/count));
  else metrics.at("nearness_relative_rmse_pct").status="NotApplicable";
  if(near_zero_count) {
    mark(metrics,{"paper_nearness_scatter_pct","nearness_ratio_mean"},"UndefinedDenominator");
    return metrics;
  }
  std::vector<long double> ratios;ratios.reserve(count);
  long double mean_ratio=0,ratio_energy=0;
  const long double ratio_origin=static_cast<long double>(sample.truth.features.front().mu)/estimate.mu.front();
  for(std::size_t i=0;i<count;++i) {
    const long double ratio=static_cast<long double>(sample.truth.features[i].mu)/estimate.mu[i];
    if(!std::isfinite(ratio) || std::abs(ratio)>std::numeric_limits<double>::max()) {
      mark(metrics,{"paper_nearness_scatter_pct","nearness_ratio_mean"},"NumericRange"); return metrics;
    }
    ratios.push_back(ratio);mean_ratio+=ratio-ratio_origin;ratio_energy+=ratio*ratio;
  }
  mean_ratio=ratio_origin+mean_ratio/count;
  assign(metrics,"nearness_ratio_mean",mean_ratio,mean_ratio<0?"NonphysicalRatio":"Valid");
  if(std::abs(mean_ratio)<=64*std::numeric_limits<double>::epsilon()*std::sqrt(ratio_energy/count))
    metrics.at("paper_nearness_scatter_pct").status="UndefinedDenominator";
  else {
    long double variance=0;
    for(long double ratio:ratios) {const auto d=ratio-mean_ratio;variance+=d*d;}
    assign(metrics,"paper_nearness_scatter_pct",100*std::sqrt(variance/count)/mean_ratio,
      mean_ratio<0?"NonphysicalRatio":"Valid");
  }
  return metrics;
}
} // namespace fof
