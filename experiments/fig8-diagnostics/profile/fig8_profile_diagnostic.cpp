#include <Eigen/Core>
#include <Eigen/Geometry>
#include <Eigen/SVD>
#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

using V=Eigen::Vector3d;
using M32=Eigen::Matrix<double,3,2>;
using Row=std::map<std::string,std::string>;
constexpr double pi=3.14159265358979323846;

std::vector<std::string> split(const std::string& s) {
  std::vector<std::string> out; std::stringstream ss(s); std::string f;
  while(std::getline(ss,f,',')) out.push_back(f);
  if(!s.empty() && s.back()==',') out.push_back("");
  return out;
}
std::vector<Row> csv(const std::filesystem::path& p) {
  std::ifstream in(p);if(!in) throw std::runtime_error("Cannot open "+p.string());
  std::string line;std::getline(in,line);auto h=split(line);std::vector<Row> out;
  while(std::getline(in,line)) {
    if(line.empty()) continue;
    auto v=split(line);if(v.size()!=h.size()) throw std::runtime_error("Bad CSV "+p.string());
    Row r;for(std::size_t i=0;i<h.size();++i) r[h[i]]=v[i];out.push_back(r);
  }
  return out;
}
double get(const Row& r,const std::string& k) {return std::stod(r.at(k));}
V vec(const Row& r,const std::string& p) {return V(get(r,p+"x"),get(r,p+"y"),get(r,p+"z"));}
struct Obs {V d,p;};
struct Fixture {std::vector<Obs> obs;V t,R;Eigen::VectorXd mu,mu_true;double flow_scale;};
Fixture load(const std::filesystem::path& p) {
  Fixture x;const auto e=csv(p/"estimate.csv").at(0);x.t=vec(e,"t_");x.R=vec(e,"R_work_");
  x.flow_scale=get(e,"flow_scale");
  const auto o=csv(p/"observations.csv"), f=csv(p/"features.csv"), tr=csv(p/"truth_features.csv");
  x.mu.resize(o.size());x.mu_true.resize(o.size());
  for(std::size_t i=0;i<o.size();++i) {
    V d=vec(o[i],"d_");d/=d.stableNorm(); V p0=vec(o[i],"p_");
    const double m=p0.cwiseAbs().maxCoeff();V p=p0;
    if(m!=0) {const V ps=p0/m;p=m*(ps-d.dot(ps)*d);}
    p/=x.flow_scale;x.obs.push_back({d,p});x.mu[i]=get(f[i],"mu_work");
    x.mu_true[i]=get(tr[i],"mu_true")/x.flow_scale;
  }
  x.t.normalize();return x;
}
M32 basis(const V& t) {
  Eigen::Index k; t.cwiseAbs().minCoeff(&k);V u=V::Zero();u[k]=1;u-=t.dot(u)*t;u.normalize();
  M32 b;b.col(0)=u;b.col(1)=t.cross(u);return b;
}
V expmap(const V& t,const M32& b,const Eigen::Vector2d& z) {
  const double a=z.norm();if(a==0) return t;return std::cos(a)*t+(std::sin(a)/a)*(b*z);
}
struct Eval {double f,gm,gr,gt,gt_scaled,qmin;Eigen::Vector2d tangent_gradient;};
Eval evaluate(const Fixture& x,const V& t,const V& R,const Eigen::VectorXd& mu) {
  double f=0,gm2=0,qmin=1;V gr=V::Zero(),gt=V::Zero();
  for(std::size_t i=0;i<x.obs.size();++i) {
    const auto& o=x.obs[i];const V a=t-t.dot(o.d)*o.d;const V r=o.p+mu[i]*a+R.cross(o.d);
    f+=r.squaredNorm();gm2+=std::pow(a.dot(r),2);gr+=o.d.cross(r);gt+=mu[i]*r;qmin=std::min(qmin,a.squaredNorm());
  }
  const double n=x.obs.size();f/=n;gm2/=n;gr/=n;gt/=n;gt-=t.dot(gt)*t;
  const double murms=mu.norm()/std::sqrt(n);
  return {f,std::sqrt(gm2),gr.norm(),gt.norm(),gt.norm()/std::max(1.0,murms),qmin,2*basis(t).transpose()*gt};
}
struct Profile {V R;Eigen::VectorXd mu;Eval eval;double B_rcond;};
double nuisance_contraction(const Fixture& x,const V& t) {
  Eigen::Matrix3d H=Eigen::Matrix3d::Zero(),P=Eigen::Matrix3d::Zero();
  for(const auto& o:x.obs) {
    const V v=o.d.cross(t);const V e=v/v.norm();
    H+=Eigen::Matrix3d::Identity()-o.d*o.d.transpose();P+=e*e.transpose();
  }
  const Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::Matrix3d> eigen(P,H);
  return eigen.eigenvalues()[2];
}
Profile profile(const Fixture& x,const V& t) {
  const auto n=x.obs.size();Eigen::MatrixXd B(n,3);Eigen::VectorXd c(n);
  for(std::size_t i=0;i<n;++i) {
    const auto& o=x.obs[i];const double q=o.d.cross(t).squaredNorm();if(q<1e-18) throw std::runtime_error("Profile pole");
    const V e=o.d.cross(t)/std::sqrt(q);B.row(i)=o.d.cross(e).transpose();c[i]=e.dot(o.p);
  }
  Eigen::JacobiSVD<Eigen::MatrixXd> svd(B,Eigen::ComputeThinU|Eigen::ComputeThinV);
  const V R=svd.solve(-c);Eigen::VectorXd mu(n);
  for(std::size_t i=0;i<n;++i) {
    const auto& o=x.obs[i];const V a=t-t.dot(o.d)*o.d;
    mu[i]=-a.dot(o.p+R.cross(o.d))/a.squaredNorm();
  }
  return {R,mu,evaluate(x,t,R,mu),svd.singularValues()[2]/svd.singularValues()[0]};
}
int main(int argc,char** argv) {
  if(argc!=3) return 2;
  const std::filesystem::path input=argv[1], output=argv[2];
  std::filesystem::create_directories(output);
  std::ofstream summary(output/"summary.csv"), hessian(output/"hessian.csv"), paths(output/"great_circle.csv"), init(output/"initialization.csv"), slow(output/"slow_modes.csv");
  summary<<std::setprecision(17);hessian<<std::setprecision(17);paths<<std::setprecision(17);init<<std::setprecision(17);
  summary<<"trial,stored_f,profile_f,true_f,profile_true_t_f,profile_R_relative_diff,profile_mu_relative_rms_diff,g_mu_rms,g_R_norm,g_t_norm,g_t_scaled,profile_gradient_norm,profile_B_rcond,min_q,nearest_pole_deg,rotation_error_work,negative_mu_count\n";
  hessian<<"trial,h_rad,f,fd_grad_x,fd_grad_y,analytic_grad_x,analytic_grad_y,H11,H12,H22,lambda_min,lambda_max,min_ring_delta,max_ring_delta\n";
  paths<<"trial,path_fraction,angle_from_saved_axis_deg,profile_f\n";
  init<<"trial,init_axis_center_angle_deg,init_axis_truth_angle_deg,final_axis_center_angle_deg,init_to_final_axis_angle_deg,init_original_f,init_profile_f,init_rotation_norm_work,init_mu_rms_work,final_mu_rms_work,init_lambda0,init_lambda1,init_lambda2,contraction_true_t,contraction_init_t,contraction_final_t,rayleigh_center,rayleigh_true_t\n";
  for(int trial:{84,96,129,147,169}) {
    std::ostringstream name;name<<"t"<<std::setw(6)<<std::setfill('0')<<trial;
    const auto x=load(input/"groups/g8/trials/s000"/name.str());
    const auto saved=evaluate(x,x.t,x.R,x.mu);
    const auto prof=profile(x,x.t);
    const V truth_t=V::UnitX();
    const auto true_eval=evaluate(x,truth_t,V::Zero(),x.mu_true);
    const auto truth_prof=profile(x,truth_t);
    Eigen::Matrix3d M=Eigen::Matrix3d::Zero(),H=Eigen::Matrix3d::Zero();V c=V::Zero();
    for(const auto& o:x.obs) {const V a=o.p.cross(o.d);M+=a*a.transpose();H+=Eigen::Matrix3d::Identity()-o.d*o.d.transpose();c+=a;}
    M/=x.obs.size();H/=x.obs.size();c/=x.obs.size();
    const Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> mes(M),hes(H);V t0=mes.eigenvectors().col(0);Eigen::Index largest;t0.cwiseAbs().maxCoeff(&largest);if(t0[largest]<0)t0=-t0;
    const V r0=hes.eigenvectors()*(hes.eigenvectors().transpose()*c).cwiseQuotient(hes.eigenvalues());Eigen::VectorXd mu0(x.obs.size());
    for(std::size_t i=0;i<x.obs.size();++i) {const auto& o=x.obs[i];mu0[i]=-t0.dot(o.p-o.d.cross(r0))/o.d.cross(t0).squaredNorm();}
    const auto e0=evaluate(x,t0,r0,mu0);
    const auto p0=profile(x,t0);
    const V center=V(1,1,0).normalized();const auto axis_angle=[](const V& a,const V& b){return std::atan2(a.cross(b).norm(),std::abs(a.dot(b)))*180/pi;};
    init<<trial<<','<<axis_angle(t0,center)<<','<<axis_angle(t0,truth_t)<<','<<axis_angle(x.t,center)<<','<<axis_angle(t0,x.t)<<','<<e0.f<<','<<p0.eval.f<<','<<r0.norm()<<','<<mu0.norm()/std::sqrt(double(mu0.size()))<<','<<x.mu.norm()/std::sqrt(double(x.mu.size()));
    for(int j=0;j<3;++j) init<<','<<mes.eigenvalues()[j];
    init<<','<<nuisance_contraction(x,truth_t)<<','<<nuisance_contraction(x,t0)<<','<<nuisance_contraction(x,x.t)<<','<<center.dot(M*center)<<','<<truth_t.dot(M*truth_t);
    init<<'\n';
    const double R_difference=(prof.R-x.R).norm()/std::max(1.0,x.R.norm());
    const double mu_difference=(prof.mu-x.mu).norm()/std::max(std::sqrt(double(x.mu.size())),x.mu.norm());
    int negatives=0;for(int i=0;i<x.mu.size();++i) negatives+=x.mu[i]<0;
    summary<<trial<<','<<saved.f<<','<<prof.eval.f<<','<<true_eval.f<<','<<truth_prof.eval.f<<','<<R_difference<<','<<mu_difference<<','
      <<saved.gm<<','<<saved.gr<<','<<saved.gt<<','<<saved.gt_scaled<<','<<prof.eval.tangent_gradient.norm()<<','<<prof.B_rcond<<','<<saved.qmin<<','
      <<std::asin(std::sqrt(saved.qmin))*180/pi<<','<<x.R.norm()<<','<<negatives<<'\n';
    const auto b=basis(x.t);const double f0=prof.eval.f;
    for(double h:{1e-4,3e-5,1e-5,3e-6,1e-6,3e-7}) {
      const auto f=[&](double a,double b0){return profile(x,expmap(x.t,b,Eigen::Vector2d(a,b0))).eval.f;};
      const double fxp=f(h,0),fxm=f(-h,0),fyp=f(0,h),fym=f(0,-h);
      Eigen::Matrix2d H;H(0,0)=(fxp+fxm-2*f0)/(h*h);H(1,1)=(fyp+fym-2*f0)/(h*h);
      H(0,1)=H(1,0)=(f(h,h)-f(h,-h)-f(-h,h)+f(-h,-h))/(4*h*h);
      const Eigen::SelfAdjointEigenSolver<Eigen::Matrix2d> es(H);
      double min_delta=1e100,max_delta=-1e100;
      for(int j=0;j<16;++j) {const double a=2*pi*j/16;const double delta=f(h*std::cos(a),h*std::sin(a))-f0;min_delta=std::min(min_delta,delta);max_delta=std::max(max_delta,delta);}
      hessian<<trial<<','<<h<<','<<f0<<','<<(fxp-fxm)/(2*h)<<','<<(fyp-fym)/(2*h)<<','<<prof.eval.tangent_gradient[0]<<','<<prof.eval.tangent_gradient[1]<<','
        <<H(0,0)<<','<<H(0,1)<<','<<H(1,1)<<','<<es.eigenvalues()[0]<<','<<es.eigenvalues()[1]<<','<<min_delta<<','<<max_delta<<'\n';
    }
    V start=x.t;if(start.dot(truth_t)<0) start=-start;
    const double angle=std::atan2(start.cross(truth_t).norm(),start.dot(truth_t));
    V tangent=truth_t-start.dot(truth_t)*start;tangent.normalize();
    for(double frac:{0.0,0.0001,0.0003,0.001,0.003,0.01,0.03,0.1,0.25,0.5,0.75,1.0}) {
      const V t=std::cos(angle*frac)*start+std::sin(angle*frac)*tangent;
      paths<<trial<<','<<frac<<','<<angle*frac*180/pi<<','<<profile(x,t).eval.f<<'\n';
    }
    std::cout<<"trial "<<trial<<" stored="<<saved.f<<" conditional="<<prof.eval.f<<" true="<<true_eval.f<<" true_t_profile="<<truth_prof.eval.f<<'\n';
  }
  slow<<std::setprecision(17)<<"scan,field_deg,trial,stored_f,profile_f,true_f,k_true_t,k_saved_t,k_true_power2000,fixed_t_steps_for_1e-10,axis_truth_angle_deg,profile_R_difference\n";
  const double fields[]={2,4,8,16,32,64};
  for(int scan=0;scan<6;++scan) {
    std::ostringstream name;name<<"s"<<std::setw(3)<<std::setfill('0')<<scan;
    const auto x=load(input/"groups/g8/trials"/name.str()/"t000000");
    const auto saved=evaluate(x,x.t,x.R,x.mu);const auto prof=profile(x,x.t);
    const auto truth=evaluate(x,V::UnitX(),V::Zero(),x.mu_true);const double k=nuisance_contraction(x,V::UnitX());
    const double angle=std::atan2(x.t.cross(V::UnitX()).norm(),std::abs(x.t.dot(V::UnitX())))*180/pi;
    slow<<scan<<','<<fields[scan]<<",0,"<<saved.f<<','<<prof.eval.f<<','<<truth.f<<','<<k<<','<<nuisance_contraction(x,x.t)<<','<<std::pow(k,2000)<<','<<std::log(1e-10)/std::log(k)<<','<<angle<<','<<(prof.R-x.R).norm()<<'\n';
  }
}
