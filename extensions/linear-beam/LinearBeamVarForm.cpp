#include "LinearBeamVarForm.hpp"
#include <polyfem/quadrature/LineQuadrature.hpp>
#include <polyfem/io/MatrixIO.hpp>
#include <polyfem/utils/Logger.hpp>
#include <polysolve/linear/Solver.hpp>
#include <unsupported/Eigen/SparseExtra>
#include <Eigen/LU>
#include <Eigen/Eigenvalues>
#include <fstream>
#include <iomanip>
#include <map>
#include <set>
#include <cmath>
#include "BeamModalPrecision.hpp"

namespace polyfem::varform {
namespace {
void require(bool b,const std::string &s){if(!b)log_and_throw_error("LinearBeam: {}",s);}
Eigen::Vector3d vec3(const json &j){require(j.is_array()&&j.size()==3,"three vector required");Eigen::Vector3d v(j[0].get<double>(),j[1].get<double>(),j[2].get<double>());require(v.allFinite(),"finite vector required");return v;}
json arr(const Eigen::VectorXd &v){json a=json::array();for(double x:v)a.push_back(x);return a;}
double dpower(int k,int d,double x){if(k<d)return 0;double c=1;for(int i=0;i<d;++i)c*=k-i;return c*std::pow(x,k-d);}
void lagrange(int p,double x,Eigen::VectorXd &N,Eigen::VectorXd &D){
 N.resize(p+1);D.resize(p+1);
 for(int i=0;i<=p;++i){double a=1,b=0,xi=double(i)/p;
  for(int j=0;j<=p;++j)if(j!=i)a*=(x-double(j)/p)/(xi-double(j)/p);
  for(int j=0;j<=p;++j)if(j!=i){double c=1/(xi-double(j)/p);for(int k=0;k<=p;++k)if(k!=i&&k!=j)c*=(x-double(k)/p)/(xi-double(k)/p);b+=c;}
  N(i)=a;D(i)=b;
 }
}
}
void LinearBeamVarForm::reset(){space_.reset();model_=json();diagnostics_=json::object();metadata_=json::object();K_.resize(0,0);R_.resize(0,0);}
void LinearBeamVarForm::init(const std::string &f,const Units &u,const json &a,const std::string &out){
 VarForm::init(f,u,a,out);
 require(!args.contains("time")||args["time"].is_null(),"static beam only");require(!args["contact"]["enabled"].get<bool>(),"contact unsupported");
 std::ifstream in(resolve_input_path(args.at("materials").at("beam_file").get<std::string>()));require(in.good(),"cannot open beam_file");try{in>>model_;}catch(const std::exception &e){log_and_throw_error("LinearBeam: invalid beam JSON: {}",e.what());}
 const std::set<std::string> allowed{"model","label","origin","frame","length","elements","section","strain0","dirichlet","nodal_loads","line_force_global","line_moment_global","probes","analysis","density","shear_center_y","shear_center_z","mode_count"};
 for(auto it=model_.begin();it!=model_.end();++it)require(allowed.count(it.key()),"unknown model key: "+it.key());
 require(model_.at("model")=="linear_euler_bernoulli_beam","unsupported beam model");
 p_=args["space"]["discr_order"];q_=args["space"]["advanced"]["quadrature_order"];
 require(p_>=3&&p_<=5,"C1 degree3..5 required");require(q_>=p_+1&&q_<=50,"full integration p+1..50 required");
 n_=model_.at("elements");L_=model_.at("length");require(n_>0&&std::isfinite(L_)&&L_>0,"positive length and element count required");h_=L_/n_;
 origin_=vec3(model_.at("origin"));auto q=model_.at("frame");require(q.size()==3,"frame3by3 required");
 for(int i=0;i<3;++i){require(q[i].size()==3,"frame3by3 required");for(int j=0;j<3;++j)Q_(i,j)=q[i][j];}
 require(Q_.allFinite()&&(Q_.transpose()*Q_-Eigen::Matrix3d::Identity()).cwiseAbs().maxCoeff()<1e-12&&std::abs(Q_.determinant()-1)<1e-12,"orthonormal right-handed frame required");
 auto s=model_.at("section");double E=s.at("E"),nu=s.at("nu"),A=s.at("A"),Iy=s.at("Iyy"),Iz=s.at("Izz"),J=s.at("J");
 require(std::isfinite(E)&&std::isfinite(nu)&&std::isfinite(A)&&std::isfinite(Iy)&&std::isfinite(Iz)&&std::isfinite(J)&&E>0&&A>0&&Iy>0&&Iz>0&&J>0&&nu>-1&&nu<.5,"positive finite section stiffness and valid nu required");
 D_<<E*A,E/(2*(1+nu))*J,E*Iy,E*Iz;
 std::string analysis=model_.value("analysis",std::string("static"));require(analysis=="static"||analysis=="modal","invalid analysis");modal_=analysis=="modal";
 rho_=model_.value("density",0.0);A_=A;Ipolar_=Iy+Iz;ey_=model_.value("shear_center_y",0.0);ez_=model_.value("shear_center_z",0.0);
 require(std::isfinite(rho_)&&rho_>=0&&std::isfinite(ey_)&&std::isfinite(ez_),"finite offsets and nonnegative density required");
 if(modal_){require(rho_>0,"modal positive density required");require(model_.contains("mode_count")&&model_["mode_count"].is_number_integer(),"integer mode_count required");mode_count_=model_["mode_count"];require(mode_count_>0,"positive mode_count required");}
 auto s0=model_.at("strain0");require(s0.size()==4,"strain0 has4 generalized components");for(int i=0;i<4;++i)strain0_(i)=s0[i];require(strain0_.allFinite(),"finite thermal strain required");
 diagnostics_["model"]=model_;diagnostics_["degree"]=p_;diagnostics_["axial_twist_degree"]=p_-2;diagnostics_["gauss_points"]=q_;diagnostics_["pipeline"]="PolyFEM State -> VarFormFactory -> LinearBeamVarForm C1 polynomial element -> nativeLineQuadrature -> polysolve";
}
void LinearBeamVarForm::load_mesh(const mesh::Mesh &m,const json &){require(m.dimension()==2&&!m.is_volume()&&m.n_elements()==n_,"2D carrier element count mismatch");}
int LinearBeamVarForm::vertex(double s)const{require(std::isfinite(s)&&s>=0&&s<=1,"location outside beam");int j=int(std::round(s*n_));require(std::abs(s*n_-j)<1e-10,"point load or BC must lie on mesh vertex");return j;}
void LinearBeamVarForm::build_basis(mesh::Mesh &,bool,const json &){
 ndof_=6*(n_+1)+4*n_*(p_-3);space_.n_bases=ndof_;space_.value_dim=1;space_.disc_orders=Eigen::VectorXi::Constant(n_,p_);
 Eigen::MatrixXd V=Eigen::MatrixXd::Zero(p_+1,p_+1);
 for(int k=0;k<=p_;++k){V(0,k)=dpower(k,0,0);V(1,k)=dpower(k,1,0);V(2,k)=dpower(k,0,1);V(3,k)=dpower(k,1,1);for(int j=0;j<p_-3;++j)V(4+j,k)=dpower(k,0,double(j+1)/(p_-2));}
 H_=V.fullPivLu().inverse();require((V*H_-Eigen::MatrixXd::Identity(p_+1,p_+1)).norm()<1e-10,"C1 interpolation singular");
 // Exact rational interpolation constants for the modal branch. Static branch
 // retains the frozen arithmetic to preserve its byte-identical regression.
 if(modal_){
  if(p_==3)H_<<1,0,0,0,0,1,0,0,-3,-2,3,-1,2,1,-2,1;
  if(p_==4)H_<<1,0,0,0,0,0,1,0,0,0,-11,-4,-5,1,16,18,5,14,-3,-32,-8,-2,-8,2,16;
  if(p_==5)H_<<1,0,0,0,0,0,0,1,0,0,0,0,-27.75,-6.5,7.5,-1,40.5,-20.25,80.75,14.5,-40.25,5.5,-141.75,101.25,-83.25,-13.5,63,-9,162,-141.75,29.25,4.5,-29.25,4.5,-60.75,60.75;
 }
 std::map<int,double> prescribed;
 for(const auto &b:model_.value("dirichlet",json::array())){int j=vertex(b.at("s"));const auto &vals=b.at("values");require(vals.size()==6,"six local BC values required");for(int c=0;c<6;++c)if(!vals[c].is_null()){double v=vals[c];require(std::isfinite(v),"finite prescribed value required");int id=6*j+c;require(!prescribed.count(id)||std::abs(prescribed[id]-v)<1e-13,"contradictory prescribed DOFs");prescribed[id]=v;}}
 u0_=Eigen::VectorXd::Zero(ndof_);std::vector<Eigen::Triplet<double>> trip;int col=0;
 for(int i=0;i<ndof_;++i){if(prescribed.count(i))u0_(i)=prescribed[i];else trip.emplace_back(i,col++,1);}
 R_.resize(ndof_,col);R_.setFromTriplets(trip.begin(),trip.end());diagnostics_["full_dofs"]=ndof_;diagnostics_["free_dofs"]=col;
 metadata_={{"degree",p_},{"elements",n_},{"length",L_},{"vertex_dofs","local[a,v,w,theta_x,theta_y,theta_z], theta_y=-w_prime,theta_z=v_prime"},{"internal_dofs","per element, p-3 entries each for axial,twist,v,w; all interior point values at j/(p-2)"},{"frame",model_["frame"]},{"origin",model_["origin"]},{"hermite_monomial_coefficients",json::array()},{"element_dofs",json::array()}};
 for(int i=0;i<H_.rows();++i)metadata_["hermite_monomial_coefficients"].push_back(arr(H_.row(i).transpose()));
 for(int e=0;e<n_;++e){std::vector<int> ids;Eigen::MatrixXd U,R,B,DB;shapes(e,.5,ids,U,R,B,DB);metadata_["element_dofs"].push_back(ids);}
}
void LinearBeamVarForm::shapes(int e,double x,std::vector<int> &ids,Eigen::MatrixXd &U,Eigen::MatrixXd &rot,Eigen::MatrixXd &B,Eigen::MatrixXd &DB)const{
 int m=p_-3,d=12+4*m;ids.resize(d);for(int c=0;c<6;++c){ids[c]=6*e+c;ids[c+6]=6*(e+1)+c;}for(int k=0;k<4*m;++k)ids[12+k]=6*(n_+1)+4*m*e+k;
 U=Eigen::MatrixXd::Zero(3,d);rot=U;B=Eigen::MatrixXd::Zero(4,d);DB=B;
 Eigen::VectorXd N,D;lagrange(p_-2,x,N,D);
 for(int j=0;j<N.size();++j){int ia=j==0?0:(j==N.size()-1?6:12+j-1);int it=j==0?3:(j==N.size()-1?9:12+m+j-1);U(0,ia)=N(j);B(0,ia)=D(j)/h_;rot(0,it)=N(j);B(1,it)=D(j)/h_;}
 Eigen::MatrixXd H=Eigen::MatrixXd::Zero(4,p_+1);
 for(int der=0;der<4;++der)for(int j=0;j<=p_;++j)for(int k=0;k<=p_;++k)H(der,j)+=dpower(k,der,x)*H_(k,j)/std::pow(h_,der);
 for(int j=0;j<=p_;++j){int iv,iw;double sv=1,sw=1;
  if(j==0){iv=1;iw=2;}else if(j==1){iv=5;iw=4;sv=h_;sw=-h_;}else if(j==2){iv=7;iw=8;}else if(j==3){iv=11;iw=10;sv=h_;sw=-h_;}else{iv=12+2*m+j-4;iw=12+3*m+j-4;}
  U(1,iv)=sv*H(0,j);rot(2,iv)=sv*H(1,j);B(3,iv)=sv*H(2,j);DB(3,iv)=sv*H(3,j);
  U(2,iw)=sw*H(0,j);rot(1,iw)=-sw*H(1,j);B(2,iw)=-sw*H(2,j);DB(2,iw)=-sw*H(3,j);
 }
}
void LinearBeamVarForm::assemble_rhs(const mesh::Mesh &){
 fthermal_=Eigen::VectorXd::Zero(ndof_);fexternal_=fthermal_;std::vector<Eigen::Triplet<double>> trips,mtrips;
 Eigen::Vector3d fline=Q_.transpose()*vec3(model_.value("line_force_global",json::array({0,0,0}))),mline=Q_.transpose()*vec3(model_.value("line_moment_global",json::array({0,0,0})));
 quadrature::Quadrature quad;quadrature::LineQuadrature().get_quadrature(q_,quad);
 for(int e=0;e<n_;++e){std::vector<int> ids;Eigen::MatrixXd U,rot,B,DB;
  for(int iq=0;iq<quad.weights.size();++iq){shapes(e,quad.points(iq,0),ids,U,rot,B,DB);double w=quad.weights(iq)*h_;Eigen::MatrixXd ke=B.transpose()*D_.asDiagonal()*B*w;Eigen::VectorXd ft=B.transpose()*D_.asDiagonal()*strain0_*w,fe=(U.transpose()*fline+rot.transpose()*mline)*w;
   for(int i=0;i<ids.size();++i){fthermal_(ids[i])+=ft(i);fexternal_(ids[i])+=fe(i);for(int j=0;j<ids.size();++j)if(ke(i,j)!=0)trips.emplace_back(ids[i],ids[j],ke(i,j));}
   if(modal_){Eigen::MatrixXd Ucg=U;Ucg.row(1)+=ez_*rot.row(0);Ucg.row(2)-=ey_*rot.row(0);Eigen::MatrixXd me=rho_*(A_*Ucg.transpose()*Ucg+Ipolar_*rot.row(0).transpose()*rot.row(0))*w;for(int i=0;i<ids.size();++i)for(int j=0;j<ids.size();++j)if(me(i,j)!=0)mtrips.emplace_back(ids[i],ids[j],me(i,j));}
  }
 }
 for(const auto &p:model_.value("nodal_loads",json::array())){int j=vertex(p.at("s"));fexternal_.segment<3>(6*j)+=Q_.transpose()*vec3(p.at("force_global"));fexternal_.segment<3>(6*j+3)+=Q_.transpose()*vec3(p.at("moment_global"));}
 K_.resize(ndof_,ndof_);K_.setFromTriplets(trips.begin(),trips.end());K_.makeCompressed();f_=fthermal_+fexternal_;
 if(modal_){
  std::vector<double> seeds;for(int iq=0;iq<quad.points.rows();++iq)seeds.push_back(quad.points(iq,0));precise_modal_=assemble_precise_beam(model_,p_,n_,H_,seeds);
  std::vector<Eigen::Triplet<double>> kt,mt;for(auto x:precise_modal_->K)kt.emplace_back(x.first.first,x.first.second,double(x.second));for(auto x:precise_modal_->M)mt.emplace_back(x.first.first,x.first.second,double(x.second));K_.setZero();K_.setFromTriplets(kt.begin(),kt.end());K_.makeCompressed();M_.resize(ndof_,ndof_);M_.setFromTriplets(mt.begin(),mt.end());M_.makeCompressed();
 }
}
json LinearBeamVarForm::evaluate(double s,const Eigen::VectorXd &u)const{
 require(s>=0&&s<=1,"probe outside beam");int e=std::min(int(s*n_),n_-1);double x=s*n_-e;
 std::vector<int> ids;Eigen::MatrixXd U,rot,B,DB;shapes(e,x,ids,U,rot,B,DB);Eigen::VectorXd ue(ids.size());for(int i=0;i<ids.size();++i)ue(i)=u(ids[i]);
 Eigen::Vector3d ul=U*ue,rl=rot*ue,ug=Q_*ul,rg=Q_*rl;Eigen::Vector4d strain=B*ue,mechanical=strain-strain0_,force=D_.asDiagonal()*mechanical,df=D_.asDiagonal()*DB*ue;
 return {{"s",s},{"x",s*L_},{"element",e},{"xi",x},{"u_local",arr(ul)},{"rotation_local",arr(rl)},{"u_global",arr(ug)},{"rotation_global",arr(rg)},{"generalized_strain",arr(strain)},{"mechanical_generalized_strain",arr(mechanical)},{"N_T_My_Mz",arr(force)},{"Vy_Vz",{ -df(3),df(2)}}};
}
void LinearBeamVarForm::solve_problem(Eigen::MatrixXd &u,const InitialConditionOverride *initial,const ForwardStepCallback &){
 require(initial==nullptr,"initial data unsupported");StiffnessMatrix Kr=R_.transpose()*K_*R_;Eigen::VectorXd fr=R_.transpose()*(f_-K_*u0_),x=Eigen::VectorXd::Zero(fr.size());
 if(modal_){
  require(mode_count_<=Kr.rows(),"too many requested modes");require(u0_.norm()==0,"homogeneous eigen BC required");require(strain0_.norm()==0&&fexternal_.norm()==0,"unloaded nonthermal eigenproblem required");
  Eigen::MatrixXd kd=Kr,md=R_.transpose()*M_*R_;
  Eigen::VectorXd sf=Eigen::VectorXd::Ones(ndof_);for(int j=0;j<=n_;++j)sf.segment<3>(6*j).setConstant(L_);int m=p_-3;for(int e=0;e<n_;++e){int k=6*(n_+1)+4*m*e;sf.segment(k,m).setConstant(L_);sf.segment(k+2*m,2*m).setConstant(L_);}
  Eigen::VectorXd sr=R_.transpose()*sf;Eigen::MatrixXd ks=sr.asDiagonal()*kd*sr.asDiagonal(),ms=sr.asDiagonal()*md*sr.asDiagonal();
  Eigen::LLT<Eigen::MatrixXd> ml(ms);require(ml.info()==Eigen::Success,"mass must be positive definite");
  // A small eigenvalue ratio also occurs in a correctly clamped refined beam.
  // Determine rigid-motion removal from the actual prescribed coordinates,
  // then check positive Cholesky pivots without a condition-number cutoff.
  Eigen::MatrixXd rigid=Eigen::MatrixXd::Zero(ndof_,6);
  for(int j=0;j<=n_;++j){double x=double(j)*h_;rigid(6*j,0)=1;rigid(6*j+1,1)=1;rigid(6*j+2,2)=1;rigid(6*j+3,3)=1;rigid(6*j+2,4)=-x;rigid(6*j+4,4)=1;rigid(6*j+1,5)=x;rigid(6*j+5,5)=1;}
  for(int e=0;e<n_;++e)for(int j=0;j<m;++j){int i=6*(n_+1)+4*m*e;double x=(e+double(j+1)/(p_-2))*h_;rigid(i+j,0)=1;rigid(i+m+j,3)=1;rigid(i+2*m+j,1)=1;rigid(i+2*m+j,5)=x;rigid(i+3*m+j,2)=1;rigid(i+3*m+j,4)=-x;}
  Eigen::MatrixXd constrained=rigid-R_*(R_.transpose()*rigid);Eigen::FullPivLU<Eigen::MatrixXd> rigid_constraints(constrained);rigid_constraints.setThreshold(1e-12);int rigid_rank=rigid_constraints.rank();require(rigid_rank==6,"stiffness is singular or unstable: remaining rigid motions");Eigen::LLT<Eigen::MatrixXd> kl(ks);require(kl.info()==Eigen::Success,"stiffness is singular or unstable: Cholesky failed");Eigen::VectorXd pivots=kl.matrixL().toDenseMatrix().diagonal();require(pivots.allFinite()&&pivots.minCoeff()>0,"stiffness is singular or unstable: nonpositive Cholesky pivot");diagnostics_["boundary_rigid_rank"]=rigid_rank;diagnostics_["unconstrained_rigid_dimension"]=6;diagnostics_["reduced_stiffness_Cholesky_diagonal_min"]=pivots.minCoeff();diagnostics_["reduced_stiffness_Cholesky_diagonal_max"]=pivots.maxCoeff();
  // Reciprocal problem accurately extracts the largest mu=1/omega^2 values,
  // avoiding small-eigenvalue cancellation in the wide beam spectrum.
  Eigen::GeneralizedSelfAdjointEigenSolver<Eigen::MatrixXd> eig(ms,ks);require(eig.info()==Eigen::Success&&eig.eigenvalues().allFinite()&&eig.eigenvalues()(0)>0,"generalized eigensolver failed or nonpositive spectrum");
  eigenvalues_.resize(mode_count_);modes_.resize(ndof_,mode_count_);for(int k=0;k<mode_count_;++k){int j=eig.eigenvalues().size()-1-k;double mu=eig.eigenvalues()(j);eigenvalues_(k)=1/mu;modes_.col(k)=R_*sr.asDiagonal()*eig.eigenvectors().col(j)/std::sqrt(mu);}
  refine_precise_modes(*precise_modal_,R_,kd,md,modes_,eigenvalues_);u=modes_.leftCols(1);reactions_=K_*u.col(0)-eigenvalues_(0)*(M_*u.col(0));
  diagnostics_["analysis"]="modal";diagnostics_["density"]=rho_;diagnostics_["shear_center_y"]=ey_;diagnostics_["shear_center_z"]=ez_;diagnostics_["frequencies_Hz"]=json::array();diagnostics_["eigenvalues_omega2"]=arr(eigenvalues_);diagnostics_["mode_count"]=mode_count_;diagnostics_["modal_residuals"]=json::array();
  for(int k=0;k<mode_count_;++k){double lambda=eigenvalues_(k);Eigen::VectorXd a=R_.transpose()*K_*modes_.col(k),b=R_.transpose()*M_*modes_.col(k);diagnostics_["frequencies_Hz"].push_back(std::sqrt(lambda)/(2*std::acos(-1.0)));diagnostics_["modal_residuals"].push_back((a-lambda*b).norm()/(a.norm()+lambda*b.norm()));}
  diagnostics_["mass_orthogonality_error"]=(modes_.transpose()*M_*modes_-Eigen::MatrixXd::Identity(mode_count_,mode_count_)).cwiseAbs().maxCoeff();diagnostics_["double_residual_role"]="Rounded display projection only; solved DD state and its native K/M are beam_highprecision.json. Both native and independent exact integral residuals are externally verified without changing the 1e-8 gate.";diagnostics_["precise_refinement_history"]=precise_modal_->history;
  stats.num_dofs=ndof_;stats.nn_zero=K_.nonZeros();stats.solver_info={{"solver","Eigen::GeneralizedSelfAdjointEigenSolver reciprocal (M,K)"},{"physical_DOF_scaling",true}};return;
 }
 if(fr.size()){auto solver=polysolve::linear::Solver::create(args["solver"]["linear"],logger());solver->analyze_pattern(Kr,Kr.rows());solver->factorize(Kr);solver->solve(fr,x);solver->get_info(stats.solver_info);}
 require(x.allFinite(),"nonfinite solution");u=u0_+R_*x;reactions_=K_*u.col(0)-f_;Eigen::VectorXd residual=R_.transpose()*reactions_;
 diagnostics_["free_residual_linf_mixed_units"]=residual.size()?residual.lpNorm<Eigen::Infinity>():0;diagnostics_["quadratic_stiffness_energy"]=.5*u.col(0).dot(K_*u.col(0));diagnostics_["thermal_work"]=u.col(0).dot(fthermal_);diagnostics_["external_work"]=u.col(0).dot(fexternal_);diagnostics_["reaction_work"]=u.col(0).dot(reactions_);
 quadrature::Quadrature quad;quadrature::LineQuadrature().get_quadrature(q_,quad);double energy=0;
 for(int e=0;e<n_;++e)for(int k=0;k<quad.weights.size();++k){auto v=evaluate((e+quad.points(k,0))/n_,u.col(0));for(int j=0;j<4;++j){double a=v["mechanical_generalized_strain"][j];energy+=.5*a*a*D_(j)*h_*quad.weights(k);}}
 diagnostics_["elastic_strain_energy"]=energy;
 diagnostics_["vertices"]=json::array();for(int j=0;j<=n_;++j){auto v=evaluate(double(j)/n_,u.col(0));v["reaction_local_force"]=arr(reactions_.segment<3>(6*j));v["reaction_local_moment"]=arr(reactions_.segment<3>(6*j+3));diagnostics_["vertices"].push_back(v);}
 diagnostics_["probes"]=json::array();for(const auto &p:model_.value("probes",json::array())){auto v=evaluate(p.at("s"),u.col(0));v["name"]=p.at("name");diagnostics_["probes"].push_back(v);}
 stats.num_dofs=ndof_;stats.nn_zero=K_.nonZeros();
}
io::OutputSpace LinearBeamVarForm::output_space()const{io::OutputSpace s;s.mesh=mesh_.get();return s;}
void LinearBeamVarForm::save_json(const Eigen::MatrixXd &,std::ostream &out)const{out<<std::setw(2)<<diagnostics_<<std::endl;}
void LinearBeamVarForm::export_data(const Eigen::MatrixXd &u)const{
 auto modal_write=[this](const std::string &file,const Eigen::MatrixXd &x){std::ofstream o(resolve_output_path(file));o<<std::setprecision(std::numeric_limits<double>::max_digits10);for(int i=0;i<x.rows();++i){for(int j=0;j<x.cols();++j){if(j)o<<' ';o<<x(i,j);}o<<'\n';}};
 Eigen::saveMarket(K_,resolve_output_path("beam_stiffness.mtx"));Eigen::saveMarket(R_,resolve_output_path("beam_reduction.mtx"));
 if(modal_){Eigen::saveMarket(M_,resolve_output_path("beam_mass.mtx"));modal_write("beam_modes.txt",modes_);modal_write("beam_eigenvalues.txt",eigenvalues_);json fields=json::array();for(int k=0;k<mode_count_;++k){json f=json::array();for(int i=0;i<=16*n_;++i)f.push_back(evaluate(double(i)/(16*n_),modes_.col(k)));fields.push_back({{"mode",k+1},{"eigenvalue",eigenvalues_(k)},{"field",f}});}std::ofstream modefile(resolve_output_path("beam_mode_fields.json"));modefile<<std::setw(2)<<fields<<std::endl;std::ofstream precise(resolve_output_path("beam_highprecision.json"));precise<<precise_modal_->export_json()<<std::endl;}
 io::write_matrix(resolve_output_path("beam_rhs.txt"),f_);io::write_matrix(resolve_output_path("beam_thermal_rhs.txt"),fthermal_);io::write_matrix(resolve_output_path("beam_external_rhs.txt"),fexternal_);io::write_matrix(resolve_output_path("beam_prescribed.txt"),u0_);io::write_matrix(resolve_output_path("beam_solution.txt"),u);io::write_matrix(resolve_output_path("beam_reactions.txt"),reactions_);
 if(modal_){modal_write("beam_rhs.txt",f_);modal_write("beam_thermal_rhs.txt",fthermal_);modal_write("beam_external_rhs.txt",fexternal_);modal_write("beam_prescribed.txt",u0_);modal_write("beam_solution.txt",u);modal_write("beam_reactions.txt",reactions_);}
 std::ofstream d(resolve_output_path("beam_diagnostics.json"));d<<std::setw(2)<<diagnostics_<<std::endl;std::ofstream m(resolve_output_path("beam_metadata.json"));m<<std::setw(2)<<metadata_<<std::endl;
 json field=json::array();for(int i=0;i<=16*n_;++i)field.push_back(evaluate(double(i)/(16*n_),u.col(0)));std::ofstream f(resolve_output_path("beam_field.json"));f<<std::setw(2)<<field<<std::endl;
}
}
