#include "CorotationalBeamVarForm.hpp"
#include <polyfem/quadrature/LineQuadrature.hpp>
#include <polyfem/utils/autodiff.h>
#include <Eigen/SparseLU>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <set>
#include <cmath>
#include "BeamHighPrecision.hpp"
namespace polyfem::varform {
namespace {
void require(bool a,const std::string&s){if(!a)throw std::runtime_error("CorotationalBeam: "+s);}
json arr(const Eigen::VectorXd&v){json a=json::array();for(double x:v)a.push_back(x);return a;}
void write_json(const std::filesystem::path&p,const json&j){std::ofstream(p)<<std::setw(2)<<j<<'\n';}
void matrix(const std::filesystem::path&p,const StiffnessMatrix&K){std::ofstream f(p);f<<"%%MatrixMarket matrix coordinate real general\n"<<K.rows()<<' '<<K.cols()<<' '<<K.nonZeros()<<'\n'<<std::setprecision(17);for(int j=0;j<K.outerSize();++j)for(StiffnessMatrix::InnerIterator it(K,j);it;++it)f<<it.row()+1<<' '<<it.col()+1<<' '<<it.value()<<'\n';}
double B(int k,double x,int d){if(k==0){if(d==0)return x-x*x;return 1-2*x;}if(d==0)return -x+3*x*x-2*x*x*x;return -1+6*x-6*x*x;}
double C(int k,double x,int d){if(k==0){if(d==0)return x*x-2*x*x*x+std::pow(x,4);if(d==1)return 2*x-6*x*x+4*x*x*x;return 2-12*x+12*x*x;}if(d==0)return -x*x+4*x*x*x-5*std::pow(x,4)+2*std::pow(x,5);if(d==1)return -2*x+12*x*x-20*x*x*x+10*std::pow(x,4);return -2+24*x-60*x*x+40*x*x*x;}
Eigen::Vector2d vec(const json&j){require(j.is_array()&&j.size()==2,"2-vector required");Eigen::Vector2d v(j[0].get<double>(),j[1].get<double>());require(v.allFinite(),"finite vector required");return v;}
void allowed(const json&j,const std::set<std::string>&names){require(j.is_object(),"object required");for(auto it=j.begin();it!=j.end();++it)require(names.count(it.key()),"unknown key "+it.key());}
}
void CorotationalBeamVarForm::init(const std::string&f,const Units&u,const json&a,const std::string&o){
 VarForm::init(f,u,a,o);allowed(job_,{"model","operation","parameters","evaluation_dofs","initial_dofs","initial_dofs_highprecision","output","solver_tolerance","arithmetic"});require(job_.value("arithmetic",std::string("double"))=="double"||job_.value("arithmetic",std::string("double"))=="dd","unsupported arithmetic");model_=job_.at("model");tolerance_=job_.value("solver_tolerance",1e-10);require(std::isfinite(tolerance_)&&tolerance_>0&&tolerance_<=1e-10,"solver tolerance may only tighten original1e-10");
 allowed(model_,{"length","origin","E","A","I","elements","degree","quadrature","fixed","tip_force_base","tip_force_rate","line_force","line_force_rate"});
 L_=model_.at("length");E_=model_.at("E");A_=model_.at("A");I_=model_.at("I");
 for(double v:{L_,E_,A_,I_})require(std::isfinite(v)&&v>0,"positive finite length/section required");
 for(auto key:{"elements","degree","quadrature"})require(model_.at(key).is_number_integer(),"integer mesh/order required");
 n_=model_.at("elements");p_=model_.at("degree");q_=model_.at("quadrature");require(n_>0&&n_<=10000,"invalid element count");require(p_>=3&&p_<=5,"degree3..5 required");require(q_>=p_+1&&q_<=20,"full quadrature p+1..20 required");m_=p_-3;h_=L_/n_;
 origin_=vec(model_.at("origin"));tip0_=vec(model_.at("tip_force_base"));tip_rate_=vec(model_.at("tip_force_rate"));line_=vec(model_.at("line_force"));line_rate_=vec(model_.value("line_force_rate",json::array({0.,0.})));
 const std::string op=job_.at("operation");require(op=="evaluate"||op=="path","unsupported operation");
 quadrature::LineQuadrature().get_quadrature(q_,quad_);require(quad_.weights.size()==q_,"quadrature point semantics mismatch");
 summary_={{"input",job_},{"pipeline","PolyFEM State / CorotationalBeamVarForm / native LineQuadrature / DScalar2 full derivatives / Eigen sparse Newton"},{"source_frame","mean nodal rotation; continuous unwrapped angles"},{"states",json::array()}};
}
void CorotationalBeamVarForm::load_mesh(const mesh::Mesh&m,const json&){require(!m.is_volume()&&m.dimension()==2&&m.n_elements()==n_,"carrier topology mismatch");}
std::vector<int> CorotationalBeamVarForm::ids(int e)const{std::vector<int>d(6+2*m_);for(int j=0;j<3;++j){d[j]=3*e+j;d[j+3]=3*(e+1)+j;}for(int j=0;j<2*m_;++j)d[6+j]=3*(n_+1)+2*m_*e+j;return d;}
void CorotationalBeamVarForm::build_basis(mesh::Mesh&,bool,const json&){
 ndof_=3*(n_+1)+2*n_*m_;space_.n_bases=ndof_;space_.value_dim=1;space_.disc_orders=Eigen::VectorXi::Constant(n_,p_);prescribed_=Eigen::VectorXd::Zero(ndof_);std::set<int> unique;
 for(const auto&b:model_.at("fixed")){require(b.is_array()&&b.size()==2&&b[0].is_number_integer(),"fixed=[dof,value]");int id=b[0];double value=b[1];require(id>=0&&id<ndof_&&std::isfinite(value)&&!unique.count(id),"invalid/duplicate constraint");unique.insert(id);prescribed_(id)=value;}
 fixed_.assign(unique.begin(),unique.end());std::vector<Eigen::Triplet<double>>t;for(int i=0;i<ndof_;++i)if(!unique.count(i)){t.emplace_back(i,free_.size(),1);free_.push_back(i);}reduction_.resize(ndof_,free_.size());reduction_.setFromTriplets(t.begin(),t.end());
 summary_["ndof"]=ndof_;summary_["fixed_dofs"]=fixed_;summary_["free_dofs"]=free_;summary_["element_dofs"]=json::array();for(int e=0;e<n_;++e)summary_["element_dofs"].push_back(ids(e));summary_["native_quadrature"]=json::array();for(int k=0;k<q_;++k)summary_["native_quadrature"].push_back({quad_.points(k,0),quad_.weights(k)});
}
CorotationalBeamVarForm::Assembly CorotationalBeamVarForm::assemble(const Eigen::VectorXd&u,double parameter)const{
 require(u.size()==ndof_&&u.allFinite()&&std::isfinite(parameter),"finite complete state required");Assembly out;out.internal=Eigen::VectorXd::Zero(ndof_);out.external=out.internal;
 std::vector<Eigen::Triplet<double>>ki,ke;using AD=DScalar2<double>;
 for(int e=0;e<n_;++e){const auto map=ids(e);const int d=map.size();DiffScalarBase::setVariableCount(d);std::vector<AD>v;for(int i=0;i<d;++i)v.emplace_back(i,u(map[i]));
  const AD angle=(v[2]+v[5])/2.,ct=cos(angle),st=sin(angle),dx=v[3]-v[0],dy=v[4]-v[1];
  const AD da=-2.*h_*sin(angle/2.)*sin(angle/2.)+dx*ct+dy*st;
  const AD b=-(h_+dx)*st+dy*ct,delta=v[5]-v[2];AD U(0.),W(0.);
  for(int k=0;k<q_;++k){double x=quad_.points(k,0),weight=quad_.weights(k)*h_;AD eps=da,curv=6.*b*(1-2*x)+h_*delta,ua=da*(x-.5),va=b*(-.5+3*x*x-2*x*x*x)+(h_/2.)*delta*(-x+x*x);
   for(int j=0;j<m_;++j){eps+=v[6+j]*B(j,x,1);curv+=v[6+m_+j]*C(j,x,2);ua+=v[6+j]*B(j,x,0);va+=v[6+m_+j]*C(j,x,0);}
   eps/=h_;curv/=(h_*h_);U+=(E_*A_*eps*eps+E_*I_*curv*curv)*(.5*weight);
   const AD ux=(v[0]+v[3])/2.+h_*(x-.5)*(ct-1.)+ct*ua-st*va;
   const AD uy=(v[1]+v[4])/2.+h_*(x-.5)*st+st*ua+ct*va;
   Eigen::Vector2d local_line=line_+((e+x)/n_)*line_rate_;
   W+=(local_line(0)*ux+local_line(1)*uy)*weight;
  }
  out.U+=U.getValue();out.W+=W.getValue();for(int i=0;i<d;++i){out.internal(map[i])+=U.getGradient()(i);out.external(map[i])+=W.getGradient()(i);for(int j=0;j<d;++j){double a=U.getHessian()(i,j),b= W.getHessian()(i,j);if(a!=0)ki.emplace_back(map[i],map[j],a);if(b!=0)ke.emplace_back(map[i],map[j],b);}}
 }
 Eigen::Vector2d tip=tip0_+parameter*tip_rate_;out.external.segment<2>(3*n_)+=tip;out.W+=tip.dot(u.segment<2>(3*n_));
 out.Ki.resize(ndof_,ndof_);out.Ki.setFromTriplets(ki.begin(),ki.end());out.Ke.resize(ndof_,ndof_);out.Ke.setFromTriplets(ke.begin(),ke.end());out.K=out.Ki-out.Ke;out.residual=out.internal-out.external;return out;
}
double CorotationalBeamVarForm::residual_norm(const Eigen::VectorXd&r,double parameter)const{double scale=std::max((tip0_+parameter*tip_rate_+L_*(line_+.5*line_rate_)).norm(),1.);double sum=0;for(int i:free_){double a=r(i);if(i<3*(n_+1)&&i%3==2)a/=L_;sum+=a*a;}return std::sqrt(sum)/scale;}
bool CorotationalBeamVarForm::equilibrium(Eigen::VectorXd&u,double par,json&history){
 for(int i:fixed_)u(i)=prescribed_(i);history=json::array();
 for(int iter=0;iter<80;++iter){auto a=assemble(u,par);double rn=residual_norm(a.residual,par);json step={{"iteration",iter},{"scaled_free_residual",rn},{"energy",a.U},{"potential",a.U-a.W}};
  if(rn<=tolerance_){step["accepted_equilibrium"]=true;history.push_back(step);return true;}
  StiffnessMatrix kr=reduction_.transpose()*a.K*reduction_;Eigen::VectorXd rr=reduction_.transpose()*a.residual;Eigen::SparseLU<StiffnessMatrix>solver;solver.compute(kr);if(solver.info()!=Eigen::Success){step["failure"]="factorization";history.push_back(step);return false;}Eigen::VectorXd dx=solver.solve(-rr);if(solver.info()!=Eigen::Success||!dx.allFinite()){step["failure"]="linear_solve";history.push_back(step);return false;}
  bool accepted=false;double alpha=1;step["line_search"]=json::array();
  for(int ls=0;ls<30;++ls){Eigen::VectorXd trial=u+alpha*(reduction_*dx);auto b=assemble(trial,par);double bn=residual_norm(b.residual,par);step["line_search"].push_back({{"alpha",alpha},{"scaled_residual",bn},{"potential",b.U-b.W}});if(bn<rn*(1-1e-4*alpha)||bn<=tolerance_){u=trial;accepted=true;break;}alpha*=.5;}
  step["update_accepted"]=accepted;history.push_back(step);if(!accepted)return false;
 }return false;
}
json CorotationalBeamVarForm::field(int e,double x,const Eigen::VectorXd&u)const{
 auto map=ids(e);Eigen::VectorXd v(map.size());for(int j=0;j<map.size();++j)v(j)=u(map[j]);double angle=(v(2)+v(5))/2.,ct=cos(angle),st=sin(angle),dx=v(3)-v(0),dy=v(4)-v(1);
 double da=-2*h_*std::pow(sin(angle/2),2)+dx*ct+dy*st,b=-(h_+dx)*st+dy*ct,delta=v(5)-v(2);
 double ua=da*(x-.5),va=b*(-.5+3*x*x-2*x*x*x)+(h_*delta/2)*(-x+x*x),eps=da,kap=6*b*(1-2*x)+h_*delta,vl=b*(6*x-6*x*x)+(h_*delta/2)*(-1+2*x);
 for(int j=0;j<m_;++j){ua+=v(6+j)*B(j,x,0);eps+=v(6+j)*B(j,x,1);va+=v(6+m_+j)*C(j,x,0);kap+=v(6+m_+j)*C(j,x,2);vl+=v(6+m_+j)*C(j,x,1);}eps/=h_;kap/=(h_*h_);vl/=h_;
 double ux=(v(0)+v(3))/2+h_*(x-.5)*(ct-1)+ct*ua-st*va,uy=(v(1)+v(4))/2+h_*(x-.5)*st+st*ua+ct*va;
 return {{"element",e},{"xi",x},{"S",h_*(e+x)},{"u",{ux,uy}},{"position",{origin_(0)+h_*(e+x)+ux,origin_(1)+uy}},{"rotation",angle+vl},{"epsilon",eps},{"curvature",kap},{"N",E_*A_*eps},{"M",E_*I_*kap},{"element_delta_theta",delta},{"mean_angle",angle}};
}
void CorotationalBeamVarForm::write_state(const std::string&label,const Eigen::VectorXd&u,double par,const json&history)const{
 auto dir=std::filesystem::path(resolve_output_path(label));std::filesystem::create_directories(dir);require(!std::filesystem::exists(dir/"state.json"),"refusing state overwrite");auto a=assemble(u,par);
 json d={{"parameter",par},{"dofs",arr(u)},{"internal",arr(a.internal)},{"external",arr(a.external)},{"residual",arr(a.residual)},{"strain_energy",a.U},{"external_potential_work",a.W},{"scaled_free_residual",residual_norm(a.residual,par)},{"iterations",history},{"fields",json::array()},{"tip_displacement",arr(u.segment<2>(3*n_))}};
 for(int e=0;e<n_;++e)for(int j=0;j<=16;++j)d["fields"].push_back(field(e,double(j)/16,u));
 write_json(dir/"state.json",d);matrix(dir/"internal_tangent.mtx",a.Ki);matrix(dir/"external_tangent.mtx",a.Ke);matrix(dir/"tangent.mtx",a.K);
}
void CorotationalBeamVarForm::advance(Eigen::VectorXd&u,double&current,double target,int depth){
 require(depth<40&&std::abs(target-current)>=1e-8,"continuation diagnostic step/depth limit; unresolved trial retained");Eigen::VectorXd candidate=u;json prediction={{"used",false}};auto base=assemble(u,current);StiffnessMatrix kr=reduction_.transpose()*base.K*reduction_;Eigen::VectorXd derivative=Eigen::VectorXd::Zero(ndof_);derivative.segment<2>(3*n_)=tip_rate_;Eigen::SparseLU<StiffnessMatrix>predictor;predictor.compute(kr);if(predictor.info()==Eigen::Success){Eigen::VectorXd du=predictor.solve(reduction_.transpose()*derivative);if(predictor.info()==Eigen::Success&&du.allFinite()){candidate+=(target-current)*(reduction_*du);prediction={{"used",true},{"base_parameter",current},{"increment",target-current},{"full_predictor",arr(reduction_*du)}};}}json history;bool ok=equilibrium(candidate,target,history);std::string label=(ok?"state_":"failed_")+std::to_string(state_index_++);write_state(label,candidate,target,history);states_.push_back({{"label",label},{"parameter",target},{"accepted",ok},{"subdivision_depth",depth},{"predictor",prediction}});
 if(ok){u=candidate;current=target;return;}double middle=(current+target)/2;advance(u,current,middle,depth+1);advance(u,current,target,depth+1);
}
void CorotationalBeamVarForm::solve_problem(Eigen::MatrixXd&sol,const InitialConditionOverride*ic,const ForwardStepCallback&){
 if(job_.value("arithmetic",std::string("double"))=="dd"){require(ic==nullptr,"external initial override unsupported");nonlinear_precision::Engine engine(job_,quad_,summary_,job_.at("output").get<std::string>());summary_=engine.solve(sol);stats.num_dofs=ndof_;return;}
 require(ic==nullptr,"external initial override unsupported");Eigen::VectorXd u=prescribed_;if(job_.contains("initial_dofs")){const auto&a=job_["initial_dofs"];require(a.size()==ndof_,"wrong initial state length");for(int i=0;i<ndof_;++i)u(i)=a[i];require(u.allFinite(),"nonfinite initial state");}
 std::string op=job_.at("operation");if(op=="evaluate"){const auto&a=job_.at("evaluation_dofs");require(a.size()==ndof_,"wrong evaluation state length");for(int i=0;i<ndof_;++i)u(i)=a[i];double par=job_.at("parameters").at(0);write_state("evaluation",u,par,json::array());states_.push_back({{"label","evaluation"},{"parameter",par},{"accepted",false},{"mode","prescribed field evaluation"}});}
 else{const auto&params=job_.at("parameters");require(params.is_array()&&!params.empty(),"nonempty path required");double current=params[0];json hist;bool ok=equilibrium(u,current,hist);write_state("state_0",u,current,hist);state_index_=1;states_.push_back({{"label","state_0"},{"parameter",current},{"accepted",ok}});require(ok,"initial equilibrium failed; complete trial saved");for(int j=1;j<params.size();++j){double target=params[j];require(std::isfinite(target)&&target>current,"strictly increasing path required");advance(u,current,target,0);}}
 sol=u;summary_["states"]=states_;summary_["complete"]=true;stats.num_dofs=ndof_;
}
void CorotationalBeamVarForm::save_json(const Eigen::MatrixXd&,std::ostream&out)const{out<<summary_.dump(2)<<'\n';}
void CorotationalBeamVarForm::export_data(const Eigen::MatrixXd&)const{write_json(resolve_output_path("native.json"),summary_);matrix(resolve_output_path("reduction.mtx"),reduction_);}
}
