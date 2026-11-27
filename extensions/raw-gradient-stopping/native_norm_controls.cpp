#include <polyfem/solver/NLProblem.hpp>
#include <polyfem/solver/forms/lagrangian/BCLagrangianForm.hpp>
#include "RawGradientPolicy.hpp"
#include <iostream>
#include <iomanip>
#include <limits>
int main(){try{
 using namespace polyfem;using namespace polyfem::solver;
 using Norm=polysolve::nonlinear::NormType;
 json rows=json::array();bool pass=true;
 for(int n:{3,100})for(double mass:{1e-12,1.,1e12}) {
  StiffnessMatrix M(n,n);M.setIdentity();M*=mass;
  NLProblem problem(n,0.,{},{},nullptr,.0001,1e18,M,2);
  Eigen::VectorXd g=Eigen::VectorXd::Constant(n,3e-5);g(1)=-3e-5;g(n-1)=0.;
  raw_gradient_v1::enabled=false;double old=problem.grad_norm(g,Norm::EUCLIDEAN);
  raw_gradient_v1::enable("raw_free_component_v1");double actual=problem.grad_norm(g,Norm::EUCLIDEAN);double scaling=problem.grad_norm_rescaling(Norm::EUCLIDEAN);
  const double expected=g.cwiseAbs().maxCoeff();bool ok=old==g.norm()&&actual==expected&&scaling==1.;pass=pass&&ok;
  rows.push_back({{"n",n},{"mass",mass},{"raw",actual},{"old_l2",old},{"scaling",scaling},{"pass",ok}});
 }
 StiffnessMatrix M(8,8);M.setIdentity();Eigen::MatrixXd target=Eigen::MatrixXd::Zero(8,1);target(0)=.125;target(1)=-.5;target(5)=.75;
 BCLagrangianForm bc(8,{0,1,5},M,0,target);
 Eigen::VectorXd full(8);full<<1e20,-1e20,1e-6,-2e-6,3e-6,1e20,-4e-6,5e-6;
 Eigen::VectorXd free=full;bc.project_gradient(free);
 StiffnessMatrix Mfree(5,5);Mfree.setIdentity();NLProblem fp(5,0.,{},{},nullptr,1.,1.,Mfree,2);
 double v=fp.grad_norm(free,Norm::EUCLIDEAN);bool selector=v==5e-6;pass=pass&&selector;
 Eigen::VectorXd zero=Eigen::VectorXd::Zero(5);bool zero_ok=fp.grad_norm(zero,Norm::EUCLIDEAN)==0.;pass=pass&&zero_ok;
 int rejected=0;try{raw_gradient_v1::enable("invalid");}catch(const std::exception&){++rejected;}
 Eigen::VectorXd nan=zero;nan(0)=std::numeric_limits<double>::quiet_NaN();try{fp.grad_norm(nan,Norm::EUCLIDEAN);}catch(const std::exception&){++rejected;}
 Eigen::VectorXd inf=zero;inf(0)=std::numeric_limits<double>::infinity();try{fp.grad_norm(inf,Norm::EUCLIDEAN);}catch(const std::exception&){++rejected;}
 pass=pass&&rejected==3;
 json result{{"rows",rows},{"constraint_selector_pass",selector},{"projected_components",std::vector<double>(free.data(),free.data()+free.size())},{"zero_pass",zero_ok},{"negative_guards_rejected",rejected},{"all_passed",pass}};
 std::cout<<std::setw(2)<<result<<'\n';return pass?0:2;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 2;}}
