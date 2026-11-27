#include <polyfem/State.hpp>
#include "RawGradientPolicy.hpp"
#include <polyfem/varforms/NonlinearElasticVarForm.hpp>
#include <polyfem/solver/forms/Form.hpp>
#include <unsupported/Eigen/SparseExtra>
#include <fstream>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <set>
namespace polyfem::test {
class VarFormTestAccess {public:static const std::vector<int> &fixed(const varform::ElasticVarForm &f){return f.boundary_.boundary_nodes;}};
}
using polyfem::json;
void require(bool ok,const std::string &s){if(!ok)throw std::runtime_error(s);}
void write17(const std::filesystem::path &p,const Eigen::MatrixXd &a){std::ofstream f(p);f<<std::setprecision(17)<<a<<'\n';}
void writeMarket17(const std::filesystem::path &p,const polyfem::StiffnessMatrix &a){
 std::ofstream f(p);require(f.good(),"cannot write tangent");f<<"%%MatrixMarket matrix coordinate real general\n"<<a.rows()<<' '<<a.cols()<<' '<<a.nonZeros()<<'\n'<<std::setprecision(17);
 for(int j=0;j<a.outerSize();++j)for(polyfem::StiffnessMatrix::InnerIterator it(a,j);it;++it)f<<it.row()+1<<' '<<it.col()+1<<' '<<it.value()<<'\n';
}
int main(int argc,char **argv){try{
 require(argc==2,"Usage: LargeDeformation_bin.exe driver.json");
 std::ifstream input(argv[1]);require(input.good(),"driver input missing");json job=json::parse(input,nullptr,false);require(!job.is_discarded(),"invalid JSON/nonfinite numeric input");
 const std::set<std::string> keys{"config","output","initial_solution","evaluate_affine","evaluate_initial","gradient_policy"};for(auto it=job.begin();it!=job.end();++it)require(keys.count(it.key()),"unsupported driver key");
 require(job.contains("gradient_policy"),"explicit gradient policy required");raw_gradient_v1::enable(job.at("gradient_policy").get<std::string>());
 auto out=std::filesystem::absolute(job.at("output").get<std::string>());std::filesystem::create_directories(out);require(!std::filesystem::exists(out/"native.json"),"output already exists");
 std::string cp=job.at("config");std::ifstream cf(cp);json cfg;cf>>cfg;require(cfg.at("materials").at("type")=="SaintVenant","driver requires original SaintVenant material");require(cfg.at("materials").at("nu").get<double>()==0,"only exactnu0 plane-stress reduction admitted");cfg["root_path"]=cp;cfg["output"]["directory"]=out.string();
 for(const auto &key : {"nonlinear","augmented_lagrangian"}) {const auto &settings=key==std::string("nonlinear")?cfg.at("solver").at(key):cfg.at("solver").at(key).at("nonlinear");require(settings.at("norm_type")=="Euclidean","raw policy requires isolated Euclidean dispatch");require(settings.at("grad_norm_tol").get<double>()>0 && std::isfinite(settings.at("grad_norm_tol").get<double>()),"invalid raw tolerance");}
 polyfem::State state;state.set_max_threads(1);state.init_logger(std::cout,spdlog::level::info);state.init(cfg,true);state.load_mesh();
 auto form=std::dynamic_pointer_cast<polyfem::varform::NonlinearElasticVarForm>(state.variational_formulation);require(bool(form),"nonlinear native form not constructed");form->prepare_for_embedding();
 const auto &space=form->embedding_space();Eigen::MatrixXd nodes=Eigen::MatrixXd::Zero(space.n_bases,2);std::vector<bool> seen(space.n_bases,false);json cells=json::array();
 for(const auto &eb:space.basis_list()){
  json ids=json::array();for(const auto &b:eb.bases){require(b.global().size()==1&&std::abs(b.global()[0].val-1)<1e-14,"unsupported constrained basis");const auto &g=b.global()[0];require(g.node.size()==2,"2D nodes required");nodes.row(g.index)=g.node;seen[g.index]=true;ids.push_back(g.index);}cells.push_back(ids);
 }
 for(bool b:seen)require(b,"incomplete exported nodes");
 Eigen::MatrixXd u=Eigen::MatrixXd::Zero(2*space.n_bases,1);
 if(job.contains("initial_solution")&&!job["initial_solution"].is_null()){
  std::ifstream f(job["initial_solution"].get<std::string>());require(f.good(),"missing initial solution");for(int i=0;i<u.rows();++i)require(bool(f>>u(i)),"wrong initial solution length");double extra;require(!(f>>extra),"extra initial DOF");require(u.allFinite(),"nonfinite initial solution");
 }
 bool affine=job.contains("evaluate_affine")&&!job["evaluate_affine"].is_null();bool initial_eval=job.value("evaluate_initial",false);require(!(affine&&initial_eval),"conflicting evaluation modes");require(!initial_eval||(job.contains("initial_solution")&&!job["initial_solution"].is_null()),"field evaluation requires initial_solution");bool evaluation=affine||initial_eval;
 if(affine){auto a=job["evaluate_affine"];Eigen::Matrix2d A;Eigen::Vector2d b;for(int i=0;i<2;++i){b(i)=a["b"][i];for(int j=0;j<2;++j)A(i,j)=a["A"][i][j];}require(A.allFinite()&&b.allFinite(),"nonfinite affine field");for(int i=0;i<nodes.rows();++i)u.block<2,1>(2*i,0)=A*nodes.row(i).transpose()+b;}
 bool solve_success=true;std::string solve_error;
 if(evaluation){form->init_forms_for_embedding(u,0);}
 else{polyfem::varform::InitialConditionOverride initial;initial.solution=u;try{form->solve(u,&initial);}catch(const std::exception &e){solve_success=false;solve_error=e.what();std::cerr<<"Native nonlinear solve failed; preserving returned terminal field: "<<solve_error<<'\n';}}
 write17(out/"solution17.txt",u);write17(out/"nodes17.txt",nodes);require(u.allFinite(),"nonfinite solution");
 json result{{"mode",evaluation?"native_field_evaluation":"native_nonlinear_solve"},{"native_solve_succeeded",solve_success},{"native_solve_error",solve_error},{"nodes",space.n_bases},{"ndof",u.rows()},{"cells",cells},{"fixed_dofs",polyfem::test::VarFormTestAccess::fixed(*form)},{"forms",json::array()},{"pipeline","PolyFEM State -> existing NonlinearElasticVarForm -> SaintVenant native assembler/bases -> existing nonlinear/linear solver"}};
 Eigen::VectorXd physical_gradient=Eigen::VectorXd::Zero(u.size());
 for(auto &f:form->embedding_forms()){
  f->set_project_to_psd(false);f->solution_changed(u.col(0));Eigen::VectorXd r;polyfem::StiffnessMatrix K;f->first_derivative(u.col(0),r);f->second_derivative(u.col(0),K);
  if(f->enabled()&&(f->name()=="elastic"||f->name()=="body"||f->name()=="pressure"))physical_gradient+=r;
  write17(out/(f->name()+"_gradient.txt"),r);writeMarket17(out/(f->name()+"_tangent.mtx"),K);
  result["forms"].push_back({{"name",f->name()},{"enabled",f->enabled()},{"energy",f->value(u.col(0))},{"weight",f->weight()},{"unprojected",!f->is_project_to_psd()}});
 }
 for(int index:polyfem::test::VarFormTestAccess::fixed(*form))physical_gradient(index)=0.;
 result["gradient_policy"]={{"name","raw_free_component_v1"},{"configuration_dispatch_alias","Euclidean in isolated opt-in NLProblem override only"},{"rescaling",1.},{"reported_raw_linf",physical_gradient.cwiseAbs().maxCoeff()},{"reported_euclidean_l2",physical_gradient.norm()},{"solver_tolerance",cfg["solver"]["nonlinear"]["grad_norm_tol"]},{"sample_columns",{"vector_size","unweighted_L2","unweighted_Linf"}},{"every_norm_evaluation",raw_gradient_v1::samples}};
 std::ofstream(out/"native.json")<<std::setw(2)<<result<<'\n';std::ofstream(out/"state-defaults.json")<<std::setw(2)<<state.args<<'\n';std::ofstream stats(out/"stats.json");form->save_json(u,stats);
 std::cout<<"Full precise native field/operator export complete\n";return solve_success?0:2;
 }catch(const std::exception &e){std::cerr<<"LargeDeformation: "<<e.what()<<'\n';return 2;}}
