#include "LinearRodVarForm.hpp"
#include <polyfem/quadrature/LineQuadrature.hpp>
#include <polyfem/io/MatrixIO.hpp>
#include <polyfem/utils/Logger.hpp>
#include <polysolve/linear/Solver.hpp>
#include <unsupported/Eigen/SparseExtra>
#include <fstream>
#include <iomanip>
#include <map>
#include <set>
#include <cmath>
#include <numeric>
#include <functional>
namespace polyfem::varform {
namespace {
void require(bool b,const std::string &s){if(!b)log_and_throw_error("LinearRod: {}",s);}
Eigen::Vector3d vec(const json &j){require(j.is_array()&&j.size()==3,"three vector required");return {j[0].get<double>(),j[1].get<double>(),j[2].get<double>()};}
}
void LinearRodVarForm::reset(){space_.reset();model_=json();diagnostics_=json::object();nodes_.clear();members_.clear();elements_.clear();K_.resize(0,0);R_.resize(0,0);}
void LinearRodVarForm::init(const std::string &f,const Units &u,const json &a,const std::string &out){
 VarForm::init(f,u,a,out);
 require(!args.contains("time")||args["time"].is_null(),"static linear rods only");
 require(!args["contact"]["enabled"].get<bool>(),"contact unsupported");
 std::ifstream in(resolve_input_path(args.at("materials").at("rod_file").get<std::string>()));require(in.good(),"cannot open rod_file");in>>model_;
 const std::set<std::string> allowed{"model","label","nodes","joint_basis","members","dirichlet","nodal_loads","probes","equal_displacement"};
 for(auto it=model_.begin();it!=model_.end();++it)require(allowed.count(it.key()),"unknown model key: "+it.key());
 require(model_.at("model")=="small_strain_axial_rods","unsupported rod model");
 degree_=args["space"]["discr_order"];require(degree_>=1&&degree_<=5,"degree1..5 required");
 gauss_=args["space"]["advanced"]["quadrature_order"];require(gauss_>=degree_+1&&gauss_<=50,"full integration p+1..50 required");
 const auto &qb=model_.at("joint_basis");require(qb.size()==3&&qb[0].is_array(),"joint_basis must be3 by dimension");
 int d=qb[0].size();require(d>=1&&d<=3,"joint dimension1..3 required");Q_.resize(3,d);
 for(int i=0;i<3;++i){require(qb[i].size()==d,"joint_basis rectangular required");for(int j=0;j<d;++j)Q_(i,j)=qb[i][j];}
 require(Q_.allFinite()&&(Q_.transpose()*Q_-Eigen::MatrixXd::Identity(d,d)).cwiseAbs().maxCoeff()<1e-12,"joint_basis columns must be orthonormal");
 nj_=model_.at("nodes").size();require(nj_>=2,"at least2 joints required");
 diagnostics_["pipeline"]="PolyFEM State -> VarFormFactory -> LinearRodVarForm -> FESpace/LineQuadrature -> polysolve";
 diagnostics_["model"]=model_;diagnostics_["degree"]=degree_;diagnostics_["gauss_points"]=gauss_;
}
void LinearRodVarForm::load_mesh(const mesh::Mesh &mesh,const json &){
 require(mesh.dimension()==2&&!mesh.is_volume(),"carrier must be2D");int n=0;
 for(const auto &m:model_.at("members")){int k=m.at("elements");require(k>0,"positive element count required");n+=k;}
 require(n>0&&mesh.n_elements()==n,"carrier element count mismatch");
}
void LinearRodVarForm::lagrange(int p,double x,Eigen::VectorXd &N,Eigen::VectorXd &D){
 N.resize(p+1);D.resize(p+1);
 for(int i=0;i<=p;++i){double a=1,b=0,xi=double(i)/p;
  for(int j=0;j<=p;++j)if(j!=i)a*=(x-double(j)/p)/(xi-double(j)/p);
  for(int j=0;j<=p;++j)if(j!=i){double z=1/(xi-double(j)/p);for(int k=0;k<=p;++k)if(k!=i&&k!=j)z*=(x-double(k)/p)/(xi-double(k)/p);b+=z;}
  N(i)=a;D(i)=b;
 }
}
void LinearRodVarForm::build_basis(mesh::Mesh &,bool,const json &){
 nodes_.clear();members_.clear();elements_.clear();for(const auto &n:model_["nodes"])nodes_.push_back(vec(n));
 for(const auto &item:model_.at("members")){
  Member m;m.a=item.at("nodes").at(0);m.b=item.at("nodes").at(1);m.n=item.at("elements");m.E=item.at("E");m.A=item.at("A");
  double alpha=item.value("alpha",0.0),dT=item.value("temperature_change",0.0);
  require(std::isfinite(alpha)&&std::isfinite(dT),"finite thermal expansion and temperature required");
  m.thermal_strain=alpha*dT;require(std::isfinite(m.thermal_strain),"finite thermal strain required");
  require(m.a>=0&&m.b>=0&&m.a<nj_&&m.b<nj_&&m.a!=m.b,"invalid member endpoints");
  require(std::isfinite(m.E)&&std::isfinite(m.A)&&m.E>0&&m.A>0,"positive finite E and A required");
  m.t=nodes_[m.b]-nodes_[m.a];m.L=m.t.norm();require(m.L>1e-14,"zero length member");m.t/=m.L;
  require((m.t-Q_*(Q_.transpose()*m.t)).norm()<1e-12,"member outside joint subspace");
  m.nodes.push_back(m.a);for(int i=1;i<m.n*degree_;++i){double s=double(i)/(m.n*degree_);m.nodes.push_back(nodes_.size());nodes_.push_back((1-s)*nodes_[m.a]+s*nodes_[m.b]);}m.nodes.push_back(m.b);
  for(int e=0;e<m.n;++e)elements_.push_back({int(members_.size()),e});members_.push_back(m);
 }
 space_.n_bases=nodes_.size();space_.value_dim=3;space_.disc_orders=Eigen::VectorXi::Constant(elements_.size(),degree_);space_.bases=std::make_shared<std::vector<basis::ElementBases>>(elements_.size());
 for(int e=0;e<elements_.size();++e){auto ij=elements_[e];auto &eb=(*space_.bases)[e];eb.bases.resize(degree_+1);const auto &m=members_[ij[0]];
  for(int i=0;i<=degree_;++i){int id=m.nodes[ij[1]*degree_+i];RowVectorNd x(3);x=nodes_[id].transpose();auto &b=eb.bases[i];b.init(degree_,id,i,x);
   b.set_basis([this,i](const Eigen::MatrixXd &x,Eigen::MatrixXd &v){v.resize(x.rows(),1);for(int k=0;k<x.rows();++k){Eigen::VectorXd N,D;lagrange(degree_,x(k,0),N,D);v(k,0)=N(i);}});
   b.set_grad([this,i](const Eigen::MatrixXd &x,Eigen::MatrixXd &v){v=Eigen::MatrixXd::Zero(x.rows(),2);for(int k=0;k<x.rows();++k){Eigen::VectorXd N,D;lagrange(degree_,x(k,0),N,D);v(k,0)=D(i);}});
  }
  eb.set_quadrature([this](quadrature::Quadrature &q){quadrature::LineQuadrature().get_quadrature(gauss_,q);});
 }
 reduction();
}
void LinearRodVarForm::reduction(){
 int d=Q_.cols(),nl=nj_*d+nodes_.size()-nj_;std::vector<Eigen::Triplet<double>> t;
 auto add=[&](int row,int col,double v){if(v!=0)t.emplace_back(row,col,v);};
 for(int j=0;j<nj_;++j)for(int c=0;c<3;++c)for(int k=0;k<d;++k)add(3*j+c,d*j+k,Q_(c,k));
 for(const auto &m:members_){Eigen::MatrixXd P=(Eigen::Matrix3d::Identity()-m.t*m.t.transpose())*Q_;
  for(int i=1;i<m.nodes.size()-1;++i){int j=m.nodes[i];double s=double(i)/(m.nodes.size()-1);
   for(int c=0;c<3;++c){add(3*j+c,nj_*d+j-nj_,m.t(c));for(int k=0;k<d;++k){add(3*j+c,d*m.a+k,(1-s)*P(c,k));add(3*j+c,d*m.b+k,s*P(c,k));}}
  }
 }
 StiffnessMatrix T(3*nodes_.size(),nl);T.setFromTriplets(t.begin(),t.end());
 // Equality constraints merge retained joint coordinates exactly. Interior
 // axial coordinates remain distinct; no penalty or artificial bending enters.
 std::vector<int> parent(nl);std::iota(parent.begin(),parent.end(),0);
 std::function<int(int)> root=[&](int a){return parent[a]==a?a:parent[a]=root(parent[a]);};
 for(const auto &group:model_.value("equal_displacement",json::array())){
  int c=group.at("component");require(c>=0&&c<d,"equality component follows joint_basis");
  const auto &ids=group.at("nodes");require(ids.is_array()&&ids.size()>=2,"equality needs at least two joints");
  int first=-1;for(const auto &j:ids){int node=j;require(node>=0&&node<nj_,"equality must reference joint");int a=root(d*node+c);if(first<0)first=a;else parent[a]=root(first);}
 }
 std::map<int,double> bc;
 for(const auto &b:model_.value("dirichlet",json::array())){int node=b.at("node");require(node>=0&&node<nj_,"BC must reference joint");const auto &v=b.at("values");require(v.size()==d,"BC values follow joint_basis columns");
  for(int k=0;k<d;++k)if(!v[k].is_null()){int id=root(d*node+k);double x=v[k];require(std::isfinite(x),"finite Dirichlet value required");require(!bc.count(id)||std::abs(bc[id]-x)<1e-13,"conflicting Dirichlet value in equality group");bc[id]=x;}
 }
 Eigen::VectorXd prescribed=Eigen::VectorXd::Zero(nl);std::vector<int> mapping(nl,-1);int nfree=0;
 std::map<int,int> free_groups;
 for(int i=0;i<nl;++i){int r=root(i);if(bc.count(r))prescribed(i)=bc[r];else{if(!free_groups.count(r))free_groups[r]=nfree++;mapping[i]=free_groups[r];}}
 prescribed_=T*prescribed;t.clear();for(int j=0;j<T.outerSize();++j)if(mapping[j]>=0)for(StiffnessMatrix::InnerIterator it(T,j);it;++it)add(it.row(),mapping[j],it.value());
 R_.resize(3*nodes_.size(),nfree);R_.setFromTriplets(t.begin(),t.end());
 diagnostics_["joint_count"]=nj_;diagnostics_["full_dofs"]=space_.ndof();diagnostics_["latent_dofs_before_BC"]=nl;diagnostics_["free_dofs"]=nfree;
 diagnostics_["equality_constraint_groups"]=model_.value("equal_displacement",json::array());
}
void LinearRodVarForm::assemble_rhs(const mesh::Mesh &){
 mechanical_rhs_=Eigen::VectorXd::Zero(space_.ndof());thermal_rhs_=mechanical_rhs_;
 for(const auto &load:model_.value("nodal_loads",json::array())){int id=load.at("node");require(id>=0&&id<nj_,"load must reference joint");Eigen::Vector3d f=vec(load.at("value"));require((f-Q_*(Q_.transpose()*f)).norm()<1e-12*std::max(1.0,f.norm()),"load outside retained joint subspace");mechanical_rhs_.segment<3>(3*id)+=f;}
 for(int e=0;e<elements_.size();++e){auto ij=elements_[e];const auto &m=members_[ij[0]];const auto &eb=(*space_.bases)[e];quadrature::Quadrature q;eb.compute_quadrature(q);std::vector<assembler::AssemblyValues> values;eb.evaluate_grads(q.points,values);
  for(int i=0;i<=degree_;++i){double v=0;for(int k=0;k<q.weights.size();++k)v+=q.weights(k)*values[i].grad(k,0)*m.E*m.A*m.thermal_strain;
   int a=m.nodes[ij[1]*degree_+i];thermal_rhs_.segment<3>(3*a)+=v*m.t;
  }
 }
 rhs_=mechanical_rhs_+thermal_rhs_;
}
json LinearRodVarForm::evaluate(int im,double s,const Eigen::VectorXd &u)const{
 require(im>=0&&im<members_.size()&&s>=0&&s<=1,"probe outside member");const auto &m=members_[im];int e=std::min(int(s*m.n),m.n-1);double x=s*m.n-e;
 Eigen::VectorXd N,D;lagrange(degree_,x,N,D);Eigen::Vector3d v=Eigen::Vector3d::Zero();double eps=0;
 for(int i=0;i<=degree_;++i){int id=m.nodes[e*degree_+i];v+=N(i)*u.segment<3>(3*id);eps+=D(i)*m.n/m.L*m.t.dot(u.segment<3>(3*id));}
 return json{{"member",im},{"s",s},{"u",{v(0),v(1),v(2)}},{"strain",eps},{"thermal_strain",m.thermal_strain},{"mechanical_strain",eps-m.thermal_strain},{"stress",m.E*(eps-m.thermal_strain)},{"axial_force",m.E*m.A*(eps-m.thermal_strain)}};
}
void LinearRodVarForm::solve_problem(Eigen::MatrixXd &u,const InitialConditionOverride *initial,const ForwardStepCallback &){
 require(initial==nullptr,"initial data unsupported");std::vector<Eigen::Triplet<double>> trips;
 for(int e=0;e<elements_.size();++e){auto ij=elements_[e];const auto &m=members_[ij[0]];const auto &eb=(*space_.bases)[e];quadrature::Quadrature q;eb.compute_quadrature(q);std::vector<assembler::AssemblyValues> values;eb.evaluate_grads(q.points,values);
  for(int i=0;i<=degree_;++i)for(int j=0;j<=degree_;++j){double v=0;for(int k=0;k<q.weights.size();++k)v+=q.weights(k)*values[i].grad(k,0)*values[j].grad(k,0)*m.E*m.A*m.n/m.L;
   int a=m.nodes[ij[1]*degree_+i],b=m.nodes[ij[1]*degree_+j];for(int c=0;c<3;++c)for(int d=0;d<3;++d)trips.emplace_back(3*a+c,3*b+d,v*m.t(c)*m.t(d));
  }
 }
 K_.resize(space_.ndof(),space_.ndof());K_.setFromTriplets(trips.begin(),trips.end());K_.makeCompressed();
 StiffnessMatrix Kr=R_.transpose()*K_*R_;Eigen::VectorXd fr=R_.transpose()*(rhs_-K_*prescribed_),x=Eigen::VectorXd::Zero(fr.size());
 if(fr.size()){auto s=polysolve::linear::Solver::create(args["solver"]["linear"],logger());s->analyze_pattern(Kr,Kr.rows());s->factorize(Kr);s->solve(fr,x);s->get_info(stats.solver_info);}
 require(x.allFinite(),"nonfinite solution");u=prescribed_+R_*x;reaction_=K_*u.col(0)-rhs_;Eigen::VectorXd residual=R_.transpose()*reaction_;
 double thermal_constant=0;for(const auto &m:members_)thermal_constant+=.5*m.E*m.A*m.L*m.thermal_strain*m.thermal_strain;
 diagnostics_["free_residual_linf"]=residual.size()?residual.lpNorm<Eigen::Infinity>():0.;
 diagnostics_["elastic_quadratic_energy"]=.5*u.col(0).dot(K_*u.col(0));
 diagnostics_["thermal_linear_work"]=u.col(0).dot(thermal_rhs_);diagnostics_["thermal_constant_energy"]=thermal_constant;
 diagnostics_["strain_energy"]=.5*u.col(0).dot(K_*u.col(0))-u.col(0).dot(thermal_rhs_)+thermal_constant;
 diagnostics_["load_work"]=u.col(0).dot(rhs_);diagnostics_["mechanical_load_work"]=u.col(0).dot(mechanical_rhs_);diagnostics_["support_and_constraint_work"]=u.col(0).dot(reaction_);
 diagnostics_["support_work"]=u.col(0).dot(reaction_);
 diagnostics_["joint_results"]=json::array();for(int j=0;j<nj_;++j)diagnostics_["joint_results"].push_back({{"node",j},{"u",{u(3*j),u(3*j+1),u(3*j+2)}},{"reaction",{reaction_(3*j),reaction_(3*j+1),reaction_(3*j+2)}}});
 diagnostics_["probes"]=json::array();for(const auto &p:model_.value("probes",json::array())){auto v=evaluate(p.at("member"),p.at("s"),u.col(0));v["name"]=p.at("name");diagnostics_["probes"].push_back(v);}
 stats.num_dofs=space_.ndof();stats.nn_zero=K_.nonZeros();
}
io::OutputSpace LinearRodVarForm::output_space()const{io::OutputSpace s;s.mesh=mesh_.get();return s;}
void LinearRodVarForm::save_json(const Eigen::MatrixXd &,std::ostream &out)const{out<<std::setw(2)<<diagnostics_<<std::endl;}
void LinearRodVarForm::export_data(const Eigen::MatrixXd &u)const{
 Eigen::saveMarket(K_,resolve_output_path("rod_stiffness.mtx"));Eigen::saveMarket(R_,resolve_output_path("rod_reduction.mtx"));
 io::write_matrix(resolve_output_path("rod_rhs.txt"),rhs_);io::write_matrix(resolve_output_path("rod_prescribed.txt"),prescribed_);io::write_matrix(resolve_output_path("rod_solution.txt"),u);io::write_matrix(resolve_output_path("rod_reactions.txt"),reaction_);
 io::write_matrix(resolve_output_path("rod_thermal_rhs.txt"),thermal_rhs_);io::write_matrix(resolve_output_path("rod_mechanical_rhs.txt"),mechanical_rhs_);
 std::ofstream f(resolve_output_path("rod_diagnostics.json"));f<<std::setw(2)<<diagnostics_<<std::endl;
 json meta{{"node_positions",json::array()},{"member_nodes",json::array()},{"elements",elements_},{"degree",degree_},{"ordering","global xyz displacements; first all joints then each member interior nodal points"},{"joint_basis",model_["joint_basis"]}};
 for(auto x:nodes_)meta["node_positions"].push_back({x(0),x(1),x(2)});for(const auto &m:members_)meta["member_nodes"].push_back(m.nodes);
 std::ofstream mf(resolve_output_path("rod_metadata.json"));mf<<std::setw(2)<<meta<<std::endl;
}
}
