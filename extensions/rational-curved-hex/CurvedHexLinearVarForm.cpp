#include "CurvedHexLinearVarForm.hpp"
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
namespace polyfem::varform {
namespace {
void require(bool b,const std::string &s){if(!b)log_and_throw_error("CurvedHexLinear: {}",s);}
const int sn[20][3]={{-1,-1,-1},{1,-1,-1},{1,1,-1},{-1,1,-1},{-1,-1,1},{1,-1,1},{1,1,1},{-1,1,1},{0,-1,-1},{1,0,-1},{0,1,-1},{-1,0,-1},{0,-1,1},{1,0,1},{0,1,1},{-1,0,1},{-1,-1,0},{1,-1,0},{1,1,0},{-1,1,0}};
Eigen::Vector3d vec(const json &a){require(a.size()==3,"3vector required");Eigen::Vector3d v(a[0].get<double>(),a[1].get<double>(),a[2].get<double>());require(v.allFinite(),"nonfinite input");return v;}
}
void CurvedHexLinearVarForm::reset(){space_.reset();model_=json();diagnostics_=json::object();cells_.clear();nodes_.clear();fixed_.clear();free_.clear();K_.resize(0,0);}
void CurvedHexLinearVarForm::init(const std::string &name,const Units &units,const json &a,const std::string &out){
 VarForm::init(name,units,a,out);require(!args.contains("time")||args["time"].is_null(),"static only");require(!args["contact"]["enabled"].get<bool>(),"no contact support");
 std::ifstream f(resolve_input_path(args.at("materials").at("model_file").get<std::string>()));require(f.good(),"missing model_file");
 model_=json::parse(f,nullptr,false);require(!model_.is_discarded(),"invalid JSON or nonfinite numeric input");
 const std::set<std::string> allowed{"model","label","a","b","length","E","nu","torque","n","nz","shape"};
 for(auto it=model_.begin();it!=model_.end();++it)require(allowed.count(it.key()),"unknown model key "+it.key());
 require(model_.at("model")=="rational_elliptical_torsion_3d","unsupported model");shape_=model_.at("shape");require(shape_=="Q2"||shape_=="Q3","Q2/Q3 required");
 degree_=shape_=="Q3"?3:2;require(args["space"]["discr_order"]==degree_,"degree/shape mismatch");gauss_=args["space"]["advanced"]["quadrature_order"];require(gauss_>=degree_+1&&gauss_<=20,"full integration required");
 nsub_=model_.at("n");nz_=model_.at("nz");require(nsub_>0&&nz_>0,"positive subdivisions required");
 a_=model_.at("a");b_=model_.at("b");length_=model_.at("length");E_=model_.at("E");nu_=model_.at("nu");torque_=model_.at("torque");
 require(std::isfinite(a_)&&std::isfinite(b_)&&std::isfinite(length_)&&std::isfinite(E_)&&std::isfinite(nu_)&&std::isfinite(torque_),"finite parameters required");
 require(a_>0&&b_>0&&length_>0&&E_>0&&nu_>-1&&nu_<.5,"physical parameters invalid");
 const double mu=E_/(2*(1+nu_)),lambda=E_*nu_/((1+nu_)*(1-2*nu_));C_.setZero();
 C_.topLeftCorner<3,3>().setConstant(lambda);for(int i=0;i<3;++i)C_(i,i)+=2*mu;for(int i=3;i<6;++i)C_(i,i)=mu;
 diagnostics_["pipeline"]="PolyFEM State -> isolated CurvedHexLinearVarForm analytic geometry -> 3D FESpace/LineQuadrature -> polysolve";diagnostics_["model"]=model_;
}
void CurvedHexLinearVarForm::load_mesh(const mesh::Mesh &m,const json &){require(m.dimension()==2&&m.n_elements()==3*nsub_*nsub_*nz_,"carrier must enumerate physical3D cells");}

void CurvedHexLinearVarForm::serendipity(const Eigen::Vector3d &x,Eigen::VectorXd &N,Eigen::MatrixXd &D){
 N.resize(20);D.resize(20,3);
 for(int i=0;i<8;++i){double f[3];double g=-2;for(int a=0;a<3;++a){f[a]=1+sn[i][a]*x(a);g+=sn[i][a]*x(a);}N(i)=.125*f[0]*f[1]*f[2]*g;for(int a=0;a<3;++a)D(i,a)=.125*sn[i][a]*f[(a+1)%3]*f[(a+2)%3]*(g+f[a]);}
 for(int i=8;i<20;++i){int a=sn[i][0]==0?0:(sn[i][1]==0?1:2),b=(a+1)%3,c=(a+2)%3;double v=1-x(a)*x(a),fb=1+sn[i][b]*x(b),fc=1+sn[i][c]*x(c);N(i)=.25*v*fb*fc;D(i,a)=-.5*x(a)*fb*fc;D(i,b)=.25*v*sn[i][b]*fc;D(i,c)=.25*v*fb*sn[i][c];}
}
void CurvedHexLinearVarForm::tensor(int p,const Eigen::Vector3d &x,Eigen::VectorXd &N,Eigen::MatrixXd &D){
 Eigen::MatrixXd v(3,p+1),d(3,p+1);for(int a=0;a<3;++a)for(int i=0;i<=p;++i){double xi=-1.+2.*i/p,vi=1,di=0;for(int j=0;j<=p;++j)if(j!=i)vi*=(x(a)-(-1.+2.*j/p))/(xi-(-1.+2.*j/p));for(int j=0;j<=p;++j)if(j!=i){double w=1/(xi-(-1.+2.*j/p));for(int k=0;k<=p;++k)if(k!=i&&k!=j)w*=(x(a)-(-1.+2.*k/p))/(xi-(-1.+2.*k/p));di+=w;}v(a,i)=vi;d(a,i)=di;}
 N.resize((p+1)*(p+1)*(p+1));D.resize(N.size(),3);int q=0;for(int k=0;k<=p;++k)for(int j=0;j<=p;++j)for(int i=0;i<=p;++i,++q){N(q)=v(0,i)*v(1,j)*v(2,k);D(q,0)=d(0,i)*v(1,j)*v(2,k);D(q,1)=v(0,i)*d(1,j)*v(2,k);D(q,2)=v(0,i)*v(1,j)*d(2,k);}
}
double CurvedHexLinearVarForm::denominator(const Cell &e,const Eigen::Vector3d &xi,Eigen::Vector3d &dW)const{
 const double r=.5*(1+e.center(0)+xi(0)/nsub_),s=.5*(1+e.center(1)+xi(1)/nsub_),w=std::cos(M_PI/8);
 auto D=[&](double t){return (1-t)*(1-t)+2*w*t*(1-t)+t*t;};
 auto dD=[&](double t){return -2*(1-t)+2*w*(1-2*t)+2*t;};
 dW.setZero();
 if(e.base==0){dW(0)=.5/nsub_*dD(r)*D(s);dW(1)=.5/nsub_*D(r)*dD(s);return D(r)*D(s);}
 if(e.base==1){dW(1)=.5/nsub_*dD(s);return D(s);}
 dW(0)=.5/nsub_*dD(r);return D(r);
}
void CurvedHexLinearVarForm::shape(const Cell &e,const Eigen::Vector3d &xi,Eigen::VectorXd &N,Eigen::MatrixXd &D)const{
 Eigen::VectorXd P;Eigen::MatrixXd DP;tensor(degree_,xi,P,DP);Eigen::Vector3d dW;double W=denominator(e,xi,dW);require(W>0,"positive rational denominator required");
 N.resize(P.size());D.resize(P.size(),3);int a=0;
 for(int k=0;k<=degree_;++k)for(int j=0;j<=degree_;++j)for(int i=0;i<=degree_;++i,++a){
  Eigen::Vector3d node(-1.+2.*i/degree_,-1.+2.*j/degree_,-1.+2.*k/degree_),unused;double Wi=denominator(e,node,unused);
  N(a)=Wi*P(a)/W;D.row(a)=Wi*(DP.row(a)/W-P(a)*dW.transpose()/(W*W));
 }
}
void CurvedHexLinearVarForm::geometry(const Cell &e,const Eigen::Vector3d &xi,Eigen::Vector3d &y,Eigen::Matrix3d &J)const{
 const double r=.5*(1+e.center(0)+xi(0)/nsub_),s=.5*(1+e.center(1)+xi(1)/nsub_),t=.5*(1+e.center(2)+xi(2)/nz_),c=.45,w=std::cos(M_PI/8),k=1/std::sqrt(2.),tan=std::tan(M_PI/8);
 auto curve=[&](double z){
  const double D=(1-z)*(1-z)+2*w*z*(1-z)+z*z,dD=-2*(1-z)+2*w*(1-2*z)+2*z;
  const double H=w*z*(1-z)+z*z,dH=w*(1-2*z)+2*z;
  const double C=(1-z)*(1-z)+2*w*z*(1-z)+k*z*z,dC=-2*(1-z)+2*w*(1-2*z)+2*k*z;
  const double S=2*w*tan*z*(1-z)+k*z*z,dS=2*w*tan*(1-2*z)+2*k*z;
  return std::array<double,6>{H/D,(dH*D-H*dD)/(D*D),C/D,(dC*D-C*dD)/(D*D),S/D,(dS*D-S*dD)/(D*D)};
 };
 Eigen::Matrix3d D=Eigen::Matrix3d::Zero();auto cr=curve(r),cs=curve(s);
 if(e.base==0){y={a_*c*cr[0],b_*c*cs[0],length_*t};D(0,0)=a_*c*cr[1];D(1,1)=b_*c*cs[1];}
 else if(e.base==1){y={a_*((1-r)*c+r*cs[2]),b_*((1-r)*c*cs[0]+r*cs[4]),length_*t};D(0,0)=a_*(cs[2]-c);D(0,1)=a_*r*cs[3];D(1,0)=b_*(cs[4]-c*cs[0]);D(1,1)=b_*((1-r)*c*cs[1]+r*cs[5]);}
 else{y={a_*((1-s)*c*cr[0]+s*cr[4]),b_*((1-s)*c+s*cr[2]),length_*t};D(0,0)=a_*((1-s)*c*cr[1]+s*cr[5]);D(0,1)=a_*(cr[4]-c*cr[0]);D(1,0)=b_*s*cr[3];D(1,1)=b_*(cr[2]-c);}
 D(2,2)=length_;J=D*Eigen::Vector3d(.5/nsub_,.5/nsub_,.5/nz_).asDiagonal();require(J.allFinite()&&J.determinant()>1e-16,"nonpositive exact rational Jacobian");
}
Eigen::MatrixXd CurvedHexLinearVarForm::strain_matrix(const Eigen::MatrixXd &g){Eigen::MatrixXd B=Eigen::MatrixXd::Zero(6,3*g.rows());for(int i=0;i<g.rows();++i){B(0,3*i)=g(i,0);B(1,3*i+1)=g(i,1);B(2,3*i+2)=g(i,2);B(3,3*i)=g(i,1);B(3,3*i+1)=g(i,0);B(4,3*i+1)=g(i,2);B(4,3*i+2)=g(i,1);B(5,3*i)=g(i,2);B(5,3*i+2)=g(i,0);}return B;}
void CurvedHexLinearVarForm::build_basis(mesh::Mesh &,bool,const json &){
 std::vector<Eigen::Vector3d> ref;if(shape_=="S20"){for(auto &s:sn)ref.emplace_back(s[0],s[1],s[2]);}else for(int k=0;k<=degree_;++k)for(int j=0;j<=degree_;++j)for(int i=0;i<=degree_;++i)ref.emplace_back(-1.+2.*i/degree_,-1.+2.*j/degree_,-1.+2.*k/degree_);
 std::map<std::array<long long,3>,int> ids;std::set<int> outer;
 for(int m=0;m<3;++m)for(int k=0;k<nz_;++k)for(int j=0;j<nsub_;++j)for(int i=0;i<nsub_;++i){Cell e;e.base=m;e.center={-1.+(2.*i+1)/nsub_,-1.+(2.*j+1)/nsub_,-1.+(2.*k+1)/nz_};for(auto &r:ref){Eigen::Vector3d x;Eigen::Matrix3d J;geometry(e,r,x,J);std::array<long long,3> key;for(int a=0;a<3;++a)key[a]=std::llround(x(a)*1e11);int id;if(ids.count(key)){id=ids[key];require((nodes_[id]-x).norm()<1e-10,"coordinate key collision");}else{id=nodes_.size();ids[key]=id;nodes_.push_back(x);}e.ids.push_back(id);if((e.center+r/nsub_).cwiseAbs().maxCoeff()>1-1e-12)outer.insert(id);}cells_.push_back(e);}
 space_.n_bases=nodes_.size();space_.value_dim=3;space_.disc_orders=Eigen::VectorXi::Constant(cells_.size(),degree_);space_.bases=std::make_shared<std::vector<basis::ElementBases>>(cells_.size());
 for(int e=0;e<cells_.size();++e){auto &eb=(*space_.bases)[e];eb.bases.resize(ref.size());for(int i=0;i<ref.size();++i){RowVectorNd x(3);x=nodes_[cells_[e].ids[i]].transpose();auto &b=eb.bases[i];b.init(degree_,cells_[e].ids[i],i,x);b.set_basis([this,i,e](const Eigen::MatrixXd &q,Eigen::MatrixXd &v){v.resize(q.rows(),1);for(int k=0;k<q.rows();++k){Eigen::VectorXd N;Eigen::MatrixXd D;shape(cells_[e],q.row(k).transpose(),N,D);v(k)=N(i);}});b.set_grad([this,i,e](const Eigen::MatrixXd &q,Eigen::MatrixXd &v){v.resize(q.rows(),3);for(int k=0;k<q.rows();++k){Eigen::VectorXd N;Eigen::MatrixXd D;shape(cells_[e],q.row(k).transpose(),N,D);v.row(k)=D.row(i);}});}
 eb.set_quadrature([this](quadrature::Quadrature &q){quadrature::Quadrature line;quadrature::LineQuadrature().get_quadrature(gauss_,line);int n=line.weights.size();q.points.resize(n*n*n,3);q.weights.resize(n*n*n);int s=0;for(int k=0;k<n;++k)for(int j=0;j<n;++j)for(int i=0;i<n;++i,++s){q.points.row(s)<<2*line.points(i,0)-1,2*line.points(j,0)-1,2*line.points(k,0)-1;q.weights(s)=8*line.weights(i)*line.weights(j)*line.weights(k);}});
 }
 u0_=Eigen::VectorXd::Zero(space_.ndof());std::map<int,double> bc;
 auto add=[&](int id,double value){require(std::isfinite(value),"nonfinite boundary");require(!bc.count(id)||std::abs(bc[id]-value)<1e-13,"conflicting prescribed values");bc[id]=value;};
 for(int i=0;i<nodes_.size();++i){
  const auto &x=nodes_[i];
  if(std::abs(x(0))<1e-10){add(3*i+1,0);add(3*i+2,0);}
  if(std::abs(x(1))<1e-10){add(3*i,0);add(3*i+2,0);}
  if(std::abs(x(2))<1e-10){add(3*i,0);add(3*i+1,0);}
 }
 for(int i=0;i<space_.ndof();++i)if(bc.count(i)){fixed_.push_back(i);u0_(i)=bc[i];}else free_.push_back(i);
 diagnostics_["nodes"]=nodes_.size();diagnostics_["cells"]=cells_.size();diagnostics_["basis"]=shape_;diagnostics_["gauss_per_axis"]=gauss_;diagnostics_["fixed_dofs"]=fixed_;diagnostics_["free_dofs"]=free_;
}
void CurvedHexLinearVarForm::assemble_rhs(const mesh::Mesh &){
 rhs_=Eigen::VectorXd::Zero(space_.ndof());quadrature::Quadrature line;quadrature::LineQuadrature().get_quadrature(gauss_,line);double moment=0;
 for(const auto &cell:cells_)if(std::abs(cell.center(2)-(1.-1./nz_))<1e-12){
  for(int i=0;i<line.weights.size();++i)for(int j=0;j<line.weights.size();++j){
   Eigen::Vector3d q(2*line.points(i,0)-1,2*line.points(j,0)-1,1),x;Eigen::Matrix3d J;geometry(cell,q,x,J);Eigen::VectorXd N;Eigen::MatrixXd D;shape(cell,q,N,D);
   double weight=4*line.weights(i)*line.weights(j)*J.col(0).cross(J.col(1)).norm();
   Eigen::Vector3d traction(-2*torque_*x(1)/(M_PI*a_*b_*b_*b_),2*torque_*x(0)/(M_PI*a_*a_*a_*b_),0);
   moment+=weight*x.cross(traction)(2);
   for(int a=0;a<cell.ids.size();++a)rhs_.segment<3>(3*cell.ids[a])+=weight*N(a)*traction;
  }
 }
 require(std::abs(moment)>1e-14,"nonzero torque required");double scale=torque_/(4*moment);rhs_*=scale;
 diagnostics_["traction_scale"]=scale;diagnostics_["unscaled_quarter_torque"]=moment;diagnostics_["target_quarter_torque"]=torque_/4;
}
void CurvedHexLinearVarForm::solve_problem(Eigen::MatrixXd &u,const InitialConditionOverride *initial,const ForwardStepCallback &){
 require(initial==nullptr,"no initial override");std::vector<Eigen::Triplet<double>> entries;double volume=0,minJ=1e300;
 for(int e=0;e<cells_.size();++e){const auto &cell=cells_[e];const auto &eb=(*space_.bases)[e];quadrature::Quadrature q;eb.compute_quadrature(q);int n=cell.ids.size();Eigen::MatrixXd Ke=Eigen::MatrixXd::Zero(3*n,3*n);
 for(int k=0;k<q.weights.size();++k){Eigen::Vector3d x;Eigen::Matrix3d J;geometry(cell,q.points.row(k).transpose(),x,J);double det=J.determinant(),w=q.weights(k)*det;volume+=w;minJ=std::min(minJ,det);Eigen::VectorXd N;Eigen::MatrixXd D;shape(cell,q.points.row(k).transpose(),N,D);Eigen::MatrixXd B=strain_matrix(D*J.inverse());Ke.noalias()+=w*B.transpose()*C_*B;}
 for(int i=0;i<3*n;++i)for(int j=0;j<3*n;++j)entries.emplace_back(3*cell.ids[i/3]+i%3,3*cell.ids[j/3]+j%3,Ke(i,j));
 }
 K_.resize(space_.ndof(),space_.ndof());K_.setFromTriplets(entries.begin(),entries.end());K_.makeCompressed();
 diagnostics_["rigid_nullspace_checks"]=json::array();const double Knorm=K_.norm();
 for(int mode=0;mode<6;++mode){Eigen::VectorXd r=Eigen::VectorXd::Zero(space_.ndof());
  for(int i=0;i<nodes_.size();++i){if(mode<3)r(3*i+mode)=1.;else{Eigen::Vector3d axis=Eigen::Vector3d::Zero();axis(mode-3)=1.;r.segment<3>(3*i)=axis.cross(nodes_[i]);}}
  Eigen::VectorXd Kr=K_*r;diagnostics_["rigid_nullspace_checks"].push_back({{"mode",mode},{"force_relative_Frobenius_scale",Kr.norm()/(Knorm*r.norm())},{"energy_relative_Frobenius_scale",std::abs(r.dot(Kr))/(Knorm*r.squaredNorm())}});
 }
 diagnostics_["volume"]=volume;diagnostics_["min_sampled_J"]=minJ;u=u0_;
 if(!free_.empty()){std::vector<int> map(space_.ndof(),-1);for(int i=0;i<free_.size();++i)map[free_[i]]=i;entries.clear();for(int c=0;c<K_.outerSize();++c)if(map[c]>=0)for(StiffnessMatrix::InnerIterator it(K_,c);it;++it)if(map[it.row()]>=0)entries.emplace_back(map[it.row()],map[c],it.value());StiffnessMatrix A(free_.size(),free_.size());A.setFromTriplets(entries.begin(),entries.end());Eigen::VectorXd full=rhs_-K_*u0_,b(free_.size()),v=Eigen::VectorXd::Zero(free_.size());for(int i=0;i<free_.size();++i)b(i)=full(free_[i]);auto solver=polysolve::linear::Solver::create(args["solver"]["linear"],logger());solver->analyze_pattern(A,A.rows());solver->factorize(A);solver->solve(b,v);solver->get_info(stats.solver_info);require(v.allFinite(),"nonfinite solve");for(int i=0;i<free_.size();++i)u(free_[i])+=v(i);}
 reactions_=K_*u.col(0)-rhs_;double res=0;for(int i:free_)res=std::max(res,std::abs(reactions_(i)));diagnostics_["free_residual_linf"]=res;diagnostics_["strain_energy"]=.5*u.col(0).dot(K_*u.col(0));diagnostics_["load_work"]=u.col(0).dot(rhs_);diagnostics_["support_work"]=u.col(0).dot(reactions_);stats.num_dofs=space_.ndof();stats.nn_zero=K_.nonZeros();
}
io::OutputSpace CurvedHexLinearVarForm::output_space()const{io::OutputSpace s;s.mesh=mesh_.get();return s;}
void CurvedHexLinearVarForm::save_json(const Eigen::MatrixXd &,std::ostream &o)const{o<<std::setw(2)<<diagnostics_<<std::endl;}
void CurvedHexLinearVarForm::export_data(const Eigen::MatrixXd &u)const{
 if(nsub_<=4)Eigen::saveMarket(K_,resolve_output_path("hex_stiffness.mtx"));io::write_matrix(resolve_output_path("hex_rhs.txt"),rhs_);io::write_matrix(resolve_output_path("hex_solution.txt"),u);io::write_matrix(resolve_output_path("hex_prescribed.txt"),u0_);io::write_matrix(resolve_output_path("hex_reactions.txt"),reactions_);
 json meta{{"nodes",json::array()},{"cells",json::array()},{"shape",shape_},{"degree",degree_},{"subdivision",nsub_},{"z_subdivision",nz_},{"mapping","exact rational Bezier O-grid; compatible rational Lagrange basis; top swaps reference axes"},{"free_dofs",free_},{"fixed_dofs",fixed_}};for(auto x:nodes_)meta["nodes"].push_back({x(0),x(1),x(2)});for(auto &c:cells_)meta["cells"].push_back({{"base",c.base},{"center",{c.center(0),c.center(1),c.center(2)}},{"ids",c.ids}});
 std::ofstream f(resolve_output_path("hex_metadata.json"));f<<std::setw(2)<<meta<<std::endl;std::ofstream g(resolve_output_path("hex_diagnostics.json"));g<<std::setw(2)<<diagnostics_<<std::endl;
}
}
