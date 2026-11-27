#include "SectionSaintVenant.hpp"
#include <polyfem/assembler/AssemblerUtils.hpp>
#include <polyfem/assembler/ElementAssemblyValues.hpp>
#include <polyfem/quadrature/QuadQuadrature.hpp>
#include <Eigen/SparseLU>
#include <unsupported/Eigen/SparseExtra>
#include <filesystem>
#include <fstream>
#include <set>
#include <map>
#include <cmath>

namespace polyfem::varform {
namespace {
void req(bool a,const char *m){if(!a)throw std::runtime_error(m);}
using V=Eigen::Vector2d;using J=Eigen::Matrix2d;
struct Mapped{V x;J jac;};
std::pair<double,double> radius(const json &p,double theta){
 const std::string type=p.at("type");const double value=p.at("value");
 if(type=="constant")return {value,0};
 const double phase=p.value("phase",0.0),u=theta-phase,c=std::cos(u),s=std::sin(u);
 req(type=="line"&&std::abs(c)>1e-8,"Invalid radial line");return {value/c,value*s/(c*c)};
}
Mapped exact_map(const json &cell,const V &local){
 const auto &p=cell.at("patch");const auto &b=cell.at("bounds");
 const double du=double(b[1])-double(b[0]),dv=double(b[3])-double(b[2]);
 const double u=double(b[0])+du*local(0),v=double(b[2])+dv*local(1);
 Mapped m;const std::string type=p.at("type");
 if(type=="rectangle"){
  const auto &a=p.at("bounds");const double dx=double(a[1])-double(a[0]),dy=double(a[3])-double(a[2]);
  m.x=V(double(a[0])+u*dx,double(a[2])+v*dy);m.jac=J::Zero();m.jac(0,0)=dx*du;m.jac(1,1)=dy*dv;
 }else if(type=="tangent_square"){
  const double half=p.at("half"),pi=std::acos(-1.0),tx=-pi/4+pi*u/2,ty=-pi/4+pi*v/2;
  m.x=V(double(p["center"][0])+half*std::tan(tx),double(p["center"][1])+half*std::tan(ty));
  m.jac=J::Zero();m.jac(0,0)=half*pi/2*du/(std::cos(tx)*std::cos(tx));m.jac(1,1)=half*pi/2*dv/(std::cos(ty)*std::cos(ty));
 }else{
  req(type=="polar","Unknown exact patch");
  const double t0=p.at("theta0"),t1=p.at("theta1"),theta=t0+(t1-t0)*v;
  const auto a=radius(p.at("inner"),theta),b=radius(p.at("outer"),theta);
  req(a.first>0&&b.first>a.first,"Invalid radial patch dimensions");
  const double r=(1-u)*a.first+u*b.first,rt=(1-u)*a.second+u*b.second;
  const V e(std::cos(theta),std::sin(theta)),ep(-e(1),e(0));
  m.x=V(p["center"][0],p["center"][1])+r*e;
  m.jac.col(0)=du*(b.first-a.first)*e;m.jac.col(1)=dv*(t1-t0)*(rt*e+r*ep);
 }
 req(m.x.allFinite()&&m.jac.allFinite()&&m.jac.determinant()>0,"Invalid exact geometry Jacobian");return m;
}
Mapped q1map(const Eigen::Matrix<double,4,2> &v,const V &s){
 const double x=s(0),y=s(1);Eigen::Vector4d n((1-x)*(1-y),x*(1-y),x*y,(1-x)*y);
 Eigen::Matrix<double,4,2> d;d<<-(1-y),-(1-x),1-y,-x,y,x,-y,1-x;
 return {v.transpose()*n,v.transpose()*d};
}
V inverse(const Eigen::Matrix<double,4,2>&v,const V &x){
 V s(.5,.5);for(int i=0;i<15;++i){auto m=q1map(v,s);V ds=m.jac.inverse()*(m.x-x);s-=ds;if(ds.norm()<1e-13)break;}
 req((q1map(v,s).x-x).norm()<1e-10&&s.minCoeff()>-1e-7&&s.maxCoeff()<1+1e-7,"Native basis not on its input element");return s;
}
json vec(const Eigen::VectorXd &v){json a=json::array();for(int i=0;i<v.size();++i)a.push_back(v(i));return a;}
json mat(const Eigen::MatrixXd &v){json a=json::array();for(int i=0;i<v.rows();++i)a.push_back(vec(v.row(i).transpose()));return a;}
}
void SectionSaintVenant::load_mesh(const mesh::Mesh &m,const json &){req(!m.is_volume()&&m.dimension()==2&&!m.has_poly(),"Requires quadrilateral section mesh");}
void SectionSaintVenant::build_basis(mesh::Mesh &m,bool,const json &){
 const int p=model_["degree"],q=model_["quadrature"];Eigen::VectorXi orders=Eigen::VectorXi::Constant(m.n_elements(),p);
 auto policy=assembler::AssemblerUtils::make_assembler("Laplacian");policy->set_size(1);
 build_fe_space(m,false,orders,orders,"Lagrange","Harmonic",*policy,3,q,q,false,10,0,space_,boundary_);
}
io::OutputSpace SectionSaintVenant::output_space()const{io::OutputSpace o;o.mesh=mesh_.get();if(space_.geometry)o.geometry_bases=space_.geometry->bases.get();o.output_orders=space_.disc_orders;return o;}
void SectionSaintVenant::solve_problem(Eigen::MatrixXd &solution,const InitialConditionOverride *ic,const ForwardStepCallback &cb){
 req(!ic&&!cb,"Static section only");const int n=space_.n_bases,p=model_["degree"],q=model_["quadrature"];
 const double nu=model_["material"]["nu"];const auto &bases=space_.basis_list(),&geom=space_.geometry_basis_list();
 req(bases.size()==model_["cell_maps"].size(),"Element metadata mismatch");
 quadrature::Quadrature quad;quadrature::QuadQuadrature().get_quadrature(q,quad);req(quad.weights.size()==q*q,"Unexpected quadrature");
 const auto out=std::filesystem::path(model_["output"].get<std::string>());
 Eigen::MatrixXd nodes=Eigen::MatrixXd::Zero(n,2);std::vector<int> coverage(n,0);std::set<int> boundary;
 double A=0;V first=V::Zero();J raw=J::Zero();double mindet=1e100;
 struct Cell{std::vector<int> ids;Eigen::MatrixXd local,N,Gx,Gy,xy;Eigen::VectorXd weights;};
 std::vector<Cell> data;data.reserve(bases.size());json exported=json::array();
 for(int e=0;e<int(bases.size());++e){
  const auto &meta=model_["cell_maps"][e];Eigen::Matrix<double,4,2> corners;
  for(int i=0;i<4;++i)for(int c=0;c<2;++c)corners(i,c)=model_["vertices"][int(model_["cells"][e][i])][c];
  assembler::ElementAssemblyValues av;av.compute(e,false,quad.points,bases[e],geom[e]);
  const int nb=int(av.basis_values.size());req(nb==(p+1)*(p+1),"Incomplete native Qp space");
  Cell z;z.local.resize(nb,2);std::set<int> ids;
  for(int i=0;i<nb;++i){const auto &b=bases[e].bases[i];req(b.global().size()==1&&b.global()[0].val==1,"Constrained local basis unsupported");
   const auto &g=b.global()[0];int id=g.index;req(id>=0&&id<n&&ids.insert(id).second,"Local node mapping not bijective");
   V s=inverse(corners,g.node.transpose()),x=exact_map(meta,s).x;z.local.row(i)=s.transpose();z.ids.push_back(id);
   if(coverage[id])req((nodes.row(id)-x.transpose()).norm()<1e-10,"Exact patch interface nonconforming");nodes.row(id)=x.transpose();coverage[id]++;
   for(int side=0;side<4;++side)if(bool(meta["boundary"][side])){
    double distance=side==0?s(1):side==1?1-s(0):side==2?1-s(1):s(0);if(std::abs(distance)<1e-8)boundary.insert(id);
   }
  }
  z.N.resize(q*q,nb);z.Gx.resize(q*q,nb);z.Gy.resize(q*q,nb);z.xy.resize(q*q,2);z.weights.resize(q*q);
  for(int k=0;k<q*q;++k){V s=inverse(corners,av.val.row(k).transpose());auto a=q1map(corners,s),b=exact_map(meta,s);J transform=a.jac*b.jac.inverse();
   double w=quad.weights(k)*av.det(k)*b.jac.determinant()/a.jac.determinant();req(w>0&&std::isfinite(w),"Invalid mapped quadrature");mindet=std::min(mindet,b.jac.determinant());
   z.xy.row(k)=b.x.transpose();z.weights(k)=w;A+=w;first+=w*b.x;raw+=w*b.x*b.x.transpose();
   for(int i=0;i<nb;++i){z.N(k,i)=av.basis_values[i].val(k,0);Eigen::RowVector2d g=av.basis_values[i].grad_t_m.row(k)*transform;z.Gx(k,i)=g(0);z.Gy(k,i)=g(1);}
  }
  exported.push_back({{"element",e},{"node_ids",z.ids},{"local_nodes",mat(z.local)},{"map",meta}});data.push_back(std::move(z));
 }
 for(int c:coverage)req(c>0,"Uncovered global DOF");req(A>0&&!boundary.empty(),"Empty section or missing exterior");
 V cg=first/A;J central=raw-A*cg*cg.transpose();const double I1=central(1,1),I2=central(0,0),Ixy=central(0,1);
 req(I1>0&&I2>0&&std::abs(Ixy)<1e-8*std::sqrt(I1*I2),"Section axes are not principal axes");
 std::vector<Eigen::Triplet<double>> kt,mt;Eigen::MatrixXd rhs=Eigen::MatrixXd::Zero(n,3);Eigen::VectorXd mass=Eigen::VectorXd::Zero(n);
 for(const auto &z:data){int nb=int(z.ids.size());Eigen::MatrixXd ke=Eigen::MatrixXd::Zero(nb,nb),me=ke,be=Eigen::MatrixXd::Zero(nb,3);Eigen::VectorXd ce=Eigen::VectorXd::Zero(nb);
  for(int k=0;k<q*q;++k){double w=z.weights(k),a=z.xy(k,0)-cg(0),b=z.xy(k,1)-cg(1),Q1=nu*b*b/(2*(1+nu)*I2),Q2=nu*a*a/(2*(1+nu)*I1);
   Eigen::VectorXd N=z.N.row(k).transpose(),gx=z.Gx.row(k).transpose(),gy=z.Gy.row(k).transpose();
   ke.noalias()+=w*(gx*gx.transpose()+gy*gy.transpose());me.noalias()+=w*N*N.transpose();ce+=w*N;
   be.col(0)+=w*(a/I2*N-Q1*gx);be.col(1)+=w*(b/I1*N-Q2*gy);be.col(2)+=2*w*N;
  }
  for(int i=0;i<nb;++i){int ii=z.ids[i];mass(ii)+=ce(i);rhs.row(ii)+=be.row(i);for(int j=0;j<nb;++j){kt.emplace_back(ii,z.ids[j],ke(i,j));mt.emplace_back(ii,z.ids[j],me(i,j));}}
 }
 StiffnessMatrix K(n,n),M(n,n);K.setFromTriplets(kt.begin(),kt.end());M.setFromTriplets(mt.begin(),mt.end());
 req(Eigen::saveMarket(K,(out/"K.mtx").string())&&Eigen::saveMarket(M,(out/"M.mtx").string()),"Cannot save full operator");
 std::vector<Eigen::Triplet<double>> ag=kt;for(int i=0;i<n;++i){ag.emplace_back(i,n,mass(i));ag.emplace_back(n,i,mass(i));}
 StiffnessMatrix aug(n+1,n+1);aug.setFromTriplets(ag.begin(),ag.end());Eigen::SparseLU<StiffnessMatrix> lu;lu.compute(aug);req(lu.info()==Eigen::Success,"Gauge factorization failed");
 Eigen::MatrixXd B=Eigen::MatrixXd::Zero(n+1,2);B.topRows(n)=rhs.leftCols(2);Eigen::MatrixXd shear=lu.solve(B);req(lu.info()==Eigen::Success&&shear.allFinite(),"Shear solve failed");
 std::vector<int> free,indices(n,-1);for(int i=0;i<n;++i)if(!boundary.count(i)){indices[i]=int(free.size());free.push_back(i);}req(!free.empty(),"No interior torsion DOF");
 std::vector<Eigen::Triplet<double>> rt;for(int k=0;k<K.outerSize();++k)for(StiffnessMatrix::InnerIterator it(K,k);it;++it)if(indices[it.row()]>=0&&indices[it.col()]>=0)rt.emplace_back(indices[it.row()],indices[it.col()],it.value());
 StiffnessMatrix reduced(free.size(),free.size());reduced.setFromTriplets(rt.begin(),rt.end());Eigen::SimplicialLDLT<StiffnessMatrix> solver;solver.compute(reduced);req(solver.info()==Eigen::Success,"Torsion factorization failed");Eigen::VectorXd f(free.size());for(int i=0;i<f.size();++i)f(i)=rhs(free[i],2);Eigen::VectorXd answer=solver.solve(f);req(solver.info()==Eigen::Success,"Torsion solve failed");
 Eigen::MatrixXd fields=Eigen::MatrixXd::Zero(n,3);fields.leftCols(2)=shear.topRows(n);for(int i=0;i<int(free.size());++i)fields(free[i],2)=answer(i);
 metadata_={{"module",name()},{"input",model_},{"nodes",mat(nodes)},{"cells",exported},{"area",A},{"centroid",{cg(0),cg(1)}},{"I1",I1},{"I2",I2},{"Ixy",Ixy},{"minimum_jacobian",mindet},{"all_global_dofs_covered",true},{"rhs",mat(rhs)},{"mean_weights",vec(mass)},{"fields",mat(fields)},{"field_order",{"psi1","psi2","phi"}},{"torsion_dirichlet_dofs",boundary},{"shear_gauge_multipliers",{shear(n,0),shear(n,1)}},{"mapping","Native reference Lagrange basis; exact analytic physical geometry, Q1 only connectivity"}};
 std::ofstream(out/"native.json")<<metadata_.dump(2)<<'\n';solution.resize(0,0);
}
}
