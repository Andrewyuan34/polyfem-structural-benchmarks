#include "AxisymmetricShellVarForm.hpp"
#include <polyfem/quadrature/LineQuadrature.hpp>
#include <polyfem/io/MatrixIO.hpp>
#include <polyfem/utils/Logger.hpp>
#include <polysolve/linear/Solver.hpp>
#include <unsupported/Eigen/SparseExtra>
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <map>
#include <numeric>
#include <set>

namespace polyfem::varform {
namespace {
constexpr double pi=3.1415926535897932384626433832795;
void require(bool ok,const std::string &message) { if(!ok) log_and_throw_error("AxisymmetricShell: {}",message); }
Eigen::Vector2d vec(const json &a) { require(a.is_array()&&a.size()==2,"expected two-vector");return Eigen::Vector2d(a[0].get<double>(),a[1].get<double>()); }
}
void AxisymmetricShellVarForm::reset() { space_.reset();shell_=json();diagnostics_=json::object();offsets_.clear();counts_.clear();elements_.clear();fixed_.clear();equalities_.clear();K_.resize(0,0);R_.resize(0,0);rhs_.resize(0);prescribed_.resize(0); }
void AxisymmetricShellVarForm::init(const std::string &formulation,const Units &units,const json &input,const std::string &out) {
    VarForm::init(formulation,units,input,out);
    require(!args.contains("time")||args["time"].is_null(),"only static linear shells supported");
    require(!args["contact"]["enabled"].get<bool>(),"contact unsupported");
    const auto &m=args.at("materials");require(m.is_object(),"one homogeneous material required");
    young_=m.at("E");poisson_=m.at("nu");require(young_>0&&poisson_>-1&&poisson_<.5,"invalid elastic constants");
    std::ifstream f(resolve_input_path(m.at("shell_file").get<std::string>()));require(f.good(),"cannot open shell_file");f>>shell_;
    const std::set<std::string> keys{"model","thickness","shear_factor","patches","ties","dirichlet","nodal_loads","probes","sample_resolution","label"};
    for(auto it=shell_.begin();it!=shell_.end();++it)require(keys.count(it.key()),"unknown shell key: "+it.key());
    require(shell_.at("model")=="linear_sax_corrected","only linear_sax_corrected supported");
    thickness_=shell_.at("thickness");shear_factor_=shell_.value("shear_factor",5.0/6.0);
    require(thickness_>0&&shear_factor_>0,"invalid thickness or shear factor");
    degree_=args["space"]["discr_order"].get<int>();require(degree_>=1&&degree_<=6,"degree must be1..6");
    gauss_=args["space"]["advanced"]["quadrature_order"].get<int>();if(gauss_<=0)gauss_=degree_+3;require(gauss_>=degree_+1&&gauss_<=50,"full Gauss integration requires p+1..50 points");
    D_<<1,poisson_,poisson_,1;D_*=young_/(1-poisson_*poisson_);
    require(shell_.at("patches").is_array()&&!shell_["patches"].empty(),"nonempty patches required");
    diagnostics_["formulation"]=name();diagnostics_["model"]="linear_sax_corrected";
    diagnostics_["pipeline"]="PolyFEM State -> VarFormFactory -> AxisymmetricShellVarForm -> FESpace/LineQuadrature -> polysolve";
    diagnostics_["unknowns"]="ur,uz,phi about global positive azimuth e_theta; nodal Lagrange values";
    diagnostics_["degree"]=degree_;diagnostics_["gauss_points_per_element"]=gauss_;diagnostics_["shell_definition"]=shell_;
}
void AxisymmetricShellVarForm::load_mesh(const mesh::Mesh &mesh,const json &) {
    require(mesh.dimension()==2&&!mesh.is_volume(),"carrier mesh must be 2D");
    int expected=0;for(const auto &p:shell_["patches"]){int n=p.at("elements");require(n>0,"positive element count required");expected+=n;}
    require(mesh.n_elements()==expected,"carrier element count must equal total meridian element count");
    for(int e=0;e<mesh.n_elements();++e)require(mesh.n_face_vertices(e)==4,"carrier mesh requires quadrilaterals");
}
void AxisymmetricShellVarForm::lagrange(int p,double q,Eigen::VectorXd &N,Eigen::VectorXd &dN) {
    N.resize(p+1);dN.resize(p+1);
    for(int i=0;i<=p;++i){double val=1,der=0,xi=double(i)/p;
        for(int j=0;j<=p;++j)if(j!=i)val*=(q-double(j)/p)/(xi-double(j)/p);
        for(int j=0;j<=p;++j)if(j!=i){double v=1/(xi-double(j)/p);for(int k=0;k<=p;++k)if(k!=i&&k!=j)v*=(q-double(k)/p)/(xi-double(k)/p);der+=v;}
        N(i)=val;dN(i)=der;
    }
}
AxisymmetricShellVarForm::Geometry AxisymmetricShellVarForm::geometry(int ip,double q)const {
    const auto &p=shell_["patches"].at(ip);Geometry g;Eigen::Vector2d dx;
    const std::string kind=p.at("kind");
    if(kind=="line"){const auto a=vec(p.at("start")),b=vec(p.at("end"));g.x=(1-q)*a+q*b;dx=b-a;}
    else if(kind=="circle"){double R=p.at("radius"),a=p.at("angle0"),b=p.at("angle1"),theta=(1-q)*a+q*b;require(R>0&&a!=b,"invalid circle");g.x=vec(p.at("center"))+R*Eigen::Vector2d(std::cos(theta),std::sin(theta));dx=R*(b-a)*Eigen::Vector2d(-std::sin(theta),std::cos(theta));}
    else if(kind=="quadratic"){Eigen::VectorXd N,dN;lagrange(2,q,N,dN);g.x.setZero();dx.setZero();require(p.at("nodes").size()==3,"quadratic geometry requires endpoint,midpoint,endpoint");for(int i=0;i<3;++i){g.x+=N(i)*vec(p["nodes"][i]);dx+=dN(i)*vec(p["nodes"][i]);}}
    else {require(false,"unsupported geometry kind: "+kind);}
    g.jac=dx.norm();require(g.jac>1e-15&&g.x(0)>-1e-12,"invalid meridian Jacobian/radius");g.t=dx/g.jac;g.n=Eigen::Vector2d(-g.t(1),g.t(0));return g;
}
int AxisymmetricShellVarForm::endpoint(int ip,const std::string &side)const {require(ip>=0&&ip<int(offsets_.size()),"invalid patch index");require(side=="start"||side=="end","endpoint side must be start/end");return offsets_[ip]+(side=="end"?counts_[ip]*degree_:0);}
void AxisymmetricShellVarForm::build_basis(mesh::Mesh &mesh,bool,const json &) {
    offsets_.clear();counts_.clear();elements_.clear();int nb=0;
    for(int ip=0;ip<shell_["patches"].size();++ip){int n=shell_["patches"][ip].at("elements");offsets_.push_back(nb);counts_.push_back(n);nb+=n*degree_+1;for(int e=0;e<n;++e)elements_.push_back({ip,e});}
    space_.n_bases=nb;space_.value_dim=3;space_.disc_orders=Eigen::VectorXi::Constant(elements_.size(),degree_);space_.bases=std::make_shared<std::vector<basis::ElementBases>>(elements_.size());
    for(int ie=0;ie<elements_.size();++ie){const auto pe=elements_[ie];auto &eb=(*space_.bases)[ie];eb.bases.resize(degree_+1);
        for(int i=0;i<=degree_;++i){int global=offsets_[pe[0]]+pe[1]*degree_+i;double q=(pe[1]+double(i)/degree_)/counts_[pe[0]];auto g=geometry(pe[0],q);RowVectorNd node(3);node<<g.x(0),0,g.x(1);auto &b=eb.bases[i];b.init(degree_,global,i,node);
            b.set_basis([this,i](const Eigen::MatrixXd &p,Eigen::MatrixXd &o){o.resize(p.rows(),1);for(int j=0;j<p.rows();++j){Eigen::VectorXd N,d;lagrange(degree_,p(j,0),N,d);o(j,0)=N(i);}});
            b.set_grad([this,i](const Eigen::MatrixXd &p,Eigen::MatrixXd &o){o=Eigen::MatrixXd::Zero(p.rows(),2);for(int j=0;j<p.rows();++j){Eigen::VectorXd N,d;lagrange(degree_,p(j,0),N,d);o(j,0)=d(i);}});
        }
        eb.set_quadrature([this](quadrature::Quadrature &q){quadrature::LineQuadrature().get_quadrature(gauss_,q);});
    }
    prescribed_=Eigen::VectorXd::Zero(space_.ndof());constraints();diagnostics_["patch_offsets"]=offsets_;diagnostics_["patch_counts"]=counts_;diagnostics_["total_dofs"]=space_.ndof();diagnostics_["free_dofs"]=R_.cols();
}
void AxisymmetricShellVarForm::constraints() {
    int nd=space_.ndof();std::vector<int> parent(nd);std::iota(parent.begin(),parent.end(),0);auto root=[&](int i){while(parent[i]!=i){parent[i]=parent[parent[i]];i=parent[i];}return i;};equalities_.clear();fixed_.clear();
    for(const auto &tie:shell_.value("ties",json::array())){require(tie.is_array()&&tie.size()>=2,"tie needs at least two endpoints");int a=endpoint(tie[0].at("patch"),tie[0].at("side"));auto ga=geometry(tie[0].at("patch"),tie[0].at("side")=="start"?0:1);
        for(int j=1;j<tie.size();++j){int b=endpoint(tie[j].at("patch"),tie[j].at("side"));auto gb=geometry(tie[j].at("patch"),tie[j].at("side")=="start"?0:1);require((ga.x-gb.x).norm()<1e-8,"tied endpoints must coincide");for(int c=0;c<3;++c){parent[root(3*b+c)]=root(3*a+c);equalities_.push_back({3*a+c,3*b+c});}}
    }
    std::map<int,double> values;
    for(const auto &bc:shell_.value("dirichlet",json::array())){int a=endpoint(bc.at("patch"),bc.at("side"));const auto &v=bc.at("values");require(v.size()==3,"three endpoint values (null means free) required");for(int c=0;c<3;++c)if(!v[c].is_null()){int rr=root(3*a+c);double val=v[c];require(!values.count(rr)||std::abs(values[rr]-val)<1e-13,"conflicting prescribed tied DOFs");values[rr]=val;}}
    std::map<int,int> cols;std::vector<Eigen::Triplet<double>> terms;
    for(int i=0;i<nd;++i){int rr=root(i);if(values.count(rr)){prescribed_(i)=values[rr];fixed_.push_back(i);}else{if(!cols.count(rr))cols[rr]=cols.size();terms.emplace_back(i,cols[rr],1);}}
    R_.resize(nd,cols.size());R_.setFromTriplets(terms.begin(),terms.end());require(R_.cols()>0,"at least one free DOF required");
}
void AxisymmetricShellVarForm::strains(const Geometry &g,const Eigen::VectorXd &N,const Eigen::VectorXd &Ns,Eigen::MatrixXd &Bm,Eigen::MatrixXd &Bb,Eigen::RowVectorXd &Bs)const {
    require(g.x(0)>0,"strain evaluation requires positive radius; use analytic pole limit");int nd=3*N.size();Bm=Eigen::MatrixXd::Zero(2,nd);Bb=Eigen::MatrixXd::Zero(2,nd);Bs=Eigen::RowVectorXd::Zero(nd);
    for(int i=0;i<N.size();++i){Bm(0,3*i)=g.t(0)*Ns(i);Bm(0,3*i+1)=g.t(1)*Ns(i);Bm(1,3*i)=N(i)/g.x(0);Bb(0,3*i+2)=Ns(i);Bb(1,3*i+2)=g.t(0)*N(i)/g.x(0);Bs(3*i)=g.n(0)*Ns(i);Bs(3*i+1)=g.n(1)*Ns(i);Bs(3*i+2)=N(i);}
}
void AxisymmetricShellVarForm::assemble_rhs(const mesh::Mesh &) {
    rhs_=Eigen::VectorXd::Zero(space_.ndof());double axial=0,radial_scalar=0;
    for(int ie=0;ie<elements_.size();++ie){auto pe=elements_[ie];double pressure=shell_["patches"][pe[0]].value("pressure",0.0);const auto &eb=(*space_.bases)[ie];quadrature::Quadrature q;eb.compute_quadrature(q);std::vector<assembler::AssemblyValues> vals;eb.evaluate_bases(q.points,vals);
        for(int k=0;k<q.weights.size();++k){auto g=geometry(pe[0],(pe[1]+q.points(k,0))/counts_[pe[0]]);double w=q.weights(k)*g.jac/counts_[pe[0]]*2*pi*g.x(0);Eigen::Vector2d force=w*pressure*g.n;axial+=force(1);radial_scalar+=force(0);for(int i=0;i<=degree_;++i){int j=eb.bases[i].global()[0].index;rhs_(3*j)+=force(0)*vals[i].val(k);rhs_(3*j+1)+=force(1)*vals[i].val(k);}}
    }
    for(const auto &f:shell_.value("nodal_loads",json::array())){int n=endpoint(f.at("patch"),f.at("side"));const auto &v=f.at("value");require(v.size()==3,"nodal load must be radial force,axial force,moment");for(int c=0;c<3;++c)rhs_(3*n+c)+=v[c].get<double>();axial+=v[1].get<double>();radial_scalar+=v[0].get<double>();}
    diagnostics_["integrated_axial_load"]=axial;diagnostics_["integrated_radial_scalar_load_not_rigid_force"]=radial_scalar;
}
void AxisymmetricShellVarForm::stiffness() {
    int nd=3*(degree_+1);std::vector<Eigen::Triplet<double>> terms;terms.reserve(elements_.size()*nd*nd);double part=0,dpart=0;const double shear=shear_factor_*young_/(2*(1+poisson_))*thickness_;
    for(int ie=0;ie<elements_.size();++ie){auto pe=elements_[ie];const auto &eb=(*space_.bases)[ie];quadrature::Quadrature q;eb.compute_quadrature(q);std::vector<assembler::AssemblyValues> vals;eb.evaluate_bases(q.points,vals);eb.evaluate_grads(q.points,vals);Eigen::MatrixXd local=Eigen::MatrixXd::Zero(nd,nd);
        for(int k=0;k<q.weights.size();++k){auto g=geometry(pe[0],(pe[1]+q.points(k,0))/counts_[pe[0]]);Eigen::VectorXd N(degree_+1),Ns(degree_+1);for(int i=0;i<=degree_;++i){N(i)=vals[i].val(k);Ns(i)=vals[i].grad(k,0)*counts_[pe[0]]/g.jac;}
            part=std::max(part,std::abs(N.sum()-1));dpart=std::max(dpart,std::abs(Ns.sum()));Eigen::MatrixXd Bm,Bb;Eigen::RowVectorXd Bs;strains(g,N,Ns,Bm,Bb,Bs);double w=q.weights(k)*g.jac/counts_[pe[0]]*2*pi*g.x(0);local.noalias()+=w*(thickness_*Bm.transpose()*D_*Bm+std::pow(thickness_,3)/12*Bb.transpose()*D_*Bb+shear*Bs.transpose()*Bs);
        }
        for(int i=0;i<nd;++i)for(int j=0;j<nd;++j)terms.emplace_back(3*eb.bases[i/3].global()[0].index+i%3,3*eb.bases[j/3].global()[0].index+j%3,local(i,j));
    }
    K_.resize(space_.ndof(),space_.ndof());K_.setFromTriplets(terms.begin(),terms.end());K_.makeCompressed();diagnostics_["partition_error"]=part;diagnostics_["derivative_partition_error"]=dpart;
}
json AxisymmetricShellVarForm::evaluate(int ip,double q,double zeta,const std::string &side,const Eigen::VectorXd &u)const {
    require(ip>=0&&ip<counts_.size()&&q>=0&&q<=1,"probe outside patch");double xx=q*counts_[ip];int e=std::min(int(std::floor(xx)),counts_[ip]-1);if(side=="left"&&e>0&&std::abs(xx-e)<1e-11)--e;double xi=xx-e;auto g=geometry(ip,q);Eigen::VectorXd N,Ns;lagrange(degree_,xi,N,Ns);Ns*=counts_[ip]/g.jac;Eigen::VectorXd local(3*(degree_+1));Eigen::Vector3d value=Eigen::Vector3d::Zero();for(int i=0;i<=degree_;++i){int j=offsets_[ip]+e*degree_+i;local.segment<3>(3*i)=u.segment<3>(3*j);value+=N(i)*u.segment<3>(3*j);}
    json result{{"patch",ip},{"q",q},{"element",e},{"xi",xi},{"r",g.x(0)},{"z",g.x(1)},{"normal",{g.n(0),g.n(1)}},{"ur",value(0)},{"uz",value(1)},{"phi",value(2)},{"zeta",zeta}};
    if(g.x(0)<=1e-13){result["stress"]=nullptr;result["pole_note"]="stress not evaluated at coordinate pole";return result;}
    Eigen::MatrixXd Bm,Bb;Eigen::RowVectorXd Bs;strains(g,N,Ns,Bm,Bb,Bs);Eigen::Vector2d eps=Bm*local,curv=Bb*local,sig=D_*(eps+zeta*curv);result["eps"]={eps(0),eps(1)};result["curvature"]={curv(0),curv(1)};result["gamma"]=(Bs*local)(0);result["sigma_ss"]=sig(0);result["sigma_tt"]=sig(1);return result;
}
void AxisymmetricShellVarForm::solve_problem(Eigen::MatrixXd &solution,const InitialConditionOverride *initial,const ForwardStepCallback &) {
    require(initial==nullptr,"initial conditions unsupported");stiffness();StiffnessMatrix Kr=R_.transpose()*K_*R_;Eigen::VectorXd fr=R_.transpose()*(rhs_-K_*prescribed_),x=Eigen::VectorXd::Zero(fr.size());
    auto solver=polysolve::linear::Solver::create(args["solver"]["linear"],logger());solver->analyze_pattern(Kr,Kr.rows());solver->factorize(Kr);solver->solve(fr,x);require(x.allFinite(),"nonfinite solution");solution=prescribed_+R_*x;
    Eigen::VectorXd internal=K_*solution.col(0),reaction=internal-rhs_,res=R_.transpose()*reaction;
    diagnostics_["free_residual_linf"]=res.lpNorm<Eigen::Infinity>();diagnostics_["reduced_rhs_linf"]=fr.lpNorm<Eigen::Infinity>();diagnostics_["relative_free_residual"]=res.norm()/std::max(fr.norm(),1e-30);diagnostics_["strain_energy"]=.5*solution.col(0).dot(internal);diagnostics_["external_half_work"]=.5*solution.col(0).dot(rhs_);
    double error=0;for(int i:fixed_)error=std::max(error,std::abs(solution(i)-prescribed_(i)));for(auto p:equalities_)error=std::max(error,std::abs(solution(p[0])-solution(p[1])));diagnostics_["constraint_linf"]=error;
    double axial_reaction=0;for(int i=1;i<reaction.size();i+=3)axial_reaction+=reaction(i);diagnostics_["total_axial_reaction"]=axial_reaction;
    diagnostics_["endpoint_residuals"]=json::array();for(int ip=0;ip<counts_.size();++ip)for(std::string side:{"start","end"}){int n=endpoint(ip,side);diagnostics_["endpoint_residuals"].push_back({{"patch",ip},{"side",side},{"nodal_residual",{reaction(3*n),reaction(3*n+1),reaction(3*n+2)}}});}
    diagnostics_["probes"]=json::array();for(const auto &p:shell_.value("probes",json::array())){auto value=evaluate(p.at("patch"),p.at("q"),p.at("zeta"),p.value("side","right"),solution.col(0));value["name"]=p.value("name","");diagnostics_["probes"].push_back(value);}
    solver->get_info(stats.solver_info);diagnostics_["solver_info"]=stats.solver_info;stats.num_dofs=space_.ndof();stats.nn_zero=K_.nonZeros();logger().info("AxisymmetricShell: {} DOFs, relative residual {}",space_.ndof(),diagnostics_["relative_free_residual"].get<double>());
}
void AxisymmetricShellVarForm::save_json(const Eigen::MatrixXd &,std::ostream &out)const {out<<std::setw(2)<<diagnostics_<<std::endl;}
io::OutputSpace AxisymmetricShellVarForm::output_space()const {io::OutputSpace o;o.mesh=mesh_.get();return o;}
std::vector<io::OutputField> AxisymmetricShellVarForm::output_fields(const io::OutputSample &,const Eigen::MatrixXd &,const io::OutputFieldOptions &)const {return {};}
void AxisymmetricShellVarForm::export_data(const Eigen::MatrixXd &solution)const {
    Eigen::saveMarket(K_,resolve_output_path("axisym_stiffness.mtx"));Eigen::saveMarket(R_,resolve_output_path("axisym_reduction.mtx"));io::write_matrix(resolve_output_path("axisym_rhs.txt"),rhs_);io::write_matrix(resolve_output_path("axisym_prescribed.txt"),prescribed_);io::write_matrix(resolve_output_path("axisym_solution.txt"),solution);
    std::ofstream f(resolve_output_path("axisym_diagnostics.json"));f<<std::setw(2)<<diagnostics_<<std::endl;
    std::ofstream meta(resolve_output_path("axisym_metadata.json"));meta<<std::setw(2)<<json{{"ordering","patch-major nodal Lagrange values; ur,uz,phi interleaved"},{"patch_offsets",offsets_},{"patch_counts",counts_},{"degree",degree_},{"fixed_dofs",fixed_},{"equalities",equalities_},{"relation","full solution=prescribed+reduction*free"}}<<std::endl;
    std::ofstream csv(resolve_output_path("axisym_samples.csv"));csv<<std::setprecision(17)<<"patch,q,r,z,ur,uz,phi,sigma_ss_plus,sigma_tt_plus,sigma_ss_minus,sigma_tt_minus\n";int n=shell_.value("sample_resolution",64);require(n>0,"positive sample_resolution required");
    for(int ip=0;ip<counts_.size();++ip)for(int i=0;i<=n;++i){double q=double(i)/n;auto p=evaluate(ip,q,thickness_/2,"right",solution.col(0)),m=evaluate(ip,q,-thickness_/2,"right",solution.col(0));csv<<ip<<','<<q<<','<<p["r"]<<','<<p["z"]<<','<<p["ur"]<<','<<p["uz"]<<','<<p["phi"]<<',';if(p.contains("sigma_ss"))csv<<p["sigma_ss"]<<','<<p["sigma_tt"]<<','<<m["sigma_ss"]<<','<<m["sigma_tt"];else csv<<",,,";csv<<'\n';}
}
}
