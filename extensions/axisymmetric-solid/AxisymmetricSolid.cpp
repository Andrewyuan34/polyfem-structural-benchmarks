#include "AxisymmetricSolid.hpp"
#include <polyfem/assembler/AssemblerUtils.hpp>
#include <polyfem/assembler/ElementAssemblyValues.hpp>
#include <polyfem/quadrature/QuadQuadrature.hpp>
#include <unsupported/Eigen/SparseExtra>
#include <filesystem>
#include <fstream>
#include <limits>
#include <set>
#include <cmath>

namespace polyfem::varform {
namespace {
void require(bool valid, const char *message) { if (!valid) throw std::runtime_error(message); }
void write_sparse(const StiffnessMatrix &a, const std::filesystem::path &path) {
    require(Eigen::saveMarket(a,path.string()),"Cannot save native matrix");
}
}
void AxisymmetricSolid::reset() {
    VarForm::reset(); space_.reset(); boundary_.reset(); metadata_=json::object();
}
void AxisymmetricSolid::load_mesh(const mesh::Mesh &mesh, const json &) {
    require(!mesh.is_volume() && mesh.dimension()==2 && !mesh.has_poly(),"Only conforming meridian quadrilaterals are supported");
}
void AxisymmetricSolid::build_basis(mesh::Mesh &mesh, bool, const json &) {
    const int p=model_.at("degree"), q=model_.at("quadrature");
    Eigen::VectorXi orders=Eigen::VectorXi::Constant(mesh.n_elements(),p);
    // The existing Laplacian policy only selects native Lagrange basis/quadrature.
    // Its assemble() and solve() are never called: both physical operators below
    // are the axisymmetric solid operators with the full 3D constitutive law.
    auto policy=assembler::AssemblerUtils::make_assembler("Laplacian");
    policy->set_size(1);
    build_fe_space(mesh,false,orders,orders,"Lagrange","Harmonic",*policy,3,q,q,false,10,0,space_,boundary_);
    require(space_.n_bases>0,"Empty finite-element space");
}
io::OutputSpace AxisymmetricSolid::output_space() const {
    io::OutputSpace out; out.mesh=mesh_.get();
    if(space_.geometry)out.geometry_bases=space_.geometry->bases.get();
    out.output_orders=space_.disc_orders; return out;
}
void AxisymmetricSolid::save_json(const Eigen::MatrixXd &,std::ostream &out) const {out<<metadata_.dump(2);}
void AxisymmetricSolid::solve_problem(Eigen::MatrixXd &solution,const InitialConditionOverride *ic,const ForwardStepCallback &callback) {
    require(ic==nullptr && !callback,"This module exports free modal operators only");
    const int n=space_.n_bases,p=model_.at("degree"),q=model_.at("quadrature");
    const double E=model_["material"]["E"],nu=model_["material"]["nu"],rho=model_["material"]["rho"];
    const double G=E/(2*(1+nu)),lambda=E*nu/((1+nu)*(1-2*nu)),two_pi=2*std::acos(-1.0);
    Eigen::Matrix4d C=Eigen::Matrix4d::Zero();
    C.topLeftCorner<3,3>().setConstant(lambda);
    for(int i=0;i<3;++i)C(i,i)+=2*G;
    C(3,3)=G;
    std::vector<Eigen::Triplet<double>> kt,mt,km,mm;
    Eigen::MatrixXd nodes=Eigen::MatrixXd::Constant(n,2,std::numeric_limits<double>::quiet_NaN());
    std::vector<int> coverage(n,0);
    json cells=json::array();
    quadrature::Quadrature quad;
    quadrature::QuadQuadrature().get_quadrature(q,quad);
    require(quad.weights.size()==q*q,"Native quadrature is not the requested q by q rule");
    double det_min=std::numeric_limits<double>::max(),volume=0;
    const auto &bases=space_.basis_list(),&geometry=space_.geometry_basis_list();
    for(int e=0;e<int(bases.size());++e) {
        assembler::ElementAssemblyValues vals;
        vals.compute(e,false,quad.points,bases[e],geometry[e]);
        const int nb=int(vals.basis_values.size());
        require(nb==(p+1)*(p+1),"Incomplete tensor-product basis");
        std::vector<int> ids; std::set<int> unique;
        Eigen::Vector2d lo=Eigen::Vector2d::Constant(std::numeric_limits<double>::max()),hi=-lo;
        for(const auto &b:bases[e].bases) {
            require(b.global().size()==1 && b.global()[0].val==1.0,"Non-nodal or constrained local mapping");
            const auto &g=b.global()[0]; const int id=g.index;
            require(id>=0 && id<n && unique.insert(id).second,"Repeated/out-of-range local DOF");
            if(coverage[id])require((nodes.row(id)-g.node).norm()<1e-12,"Inconsistent native node position");
            nodes.row(id)=g.node; ++coverage[id]; ids.push_back(id);
            lo=lo.cwiseMin(g.node.transpose()); hi=hi.cwiseMax(g.node.transpose());
        }
        Eigen::MatrixXd Ke=Eigen::MatrixXd::Zero(2*nb,2*nb),Me=Eigen::MatrixXd::Zero(nb,nb),Te=Me;
        for(int k=0;k<quad.weights.size();++k) {
            const double r=vals.val(k,0),det=vals.det(k),w=quad.weights(k)*det*two_pi*r;
            require(std::isfinite(r)&&r>0&&std::isfinite(det)&&det>0,"Invalid radial coordinate/Jacobian");
            det_min=std::min(det_min,det); volume+=w;
            Eigen::MatrixXd B=Eigen::MatrixXd::Zero(4,2*nb),T=Eigen::MatrixXd::Zero(2,nb);
            Eigen::VectorXd N(nb);
            for(int i=0;i<nb;++i) {
                const auto &bv=vals.basis_values[i];
                const double v=bv.val(k,0),dr=bv.grad_t_m(k,0),dz=bv.grad_t_m(k,1);
                N(i)=v;
                B(0,2*i)=dr; B(1,2*i+1)=dz; B(2,2*i)=v/r;
                B(3,2*i)=dz; B(3,2*i+1)=dr;
                T(0,i)=dr-v/r; T(1,i)=dz;
            }
            Ke.noalias()+=w*(B.transpose()*C*B);
            Te.noalias()+=w*G*(T.transpose()*T);
            Me.noalias()+=w*rho*(N*N.transpose());
        }
        for(int i=0;i<nb;++i)for(int j=0;j<nb;++j) {
            kt.emplace_back(ids[i],ids[j],Te(i,j));mt.emplace_back(ids[i],ids[j],Me(i,j));
            for(int c=0;c<2;++c) {
                mm.emplace_back(2*ids[i]+c,2*ids[j]+c,Me(i,j));
                for(int d=0;d<2;++d)km.emplace_back(2*ids[i]+c,2*ids[j]+d,Ke(2*i+c,2*j+d));
            }
        }
        cells.push_back({{"element",e},{"node_ids",ids},{"bounds",{lo(0),hi(0),lo(1),hi(1)}}});
    }
    for(int c:coverage)require(c>0,"An exported global node was never assembled");
    require(nodes.allFinite(),"Nonfinite native nodes");
    const auto out=std::filesystem::path(model_.at("output").get<std::string>());
    const std::string branch=model_.at("branch");
    json operators=json::object();
    if(branch=="both"||branch=="meridian") {
        StiffnessMatrix K(2*n,2*n),M(2*n,2*n);K.setFromTriplets(km.begin(),km.end());M.setFromTriplets(mm.begin(),mm.end());
        write_sparse(K,out/"meridian-K.mtx");write_sparse(M,out/"meridian-M.mtx");
        operators["meridian"]={{"ndof",2*n},{"K_nnz",K.nonZeros()},{"M_nnz",M.nonZeros()},{"dof_order","node-major ur,uz"}};
    }
    if(branch=="both"||branch=="torsion") {
        StiffnessMatrix K(n,n),M(n,n);K.setFromTriplets(kt.begin(),kt.end());M.setFromTriplets(mt.begin(),mt.end());
        write_sparse(K,out/"torsion-K.mtx");write_sparse(M,out/"torsion-M.mtx");
        operators["torsion"]={{"ndof",n},{"K_nnz",K.nonZeros()},{"M_nnz",M.nonZeros()},{"dof_order","node-major utheta"}};
    }
    json coordinates=json::array();for(int i=0;i<n;++i)coordinates.push_back({nodes(i,0),nodes(i,1)});
    metadata_={{"module",name()},{"input",model_},{"nodes",coordinates},{"cells",cells},{"operators",operators},{"all_nodes_covered",true},{"minimum_jacobian",det_min},{"native_volume",volume},{"quadrature_points_per_axis",q},{"physical_dirichlet_dofs",json::array()},{"basis_policy_only","Laplacian; no scalar physical assembly or solve"},{"physical_constitutive","3D isotropic lambda and G; engineering shear"}};
    std::ofstream(out/"native.json")<<metadata_.dump(2)<<'\n';
    solution.resize(0,0);
}
}
