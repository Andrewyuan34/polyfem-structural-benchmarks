#pragma once
#include <polyfem/varforms/VarForm.hpp>
#include <memory>
namespace polyfem::varform {
struct BeamQuadData;
class LinearBeamVarForm final : public VarForm {
public:
 std::string name() const override { return "LinearBeam"; }
 void init(const std::string &,const Units &,const json &,const std::string &) override;
 int field_dimension() const override { return 6; }
 io::OutputSpace output_space() const override;
 std::vector<io::OutputField> output_fields(const io::OutputSample &,const Eigen::MatrixXd &,const io::OutputFieldOptions &) const override {return {};}
 io::OutStatsData compute_errors(const Eigen::MatrixXd &) override {return stats;}
 void save_json(const Eigen::MatrixXd &,std::ostream &) const override;
 void export_data(const Eigen::MatrixXd &) const override;
protected:
 void reset() override;
 void load_mesh(const mesh::Mesh &,const json &) override;
 void build_basis(mesh::Mesh &,bool,const json &) override;
 void assemble_rhs(const mesh::Mesh &) override;
 void assemble_mass_mat(const mesh::Mesh &,const json &) override {}
 void build_rhs_assembler() override {}
 void solve_problem(Eigen::MatrixXd &,const InitialConditionOverride *,const ForwardStepCallback &) override;
private:
 void shapes(int,double,std::vector<int> &,Eigen::MatrixXd &,Eigen::MatrixXd &,Eigen::MatrixXd &,Eigen::MatrixXd &) const;
 int vertex(double) const;
 json evaluate(double,const Eigen::VectorXd &) const;
 FESpace space_;
 json model_,diagnostics_,metadata_;
 int p_=3,q_=6,n_=1,ndof_=0;
 double L_=1,h_=1;
 Eigen::Vector3d origin_;
 Eigen::Matrix3d Q_;
 Eigen::Vector4d D_,strain0_;
 Eigen::MatrixXd H_;
 StiffnessMatrix K_,R_,M_;
 bool modal_=false;
 int mode_count_=0;
 double rho_=0,A_=0,Ipolar_=0,ey_=0,ez_=0;
 Eigen::MatrixXd modes_;
 Eigen::VectorXd eigenvalues_;
 std::shared_ptr<BeamQuadData> precise_modal_;
 Eigen::VectorXd f_,fthermal_,fexternal_,u0_,reactions_;
};
}
