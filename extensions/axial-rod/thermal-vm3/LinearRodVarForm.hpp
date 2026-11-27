#pragma once
#include <polyfem/varforms/VarForm.hpp>
#include <array>
namespace polyfem::varform {
class LinearRodVarForm final : public VarForm {
public:
 std::string name() const override { return "LinearRod"; }
 void init(const std::string &,const Units &,const json &,const std::string &) override;
 int field_dimension() const override { return 3; }
 io::OutputSpace output_space() const override;
 std::vector<io::OutputField> output_fields(const io::OutputSample &,const Eigen::MatrixXd &,const io::OutputFieldOptions &) const override { return {}; }
 io::OutStatsData compute_errors(const Eigen::MatrixXd &) override { return stats; }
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
 struct Member { int a,b,n; double E,A,L,thermal_strain; Eigen::Vector3d t; std::vector<int> nodes; };
 static void lagrange(int,double,Eigen::VectorXd &,Eigen::VectorXd &);
 json evaluate(int,double,const Eigen::VectorXd &) const;
 void reduction();
 FESpace space_;
 json model_,diagnostics_;
 int degree_=1,gauss_=3,nj_=0;
 Eigen::MatrixXd Q_;
 std::vector<Eigen::Vector3d> nodes_;
 std::vector<Member> members_;
 std::vector<std::array<int,2>> elements_;
 StiffnessMatrix K_,R_;
 Eigen::VectorXd rhs_,mechanical_rhs_,thermal_rhs_,prescribed_,reaction_;
};
}
