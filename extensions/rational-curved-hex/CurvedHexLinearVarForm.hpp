#pragma once
#include <polyfem/varforms/VarForm.hpp>
#include <array>
namespace polyfem::varform {
class CurvedHexLinearVarForm final : public VarForm {
public:
 std::string name() const override {return "CurvedHexLinear";}
 void init(const std::string &,const Units &,const json &,const std::string &) override;
 int field_dimension() const override {return 3;}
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
 struct Cell {int base; Eigen::Vector3d center; std::vector<int> ids;};
 static void serendipity(const Eigen::Vector3d &,Eigen::VectorXd &,Eigen::MatrixXd &);
 static void tensor(int,const Eigen::Vector3d &,Eigen::VectorXd &,Eigen::MatrixXd &);
 double denominator(const Cell &,const Eigen::Vector3d &,Eigen::Vector3d &) const;
 void shape(const Cell &,const Eigen::Vector3d &,Eigen::VectorXd &,Eigen::MatrixXd &) const;
 void geometry(const Cell &,const Eigen::Vector3d &,Eigen::Vector3d &,Eigen::Matrix3d &) const;
 static Eigen::MatrixXd strain_matrix(const Eigen::MatrixXd &);
 FESpace space_;json model_,diagnostics_;
 int degree_=2,gauss_=7,nsub_=1,nz_=2;
 double a_=100,b_=50,length_=1000,E_=210000,nu_=.3,torque_=1e6;
 std::string shape_;
 Eigen::Matrix<double,6,6> C_;
 
 std::vector<Cell> cells_;
 std::vector<Eigen::Vector3d> nodes_;
 std::vector<int> fixed_,free_;
 StiffnessMatrix K_;
 Eigen::VectorXd rhs_,u0_,reactions_;
};
}
