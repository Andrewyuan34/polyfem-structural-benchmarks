#pragma once
#include <polyfem/varforms/VarForm.hpp>
#include <array>

namespace polyfem::varform {
/// Experimental linear axisymmetric shear-deformable shell. The native 2D
/// carrier mesh numbers meridian elements; physical geometry is in shell_file.
class AxisymmetricShellVarForm final : public VarForm {
public:
    std::string name() const override { return "AxisymmetricShell"; }
    void init(const std::string &, const Units &, const json &, const std::string &) override;
    int field_dimension() const override { return 3; }
    io::OutputSpace output_space() const override;
    std::vector<io::OutputField> output_fields(const io::OutputSample &, const Eigen::MatrixXd &, const io::OutputFieldOptions &) const override;
    io::OutStatsData compute_errors(const Eigen::MatrixXd &) override { return stats; }
    void save_json(const Eigen::MatrixXd &, std::ostream &) const override;
    void export_data(const Eigen::MatrixXd &) const override;
protected:
    void reset() override;
    void load_mesh(const mesh::Mesh &, const json &) override;
    void build_basis(mesh::Mesh &, bool, const json &) override;
    void assemble_rhs(const mesh::Mesh &) override;
    void assemble_mass_mat(const mesh::Mesh &, const json &) override {}
    void build_rhs_assembler() override {}
    void solve_problem(Eigen::MatrixXd &, const InitialConditionOverride *, const ForwardStepCallback &) override;
private:
    struct Geometry { Eigen::Vector2d x,t,n; double jac; };
    Geometry geometry(int patch, double q) const;
    static void lagrange(int p, double q, Eigen::VectorXd &N, Eigen::VectorXd &dN);
    void strains(const Geometry &, const Eigen::VectorXd &, const Eigen::VectorXd &, Eigen::MatrixXd &, Eigen::MatrixXd &, Eigen::RowVectorXd &) const;
    int endpoint(int patch, const std::string &) const;
    void constraints();
    void stiffness();
    json evaluate(int patch, double q, double zeta, const std::string &side, const Eigen::VectorXd &) const;
    FESpace space_;
    json shell_, diagnostics_;
    int degree_=2, gauss_=5;
    double young_=0, poisson_=0, thickness_=0, shear_factor_=5.0/6.0;
    Eigen::Matrix2d D_;
    std::vector<int> offsets_, counts_;
    std::vector<std::array<int,2>> elements_;
    std::vector<std::array<int,2>> equalities_;
    std::vector<int> fixed_;
    StiffnessMatrix K_, R_;
    Eigen::VectorXd rhs_, prescribed_;
};
}
