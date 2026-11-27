#pragma once

#include <polyfem/varforms/VarForm.hpp>
#include <array>

namespace polyfem::varform
{
    /// Embedded surface derivatives kept separate from the planar parameter mesh.
    struct ShellSurfacePoint
    {
        static constexpr int parameter_dimension = 2;
        static constexpr int embedding_dimension = 3;
        Eigen::Vector3d x, a1, a2, a11, a12, a22, normal;
        Eigen::Matrix2d inverse_metric;
        Eigen::Matrix<double, 2, 3> christoffel;
        double area;
    };

    /// Tensor-product spline second derivatives are in parameter coordinates.
    struct ShellBasisJet
    {
        Eigen::VectorXd value, du, dv, duu, duv, dvv;
    };

    /// Experimental linear KL shell on a structured parameter mesh.
    /// Uses native VarForm lifecycle, FESpace, quadrature, and polysolve.
    class KirchhoffLoveShellVarForm final : public VarForm
    {
    public:
        std::string name() const override { return "KirchhoffLoveShell"; }
        void init(const std::string &, const Units &, const json &, const std::string &) override;
        io::OutputSpace output_space() const override;
        std::vector<io::OutputField> output_fields(const io::OutputSample &, const Eigen::MatrixXd &, const io::OutputFieldOptions &) const override;
        io::OutStatsData compute_errors(const Eigen::MatrixXd &) override;
        void save_json(const Eigen::MatrixXd &, std::ostream &) const override;
        void export_data(const Eigen::MatrixXd &) const override;
        int field_dimension() const override { return 3; }

    protected:
        void reset() override;
        void load_mesh(const mesh::Mesh &, const json &) override;
        void build_basis(mesh::Mesh &, bool, const json &) override;
        void assemble_rhs(const mesh::Mesh &) override;
        void assemble_mass_mat(const mesh::Mesh &, const json &) override;
        void build_rhs_assembler() override {}
        void solve_problem(Eigen::MatrixXd &, const InitialConditionOverride *, const ForwardStepCallback &) override;

    private:
        ShellSurfacePoint surface(double u, double v) const;
        Eigen::Matrix3d material_tensor(const ShellSurfacePoint &) const;
        ShellBasisJet jet(int eu, int ev, double u, double v) const;
        void strain_matrices(const ShellSurfacePoint &, const ShellBasisJet &, Eigen::MatrixXd &, Eigen::MatrixXd &) const;
        Eigen::Vector3d displacement(double, double, const Eigen::MatrixXd &) const;
        Eigen::VectorXd polynomial_coefficients() const;
        void build_constraints();
        void build_fold_constraints();
        int v_basis_start(int ev) const;
        void assemble_stiffness();
        json operator_checks() const;

        FESpace space_;
        json shell_, diagnostics_;
        std::vector<double> u_breaks_, v_breaks_, u_knots_, v_knots_;
        std::vector<std::array<int, 2>> element_spans_;
        std::vector<std::array<int, 2>> equalities_;
        std::vector<int> fixed_;
        int degree_ = 3, nu_ = 0, nv_ = 0, quadrature_order_ = 9;
        double young_ = 0, poisson_ = 0, thickness_ = 0;
        StiffnessMatrix stiffness_, reduction_, fold_constraints_;
        Eigen::VectorXd rhs_, prescribed_;
    };
}
