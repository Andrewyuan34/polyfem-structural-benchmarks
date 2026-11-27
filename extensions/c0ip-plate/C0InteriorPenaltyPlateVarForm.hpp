#pragma once

#include <polyfem/varforms/VarForm.hpp>
#include <array>
#include <map>

namespace polyfem::varform
{
    /// Static, homogeneous, flat Kirchhoff-Love plate on conforming convex Q1 quads.
    /// Scalar Q2 Lagrange w; symmetric C0 interior penalty; strong clamped w and
    /// symmetric Nitsche enforcement of the clamped outward normal slope.
    /// This is a plate bending formulation, not a curved-shell or Mindlin element.
    class C0InteriorPenaltyPlateVarForm final : public VarForm
    {
    public:
        std::string name() const override { return "C0InteriorPenaltyPlate"; }
        void init(const std::string &, const Units &, const json &, const std::string &) override;
        io::OutputSpace output_space() const override;
        std::vector<io::OutputField> output_fields(const io::OutputSample &, const Eigen::MatrixXd &, const io::OutputFieldOptions &) const override;
        io::OutStatsData compute_errors(const Eigen::MatrixXd &) override;
        void save_json(const Eigen::MatrixXd &, std::ostream &) const override;
        void export_data(const Eigen::MatrixXd &) const override;
        int field_dimension() const override { return 1; }

    protected:
        void reset() override;
        void load_mesh(const mesh::Mesh &, const json &) override;
        void build_basis(mesh::Mesh &, bool, const json &) override;
        void assemble_rhs(const mesh::Mesh &) override;
        void assemble_mass_mat(const mesh::Mesh &, const json &) override;
        void build_rhs_assembler() override {}
        void solve_problem(Eigen::MatrixXd &, const InitialConditionOverride *, const ForwardStepCallback &) override;

    private:
        using Quad = Eigen::Matrix<double, 4, 2>;
        using Nine = Eigen::Matrix<double, 9, 1>;
        struct Jet
        {
            Eigen::Vector2d point;
            Nine value;
            Eigen::Matrix<double, 9, 2> gradient;
            Eigen::Matrix<double, 3, 9> curvature; // Hxx,Hyy,2Hxy
            double determinant;
        };
        struct Edge
        {
            std::array<int, 2> vertices;
            std::vector<std::array<int, 2>> sides; // element, local CCW edge
            int midpoint = -1;
            bool clamped = false;
        };
        Jet jet(int element, double s, double t) const;
        Eigen::Vector2d edge_reference(int side, double q) const;
        bool is_clamped(const Eigen::Vector2d &, const Eigen::Vector2d &) const;
        double polynomial(const Eigen::Vector2d &) const;
        Eigen::Vector2d polynomial_gradient(const Eigen::Vector2d &) const;
        bool inverse(int, const Eigen::Vector2d &, Eigen::Vector2d &) const;
        int locate(const Eigen::Vector2d &, Eigen::Vector2d &) const;
        void assemble_stiffness();
        void assemble_edges(std::vector<Eigen::Triplet<double>> &, bool boundary);
        void compute_slope_diagnostics(const Eigen::VectorXd &);

        FESpace space_;
        json plate_, diagnostics_;
        std::vector<Quad> quads_;
        std::vector<std::array<int, 4>> vertices_;
        std::vector<std::array<int, 9>> connections_;
        std::vector<Edge> edges_;
        std::vector<double> areas_;
        std::vector<int> fixed_;
        Eigen::MatrixXd nodes_;
        StiffnessMatrix stiffness_, mass_, reduction_;
        Eigen::VectorXd rhs_, physical_rhs_, prescribed_, slope_rhs_;
        double young_ = 0, poisson_ = 0, thickness_ = 0, rigidity_ = 0, density_ = 0, penalty_ = 20;
        int quadrature_order_ = 8;
    };
}
