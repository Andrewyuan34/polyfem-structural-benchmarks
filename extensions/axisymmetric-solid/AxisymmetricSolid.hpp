#pragma once
#include <polyfem/varforms/VarForm.hpp>

namespace polyfem::varform {
// Exact m=0 reduction of 3D isotropic small-strain solid elasticity.
// Meridian and azimuthal blocks remain physically free, including rigid modes.
class AxisymmetricSolid final : public VarForm {
public:
    explicit AxisymmetricSolid(const json &model) : model_(model) {}
    std::string name() const override { return "AxisymmetricSolid"; }
    io::OutputSpace output_space() const override;
    std::vector<io::OutputField> output_fields(const io::OutputSample &, const Eigen::MatrixXd &, const io::OutputFieldOptions &) const override { return {}; }
    io::OutStatsData compute_errors(const Eigen::MatrixXd &) override { return {}; }
    void save_json(const Eigen::MatrixXd &, std::ostream &out) const override;
    void export_data(const Eigen::MatrixXd &) const override {}
protected:
    void reset() override;
    void load_mesh(const mesh::Mesh &, const json &) override;
    void build_basis(mesh::Mesh &, bool, const json &) override;
    void build_rhs_assembler() override {}
    void assemble_rhs(const mesh::Mesh &) override {}
    void assemble_mass_mat(const mesh::Mesh &, const json &) override {}
    void solve_problem(Eigen::MatrixXd &, const InitialConditionOverride *, const ForwardStepCallback &) override;
private:
    json model_, metadata_;
    FESpace space_;
    VarFormBoundaryState boundary_;
};
}
