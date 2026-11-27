#pragma once
#include <polyfem/varforms/VarForm.hpp>
namespace polyfem::varform {
class SectionSaintVenant final : public VarForm {
public:
 explicit SectionSaintVenant(const json &m):model_(m){}
 std::string name() const override{return "SectionSaintVenant";}
 io::OutputSpace output_space() const override;
 std::vector<io::OutputField> output_fields(const io::OutputSample &,const Eigen::MatrixXd &,const io::OutputFieldOptions &) const override{return {};}
 io::OutStatsData compute_errors(const Eigen::MatrixXd &) override{return {};}
 void save_json(const Eigen::MatrixXd &,std::ostream &o)const override{o<<metadata_.dump(2);}
 void export_data(const Eigen::MatrixXd &)const override{}
protected:
 void reset()override{VarForm::reset();space_.reset();boundary_.reset();}
 void load_mesh(const mesh::Mesh &,const json &)override;
 void build_basis(mesh::Mesh &,bool,const json &)override;
 void build_rhs_assembler()override{}
 void assemble_rhs(const mesh::Mesh &)override{}
 void assemble_mass_mat(const mesh::Mesh &,const json &)override{}
 void solve_problem(Eigen::MatrixXd &,const InitialConditionOverride *,const ForwardStepCallback &)override;
private:
 json model_,metadata_;FESpace space_;VarFormBoundaryState boundary_;
};
}
