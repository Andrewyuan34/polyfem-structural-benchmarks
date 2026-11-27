#pragma once
#include <polyfem/varforms/VarForm.hpp>
#include <polyfem/quadrature/Quadrature.hpp>
namespace polyfem::varform {
class EulerBeamControlVarForm final:public VarForm {
public:
 explicit EulerBeamControlVarForm(json j):job_(std::move(j)){}
 std::string name()const override{return "EulerBeamControl";}
 void init(const std::string&,const Units&,const json&,const std::string&)override;
 int field_dimension()const override{return 3;}
 io::OutputSpace output_space()const override{io::OutputSpace s;s.mesh=mesh_.get();return s;}
 std::vector<io::OutputField>output_fields(const io::OutputSample&,const Eigen::MatrixXd&,const io::OutputFieldOptions&)const override{return {};}
 io::OutStatsData compute_errors(const Eigen::MatrixXd&)override{return stats;}
 void save_json(const Eigen::MatrixXd&,std::ostream&)const override;
 void export_data(const Eigen::MatrixXd&)const override;
protected:
 void reset()override{}
 void load_mesh(const mesh::Mesh&,const json&)override;
 void build_basis(mesh::Mesh&,bool,const json&)override;
 void assemble_rhs(const mesh::Mesh&)override{}
 void assemble_mass_mat(const mesh::Mesh&,const json&)override{}
 void build_rhs_assembler()override{}
 void solve_problem(Eigen::MatrixXd&,const InitialConditionOverride*,const ForwardStepCallback&)override;
private:
 std::vector<int>ids(int)const;
 json job_,md_,summary_;FESpace space_;int n_,p_,m_,q_,ndof_;double L_,h_,E_,A_,I_;quadrature::Quadrature quad_;Eigen::MatrixXd K_,G_,Q_;std::vector<int>free_,bend_,axial_;
};
}
