#pragma once
#include <polyfem/varforms/VarForm.hpp>
#include <polyfem/quadrature/Quadrature.hpp>
namespace polyfem::varform {
class CorotationalBeamVarForm final: public VarForm {
public:
 explicit CorotationalBeamVarForm(json job):job_(std::move(job)){}
 std::string name() const override{return "CorotationalBeam";}
 void init(const std::string&,const Units&,const json&,const std::string&) override;
 int field_dimension() const override{return 3;}
 io::OutputSpace output_space() const override{io::OutputSpace s;s.mesh=mesh_.get();return s;}
 std::vector<io::OutputField> output_fields(const io::OutputSample&,const Eigen::MatrixXd&,const io::OutputFieldOptions&)const override{return {};}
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
 struct Assembly{double U=0,W=0;Eigen::VectorXd internal,external,residual;StiffnessMatrix Ki,Ke,K;};
 Assembly assemble(const Eigen::VectorXd&,double)const;
 std::vector<int> ids(int)const;
 json field(int,double,const Eigen::VectorXd&)const;
 double residual_norm(const Eigen::VectorXd&,double)const;
 bool equilibrium(Eigen::VectorXd&,double,json&);
 void write_state(const std::string&,const Eigen::VectorXd&,double,const json&)const;
 void advance(Eigen::VectorXd&,double&,double,int);
 json job_,model_,summary_,states_=json::array();
 FESpace space_;
 int n_=0,p_=0,m_=0,q_=0,ndof_=0,state_index_=0;
 double L_=0,h_=0,E_=0,A_=0,I_=0,tolerance_=1e-10;
 Eigen::Vector2d origin_,tip0_,tip_rate_,line_,line_rate_;
 Eigen::VectorXd prescribed_;
 std::vector<int> fixed_,free_;
 StiffnessMatrix reduction_;
 quadrature::Quadrature quad_;
};
}
