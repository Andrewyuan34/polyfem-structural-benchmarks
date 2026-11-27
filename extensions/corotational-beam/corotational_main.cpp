#include <polyfem/State.hpp>
#include <polyfem/Units.hpp>
#include <polyfem/varforms/CorotationalBeamVarForm.hpp>
#include <filesystem>
#include <fstream>
#include <iostream>
using polyfem::json;
int main(int argc,char**argv){try{
 if(argc!=2)throw std::runtime_error("Usage: CorotationalBeam_bin input.json");std::ifstream f(argv[1]);json job=json::parse(f,nullptr,false);if(job.is_discarded())throw std::runtime_error("Invalid JSON");
 const auto out=std::filesystem::absolute(job.at("output").get<std::string>());if(std::filesystem::exists(out))throw std::runtime_error("Output directory already exists");std::filesystem::create_directories(out);
 const int n=job.at("model").at("elements");if(n<1||n>10000)throw std::runtime_error("Invalid element count");
 polyfem::State state;state.set_max_threads(1);json defaults={{"geometry",{{"mesh","generated-carrier-only"}}},{"materials",{{"type","Laplacian"}}},{"space",{{"discr_order",1}}},{"boundary_conditions",{{"rhs",0}}},{"output",{{"directory",out.string()},{"paraview",{{"file_name",""}}}}}};
 state.init(defaults,true);polyfem::Units units;units.init(state.args["units"]);auto form=std::make_shared<polyfem::varform::CorotationalBeamVarForm>(job);form->init("CorotationalBeam",units,state.args,out.string());state.variational_formulation=form;
 Eigen::MatrixXd v(2*(n+1),2);Eigen::MatrixXi cells(n,4);for(int i=0;i<=n;++i){v.row(i)<<double(i)/n,0;v.row(n+1+i)<<double(i)/n,1;}for(int i=0;i<n;++i)cells.row(i)<<i,i+1,n+2+i,n+1+i;
 state.load_mesh(v,cells);Eigen::MatrixXd sol;state.solve(sol);form->export_data(sol);std::cout<<"Complete corotational native output\n";return 0;
}catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 2;}}
