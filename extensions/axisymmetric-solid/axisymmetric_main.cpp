#include <polyfem/State.hpp>
#include <polyfem/Units.hpp>
#include <polyfem/varforms/AxisymmetricSolid.hpp>
#include <fstream>
#include <iostream>
#include <filesystem>
#include <set>
#include <cmath>

using polyfem::json;
namespace {
void require(bool condition,const char *message){if(!condition)throw std::runtime_error(message);}
void keys(const json &j,const std::set<std::string> &expected){
    require(j.is_object()&&j.size()==expected.size(),"Missing/unsupported input keys (physical clamps, loads and time are prohibited)");
    for(auto it=j.begin();it!=j.end();++it)require(expected.count(it.key())==1,"Unsupported input key");
}
double finite(const json &j,const char *key){require(j.at(key).is_number(),"Expected finite number");double v=j.at(key);require(std::isfinite(v),"Nonfinite input");return v;}
}
int main(int argc,char **argv){
 try {
    require(argc==2,"Usage: AxisymmetricSolid_bin.exe input.json");
    std::ifstream file(argv[1]);require(file.good(),"Cannot read input");json model;file>>model;
    keys(model,{"geometry","material","mesh","degree","quadrature","branch","output"});
    keys(model["geometry"],{"r_min","r_max","z_min","z_max"});
    keys(model["material"],{"E","nu","rho"});keys(model["mesh"],{"radial","axial"});
    const double ri=finite(model["geometry"],"r_min"),ro=finite(model["geometry"],"r_max"),z0=finite(model["geometry"],"z_min"),z1=finite(model["geometry"],"z_max");
    const double E=finite(model["material"],"E"),nu=finite(model["material"],"nu"),rho=finite(model["material"],"rho");
    require(ri>0&&ro>ri&&z1>z0,"Invalid annular meridian bounds");require(E>0&&rho>0&&nu>-1&&nu<0.5,"Invalid 3D elastic material");
    require(model["degree"].is_number_integer()&&model["quadrature"].is_number_integer(),"Degree/quadrature must be integer");
    require(model["mesh"]["radial"].is_number_integer()&&model["mesh"]["axial"].is_number_integer(),"Cell counts must be integer");
    const int p=model["degree"],q=model["quadrature"],nr=model["mesh"]["radial"],nz=model["mesh"]["axial"];
    require(p>=1&&p<=3,"Supported polynomial degrees are 1,2,3");require(q>=p+1&&q<=20,"Underintegrated mass or unsupported quadrature");
    require(nr>0&&nz>0&&nr<=1000&&nz<=10000,"Invalid cell counts");
    const std::string branch=model["branch"];require(branch=="both"||branch=="meridian"||branch=="torsion","Unsupported modal branch");
    const auto output=std::filesystem::absolute(model.at("output").get<std::string>());
    require(!std::filesystem::exists(output/"native.json"),"Native output already exists: use a new immutable run directory");
    std::filesystem::create_directories(output);model["output"]=output.string();
    polyfem::State state;
    // State supplies validated defaults and its mesh/VarForm lifecycle. Register
    // the new physical formulation before loading any mesh or assembling anything.
    json defaults={{"materials",{{"type","Laplacian"}}},{"space",{{"discr_order",p},{"advanced",{{"isoparametric",false},{"quadrature_order",q},{"mass_quadrature_order",q}}}}},{"boundary_conditions",{{"rhs",0}}},{"solver",{{"max_threads",4},{"linear",{{"solver","Eigen::SimplicialLDLT"}}}}},{"output",{{"directory",output.string()},{"paraview",{{"file_name",""}}}}}};
    // The State schema requires a geometry descriptor even when its public
    // matrix overload receives the actual generated vertices and cells below.
    defaults["geometry"]={{"mesh","generated-in-memory-meridian"}};
    state.init(defaults,true);
    polyfem::Units units;units.init(state.args["units"]);
    auto form=std::make_shared<polyfem::varform::AxisymmetricSolid>(model);
    form->init("AxisymmetricSolid",units,state.args,output.string());state.variational_formulation=form;
    std::ofstream(output/"state-defaults.json")<<state.args.dump(2)<<'\n';
    Eigen::MatrixXd vertices((nr+1)*(nz+1),2);Eigen::MatrixXi cells(nr*nz,4);
    const auto id=[&](int i,int j){return j*(nr+1)+i;};
    for(int j=0;j<=nz;++j)for(int i=0;i<=nr;++i)vertices.row(id(i,j))<<ri+(ro-ri)*i/nr,z0+(z1-z0)*j/nz;
    for(int j=0;j<nz;++j)for(int i=0;i<nr;++i)cells.row(j*nr+i)<<id(i,j),id(i+1,j),id(i+1,j+1),id(i,j+1);
    state.load_mesh(vertices,cells);Eigen::MatrixXd unused;state.solve(unused);
    std::cout<<"AxisymmetricSolid native K/M export complete\n";return 0;
 }catch(const std::exception &e){std::cerr<<"AxisymmetricSolid: "<<e.what()<<'\n';return 2;}
}
