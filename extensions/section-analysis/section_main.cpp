#include <polyfem/State.hpp>
#include <polyfem/Units.hpp>
#include <polyfem/varforms/SectionSaintVenant.hpp>
#include <fstream>
#include <iostream>
#include <filesystem>
#include <cmath>
#include <set>
#include <map>
#include <vector>
using polyfem::json;
namespace {void req(bool x,const char*m){if(!x)throw std::runtime_error(m);}void finite(const json&j){if(j.is_number())req(std::isfinite(j.get<double>()),"Nonfinite input");else if(j.is_array()||j.is_object())for(const auto &x:j)finite(x);}}
int main(int argc,char**argv){try{
 req(argc==2,"Usage: SectionSaintVenant_bin.exe input.json");std::ifstream in(argv[1]);req(in.good(),"Cannot read input");json m;in>>m;finite(m);
 const std::set<std::string> keys={"case","vertices","cells","cell_maps","material","degree","quadrature","output"};req(m.size()==keys.size(),"Unexpected model keys");for(auto it=m.begin();it!=m.end();++it)req(keys.count(it.key()),"Unexpected model key");
 req(m["degree"].is_number_integer()&&m["quadrature"].is_number_integer(),"Noninteger degree/quadrature");const int p=m["degree"],q=m["quadrature"];
 req(p>=1&&p<=3&&q>=p+1&&q<=20,"Unsupported degree or underintegration");
 req(m["material"]["E"].is_number()&&m["material"]["nu"].is_number(),"Invalid material type");const double E=m["material"]["E"],nu=m["material"]["nu"];req(E>0&&nu>-1&&nu<.5,"Invalid elastic material");
 req(m["vertices"].size()>=4&&m["cells"].size()>0&&m["cell_maps"].size()==m["cells"].size(),"Invalid mesh size");
 Eigen::MatrixXd V(m["vertices"].size(),2);Eigen::MatrixXi F(m["cells"].size(),4);
 for(int i=0;i<V.rows();++i){req(m["vertices"][i].size()==2,"Invalid vertex");for(int c=0;c<2;++c){req(m["vertices"][i][c].is_number(),"Invalid vertex type");V(i,c)=m["vertices"][i][c];}}
 for(int i=0;i<F.rows();++i){req(m["cells"][i].size()==4,"Nonquad cell");std::set<int> unique;for(int c=0;c<4;++c){req(m["cells"][i][c].is_number_integer(),"Noninteger vertex index");int id=m["cells"][i][c];req(id>=0&&id<V.rows()&&unique.insert(id).second,"Invalid cell index");F(i,c)=id;}}
 std::map<std::pair<int,int>,std::vector<int>> edges;
 for(int i=0;i<F.rows();++i){double area=0;for(int j=0;j<4;++j){int a=F(i,j),b=F(i,(j+1)%4);area+=V(a,0)*V(b,1)-V(a,1)*V(b,0);edges[std::minmax(a,b)].push_back(i);}req(area>0,"Reversed or degenerate cell orientation");}
 std::vector<std::vector<int>> neighbors(F.rows());for(const auto &entry:edges){req(entry.second.size()<=2,"Nonmanifold mesh edge");if(entry.second.size()==2){int a=entry.second[0],b=entry.second[1];neighbors[a].push_back(b);neighbors[b].push_back(a);}}
 std::set<int> connected={0};std::vector<int> todo={0};while(!todo.empty()){int i=todo.back();todo.pop_back();for(int j:neighbors[i])if(connected.insert(j).second)todo.push_back(j);}req(connected.size()==F.rows(),"Disconnected section topology");
 const auto output=std::filesystem::absolute(m["output"].get<std::string>());req(!std::filesystem::exists(output/"native.json"),"Evidence already exists; use fresh directory");std::filesystem::create_directories(output);m["output"]=output.string();
 polyfem::State state;json defaults={{"geometry",{{"mesh","generated-in-memory-section"}}},{"materials",{{"type","Laplacian"}}},{"space",{{"discr_order",p},{"advanced",{{"isoparametric",false},{"quadrature_order",q},{"mass_quadrature_order",q}}}}},{"boundary_conditions",{{"rhs",0}}},{"solver",{{"max_threads",2},{"linear",{{"solver","Eigen::SimplicialLDLT"}}}}},{"output",{{"directory",output.string()},{"paraview",{{"file_name",""}}}}}};
 state.init(defaults,true);polyfem::Units units;units.init(state.args["units"]);auto form=std::make_shared<polyfem::varform::SectionSaintVenant>(m);form->init("SectionSaintVenant",units,state.args,output.string());state.variational_formulation=form;
 std::ofstream(output/"state-defaults.json")<<state.args.dump(2)<<'\n';state.load_mesh(V,F);Eigen::MatrixXd unused;state.solve(unused);std::cout<<"SectionSaintVenant complete\n";return 0;
 }catch(const std::exception&e){std::cerr<<"SectionSaintVenant: "<<e.what()<<'\n';return 2;}}
