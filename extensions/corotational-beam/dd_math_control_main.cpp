#include <polyfem/State.hpp>
#include <polyfem/quadrature/LineQuadrature.hpp>
#include <polyfem/quadrature/Quadrature.hpp>
#include <Eigen/SparseLU>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <set>
#include "polyfem/varforms/BeamHighPrecision.hpp"
using namespace polyfem;using namespace polyfem::varform::nonlinear_precision;
int main(int argc,char**argv){try{
 if(argc!=3)throw std::runtime_error("Expected input/output");std::ifstream f(argv[1]);json input=json::parse(f);if(std::filesystem::exists(argv[2]))throw std::runtime_error("Refusing overwrite");json result={{"cases",json::array()},{"quadrature",json::array()},{"guards",json::array()}};
 for(auto row:input["cases"]){DD a=DD(row[0][0].get<double>())+DD(row[0][1].get<double>()),b=DD(row[1][0].get<double>())+DD(row[1][1].get<double>());auto sc=sincos(a);Jet x=Jet::variable(0,a),y=trig(x,false)*trig(x,true);result["cases"].push_back({{"input",row},{"add",pair(a+b)},{"multiply",pair(a*b)},{"divide",pair(a/b)},{"sin",pair(sc.first)},{"cos",pair(sc.second)},{"sincos_jet",{pair(y.v),pair(y.g[0]),pair(y.H[0])}}});}
 for(int n:{4,6,8,10}){quadrature::Quadrature q;quadrature::LineQuadrature().get_quadrature(n,q);std::vector<double>seeds;for(int i=0;i<n;++i)seeds.push_back(q.points(i,0));json pts=json::array();for(auto p:beam_precision::gauss(n,seeds))pts.push_back({pair(p.first),pair(p.second)});result["quadrature"].push_back({{"n",n},{"points",pts}});}
 for(double v:{-1000001.,1000001.}){bool rejected=false;try{sincos(DD(v));}catch(const std::exception&){rejected=true;}result["guards"].push_back({{"angle",v},{"rejected",rejected}});if(!rejected)throw std::runtime_error("Range guard failed");}
 std::ofstream(argv[2])<<std::setw(2)<<result<<'\n';return 0;
 }catch(const std::exception&e){std::cerr<<e.what()<<'\n';return 2;}}
