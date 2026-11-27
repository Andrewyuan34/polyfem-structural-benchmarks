#pragma once
#include "BeamDoubleDouble.hpp"
#include <array>
#include <map>
#include <functional>
#include <Eigen/SparseLU>
namespace polyfem::varform {
namespace nonlinear_precision {
using beam_precision::DD;using beam_precision::decimal;using beam_precision::pow;
inline std::pair<DD,DD> sincos(DD a){
 const DD halfpi=decimal("1.57079632679489661923132169163975144");
 if(!std::isfinite(double(a))||std::abs(double(a))>1e6)throw std::runtime_error("DD angle outside verified reduction range");
 long long k=std::llround(double(a/halfpi));DD z=a-DD(double(k))*halfpi,z2=z*z,s=z,c(1),ts=z,tc(1);
 for(int j=1;j<=32;++j){ts=-(ts*z2)/DD((2*j)*(2*j+1));tc=-(tc*z2)/DD((2*j-1)*(2*j));s+=ts;c+=tc;}
 int q=int((k%4+4)%4);if(q==0)return {s,c};if(q==1)return {c,-s};if(q==2)return {-s,-c};return {-c,s};
}
constexpr int Max=10;
struct Jet{DD v;std::array<DD,Max> g{};std::array<DD,Max*Max> H{};Jet()=default;Jet(DD x):v(x){};Jet(double x):v(x){};static Jet variable(int i,DD x){Jet z(x);z.g[i]=DD(1);return z;}};
inline Jet operator+(const Jet&a,const Jet&b){Jet r(a.v+b.v);for(int i=0;i<Max;++i)r.g[i]=a.g[i]+b.g[i];for(int i=0;i<Max*Max;++i)r.H[i]=a.H[i]+b.H[i];return r;}
inline Jet operator-(const Jet&a){Jet r(-a.v);for(int i=0;i<Max;++i)r.g[i]=-a.g[i];for(int i=0;i<Max*Max;++i)r.H[i]=-a.H[i];return r;}
inline Jet operator-(const Jet&a,const Jet&b){return a+(-b);}
inline Jet operator*(const Jet&a,const Jet&b){Jet r(a.v*b.v);for(int i=0;i<Max;++i)r.g[i]=a.g[i]*b.v+a.v*b.g[i];for(int i=0;i<Max;++i)for(int j=0;j<Max;++j)r.H[i*Max+j]=a.H[i*Max+j]*b.v+a.v*b.H[i*Max+j]+a.g[i]*b.g[j]+b.g[i]*a.g[j];return r;}
inline Jet operator*(const Jet&a,DD b){Jet r(a.v*b);for(int i=0;i<Max;++i)r.g[i]=a.g[i]*b;for(int i=0;i<Max*Max;++i)r.H[i]=a.H[i]*b;return r;}
inline Jet operator*(DD a,const Jet&b){return b*a;}
inline Jet trig(const Jet&a,bool cosine){auto sc=sincos(a.v);DD f=cosine?sc.second:sc.first,df=cosine?-sc.first:sc.second,ddf=-f;Jet r(f);for(int i=0;i<Max;++i)r.g[i]=df*a.g[i];for(int i=0;i<Max;++i)for(int j=0;j<Max;++j)r.H[i*Max+j]=df*a.H[i*Max+j]+ddf*a.g[i]*a.g[j];return r;}
inline DD B(int k,DD x,int d){if(k==0)return d==0?x-x*x:DD(1)-DD(2)*x;return d==0?-x+DD(3)*x*x-DD(2)*x*x*x:DD(-1)+DD(6)*x-DD(6)*x*x;}
inline DD C(int k,DD x,int d){if(k==0){if(d==0)return x*x-DD(2)*pow(x,3)+pow(x,4);if(d==1)return DD(2)*x-DD(6)*x*x+DD(4)*pow(x,3);return DD(2)-DD(12)*x+DD(12)*x*x;}if(d==0)return -x*x+DD(4)*pow(x,3)-DD(5)*pow(x,4)+DD(2)*pow(x,5);if(d==1)return -DD(2)*x+DD(12)*x*x-DD(20)*pow(x,3)+DD(10)*pow(x,4);return DD(-2)+DD(24)*x-DD(60)*x*x+DD(40)*pow(x,3);}
inline json pair(DD x){return {x.hi,x.lo};}
inline json pairs(const std::vector<DD>&v){json j=json::array();for(auto x:v)j.push_back(pair(x));return j;}
inline json rounded(const std::vector<DD>&v){json j=json::array();for(auto x:v)j.push_back(double(x));return j;}
using Matrix=std::map<std::pair<int,int>,DD>;
struct Assembly{DD U,W;std::vector<DD> ri,re,r;Matrix ki,ke;};
class Engine{
 json job,md,summary,states=json::array();std::filesystem::path out;int n,p,m,D,idx=0;DD L,h,E,A,I,tol;std::array<DD,2>origin,tip0,rate,line,linerate;std::vector<int>fixed,free,freeid;std::vector<DD>prescribed;std::vector<std::pair<DD,DD>>quad;std::vector<std::vector<DD>>gram;std::array<std::vector<DD>,2>loadcoeff;
 std::vector<int> ids(int e)const{std::vector<int>r(6+2*m);for(int i=0;i<3;++i){r[i]=3*e+i;r[i+3]=3*(e+1)+i;}for(int i=0;i<2*m;++i)r[6+i]=3*(n+1)+2*m*e+i;return r;}
 static void write(const std::filesystem::path&p,const json&j){if(std::filesystem::exists(p))throw std::runtime_error("DD refusing overwrite");std::ofstream(p)<<std::setw(2)<<j<<'\n';}
 static void matrix(const std::filesystem::path&p,const Matrix&a,int D){std::ofstream f(p);f<<"%%MatrixMarket matrix coordinate real general\n"<<D<<' '<<D<<' '<<a.size()<<'\n'<<std::setprecision(17);for(auto x:a)f<<x.first.first+1<<' '<<x.first.second+1<<' '<<double(x.second)<<'\n';}
 static json matrixpairs(const Matrix&a){json j=json::array();for(auto x:a)j.push_back({x.first.first,x.first.second,x.second.hi,x.second.lo});return j;}
 std::vector<DD> forces(double par)const{std::vector<DD>f(D);for(int c=0;c<2;++c)f[3*n+c]=tip0[c]+DD(par)*rate[c];return f;}
 DD norm(const std::vector<DD>&r,double par)const{DD s,den;for(int i:free){DD v=r[i];if(i<3*(n+1)&&i%3==2)v=v/L;s+=v*v;}for(int c=0;c<2;++c){DD v=tip0[c]+DD(par)*rate[c]+L*(line[c]+DD(.5)*linerate[c]);den+=v*v;}den=beam_precision::sqrt(den);if(double(den)<1)den=DD(1);return beam_precision::sqrt(s)/den;}
 Eigen::SparseMatrix<double> reduced(const Assembly&a)const{std::vector<Eigen::Triplet<double>>tr;Matrix K=a.ki;for(auto v:a.ke)K[v.first]-=v.second;for(auto v:K)if(freeid[v.first.first]>=0&&freeid[v.first.second]>=0)tr.emplace_back(freeid[v.first.first],freeid[v.first.second],double(v.second));Eigen::SparseMatrix<double>Kd(free.size(),free.size());Kd.setFromTriplets(tr.begin(),tr.end());return Kd;}
 Assembly assemble(const std::vector<DD>&u,double par)const{
  Assembly a;a.ri.resize(D);a.re.resize(D);a.r.resize(D);
  for(int e=0;e<n;++e){auto map=ids(e);int d=map.size();std::vector<Jet>v;for(int i=0;i<d;++i)v.push_back(Jet::variable(i,u[map[i]]));Jet angle=(v[2]+v[5])*DD(.5),ct=trig(angle,true),st=trig(angle,false),hs=trig(angle*DD(.5),false),dx=v[3]-v[0],dy=v[4]-v[1];Jet da=hs*hs*(-DD(2)*h)+dx*ct+dy*st,b=-(Jet(h)+dx)*st+dy*ct,delta=v[5]-v[2];std::vector<Jet>z={da,b,delta};for(int j=0;j<2*m;++j)z.push_back(v[6+j]);Jet U,W;
   for(int i=0;i<int(z.size());++i)for(int j=i;j<int(z.size());++j)if(double(gram[i][j])!=0)U=U+z[i]*z[j]*(gram[i][j]*DD(i==j?.5:1.));
   if(double(line[0])!=0||double(line[1])!=0||double(linerate[0])!=0||double(linerate[1])!=0){
    for(auto point:quad){DD x=point.first,w=point.second*h;Jet ua=da*(x-DD(.5)),va=b*(DD(-.5)+DD(3)*x*x-DD(2)*x*x*x)+delta*(h*DD(.5)*(-x+x*x));for(int j=0;j<m;++j){ua=ua+v[6+j]*B(j,x,0);va=va+v[6+m+j]*C(j,x,0);}Jet ux=(v[0]+v[3])*DD(.5)+(ct-Jet(1))* (h*(x-DD(.5)))+ct*ua-st*va,uy=(v[1]+v[4])*DD(.5)+st*(h*(x-DD(.5)))+st*ua+ct*va;W=W+(ux*(line[0]+(DD(e)+x)/DD(n)*linerate[0])+uy*(line[1]+(DD(e)+x)/DD(n)*linerate[1]))*w;}
   }
   a.U+=U.v;a.W+=W.v;for(int i=0;i<d;++i){a.ri[map[i]]+=U.g[i];a.re[map[i]]+=W.g[i];for(int j=0;j<d;++j){if(double(U.H[i*Max+j])!=0)a.ki[{map[i],map[j]}]+=U.H[i*Max+j];if(double(W.H[i*Max+j])!=0)a.ke[{map[i],map[j]}]+=W.H[i*Max+j];}}
  }
  auto f=forces(par);for(int i=0;i<D;++i){a.re[i]+=f[i];a.W+=f[i]*u[i];a.r[i]=a.ri[i]-a.re[i];}return a;
 }
 bool equilibrium(std::vector<DD>&u,double par,json&history)const{
  for(int i:fixed)u[i]=prescribed[i];history=json::array();for(int it=0;it<80;++it){auto a=assemble(u,par);DD rn=norm(a.r,par);json row={{"iteration",it},{"scaled_free_residual",double(rn)},{"energy",double(a.U)},{"potential",double(a.U-a.W)}};if(double(rn)<=double(tol)){row["accepted_equilibrium"]=true;history.push_back(row);return true;}Eigen::SparseLU<Eigen::SparseMatrix<double>>solver;solver.compute(reduced(a));if(solver.info()!=Eigen::Success){row["failure"]="factorization";history.push_back(row);return false;}Eigen::VectorXd rhs(free.size());for(int j=0;j<free.size();++j)rhs(j)=-double(a.r[free[j]]);Eigen::VectorXd dx=solver.solve(rhs);if(solver.info()!=Eigen::Success||!dx.allFinite()){row["failure"]="linear_solve";history.push_back(row);return false;}
   double alpha=1;bool ok=false;row["line_search"]=json::array();for(int ls=0;ls<30;++ls){auto trial=u;for(int j=0;j<free.size();++j)trial[free[j]]+=DD(alpha)*DD(dx(j));auto b=assemble(trial,par);DD bn=norm(b.r,par);row["line_search"].push_back({{"alpha",alpha},{"scaled_residual",double(bn)},{"potential",double(b.U-b.W)}});if(double(bn)<double(rn)*(1-1e-4*alpha)||double(bn)<=double(tol)){u=trial;ok=true;break;}alpha*=.5;}row["update_accepted"]=ok;history.push_back(row);if(!ok)return false;
  }return false;
 }
 json field(const std::vector<DD>&u,int e,double xx)const{auto map=ids(e);std::vector<DD>v;for(int i:map)v.push_back(u[i]);DD x(xx),angle=(v[2]+v[5])*DD(.5);auto sc=sincos(angle);DD st=sc.first,ct=sc.second,hs=sincos(angle*DD(.5)).first,dx=v[3]-v[0],dy=v[4]-v[1],da=-DD(2)*h*hs*hs+dx*ct+dy*st,b=-(h+dx)*st+dy*ct,delta=v[5]-v[2],ua=da*(x-DD(.5)),va=b*(DD(-.5)+DD(3)*x*x-DD(2)*pow(x,3))+h*delta*DD(.5)*(-x+x*x),eps=da,kap=DD(6)*b*(DD(1)-DD(2)*x)+h*delta,vl=b*(DD(6)*x-DD(6)*x*x)+h*delta*DD(.5)*(DD(-1)+DD(2)*x);
  for(int j=0;j<m;++j){ua+=v[6+j]*B(j,x,0);eps+=v[6+j]*B(j,x,1);va+=v[6+m+j]*C(j,x,0);kap+=v[6+m+j]*C(j,x,2);vl+=v[6+m+j]*C(j,x,1);}eps=eps/h;kap=kap/(h*h);vl=vl/h;DD ux=(v[0]+v[3])*DD(.5)+h*(x-DD(.5))*(ct-DD(1))+ct*ua-st*va,uy=(v[1]+v[4])*DD(.5)+h*(x-DD(.5))*st+st*ua+ct*va,S=h*(DD(e)+x);return {{"element",e},{"xi",xx},{"S",double(S)},{"u",{double(ux),double(uy)}},{"position",{double(origin[0]+S+ux),double(origin[1]+uy)}},{"rotation",double(angle+vl)},{"epsilon",double(eps)},{"curvature",double(kap)},{"N",double(E*A*eps)},{"M",double(E*I*kap)},{"element_delta_theta",double(delta)},{"mean_angle",double(angle)}};
 }
 void state(const std::string&label,const std::vector<DD>&u,double par,const json&history)const{auto a=assemble(u,par);auto dir=out/label;std::filesystem::create_directories(dir);json f=json::array();for(int e=0;e<n;++e)for(int j=0;j<=16;++j)f.push_back(field(u,e,double(j)/16));json s={{"parameter",par},{"dofs",rounded(u)},{"internal",rounded(a.ri)},{"external",rounded(a.re)},{"residual",rounded(a.r)},{"strain_energy",double(a.U)},{"external_potential_work",double(a.W)},{"scaled_free_residual",double(norm(a.r,par))},{"iterations",history},{"fields",f},{"tip_displacement",{double(u[3*n]),double(u[3*n+1])}}};write(dir/"state.json",s);write(dir/"highprecision.json",{{"representation","Exact binary64 hi plus lo; solved state. Rounded state.json DOFs are display projections."},{"dofs",pairs(u)},{"internal",pairs(a.ri)},{"external",pairs(a.re)},{"residual",pairs(a.r)},{"strain_energy",pair(a.U)},{"external_potential_work",pair(a.W)},{"internal_tangent",matrixpairs(a.ki)},{"external_tangent",matrixpairs(a.ke)}});matrix(dir/"internal_tangent.mtx",a.ki,D);matrix(dir/"external_tangent.mtx",a.ke,D);auto K=a.ki;for(auto v:a.ke)K[v.first]-=v.second;matrix(dir/"tangent.mtx",K,D);}
 void advance(std::vector<DD>&u,double&current,double target,int depth){if(depth>=40||std::abs(target-current)<1e-8)throw std::runtime_error("DD continuation diagnostic limit; trials retained");auto candidate=u;auto a=assemble(u,current);Eigen::SparseLU<Eigen::SparseMatrix<double>>solver;solver.compute(reduced(a));json prediction={{"used",false}};if(solver.info()==Eigen::Success){Eigen::VectorXd rhs=Eigen::VectorXd::Zero(free.size());for(int j=0;j<free.size();++j)for(int c=0;c<2;++c)if(free[j]==3*n+c)rhs(j)=double(rate[c]);Eigen::VectorXd dx=solver.solve(rhs);if(solver.info()==Eigen::Success&&dx.allFinite()){json full=json::array();std::vector<double>du(D);for(int j=0;j<free.size();++j){du[free[j]]=dx(j);candidate[free[j]]+=DD(target-current)*DD(dx(j));}prediction={{"used",true},{"base_parameter",current},{"increment",target-current},{"full_predictor",du}};}}
  json history;bool ok=equilibrium(candidate,target,history);std::string label=(ok?"state_":"failed_")+std::to_string(idx++);state(label,candidate,target,history);states.push_back({{"label",label},{"parameter",target},{"accepted",ok},{"subdivision_depth",depth},{"predictor",prediction}});if(ok){u=candidate;current=target;return;}double middle=(current+target)/2;advance(u,current,middle,depth+1);advance(u,current,target,depth+1);
 }
public:
 Engine(const json&j,const quadrature::Quadrature&q,const json&meta,const std::string&path):job(j),md(j.at("model")),summary(meta),out(path){
  n=md["elements"];p=md["degree"];m=p-3;D=3*(n+1)+2*m*n;auto val=[&](const char*k){return decimal(md[k].dump());};L=val("length");h=L/DD(n);E=val("E");A=val("A");I=val("I");tol=decimal(job.value("solver_tolerance",json(1e-10)).dump());for(int c=0;c<2;++c){origin[c]=decimal(md["origin"][c].dump());tip0[c]=decimal(md["tip_force_base"][c].dump());rate[c]=decimal(md["tip_force_rate"][c].dump());line[c]=decimal(md["line_force"][c].dump());linerate[c]=decimal(md.value("line_force_rate",json::array({0.,0.}))[c].dump());}
  prescribed.resize(D);freeid.assign(D,-1);std::set<int>fix;for(auto b:md["fixed"]){int i=b[0];fix.insert(i);prescribed[i]=decimal(b[1].dump());}fixed.assign(fix.begin(),fix.end());for(int i=0;i<D;++i)if(!fix.count(i)){freeid[i]=free.size();free.push_back(i);}std::vector<double>seeds;for(int i=0;i<q.weights.size();++i)seeds.push_back(q.points(i,0));quad=beam_precision::gauss(seeds.size(),seeds);int Z=3+2*m;gram.assign(Z,std::vector<DD>(Z));for(auto pt:quad){DD x=pt.first,w=pt.second*h;std::vector<DD>ae(Z),be(Z);ae[0]=DD(1)/h;be[1]=DD(6)*(DD(1)-DD(2)*x)/(h*h);be[2]=DD(1)/h;for(int k=0;k<m;++k){ae[3+k]=B(k,x,1)/h;be[3+m+k]=C(k,x,2)/(h*h);}for(int i=0;i<Z;++i)for(int j=0;j<Z;++j)gram[i][j]+=w*(E*A*ae[i]*ae[j]+E*I*be[i]*be[j]);}summary["arithmetic"]="DD complete state and Gauss/assembly; binary64 SparseLU increments; unchanged mean-angle energy";summary["native_quadrature_highprecision"]=json::array();for(auto pt:quad)summary["native_quadrature_highprecision"].push_back({pair(pt.first),pair(pt.second)});
 }
 json solve(Eigen::MatrixXd&sol){auto u=prescribed;if(job.contains("initial_dofs")){const auto&a=job["initial_dofs"];if(a.size()!=D)throw std::runtime_error("DD initial state size");for(int i=0;i<D;++i)u[i]=decimal(a[i].dump());}if(job.contains("initial_dofs_highprecision")){const auto&a=job["initial_dofs_highprecision"];if(a.size()!=D)throw std::runtime_error("DD precise initial size");for(int i=0;i<D;++i)u[i]=DD(a[i][0].get<double>())+DD(a[i][1].get<double>());}
  std::string op=job["operation"];if(op=="evaluate"){const auto&a=job["evaluation_dofs"];if(a.size()!=D)throw std::runtime_error("DD evaluation size");for(int i=0;i<D;++i)u[i]=decimal(a[i].dump());double par=job["parameters"][0];state("evaluation",u,par,json::array());states.push_back({{"label","evaluation"},{"parameter",par},{"accepted",false},{"mode","prescribed field evaluation"}});}else{const auto&pars=job["parameters"];if(!pars.is_array()||pars.empty())throw std::runtime_error("DD path missing");double current=pars[0];json history;bool ok=equilibrium(u,current,history);state("state_0",u,current,history);idx=1;states.push_back({{"label","state_0"},{"parameter",current},{"accepted",ok}});if(!ok)throw std::runtime_error("DD initial equilibrium failed; preserved");for(int j=1;j<pars.size();++j){double target=pars[j];if(!std::isfinite(target)||target<=current)throw std::runtime_error("DD path not increasing");advance(u,current,target,0);}}
  sol.resize(D,1);for(int i=0;i<D;++i)sol(i)=double(u[i]);summary["states"]=states;summary["complete"]=true;return summary;
 }
};
}
}
