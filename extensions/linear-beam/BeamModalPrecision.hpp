#pragma once
#include "BeamDoubleDouble.hpp"
#include <Eigen/SparseLU>
#include <map>
#include <memory>
namespace polyfem::varform {
using beam_precision::DD;
struct BeamQuadData {
 using Matrix=std::map<std::pair<int,int>,DD>;
 Matrix K,M;
 std::vector<std::vector<DD>> modes;
 std::vector<DD> eigenvalues;
 json history=json::array();
 static std::vector<DD> multiply(const Matrix &A,const std::vector<DD> &v){std::vector<DD> out(v.size());for(const auto &it:A)out[it.first.first]+=it.second*v[it.first.second];return out;}
 static DD dot(const std::vector<DD> &a,const std::vector<DD> &b){DD sum;for(size_t i=0;i<a.size();++i)sum+=a[i]*b[i];return sum;}
 static DD norm(const std::vector<DD> &a){return beam_precision::sqrt(dot(a,a));}
 static json pair(DD x){return json::array({x.hi,x.lo});}
 json export_json()const{json j={{"representation","Each numeric pair is exact binary64 hi plus lo; this is the solved state. Double text/JSON fields are rounded display projections."},{"K",json::array()},{"M",json::array()},{"modes",json::array()},{"eigenvalues",json::array()},{"refinement_history",history}};for(const auto &x:K)j["K"].push_back({x.first.first,x.first.second,x.second.hi,x.second.lo});for(const auto &x:M)j["M"].push_back({x.first.first,x.first.second,x.second.hi,x.second.lo});for(const auto &v:modes){json a=json::array();for(auto x:v)a.push_back(pair(x));j["modes"].push_back(a);}for(auto x:eigenvalues)j["eigenvalues"].push_back(pair(x));return j;}
};
inline std::shared_ptr<BeamQuadData> assemble_precise_beam(const json &model,int p,int n,const Eigen::MatrixXd &H,const std::vector<double> &seeds){
 using namespace beam_precision;auto out=std::make_shared<BeamQuadData>();int m=p-3,d=12+4*m;DD L=decimal(model["length"].dump()),h=L/DD(n);auto section=model["section"];
 auto val=[&](const std::string &s){return decimal(section[s].dump());};DD E=val("E"),A=val("A"),Iy=val("Iyy"),Iz=val("Izz"),J=val("J"),G=E/(DD(2)*(DD(1)+val("nu"))),rho=decimal(model["density"].dump()),ey=decimal(model["shear_center_y"].dump()),ez=decimal(model["shear_center_z"].dump());std::vector<DD> D={E*A,G*J,E*Iy,E*Iz};
 std::vector<std::vector<DD>> ke(d,std::vector<DD>(d)),me=ke;
 for(auto point:gauss(int(seeds.size()),seeds)){
  DD x=point.first,weight=point.second*h;std::vector<std::vector<DD>> U(3,std::vector<DD>(d)),rot=U,B(4,std::vector<DD>(d));int degree=p-2;
  for(int j=0;j<=degree;++j){DD xi=DD(j)/DD(degree),shape(1),derivative;
   for(int k=0;k<=degree;++k)if(k!=j)shape*=((x-DD(k)/DD(degree))/(xi-DD(k)/DD(degree)));
   for(int k=0;k<=degree;++k)if(k!=j){DD term=DD(1)/(xi-DD(k)/DD(degree));for(int l=0;l<=degree;++l)if(l!=j&&l!=k)term*=((x-DD(l)/DD(degree))/(xi-DD(l)/DD(degree)));derivative+=term;}
   int ia=j==0?0:j==degree?6:12+j-1,it=j==0?3:j==degree?9:12+m+j-1;U[0][ia]=shape;B[0][ia]=derivative/h;rot[0][it]=shape;B[1][it]=derivative/h;
  }
  for(int j=0;j<=p;++j){std::vector<DD> hh(3);for(int der=0;der<3;++der)for(int k=der;k<=p;++k){int multiplier=1;for(int t=0;t<der;++t)multiplier*=k-t;hh[der]+=DD(multiplier)*pow(x,k-der)*DD(H(k,j))/pow(h,der);}int iv,iw;DD sv(1),sw(1);
   if(j==0){iv=1;iw=2;}else if(j==1){iv=5;iw=4;sv=h;sw=-h;}else if(j==2){iv=7;iw=8;}else if(j==3){iv=11;iw=10;sv=h;sw=-h;}else{iv=12+2*m+j-4;iw=12+3*m+j-4;}
   U[1][iv]=sv*hh[0];rot[2][iv]=sv*hh[1];B[3][iv]=sv*hh[2];U[2][iw]=sw*hh[0];rot[1][iw]=-sw*hh[1];B[2][iw]=-sw*hh[2];
  }
  auto C=U;for(int i=0;i<d;++i){C[1][i]+=ez*rot[0][i];C[2][i]-=ey*rot[0][i];}
  for(int i=0;i<d;++i)for(int j=i;j<d;++j){DD kval,mval;for(int c=0;c<4;++c)kval+=D[c]*B[c][i]*B[c][j];for(int c=0;c<3;++c)mval+=A*C[c][i]*C[c][j];mval+=(Iy+Iz)*rot[0][i]*rot[0][j];ke[i][j]+=weight*kval;me[i][j]+=weight*rho*mval;}
 }
 for(int i=0;i<d;++i)for(int j=0;j<i;++j){ke[i][j]=ke[j][i];me[i][j]=me[j][i];}
 for(int e=0;e<n;++e){std::vector<int> ids(d);for(int c=0;c<6;++c){ids[c]=6*e+c;ids[c+6]=6*(e+1)+c;}for(int k=0;k<4*m;++k)ids[12+k]=6*(n+1)+4*m*e+k;for(int i=0;i<d;++i)for(int j=0;j<d;++j){if(ke[i][j].hi!=0)out->K[{ids[i],ids[j]}]+=ke[i][j];if(me[i][j].hi!=0)out->M[{ids[i],ids[j]}]+=me[i][j];}}
 return out;
}
inline void refine_precise_modes(BeamQuadData &data,const StiffnessMatrix &R,const Eigen::MatrixXd &kd,const Eigen::MatrixXd &md,Eigen::MatrixXd &modes,Eigen::VectorXd &values){
 using namespace beam_precision;int nf=R.cols(),nd=R.rows();std::vector<int> global(nf),free(nd,-1);for(int k=0;k<R.outerSize();++k)for(StiffnessMatrix::InnerIterator it(R,k);it;++it){global[it.col()]=it.row();free[it.row()]=it.col();}
 BeamQuadData::Matrix K,M;for(auto x:data.K)if(free[x.first.first]>=0&&free[x.first.second]>=0)K[{free[x.first.first],free[x.first.second]}]=x.second;for(auto x:data.M)if(free[x.first.first]>=0&&free[x.first.second]>=0)M[{free[x.first.first],free[x.first.second]}]=x.second;
 for(int mode=0;mode<values.size();++mode){std::vector<DD> v(nf);for(int i=0;i<nf;++i)v[i]=DD(modes(global[i],mode));DD lambda(values(mode));auto b=BeamQuadData::multiply(M,v);std::vector<Eigen::Triplet<double>> trips;
  for(int i=0;i<nf;++i){for(int j=0;j<nf;++j){double z=kd(i,j)-double(lambda)*md(i,j);if(z!=0)trips.emplace_back(i,j,z);}if(b[i].hi!=0){trips.emplace_back(i,nf,-double(b[i]));trips.emplace_back(nf,i,double(b[i]));}}
  StiffnessMatrix bordered(nf+1,nf+1);bordered.setFromTriplets(trips.begin(),trips.end());Eigen::SparseLU<StiffnessMatrix> solver;solver.compute(bordered);if(solver.info()!=Eigen::Success)throw std::runtime_error("modal refinement factorization failed");json history=json::array();
  for(int iteration=0;iteration<5;++iteration){auto a=BeamQuadData::multiply(K,v);b=BeamQuadData::multiply(M,v);std::vector<DD> residual(nf);Eigen::VectorXd rhs=Eigen::VectorXd::Zero(nf+1);for(int i=0;i<nf;++i){residual[i]=a[i]-lambda*b[i];rhs(i)=-double(residual[i]);}DD ratio=BeamQuadData::norm(residual)/(BeamQuadData::norm(a)+lambda*BeamQuadData::norm(b));history.push_back({{"iteration",iteration},{"residual",double(ratio)}});if(iteration>=2&&double(ratio)<1e-22)break;Eigen::VectorXd correction=solver.solve(rhs);if(!correction.allFinite())throw std::runtime_error("modal refinement nonfinite");for(int i=0;i<nf;++i)v[i]+=DD(correction(i));lambda+=DD(correction(nf));DD scale=sqrt(BeamQuadData::dot(v,BeamQuadData::multiply(M,v)));for(auto &x:v)x=x/scale;}
  std::vector<DD> full(nd);for(int i=0;i<nf;++i){full[global[i]]=v[i];modes(global[i],mode)=double(v[i]);}values(mode)=double(lambda);data.modes.push_back(full);data.eigenvalues.push_back(lambda);data.history.push_back({{"mode",mode+1},{"iterations",history}});
 }
}
}
