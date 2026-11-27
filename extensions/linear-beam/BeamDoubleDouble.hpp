#pragma once
#include <cmath>
#include <string>
#include <vector>
#include <utility>
#include <stdexcept>
namespace polyfem::varform::beam_precision {
// Unevaluated sum of two binary64 values. Error-free TwoSum/TwoProduct use
// explicitly rounded arithmetic and std::fma; no fast-math is permitted.
struct DD {
 double hi=0,lo=0;
 DD()=default;DD(double a):hi(a){};DD(double a,double b):hi(a),lo(b){}
 explicit operator double()const{return hi+lo;}
};
inline DD two_sum(double a,double b){double s=a+b,v=s-a;return {s,(a-(s-v))+(b-v)};}
inline DD operator+(DD a,DD b){DD s=two_sum(a.hi,b.hi),t=two_sum(a.lo,b.lo);s=two_sum(s.hi,s.lo+t.hi);return two_sum(s.hi,s.lo+t.lo);}
inline DD operator-(DD a){return {-a.hi,-a.lo};}
inline DD operator-(DD a,DD b){return a+(-b);}
inline DD operator*(DD a,DD b){double p=a.hi*b.hi,e=std::fma(a.hi,b.hi,-p);DD r=two_sum(p,e);r=r+DD(a.hi*b.lo)+DD(a.lo*b.hi);return r+DD(a.lo*b.lo);}
inline DD operator/(DD a,DD b){if(b.hi==0)throw std::runtime_error("DD division by zero");DD q(a.hi/b.hi);DD r=a-b*q;DD q2(r.hi/b.hi);r=r-b*q2;return q+q2+DD(r.hi/b.hi);}
inline DD &operator+=(DD &a,DD b){a=a+b;return a;}
inline DD &operator-=(DD &a,DD b){a=a-b;return a;}
inline DD &operator*=(DD &a,DD b){a=a*b;return a;}
inline DD sqrt(DD a){if(a.hi<0)throw std::runtime_error("DD negative sqrt");if(a.hi==0)return DD(0);DD x(std::sqrt(a.hi));for(int i=0;i<2;++i)x+=(a-x*x)/(DD(2)*x);return x;}
inline DD pow(DD a,int n){DD r(1);for(int i=0;i<n;++i)r*=a;return r;}
inline DD decimal(const std::string &s){
 size_t i=0;bool negative=false;if(s[i]=='-'||s[i]=='+'){negative=s[i]=='-';++i;}DD r(0);int exponent=0;bool point=false;
 for(;i<s.size()&&s[i]!='e'&&s[i]!='E';++i){if(s[i]=='.'){point=true;continue;}if(s[i]<'0'||s[i]>'9')throw std::runtime_error("invalid DD decimal");r=r*DD(10)+DD(s[i]-'0');if(point)--exponent;}
 if(i<s.size())exponent+=std::stoi(s.substr(i+1));if(exponent>=0)r*=pow(DD(10),exponent);else r=r/pow(DD(10),-exponent);return negative?-r:r;
}
inline std::pair<DD,DD> legendre(int n,DD z){DD p(1),p0(0);for(int k=1;k<=n;++k){DD t=p;p=(DD(2*k-1)*z*p-DD(k-1)*p0)/DD(k);p0=t;}DD dp=DD(n)*(z*p-p0)/(z*z-DD(1));return {p,dp};}
inline std::vector<std::pair<DD,DD>> gauss(int n,const std::vector<double> &seeds){
 if(int(seeds.size())!=n)throw std::runtime_error("Gauss seed count mismatch");std::vector<std::pair<DD,DD>> out;
 for(double seed:seeds){DD z=DD(2)*DD(seed)-DD(1);for(int j=0;j<5;++j){auto p=legendre(n,z);z-=p.first/p.second;}auto p=legendre(n,z);DD w=DD(1)/((DD(1)-z*z)*p.second*p.second);out.push_back({(z+DD(1))/DD(2),w});}return out;
}
}
