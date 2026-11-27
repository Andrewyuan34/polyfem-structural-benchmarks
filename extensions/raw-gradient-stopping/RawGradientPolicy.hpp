#pragma once
#include <Eigen/Core>
#include <array>
#include <vector>
#include <string>
#include <stdexcept>
namespace raw_gradient_v1 {
inline bool enabled=false;
inline std::vector<std::array<double,3>> samples;
inline void enable(const std::string &name) {
 if(name!="raw_free_component_v1") throw std::runtime_error("unknown gradient policy");
 enabled=true; samples.clear();
}
inline double measure(const Eigen::VectorXd &gradient) {
 if(!gradient.allFinite()) throw std::runtime_error("nonfinite raw gradient");
 const double l2=gradient.norm();
 const double linf=gradient.size()?gradient.cwiseAbs().maxCoeff():0.;
 samples.push_back({double(gradient.size()),l2,linf});
 return linf;
}
}
