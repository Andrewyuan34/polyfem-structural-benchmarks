#include "C0InteriorPenaltyPlateVarForm.hpp"

#include <polyfem/quadrature/QuadQuadrature.hpp>
#include <polyfem/quadrature/LineQuadrature.hpp>
#include <polyfem/io/MatrixIO.hpp>
#include <polyfem/utils/Logger.hpp>
#include <polysolve/linear/Solver.hpp>
#include <Eigen/SparseCholesky>
#include <unsupported/Eigen/SparseExtra>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <limits>
#include <numeric>
#include <set>

namespace polyfem::varform
{
    namespace
    {
        void require(bool ok, const std::string &text)
        {
            if (!ok) log_and_throw_error("C0InteriorPenaltyPlate: {}", text);
        }

        void line_basis(double s, Eigen::Vector3d &v, Eigen::Vector3d &d, Eigen::Vector3d &dd)
        {
            v << 2*s*s-3*s+1, 4*s-4*s*s, 2*s*s-s;
            d << 4*s-3, 4-8*s, 4*s-1;
            dd << 4, -8, 4;
        }

        Eigen::Matrix3d constitutive(double D, double nu)
        {
            Eigen::Matrix3d C;
            C << 1, nu, 0, nu, 1, 0, 0, 0, (1-nu)/2;
            return D*C;
        }

        Eigen::Vector3d normal_moment_row(double D, double nu, const Eigen::Vector2d &n)
        {
            return D*Eigen::Vector3d(n(0)*n(0)+nu*n(1)*n(1), n(1)*n(1)+nu*n(0)*n(0), (1-nu)*n(0)*n(1));
        }
    }

    void C0InteriorPenaltyPlateVarForm::reset()
    {
        VarForm::reset(); space_.reset(); plate_ = json(); diagnostics_ = json::object();
        quads_.clear(); vertices_.clear(); connections_.clear(); edges_.clear(); areas_.clear(); fixed_.clear();
        nodes_.resize(0, 2); stiffness_.resize(0, 0); mass_.resize(0, 0); reduction_.resize(0, 0);
        rhs_.resize(0); physical_rhs_.resize(0); prescribed_.resize(0); slope_rhs_.resize(0);
    }

    void C0InteriorPenaltyPlateVarForm::init(const std::string &formulation, const Units &units, const json &input, const std::string &out)
    {
        VarForm::init(formulation, units, input, out);
        require(!args.contains("time") || args["time"].is_null(), "only static linear flat-plate solves are implemented");
        require(!args["contact"]["enabled"].get<bool>(), "contact is unsupported");
        require(args["space"]["discr_order"].is_number_integer() && args["space"]["discr_order"].get<int>() == 2, "this implementation requires scalar Q2 displacement");
        const json &m = args["materials"]; require(m.is_object(), "one homogeneous material is required");
        young_ = m.at("E").get<double>(); poisson_ = m.at("nu").get<double>();
        require(young_ > 0 && poisson_ > -1 && poisson_ < .5, "invalid elastic constants");
        const std::string file = resolve_input_path(m.at("plate_file").get<std::string>());
        std::ifstream stream(file); require(stream.good(), "cannot open plate_file " + file); stream >> plate_;
        const std::set<std::string> allowed{"thickness", "density", "penalty", "clamped_edges", "clamp_all_boundary", "point_loads", "prescribed_polynomial", "sample_resolution", "export_components"};
        for (auto it = plate_.begin(); it != plate_.end(); ++it) require(allowed.count(it.key()), "unknown plate_file key: " + it.key());
        thickness_ = plate_.at("thickness").get<double>(); density_ = plate_.value("density", 0.); penalty_ = plate_.value("penalty", 20.);
        require(thickness_ > 0 && density_ >= 0 && penalty_ > 0, "thickness/penalty must be positive and density nonnegative");
        rigidity_ = young_*std::pow(thickness_, 3)/(12*(1-poisson_*poisson_));
        quadrature_order_ = args["space"]["advanced"]["quadrature_order"].get<int>();
        if (quadrature_order_ <= 0) quadrature_order_ = 8;
        require(quadrature_order_ >= 3 && quadrature_order_ <= 50, "quadrature_order is Gauss points per axis, between3 and50");
        if (plate_.contains("prescribed_polynomial")) require(plate_["prescribed_polynomial"].size() == 6, "prescribed_polynomial is [1,x,y,x2,xy,y2] coefficients");
        diagnostics_ = {{"formulation", name()}, {"field_dimension", 1}, {"degree", 2}, {"geometry_degree", 1}, {"quadrature_points_per_axis", quadrature_order_}, {"bending_rigidity", rigidity_}, {"plate_definition", plate_}, {"solver_pipeline", "PolyFEM State -> VarForm -> native Mesh/FESpace/QuadQuadrature/LineQuadrature -> polysolve"}, {"penalty_definition", "gamma*D*max(edge_length/adjacent_cell_area); outward-normal slope jump; arithmetic mean of Mnn"}, {"boundary_conditions", "Clamped w strongly; outward normal slope by symmetric Nitsche; remaining edges naturally free"}, {"stress_convention", "curvature=(w_xx,w_yy,2w_xy); positive curvature flux=D*C*curvature; physical top-surface strain=-t/2*curvature"}};
    }

    bool C0InteriorPenaltyPlateVarForm::is_clamped(const Eigen::Vector2d &a, const Eigen::Vector2d &b) const
    {
        if (plate_.value("clamp_all_boundary", false)) return true;
        for (const auto &condition : plate_.value("clamped_edges", json::array()))
        {
            const int axis = condition.at("axis").get<int>(); require(axis == 0 || axis == 1, "clamped-edge axis must be0 or1");
            const double position = condition.at("position").get<double>(), tolerance = condition.value("tolerance", 1e-9);
            require(tolerance > 0, "clamped-edge tolerance must be positive");
            if (std::abs(a(axis)-position) <= tolerance && std::abs(b(axis)-position) <= tolerance) return true;
        }
        return false;
    }

    void C0InteriorPenaltyPlateVarForm::load_mesh(const mesh::Mesh &mesh, const json &)
    {
        require(mesh.dimension() == 2 && !mesh.is_volume(), "a planar2D quadrilateral mesh is required");
        require(!mesh.is_rational() && (mesh.orders().size() == 0 || mesh.orders().maxCoeff() <= 1), "only straight-sided Q1 geometry is supported; higher-order geometry must not be silently downgraded");
        std::vector<Eigen::Vector2d> points;
        for (int i = 0; i < mesh.n_vertices(); ++i) points.push_back(mesh.point(i).head(2).transpose());
        std::map<std::array<int, 2>, int> edge_map;
        for (int e = 0; e < mesh.n_elements(); ++e)
        {
            require(mesh.n_face_vertices(e) == 4, "only conforming four-corner quadrilaterals are supported");
            std::array<int, 4> v; Quad P;
            for (int k = 0; k < 4; ++k) { v[k] = mesh.face_vertex(e, k); P.row(k) = points[v[k]].transpose(); }
            double signed_area = 0;
            for (int k = 0; k < 4; ++k) signed_area += P(k, 0)*P((k+1)%4, 1)-P(k, 1)*P((k+1)%4, 0);
            if (signed_area < 0) { std::swap(v[1], v[3]); for (int k = 0; k < 4; ++k) P.row(k) = points[v[k]].transpose(); signed_area = -signed_area; }
            require(signed_area > 0, "degenerate quadrilateral"); quads_.push_back(P); vertices_.push_back(v); areas_.push_back(signed_area/2);
            std::array<int, 4> mid;
            for (int side = 0; side < 4; ++side)
            {
                std::array<int, 2> key{std::min(v[side], v[(side+1)%4]), std::max(v[side], v[(side+1)%4])};
                auto it = edge_map.find(key);
                if (it == edge_map.end())
                {
                    Edge edge; edge.vertices = key; edge.midpoint = int(points.size()); points.push_back((points[key[0]]+points[key[1]])/2);
                    const int id = int(edges_.size()); edges_.push_back(edge); edge_map[key] = id; it = edge_map.find(key);
                }
                auto &edge = edges_[it->second]; edge.sides.push_back({e, side}); mid[side] = edge.midpoint;
                require(edge.sides.size() <= 2, "nonmanifold quadrilateral edge");
            }
            const int center = int(points.size()); points.push_back(P.colwise().mean().transpose());
            connections_.push_back({v[0], mid[0], v[1], mid[3], center, mid[1], v[3], mid[2], v[2]});
        }
        nodes_.resize(points.size(), 2); for (int i = 0; i < points.size(); ++i) nodes_.row(i) = points[i].transpose();
        std::set<int> fixed;
        for (auto &edge : edges_) if (edge.sides.size() == 1)
        {
            edge.clamped = is_clamped(points[edge.vertices[0]], points[edge.vertices[1]]);
            if (edge.clamped) { fixed.insert(edge.vertices[0]); fixed.insert(edge.vertices[1]); fixed.insert(edge.midpoint); }
        }
        fixed_.assign(fixed.begin(), fixed.end()); require(!fixed_.empty(), "at least one clamped boundary edge is required for a static solve");
        double minimum_jacobian = std::numeric_limits<double>::max();
        for (int e = 0; e < quads_.size(); ++e) for (double s : {0., 1.}) for (double t : {0., 1.}) minimum_jacobian = std::min(minimum_jacobian, jet(e, s, t).determinant);
        require(minimum_jacobian > 0, "nonconvex or folded Q1 mapping");
        diagnostics_["native_elements"] = quads_.size(); diagnostics_["original_mesh_vertices"] = mesh.n_vertices(); diagnostics_["basis_nodes"] = points.size();
        diagnostics_["minimum_corner_jacobian"] = minimum_jacobian; diagnostics_["area"] = std::accumulate(areas_.begin(), areas_.end(), 0.);
    }

    C0InteriorPenaltyPlateVarForm::Jet C0InteriorPenaltyPlateVarForm::jet(int element, double s, double t) const
    {
        const Quad &P = quads_[element]; Eigen::Vector4d N; N << (1-s)*(1-t), s*(1-t), s*t, (1-s)*t;
        Eigen::Matrix<double, 4, 2> dn; dn << -(1-t), -(1-s), 1-t, -s, t, s, -t, 1-s;
        const Eigen::Matrix2d J = P.transpose()*dn; Jet result; result.point = P.transpose()*N; result.determinant = J.determinant();
        require(result.determinant > 0, "nonpositive mapping Jacobian"); const Eigen::Matrix2d inv = J.inverse();
        const Eigen::Vector2d cross = (P.row(0)-P.row(1)+P.row(2)-P.row(3)).transpose();
        Eigen::Vector3d a, da, dda, b, db, ddb; line_basis(s, a, da, dda); line_basis(t, b, db, ddb);
        for (int j = 0; j < 3; ++j) for (int i = 0; i < 3; ++i)
        {
            const int k = 3*j+i; result.value(k) = a(i)*b(j);
            result.gradient.row(k) = Eigen::RowVector2d(da(i)*b(j), a(i)*db(j))*inv;
            Eigen::Matrix2d H; const double mixed = da(i)*db(j)-result.gradient.row(k).dot(cross);
            H << dda(i)*b(j), mixed, mixed, a(i)*ddb(j);
            // H_x N = J^-T (H_reference N - grad_x N dot H_reference F) J^-1.
            // Omitting the map-Hessian term fails even the physical affine patch on trapezoids.
            const Eigen::Matrix2d physical = inv.transpose()*H*inv;
            result.curvature.col(k) << physical(0, 0), physical(1, 1), 2*physical(0, 1);
        }
        return result;
    }

    Eigen::Vector2d C0InteriorPenaltyPlateVarForm::edge_reference(int side, double q) const
    {
        switch (side) { case 0: return {q, 0}; case 1: return {1, q}; case 2: return {1-q, 1}; default: return {0, 1-q}; }
    }

    double C0InteriorPenaltyPlateVarForm::polynomial(const Eigen::Vector2d &X) const
    {
        if (!plate_.contains("prescribed_polynomial")) return 0;
        const std::vector<double> p = plate_["prescribed_polynomial"]; const double x = X(0), y = X(1);
        return p[0]+p[1]*x+p[2]*y+p[3]*x*x+p[4]*x*y+p[5]*y*y;
    }

    Eigen::Vector2d C0InteriorPenaltyPlateVarForm::polynomial_gradient(const Eigen::Vector2d &X) const
    {
        if (!plate_.contains("prescribed_polynomial")) return Eigen::Vector2d::Zero();
        const std::vector<double> p = plate_["prescribed_polynomial"];
        return {p[1]+2*p[3]*X(0)+p[4]*X(1), p[2]+p[4]*X(0)+2*p[5]*X(1)};
    }

    void C0InteriorPenaltyPlateVarForm::build_basis(mesh::Mesh &mesh, bool, const json &)
    {
        space_.value_dim = 1; space_.n_bases = nodes_.rows(); space_.disc_orders = Eigen::VectorXi::Constant(quads_.size(), 2);
        space_.bases = std::make_shared<std::vector<basis::ElementBases>>(quads_.size());
        for (int e = 0; e < quads_.size(); ++e)
        {
            auto &element = (*space_.bases)[e]; element.bases.resize(9);
            for (int k = 0; k < 9; ++k)
            {
                const int i = k%3, j = k/3, global = connections_[e][k]; auto &basis = element.bases[k];
                RowVectorNd node = nodes_.row(global); basis.init(2, global, k, node);
                basis.set_basis([i, j](const Eigen::MatrixXd &p, Eigen::MatrixXd &out) {
                    out.resize(p.rows(), 1); for (int q = 0; q < p.rows(); ++q) { Eigen::Vector3d a, da, dda, b, db, ddb; line_basis(p(q, 0), a, da, dda); line_basis(p(q, 1), b, db, ddb); out(q, 0) = a(i)*b(j); }
                });
                basis.set_grad([i, j](const Eigen::MatrixXd &p, Eigen::MatrixXd &out) {
                    out.resize(p.rows(), 2); for (int q = 0; q < p.rows(); ++q) { Eigen::Vector3d a, da, dda, b, db, ddb; line_basis(p(q, 0), a, da, dda); line_basis(p(q, 1), b, db, ddb); out(q, 0) = da(i)*b(j); out(q, 1) = a(i)*db(j); }
                });
            }
            element.set_quadrature([this](quadrature::Quadrature &q) { quadrature::QuadQuadrature().get_quadrature(quadrature_order_, q); });
        }
        prescribed_ = Eigen::VectorXd::Zero(space_.ndof()); std::set<int> fixed(fixed_.begin(), fixed_.end());
        std::vector<Eigen::Triplet<double>> reduction; int count = 0;
        for (int i = 0; i < nodes_.rows(); ++i) if (fixed.count(i)) prescribed_(i) = polynomial(nodes_.row(i).transpose()); else reduction.emplace_back(i, count++, 1);
        reduction_.resize(space_.ndof(), count); reduction_.setFromTriplets(reduction.begin(), reduction.end());
        diagnostics_["strongly_constrained_w_nodes"] = fixed_; diagnostics_["free_dofs"] = count;
    }

    bool C0InteriorPenaltyPlateVarForm::inverse(int e, const Eigen::Vector2d &x, Eigen::Vector2d &uv) const
    {
        const Quad &P = quads_[e];
        if ((x.array() < P.colwise().minCoeff().transpose().array()-1e-9).any() || (x.array() > P.colwise().maxCoeff().transpose().array()+1e-9).any()) return false;
        uv.setConstant(.5);
        for (int iteration = 0; iteration < 20; ++iteration)
        {
            const double s = uv(0), t = uv(1); Eigen::Vector4d N; N << (1-s)*(1-t), s*(1-t), s*t, (1-s)*t;
            Eigen::Matrix<double, 4, 2> dn; dn << -(1-t), -(1-s), 1-t, -s, t, s, -t, 1-s;
            const Eigen::Matrix2d J = P.transpose()*dn; if (std::abs(J.determinant()) < 1e-20) return false;
            const Eigen::Vector2d delta = J.inverse()*(x-P.transpose()*N); uv += delta; if (delta.norm() < 1e-13) break;
        }
        return uv.minCoeff() >= -1e-9 && uv.maxCoeff() <= 1+1e-9 && (jet(e, uv(0), uv(1)).point-x).norm() < 1e-9;
    }

    int C0InteriorPenaltyPlateVarForm::locate(const Eigen::Vector2d &x, Eigen::Vector2d &uv) const
    {
        for (int e = 0; e < quads_.size(); ++e) if (inverse(e, x, uv)) return e;
        return -1;
    }

    void C0InteriorPenaltyPlateVarForm::assemble_rhs(const mesh::Mesh &)
    {
        physical_rhs_ = Eigen::VectorXd::Zero(space_.ndof());
        for (const auto &load : plate_.value("point_loads", json::array()))
        {
            const std::vector<double> p = load.at("point"); require(p.size() == 2, "point load needs physical point[2]");
            Eigen::Vector2d uv; const int e = locate({p[0], p[1]}, uv); require(e >= 0, "point load lies outside the physical mesh");
            const Jet q = jet(e, uv(0), uv(1)); const double force = load.at("value").get<double>();
            for (int k = 0; k < 9; ++k) physical_rhs_(connections_[e][k]) += force*q.value(k);
        }
        rhs_ = physical_rhs_; diagnostics_["applied_transverse_force_sum"] = physical_rhs_.sum();
        diagnostics_["applied_first_moments_x_y"] = {nodes_.col(0).dot(physical_rhs_), nodes_.col(1).dot(physical_rhs_)};
    }

    void C0InteriorPenaltyPlateVarForm::assemble_mass_mat(const mesh::Mesh &, const json &)
    {
        // Consistent translational KL mass is available for external spectral checks.
        // Static formulation only.
        if (density_ <= 0) return;
        std::vector<Eigen::Triplet<double>> trips;
        for (int e = 0; e < quads_.size(); ++e)
        {
            quadrature::Quadrature q; quadrature::QuadQuadrature().get_quadrature(quadrature_order_, q);
            Eigen::Matrix<double, 9, 9> local = Eigen::Matrix<double, 9, 9>::Zero();
            for (int k = 0; k < q.weights.size(); ++k) { const auto j = jet(e, q.points(k, 0), q.points(k, 1)); local.noalias() += density_*thickness_*q.weights(k)*j.determinant*(j.value*j.value.transpose()); }
            for (int i = 0; i < 9; ++i) for (int j = 0; j < 9; ++j) trips.emplace_back(connections_[e][i], connections_[e][j], local(i, j));
        }
        mass_.resize(space_.ndof(), space_.ndof()); mass_.setFromTriplets(trips.begin(), trips.end());
        diagnostics_["consistent_transverse_mass_sum"] = mass_.sum();
        diagnostics_["expected_transverse_mass"] = density_*thickness_*std::accumulate(areas_.begin(), areas_.end(), 0.);
    }

    void C0InteriorPenaltyPlateVarForm::assemble_edges(std::vector<Eigen::Triplet<double>> &trips, bool boundary)
    {
        quadrature::Quadrature q; quadrature::LineQuadrature().get_quadrature(quadrature_order_, q);
        for (const auto &edge : edges_)
        {
            if ((edge.sides.size() == 1) != boundary || (boundary && !edge.clamped)) continue;
            const int e0 = edge.sides[0][0], s0 = edge.sides[0][1]; const Quad &P0 = quads_[e0];
            const Eigen::Vector2d a = P0.row(s0).transpose(), b = P0.row((s0+1)%4).transpose(), tangent = b-a;
            const double length = tangent.norm(); const Eigen::Vector2d n(tangent(1)/length, -tangent(0)/length);
            std::set<int> unique; double inverse_height = 0;
            for (const auto &side : edge.sides) { unique.insert(connections_[side[0]].begin(), connections_[side[0]].end()); inverse_height = std::max(inverse_height, length/areas_[side[0]]); }
            const std::vector<int> ids(unique.begin(), unique.end()); std::map<int, int> local; for (int k = 0; k < ids.size(); ++k) local[ids[k]] = k;
            const double tau = penalty_*rigidity_*inverse_height;
            Eigen::MatrixXd K = Eigen::MatrixXd::Zero(ids.size(), ids.size());
            for (int k = 0; k < q.weights.size(); ++k)
            {
                const Eigen::Vector2d X = a+q.points(k, 0)*tangent; Eigen::VectorXd jump = Eigen::VectorXd::Zero(ids.size()), mean = jump;
                for (const auto &side : edge.sides)
                {
                    const int e = side[0], s = side[1]; const Quad &P = quads_[e];
                    const Eigen::Vector2d aa = P.row(s).transpose(), bb = P.row((s+1)%4).transpose(), tt = bb-aa;
                    const double f = (X-aa).dot(tt)/tt.squaredNorm(); const Eigen::Vector2d uv = edge_reference(s, f), outward(tt(1)/tt.norm(), -tt(0)/tt.norm());
                    const Jet j = jet(e, uv(0), uv(1)); const Nine derivative = j.gradient*outward;
                    const Nine moment = j.curvature.transpose()*normal_moment_row(rigidity_, poisson_, n);
                    for (int i = 0; i < 9; ++i) { const int at = local[connections_[e][i]]; jump(at) += derivative(i); mean(at) += moment(i)/edge.sides.size(); }
                }
                const double weight = length*q.weights(k);
                K.noalias() += weight*(-mean*jump.transpose()-jump*mean.transpose()+tau*jump*jump.transpose());
                if (boundary)
                {
                    const double slope = polynomial_gradient(X).dot(n);
                    for (int i = 0; i < ids.size(); ++i) slope_rhs_(ids[i]) += weight*slope*(-mean(i)+tau*jump(i));
                }
            }
            for (int i = 0; i < ids.size(); ++i) for (int j = 0; j < ids.size(); ++j) trips.emplace_back(ids[i], ids[j], K(i, j));
        }
    }

    void C0InteriorPenaltyPlateVarForm::assemble_stiffness()
    {
        const auto start = std::chrono::steady_clock::now(); const Eigen::Matrix3d C = constitutive(rigidity_, poisson_);
        std::vector<Eigen::Triplet<double>> trips; double affine_error = 0, quadratic_error = 0, callback_error = 0;
        slope_rhs_ = Eigen::VectorXd::Zero(space_.ndof());
        for (int e = 0; e < quads_.size(); ++e)
        {
            quadrature::Quadrature q; (*space_.bases)[e].compute_quadrature(q); std::vector<assembler::AssemblyValues> native; (*space_.bases)[e].evaluate_bases(q.points, native);
            Eigen::Matrix<double, 9, 9> K = Eigen::Matrix<double, 9, 9>::Zero(); Eigen::Matrix<double, 9, 3> affine; Nine quadratic;
            for (int i = 0; i < 9; ++i) { const auto x = nodes_.row(connections_[e][i]); affine.row(i) << 1, x(0), x(1); quadratic(i) = .17*x(0)*x(0)-.23*x(0)*x(1)+.11*x(1)*x(1); }
            for (int k = 0; k < q.weights.size(); ++k)
            {
                auto j = jet(e, q.points(k, 0), q.points(k, 1));
                affine_error = std::max(affine_error, (j.curvature*affine).cwiseAbs().maxCoeff());
                quadratic_error = std::max(quadratic_error, (j.curvature*quadratic-Eigen::Vector3d(.34, .22, -.46)).cwiseAbs().maxCoeff());
                for (int i = 0; i < 9; ++i) callback_error = std::max(callback_error, std::abs(j.value(i)-native[i].val(k)));
                K.noalias() += q.weights(k)*j.determinant*(j.curvature.transpose()*C*j.curvature);
            }
            for (int i = 0; i < 9; ++i) for (int j = 0; j < 9; ++j) trips.emplace_back(connections_[e][i], connections_[e][j], K(i, j));
        }
        require(affine_error < 1e-6 && quadratic_error < 1e-6 && callback_error < 1e-12, "physical polynomial/basis self-check failed");
        assemble_edges(trips, false);
        StiffnessMatrix unconstrained(space_.ndof(), space_.ndof()); unconstrained.setFromTriplets(trips.begin(), trips.end());
        Eigen::MatrixXd rigid(nodes_.rows(), 3); rigid.col(0).setOnes(); rigid.rightCols(2) = nodes_;
        diagnostics_["rigid_affine_operator_residual_over_matrix_norm"] = (unconstrained*rigid).cwiseAbs().maxCoeff()/std::max(1., unconstrained.norm());
        assemble_edges(trips, true);
        stiffness_.resize(space_.ndof(), space_.ndof()); stiffness_.setFromTriplets(trips.begin(), trips.end()); stiffness_.makeCompressed();
        rhs_ = physical_rhs_+slope_rhs_;
        const StiffnessMatrix skew = stiffness_-StiffnessMatrix(stiffness_.transpose());
        diagnostics_["relative_matrix_symmetry_error"] = skew.norm()/stiffness_.norm();
        diagnostics_["basis_checks"] = {{"physical_affine_curvature_linf", affine_error}, {"physical_quadratic_curvature_linf", quadratic_error}, {"native_basis_callback_linf", callback_error}};
        if (plate_.value("export_components", false)) Eigen::saveMarket(unconstrained, resolve_output_path("plate_bulk_and_interior.mtx"));
        const std::string path = args["output"]["data"]["full_mat"]; if (!path.empty()) Eigen::saveMarket(stiffness_, resolve_output_path(path));
        timings.assembling_stiffness_mat_time = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    }

    void C0InteriorPenaltyPlateVarForm::compute_slope_diagnostics(const Eigen::VectorXd &u)
    {
        quadrature::Quadrature q; quadrature::LineQuadrature().get_quadrature(quadrature_order_, q);
        double mismatch = 0, maximum = 0; Eigen::Vector2d moment_virtual_work = Eigen::Vector2d::Zero();
        for (const auto &edge : edges_) if (edge.clamped)
        {
            const int e = edge.sides[0][0], side = edge.sides[0][1]; const Quad &P = quads_[e];
            const Eigen::Vector2d a = P.row(side).transpose(), b = P.row((side+1)%4).transpose(), t = b-a;
            const double length = t.norm(), tau = penalty_*rigidity_*length/areas_[e]; const Eigen::Vector2d n(t(1)/length, -t(0)/length);
            Nine local; for (int i = 0; i < 9; ++i) local(i) = u(connections_[e][i]);
            for (int k = 0; k < q.weights.size(); ++k)
            {
                const auto uv = edge_reference(side, q.points(k, 0)); const auto j = jet(e, uv(0), uv(1));
                const double delta = local.dot(j.gradient*n)-polynomial_gradient(j.point).dot(n);
                const double numerical_moment = normal_moment_row(rigidity_, poisson_, n).dot(j.curvature*local)-tau*delta;
                mismatch += delta*delta*length*q.weights(k); maximum = std::max(maximum, std::abs(delta));
                moment_virtual_work -= numerical_moment*n*length*q.weights(k);
            }
        }
        diagnostics_["clamped_normal_slope_mismatch_L2"] = std::sqrt(mismatch); diagnostics_["clamped_normal_slope_mismatch_max_at_gauss"] = maximum;
        diagnostics_["weak_clamp_moment_virtual_work_for_w_x_and_w_y"] = {moment_virtual_work(0), moment_virtual_work(1)};
    }

    void C0InteriorPenaltyPlateVarForm::solve_problem(Eigen::MatrixXd &solution, const InitialConditionOverride *initial, const ForwardStepCallback &)
    {
        require(initial == nullptr, "initial conditions are unavailable for static plates"); assemble_stiffness();
        const auto start = std::chrono::steady_clock::now(); StiffnessMatrix reduced = reduction_.transpose()*stiffness_*reduction_;
        Eigen::VectorXd load = reduction_.transpose()*(rhs_-stiffness_*prescribed_);
        // polysolve takes an Eigen::Ref output and cannot resize an empty vector.
        Eigen::VectorXd x = Eigen::VectorXd::Zero(reduced.rows());
        Eigen::SimplicialLDLT<StiffnessMatrix> coercivity;
        coercivity.compute(reduced);
        require(coercivity.info() == Eigen::Success && coercivity.vectorD().minCoeff() > 0, "constrained operator is not positive definite; inspect geometry and penalty stability");
        diagnostics_["minimum_constrained_ldlt_pivot"] = coercivity.vectorD().minCoeff();
        auto solver = polysolve::linear::Solver::create(args["solver"]["linear"], logger()); solver->analyze_pattern(reduced, reduced.rows()); solver->factorize(reduced); solver->solve(load, x);
        require(x.allFinite(), "nonfinite plate solution"); solution = reduction_*x+prescribed_;
        const Eigen::VectorXd internal = stiffness_*solution.col(0), residual = internal-rhs_, free = reduction_.transpose()*residual;
        diagnostics_["free_residual_linf"] = free.lpNorm<Eigen::Infinity>(); diagnostics_["free_residual_relative_rhs"] = free.norm()/std::max(1., load.norm());
        diagnostics_["strain_energy_discrete"] = .5*solution.col(0).dot(internal); diagnostics_["physical_load_half_work"] = .5*solution.col(0).dot(physical_rhs_);
        double fixed_error = 0, reaction = 0; Eigen::Vector2d first_moment = Eigen::Vector2d::Zero();
        for (int i : fixed_) { fixed_error = std::max(fixed_error, std::abs(solution(i)-prescribed_(i))); reaction += residual(i); first_moment += nodes_.row(i).transpose()*residual(i); }
        diagnostics_["strong_w_constraint_linf"] = fixed_error; diagnostics_["nodal_support_transverse_force"] = reaction;
        diagnostics_["nodal_support_first_moments_x_y"] = {first_moment(0), first_moment(1)};
        compute_slope_diagnostics(solution.col(0)); diagnostics_["point_load_displacements"] = json::array();
        for (const auto &load : plate_.value("point_loads", json::array()))
        {
            const std::vector<double> p = load.at("point"); Eigen::Vector2d uv; const int e = locate({p[0], p[1]}, uv); const auto j = jet(e, uv(0), uv(1)); double value = 0;
            for (int i = 0; i < 9; ++i) value += j.value(i)*solution(connections_[e][i]);
            diagnostics_["point_load_displacements"].push_back({{"point", p}, {"w", value}, {"load", load.at("value")}});
        }
        solver->get_info(stats.solver_info); diagnostics_["linear_solver_info"] = stats.solver_info;
        stats.num_dofs = space_.ndof(); stats.nn_zero = stiffness_.nonZeros(); timings.solving_time = std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count();
    }

    io::OutStatsData C0InteriorPenaltyPlateVarForm::compute_errors(const Eigen::MatrixXd &solution)
    {
        if (plate_.contains("prescribed_polynomial"))
        {
            double error = 0; Eigen::VectorXd exact(nodes_.rows()); for (int i = 0; i < nodes_.rows(); ++i) { exact(i) = polynomial(nodes_.row(i).transpose()); error = std::max(error, std::abs(solution(i)-exact(i))); }
            diagnostics_["prescribed_polynomial_nodal_linf"] = error;
            diagnostics_["prescribed_polynomial_free_residual_linf"] = (reduction_.transpose()*(stiffness_*exact-rhs_)).lpNorm<Eigen::Infinity>();
        }
        return stats;
    }

    void C0InteriorPenaltyPlateVarForm::save_json(const Eigen::MatrixXd &, std::ostream &out) const { out << std::setw(2) << diagnostics_ << std::endl; }

    io::OutputSpace C0InteriorPenaltyPlateVarForm::output_space() const
    {
        io::OutputSpace out; out.mesh = mesh_.get(); return out;
    }

    std::vector<io::OutputField> C0InteriorPenaltyPlateVarForm::output_fields(const io::OutputSample &sample, const Eigen::MatrixXd &solution, const io::OutputFieldOptions &) const
    {
        io::OutputField w; w.name = "displacement"; w.values = Eigen::MatrixXd::Zero(sample.points.rows(), 3);
        io::OutputField curvature; curvature.name = "curvature_xx_yy_2xy"; curvature.values.resize(sample.points.rows(), 3);
        for (int k = 0; k < sample.points.rows(); ++k)
        {
            Eigen::Vector2d uv; const Eigen::Vector2d point = sample.points.row(k).head(2).transpose();
            int e = sample.element_ids.size() == sample.points.rows() ? sample.element_ids(k) : -1;
            // Curvature is discontinuous. Preserve the exporter's incident element,
            // rather than silently returning the first cell sharing an edge point.
            if (e >= 0 && e < quads_.size()) require(inverse(e, point, uv), "output point is outside its declared element");
            else e = locate(point, uv);
            require(e >= 0, "output point outside plate");
            const auto j = jet(e, uv(0), uv(1)); Nine local; for (int i = 0; i < 9; ++i) local(i) = solution(connections_[e][i]);
            w.values(k, 2) = j.value.dot(local); curvature.values.row(k) = (j.curvature*local).transpose();
        }
        return {w, curvature};
    }

    void C0InteriorPenaltyPlateVarForm::export_data(const Eigen::MatrixXd &solution) const
    {
        std::string path = args["output"]["data"]["solution"]; if (!path.empty()) io::write_matrix(resolve_output_path(path), solution);
        path = args["output"]["data"]["nodes"]; if (!path.empty()) io::write_matrix(resolve_output_path(path), nodes_);
        io::write_matrix(resolve_output_path("plate_rhs.txt"), rhs_); io::write_matrix(resolve_output_path("plate_physical_rhs.txt"), physical_rhs_);
        io::write_matrix(resolve_output_path("plate_prescribed.txt"), prescribed_);
        if (mass_.rows() > 0) Eigen::saveMarket(mass_, resolve_output_path("plate_mass.mtx"));
        std::ofstream samples(resolve_output_path("plate_corner_stress.csv"));
        samples << std::setprecision(17) << "element,corner,x,y,w,kappa_xx,kappa_yy,kappa_2xy,curvature_flux_xx,curvature_flux_yy,curvature_flux_xy,top_sigma_xx,top_sigma_yy,top_tau_xy\n";
        for (int e = 0; e < quads_.size(); ++e) for (int corner = 0; corner < 4; ++corner)
        {
            const auto uv = edge_reference(corner, 0.); const auto j = jet(e, uv(0), uv(1)); Nine local;
            for (int i = 0; i < 9; ++i) local(i) = solution(connections_[e][i]);
            const Eigen::Vector3d curvature = j.curvature*local, moment = constitutive(rigidity_, poisson_)*curvature;
            const Eigen::Vector3d top_stress = -6*moment/(thickness_*thickness_);
            samples << e << ',' << corner << ',' << j.point(0) << ',' << j.point(1) << ',' << j.value.dot(local);
            for (int c = 0; c < 3; ++c) samples << ',' << curvature(c);
            for (int c = 0; c < 3; ++c) samples << ',' << moment(c);
            for (int c = 0; c < 3; ++c) samples << ',' << top_stress(c);
            samples << '\n';
        }
        json topology = {{"local_node_order", "tensor product: xi fastest; reference[0,1]^2"}, {"connections", connections_}, {"strong_w_constraints", fixed_}, {"coefficient_type", "scalar interpolatory transverse nodal displacement"}};
        std::ofstream stream(resolve_output_path("plate_topology.json")); stream << std::setw(2) << topology << std::endl;
    }
}
