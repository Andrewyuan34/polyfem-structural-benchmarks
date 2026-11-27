#include "KirchhoffLoveShellVarForm.hpp"

#include <polyfem/quadrature/QuadQuadrature.hpp>
#include <polyfem/quadrature/LineQuadrature.hpp>
#include <polyfem/io/MatrixIO.hpp>
#include <polyfem/utils/Logger.hpp>
#include <polysolve/linear/Solver.hpp>
#include <unsupported/Eigen/SparseExtra>
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <set>

namespace polyfem::varform
{
    namespace
    {
        double bspline(const std::vector<double> &knots, int i, int degree, double x, int derivative = 0)
        {
            if (degree < 0 || derivative > degree) return 0;
            if (x < knots.front() && x >= knots.front() - 1e-12) x = knots.front();
            if (x >= knots.back() && x <= knots.back() + 1e-12) x = std::nextafter(knots.back(), knots.front());
            if (derivative > 0)
            {
                double value = 0;
                const double a = knots[i + degree] - knots[i];
                const double b = knots[i + degree + 1] - knots[i + 1];
                if (a > 0) value += degree / a * bspline(knots, i, degree - 1, x, derivative - 1);
                if (b > 0) value -= degree / b * bspline(knots, i + 1, degree - 1, x, derivative - 1);
                return value;
            }
            if (degree == 0) return knots[i] <= x && x < knots[i + 1] ? 1 : 0;
            double value = 0;
            const double a = knots[i + degree] - knots[i];
            const double b = knots[i + degree + 1] - knots[i + 1];
            if (a > 0) value += (x - knots[i]) / a * bspline(knots, i, degree - 1, x);
            if (b > 0) value += (knots[i + degree + 1] - x) / b * bspline(knots, i + 1, degree - 1, x);
            return value;
        }

        int span(const std::vector<double> &breaks, double x)
        {
            if (x < breaks.front() - 1e-12 || x > breaks.back() + 1e-12)
                throw std::runtime_error("KL parameter point outside mesh");
            return std::clamp(int(std::upper_bound(breaks.begin(), breaks.end(), x) - breaks.begin()) - 1, 0, int(breaks.size()) - 2);
        }

        double polynomial_coefficient(const std::vector<double> &knots, int i, int degree, int power)
        {
            if (power == 0) return 1;
            double value = 0;
            if (power == 1)
            {
                for (int j = 1; j <= degree; ++j) value += knots[i + j];
                return value / degree;
            }
            for (int j = 1; j <= degree; ++j)
                for (int k = j + 1; k <= degree; ++k) value += knots[i + j] * knots[i + k];
            return 2 * value / (degree * (degree - 1));
        }

        void require(bool condition, const std::string &message)
        {
            if (!condition) log_and_throw_error("KirchhoffLoveShell: {}", message);
        }

        std::vector<double> unique_sorted(std::vector<double> values)
        {
            std::sort(values.begin(), values.end());
            values.erase(std::unique(values.begin(), values.end(), [](double a, double b) { return std::abs(a - b) < 1e-12; }), values.end());
            return values;
        }
    }

    void KirchhoffLoveShellVarForm::reset()
    {
        VarForm::reset();
        space_.reset(); shell_ = json(); diagnostics_ = json::object();
        u_breaks_.clear(); v_breaks_.clear(); u_knots_.clear(); v_knots_.clear();
        element_spans_.clear(); equalities_.clear(); fixed_.clear();
        stiffness_.resize(0, 0); reduction_.resize(0, 0); fold_constraints_.resize(0, 0);
        rhs_.resize(0); prescribed_.resize(0);
    }

    void KirchhoffLoveShellVarForm::init(const std::string &formulation, const Units &units, const json &input, const std::string &out)
    {
        VarForm::init(formulation, units, input, out);
        require(!args.contains("time") || args["time"].is_null(), "currently supports static linear shells only");
        require(!args["contact"]["enabled"].get<bool>(), "contact is not implemented");
        const json &material = args["materials"];
        require(material.is_object(), "exactly one homogeneous shell material is required");
        young_ = material.at("E").get<double>(); poisson_ = material.at("nu").get<double>();
        require(young_ > 0 && poisson_ > -1 && poisson_ < .5, "invalid elastic constants");
        const std::string file = resolve_input_path(material.at("shell_file").get<std::string>());
        std::ifstream stream(file); require(stream.good(), "cannot open shell_file " + file); stream >> shell_;
        const std::set<std::string> keys{"surface", "radius", "thickness", "dirichlet_edges", "point_constraints", "point_loads", "line_tractions", "prescribed_polynomial", "sample_resolution", "surface_tractions", "clamp_x_min", "rigid_folds"};
        for (auto it = shell_.begin(); it != shell_.end(); ++it) require(keys.count(it.key()) > 0, "unknown shell_file key: " + it.key());
        const std::string shape = shell_.at("surface").get<std::string>();
        require(shape == "sphere" || shape == "plane" || shape == "annulus" || shape == "cylinder" || shape == "le5_folded_strip", "unsupported surface");
        thickness_ = shell_.at("thickness").get<double>(); require(thickness_ > 0, "thickness must be positive");
        require(shell_.value("sample_resolution", 32) > 0, "sample_resolution must be positive");
        if (shape == "sphere" || shape == "cylinder") require(shell_.at("radius").get<double>() > 0, "radius must be positive");
        require(args["space"]["discr_order"].is_number_integer(), "uniform integer spline degree required");
        degree_ = args["space"]["discr_order"].get<int>();
        require(degree_ >= 2 && degree_ <= 5, "spline degree must be between 2 and 5");
        quadrature_order_ = args["space"]["advanced"]["quadrature_order"].get<int>();
        if (quadrature_order_ <= 0) quadrature_order_ = degree_ + 2;
        require(quadrature_order_ >= degree_ + 1 && quadrature_order_ <= 50, "quadrature_order denotes Gauss points per axis and must be degree+1 through 50");
        diagnostics_["formulation"] = name();
        diagnostics_["parameter_dimension"] = 2; diagnostics_["embedding_dimension"] = 3;
        diagnostics_["field_dimension"] = 3; diagnostics_["degree"] = degree_;
        diagnostics_["quadrature_order_semantics"] = "Gauss points per parameter axis (native LineQuadrature direct count)";
        diagnostics_["quadrature_points_per_axis"] = quadrature_order_;
        diagnostics_["quadrature_points_per_element"] = quadrature_order_ * quadrature_order_;
        diagnostics_["shell_definition"] = shell_;
        diagnostics_["solver_pipeline"] = "PolyFEM State -> VarFormFactory -> KirchhoffLoveShellVarForm -> FESpace/QuadQuadrature -> polysolve";
    }

    void KirchhoffLoveShellVarForm::load_mesh(const mesh::Mesh &mesh, const json &)
    {
        require(mesh.dimension() == 2 && !mesh.is_volume(), "input mesh must be a 2D parameter rectangle");
        std::vector<double> us, vs;
        for (int i = 0; i < mesh.n_vertices(); ++i) { const auto point = mesh.point(i); us.push_back(point(0)); vs.push_back(point(1)); }
        u_breaks_ = unique_sorted(us); v_breaks_ = unique_sorted(vs);
        require(u_breaks_.size() > 1 && v_breaks_.size() > 1, "nondegenerate parameter mesh required");
        require(mesh.n_vertices() == u_breaks_.size() * v_breaks_.size(), "only complete tensor grids are supported");
        require(mesh.n_elements() == (u_breaks_.size() - 1) * (v_breaks_.size() - 1), "one native quadrilateral per tensor knot span is required");
        std::set<std::array<int, 2>> occupied;
        element_spans_.clear();
        for (int e = 0; e < mesh.n_elements(); ++e)
        {
            require(mesh.n_face_vertices(e) == 4, "only quadrilateral parameter elements are supported");
            Eigen::Vector2d center = Eigen::Vector2d::Zero();
            for (int j = 0; j < 4; ++j) center += mesh.point(mesh.face_vertex(e, j)).head(2).transpose() / 4;
            std::array<int, 2> cell{span(u_breaks_, center(0)), span(v_breaks_, center(1))};
            require(occupied.insert(cell).second, "duplicate parameter element");
            std::set<std::array<int, 2>> corners;
            for (int j = 0; j < 4; ++j)
            {
                const auto p = mesh.point(mesh.face_vertex(e, j));
                const int a = std::abs(p(0) - u_breaks_[cell[0]]) < 1e-11 ? 0 : 1;
                const int b = std::abs(p(1) - v_breaks_[cell[1]]) < 1e-11 ? 0 : 1;
                require(std::abs(p(0) - u_breaks_[cell[0] + a]) < 1e-11 && std::abs(p(1) - v_breaks_[cell[1] + b]) < 1e-11, "skew/curved parameter elements need a separate H2-conforming formulation");
                corners.insert({a, b});
            }
            require(corners.size() == 4, "invalid parameter quadrilateral"); element_spans_.push_back(cell);
        }
        if (shell_["surface"] == "sphere")
            require(u_breaks_.front() > 0 && u_breaks_.back() < std::acos(-1.0), "sphere polar parameter must exclude coordinate poles");
        if (shell_["surface"] == "annulus")
            require(u_breaks_.front() > 0, "annulus radial parameter must be strictly positive");
    }

    ShellSurfacePoint KirchhoffLoveShellVarForm::surface(double u, double v) const
    {
        ShellSurfacePoint s;
        if (shell_["surface"] == "sphere")
        {
            const double r = shell_["radius"], su = std::sin(u), cu = std::cos(u), sv = std::sin(v), cv = std::cos(v);
            s.x = r * Eigen::Vector3d(su * cv, su * sv, cu);
            s.a1 = r * Eigen::Vector3d(cu * cv, cu * sv, -su);
            s.a2 = r * Eigen::Vector3d(-su * sv, su * cv, 0);
            s.a11 = -s.x; s.a12 = r * Eigen::Vector3d(-cu * sv, cu * cv, 0); s.a22 = r * Eigen::Vector3d(-su * cv, -su * sv, 0);
        }
        else if (shell_["surface"] == "cylinder")
        {
            // u is axial distance and v is angle from the crown.
            const double r = shell_["radius"], cv = std::cos(v), sv = std::sin(v);
            s.x = Eigen::Vector3d(u, r * sv, r * cv);
            s.a1 = Eigen::Vector3d::UnitX(); s.a2 = Eigen::Vector3d(0, r * cv, -r * sv);
            s.a11.setZero(); s.a12.setZero(); s.a22 = Eigen::Vector3d(0, -r * sv, -r * cv);
        }
        else if (shell_["surface"] == "le5_folded_strip")
        {
            // Arc-length v follows the three midsurface panels; folds at 1 and 3.
            if (v < 1) { s.x = Eigen::Vector3d(u, -1, v - 1); s.a2 = Eigen::Vector3d::UnitZ(); }
            else if (v < 3) { s.x = Eigen::Vector3d(u, v - 2, 0); s.a2 = Eigen::Vector3d::UnitY(); }
            else { s.x = Eigen::Vector3d(u, 1, v - 3); s.a2 = Eigen::Vector3d::UnitZ(); }
            s.a1 = Eigen::Vector3d::UnitX(); s.a11.setZero(); s.a12.setZero(); s.a22.setZero();
        }
        else if (shell_["surface"] == "annulus")
        {
            // Exact planar annulus: u is radius and v is angle in radians.
            // Covariant Hessians below account for this non-Cartesian map.
            const double cv = std::cos(v), sv = std::sin(v);
            s.x = Eigen::Vector3d(u * cv, u * sv, 0);
            s.a1 = Eigen::Vector3d(cv, sv, 0);
            s.a2 = Eigen::Vector3d(-u * sv, u * cv, 0);
            s.a11.setZero();
            s.a12 = Eigen::Vector3d(-sv, cv, 0);
            s.a22 = Eigen::Vector3d(-u * cv, -u * sv, 0);
        }
        else
        {
            s.x = Eigen::Vector3d(u, v, 0); s.a1 = Eigen::Vector3d::UnitX(); s.a2 = Eigen::Vector3d::UnitY();
            s.a11.setZero(); s.a12.setZero(); s.a22.setZero();
        }
        const Eigen::Vector3d cross = s.a1.cross(s.a2); s.area = cross.norm(); s.normal = cross / s.area;
        Eigen::Matrix2d metric; metric << s.a1.dot(s.a1), s.a1.dot(s.a2), s.a1.dot(s.a2), s.a2.dot(s.a2);
        require(metric.determinant() > 0, "degenerate surface map"); s.inverse_metric = metric.inverse();
        Eigen::Matrix<double, 2, 3> cov; cov << s.a1.dot(s.a11), s.a1.dot(s.a12), s.a1.dot(s.a22), s.a2.dot(s.a11), s.a2.dot(s.a12), s.a2.dot(s.a22);
        s.christoffel = s.inverse_metric * cov;
        return s;
    }

    Eigen::Matrix3d KirchhoffLoveShellVarForm::material_tensor(const ShellSurfacePoint &s) const
    {
        const double a = s.inverse_metric(0, 0), b = s.inverse_metric(1, 1), c = s.inverse_metric(0, 1), v = poisson_;
        Eigen::Matrix3d C;
        C << a * a, v * a * b + (1 - v) * c * c, a * c,
             v * a * b + (1 - v) * c * c, b * b, b * c,
             a * c, b * c, .5 * ((1 - v) * a * b + (1 + v) * c * c);
        return young_ / (1 - v * v) * C;
    }

    int KirchhoffLoveShellVarForm::v_basis_start(int ev) const
    {
        int start = ev;
        if (shell_["surface"] == "le5_folded_strip")
            for (double fold : {1.0, 3.0}) if (v_breaks_[ev] >= fold - 1e-12) start += degree_ - 1;
        return start;
    }

    ShellBasisJet KirchhoffLoveShellVarForm::jet(int eu, int ev, double u, double v) const
    {
        const int count = (degree_ + 1) * (degree_ + 1); ShellBasisJet j;
        j.value.resize(count); j.du.resize(count); j.dv.resize(count); j.duu.resize(count); j.duv.resize(count); j.dvv.resize(count);
        int k = 0;
        for (int a = eu; a <= eu + degree_; ++a)
        {
            const double A = bspline(u_knots_, a, degree_, u), Au = bspline(u_knots_, a, degree_, u, 1), Auu = bspline(u_knots_, a, degree_, u, 2);
            for (int b = v_basis_start(ev); b <= v_basis_start(ev) + degree_; ++b, ++k)
            {
                const double B = bspline(v_knots_, b, degree_, v), Bv = bspline(v_knots_, b, degree_, v, 1), Bvv = bspline(v_knots_, b, degree_, v, 2);
                j.value(k) = A * B; j.du(k) = Au * B; j.dv(k) = A * Bv; j.duu(k) = Auu * B; j.duv(k) = Au * Bv; j.dvv(k) = A * Bvv;
            }
        }
        return j;
    }

    void KirchhoffLoveShellVarForm::strain_matrices(const ShellSurfacePoint &s, const ShellBasisJet &j, Eigen::MatrixXd &Bm, Eigen::MatrixXd &Bb) const
    {
        Bm.resize(3, 3 * j.value.size()); Bb.resize(3, 3 * j.value.size());
        for (int i = 0; i < j.value.size(); ++i)
        {
            Bm.block<1, 3>(0, 3 * i) = j.du(i) * s.a1.transpose();
            Bm.block<1, 3>(1, 3 * i) = j.dv(i) * s.a2.transpose();
            Bm.block<1, 3>(2, 3 * i) = j.dv(i) * s.a1.transpose() + j.du(i) * s.a2.transpose();
            Bb.block<1, 3>(0, 3 * i) = (j.duu(i) - s.christoffel(0, 0) * j.du(i) - s.christoffel(1, 0) * j.dv(i)) * s.normal.transpose();
            Bb.block<1, 3>(1, 3 * i) = (j.dvv(i) - s.christoffel(0, 2) * j.du(i) - s.christoffel(1, 2) * j.dv(i)) * s.normal.transpose();
            Bb.block<1, 3>(2, 3 * i) = 2 * (j.duv(i) - s.christoffel(0, 1) * j.du(i) - s.christoffel(1, 1) * j.dv(i)) * s.normal.transpose();
        }
    }

    void KirchhoffLoveShellVarForm::build_basis(mesh::Mesh &mesh, bool, const json &)
    {
        const auto start = std::chrono::steady_clock::now();
        u_knots_.assign(degree_, u_breaks_.front()); u_knots_.insert(u_knots_.end(), u_breaks_.begin(), u_breaks_.end()); u_knots_.insert(u_knots_.end(), degree_, u_breaks_.back());
        v_knots_.assign(degree_, v_breaks_.front()); v_knots_.insert(v_knots_.end(), v_breaks_.begin(), v_breaks_.end()); v_knots_.insert(v_knots_.end(), degree_, v_breaks_.back());
        if (shell_["surface"] == "le5_folded_strip")
        {
            require(std::abs(v_breaks_.front()) < 1e-12 && std::abs(v_breaks_.back() - 4) < 1e-12, "LE5 profile domain must be [0,4]");
            for (double fold : {1.0, 3.0})
            {
                require(std::find_if(v_breaks_.begin(), v_breaks_.end(), [fold](double v) { return std::abs(v - fold) < 1e-12; }) != v_breaks_.end(), "fold must coincide with a mesh line");
                auto where = std::upper_bound(v_knots_.begin(), v_knots_.end(), fold);
                v_knots_.insert(where, degree_ - 1, fold);
            }
        }
        nu_ = int(u_knots_.size()) - degree_ - 1; nv_ = int(v_knots_.size()) - degree_ - 1;
        space_.value_dim = 3; space_.n_bases = nu_ * nv_;
        space_.bases = std::make_shared<std::vector<basis::ElementBases>>(mesh.n_elements());
        space_.disc_orders = Eigen::VectorXi::Constant(mesh.n_elements(), degree_);
        for (int e = 0; e < mesh.n_elements(); ++e)
        {
            auto &element = (*space_.bases)[e]; const auto cell = element_spans_[e];
            const double u0 = u_breaks_[cell[0]], v0 = v_breaks_[cell[1]], hu = u_breaks_[cell[0] + 1] - u0, hv = v_breaks_[cell[1] + 1] - v0;
            element.bases.resize((degree_ + 1) * (degree_ + 1)); int k = 0;
            for (int a = cell[0]; a <= cell[0] + degree_; ++a)
                for (int b = v_basis_start(cell[1]); b <= v_basis_start(cell[1]) + degree_; ++b, ++k)
                {
                    RowVectorNd node(3); node = surface(polynomial_coefficient(u_knots_, a, degree_, 1), polynomial_coefficient(v_knots_, b, degree_, 1)).x.transpose();
                    auto &basis = element.bases[k]; basis.init(degree_, a * nv_ + b, k, node);
                    basis.set_basis([this, a, b, u0, v0, hu, hv](const Eigen::MatrixXd &p, Eigen::MatrixXd &out) {
                        out.resize(p.rows(), 1); for (int q = 0; q < p.rows(); ++q) out(q, 0) = bspline(u_knots_, a, degree_, u0 + hu * p(q, 0)) * bspline(v_knots_, b, degree_, v0 + hv * p(q, 1));
                    });
                    basis.set_grad([this, a, b, u0, v0, hu, hv](const Eigen::MatrixXd &p, Eigen::MatrixXd &out) {
                        out.resize(p.rows(), 2); for (int q = 0; q < p.rows(); ++q) {
                            const double u = u0 + hu * p(q, 0), v = v0 + hv * p(q, 1);
                            out(q, 0) = hu * bspline(u_knots_, a, degree_, u, 1) * bspline(v_knots_, b, degree_, v);
                            out(q, 1) = hv * bspline(u_knots_, a, degree_, u) * bspline(v_knots_, b, degree_, v, 1);
                        }
                    });
                }
            element.set_quadrature([this](quadrature::Quadrature &q) { quadrature::QuadQuadrature().get_quadrature(quadrature_order_, q); });
        }
        prescribed_ = Eigen::VectorXd::Zero(space_.ndof());
        if (shell_.contains("prescribed_polynomial")) prescribed_ = polynomial_coefficients();
        build_constraints();
        timings.building_basis_time = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        diagnostics_["basis_functions"] = space_.n_bases; diagnostics_["native_parameter_elements"] = mesh.n_elements();
        diagnostics_["operator_checks"] = operator_checks();
        logger().info("KL basis: {} scalar functions, {} displacement components, {} free DOFs", space_.n_bases, space_.value_dim, reduction_.cols());
    }

    Eigen::VectorXd KirchhoffLoveShellVarForm::polynomial_coefficients() const
    {
        require(shell_["surface"] == "plane", "polynomial patch verification requires a planar surface");
        const json &poly = shell_["prescribed_polynomial"]; require(poly.size() == 3, "polynomial needs three component rows");
        for (int c = 0; c < 3; ++c) require(poly[c].size() == 6, "polynomial rows use [1,u,v,u^2,uv,v^2]");
        for (int c = 0; c < 2; ++c) for (int j = 3; j < 6; ++j)
            require(poly[c][j].get<double>() == 0, "zero-body-force patch supports affine membrane displacements and quadratic transverse displacement only");
        require(shell_.value("point_loads", json::array()).empty(), "analytic polynomial patch requires zero applied point loads");
        require(shell_.value("line_tractions", json::array()).empty(), "analytic polynomial patch requires zero applied line tractions");
        Eigen::VectorXd out(space_.ndof());
        for (int a = 0; a < nu_; ++a) for (int b = 0; b < nv_; ++b)
        {
            const double u = polynomial_coefficient(u_knots_, a, degree_, 1), v = polynomial_coefficient(v_knots_, b, degree_, 1);
            const std::array<double, 6> values{1, u, v, polynomial_coefficient(u_knots_, a, degree_, 2), u * v, polynomial_coefficient(v_knots_, b, degree_, 2)};
            for (int c = 0; c < 3; ++c) { require(poly[c].size() == 6, "polynomial rows use [1,u,v,u^2,uv,v^2]"); double value = 0; for (int j = 0; j < 6; ++j) value += poly[c][j].get<double>() * values[j]; out(3 * (a * nv_ + b) + c) = value; }
        }
        return out;
    }

    void KirchhoffLoveShellVarForm::build_constraints()
    {
        std::vector<int> parent(space_.ndof()); std::iota(parent.begin(), parent.end(), 0);
        auto root = [&parent](int i) { while (parent[i] != i) { parent[i] = parent[parent[i]]; i = parent[i]; } return i; };
        fixed_.clear(); equalities_.clear();
        for (const auto &edge : shell_.value("dirichlet_edges", json::array()))
        {
            const int axis = edge.at("axis"); const std::string side = edge.at("side"); require(axis == 0 || axis == 1, "edge axis must be 0 or 1"); require(side == "min" || side == "max", "edge side must be min/max");
            const int n = axis == 0 ? nu_ : nv_, across = axis == 0 ? nv_ : nu_, boundary = side == "min" ? 0 : n - 1, adjacent = side == "min" ? 1 : n - 2;
            for (int i = 0; i < across; ++i)
            {
                const int a = axis == 0 ? boundary * nv_ + i : i * nv_ + boundary;
                const int b = axis == 0 ? adjacent * nv_ + i : i * nv_ + adjacent;
                for (const int c : edge.value("components", std::vector<int>{})) { require(c >= 0 && c < 3, "invalid displacement component"); fixed_.push_back(3 * a + c); }
                for (const int c : edge.value("slope_components", std::vector<int>{})) { require(c >= 0 && c < 3, "invalid slope component"); equalities_.push_back({3 * a + c, 3 * b + c}); parent[root(3 * b + c)] = root(3 * a + c); }
            }
        }
        for (const auto &point : shell_.value("point_constraints", json::array()))
        {
            const std::vector<double> uv = point.at("parameter"); require(uv.size() == 2, "point parameter needs two values");
            int a = -1, b = -1;
            if (std::abs(uv[0] - u_breaks_.front()) < 1e-10) a = 0; if (std::abs(uv[0] - u_breaks_.back()) < 1e-10) a = nu_ - 1;
            if (std::abs(uv[1] - v_breaks_.front()) < 1e-10) b = 0; if (std::abs(uv[1] - v_breaks_.back()) < 1e-10) b = nv_ - 1;
            require(a >= 0 && b >= 0, "point constraints currently support parameter corners only");
            for (const int c : point.at("components")) { require(c >= 0 && c < 3, "invalid point constraint component"); fixed_.push_back(3 * (a * nv_ + b) + c); }
        }
        if (shell_.contains("prescribed_polynomial"))
        {
            require(equalities_.empty() && fixed_.empty(), "polynomial patch supplies its own complete boundary values/slopes");
            for (int a = 0; a < nu_; ++a) for (int b = 0; b < nv_; ++b)
                for (int c = 0; c < 3; ++c)
                    if (a == 0 || b == 0 || a == nu_ - 1 || b == nv_ - 1 || (c == 2 && (a == 1 || b == 1 || a == nu_ - 2 || b == nv_ - 2))) fixed_.push_back(3 * (a * nv_ + b) + c);
        }
        if (shell_["surface"] == "le5_folded_strip" && shell_.value("clamp_x_min", true))
        {
            for (int b = 0; b < nv_; ++b)
            {
                for (int c = 0; c < 3; ++c) fixed_.push_back(3 * b + c);
                // Each panel's normal slope is fixed. At a crease both normals apply.
                const double lo = v_knots_[b], hi = v_knots_[b + degree_ + 1];
                std::set<int> components;
                if (lo < 1 - 1e-12 || hi > 3 + 1e-12) components.insert(1);
                if (hi > 1 + 1e-12 && lo < 3 - 1e-12) components.insert(2);
                for (int c : components) { const int a = 3 * b + c, next = 3 * (nv_ + b) + c; equalities_.push_back({a,next}); parent[root(next)] = root(a); }
            }
        }
        std::set<int> zeros; for (const int i : fixed_) zeros.insert(root(i));
        std::map<int, int> column; std::vector<Eigen::Triplet<double>> triplets;
        for (int i = 0; i < space_.ndof(); ++i) { const int r = root(i); if (!zeros.count(r)) { if (!column.count(r)) column[r] = int(column.size()); triplets.emplace_back(i, column[r], 1); } }
        reduction_.resize(space_.ndof(), column.size()); reduction_.setFromTriplets(triplets.begin(), triplets.end());
        if (shell_["surface"] == "le5_folded_strip" && shell_.value("rigid_folds", true)) build_fold_constraints();
        // Only prescribed boundary coefficients belong to the affine offset.
        if (shell_.contains("prescribed_polynomial")) { Eigen::VectorXd p = prescribed_; prescribed_.setZero(); for (const int i : fixed_) prescribed_(i) = p(i); }
    }

    void KirchhoffLoveShellVarForm::build_fold_constraints()
    {
        // Rotation about the joint line is n dot du/dv on each panel.
        // Enforce its equality exactly after displacement and clamp elimination.
        std::vector<Eigen::Triplet<double>> terms; int row = 0;
        for (double fold : {1.0, 3.0})
        {
            const int ev = span(v_breaks_, fold), b = v_basis_start(ev);
            const double hL = fold - v_breaks_[ev - 1], hR = v_breaks_[ev + 1] - fold;
            const auto nL = surface(0, fold - .5 * hL).normal, nR = surface(0, fold + .5 * hR).normal;
            for (int a = 0; a < nu_; ++a, ++row) for (int c = 0; c < 3; ++c)
            {
                terms.emplace_back(row, 3 * (a * nv_ + b - 1) + c, -degree_ * nL(c) / hL);
                terms.emplace_back(row, 3 * (a * nv_ + b) + c, degree_ * (nL(c) / hL + nR(c) / hR));
                terms.emplace_back(row, 3 * (a * nv_ + b + 1) + c, -degree_ * nR(c) / hR);
            }
        }
        fold_constraints_.resize(row, space_.ndof()); fold_constraints_.setFromTriplets(terms.begin(), terms.end());
        Eigen::SparseMatrix<double, Eigen::RowMajor> A = fold_constraints_ * reduction_;
        std::map<int, std::map<int,double>> pivot_rows; std::vector<int> order;
        for (int r = 0; r < A.rows(); ++r)
        {
            std::map<int,double> values;
            for (decltype(A)::InnerIterator it(A,r); it; ++it) if (std::abs(it.value()) > 1e-14) values[it.col()] += it.value();
            for (int pivot : order)
            {
                const double factor = values[pivot]; values.erase(pivot);
                for (const auto &kv : pivot_rows[pivot]) values[kv.first] -= factor * kv.second;
            }
            int pivot = -1; double maximum = 1e-11;
            for (const auto &kv : values) if (std::abs(kv.second) > maximum) { maximum = std::abs(kv.second); pivot = kv.first; }
            if (pivot < 0) continue;
            const double divisor = values[pivot]; values.erase(pivot);
            std::map<int,double> normalized; for (const auto &kv : values) if (std::abs(kv.second / divisor) > 1e-14) normalized[kv.first] = kv.second / divisor;
            pivot_rows[pivot] = normalized; order.push_back(pivot);
        }
        std::map<int,int> columns; for (int i = 0; i < reduction_.cols(); ++i) if (!pivot_rows.count(i)) columns[i] = int(columns.size());
        std::map<int,std::map<int,double>> expressions;
        for (const auto &kv : columns) expressions[kv.first][kv.second] = 1;
        for (auto it = order.rbegin(); it != order.rend(); ++it)
            for (const auto &kv : pivot_rows[*it]) for (const auto &term : expressions.at(kv.first)) expressions[*it][term.first] -= kv.second * term.second;
        terms.clear(); for (const auto &kv : expressions) for (const auto &term : kv.second) if (std::abs(term.second) > 1e-14) terms.emplace_back(kv.first, term.first, term.second);
        StiffnessMatrix R(reduction_.cols(), columns.size()); R.setFromTriplets(terms.begin(), terms.end());
        reduction_ = (reduction_ * R).eval();
        diagnostics_["fold_rotation_constraint_rows"] = row;
        diagnostics_["independent_fold_rotation_constraints"] = order.size();
    }

    void KirchhoffLoveShellVarForm::assemble_rhs(const mesh::Mesh &)
    {
        logger().info("KL assembling loads");
        rhs_ = Eigen::VectorXd::Zero(space_.ndof());
        for (const auto &load : shell_.value("point_loads", json::array()))
        {
            const std::vector<double> uv = load.at("parameter"), f = load.at("value"); require(uv.size() == 2 && f.size() == 3, "point load needs parameter[2] and value[3]");
            const int eu = span(u_breaks_, uv[0]), ev = span(v_breaks_, uv[1]); const auto j = jet(eu, ev, uv[0], uv[1]); int k = 0;
            for (int a = eu; a <= eu + degree_; ++a) for (int b = v_basis_start(ev); b <= v_basis_start(ev) + degree_; ++b, ++k) for (int c = 0; c < 3; ++c) rhs_(3 * (a * nv_ + b) + c) += j.value(k) * f[c];
        }
        Eigen::Vector3d sum = Eigen::Vector3d::Zero(); for (int i = 0; i < space_.n_bases; ++i) sum += rhs_.segment<3>(3 * i);
        diagnostics_["applied_point_force_sum"] = {sum(0), sum(1), sum(2)};
        const Eigen::Vector3d point_sum = sum;
        for (const auto &load : shell_.value("line_tractions", json::array()))
        {
            const int axis = load.at("axis"); const std::string side = load.at("side"); const std::vector<double> value = load.at("value");
            require((axis == 0 || axis == 1) && (side == "min" || side == "max") && value.size() == 3, "line traction requires axis 0/1, side min/max, value[3] force per physical edge length");
            const auto &fixed_breaks = axis == 0 ? u_breaks_ : v_breaks_, &varying_breaks = axis == 0 ? v_breaks_ : u_breaks_;
            const double fixed_parameter = side == "min" ? fixed_breaks.front() : fixed_breaks.back();
            quadrature::Quadrature q; quadrature::LineQuadrature().get_quadrature(quadrature_order_, q);
            const std::vector<double> interval = load.value("interval", std::vector<double>{varying_breaks.front(),varying_breaks.back()});
            require(interval.size() == 2 && interval[0] < interval[1], "invalid line traction interval");
            for (int e = 0; e + 1 < varying_breaks.size(); ++e) for (int k = 0; k < q.weights.size(); ++k)
            {
                const double left = std::max(varying_breaks[e], interval[0]), right = std::min(varying_breaks[e + 1], interval[1]);
                if (right <= left) continue;
                const double h = right - left, varying_parameter = left + h * q.points(k, 0);
                const double u = axis == 0 ? fixed_parameter : varying_parameter, v = axis == 0 ? varying_parameter : fixed_parameter;
                const int eu = span(u_breaks_, u), ev = span(v_breaks_, v); const auto j = jet(eu, ev, u, v); const auto s = surface(u, v);
                const double weight = q.weights(k) * h * (axis == 0 ? s.a2.norm() : s.a1.norm()); int local = 0;
                for (int a = eu; a <= eu + degree_; ++a) for (int b = v_basis_start(ev); b <= v_basis_start(ev) + degree_; ++b, ++local) for (int c = 0; c < 3; ++c)
                    rhs_(3 * (a * nv_ + b) + c) += weight * j.value(local) * value[c];
            }
        }
        sum.setZero(); for (int i = 0; i < space_.n_bases; ++i) sum += rhs_.segment<3>(3 * i);
        diagnostics_["applied_force_sum"] = {sum(0), sum(1), sum(2)};
        diagnostics_["applied_line_traction_force_sum"] = {sum(0) - point_sum(0), sum(1) - point_sum(1), sum(2) - point_sum(2)};
        const Eigen::Vector3d edge_sum = sum;
        for (const auto &load : shell_.value("surface_tractions", json::array()))
        {
            const std::vector<double> value = load.at("value"); require(value.size() == 3, "surface traction needs Cartesian force/area value[3]");
            quadrature::Quadrature q; quadrature::QuadQuadrature().get_quadrature(quadrature_order_, q);
            for (const auto &cell : element_spans_) for (int k = 0; k < q.weights.size(); ++k)
            {
                const double u0 = u_breaks_[cell[0]], v0 = v_breaks_[cell[1]], hu = u_breaks_[cell[0]+1]-u0, hv = v_breaks_[cell[1]+1]-v0;
                const double u = u0+hu*q.points(k,0), v = v0+hv*q.points(k,1); const auto j = jet(cell[0],cell[1],u,v);
                const double weight = q.weights(k)*hu*hv*surface(u,v).area; int local = 0;
                for (int a = cell[0]; a <= cell[0]+degree_; ++a) for (int b = v_basis_start(cell[1]); b <= v_basis_start(cell[1])+degree_; ++b, ++local)
                    for (int c=0;c<3;++c) rhs_(3*(a*nv_+b)+c) += weight*j.value(local)*value[c];
            }
        }
        sum.setZero(); for (int i=0;i<space_.n_bases;++i) sum += rhs_.segment<3>(3*i);
        diagnostics_["applied_force_sum"] = {sum(0),sum(1),sum(2)};
        diagnostics_["applied_surface_traction_force_sum"] = {sum(0)-edge_sum(0),sum(1)-edge_sum(1),sum(2)-edge_sum(2)};
        logger().info("KL loads assembled");
    }

    void KirchhoffLoveShellVarForm::assemble_mass_mat(const mesh::Mesh &, const json &)
    {
        // This module deliberately rejects transient/modal use until shell inertia is implemented.
    }

    void KirchhoffLoveShellVarForm::assemble_stiffness()
    {
        logger().info("KL assembling stiffness");
        const auto start = std::chrono::steady_clock::now();
        const int nb = (degree_ + 1) * (degree_ + 1), nd = 3 * nb;
        std::vector<Eigen::Triplet<double>> triplets; triplets.reserve(element_spans_.size() * nd * nd);
        double partition_error = 0, derivative_partition_error = 0, hessian_partition_error = 0, basis_callback_error = 0;
        for (int e = 0; e < element_spans_.size(); ++e)
        {
            const auto cell = element_spans_[e]; const double u0 = u_breaks_[cell[0]], v0 = v_breaks_[cell[1]], hu = u_breaks_[cell[0] + 1] - u0, hv = v_breaks_[cell[1] + 1] - v0;
            const auto &element = (*space_.bases)[e]; quadrature::Quadrature q; element.compute_quadrature(q);
            if (e == 0) logger().info("KL first element: {} quadrature points", q.weights.size());
            require(q.weights.size() == quadrature_order_ * quadrature_order_, "native quadrature count differs from declared per-axis count");
            std::vector<assembler::AssemblyValues> values; element.evaluate_bases(q.points, values); element.evaluate_grads(q.points, values);
            if (e == 0) logger().info("KL first element native basis callbacks evaluated");
            Eigen::MatrixXd local = Eigen::MatrixXd::Zero(nd, nd), Bm, Bb;
            for (int k = 0; k < q.weights.size(); ++k)
            {
                const double u = u0 + hu * q.points(k, 0), v = v0 + hv * q.points(k, 1); auto j = jet(cell[0], cell[1], u, v); const auto s = surface(u, v);
                partition_error = std::max(partition_error, std::abs(j.value.sum() - 1)); derivative_partition_error = std::max({derivative_partition_error, std::abs(j.du.sum()), std::abs(j.dv.sum())});
                hessian_partition_error = std::max({hessian_partition_error, std::abs(j.duu.sum()), std::abs(j.duv.sum()), std::abs(j.dvv.sum())});
                for (int i = 0; i < nb; ++i)
                {
                    basis_callback_error = std::max({basis_callback_error, std::abs(j.value(i) - values[i].val(k)), std::abs(j.du(i) - values[i].grad(k, 0) / hu), std::abs(j.dv(i) - values[i].grad(k, 1) / hv)});
                    j.value(i) = values[i].val(k); j.du(i) = values[i].grad(k, 0) / hu; j.dv(i) = values[i].grad(k, 1) / hv;
                }
                strain_matrices(s, j, Bm, Bb); const Eigen::Matrix3d C = material_tensor(s);
                local.noalias() += q.weights(k) * hu * hv * s.area * (thickness_ * Bm.transpose() * C * Bm + std::pow(thickness_, 3) / 12 * Bb.transpose() * C * Bb);
            }
            for (int i = 0; i < nd; ++i) for (int j = 0; j < nd; ++j)
                triplets.emplace_back(3 * element.bases[i / 3].global()[0].index + i % 3, 3 * element.bases[j / 3].global()[0].index + j % 3, local(i, j));
        }
        stiffness_.resize(space_.ndof(), space_.ndof()); stiffness_.setFromTriplets(triplets.begin(), triplets.end()); stiffness_.makeCompressed();
        diagnostics_["basis_checks"] = {{"partition_error", partition_error}, {"derivative_partition_error", derivative_partition_error}, {"hessian_partition_error", hessian_partition_error}, {"native_basis_callback_error", basis_callback_error}};
        timings.assembling_stiffness_mat_time = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        const std::string path = args["output"]["data"]["full_mat"]; if (!path.empty()) Eigen::saveMarket(stiffness_, resolve_output_path(path));
    }

    void KirchhoffLoveShellVarForm::solve_problem(Eigen::MatrixXd &solution, const InitialConditionOverride *initial, const ForwardStepCallback &)
    {
        require(initial == nullptr, "initial-condition overrides are unavailable for static shells"); assemble_stiffness();
        const auto start = std::chrono::steady_clock::now();
        StiffnessMatrix reduced = reduction_.transpose() * stiffness_ * reduction_;
        Eigen::VectorXd load = reduction_.transpose() * (rhs_ - stiffness_ * prescribed_);
        // polysolve accepts an Eigen::Ref output and cannot resize an empty vector.
        Eigen::VectorXd x = Eigen::VectorXd::Zero(load.size());
        auto linear = polysolve::linear::Solver::create(args["solver"]["linear"], logger());
        linear->analyze_pattern(reduced, reduced.rows()); linear->factorize(reduced); linear->solve(load, x);
        require(x.allFinite(), "nonfinite shell solution"); solution = reduction_ * x + prescribed_;
        const Eigen::VectorXd internal = stiffness_ * solution.col(0), residual = reduction_.transpose() * (internal - rhs_);
        diagnostics_["free_residual_linf"] = residual.lpNorm<Eigen::Infinity>();
        diagnostics_["free_dofs"] = reduced.rows(); diagnostics_["total_dofs"] = space_.ndof();
        diagnostics_["strain_energy"] = .5 * solution.col(0).dot(internal); diagnostics_["load_half_work"] = .5 * solution.col(0).dot(rhs_);
        double constraint_error = 0; for (const int i : fixed_) constraint_error = std::max(constraint_error, std::abs(solution(i) - prescribed_(i)));
        for (const auto &pair : equalities_) constraint_error = std::max(constraint_error, std::abs(solution(pair[0]) - solution(pair[1])));
        diagnostics_["coefficient_constraint_linf"] = constraint_error;
        if (fold_constraints_.rows() > 0) diagnostics_["fold_rotation_jump_linf"] = (fold_constraints_ * solution.col(0)).lpNorm<Eigen::Infinity>();
        diagnostics_["point_load_displacements"] = json::array();
        double point_work = 0;
        for (const auto &load : shell_.value("point_loads", json::array()))
        {
            const std::vector<double> uv = load["parameter"], force = load["value"]; const auto u = displacement(uv[0], uv[1], solution);
            diagnostics_["point_load_displacements"].push_back({{"parameter", uv}, {"displacement", {u(0), u(1), u(2)}}, {"force_dot_displacement", force[0] * u(0) + force[1] * u(1) + force[2] * u(2)}});
            point_work += .5 * (force[0] * u(0) + force[1] * u(1) + force[2] * u(2));
        }
        diagnostics_["point_load_half_work"] = point_work;
        linear->get_info(stats.solver_info); diagnostics_["linear_solver_info"] = stats.solver_info;
        timings.solving_time = std::chrono::duration<double>(std::chrono::steady_clock::now() - start).count();
        stats.num_dofs = space_.ndof(); stats.nn_zero = stiffness_.nonZeros();
        logger().info("KL solve complete: free residual {}, constraint residual {}", diagnostics_["free_residual_linf"].get<double>(), constraint_error);
    }

    Eigen::Vector3d KirchhoffLoveShellVarForm::displacement(double u, double v, const Eigen::MatrixXd &solution) const
    {
        const int eu = span(u_breaks_, u), ev = span(v_breaks_, v); const auto j = jet(eu, ev, u, v); Eigen::Vector3d result = Eigen::Vector3d::Zero(); int k = 0;
        for (int a = eu; a <= eu + degree_; ++a) for (int b = v_basis_start(ev); b <= v_basis_start(ev) + degree_; ++b, ++k) result += j.value(k) * solution.block<3, 1>(3 * (a * nv_ + b), 0);
        return result;
    }

    json KirchhoffLoveShellVarForm::operator_checks() const
    {
        const auto s = surface((u_breaks_.front() + u_breaks_.back()) / 2, (v_breaks_.front() + v_breaks_.back()) / 2);
        const Eigen::Vector3d omega(.17, -.23, .31);
        auto strain = [&s](const Eigen::Vector3d &du, const Eigen::Vector3d &dv, const Eigen::Vector3d &duu, const Eigen::Vector3d &duv, const Eigen::Vector3d &dvv) {
            Eigen::Matrix<double, 6, 1> value;
            value << s.a1.dot(du), s.a2.dot(dv), s.a1.dot(dv) + s.a2.dot(du),
                s.normal.dot(duu - s.christoffel(0, 0) * du - s.christoffel(1, 0) * dv),
                s.normal.dot(dvv - s.christoffel(0, 2) * du - s.christoffel(1, 2) * dv),
                2 * s.normal.dot(duv - s.christoffel(0, 1) * du - s.christoffel(1, 1) * dv);
            return value;
        };
        const double rotation = strain(omega.cross(s.a1), omega.cross(s.a2), omega.cross(s.a11), omega.cross(s.a12), omega.cross(s.a22)).lpNorm<Eigen::Infinity>();
        const Eigen::Vector3d du(.21, -.34, .17), dv(-.14, .23, .45), duu(.33, -.22, .11), duv(.42, .13, -.23), dvv(-.12, .35, .27);
        auto forms = [&s, &du, &dv, &duu, &duv, &dvv](double h) {
            const Eigen::Vector3d a = s.a1 + h * du, b = s.a2 + h * dv, n = a.cross(b).normalized(); Eigen::Matrix<double, 6, 1> value;
            value << .5 * a.dot(a), .5 * b.dot(b), a.dot(b), n.dot(s.a11 + h * duu), n.dot(s.a22 + h * dvv), 2 * n.dot(s.a12 + h * duv); return value;
        };
        const double h = 1e-5, finite_difference = ((forms(h) - forms(-h)) / (2 * h) - strain(du, dv, duu, duv, dvv)).lpNorm<Eigen::Infinity>();
        require(rotation < 1e-10 && finite_difference < 1e-7, "geometric strain operator self-check failed");
        return {{"analytic_rigid_rotation_strain_linf", rotation}, {"fundamental_forms_central_difference_linf", finite_difference}};
    }

    io::OutStatsData KirchhoffLoveShellVarForm::compute_errors(const Eigen::MatrixXd &solution)
    {
        if (shell_.contains("prescribed_polynomial"))
        {
            const Eigen::VectorXd exact = polynomial_coefficients(); diagnostics_["polynomial_coefficient_error_linf"] = (solution.col(0) - exact).lpNorm<Eigen::Infinity>();
            double sampled = 0;
            for (int i = 0; i <= 12; ++i) for (int j = 0; j <= 12; ++j)
            {
                const double u = u_breaks_.front() + i / 12.0 * (u_breaks_.back() - u_breaks_.front()), v = v_breaks_.front() + j / 12.0 * (v_breaks_.back() - v_breaks_.front());
                const auto value = displacement(u, v, solution); const auto &p = shell_["prescribed_polynomial"];
                for (int c = 0; c < 3; ++c) { const double expected = p[c][0].get<double>() + p[c][1].get<double>() * u + p[c][2].get<double>() * v + p[c][3].get<double>() * u * u + p[c][4].get<double>() * u * v + p[c][5].get<double>() * v * v; sampled = std::max(sampled, std::abs(value(c) - expected)); }
            }
            diagnostics_["polynomial_sample_error_linf"] = sampled;
        }
        else diagnostics_["analytic_error_norms"] = nullptr;
        return stats;
    }

    void KirchhoffLoveShellVarForm::save_json(const Eigen::MatrixXd &, std::ostream &out) const
    {
        out << std::setw(2) << diagnostics_ << std::endl;
    }

    io::OutputSpace KirchhoffLoveShellVarForm::output_space() const
    {
        io::OutputSpace space; space.mesh = mesh_.get(); return space;
    }

    std::vector<io::OutputField> KirchhoffLoveShellVarForm::output_fields(const io::OutputSample &sample, const Eigen::MatrixXd &solution, const io::OutputFieldOptions &) const
    {
        io::OutputField field; field.name = "displacement"; field.values.resize(sample.points.rows(), 3);
        for (int i = 0; i < sample.points.rows(); ++i) field.values.row(i) = displacement(sample.points(i, 0), sample.points(i, 1), solution).transpose();
        return {field};
    }

    void KirchhoffLoveShellVarForm::export_data(const Eigen::MatrixXd &solution) const
    {
        Eigen::saveMarket(reduction_, resolve_output_path("shell_reduction.mtx"));
        if (fold_constraints_.rows() > 0) Eigen::saveMarket(fold_constraints_, resolve_output_path("shell_fold_constraints.mtx"));
        io::write_matrix(resolve_output_path("shell_rhs.txt"), rhs_);
        io::write_matrix(resolve_output_path("shell_prescribed.txt"), prescribed_);
        std::ofstream constraints(resolve_output_path("shell_constraints.json"));
        constraints << std::setw(2) << json{{"fixed_dofs", fixed_}, {"equality_pairs", equalities_}, {"relation", "full coefficients = prescribed + reduction * free coefficients"}} << std::endl;
        std::string path = args["output"]["data"]["solution"]; if (!path.empty()) io::write_matrix(resolve_output_path(path), solution);
        Eigen::MatrixXd points(space_.n_bases, 3); for (int a = 0; a < nu_; ++a) for (int b = 0; b < nv_; ++b) points.row(a * nv_ + b) = surface(polynomial_coefficient(u_knots_, a, degree_, 1), polynomial_coefficient(v_knots_, b, degree_, 1)).x.transpose();
        path = args["output"]["data"]["nodes"]; if (!path.empty()) io::write_matrix(resolve_output_path(path), points);
        std::ofstream samples(resolve_output_path("shell_samples.csv")); samples << std::setprecision(17) << "u_parameter,v_parameter,x,y,z,ux,uy,uz\n";
        const int n = shell_.value("sample_resolution", 32);
        for (int a = 0; a <= n; ++a) for (int b = 0; b <= n; ++b)
        {
            const double u = a == n ? u_breaks_.back() : u_breaks_.front() + (u_breaks_.back() - u_breaks_.front()) * a / n;
            const double v = b == n ? v_breaks_.back() : v_breaks_.front() + (v_breaks_.back() - v_breaks_.front()) * b / n;
            const auto p = surface(u, v).x, d = displacement(u, v, solution);
            samples << u << ',' << v << ',' << p(0) << ',' << p(1) << ',' << p(2) << ',' << d(0) << ',' << d(1) << ',' << d(2) << '\n';
        }
        std::ofstream note(resolve_output_path("shell_coefficients_metadata.json")); note << std::setw(2) << json{{"ordering", "u basis major, v basis minor, Cartesian component xyz interleaved"}, {"solution_type", "B-spline control coefficients, not nodal displacement values"}, {"nodes_type", "physical surface at Greville parameters, not interpolatory DOF positions"}, {"u_knots", u_knots_}, {"v_knots", v_knots_}} << std::endl;
    }
}
