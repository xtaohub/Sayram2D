#include "solver2d/solver.h"

#include "array2d.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <limits>
#include <stdexcept>
#include <string>

namespace sayram::solver2d {
namespace {

constexpr double kEps = std::numeric_limits<double>::epsilon();

double dot(Vec2 a, Vec2 b) noexcept { return a.q1 * b.q1 + a.q2 * b.q2; }

}  // namespace

Solver::Solver(const Mesh2D& mesh)
    : mesh_(mesh),
      matrix_(static_cast<int>(mesh.n_cells()),
              static_cast<int>(mesh.n_cells())),
      rhs_(static_cast<int>(mesh.n_cells())),
      solution_(static_cast<int>(mesh.n_cells())),
      vertex_f_((mesh.n1() + 1) * (mesh.n2() + 1)),
      lambda_(mesh.n_cells()),
      picard_current_(mesh.n1(), mesh.n2()),
      picard_candidate_(mesh.n1(), mesh.n2()) {
  rhs_.setZero();
  solution_.setZero();
  triplets_.reserve(5 * mesh.n_cells());
  build_pattern();
}

void Solver::build_pattern() {
  triplets_.clear();
  triplets_.reserve(5 * mesh_.n_cells());

  // Every cell has a diagonal entry. Boundary Dirichlet faces also add only a
  // diagonal entry, which is already present.
  for (std::size_t j = 0; j < mesh_.n2(); ++j) {
    for (std::size_t i = 0; i < mesh_.n1(); ++i) {
      const auto k = static_cast<int>(mesh_.cell_index({i, j}));
      triplets_.emplace_back(k, k, 1.0);
    }
  }

  // Each interior face contributes two off-diagonal structural entries. The
  // four numerical entries are still assembled per face; the diagonal
  // duplicates are summed by setFromTriplets().
  for (std::size_t j = 0; j < mesh_.n2(); ++j) {
    for (std::size_t i = 1; i < mesh_.n1(); ++i) {
      const auto k = static_cast<int>(mesh_.cell_index({i, j}));
      const auto l = static_cast<int>(mesh_.cell_index({i - 1, j}));
      triplets_.emplace_back(k, l, 1.0);
      triplets_.emplace_back(l, k, 1.0);
    }
  }
  for (std::size_t j = 1; j < mesh_.n2(); ++j) {
    for (std::size_t i = 0; i < mesh_.n1(); ++i) {
      const auto k = static_cast<int>(mesh_.cell_index({i, j}));
      const auto l = static_cast<int>(mesh_.cell_index({i, j - 1}));
      triplets_.emplace_back(k, l, 1.0);
      triplets_.emplace_back(l, k, 1.0);
    }
  }

  matrix_.setFromTriplets(triplets_.begin(), triplets_.end());
  matrix_.makeCompressed();
  linear_solver_.analyzePattern(matrix_);
  // SparseLU does not mark the decomposition initialized until factorize(),
  // so info() cannot be queried here. lastErrorMessage() is empty on success.
  const std::string analysis_error = linear_solver_.lastErrorMessage();
  if (!analysis_error.empty()) {
    throw std::runtime_error("Solver: sparse symbolic analysis failed: " +
                             analysis_error);
  }
  triplets_.clear();
}

void Solver::validate(const Equation& equation, ArrayView2D<const double> f_old,
                      ArrayView2D<const double> f_coeff,
                      ArrayView2D<double> f_out, double dt) const {
  if (!(dt > 0.0) || !std::isfinite(dt)) {
    throw std::invalid_argument(
        "Solver::solve: dt must be positive and finite");
  }
  if (f_old.extent1() != mesh_.n1() || f_old.extent2() != mesh_.n2() ||
      f_coeff.extent1() != mesh_.n1() || f_coeff.extent2() != mesh_.n2()) {
    throw std::invalid_argument(
        "Solver::solve: f_old/f_coeff have the wrong extents");
  }
  if (f_out.extent1() != mesh_.n1() || f_out.extent2() != mesh_.n2()) {
    throw std::invalid_argument("Solver::solve: f_out has the wrong extents");
  }
  if (f_old.data() == nullptr || f_coeff.data() == nullptr ||
      f_out.data() == nullptr) {
    throw std::invalid_argument("Solver::solve: input/output view is null");
  }

  const auto G = equation.G_view();
  const auto D11 = equation.D11_view();
  const auto D12 = equation.D12_view();
  const auto D22 = equation.D22_view();
  if (G.extent1() != mesh_.n1() || G.extent2() != mesh_.n2() ||
      D11.extent1() != mesh_.n1() || D11.extent2() != mesh_.n2() ||
      D12.extent1() != mesh_.n1() || D12.extent2() != mesh_.n2() ||
      D22.extent1() != mesh_.n1() || D22.extent2() != mesh_.n2()) {
    throw std::invalid_argument(
        "Solver::solve: coefficient views do not match the mesh");
  }
  if (G.data() == nullptr || D11.data() == nullptr || D12.data() == nullptr ||
      D22.data() == nullptr) {
    throw std::invalid_argument("Solver::solve: coefficient view is null");
  }

  if (equation.has_loss()) {
    const auto inv_tau_field = equation.inv_tau_view();
    if (inv_tau_field.extent1() != mesh_.n1() ||
        inv_tau_field.extent2() != mesh_.n2() ||
        inv_tau_field.data() == nullptr) {
      throw std::invalid_argument(
          "Solver::solve: inverse loss view does not match the mesh");
    }
  }

  for (std::size_t j = 0; j < mesh_.n2(); ++j) {
    for (std::size_t i = 0; i < mesh_.n1(); ++i) {
      const double g = G(i, j);
      const double d11 = D11(i, j);
      const double d12 = D12(i, j);
      const double d22 = D22(i, j);
      const double f_old_value = f_old(i, j);
      const double f_coeff_value = f_coeff(i, j);
      const double inv_tau = equation.inv_tau(i, j);
      if (!std::isfinite(g) || !std::isfinite(d11) || !std::isfinite(d12) ||
          !std::isfinite(d22) || !std::isfinite(f_old_value) ||
          !std::isfinite(f_coeff_value) || !std::isfinite(inv_tau)) {
        throw std::invalid_argument(
            "Solver::solve: non-finite coefficient, input, or loss value");
      }
      if (inv_tau < 0.0) {
        throw std::invalid_argument(
            "Solver::solve: inverse loss must be nonnegative");
      }
      if (f_old_value < 0.0 || f_coeff_value < 0.0) {
        throw std::invalid_argument(
            "Solver::solve: f_old/f_coeff must be nonnegative; negative value "
            "at cell (" +
            std::to_string(i) + ", " + std::to_string(j) + ")");
      }
      if (!(g > 0.0)) {
        throw std::invalid_argument("Solver::solve: G must be positive");
      }
      if (!(d11 > 0.0) || !(d22 > 0.0) || !(d11 * d22 - d12 * d12 > 0.0)) {
        throw std::invalid_argument(
            "Solver::solve: diffusion tensor must be positive definite");
      }
    }
  }

  equation.bc().validate(mesh_);
}

void Solver::update_lambda(const Equation& equation) {
  for (std::size_t j = 0; j < mesh_.n2(); ++j) {
    for (std::size_t i = 0; i < mesh_.n1(); ++i) {
      const double g = equation.G(i, j);
      const double d11 = equation.D11(i, j);
      const double d12 = equation.D12(i, j);
      const double d22 = equation.D22(i, j);
      lambda_[mesh_.cell_index({i, j})] = {g * d11, g * d12, g * d12, g * d22};
    }
  }
}

void Solver::update_vertex_f(const Equation& equation,
                             ArrayView2D<const double> f_coeff) {
  const std::size_t n1 = mesh_.n1();
  const std::size_t n2 = mesh_.n2();
  const std::size_t nv1 = n1 + 1;
  auto v = [&](std::size_t i, std::size_t j) -> double& {
    return vertex_f_[flat_index(i, j, nv1)];
  };
  auto lerp = [](double x, double x0, double x1, double f0, double f1) {
    const double denom = x1 - x0;
    if (denom == 0.0) return 0.5 * (f0 + f1);
    const double w0 = (x1 - x) / denom;
    const double w1 = (x - x0) / denom;
    return w0 * f0 + w1 * f1;
  };

  // Corners start from the single adjacent cell value. Dirichlet boundary
  // data overwrite them below when the corresponding side is Dirichlet.
  v(0, 0) = f_coeff(0, 0);
  v(n1, 0) = f_coeff(n1 - 1, 0);
  v(0, n2) = f_coeff(0, n2 - 1);
  v(n1, n2) = f_coeff(n1 - 1, n2 - 1);

  // Interior vertices: bilinear interpolation from four surrounding cells.
  for (std::size_t j = 1; j < n2; ++j) {
    for (std::size_t i = 1; i < n1; ++i) {
      const double q1v = mesh_.q1_edge(i);
      const double q2v = mesh_.q2_edge(j);
      const double q1l = mesh_.q1_center(i - 1);
      const double q1r = mesh_.q1_center(i);
      const double q2l = mesh_.q2_center(j - 1);
      const double q2r = mesh_.q2_center(j);
      const double wx_l = (q1r - q1v) / (q1r - q1l);
      const double wx_r = (q1v - q1l) / (q1r - q1l);
      const double wy_l = (q2r - q2v) / (q2r - q2l);
      const double wy_r = (q2v - q2l) / (q2r - q2l);
      v(i, j) = wx_l * wy_l * f_coeff(i - 1, j - 1) +
                wx_r * wy_l * f_coeff(i, j - 1) + wx_l * wy_r * f_coeff(i - 1, j) +
                wx_r * wy_r * f_coeff(i, j);
    }
  }

  // Boundary edges parallel to q2 (Q1Min/Q1Max), excluding corners.
  for (std::size_t j = 1; j < n2; ++j) {
    const double q2v = mesh_.q2_edge(j);
    const double q2l = mesh_.q2_center(j - 1);
    const double q2r = mesh_.q2_center(j);
    v(0, j) = lerp(q2v, q2l, q2r, f_coeff(0, j - 1), f_coeff(0, j));
    v(n1, j) = lerp(q2v, q2l, q2r, f_coeff(n1 - 1, j - 1), f_coeff(n1 - 1, j));
  }

  // Boundary edges parallel to q1 (Q2Min/Q2Max), excluding corners.
  for (std::size_t i = 1; i < n1; ++i) {
    const double q1v = mesh_.q1_edge(i);
    const double q1l = mesh_.q1_center(i - 1);
    const double q1r = mesh_.q1_center(i);
    v(i, 0) = lerp(q1v, q1l, q1r, f_coeff(i - 1, 0), f_coeff(i, 0));
    v(i, n2) = lerp(q1v, q1l, q1r, f_coeff(i - 1, n2 - 1), f_coeff(i, n2 - 1));
  }

  // Dirichlet data overwrite the boundary vertices. Corner consistency was
  // checked by BoundaryConditions::validate before this function is called.
  const BoundaryConditions& bc = equation.bc();
  for (Side2D side : all_sides_2d()) {
    if (!bc.is_dirichlet(side)) continue;
    switch (side) {
      case Side2D::Q1Min:
        for (std::size_t j = 0; j <= n2; ++j) v(0, j) = bc.value(side, j);
        break;
      case Side2D::Q1Max:
        for (std::size_t j = 0; j <= n2; ++j) v(n1, j) = bc.value(side, j);
        break;
      case Side2D::Q2Min:
        for (std::size_t i = 0; i <= n1; ++i) v(i, 0) = bc.value(side, i);
        break;
      case Side2D::Q2Max:
        for (std::size_t i = 0; i <= n1; ++i) v(i, n2) = bc.value(side, i);
        break;
    }
  }
}

double Solver::alpha_one_sided(const Face& face, const Mat2& lambda,
                               double* alpha_a, double* alpha_b) const {
  const Vec2 center = mesh_.cell_center(face.owner);
  const Vec2 vka{face.a.q1 - center.q1, face.a.q2 - center.q2};
  const Vec2 vkb{face.b.q1 - center.q1, face.b.q2 - center.q2};
  const Vec2 rvka{vka.q2, -vka.q1};
  const Vec2 rvkb{vkb.q2, -vkb.q1};

  const auto lambda_times = [&](Vec2 r) {
    return Vec2{lambda.a00 * r.q1 + lambda.a01 * r.q2,
                lambda.a10 * r.q1 + lambda.a11 * r.q2};
  };

  const double numerator_a = dot(face.normal, lambda_times(rvkb));
  const double numerator_b = dot(face.normal, lambda_times(rvka));
  const double denominator_a = dot(vka, rvkb);
  const double denominator_b = dot(vkb, rvka);

  *alpha_a = face.length * numerator_a / denominator_a;
  *alpha_b = face.length * numerator_b / denominator_b;
  return (*alpha_a) * vertex_value(face.va) +
         (*alpha_b) * vertex_value(face.vb);
}

void Solver::add_face_pair(const Face& face_k, const Face& face_l,
                           ArrayView2D<const double> f_coeff) {
  const Ind k = face_k.owner;
  const Ind l = face_l.owner;
  const Mat2& lambda_k = lambda_[mesh_.cell_index(k)];
  const Mat2& lambda_l = lambda_[mesh_.cell_index(l)];

  double alpha_ka = 0.0;
  double alpha_kb = 0.0;
  double alpha_la = 0.0;
  double alpha_lb = 0.0;
  const double a_sigma_k =
      alpha_one_sided(face_k, lambda_k, &alpha_ka, &alpha_kb);
  const double a_sigma_l =
      alpha_one_sided(face_l, lambda_l, &alpha_la, &alpha_lb);

  const double abs_k = std::abs(a_sigma_k);
  const double abs_l = std::abs(a_sigma_l);
  const double denominator = abs_k + abs_l;

  // Equation (17): equal weights when both one-sided coefficients vanish.
  const double mu_k = denominator == 0.0 ? 0.5 : abs_l / denominator;
  const double mu_l = 1.0 - mu_k;

  const double b_sigma = mu_l * a_sigma_l - mu_k * a_sigma_k;
  const double b_abs = std::abs(b_sigma);
  const double b_plus = (b_abs + b_sigma) / 2.0;
  const double b_minus = (b_abs - b_sigma) / 2.0;

  const double f_k = f_coeff(k.i, k.j);
  const double f_l = f_coeff(l.i, l.j);
  const double A_k = mu_k * (alpha_ka + alpha_kb) + b_plus / (f_k + kEps);
  const double A_l = mu_l * (alpha_la + alpha_lb) + b_minus / (f_l + kEps);

  const auto K = static_cast<int>(mesh_.cell_index(k));
  const auto L = static_cast<int>(mesh_.cell_index(l));
  triplets_.emplace_back(K, K, A_k);
  triplets_.emplace_back(K, L, -A_l);
  triplets_.emplace_back(L, L, A_l);
  triplets_.emplace_back(L, K, -A_k);
}

void Solver::assemble(const Equation& equation,
                      ArrayView2D<const double> f_coeff,
                      ArrayView2D<const double> f_old, double dt) {
  rhs_.setZero();
  triplets_.clear();

  // Each interior face is processed once. Q1Min faces for i >= 1 and Q2Min
  // faces for j >= 1 cover every interior face exactly once.
  for (std::size_t j = 0; j < mesh_.n2(); ++j) {
    for (std::size_t i = 1; i < mesh_.n1(); ++i) {
      const Ind k{i, j};
      const Face face_k = mesh_.face(k, Side2D::Q1Min);
      assert(!face_k.boundary);
      const Face face_l = mesh_.face(face_k.neighbor, Side2D::Q1Max);
      add_face_pair(face_k, face_l, f_coeff);
    }
  }
  for (std::size_t j = 1; j < mesh_.n2(); ++j) {
    for (std::size_t i = 0; i < mesh_.n1(); ++i) {
      const Ind k{i, j};
      const Face face_k = mesh_.face(k, Side2D::Q2Min);
      assert(!face_k.boundary);
      const Face face_l = mesh_.face(face_k.neighbor, Side2D::Q2Max);
      add_face_pair(face_k, face_l, f_coeff);
    }
  }

  // Dirichlet boundary faces. ZeroFlux contributes no face term.
  const BoundaryConditions& bc = equation.bc();
  for (Side2D side : all_sides_2d()) {
    if (!bc.is_dirichlet(side)) continue;

    const std::size_t count = (side == Side2D::Q1Min || side == Side2D::Q1Max)
                                  ? mesh_.n2()
                                  : mesh_.n1();

    for (std::size_t k = 0; k < count; ++k) {
      Ind cell{};
      switch (side) {
        case Side2D::Q1Min:
          cell = {0, k};
          break;
        case Side2D::Q1Max:
          cell = {mesh_.n1() - 1, k};
          break;
        case Side2D::Q2Min:
          cell = {k, 0};
          break;
        case Side2D::Q2Max:
          cell = {k, mesh_.n2() - 1};
          break;
      }

      const Face face = mesh_.face(cell, side);
      const Mat2& lambda = lambda_[mesh_.cell_index(cell)];
      double alpha_a = 0.0;
      double alpha_b = 0.0;
      const double a_sigma = alpha_one_sided(face, lambda, &alpha_a, &alpha_b);
      const double b_sigma = -a_sigma;
      const double b_abs = std::abs(b_sigma);
      const double b_plus = (b_abs + b_sigma) / 2.0;
      const double b_minus = (b_abs - b_sigma) / 2.0;
      const double f_k = f_coeff(cell.i, cell.j);
      const double A_k = alpha_a + alpha_b + b_plus / (f_k + kEps);
      const auto K = static_cast<int>(mesh_.cell_index(cell));
      triplets_.emplace_back(K, K, A_k);
      rhs_(K) += b_minus;
    }
  }

  // Time term: inv_tau >= 0 is an implicit loss; zero disables loss.
  for (std::size_t j = 0; j < mesh_.n2(); ++j) {
    for (std::size_t i = 0; i < mesh_.n1(); ++i) {
      const Ind cell{i, j};
      const double uk = equation.G(i, j) * mesh_.cell_measure(cell) / dt;
      const double f_old_value = f_old(i, j);
      const double inv_tau = equation.inv_tau(i, j);
      const auto K = static_cast<int>(mesh_.cell_index(cell));
      triplets_.emplace_back(K, K, uk * (1.0 + dt * inv_tau));
      rhs_(K) += uk * f_old_value;
    }
  }

  matrix_.setFromTriplets(triplets_.begin(), triplets_.end());
  matrix_.makeCompressed();
}

void Solver::solve_linearized(const Equation& equation,
                              ArrayView2D<const double> f_old,
                              ArrayView2D<const double> f_coeff,
                              ArrayView2D<double> f_out, double dt) {
  update_lambda(equation);
  update_vertex_f(equation, f_coeff);
  assemble(equation, f_coeff, f_old, dt);

  linear_solver_.factorize(matrix_);
  if (linear_solver_.info() != Eigen::Success) {
    throw std::runtime_error("Solver::solve: sparse factorization failed: " +
                             linear_solver_.lastErrorMessage());
  }
  solution_ = linear_solver_.solve(rhs_);
  if (linear_solver_.info() != Eigen::Success) {
    throw std::runtime_error("Solver::solve: sparse solve failed: " +
                             linear_solver_.lastErrorMessage());
  }

  // All reads of the inputs are complete at this point, so f_out may alias
  // either input view.
  for (std::size_t j = 0; j < mesh_.n2(); ++j) {
    for (std::size_t i = 0; i < mesh_.n1(); ++i) {
      f_out(i, j) = solution_(static_cast<int>(mesh_.cell_index({i, j})));
    }
  }
}

SolveResult Solver::solve(const Equation& equation,
                          ArrayView2D<const double> f_old,
                          ArrayView2D<double> f_out, double dt,
                          const SolveOptions& options) {
  if (options.mode == SolveMode::linearized) {
    validate(equation, f_old, f_old, f_out, dt);
    solve_linearized(equation, f_old, f_old, f_out, dt);
    return {true, 1, std::numeric_limits<double>::quiet_NaN()};
  }
  return solve_picard(equation, f_old, f_out, dt, options.picard);
}

SolveResult Solver::solve_picard(const Equation& equation,
                                  ArrayView2D<const double> f_old,
                                  ArrayView2D<double> f_out, double dt,
                                  const PicardOptions& options) {
  if (options.max_iterations == 0) {
    throw std::invalid_argument(
        "Solver::solve_picard: max_iterations must be at least 1");
  }
  if (!(options.relative_tolerance > 0.0) ||
      !std::isfinite(options.relative_tolerance)) {
    throw std::invalid_argument(
        "Solver::solve_picard: relative_tolerance must be finite and positive");
  }
  if (!(options.relaxation > 0.0) || options.relaxation > 1.0 ||
      !std::isfinite(options.relaxation)) {
    throw std::invalid_argument(
        "Solver::solve_picard: relaxation must be finite and in (0, 1]");
  }

  validate(equation, f_old, f_old, f_out, dt);

  // Copy f_old before the first output write so f_old and f_out may alias.
  // The two persistent workspaces are reused across physical time steps.
  Array2D<double>& current = picard_current_;
  Array2D<double>& candidate = picard_candidate_;
  for (std::size_t j = 0; j < mesh_.n2(); ++j) {
    for (std::size_t i = 0; i < mesh_.n1(); ++i) {
      current(i, j) = f_old(i, j);
    }
  }

  SolveResult result;
  for (std::size_t iteration = 1; iteration <= options.max_iterations;
       ++iteration) {
    solve_linearized(equation, f_old, current.view(), candidate.view(), dt);

    // Compute the fixed-point residual before damping, so a small relaxation
    // cannot hide a non-converged nonlinear equation.
    double residual = 0.0;
    double current_norm = 0.0;
    double candidate_norm = 0.0;
    for (std::size_t j = 0; j < mesh_.n2(); ++j) {
      for (std::size_t i = 0; i < mesh_.n1(); ++i) {
        const Ind cell{i, j};
        const double weight = equation.G(i, j) * mesh_.cell_measure(cell);
        residual += weight * std::abs(candidate(i, j) - current(i, j));
        current_norm += weight * std::abs(current(i, j));
        candidate_norm += weight * std::abs(candidate(i, j));
      }
    }
    if (!std::isfinite(residual) || !std::isfinite(current_norm) ||
        !std::isfinite(candidate_norm)) {
      throw std::runtime_error(
          "Solver::solve_picard: non-finite fixed-point residual");
    }
    result.iterations = iteration;
    // Use the larger iterate norm as the scale. This handles all-zero fields
    // without a subnormal denominator and remains well-defined near zero.
    const double scale = std::max(current_norm, candidate_norm);
    result.relative_residual = scale > 0.0 ? residual / scale : 0.0;

    if (result.relative_residual <= options.relative_tolerance) {
      for (std::size_t j = 0; j < mesh_.n2(); ++j) {
        for (std::size_t i = 0; i < mesh_.n1(); ++i) {
          f_out(i, j) = candidate(i, j);
        }
      }
      result.converged = true;
      return result;
    }

    const bool at_cap = iteration == options.max_iterations;
    for (std::size_t j = 0; j < mesh_.n2(); ++j) {
      for (std::size_t i = 0; i < mesh_.n1(); ++i) {
        current(i, j) = (1.0 - options.relaxation) * current(i, j) +
                        options.relaxation * candidate(i, j);
      }
    }
    if (at_cap) {
      for (std::size_t j = 0; j < mesh_.n2(); ++j) {
        for (std::size_t i = 0; i < mesh_.n1(); ++i) {
          f_out(i, j) = current(i, j);
        }
      }
      result.converged = false;
      return result;
    }
  }

  // Unreachable: the loop returns at convergence or at the iteration cap.
  throw std::logic_error("Solver::solve_picard: iteration loop terminated");
}

}  // namespace sayram::solver2d
