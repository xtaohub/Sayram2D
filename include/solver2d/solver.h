#pragma once

#include <cstddef>
#include <vector>

#include <Eigen/Sparse>
#include <Eigen/SparseLU>

#include "array2d.h"
#include "array_view.h"
#include "solver2d/equation.h"
#include "mesh2d.h"

namespace sayram::solver2d {

// Damped fixed-point iteration for one nonlinear backward-Euler step.
// max_iterations is the maximum number of frozen linear solves per step.
struct PicardOptions {
  std::size_t max_iterations = 1000;
  double relative_tolerance = 1.0e-6;
  double relaxation = 1.0;
};

enum class SolveMode { linearized, picard };

struct SolveOptions {
  SolveMode mode = SolveMode::picard;
  PicardOptions picard;
};

struct SolveResult {
  // For linearized mode: converged=true, iterations=1, residual=NaN.
  // For picard mode: the fixed-point convergence status and residual.
  bool converged = false;
  std::size_t iterations = 0;
  double relative_residual = 0.0;
};


class Solver {
 public:
  explicit Solver(const Mesh2D& mesh);

  // Unified solve entry point. In linearized mode, f_old supplies both the
  // old-time RHS and the frozen coefficients. In picard mode, f_old is fixed
  // while the coefficients are rebuilt from the current iterate.
  SolveResult solve(const Equation& equation,
                    ArrayView2D<const double> f_old,
                    ArrayView2D<double> f_out, double dt,
                    const SolveOptions& options = {});

 private:
  struct Mat2 {
    double a00 = 0.0;
    double a01 = 0.0;
    double a10 = 0.0;
    double a11 = 0.0;
  };

  using SparseMatrix = Eigen::SparseMatrix<double, Eigen::ColMajor>;
  using Triplet = Eigen::Triplet<double>;
  using LinearSolver =
      Eigen::SparseLU<SparseMatrix, Eigen::COLAMDOrdering<int>>;

  const Mesh2D& mesh_;
  SparseMatrix matrix_;
  LinearSolver linear_solver_;
  std::vector<Triplet> triplets_;
  Eigen::VectorXd rhs_;
  Eigen::VectorXd solution_;

  // Vertex values at (n1+1) x (n2+1) grid vertices.
  std::vector<double> vertex_f_;
  // Cell-centered Lambda = G * D, one symmetric 2x2 tensor per cell.
  std::vector<Mat2> lambda_;

  // Reused Picard iterates; allocated once for the mesh.
  Array2D<double> picard_current_;
  Array2D<double> picard_candidate_;

  void build_pattern();

  void validate(const Equation& equation, ArrayView2D<const double> f_old,
                ArrayView2D<const double> f_coeff,
                ArrayView2D<double> f_out, double dt) const;
  void solve_linearized(const Equation& equation,
                        ArrayView2D<const double> f_old,
                        ArrayView2D<const double> f_coeff,
                        ArrayView2D<double> f_out, double dt);
  SolveResult solve_picard(const Equation& equation,
                           ArrayView2D<const double> f_old,
                           ArrayView2D<double> f_out, double dt,
                           const PicardOptions& options);
  void update_lambda(const Equation& equation);
  void update_vertex_f(const Equation& equation,
                       ArrayView2D<const double> f_coeff);
  void assemble(const Equation& equation,
                ArrayView2D<const double> f_coeff,
                ArrayView2D<const double> f_old, double dt);
  void add_face_pair(const Face& face_k, const Face& face_l,
                     ArrayView2D<const double> f_coeff);
  double alpha_one_sided(const Face& face, const Mat2& lambda, double* alpha_a,
                         double* alpha_b) const;

  double vertex_value(VtxInd vertex) const noexcept {
    return vertex_f_[flat_index(vertex.i, vertex.j, mesh_.n1() + 1)];
  }
};

}  // namespace sayram::solver2d
