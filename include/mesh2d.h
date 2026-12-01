#pragma once

#include <array>
#include <cstddef>
#include <cstdint>
#include <vector>

#include "index.h"

namespace sayram {

enum class Side2D : std::uint8_t { Q1Min = 0, Q1Max = 1, Q2Min = 2, Q2Max = 3 };

constexpr Side2D opposite_2d(Side2D side) noexcept {
  switch (side) {
    case Side2D::Q1Min:
      return Side2D::Q1Max;
    case Side2D::Q1Max:
      return Side2D::Q1Min;
    case Side2D::Q2Min:
      return Side2D::Q2Max;
    case Side2D::Q2Max:
      return Side2D::Q2Min;
  }
  return Side2D::Q1Min;
}

constexpr std::array<Side2D, 4> all_sides_2d() noexcept {
  return {Side2D::Q1Min, Side2D::Q1Max, Side2D::Q2Min, Side2D::Q2Max};
}

struct Ind {
  std::size_t i = 0;
  std::size_t j = 0;
};

struct VtxInd {
  std::size_t i = 0;
  std::size_t j = 0;
};

struct Vec2 {
  double q1 = 0.0;
  double q2 = 0.0;
};

struct Face {
  Ind owner{};
  Side2D side = Side2D::Q1Min;
  bool boundary = true;
  Ind neighbor{};
  VtxInd va{};
  VtxInd vb{};
  Vec2 a{};
  Vec2 b{};
  double length = 0.0;
  Vec2 normal{};
};

class Mesh2D {
 public:
  Mesh2D(std::vector<double> q1_edges, std::vector<double> q2_edges);

  std::size_t n1() const noexcept { return n1_; }
  std::size_t n2() const noexcept { return n2_; }
  std::size_t n_cells() const noexcept { return n1_ * n2_; }
  std::size_t n_vertices1() const noexcept { return n1_ + 1; }
  std::size_t n_vertices2() const noexcept { return n2_ + 1; }

  std::size_t cell_index(Ind cell) const noexcept {
    return flat_index(cell.i, cell.j, n1_);
  }

  const std::vector<double>& q1_edges() const noexcept { return q1_edges_; }
  const std::vector<double>& q2_edges() const noexcept { return q2_edges_; }
  const std::vector<double>& q1_centers() const noexcept { return q1_centers_; }
  const std::vector<double>& q2_centers() const noexcept { return q2_centers_; }
  double q1_edge(std::size_t i) const noexcept { return q1_edges_[i]; }
  double q2_edge(std::size_t j) const noexcept { return q2_edges_[j]; }
  double q1_center(std::size_t i) const noexcept { return q1_centers_[i]; }
  double q2_center(std::size_t j) const noexcept { return q2_centers_[j]; }
  double dq1(std::size_t i) const noexcept { return dq1_[i]; }
  double dq2(std::size_t j) const noexcept { return dq2_[j]; }

  Vec2 cell_center(Ind cell) const noexcept {
    return {q1_centers_[cell.i], q2_centers_[cell.j]};
  }

  double cell_measure(Ind cell) const noexcept {
    return dq1_[cell.i] * dq2_[cell.j];
  }

  Vec2 vertex_position(VtxInd vertex) const noexcept {
    return {q1_edges_[vertex.i], q2_edges_[vertex.j]};
  }

  // Returns false at a boundary. `neighbor` is unchanged in that case.
  bool neighbor(Ind cell, Side2D side, Ind* neighbor) const noexcept;

  // Owner-oriented face geometry. Precondition: valid cell and side.
  // Endpoints are ordered so that clockwise rotation of (b - a) points in
  // the outward-normal direction. For the neighbor-oriented face, use
  // face(*neighbor, opposite_2d(side)).
  Face face(Ind cell, Side2D side) const;

  bool is_boundary_face(Ind cell, Side2D side) const noexcept {
    Ind ignored{};
    return !neighbor(cell, side, &ignored);
  }

  bool is_boundary_vertex(VtxInd vertex) const noexcept {
    return vertex.i == 0 || vertex.i == n1_ || vertex.j == 0 || vertex.j == n2_;
  }

 private:
  std::size_t n1_ = 0;
  std::size_t n2_ = 0;
  std::vector<double> q1_edges_;
  std::vector<double> q2_edges_;
  std::vector<double> q1_centers_;
  std::vector<double> q2_centers_;
  std::vector<double> dq1_;
  std::vector<double> dq2_;
};

}  // namespace sayram
