#include "solver2d/boundary_conditions.h"

#include <algorithm>
#include <cassert>
#include <cmath>
#include <stdexcept>
#include <string>

namespace sayram::solver2d {
namespace {

std::size_t expected_size(const Mesh2D& mesh, Side2D side) {
  switch (side) {
    case Side2D::Q1Min:
    case Side2D::Q1Max:
      return mesh.n2() + 1;
    case Side2D::Q2Min:
    case Side2D::Q2Max:
      return mesh.n1() + 1;
  }
  return 0;
}

const char* side_name(Side2D side) noexcept {
  switch (side) {
    case Side2D::Q1Min:
      return "Q1Min";
    case Side2D::Q1Max:
      return "Q1Max";
    case Side2D::Q2Min:
      return "Q2Min";
    case Side2D::Q2Max:
      return "Q2Max";
  }
  return "unknown";
}

bool nearly_equal(double a, double b) {
  const double scale = std::max({1.0, std::abs(a), std::abs(b)});
  return std::abs(a - b) <= 1e-12 * scale;
}

}  // namespace

BoundaryConditions::BoundaryConditions() noexcept = default;

void BoundaryConditions::set_dirichlet(Side2D side, double value) {
  SideData& d = data(side);
  d.type = BCType::Dirichlet;
  d.constant = true;
  d.constant_value = value;
  d.values = {};
}

void BoundaryConditions::set_dirichlet(Side2D side,
                                       ArrayView1D<const double> values) {
  SideData& d = data(side);
  d.type = BCType::Dirichlet;
  d.constant = false;
  d.constant_value = 0.0;
  d.values = values;
}

void BoundaryConditions::set_dirichlet(Side2D side,
                                       const std::vector<double>& values) {
  set_dirichlet(side, make_view1d(values.data(), values.size()));
}

void BoundaryConditions::set_zero_flux(Side2D side) noexcept {
  SideData& d = data(side);
  d.type = BCType::ZeroFlux;
  d.constant = true;
  d.constant_value = 0.0;
  d.values = {};
}

double BoundaryConditions::constant_value(Side2D side) const {
  return data(side).constant_value;
}

ArrayView1D<const double> BoundaryConditions::values(
    Side2D side) const noexcept {
  return data(side).values;
}

double BoundaryConditions::value(Side2D side, std::size_t index) const {
  const SideData& d = data(side);
  if (d.constant) return d.constant_value;
  assert(index < d.values.size());
  return d.values(index);
}

void BoundaryConditions::validate(const Mesh2D& mesh) const {
  for (Side2D side : all_sides_2d()) {
    const SideData& d = data(side);
    if (d.type != BCType::Dirichlet) continue;

    if (d.constant) {
      if (!std::isfinite(d.constant_value)) {
        throw std::invalid_argument("Dirichlet boundary value is not finite");
      }
      if (d.constant_value < 0.0) {
        throw std::invalid_argument(
            std::string("Dirichlet boundary value on ") + side_name(side) +
            " must be nonnegative");
      }
    } else {
      const std::size_t expected = expected_size(mesh, side);
      if (d.values.size() != expected) {
        throw std::invalid_argument(
            "Dirichlet boundary data has the wrong length for this mesh");
      }
      for (std::size_t k = 0; k < d.values.size(); ++k) {
        const double value = d.values(k);
        if (!std::isfinite(value)) {
          throw std::invalid_argument("Dirichlet boundary value is not finite");
        }
        if (value < 0.0) {
          throw std::invalid_argument(
              std::string("Dirichlet boundary value on ") + side_name(side) +
              " at vertex " + std::to_string(k) + " must be nonnegative");
        }
      }
    }
  }

  // At a corner, two Dirichlet sides must agree. Dirichlet + ZeroFlux uses the
  // Dirichlet value; ZeroFlux + ZeroFlux keeps the cell-based interpolation.
  for (std::size_t i : {std::size_t{0}, mesh.n1()}) {
    for (std::size_t j : {std::size_t{0}, mesh.n2()}) {
      const Side2D side1 = (i == 0) ? Side2D::Q1Min : Side2D::Q1Max;
      const Side2D side2 = (j == 0) ? Side2D::Q2Min : Side2D::Q2Max;
      const SideData& d1 = data(side1);
      const SideData& d2 = data(side2);
      if (d1.type != BCType::Dirichlet || d2.type != BCType::Dirichlet) {
        continue;
      }
      const double value1 = d1.constant ? d1.constant_value : d1.values(j);
      const double value2 = d2.constant ? d2.constant_value : d2.values(i);
      if (!nearly_equal(value1, value2)) {
        throw std::invalid_argument(
            "inconsistent Dirichlet values at a mesh corner");
      }
    }
  }
}

}  // namespace sayram::solver2d
