#pragma once

#include <array>
#include <cstddef>
#include <vector>

#include "array_view.h"
#include "bc_type.h"
#include "mesh2d.h"

namespace sayram::solver2d {

// Boundary data are non-owning views, not assumed contiguous. Sayram2D may be
// called from a 3D or 4D simulation, where a boundary line at fixed other
// coordinates is generally a strided slice of the host array. ArrayView1D
// represents that slice; the vector overload is a convenience for contiguous
// host storage. Values must remain valid until the BoundaryConditions object
// (and any Equation that references it) is no longer used. Values may be
// updated in place between solves.
class BoundaryConditions {
 public:
  BoundaryConditions() noexcept;

  void set_dirichlet(Side2D side, double value);
  void set_dirichlet(Side2D side, ArrayView1D<const double> values);
  void set_dirichlet(Side2D side, const std::vector<double>& values);
  void set_dirichlet(Side2D side, std::vector<double>&& values) = delete;

  void set_zero_flux(Side2D side) noexcept;

  BCType type(Side2D side) const noexcept { return data(side).type; }

  bool is_dirichlet(Side2D side) const noexcept {
    return type(side) == BCType::Dirichlet;
  }

  bool is_constant(Side2D side) const noexcept { return data(side).constant; }

  double constant_value(Side2D side) const;
  ArrayView1D<const double> values(Side2D side) const noexcept;
  double value(Side2D side, std::size_t index) const;

  // Checks lengths, finiteness, and corner consistency. Throws
  // std::invalid_argument on failure.
  void validate(const Mesh2D& mesh) const;

 private:
  struct SideData {
    BCType type = BCType::ZeroFlux;
    bool constant = true;
    double constant_value = 0.0;
    ArrayView1D<const double> values{};
  };

  static std::size_t index(Side2D side) noexcept {
    return static_cast<std::size_t>(side);
  }

  const SideData& data(Side2D side) const noexcept {
    return sides_[index(side)];
  }

  SideData& data(Side2D side) noexcept { return sides_[index(side)]; }

  std::array<SideData, 4> sides_{};
};

}  // namespace sayram::solver2d
