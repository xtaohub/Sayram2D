#pragma once

#include <vector>

#include "array2d.h"
#include "solver2d/boundary_conditions.h"
#include "mesh2d.h"

namespace sayram::albert_young {

using sayram::solver2d::BoundaryConditions;

// Original Albert-Young initial distribution in (alpha0, log E) coordinates.
double albert_young_initial(double alpha, double log_energy) noexcept;

// Physical setup of the legacy Albert-Young case. The model owns the
// Q2Min boundary values because BoundaryConditions stores a non-owning view.
class AlbertYoungModel {
 public:
  explicit AlbertYoungModel(const Mesh2D& mesh);

  AlbertYoungModel(const AlbertYoungModel&) = delete;
  AlbertYoungModel& operator=(const AlbertYoungModel&) = delete;

  const BoundaryConditions& bc() const noexcept { return bc_; }

  const std::vector<double>& q2_min_values() const noexcept {
    return q2_min_values_;
  }

  Array2D<double> initial_field() const;

 private:
  const Mesh2D& mesh_;
  std::vector<double> q2_min_values_;
  BoundaryConditions bc_;
};

}  // namespace sayram::albert_young
