// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include "Framework/TestingFramework.hpp"

#include <cmath>
#include <cstddef>
#include <vector>

#include "DataStructures/DataBox/Tag.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/Index.hpp"
#include "DataStructures/IndexIterator.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"

/// \cond
class Matrix;
template <size_t Dim>
class Mesh;
/// \endcond

/// Helpers for the tests of the projections that AMR uses (p-refinement in
/// Test_AmrProjectionP.cpp and h-refinement in Test_AmrProjectionH.cpp)
namespace TestHelpers::AmrProjection {
/// A scalar tag for tests of the projection of `Variables`
struct ScalarVar : db::SimpleTag {
  using type = Scalar<DataVector>;
};

/// A vector tag for tests of the projection of `Variables`
template <size_t Dim>
struct VectorVar : db::SimpleTag {
  using type = tnsr::I<DataVector, Dim>;
};

/// The values of `function(mode)` at `num_points` points for every mode in
/// `modes`, one after the other. Spectral::project treats this as data with
/// several components, so all functions are projected at once.
template <typename Mode, typename F>
DataVector stack(const size_t num_points, const std::vector<Mode>& modes,
                 const F& function) {
  DataVector result(num_points * modes.size());
  size_t offset = 0;
  for (const auto& mode : modes) {
    const DataVector values = function(mode);
    for (size_t i = 0; i < num_points; ++i) {
      result[offset + i] = values[i];
    }
    offset += num_points;
  }
  return result;
}

/// All multi-indices k with k_d < extents[d]
template <size_t Dim>
std::vector<Index<Dim>> multi_indices(const Index<Dim>& extents) {
  std::vector<Index<Dim>> result{};
  for (IndexIterator<Dim> k(extents); k; ++k) {
    result.push_back(*k);
  }
  return result;
}

/// The largest error |a - e| / (1 + max(|a|, |e|)) of the values a of
/// `actual` and e of `expected` with indices in [begin, end). A NaN error is
/// the largest, so checks of it fail.
double max_error(const DataVector& actual, const DataVector& expected,
                 size_t begin, size_t end);

/// Check that `actual` and `expected` agree: each value must satisfy
/// |a - e| <= epsilon * (1 + max(|a|, |e|)). This is a single check, which is
/// much faster than a check of each value.
void check_data(const DataVector& actual, const DataVector& expected,
                double epsilon);

/// Check that the stacked functions `actual` and `expected` (see stack) agree
/// (see check_data). Only the worst function is reported, which keeps the
/// output of a failure small.
template <typename Mode>
void check_stacked(const DataVector& actual, const DataVector& expected,
                   const size_t num_points, const std::vector<Mode>& modes,
                   const double epsilon) {
  REQUIRE(actual.size() == expected.size());
  REQUIRE(actual.size() == num_points * modes.size());
  double worst_error = 0.0;
  Mode worst_mode{};
  size_t offset = 0;
  for (const auto& mode : modes) {
    const double error =
        max_error(actual, expected, offset, offset + num_points);
    // A NaN error counts as the worst, so the check fails
    if (std::isnan(error) or error > worst_error) {
      worst_error = error;
      worst_mode = mode;
    }
    offset += num_points;
  }
  CAPTURE(worst_mode);
  CHECK(worst_error <= epsilon);
}

/// matrix * vector
DataVector matrix_times_vector(const Matrix& matrix, const DataVector& vector);

/// The ZernikeB2 disk mesh with `num_radial_points` (GaussRadauUpper) radial
/// and `num_angular_points` (Equiangular) angular points
Mesh<2> disk_mesh(size_t num_radial_points, size_t num_angular_points);

/// The ZernikeB3 ball mesh with N_r radial points, and 2 N_r - 1
/// colatitudinal and 4 N_r - 3 longitudinal points (as required by
/// IsValidDgMesh)
Mesh<3> ball_mesh(size_t num_radial_points);

/// The quadrature weights of the spherical-surface mesh with l_max =
/// `l_max`, for the integral over the sphere
DataVector spherical_surface_weights(size_t l_max);
}  // namespace TestHelpers::AmrProjection
