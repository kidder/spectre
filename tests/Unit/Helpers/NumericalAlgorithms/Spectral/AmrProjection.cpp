// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Helpers/NumericalAlgorithms/Spectral/AmrProjection.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>

#include "DataStructures/ApplyMatrices.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/Index.hpp"
#include "DataStructures/Matrix.hpp"
#include "NumericalAlgorithms/Spectral/Basis.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "NumericalAlgorithms/Spectral/Quadrature.hpp"
#include "NumericalAlgorithms/SphericalHarmonics/Spherepack.hpp"
#include "NumericalAlgorithms/SphericalHarmonics/SpherepackCache.hpp"

namespace TestHelpers::AmrProjection {
double max_error(const DataVector& actual, const DataVector& expected,
                 const size_t begin, const size_t end) {
  double result = 0.0;
  for (size_t i = begin; i < end; ++i) {
    const double error =
        std::abs(actual[i] - expected[i]) /
        (1.0 + std::max(std::abs(actual[i]), std::abs(expected[i])));
    // A NaN error is the largest, so checks of it fail
    if (std::isnan(error)) {
      return error;
    }
    result = std::max(result, error);
  }
  return result;
}

void check_data(const DataVector& actual, const DataVector& expected,
                const double epsilon) {
  REQUIRE(actual.size() == expected.size());
  CHECK(max_error(actual, expected, 0, actual.size()) <= epsilon);
}

DataVector matrix_times_vector(const Matrix& matrix, const DataVector& vector) {
  return apply_matrices(std::array{std::cref(matrix)}, vector,
                        Index<1>{matrix.columns()});
}

Mesh<2> disk_mesh(const size_t num_radial_points,
                  const size_t num_angular_points) {
  return Mesh<2>{{{num_radial_points, num_angular_points}},
                 Spectral::bases::disk,
                 {{Spectral::Quadrature::GaussRadauUpper,
                   Spectral::Quadrature::Equiangular}}};
}

Mesh<3> ball_mesh(const size_t num_radial_points) {
  return Mesh<3>{
      {{num_radial_points, 2 * num_radial_points - 1,
        4 * num_radial_points - 3}},
      Spectral::bases::full_sphere,
      {{Spectral::Quadrature::GaussRadauUpper, Spectral::Quadrature::Gauss,
        Spectral::Quadrature::Equiangular}}};
}

DataVector spherical_surface_weights(const size_t l_max) {
  const auto& weights = ylm::get_spherepack_cache(l_max).integration_weights();
  DataVector result(weights.size());
  std::ranges::copy(weights, result.begin());
  return result;
}
}  // namespace TestHelpers::AmrProjection
