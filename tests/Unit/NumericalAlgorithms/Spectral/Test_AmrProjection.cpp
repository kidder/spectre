// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <map>
#include <numbers>
#include <numeric>
#include <optional>
#include <random>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "DataStructures/ApplyMatrices.hpp"
#include "DataStructures/DataBox/Tag.hpp"
#include "DataStructures/DataBox/TagName.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/Index.hpp"
#include "DataStructures/IndexIterator.hpp"
#include "DataStructures/Matrix.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Variables.hpp"
#include "Framework/TestHelpers.hpp"
#include "Helpers/DataStructures/MakeWithRandomValues.hpp"
#include "NumericalAlgorithms/LinearOperators/DefiniteIntegral.hpp"
#include "NumericalAlgorithms/Spectral/Basis.hpp"
#include "NumericalAlgorithms/Spectral/BasisFunctionValue.hpp"
#include "NumericalAlgorithms/Spectral/CollocationPoints.hpp"
#include "NumericalAlgorithms/Spectral/CollocationPointsAndWeights.hpp"
#include "NumericalAlgorithms/Spectral/InterpolationMatrix.hpp"
#include "NumericalAlgorithms/Spectral/Limits.hpp"
#include "NumericalAlgorithms/Spectral/LogicalCoordinates.hpp"
#include "NumericalAlgorithms/Spectral/MaximumNumberOfPoints.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "NumericalAlgorithms/Spectral/Parity.hpp"
#include "NumericalAlgorithms/Spectral/Projection.hpp"
#include "NumericalAlgorithms/Spectral/Quadrature.hpp"
#include "NumericalAlgorithms/Spectral/SegmentSize.hpp"
#include "NumericalAlgorithms/SphericalHarmonics/RealSphericalHarmonics.hpp"
#include "NumericalAlgorithms/SphericalHarmonics/Spherepack.hpp"
#include "NumericalAlgorithms/SphericalHarmonics/SpherepackCache.hpp"
#include "Utilities/Algorithm.hpp"
#include "Utilities/Blas.hpp"
#include "Utilities/ConstantExpressions.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Literals.hpp"
#include "Utilities/MakeArray.hpp"
#include "Utilities/TMPL.hpp"

// Tests the p-projection (SegmentSize::Full in every dimension) used by AMR to
// transfer data between meshes that share their bases and quadratures but
// differ in their number of grid points, and (in the test case
// Unit.Numerical.Spectral.AmrProjection.Split) the projection from a parent
// mesh to the children it is split into (h-refinement).
//
// The tests are written for a "family" of meshes, which provides the mesh
// pairs to test, data that is representable on a mesh, the basis functions,
// exact interpolation and exact (weighted) integration:
// - TensorProduct: a 1D basis (Legendre, Chebyshev, Fourier or Cartoon) in
//   each dimension. This includes meshes with the same basis in every
//   dimension, the bases::annulus and bases::cylindrical_shell meshes, which
//   have a Fourier angular dimension, and the bases::cartoon_sphere and
//   bases::cartoon_cylinder meshes, which have Cartoon dimensions. With a
//   parity, the first dimension may be ZernikeB1, as in the
//   bases::cartoon_sphere_inner and bases::cartoon_cylinder_inner meshes.
// - SphericalSurface: 2D meshes with the SphericalHarmonic basis.
// - SphericalShell: 3D spherical-shell meshes, a Legendre or Chebyshev radial
//   dimension and SphericalHarmonic angular dimensions.
// - Disk: 2D ZernikeB2 disk meshes.
// - FullCylinder: 3D ZernikeB2 full-cylinder meshes, a disk times a Legendre
//   or Chebyshev dimension.
// - FullSphere: 3D ZernikeB3 full-sphere (ball) meshes.
//
// The p-projection truncates (or zero-pads) the modes of the basis, so it is
// the L2 projection with the weight function of the basis: w(x) = 1 for
// Legendre, Fourier and spherical harmonics (with the area element of the
// sphere) and w(x) = 1 / sqrt(1 - x^2) for Chebyshev. Integrals, inner
// products and norms in these tests use this weight function.
//
// Fourier meshes use Equiangular quadrature and, as for AMR, an odd number of
// points N = 2 M + 1, which represents all harmonics up to M. Spherical
// harmonic meshes have L + 1 (Gauss) points in theta and 2 L + 1
// (Equiangular) points in phi, and represent the real spherical harmonics
// Y_lm with l <= L (and |m| <= l).
namespace Spectral {
namespace {
// In 1D, all pairs of extents up to this value are tested (testing all pairs
// of extents up to the largest would take too long)
constexpr size_t max_all_pairs_extent_1d = 16;
// Largest extent drawn for randomly chosen multi-dimensional meshes
constexpr size_t max_random_extent_2d = 16;
constexpr size_t max_random_extent_3d = 8;
constexpr size_t number_of_random_mesh_pairs = 10;
// Largest l_max of the tested spherical-harmonic meshes (surface and shell).
// All pairs of surface meshes with l_max up to max_all_pairs_l_surface are
// tested.
constexpr size_t max_tested_l_surface = 16;
constexpr size_t max_all_pairs_l_surface = 10;
constexpr size_t max_tested_l_shell = 10;
constexpr size_t max_tested_radial_extent_shell = 10;

struct ScalarVar : db::SimpleTag {
  using type = Scalar<DataVector>;
};

template <size_t Dim>
struct VectorVar : db::SimpleTag {
  using type = tnsr::I<DataVector, Dim>;
};

// The parity (in x) of the functions of `family`, which the projection needs
// for meshes with a ZernikeB1 dimension: Parity::Uninitialized for families
// without a parity
template <typename Family>
Parity parity_of(const Family& family) {
  if constexpr (requires { family.parity(); }) {
    return family.parity();
  } else {
    return Parity::Uninitialized;
  }
}

// p-projection of data of `family`. Works for both a DataVector and a
// Variables, as AMR projects both. The Variables projection determines the
// parity of each component itself.
template <typename Family, typename T>
T p_project(const Family& family, const T& source_data,
            const Mesh<Family::dim>& source, const Mesh<Family::dim>& target,
            const bool operand_is_massive = false) {
  constexpr size_t Dim = Family::dim;
  if constexpr (std::is_same_v<T, DataVector>) {
    return Spectral::project(source_data, source, target,
                             make_array<Dim>(SegmentSize::Full),
                             make_array<Dim>(SegmentSize::Full),
                             operand_is_massive, parity_of(family));
  } else {
    return Spectral::project(
        source_data, source, target, make_array<Dim>(SegmentSize::Full),
        make_array<Dim>(SegmentSize::Full), operand_is_massive);
  }
}

template <size_t Dim>
bool is_at_least_as_fine(const Mesh<Dim>& mesh, const Mesh<Dim>& other) {
  for (size_t d = 0; d < Dim; ++d) {
    if (mesh.extents(d) < other.extents(d)) {
      return false;
    }
  }
  return true;
}

// The values of `function(mode)` at `num_points` points for every mode in
// `modes`, one after the other. Spectral::project treats this as data with
// several components, so all functions are projected at once.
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

// All multi-indices k with k_d < extents[d]
template <size_t Dim>
std::vector<Index<Dim>> multi_indices(const Index<Dim>& extents) {
  std::vector<Index<Dim>> result{};
  for (IndexIterator<Dim> k(extents); k; ++k) {
    result.push_back(*k);
  }
  return result;
}

// The largest error |a - e| / (1 + max(|a|, |e|)) of the values a of `actual`
// and e of `expected` with indices in [begin, end)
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

// Check that `actual` and `expected` agree: each value must satisfy
// |a - e| <= epsilon * (1 + max(|a|, |e|)). This is a single check, which is
// much faster than a check of each value.
void check_data(const DataVector& actual, const DataVector& expected,
                const double epsilon) {
  REQUIRE(actual.size() == expected.size());
  CHECK(max_error(actual, expected, 0, actual.size()) <= epsilon);
}

// Check that the stacked functions `actual` and `expected` (see stack) agree
// (see check_data). Only the worst function is reported, which keeps the
// output of a failure small.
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

// Whether the N-point quadrature of a Legendre or Chebyshev mesh integrates
// polynomials of degree `degree` exactly (with the weight function): up to
// degree 2 N - 1 (Gauss) or 2 N - 3 (GaussLobatto)
bool polynomial_quadrature_is_exact(const Quadrature quadrature,
                                    const size_t num_points,
                                    const size_t degree) {
  return degree + (quadrature == Quadrature::Gauss ? 1 : 3) <= 2 * num_points;
}

// The matrix that interpolates functions that are linear combinations of
// `modes` from `num_source_points` points to `num_target_points` points. It
// computes the coefficients of the modes with the quadrature weights
// `source_weights` (which must integrate products of two modes exactly) and
// evaluates the modes at the target points. The basis functions are evaluated
// at the source and target points with `source_basis_functions` and
// `target_basis_functions`.
template <typename Mode, typename SourceBasisFunctions,
          typename TargetBasisFunctions>
Matrix modal_interpolation_matrix(
    const std::vector<Mode>& modes,
    const SourceBasisFunctions& source_basis_functions,
    const DataVector& source_weights,
    const TargetBasisFunctions& target_basis_functions,
    const size_t num_target_points) {
  Matrix analysis(modes.size(), source_weights.size());
  Matrix synthesis(num_target_points, modes.size());
  for (size_t k = 0; k < modes.size(); ++k) {
    const DataVector source_values = source_basis_functions(modes[k]);
    const double norm_squared = sum(source_weights * square(source_values));
    for (size_t b = 0; b < source_values.size(); ++b) {
      analysis(k, b) = source_weights[b] * source_values[b] / norm_squared;
    }
    const DataVector target_values = target_basis_functions(modes[k]);
    for (size_t a = 0; a < target_values.size(); ++a) {
      synthesis(a, k) = target_values[a];
    }
  }
  return synthesis * analysis;
}

// A random linear combination of `modes` at `num_points` points (evaluated
// with `basis_functions`), for each of `num_slices` slices stored one after
// the other
template <typename Mode, typename BasisFunctions, typename Generator>
DataVector random_modal_data(const std::vector<Mode>& modes,
                             const BasisFunctions& basis_functions,
                             const size_t num_points, const size_t num_slices,
                             const gsl::not_null<Generator*> generator) {
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  const auto coefficients = make_with_random_values<DataVector>(
      generator, make_not_null(&dist), modes.size() * num_slices);
  DataVector result(num_points * num_slices, 0.0);
  for (size_t k = 0; k < modes.size(); ++k) {
    const DataVector values = basis_functions(modes[k]);
    for (size_t slice = 0; slice < num_slices; ++slice) {
      for (size_t a = 0; a < num_points; ++a) {
        result[a + num_points * slice] +=
            coefficients[k + modes.size() * slice] * values[a];
      }
    }
  }
  return result;
}

// matrix * vector
DataVector matrix_times_vector(const Matrix& matrix, const DataVector& vector) {
  return apply_matrices(std::array{std::cref(matrix)}, vector,
                        Index<1>{matrix.columns()});
}

// View `data` as a matrix whose columns have fast_matrix.columns() values,
// and return fast_matrix * data * trans(slow_matrix)
DataVector apply_fast_and_slow_matrices(const Matrix& fast_matrix,
                                        const DataVector& data,
                                        const Matrix& slow_matrix) {
  return apply_matrices(
      std::array{std::cref(fast_matrix), std::cref(slow_matrix)}, data,
      Index<2>{fast_matrix.columns(), slow_matrix.columns()});
}

// ---------------------------------------------------------------------------
// Tensor-product meshes
// ---------------------------------------------------------------------------

// The step between tested extents in a dimension with `basis`: AMR changes the
// extents of a Fourier dimension by 2, keeping them odd
constexpr size_t extent_step(const Basis basis) {
  return basis == Basis::Fourier ? 2 : 1;
}

// The quadrature used to integrate exactly in a dimension with `basis` (see
// TensorProduct::integration_mesh)
constexpr Quadrature integration_quadrature(const Basis basis) {
  return basis == Basis::Fourier ? Quadrature::Equiangular : Quadrature::Gauss;
}

// The value of `function(std::integral_constant<Basis, basis>{})` for the
// basis `basis` (Legendre, Chebyshev or Fourier), so `function` can use the
// basis as a template parameter
template <typename F>
DataVector with_basis(const Basis basis, const F& function) {
  switch (basis) {
    case Basis::Legendre:
      return function(std::integral_constant<Basis, Basis::Legendre>{});
    case Basis::Chebyshev:
      return function(std::integral_constant<Basis, Basis::Chebyshev>{});
    case Basis::Fourier:
      return function(std::integral_constant<Basis, Basis::Fourier>{});
    default:
      ERROR("Unsupported basis " << basis);
  }
}

// Meshes that are tensor products of 1D meshes with the given basis and
// quadrature in each dimension: Legendre or Chebyshev with Gauss or
// GaussLobatto quadrature, or Fourier with Equiangular quadrature. Dimensions
// with the Cartoon basis (with SphericalSymmetry or AxialSymmetry quadrature)
// have a single point, and the functions on the mesh are constant in them.
// The first dimension may also be ZernikeB1 with GaussRadauUpper quadrature,
// for functions of the given parity (in x): with N points it represents the
// even functions R_n^0 with n = 0, 2, ..., 2 N - 2, or the odd functions R_n^1
// with n = 1, 3, ..., 2 N - 3.
template <size_t Dim>
class TensorProduct {
 public:
  static constexpr size_t dim = Dim;
  // The index of the basis function prod_d Phi_{k_d}(x_d)
  using Mode = Index<Dim>;

  TensorProduct(const std::array<Basis, Dim>& bases,
                const std::array<Quadrature, Dim>& quadratures,
                const Parity parity = Parity::Uninitialized)
      : bases_(bases), quadratures_(quadratures), parity_(parity) {
    ASSERT((bases_[0] == Basis::ZernikeB1) ==
               (parity_ == Parity::Even or parity_ == Parity::Odd),
           "A parity (Even or Odd) is needed exactly for a ZernikeB1 first "
           "dimension. Got first basis "
               << bases_[0] << " and parity " << parity_);
  }

  const std::array<Basis, Dim>& bases() const { return bases_; }

  Parity parity() const { return parity_; }

  // The m of the Zernike radial functions R_n^m of a ZernikeB1 dimension
  size_t zernike_m() const { return parity_ == Parity::Odd ? 1 : 0; }

  // The number of modes in dimension `d` with `extent` points
  size_t num_modes(const size_t d, const size_t extent) const {
    return gsl::at(bases_, d) == Basis::ZernikeB1 ? extent - zernike_m()
                                                  : extent;
  }

  Mesh<Dim> mesh(const std::array<size_t, Dim>& extents) const {
    return Mesh<Dim>{extents, bases_, quadratures_};
  }

  // Pairs of (source, target) meshes to test. In 1D all pairs of extents up to
  // max_all_pairs_extent_1d are tested, plus the pairs of every extent with the
  // smallest and the largest extents and with the extents next to it (differing
  // by at most extent_step). In higher dimensions some random pairs are tested,
  // plus hand-picked pairs: one that refines the first dimension and coarsens
  // the last (and keeps the middle one in 3D), skipping Cartoon dimensions,
  // which always have a single point, and its reverse, one that keeps
  // every dimension, one that coarsens every dimension beyond what the target
  // quadrature integrates exactly (see quadrature_is_exact), and ones that
  // refine from and coarsen to the smallest allowed mesh. In each dimension,
  // extents range from the smallest number of points the quadrature allows (1
  // for Gauss and Equiangular, 2 for GaussLobatto) to the largest, in steps of
  // extent_step. If `target_at_least_as_fine` is true, only pairs where the
  // target has at least as many points as the source in every dimension are
  // returned, and the hand-picked pairs refine or keep every dimension.
  template <typename Generator>
  std::vector<std::pair<Mesh<Dim>, Mesh<Dim>>> mesh_pairs(
      const gsl::not_null<Generator*> generator,
      const bool target_at_least_as_fine) const {
    std::array<size_t, Dim> steps{};
    std::array<size_t, Dim> min_extents{};
    std::array<size_t, Dim> max_extents{};
    for (size_t d = 0; d < Dim; ++d) {
      gsl::at(steps, d) = extent_step(gsl::at(bases_, d));
      gsl::at(min_extents, d) =
          limits::min(gsl::at(bases_, d), gsl::at(quadratures_, d));
      gsl::at(max_extents, d) =
          limits::max(gsl::at(bases_, d), gsl::at(quadratures_, d));
    }
    std::vector<std::pair<Mesh<Dim>, Mesh<Dim>>> result{};
    if constexpr (Dim == 1) {
      const size_t min_extent = min_extents[0];
      const size_t max_extent = max_extents[0];
      const size_t step = steps[0];
      const auto is_tested = [&](const size_t source_extent,
                                 const size_t target_extent) {
        const auto is_extreme = [&](const size_t extent) {
          return extent == min_extent or extent == max_extent;
        };
        return (source_extent <= max_all_pairs_extent_1d and
                target_extent <= max_all_pairs_extent_1d) or
               is_extreme(source_extent) or is_extreme(target_extent) or
               (target_extent + step >= source_extent and
                target_extent <= source_extent + step);
      };
      for (size_t source_extent = min_extent; source_extent <= max_extent;
           source_extent += step) {
        for (size_t target_extent = min_extent; target_extent <= max_extent;
             target_extent += step) {
          if (is_tested(source_extent, target_extent) and
              (not target_at_least_as_fine or target_extent >= source_extent)) {
            result.emplace_back(mesh({{source_extent}}),
                                mesh({{target_extent}}));
          }
        }
      }
    } else {
      // Hand-picked pairs, with the extents mapped to odd extents in Fourier
      // dimensions and clamped to the allowed extents (1 in Cartoon
      // dimensions)
      const auto adjust = [&](const size_t d, const size_t extent) {
        return std::clamp(gsl::at(steps, d) == 1 ? extent : 2 * extent - 1,
                          gsl::at(min_extents, d), gsl::at(max_extents, d));
      };
      // The first pair refines the first dimension whose extent can change
      // (not a Cartoon dimension) and coarsens the last one
      size_t num_varying_dims = 0;
      for (size_t d = 0; d < Dim; ++d) {
        if (gsl::at(min_extents, d) < gsl::at(max_extents, d)) {
          ++num_varying_dims;
        }
      }
      std::array<size_t, Dim> source_extents{};
      std::array<size_t, Dim> target_extents{};
      size_t varying_dim = 0;
      for (size_t d = 0; d < Dim; ++d) {
        if (gsl::at(min_extents, d) == gsl::at(max_extents, d)) {
          gsl::at(source_extents, d) = gsl::at(min_extents, d);
          gsl::at(target_extents, d) = gsl::at(min_extents, d);
          continue;
        }
        gsl::at(source_extents, d) = adjust(d, 3 + varying_dim);
        // (3, 4) -> (5, 3) in 2D and (3, 4, 5) -> (5, 4, 3) in 3D before
        // adjust, e.g. (5, 7) -> (9, 5) in 2D for Fourier and
        // (3, 4, 1) -> (5, 3, 1) for a cartoon cylinder
        gsl::at(target_extents, d) =
            adjust(d, target_at_least_as_fine
                          ? 5 + 2 * varying_dim
                          : 5 - (num_varying_dims > 1
                                     ? 2 * varying_dim / (num_varying_dims - 1)
                                     : 0));
        ++varying_dim;
      }
      result.emplace_back(mesh(source_extents), mesh(target_extents));
      result.emplace_back(mesh(source_extents), mesh(source_extents));
      if (not target_at_least_as_fine) {
        result.emplace_back(mesh(target_extents), mesh(source_extents));
        // Beyond what the target quadrature integrates exactly (see
        // quadrature_is_exact)
        for (size_t d = 0; d < Dim; ++d) {
          gsl::at(source_extents, d) = adjust(d, 7);
          gsl::at(target_extents, d) = adjust(d, 3);
        }
        result.emplace_back(mesh(source_extents), mesh(target_extents));
      }
      // Refining from and coarsening to the smallest allowed mesh
      std::array<size_t, Dim> next_to_min_extents{};
      for (size_t d = 0; d < Dim; ++d) {
        gsl::at(next_to_min_extents, d) =
            std::min(gsl::at(min_extents, d) + gsl::at(steps, d),
                     gsl::at(max_extents, d));
      }
      result.emplace_back(mesh(min_extents), mesh(next_to_min_extents));
      if (not target_at_least_as_fine) {
        result.emplace_back(mesh(next_to_min_extents), mesh(min_extents));
      }
      // Random pairs, with extents min_extent + step * j for j in
      // [0, max_random_j] in each dimension
      const auto random = [&generator](const size_t min, const size_t max) {
        return std::uniform_int_distribution<size_t>(min, max)(*generator);
      };
      for (size_t i = 0; i < number_of_random_mesh_pairs; ++i) {
        for (size_t d = 0; d < Dim; ++d) {
          const size_t min_extent = gsl::at(min_extents, d);
          const size_t step = gsl::at(steps, d);
          const size_t max_random_j =
              (std::min(gsl::at(max_extents, d), Dim == 2
                                                     ? max_random_extent_2d
                                                     : max_random_extent_3d) -
               min_extent) /
              step;
          const size_t source_j = random(0, max_random_j);
          gsl::at(source_extents, d) = min_extent + step * source_j;
          gsl::at(target_extents, d) =
              min_extent + step * random(target_at_least_as_fine ? source_j : 0,
                                         max_random_j);
        }
        result.emplace_back(mesh(source_extents), mesh(target_extents));
      }
    }
    return result;
  }

  // Every set of values at the grid points is representable on the mesh,
  // except for odd functions in a ZernikeB1 dimension
  template <typename Generator>
  DataVector random_data(const Mesh<Dim>& mesh,
                         const gsl::not_null<Generator*> generator) const {
    if (bases_[0] == Basis::ZernikeB1) {
      return random_modal_data(modes(mesh), basis_functions(mesh),
                               mesh.number_of_grid_points(), 1, generator);
    }
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    return make_with_random_values<DataVector>(generator, make_not_null(&dist),
                                               mesh.number_of_grid_points());
  }

  // Interpolate `data` from the collocation points of `source` to those of
  // `target`, with barycentric interpolation matrices applied one dimension at
  // a time. This doesn't use the projection code.
  DataVector interpolate(const DataVector& data, const Mesh<Dim>& source,
                         const Mesh<Dim>& target) const {
    std::array<Matrix, Dim> interpolation_matrices{};
    for (size_t d = 0; d < Dim; ++d) {
      if (gsl::at(bases_, d) == Basis::Cartoon) {
        gsl::at(interpolation_matrices, d) = Matrix(1, 1, 1.0);
      } else if (gsl::at(bases_, d) == Basis::ZernikeB1) {
        // Compute the coefficients of the modes with the quadrature of the
        // source, which integrates products of two of them exactly, and
        // evaluate the modes at the target points
        std::vector<size_t> modes_d(num_modes(d, source.extents(d)));
        std::iota(modes_d.begin(), modes_d.end(), 0_st);
        gsl::at(interpolation_matrices, d) = modal_interpolation_matrix(
            modes_d, zernike_b1_basis_functions(source.extents(d)),
            zernike_b1_weights(source.extents(d)),
            zernike_b1_basis_functions(target.extents(d)), target.extents(d));
      } else {
        gsl::at(interpolation_matrices, d) =
            interpolation_matrix(source.slice_through(d),
                                 collocation_points(target.slice_through(d)));
      }
    }
    return apply_matrices(interpolation_matrices, data, source.extents());
  }

  std::vector<Mode> modes(const Mesh<Dim>& mesh) const {
    Index<Dim> num_modes_per_dim{};
    for (size_t d = 0; d < Dim; ++d) {
      num_modes_per_dim[d] = num_modes(d, mesh.extents(d));
    }
    if (num_modes_per_dim.product() == 0) {
      // Odd functions in a ZernikeB1 dimension with a single point
      return {};
    }
    return multi_indices(num_modes_per_dim);
  }

  bool represents(const Mesh<Dim>& mesh, const Mode& k) const {
    for (size_t d = 0; d < Dim; ++d) {
      if (k[d] >= num_modes(d, mesh.extents(d))) {
        return false;
      }
    }
    return true;
  }

  // A function that evaluates the basis function of a mode at the collocation
  // points of `mesh`
  auto basis_functions(const Mesh<Dim>& mesh) const {
    return [x = logical_coordinates(mesh), bases = bases_,
            m = zernike_m()](const Mode& k) {
      DataVector result(x.begin()->size(), 1.0);
      for (size_t d = 0; d < Dim; ++d) {
        if (gsl::at(bases, d) == Basis::Cartoon) {
          // The only basis function in a Cartoon dimension is 1
          continue;
        }
        if (gsl::at(bases, d) == Basis::ZernikeB1) {
          // Mode k is R_{2 k + m}^m
          result *= compute_basis_function_value<Basis::ZernikeB1>(2 * k[d] + m,
                                                                   m, x.get(d));
          continue;
        }
        result *= with_basis(gsl::at(bases, d), [&](auto basis_v) {
          return DataVector{
              compute_basis_function_value<decltype(basis_v)::value>(k[d],
                                                                     x.get(d))};
        });
      }
      return result;
    };
  }

  // A mesh on which weighted integrals (see integration_weights) of products
  // of two functions, each represented on `source` or `target`, are computed
  // exactly. In each dimension it has N = max(N_s, N_t) points, so both
  // functions are represented exactly on it (interpolation to this mesh is
  // exact), and:
  // - Legendre and Chebyshev: both functions are polynomials of degree at most
  //   N - 1, and their product of degree 2 N - 2 is integrated exactly by the
  //   N-point Gauss quadrature (exact up to degree 2 N - 1).
  // - Fourier: both functions have harmonics up to (N - 1) / 2, and their
  //   product, with harmonics up to N - 1, is integrated exactly by the
  //   N-point Equiangular quadrature (exact up to harmonic N - 1).
  // - Cartoon: both functions are constant.
  // - ZernikeB1: the product of two even functions is a polynomial of degree
  //   2 N - 2 in r^2, and of two odd functions r^2 times a polynomial of degree
  //   2 N - 4 in r^2. The N-point GaussRadauUpper quadrature, a Gauss-Radau
  //   quadrature in r^2, integrates polynomials of degree 2 N - 2 in r^2
  //   exactly.
  Mesh<Dim> integration_mesh(const Mesh<Dim>& source,
                             const Mesh<Dim>& target) const {
    std::array<size_t, Dim> extents{};
    std::array<Quadrature, Dim> quadratures{};
    for (size_t d = 0; d < Dim; ++d) {
      gsl::at(extents, d) = std::max(source.extents(d), target.extents(d));
      gsl::at(quadratures, d) =
          gsl::at(bases_, d) == Basis::Cartoon or
                  gsl::at(bases_, d) == Basis::ZernikeB1
              ? gsl::at(quadratures_, d)
              : integration_quadrature(gsl::at(bases_, d));
    }
    return Mesh<Dim>{extents, bases_, quadratures};
  }

  // Weights for the integral of a function on `mesh` (from integration_mesh)
  // times the weight function of the basis in every dimension: the tensor
  // product of the weights of the quadrature, which include the weight
  // function. The weighted integral of `data` is `sum(weights * data)`. The
  // projection treats a Cartoon dimension as a single point, so its weight is
  // 1. (The volume element of the symmetry, e.g. r^2 for spherical symmetry,
  // is not part of the weight, as for the Jacobian of any other mesh.)
  DataVector integration_weights(const Mesh<Dim>& mesh) const {
    DataVector weights(mesh.number_of_grid_points(), 1.0);
    for (size_t d = 0; d < Dim; ++d) {
      if (gsl::at(bases_, d) == Basis::Cartoon) {
        continue;
      }
      const DataVector weights_d =
          gsl::at(bases_, d) == Basis::ZernikeB1
              ? zernike_b1_weights(mesh.extents(d))
              : with_basis(gsl::at(bases_, d), [&](auto basis_v) {
                  constexpr Basis basis = decltype(basis_v)::value;
                  return compute_collocation_points_and_weights<
                             basis, integration_quadrature(basis)>(
                             mesh.extents(d))
                      .second;
                });
      for (IndexIterator<Dim> i(mesh.extents()); i; ++i) {
        weights[i.collapsed_index()] *= weights_d[(*i)[d]];
      }
    }
    return weights;
  }

  // Whether the quadrature of `target` integrates (with the weight function)
  // every function represented on `source` exactly
  bool quadrature_is_exact(const Mesh<Dim>& source,
                           const Mesh<Dim>& target) const {
    for (size_t d = 0; d < Dim; ++d) {
      if (gsl::at(bases_, d) == Basis::Cartoon) {
        // Functions are constant in a Cartoon dimension
        continue;
      }
      if (gsl::at(bases_, d) == Basis::ZernikeB1) {
        // Even functions are polynomials of degree N_s - 1 in r^2 (the
        // integral of odd functions isn't tested, see
        // test_integral_is_conserved), and the quadrature is exact up to
        // degree 2 N_t - 2 (see integration_mesh)
        if (source.extents(d) - 1 > 2 * target.extents(d) - 2) {
          return false;
        }
        continue;
      }
      if (gsl::at(bases_, d) == Basis::Fourier) {
        // An N-point Equiangular quadrature integrates harmonics up to N - 1
        // exactly, and the source has harmonics up to (N_s - 1) / 2
        if ((source.extents(d) - 1) / 2 > target.extents(d) - 1) {
          return false;
        }
      } else {
        if (not polynomial_quadrature_is_exact(gsl::at(quadratures_, d),
                                               target.extents(d),
                                               source.extents(d) - 1)) {
          return false;
        }
      }
    }
    return true;
  }

 private:
  // A function that evaluates the radial function of mode k, R_{2 k + m}^m, at
  // the collocation points of a ZernikeB1 dimension with `extent` points
  auto zernike_b1_basis_functions(const size_t extent) const {
    return [xi = collocation_points(
                Mesh<1>{extent, Basis::ZernikeB1, Quadrature::GaussRadauUpper}),
            m = zernike_m()](const size_t k) {
      return compute_basis_function_value<Basis::ZernikeB1>(2 * k + m, m, xi);
    };
  }

  // The quadrature weights of a ZernikeB1 dimension with `extent` points
  static DataVector zernike_b1_weights(const size_t extent) {
    return compute_collocation_points_and_weights<Basis::ZernikeB1,
                                                  Quadrature::GaussRadauUpper>(
               extent)
        .second;
  }

  std::array<Basis, Dim> bases_;
  std::array<Quadrature, Dim> quadratures_;
  Parity parity_;
};

// ---------------------------------------------------------------------------
// Spherical-harmonic meshes
// ---------------------------------------------------------------------------

// Interpolation of each point of the radial (fastest-varying) dimension of
// `data` with `radial_matrix`, leaving the other dimensions unchanged
DataVector apply_radial_matrix(const Matrix& radial_matrix,
                               const DataVector& data) {
  // An empty matrix is the identity
  const Matrix identity{};
  return apply_matrices(
      std::array{std::cref(radial_matrix), std::cref(identity)}, data,
      Index<2>{radial_matrix.columns(), data.size() / radial_matrix.columns()});
}

// Interpolation of the angular (slowest-varying) dimensions of `data`, with
// `num_radial_points` points in the fastest-varying dimension, with
// `angular_matrix`
DataVector apply_angular_matrix(const Matrix& angular_matrix,
                                const DataVector& data,
                                const size_t num_radial_points) {
  // An empty matrix is the identity
  const Matrix identity{};
  return apply_matrices(
      std::array{std::cref(identity), std::cref(angular_matrix)}, data,
      Index<2>{num_radial_points, angular_matrix.columns()});
}

// A real spherical harmonic Y_lm, see ylm::real_spherical_harmonic
using YlmMode = std::pair<size_t, int>;

size_t num_ylm_modes(const size_t l_max) { return square(l_max + 1); }

// The column of Y_lm in the matrices of ylm_values
size_t ylm_mode_index(const YlmMode& mode) {
  return square(mode.first) + mode.first + static_cast<size_t>(mode.second);
}

std::vector<YlmMode> ylm_modes(const size_t l_max) {
  std::vector<YlmMode> result{};
  for (size_t l = 0; l <= l_max; ++l) {
    for (size_t i = 0; i <= 2 * l; ++i) {
      result.emplace_back(l, static_cast<int>(i) - static_cast<int>(l));
    }
  }
  return result;
}

// The 2D mesh on the sphere with l_max = `l_max`
Mesh<2> spherical_surface_mesh(const size_t l_max) {
  return Mesh<2>{{{l_max + 1, 2 * l_max + 1}},
                 bases::spherical_surface,
                 {{Quadrature::Gauss, Quadrature::Equiangular}}};
}

// The values of every Y_lm with l <= max_tested_l_surface (columns) at the
// collocation points of the spherical-surface mesh with l_max = `l_max` (rows).
// They are computed (with boost) independently of Spherepack, which the
// projection uses. Since Y_lm(theta, phi) is f(theta) cos(m phi) for m >= 0
// and f(theta) sin(|m| phi) for m < 0 (see ylm::real_spherical_harmonic), f is
// evaluated with boost at the colatitudes of the mesh only.
const Matrix& ylm_values(const size_t l_max) {
  static std::map<size_t, Matrix> cache{};
  auto it = cache.find(l_max);
  if (it == cache.end()) {
    const Mesh<2> mesh = spherical_surface_mesh(l_max);
    const auto x = logical_coordinates(mesh);
    const size_t num_theta = mesh.extents(0);
    const size_t num_phi = mesh.extents(1);
    DataVector theta(num_theta);
    for (size_t i = 0; i < num_theta; ++i) {
      theta[i] = get<0>(x)[i];
    }
    Matrix values(mesh.number_of_grid_points(),
                  num_ylm_modes(max_tested_l_surface));
    for (const auto& [l, m] : ylm_modes(max_tested_l_surface)) {
      const auto abs_m = static_cast<double>(std::abs(m));
      // f(theta), at a longitude where the trigonometric factor is 1
      const DataVector f = ylm::real_spherical_harmonic(
          theta,
          DataVector(num_theta, m < 0 ? std::numbers::pi / (2.0 * abs_m) : 0.0),
          l, m);
      const size_t k = ylm_mode_index({l, m});
      for (size_t j = 0; j < num_phi; ++j) {
        const double phi = get<1>(x)[num_theta * j];
        const double trig =
            m < 0 ? std::sin(abs_m * phi) : std::cos(abs_m * phi);
        for (size_t i = 0; i < num_theta; ++i) {
          values(i + num_theta * j, k) = f[i] * trig;
        }
      }
    }
    it = cache.emplace(l_max, std::move(values)).first;
  }
  return it->second;
}

// The quadrature weights of the spherical-surface mesh with l_max = `l_max`,
// for the integral over the sphere
DataVector spherical_surface_weights(const size_t l_max) {
  const auto& weights = ylm::get_spherepack_cache(l_max).integration_weights();
  DataVector result(weights.size());
  std::ranges::copy(weights, result.begin());
  return result;
}

// The matrix that computes the coefficients of the Y_lm with
// l <= max_tested_l_surface (rows, see ylm_mode_index) of functions with modes
// up to l_max = `l_max` from their values at the collocation points of the
// spherical-surface mesh with l_max = `l_max` (columns), with its quadrature
// (exact for these functions). The rows of the Y_lm with l > l_max are zero.
const Matrix& ylm_analysis_matrix(const size_t l_max) {
  static std::map<size_t, Matrix> cache{};
  auto it = cache.find(l_max);
  if (it == cache.end()) {
    const Matrix& y = ylm_values(l_max);
    const DataVector weights = spherical_surface_weights(l_max);
    Matrix analysis(y.columns(), y.rows(), 0.0);
    for (size_t k = 0; k < num_ylm_modes(l_max); ++k) {
      for (size_t b = 0; b < y.rows(); ++b) {
        analysis(k, b) = y(b, k) * weights[b];
      }
    }
    it = cache.emplace(l_max, std::move(analysis)).first;
  }
  return it->second;
}

// Interpolate functions with modes up to l_max = `l_source` from the
// collocation points of the spherical-surface mesh with l_max = `l_source` to
// those of the spherical-surface mesh with l_max = `l_target`, at each of
// `num_radial_points` points in the fastest-varying dimension: compute the
// coefficients of the Y_lm, and evaluate their sum at the target points.
DataVector interpolate_ylm(const DataVector& data, const size_t l_source,
                           const size_t l_target,
                           const size_t num_radial_points) {
  return apply_angular_matrix(
      ylm_values(l_target),
      apply_angular_matrix(ylm_analysis_matrix(l_source), data,
                           num_radial_points),
      num_radial_points);
}

// A random linear combination of the Y_lm with l <= `l_max` at the points of
// the spherical-surface mesh with l_max = `l_max`, for each of
// `num_radial_points` points in the fastest-varying dimension
template <typename Generator>
DataVector random_ylm_data(const size_t l_max, const size_t num_radial_points,
                           const gsl::not_null<Generator*> generator) {
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  const Matrix& y = ylm_values(l_max);
  const size_t num_modes = num_ylm_modes(l_max);
  const auto coefficients = make_with_random_values<DataVector>(
      generator, make_not_null(&dist), num_radial_points * num_modes);
  DataVector result(num_radial_points * y.rows(), 0.0);
  for (size_t k = 0; k < num_modes; ++k) {
    for (size_t r = 0; r < num_radial_points; ++r) {
      for (size_t a = 0; a < y.rows(); ++a) {
        result[r + num_radial_points * a] +=
            coefficients[r + num_radial_points * k] * y(a, k);
      }
    }
  }
  return result;
}

// Whether the quadrature of the spherical-surface mesh with l_max = `l_target`
// integrates every function with modes up to l_max = `l_source` exactly. The
// Gauss quadrature in theta with L + 1 points integrates polynomials in
// cos(theta) up to degree 2 L + 1, and the Equiangular quadrature in phi with 2
// L + 1 points integrates harmonics up to 2 L, so this holds for l_source <= 2
// L.
bool ylm_quadrature_is_exact(const size_t l_source, const size_t l_target) {
  return l_source <= 2 * l_target;
}

size_t l_max(const Mesh<2>& mesh) { return mesh.extents(0) - 1; }
size_t l_max(const Mesh<3>& mesh) { return mesh.extents(1) - 1; }

// 2D meshes on the sphere, with the SphericalHarmonic basis
class SphericalSurface {
 public:
  static constexpr size_t dim = 2;
  using Mode = YlmMode;

  // All pairs of meshes with l_max up to max_all_pairs_l_surface, plus the
  // pairs of every l_max up to max_tested_l_surface with the smallest and the
  // largest l_max and with the l_max next to it
  template <typename Generator>
  std::vector<std::pair<Mesh<2>, Mesh<2>>> mesh_pairs(
      const gsl::not_null<Generator*> /*generator*/,
      const bool target_at_least_as_fine) const {
    constexpr size_t min_l = limits::min_spherical_harmonic_mode;
    const auto is_tested = [](const size_t l_source, const size_t l_target) {
      const auto is_extreme = [](const size_t l) {
        return l == min_l or l == max_tested_l_surface;
      };
      return (l_source <= max_all_pairs_l_surface and
              l_target <= max_all_pairs_l_surface) or
             is_extreme(l_source) or is_extreme(l_target) or
             (l_target + 1 >= l_source and l_target <= l_source + 1);
    };
    std::vector<std::pair<Mesh<2>, Mesh<2>>> result{};
    for (size_t l_source = min_l; l_source <= max_tested_l_surface;
         ++l_source) {
      for (size_t l_target = min_l; l_target <= max_tested_l_surface;
           ++l_target) {
        if (is_tested(l_source, l_target) and
            (not target_at_least_as_fine or l_target >= l_source)) {
          result.emplace_back(spherical_surface_mesh(l_source),
                              spherical_surface_mesh(l_target));
        }
      }
    }
    return result;
  }

  // Not every set of values at the grid points is representable on the mesh
  // (there are (L + 1) (2 L + 1) points but only (L + 1)^2 modes), so this is
  // a random linear combination of the Y_lm.
  template <typename Generator>
  DataVector random_data(const Mesh<2>& mesh,
                         const gsl::not_null<Generator*> generator) const {
    return random_ylm_data(l_max(mesh), 1, generator);
  }

  static DataVector interpolate(const DataVector& data, const Mesh<2>& source,
                                const Mesh<2>& target) {
    return interpolate_ylm(data, l_max(source), l_max(target), 1);
  }

  static std::vector<Mode> modes(const Mesh<2>& mesh) {
    return ylm_modes(l_max(mesh));
  }

  static bool represents(const Mesh<2>& mesh, const Mode& mode) {
    return mode.first <= l_max(mesh);
  }

  static auto basis_functions(const Mesh<2>& mesh) {
    return [&y = ylm_values(l_max(mesh))](const Mode& mode) {
      DataVector result(y.rows());
      for (size_t a = 0; a < y.rows(); ++a) {
        result[a] = y(a, ylm_mode_index(mode));
      }
      return result;
    };
  }

  // Integrals over the sphere of products of two functions with modes up to
  // L are computed exactly by the quadrature of the mesh with l_max = L (see
  // ylm_quadrature_is_exact), and the functions are represented exactly on it
  static Mesh<2> integration_mesh(const Mesh<2>& source,
                                  const Mesh<2>& target) {
    return spherical_surface_mesh(std::max(l_max(source), l_max(target)));
  }

  static DataVector integration_weights(const Mesh<2>& mesh) {
    return spherical_surface_weights(l_max(mesh));
  }

  static bool quadrature_is_exact(const Mesh<2>& source,
                                  const Mesh<2>& target) {
    return ylm_quadrature_is_exact(l_max(source), l_max(target));
  }
};

// 3D spherical-shell meshes: a radial dimension with the basis `I1Basis`
// (Legendre or Chebyshev) and the given quadrature, and SphericalHarmonic
// angular dimensions, see bases::spherical_shell
template <Basis I1Basis>
class SphericalShell {
 public:
  static constexpr size_t dim = 3;
  // The basis function Phi_i(r) Y_lm(theta, phi) as (i, l, m)
  using Mode = std::tuple<size_t, size_t, int>;

  explicit SphericalShell(const Quadrature radial_quadrature)
      : radial_quadrature_(radial_quadrature) {}

  Mesh<3> mesh(const size_t num_radial_points, const size_t l_max) const {
    return Mesh<3>{
        {{num_radial_points, l_max + 1, 2 * l_max + 1}},
        bases::spherical_shell<I1Basis>,
        {{radial_quadrature_, Quadrature::Gauss, Quadrature::Equiangular}}};
  }

  // Hand-picked pairs that refine, coarsen or keep the radial and angular
  // resolution independently, plus random pairs
  template <typename Generator>
  std::vector<std::pair<Mesh<3>, Mesh<3>>> mesh_pairs(
      const gsl::not_null<Generator*> generator,
      const bool target_at_least_as_fine) const {
    const size_t min_n = limits::min(I1Basis, radial_quadrature_);
    const size_t min_l = limits::min_spherical_harmonic_mode;
    std::vector<std::pair<Mesh<3>, Mesh<3>>> result{};
    const auto add = [&result, &target_at_least_as_fine, this](
                         const size_t source_n, const size_t source_l,
                         const size_t target_n, const size_t target_l) {
      if (not target_at_least_as_fine or
          (target_n >= source_n and target_l >= source_l)) {
        result.emplace_back(mesh(source_n, source_l), mesh(target_n, target_l));
      }
    };
    // Hand-picked pairs
    for (const size_t target_n : {min_n, 4_st, 6_st}) {
      for (const size_t target_l : {min_l, 4_st, 6_st}) {
        add(4, 4, target_n, target_l);
      }
    }
    // Random pairs
    const auto random = [&generator](const size_t min, const size_t max) {
      return std::uniform_int_distribution<size_t>(min, max)(*generator);
    };
    for (size_t i = 0; i < number_of_random_mesh_pairs; ++i) {
      const size_t source_n = random(min_n, max_tested_radial_extent_shell);
      const size_t source_l = random(min_l, max_tested_l_shell);
      add(source_n, source_l,
          random(target_at_least_as_fine ? source_n : min_n,
                 max_tested_radial_extent_shell),
          random(target_at_least_as_fine ? source_l : min_l,
                 max_tested_l_shell));
    }
    return result;
  }

  // At each radial grid point a random linear combination of the Y_lm (see
  // SphericalSurface::random_data)
  template <typename Generator>
  DataVector random_data(const Mesh<3>& mesh,
                         const gsl::not_null<Generator*> generator) const {
    return random_ylm_data(l_max(mesh), mesh.extents(0), generator);
  }

  // Barycentric interpolation in the radial dimension and interpolation of the
  // Y_lm in the angular dimensions
  static DataVector interpolate(const DataVector& data, const Mesh<3>& source,
                                const Mesh<3>& target) {
    const DataVector radially_interpolated = apply_radial_matrix(
        interpolation_matrix(source.slice_through(0),
                             collocation_points(target.slice_through(0))),
        data);
    return interpolate_ylm(radially_interpolated, l_max(source), l_max(target),
                           target.extents(0));
  }

  static std::vector<Mode> modes(const Mesh<3>& mesh) {
    std::vector<Mode> result{};
    for (const auto& [l, m] : ylm_modes(l_max(mesh))) {
      for (size_t i = 0; i < mesh.extents(0); ++i) {
        result.emplace_back(i, l, m);
      }
    }
    return result;
  }

  static bool represents(const Mesh<3>& mesh, const Mode& mode) {
    return std::get<0>(mode) < mesh.extents(0) and
           std::get<1>(mode) <= l_max(mesh);
  }

  static auto basis_functions(const Mesh<3>& mesh) {
    return [r = collocation_points(mesh.slice_through(0)),
            &y = ylm_values(l_max(mesh))](const Mode& mode) {
      const DataVector radial =
          compute_basis_function_value<I1Basis>(std::get<0>(mode), r);
      const size_t k = ylm_mode_index({std::get<1>(mode), std::get<2>(mode)});
      DataVector result(r.size() * y.rows());
      for (size_t a = 0; a < y.rows(); ++a) {
        for (size_t i = 0; i < r.size(); ++i) {
          result[i + r.size() * a] = radial[i] * y(a, k);
        }
      }
      return result;
    };
  }

  // Gauss quadrature in the radial dimension (see TensorProduct) and the
  // sphere mesh in the angular dimensions (see SphericalSurface)
  static Mesh<3> integration_mesh(const Mesh<3>& source,
                                  const Mesh<3>& target) {
    return Mesh<3>{
        {{std::max(source.extents(0), target.extents(0)),
          std::max(source.extents(1), target.extents(1)),
          std::max(source.extents(2), target.extents(2))}},
        bases::spherical_shell<I1Basis>,
        {{Quadrature::Gauss, Quadrature::Gauss, Quadrature::Equiangular}}};
  }

  static DataVector integration_weights(const Mesh<3>& mesh) {
    const DataVector radial_weights =
        compute_collocation_points_and_weights<I1Basis, Quadrature::Gauss>(
            mesh.extents(0))
            .second;
    const DataVector angular_weights = spherical_surface_weights(l_max(mesh));
    DataVector weights(mesh.number_of_grid_points());
    for (size_t a = 0; a < angular_weights.size(); ++a) {
      for (size_t i = 0; i < radial_weights.size(); ++i) {
        weights[i + radial_weights.size() * a] =
            radial_weights[i] * angular_weights[a];
      }
    }
    return weights;
  }

  bool quadrature_is_exact(const Mesh<3>& source, const Mesh<3>& target) const {
    return polynomial_quadrature_is_exact(radial_quadrature_, target.extents(0),
                                          source.extents(0) - 1) and
           ylm_quadrature_is_exact(l_max(source), l_max(target));
  }

 private:
  Quadrature radial_quadrature_;
};

// ---------------------------------------------------------------------------
// ZernikeB2 disk meshes
// ---------------------------------------------------------------------------

// The basis function R_n^m(r) cos(m phi) (s = 0) or R_n^m(r) sin(m phi)
// (s = 1) on a disk, as (n, m, s), where R_n^m are the Zernike radial
// polynomials
using DiskMode = std::array<size_t, 3>;

Mesh<2> disk_mesh(const size_t num_radial_points,
                  const size_t num_angular_points) {
  return Mesh<2>{{{num_radial_points, num_angular_points}},
                 bases::disk,
                 {{Quadrature::GaussRadauUpper, Quadrature::Equiangular}}};
}

// The highest radial and angular modes of a disk with N_r radial and
// N_phi = 2 M + 1 angular points: 2 N_r - 2 and M
size_t max_radial_mode(const Mesh<2>& disk) { return 2 * disk.extents(0) - 2; }
size_t max_angular_mode(const Mesh<2>& disk) { return disk.extents(1) / 2; }

// All disk meshes with up to `max_num_radial_points` radial points, with every
// odd number of angular points 2 M + 1 that is valid (M <= 2 N_r - 2)
std::vector<Mesh<2>> disk_meshes(const size_t max_num_radial_points) {
  std::vector<Mesh<2>> result{};
  for (size_t num_radial_points = 1; num_radial_points <= max_num_radial_points;
       ++num_radial_points) {
    for (size_t m = 0; m <= 2 * num_radial_points - 2; ++m) {
      result.push_back(disk_mesh(num_radial_points, 2 * m + 1));
    }
  }
  return result;
}

// The modes a disk represents: m <= M and n = m, m + 2, ... <= 2 N_r - 2
std::vector<DiskMode> disk_modes(const Mesh<2>& disk) {
  std::vector<DiskMode> result{};
  for (size_t m = 0; m <= max_angular_mode(disk); ++m) {
    for (size_t n = m; n <= max_radial_mode(disk); n += 2) {
      result.push_back({{n, m, 0}});
      if (m > 0) {
        result.push_back({{n, m, 1}});
      }
    }
  }
  return result;
}

bool disk_represents(const Mesh<2>& disk, const DiskMode& mode) {
  return mode[0] <= max_radial_mode(disk) and mode[1] <= max_angular_mode(disk);
}

// Evaluates the basis function of a mode at the collocation points of a
// disk. The basis functions are computed from the Zernike radial polynomials
// and trigonometric functions, independently of the matrices the projection
// uses.
//
// This is a named class rather than a lambda because lambdas in templates
// capture it: a lambda in a non-template function has no linkage, so GCC
// warns about the capture (-Wsubobject-linkage) when compiling with nvcc.
class DiskBasisFunctions {
 public:
  explicit DiskBasisFunctions(const Mesh<2>& disk)
      : x_(logical_coordinates(disk)) {}

  DataVector operator()(const DiskMode& mode) const {
    const DataVector m_phi = static_cast<double>(mode[1]) * get<1>(x_);
    return DataVector{
        compute_basis_function_value<Basis::ZernikeB2>(mode[0], mode[1],
                                                       get<0>(x_)) *
        (mode[2] == 0 ? DataVector{cos(m_phi)} : DataVector{sin(m_phi)})};
  }

 private:
  tnsr::I<DataVector, 2, Frame::ElementLogical> x_;
};

// A function that evaluates the basis function of a mode at the collocation
// points of `disk` (see DiskBasisFunctions)
DiskBasisFunctions disk_basis_functions(const Mesh<2>& disk) {
  return DiskBasisFunctions{disk};
}

// The quadrature weights of `disk` for the integral over the disk
DataVector disk_weights(const Mesh<2>& disk) {
  const DataVector radial_weights =
      compute_collocation_points_and_weights<Basis::ZernikeB2,
                                             Quadrature::GaussRadauUpper>(
          disk.extents(0))
          .second;
  const double angular_weight =
      2.0 * std::numbers::pi / static_cast<double>(disk.extents(1));
  DataVector weights(disk.number_of_grid_points());
  for (size_t j = 0; j < disk.extents(1); ++j) {
    for (size_t i = 0; i < disk.extents(0); ++i) {
      weights[i + disk.extents(0) * j] = radial_weights[i] * angular_weight;
    }
  }
  return weights;
}

// The matrix that interpolates functions represented on `source` (see
// disk_modes) from its collocation points to those of `target` (see
// modal_interpolation_matrix). The quadrature of `source` integrates products
// of two of these functions exactly.
const Matrix& disk_interpolation_matrix(const Mesh<2>& source,
                                        const Mesh<2>& target) {
  static std::map<std::array<size_t, 4>, Matrix> cache{};
  const std::array<size_t, 4> key{{source.extents(0), source.extents(1),
                                   target.extents(0), target.extents(1)}};
  auto it = cache.find(key);
  if (it == cache.end()) {
    it = cache
             .emplace(key,
                      modal_interpolation_matrix(
                          disk_modes(source), disk_basis_functions(source),
                          disk_weights(source), disk_basis_functions(target),
                          target.number_of_grid_points()))
             .first;
  }
  return it->second;
}

// A random linear combination of the modes of `disk` at its collocation
// points, for each of `num_disks` disks stored one after the other
template <typename Generator>
DataVector random_disk_data(const Mesh<2>& disk, const size_t num_disks,
                            const gsl::not_null<Generator*> generator) {
  return random_modal_data(disk_modes(disk), disk_basis_functions(disk),
                           disk.number_of_grid_points(), num_disks, generator);
}

// A random disk with up to `max_num_radial_points` radial points, with at
// least as many radial and angular points as `coarsest` if given
template <typename Generator>
Mesh<2> random_disk(const size_t max_num_radial_points,
                    const std::optional<Mesh<2>>& coarsest,
                    const gsl::not_null<Generator*> generator) {
  const auto random = [&generator](const size_t min, const size_t max) {
    return std::uniform_int_distribution<size_t>(min, max)(*generator);
  };
  const size_t num_radial_points = random(
      coarsest.has_value() ? coarsest->extents(0) : 1, max_num_radial_points);
  const size_t m =
      random(coarsest.has_value() ? max_angular_mode(*coarsest) : 0,
             2 * num_radial_points - 2);
  return disk_mesh(num_radial_points, 2 * m + 1);
}

// Whether the quadrature of `target` integrates every function represented on
// `source` exactly. Only the m = 0 modes contribute to the integral: the
// radial quadrature with N points integrates R_n^0(r) r for n <= 4 N - 4
// exactly, and the angular quadrature with N_phi points integrates the
// harmonics up to N_phi - 1 exactly.
bool disk_quadrature_is_exact(const Mesh<2>& source, const Mesh<2>& target) {
  return max_radial_mode(source) <= 2 * max_radial_mode(target) and
         max_angular_mode(source) <= target.extents(1) - 1;
}

// All disks with up to this number of radial points are tested in pairs
constexpr size_t max_all_pairs_radial_extent_disk = 4;
// Largest number of radial points of randomly chosen disks
constexpr size_t max_random_radial_extent_disk = 8;
constexpr size_t max_radial_extent_full_cylinder = 5;
constexpr size_t max_third_extent_full_cylinder = 7;

// 2D ZernikeB2 disk meshes, see bases::disk
class Disk {
 public:
  static constexpr size_t dim = 2;
  using Mode = DiskMode;

  // All pairs of disks with up to max_all_pairs_radial_extent_disk radial
  // points, plus random pairs of larger disks
  template <typename Generator>
  static std::vector<std::pair<Mesh<2>, Mesh<2>>> mesh_pairs(
      const gsl::not_null<Generator*> generator,
      const bool target_at_least_as_fine) {
    std::vector<std::pair<Mesh<2>, Mesh<2>>> result{};
    const auto meshes = disk_meshes(max_all_pairs_radial_extent_disk);
    for (const auto& source : meshes) {
      for (const auto& target : meshes) {
        if (not target_at_least_as_fine or
            is_at_least_as_fine(target, source)) {
          result.emplace_back(source, target);
        }
      }
    }
    for (size_t i = 0; i < number_of_random_mesh_pairs; ++i) {
      const auto source =
          random_disk(max_random_radial_extent_disk, std::nullopt, generator);
      result.emplace_back(
          source,
          random_disk(max_random_radial_extent_disk,
                      target_at_least_as_fine ? std::optional<Mesh<2>>{source}
                                              : std::nullopt,
                      generator));
    }
    return result;
  }

  // Not every set of values at the grid points is representable on the disk,
  // so this is a random linear combination of the modes.
  template <typename Generator>
  static DataVector random_data(const Mesh<2>& mesh,
                                const gsl::not_null<Generator*> generator) {
    return random_disk_data(mesh, 1, generator);
  }

  static DataVector interpolate(const DataVector& data, const Mesh<2>& source,
                                const Mesh<2>& target) {
    return apply_fast_and_slow_matrices(
        disk_interpolation_matrix(source, target), data, Matrix(1, 1, 1.0));
  }

  static std::vector<Mode> modes(const Mesh<2>& mesh) {
    return disk_modes(mesh);
  }

  static bool represents(const Mesh<2>& mesh, const Mode& mode) {
    return disk_represents(mesh, mode);
  }

  static auto basis_functions(const Mesh<2>& mesh) {
    return disk_basis_functions(mesh);
  }

  // Integrals over the disk of products of two functions represented on a
  // disk are computed exactly by its quadrature, and the functions are
  // represented exactly on the disk with the larger extents
  static Mesh<2> integration_mesh(const Mesh<2>& source,
                                  const Mesh<2>& target) {
    return disk_mesh(std::max(source.extents(0), target.extents(0)),
                     std::max(source.extents(1), target.extents(1)));
  }

  static DataVector integration_weights(const Mesh<2>& mesh) {
    return disk_weights(mesh);
  }

  static bool quadrature_is_exact(const Mesh<2>& source,
                                  const Mesh<2>& target) {
    return disk_quadrature_is_exact(source, target);
  }
};

// 3D ZernikeB2 full-cylinder meshes: a disk times a third dimension with the
// basis `I1Basis` and the given quadrature, see bases::full_cylinder
template <Basis I1Basis>
class FullCylinder {
 public:
  static constexpr size_t dim = 3;
  // The basis function (see DiskMode) times Phi_k(z) as (n, m, s, k)
  using Mode = std::array<size_t, 4>;

  explicit FullCylinder(const Quadrature third_quadrature)
      : third_quadrature_(third_quadrature) {}

  Mesh<3> mesh(const Mesh<2>& disk, const size_t num_third_points) const {
    return Mesh<3>{{{disk.extents(0), disk.extents(1), num_third_points}},
                   bases::full_cylinder<I1Basis>,
                   {{Quadrature::GaussRadauUpper, Quadrature::Equiangular,
                     third_quadrature_}}};
  }

  static Mesh<2> disk(const Mesh<3>& mesh) { return mesh.slice_through(0, 1); }

  // Hand-picked pairs that refine, coarsen or keep the disk and the third
  // dimension independently, plus random pairs
  template <typename Generator>
  std::vector<std::pair<Mesh<3>, Mesh<3>>> mesh_pairs(
      const gsl::not_null<Generator*> generator,
      const bool target_at_least_as_fine) const {
    const size_t min_third = limits::min(I1Basis, third_quadrature_);
    std::vector<std::pair<Mesh<3>, Mesh<3>>> result{};
    const auto add = [&](const Mesh<3>& source, const Mesh<3>& target) {
      if (not target_at_least_as_fine or is_at_least_as_fine(target, source)) {
        result.emplace_back(source, target);
      }
    };
    // Hand-picked pairs
    const Mesh<3> source = mesh(disk_mesh(3, 9), 3);
    for (const auto& target_disk :
         {disk_mesh(2, 5), disk_mesh(3, 9), disk_mesh(4, 13)}) {
      for (const size_t target_third : {min_third, 3_st, 5_st}) {
        add(source, mesh(target_disk, target_third));
      }
    }
    // Random pairs
    const auto random = [&generator](const size_t min, const size_t max) {
      return std::uniform_int_distribution<size_t>(min, max)(*generator);
    };
    for (size_t i = 0; i < number_of_random_mesh_pairs; ++i) {
      const Mesh<2> source_disk =
          random_disk(max_radial_extent_full_cylinder, std::nullopt, generator);
      const size_t source_third =
          random(min_third, max_third_extent_full_cylinder);
      add(mesh(source_disk, source_third),
          mesh(random_disk(max_radial_extent_full_cylinder,
                           target_at_least_as_fine
                               ? std::optional<Mesh<2>>{source_disk}
                               : std::nullopt,
                           generator),
               random(target_at_least_as_fine ? source_third : min_third,
                      max_third_extent_full_cylinder)));
    }
    return result;
  }

  // At each point of the third dimension a random linear combination of the
  // modes of the disk (see Disk::random_data)
  template <typename Generator>
  static DataVector random_data(const Mesh<3>& mesh,
                                const gsl::not_null<Generator*> generator) {
    return random_disk_data(disk(mesh), mesh.extents(2), generator);
  }

  // Interpolation of the modes of the disk (see Disk) and barycentric
  // interpolation in the third dimension
  static DataVector interpolate(const DataVector& data, const Mesh<3>& source,
                                const Mesh<3>& target) {
    return apply_fast_and_slow_matrices(
        disk_interpolation_matrix(disk(source), disk(target)), data,
        interpolation_matrix(source.slice_through(2),
                             collocation_points(target.slice_through(2))));
  }

  static std::vector<Mode> modes(const Mesh<3>& mesh) {
    std::vector<Mode> result{};
    for (size_t k = 0; k < mesh.extents(2); ++k) {
      for (const auto& [n, m, s] : disk_modes(disk(mesh))) {
        result.push_back({{n, m, s, k}});
      }
    }
    return result;
  }

  static bool represents(const Mesh<3>& mesh, const Mode& mode) {
    return disk_represents(disk(mesh), {{mode[0], mode[1], mode[2]}}) and
           mode[3] < mesh.extents(2);
  }

  static auto basis_functions(const Mesh<3>& mesh) {
    return [disk_basis_functions = disk_basis_functions(disk(mesh)),
            z = collocation_points(mesh.slice_through(2))](const Mode& mode) {
      const DataVector disk_values =
          disk_basis_functions({{mode[0], mode[1], mode[2]}});
      const DataVector z_values =
          compute_basis_function_value<I1Basis>(mode[3], z);
      DataVector result(disk_values.size() * z_values.size());
      for (size_t k = 0; k < z_values.size(); ++k) {
        for (size_t a = 0; a < disk_values.size(); ++a) {
          result[a + disk_values.size() * k] = disk_values[a] * z_values[k];
        }
      }
      return result;
    };
  }

  // The disk with the larger extents (see Disk) and Gauss quadrature in the
  // third dimension (see TensorProduct)
  static Mesh<3> integration_mesh(const Mesh<3>& source,
                                  const Mesh<3>& target) {
    return Mesh<3>{{{std::max(source.extents(0), target.extents(0)),
                     std::max(source.extents(1), target.extents(1)),
                     std::max(source.extents(2), target.extents(2))}},
                   bases::full_cylinder<I1Basis>,
                   {{Quadrature::GaussRadauUpper, Quadrature::Equiangular,
                     Quadrature::Gauss}}};
  }

  static DataVector integration_weights(const Mesh<3>& mesh) {
    const DataVector weights_disk = disk_weights(disk(mesh));
    const DataVector weights_z =
        compute_collocation_points_and_weights<I1Basis, Quadrature::Gauss>(
            mesh.extents(2))
            .second;
    DataVector weights(mesh.number_of_grid_points());
    for (size_t k = 0; k < weights_z.size(); ++k) {
      for (size_t a = 0; a < weights_disk.size(); ++a) {
        weights[a + weights_disk.size() * k] = weights_disk[a] * weights_z[k];
      }
    }
    return weights;
  }

  bool quadrature_is_exact(const Mesh<3>& source, const Mesh<3>& target) const {
    return disk_quadrature_is_exact(disk(source), disk(target)) and
           polynomial_quadrature_is_exact(third_quadrature_, target.extents(2),
                                          source.extents(2) - 1);
  }

 private:
  Quadrature third_quadrature_;
};

// ---------------------------------------------------------------------------
// ZernikeB3 full-sphere (ball) meshes
// ---------------------------------------------------------------------------

// The basis function R_n^l(r) Y_lm(theta, phi) on a ball, as (n, l, m), where
// R_n^l are the Zernike radial polynomials and Y_lm the real spherical
// harmonics (see ylm_values)
using BallMode = std::tuple<size_t, size_t, int>;

// Balls with up to this number of radial points are tested, all pairs of them
// up to max_all_pairs_radial_extent_ball
constexpr size_t max_tested_radial_extent_ball = 8;
constexpr size_t max_all_pairs_radial_extent_ball = 7;

// The ball with N_r radial points, and 2 N_r - 1 colatitudinal and 4 N_r - 3
// longitudinal points (as required by IsValidDgMesh)
Mesh<3> ball_mesh(const size_t num_radial_points) {
  return Mesh<3>{{{num_radial_points, 2 * num_radial_points - 1,
                   4 * num_radial_points - 3}},
                 bases::full_sphere,
                 {{Quadrature::GaussRadauUpper, Quadrature::Gauss,
                   Quadrature::Equiangular}}};
}

// The highest radial and angular mode of a ball with N_r radial points,
// L = 2 N_r - 2, so the angular points are those of the spherical-surface mesh
// with l_max = L
size_t max_ball_mode(const Mesh<3>& ball) { return 2 * ball.extents(0) - 2; }

static_assert(2 * max_tested_radial_extent_ball - 2 <= max_tested_l_surface,
              "ylm_values must provide the spherical harmonics of the balls");

// The modes a ball represents: l <= L, |m| <= l and n = l, l + 2, ... <= L
std::vector<BallMode> ball_modes(const Mesh<3>& ball) {
  std::vector<BallMode> result{};
  for (const auto& [l, m] : ylm_modes(max_ball_mode(ball))) {
    for (size_t n = l; n <= max_ball_mode(ball); n += 2) {
      result.emplace_back(n, l, m);
    }
  }
  return result;
}

// The modes of the largest tested ball, which include the modes of all tested
// balls
const std::vector<BallMode>& all_ball_modes() {
  static const std::vector<BallMode> modes =
      ball_modes(ball_mesh(max_tested_radial_extent_ball));
  return modes;
}

// The index of `mode` in all_ball_modes()
size_t ball_mode_index(const BallMode& mode) {
  static const std::map<BallMode, size_t> indices = [] {
    std::map<BallMode, size_t> result{};
    for (size_t k = 0; k < all_ball_modes().size(); ++k) {
      result.emplace(all_ball_modes()[k], k);
    }
    return result;
  }();
  return indices.at(mode);
}

// The values of all_ball_modes() at the collocation points of `ball`, one
// column per mode. The basis functions are computed from the Zernike radial
// polynomials and the spherical harmonics of ylm_values, independently of the
// matrices and the Spherepack transforms the projection uses.
const Matrix& ball_mode_values(const Mesh<3>& ball) {
  static std::map<size_t, Matrix> cache{};
  auto it = cache.find(ball.extents(0));
  if (it == cache.end()) {
    const DataVector xi = collocation_points(ball.slice_through(0));
    const Matrix& y = ylm_values(max_ball_mode(ball));
    Matrix values(ball.number_of_grid_points(), all_ball_modes().size());
    for (size_t k = 0; k < all_ball_modes().size(); ++k) {
      const auto& [n, l, m] = all_ball_modes()[k];
      const DataVector radial =
          compute_basis_function_value<Basis::ZernikeB3>(n, l, xi);
      const size_t ylm_index = ylm_mode_index({l, m});
      for (size_t a = 0; a < y.rows(); ++a) {
        for (size_t i = 0; i < xi.size(); ++i) {
          values(i + xi.size() * a, k) = radial[i] * y(a, ylm_index);
        }
      }
    }
    it = cache.emplace(ball.extents(0), std::move(values)).first;
  }
  return it->second;
}

// Evaluates the basis function of a mode at the collocation points of a ball.
//
// This is a named class rather than a lambda for the same reason as
// DiskBasisFunctions.
class BallBasisFunctions {
 public:
  explicit BallBasisFunctions(const Mesh<3>& ball)
      : values_(&ball_mode_values(ball)) {}

  DataVector operator()(const BallMode& mode) const {
    const size_t k = ball_mode_index(mode);
    DataVector result(values_->rows());
    for (size_t a = 0; a < values_->rows(); ++a) {
      result[a] = (*values_)(a, k);
    }
    return result;
  }

 private:
  // Points into the cache of ball_mode_values, which outlives this object
  const Matrix* values_;
};

// A function that evaluates the basis function of a mode at the collocation
// points of `ball` (see BallBasisFunctions)
BallBasisFunctions ball_basis_functions(const Mesh<3>& ball) {
  return BallBasisFunctions{ball};
}

// The quadrature weights of `ball` for the integral over the ball
DataVector ball_weights(const Mesh<3>& ball) {
  const DataVector radial_weights =
      compute_collocation_points_and_weights<Basis::ZernikeB3,
                                             Quadrature::GaussRadauUpper>(
          ball.extents(0))
          .second;
  const DataVector angular_weights =
      spherical_surface_weights(max_ball_mode(ball));
  DataVector weights(ball.number_of_grid_points());
  for (size_t a = 0; a < angular_weights.size(); ++a) {
    for (size_t i = 0; i < radial_weights.size(); ++i) {
      weights[i + radial_weights.size() * a] =
          radial_weights[i] * angular_weights[a];
    }
  }
  return weights;
}

// The matrix that computes the coefficients of all_ball_modes() of a function
// represented on `ball` (see ball_modes) from its values at the collocation
// points, with the quadrature of `ball`. This is exact, because the quadrature
// integrates products of two of these functions exactly. The rows of the modes
// the ball doesn't represent are zero.
const Matrix& ball_analysis_matrix(const Mesh<3>& ball) {
  static std::map<size_t, Matrix> cache{};
  auto it = cache.find(ball.extents(0));
  if (it == cache.end()) {
    const Matrix& values = ball_mode_values(ball);
    const DataVector weights = ball_weights(ball);
    Matrix analysis(all_ball_modes().size(), ball.number_of_grid_points(), 0.0);
    for (const auto& mode : ball_modes(ball)) {
      const size_t k = ball_mode_index(mode);
      double norm_squared = 0.0;
      for (size_t b = 0; b < weights.size(); ++b) {
        norm_squared += weights[b] * square(values(b, k));
      }
      for (size_t b = 0; b < weights.size(); ++b) {
        analysis(k, b) = weights[b] * values(b, k) / norm_squared;
      }
    }
    it = cache.emplace(ball.extents(0), std::move(analysis)).first;
  }
  return it->second;
}

// 3D ZernikeB3 full-sphere (ball) meshes, see bases::full_sphere
class FullSphere {
 public:
  static constexpr size_t dim = 3;
  using Mode = BallMode;

  // All pairs of balls with up to max_all_pairs_radial_extent_ball radial
  // points, plus the pairs of every ball up to max_tested_radial_extent_ball
  // radial points with the smallest ball and with the balls next to it
  template <typename Generator>
  static std::vector<std::pair<Mesh<3>, Mesh<3>>> mesh_pairs(
      const gsl::not_null<Generator*> /*generator*/,
      const bool target_at_least_as_fine) {
    std::vector<std::pair<Mesh<3>, Mesh<3>>> result{};
    const size_t min_extent =
        limits::min(Basis::ZernikeB3, Quadrature::GaussRadauUpper);
    for (size_t source = min_extent; source <= max_tested_radial_extent_ball;
         ++source) {
      for (size_t target = min_extent; target <= max_tested_radial_extent_ball;
           ++target) {
        // (Pairs with the largest ball are expensive, since projecting its
        // many modes dominates the run time of the test.)
        const bool is_tested = (source <= max_all_pairs_radial_extent_ball and
                                target <= max_all_pairs_radial_extent_ball) or
                               source == min_extent or target == min_extent or
                               (target + 1 >= source and target <= source + 1);
        if (is_tested and (not target_at_least_as_fine or target >= source)) {
          result.emplace_back(ball_mesh(source), ball_mesh(target));
        }
      }
    }
    return result;
  }

  // Not every set of values at the grid points is representable on the ball,
  // so this is a random linear combination of the modes.
  template <typename Generator>
  static DataVector random_data(const Mesh<3>& mesh,
                                const gsl::not_null<Generator*> generator) {
    std::uniform_real_distribution<double> dist(-1.0, 1.0);
    const auto modes = ball_modes(mesh);
    const auto random_coefficients = make_with_random_values<DataVector>(
        generator, make_not_null(&dist), modes.size());
    DataVector coefficients(all_ball_modes().size(), 0.0);
    for (size_t k = 0; k < modes.size(); ++k) {
      coefficients[ball_mode_index(modes[k])] = random_coefficients[k];
    }
    return matrix_times_vector(ball_mode_values(mesh), coefficients);
  }

  // Computes the coefficients of the modes on `source`, and evaluates the
  // modes at the points of `target`
  static DataVector interpolate(const DataVector& data, const Mesh<3>& source,
                                const Mesh<3>& target) {
    return matrix_times_vector(
        ball_mode_values(target),
        matrix_times_vector(ball_analysis_matrix(source), data));
  }

  static std::vector<Mode> modes(const Mesh<3>& mesh) {
    return ball_modes(mesh);
  }

  static bool represents(const Mesh<3>& mesh, const Mode& mode) {
    return std::get<0>(mode) <= max_ball_mode(mesh);
  }

  static auto basis_functions(const Mesh<3>& mesh) {
    return ball_basis_functions(mesh);
  }

  // Integrals over the ball of products of two functions represented on a
  // ball are computed exactly by its quadrature, and the functions are
  // represented exactly on the ball with more points
  static Mesh<3> integration_mesh(const Mesh<3>& source,
                                  const Mesh<3>& target) {
    return ball_mesh(std::max(source.extents(0), target.extents(0)));
  }

  static DataVector integration_weights(const Mesh<3>& mesh) {
    return ball_weights(mesh);
  }

  // Only the l = 0 modes contribute to the integral, as for the disk (see
  // disk_quadrature_is_exact), and the angular quadrature integrates the
  // spherical harmonics with l <= 2 L exactly
  static bool quadrature_is_exact(const Mesh<3>& source,
                                  const Mesh<3>& target) {
    return max_ball_mode(source) <= 2 * max_ball_mode(target);
  }
};

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

// Monomials of degree (per dimension) up to that representable on both meshes
// are projected exactly.
template <size_t Dim, typename Generator>
void test_monomials_exact(const TensorProduct<Dim>& family,
                          const gsl::not_null<Generator*> generator) {
  INFO("Monomials are projected exactly");
  // The monomial prod_d x_d^{a_d} at the points `x`
  const auto monomial = [](const auto& x, const Index<Dim>& powers) {
    DataVector result(x.begin()->size(), 1.0);
    for (size_t d = 0; d < Dim; ++d) {
      result *= pow(x.get(d), powers[d]);
    }
    return result;
  };
  for (const auto& [source, target] : family.mesh_pairs(generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    std::array<size_t, Dim> num_common_modes{};
    for (size_t d = 0; d < Dim; ++d) {
      gsl::at(num_common_modes, d) =
          std::min(source.extents(d), target.extents(d));
    }
    // All monomials at once
    const auto x_source = logical_coordinates(source);
    const auto x_target = logical_coordinates(target);
    const auto powers = multi_indices(Index<Dim>{num_common_modes});
    check_stacked(p_project(family,
                            stack(source.number_of_grid_points(), powers,
                                  [&](const Index<Dim>& power) {
                                    return monomial(x_source, power);
                                  }),
                            source, target),
                  stack(target.number_of_grid_points(), powers,
                        [&](const Index<Dim>& power) {
                          return monomial(x_target, power);
                        }),
                  target.number_of_grid_points(), powers, 1.e-13);
  }
}

// Projecting data to a mesh with at least as many points in every dimension
// and back recovers the data. Projecting to a mesh that is coarser in some
// dimension and back does not (generically) recover the data.
template <typename Family, typename Generator>
void test_roundtrip(const Family& family,
                    const gsl::not_null<Generator*> generator) {
  INFO("Roundtrip projection");
  for (const auto& [source, target] : family.mesh_pairs(generator, true)) {
    CAPTURE(source);
    CAPTURE(target);
    const DataVector source_data = family.random_data(source, generator);
    const DataVector roundtrip_data = p_project(
        family, p_project(family, source_data, source, target), target, source);
    check_data(roundtrip_data, source_data, 1.e-12);
  }
  {
    INFO("Roundtrip through a coarser mesh loses information");
    for (const auto& [source, target] : family.mesh_pairs(generator, false)) {
      // (The only function on a mesh without modes, for odd functions in a
      // ZernikeB1 dimension with a single point, is zero.)
      if (is_at_least_as_fine(target, source) or family.modes(source).empty()) {
        continue;
      }
      CAPTURE(source);
      CAPTURE(target);
      const DataVector source_data = family.random_data(source, generator);
      const DataVector roundtrip_data =
          p_project(family, p_project(family, source_data, source, target),
                    target, source);
      CHECK(max(abs(roundtrip_data - source_data)) > 1.e-8);
    }
  }
}

// Projecting a basis function of the source mesh to the target mesh gives the
// basis function if the target mesh represents it, and zero otherwise.
template <typename Family, typename Generator>
void test_basis_functions(const Family& family,
                          const gsl::not_null<Generator*> generator) {
  INFO("Projection of basis functions");
  using Mode = typename Family::Mode;
  for (const auto& [source, target] : family.mesh_pairs(generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    // All basis functions of the source mesh at once
    const auto modes = family.modes(source);
    if (modes.empty()) {
      // Odd functions in a ZernikeB1 dimension with a single point
      continue;
    }
    const DataVector projected_data =
        p_project(family,
                  stack(source.number_of_grid_points(), modes,
                        family.basis_functions(source)),
                  source, target);
    const auto target_basis_functions = family.basis_functions(target);
    const DataVector expected_data =
        stack(target.number_of_grid_points(), modes, [&](const Mode& mode) {
          return family.represents(target, mode)
                     ? target_basis_functions(mode)
                     : DataVector(target.number_of_grid_points(), 0.0);
        });
    check_stacked(projected_data, expected_data, target.number_of_grid_points(),
                  modes, 1.e-13);
  }
}

// Projecting to a mesh with at least as many points in every dimension is the
// same as interpolating the source data to the target collocation points, since
// every function on the source mesh is represented exactly on the target mesh.
template <typename Family, typename Generator>
void test_prolongation_is_interpolation(
    const Family& family, const gsl::not_null<Generator*> generator) {
  INFO("Prolongation is interpolation");
  for (const auto& [source, target] : family.mesh_pairs(generator, true)) {
    CAPTURE(source);
    CAPTURE(target);
    const DataVector source_data = family.random_data(source, generator);
    check_data(p_project(family, source_data, source, target),
               family.interpolate(source_data, source, target), 1.e-12);
  }
}

// Projection keeps the weighted integral over the element (the integral for
// Legendre, Fourier and spherical harmonics), whether the target has more or
// fewer points than the source, because it keeps the lowest (constant) mode.
//
// As a control, interpolating to a coarser mesh does not (generically) keep the
// weighted integral. This only holds if the target quadrature cannot integrate
// the source functions exactly (see quadrature_is_exact). Otherwise
// interpolation also keeps the weighted integral.
template <typename Family, typename Generator>
void test_integral_is_conserved(const Family& family,
                                const gsl::not_null<Generator*> generator) {
  INFO("Weighted integral is conserved");
  constexpr size_t Dim = Family::dim;
  if (parity_of(family) == Parity::Odd) {
    // The projection keeps the integral because constants are represented on
    // every mesh, and the integral is the inner product with 1. Odd functions
    // (see parity_of) don't include constants, and their integral over the
    // symmetric domain vanishes anyway.
    return;
  }
  const Approx custom_approx = Approx::custom().epsilon(1.e-13).scale(1.0);
  for (const auto& [source, target] : family.mesh_pairs(generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    const auto integration_mesh = family.integration_mesh(source, target);
    const DataVector weights = family.integration_weights(integration_mesh);
    // Weighted integral of data on `mesh`, interpolated exactly to the
    // integration mesh
    const auto integral = [&](const DataVector& data, const Mesh<Dim>& mesh) {
      return sum(weights * family.interpolate(data, mesh, integration_mesh));
    };
    const DataVector source_data = family.random_data(source, generator);
    const double source_integral = integral(source_data, source);
    CHECK(integral(p_project(family, source_data, source, target), target) ==
          custom_approx(source_integral));
    if (not family.quadrature_is_exact(source, target)) {
      INFO("Interpolation to a coarser mesh does not conserve the integral");
      CHECK(std::abs(integral(family.interpolate(source_data, source, target),
                              target) -
                     source_integral) > 1.e-8);
    }
  }
}

// For Chebyshev, projecting to a coarser mesh does not (generically) keep the
// unweighted integral: it drops the modes T_k with N_t <= k < N_s in a
// Chebyshev dimension, and T_k has a nonzero integral for even k. (Dropping
// modes in the other dimensions keeps the unweighted integral.)
template <size_t Dim, typename Generator>
void test_chebyshev_unweighted_integral(
    const TensorProduct<Dim>& family,
    const gsl::not_null<Generator*> generator) {
  INFO("Chebyshev projection does not conserve the unweighted integral");
  for (const auto& [source, target] : family.mesh_pairs(generator, false)) {
    bool drops_even_mode = false;
    for (size_t d = 0; d < Dim; ++d) {
      if (gsl::at(family.bases(), d) != Basis::Chebyshev) {
        continue;
      }
      for (size_t k = target.extents(d); k < source.extents(d); ++k) {
        drops_even_mode = drops_even_mode or k % 2 == 0;
      }
    }
    if (not drops_even_mode or family.modes(source).empty()) {
      continue;
    }
    CAPTURE(source);
    CAPTURE(target);
    const DataVector source_data = family.random_data(source, generator);
    // The quadrature of each mesh computes the unweighted integral of the
    // polynomial represented by its data exactly
    CHECK(std::abs(definite_integral(
                       p_project(family, source_data, source, target), target) -
                   definite_integral(source_data, source)) > 1.e-8);
  }
}

// Projecting a Variables holding several tensors (as the AMR projectors do)
// gives the same result as projecting each tensor component on its own.
template <typename VarsTags, typename Family, typename Generator>
void test_variables_with_tags(const Family& family,
                              const gsl::not_null<Generator*> generator) {
  constexpr size_t Dim = Family::dim;
  using vars_tags = VarsTags;
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  for (const auto& [source, target] : family.mesh_pairs(generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    Variables<vars_tags> source_vars(source.number_of_grid_points());
    fill_with_random_values(make_not_null(&source_vars), generator,
                            make_not_null(&dist));
    const auto projected_vars = p_project(family, source_vars, source, target);
    REQUIRE(projected_vars.number_of_grid_points() ==
            target.number_of_grid_points());
    tmpl::for_each<vars_tags>([&](auto tag_v) {
      using tag = tmpl::type_from<decltype(tag_v)>;
      CAPTURE(db::tag_name<tag>());
      const auto& source_tensor = get<tag>(source_vars);
      const auto& projected_tensor = get<tag>(projected_vars);
      for (size_t i = 0; i < source_tensor.size(); ++i) {
        CAPTURE(i);
        // With a parity, components with an x index (the first component of
        // the vector) are odd, the others even
        const Parity component_parity = [&]() {
          if (parity_of(family) == Parity::Uninitialized) {
            return Parity::Uninitialized;
          }
          return std::is_same_v<tag, VectorVar<Dim>> and i == 0 ? Parity::Odd
                                                                : Parity::Even;
        }();
        CAPTURE(component_parity);
        check_data(projected_tensor[i],
                   Spectral::project(source_tensor[i], source, target,
                                     make_array<Dim>(SegmentSize::Full),
                                     make_array<Dim>(SegmentSize::Full), false,
                                     component_parity),
                   1.e-14);
      }
    });
  }
}

template <typename Family, typename Generator>
void test_variables(const Family& family,
                    const gsl::not_null<Generator*> generator) {
  constexpr size_t Dim = Family::dim;
  {
    INFO("Projection of Variables starting with an even component");
    test_variables_with_tags<tmpl::list<ScalarVar, VectorVar<Dim>>>(family,
                                                                    generator);
  }
  {
    // With a parity, the components then start with an empty run of even
    // components (see compute_parity_list)
    INFO("Projection of Variables starting with an odd component");
    test_variables_with_tags<tmpl::list<VectorVar<Dim>, ScalarVar>>(family,
                                                                    generator);
  }
}

// Projecting to the target and back to the source is a projection operator Q
// on the source space (onto the functions representable on both meshes), so
// applying it twice is the same as applying it once: Q Q f = Q f.
template <typename Family, typename Generator>
void test_idempotence(const Family& family,
                      const gsl::not_null<Generator*> generator) {
  INFO("Projection is idempotent");
  for (const auto& [source, target] : family.mesh_pairs(generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    const auto apply_q = [&family, &source, &target](const DataVector& data) {
      return p_project(family, p_project(family, data, source, target), target,
                       source);
    };
    const DataVector q_data = apply_q(family.random_data(source, generator));
    check_data(apply_q(q_data), q_data, 1.e-12);
  }
}

// The defining property of the (weighted) L2 projection P: the error f - P f is
// orthogonal to every function on the target mesh, i.e. to every basis
// function the target mesh represents. The weighted integrals are computed
// exactly on the integration mesh. Unlike a check with the quadrature of the
// source or target mesh, this also holds for GaussLobatto meshes, whose
// quadrature is not exact for these integrals.
template <typename Family, typename Generator>
void test_galerkin_orthogonality(const Family& family,
                                 const gsl::not_null<Generator*> generator) {
  INFO("Error is orthogonal to the target space");
  for (const auto& [source, target] : family.mesh_pairs(generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    const auto integration_mesh = family.integration_mesh(source, target);
    const DataVector weights = family.integration_weights(integration_mesh);
    const DataVector source_data = family.random_data(source, generator);
    const DataVector error =
        family.interpolate(source_data, source, integration_mesh) -
        family.interpolate(p_project(family, source_data, source, target),
                           target, integration_mesh);
    const auto basis_functions = family.basis_functions(integration_mesh);
    // Only the worst mode is reported
    double worst_inner_product = 0.0;
    typename Family::Mode worst_mode{};
    for (const auto& mode : family.modes(target)) {
      const double inner_product =
          std::abs(sum(weights * error * basis_functions(mode)));
      // A NaN inner product counts as the worst, so the check fails
      if (std::isnan(inner_product) or inner_product > worst_inner_product) {
        worst_inner_product = inner_product;
        worst_mode = mode;
      }
    }
    CAPTURE(worst_mode);
    CHECK(worst_inner_product <= 1.e-12);
  }
}

// Since P is an orthogonal projection, the exact (weighted) L2 norms satisfy
// ||f||^2 = ||P f||^2 + ||f - P f||^2, so ||P f|| <= ||f||, with equality
// when the target mesh has at least as many points as the source in every
// dimension.
template <typename Family, typename Generator>
void test_l2_norm(const Family& family,
                  const gsl::not_null<Generator*> generator) {
  INFO("L2 norm");
  const Approx custom_approx = Approx::custom().epsilon(1.e-12);
  for (const auto& [source, target] : family.mesh_pairs(generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    const auto integration_mesh = family.integration_mesh(source, target);
    const DataVector weights = family.integration_weights(integration_mesh);
    const auto norm_squared = [&weights](const DataVector& data) {
      return sum(weights * square(data));
    };
    const DataVector source_data = family.random_data(source, generator);
    const DataVector f =
        family.interpolate(source_data, source, integration_mesh);
    const DataVector projected_f =
        family.interpolate(p_project(family, source_data, source, target),
                           target, integration_mesh);
    const double f_norm_squared = norm_squared(f);
    const double projected_f_norm_squared = norm_squared(projected_f);
    CHECK(f_norm_squared == custom_approx(projected_f_norm_squared +
                                          norm_squared(f - projected_f)));
    CHECK(projected_f_norm_squared <= f_norm_squared * (1.0 + 1.e-12));
    if (is_at_least_as_fine(target, source)) {
      CHECK(projected_f_norm_squared == custom_approx(f_norm_squared));
    }
  }
}

// A massive quantity is a residual r_i = int f psi_i dV, where psi_i are the
// nodal basis functions of the mesh. Its p-restriction (from a mesh to one
// with at most as many points in every dimension) is the transpose of the
// prolongation in the opposite direction, which we check with the identity
// <R r, u> = <r, P u> (Euclidean inner products) for random r and u. Since the
// prolongation of a constant is the same constant, taking u = 1 shows that the
// restriction also keeps the sum of the residual, sum_i r_i = int f dV.
template <typename Family, typename Generator>
void test_massive_restriction(const Family& family,
                              const gsl::not_null<Generator*> generator) {
  INFO("Massive restriction");
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  // Swap the meshes of the pairs where the target is at least as fine, so the
  // target (coarse) has at most as many points as the source (fine).
  for (const auto& [coarse, fine] : family.mesh_pairs(generator, true)) {
    CAPTURE(fine);
    CAPTURE(coarse);
    const auto residual = make_with_random_values<DataVector>(
        generator, make_not_null(&dist), fine.number_of_grid_points());
    const DataVector coarse_data = family.random_data(coarse, generator);
    const DataVector restricted_residual =
        p_project(family, residual, fine, coarse, true);
    const DataVector prolonged_data =
        p_project(family, coarse_data, coarse, fine);
    // Scale of the inner products, by the Cauchy-Schwarz inequality
    const double scale =
        std::sqrt(sum(square(residual)) * sum(square(prolonged_data)));
    const Approx custom_approx = Approx::custom().epsilon(1.e-13).scale(scale);
    CHECK(sum(restricted_residual * coarse_data) ==
          custom_approx(sum(residual * prolonged_data)));
    // Constants are not odd, so the check of the sum doesn't apply to odd
    // functions (see parity_of)
    if (parity_of(family) != Parity::Odd) {
      CHECK(sum(restricted_residual) == Approx::custom().epsilon(1.e-13).scale(
                                            sum(abs(residual)))(sum(residual)));
    }
  }
}

template <typename Family, typename Generator>
void test_family(const Family& family,
                 const gsl::not_null<Generator*> generator) {
  CAPTURE(Family::dim);
  test_roundtrip(family, generator);
  test_basis_functions(family, generator);
  test_prolongation_is_interpolation(family, generator);
  test_variables(family, generator);
  test_integral_is_conserved(family, generator);
  test_idempotence(family, generator);
  test_galerkin_orthogonality(family, generator);
  test_l2_norm(family, generator);
  test_massive_restriction(family, generator);
}

template <size_t Dim, typename Generator>
void test_tensor_product(const TensorProduct<Dim>& family,
                         const gsl::not_null<Generator*> generator) {
  CAPTURE(family.bases());
  if (alg::none_of(family.bases(), [](const Basis basis) {
        return basis == Basis::Fourier or basis == Basis::ZernikeB1;
      })) {
    // Monomials are not periodic, and don't have a parity in x. The basis
    // function test checks that functions representable on both meshes are
    // projected exactly.
    test_monomials_exact(family, generator);
  }
  if (alg::any_of(family.bases(), [](const Basis basis) {
        return basis == Basis::Chebyshev;
      })) {
    test_chebyshev_unweighted_integral(family, generator);
  }
  test_family(family, generator);
}

// Meshes with the same basis in every dimension
template <typename Generator>
void test_hypercubes(const gsl::not_null<Generator*> generator) {
  for (const Basis basis :
       {Basis::Legendre, Basis::Chebyshev, Basis::Fourier}) {
    const std::vector<Quadrature> quadratures =
        basis == Basis::Fourier
            ? std::vector<Quadrature>{Quadrature::Equiangular}
            : std::vector<Quadrature>{Quadrature::Gauss,
                                      Quadrature::GaussLobatto};
    for (const auto quadrature : quadratures) {
      tmpl::for_each<tmpl::integral_list<size_t, 1, 2, 3>>([&](auto dim_v) {
        constexpr size_t Dim = tmpl::type_from<decltype(dim_v)>::value;
        test_tensor_product(TensorProduct<Dim>{make_array<Dim>(basis),
                                               make_array<Dim>(quadrature)},
                            generator);
      });
    }
  }
}

// Meshes with a Fourier angular dimension, see bases::annulus and
// bases::cylindrical_shell
template <Basis I1Basis, typename Generator>
void test_annulus_and_cylindrical_shell(
    const gsl::not_null<Generator*> generator) {
  for (const auto quadrature : {Quadrature::Gauss, Quadrature::GaussLobatto}) {
    test_tensor_product(
        TensorProduct<2>{bases::annulus<I1Basis>,
                         {{quadrature, Quadrature::Equiangular}}},
        generator);
    test_tensor_product(
        TensorProduct<3>{bases::cylindrical_shell<I1Basis>,
                         {{quadrature, Quadrature::Equiangular, quadrature}}},
        generator);
  }
}

// Meshes with Cartoon dimensions, see bases::cartoon_sphere and
// bases::cartoon_cylinder
template <Basis I1Basis, typename Generator>
void test_cartoon(const gsl::not_null<Generator*> generator) {
  for (const auto quadrature : {Quadrature::Gauss, Quadrature::GaussLobatto}) {
    test_tensor_product(
        TensorProduct<3>{bases::cartoon_sphere<I1Basis>,
                         {{quadrature, Quadrature::SphericalSymmetry,
                           Quadrature::SphericalSymmetry}}},
        generator);
    test_tensor_product(
        TensorProduct<3>{bases::cartoon_cylinder<I1Basis>,
                         {{quadrature, quadrature, Quadrature::AxialSymmetry}}},
        generator);
  }
}

// Meshes with a ZernikeB1 first dimension and Cartoon dimensions, see
// bases::cartoon_sphere_inner and bases::cartoon_cylinder_inner, for even and
// odd functions
template <typename Generator>
void test_cartoon_inner(const gsl::not_null<Generator*> generator) {
  CAPTURE(Basis::ZernikeB1);
  // Sanity checks of the reference radial functions and weights, which are
  // computed independently of the projection code
  for (size_t num_points = 1; num_points <= max_random_extent_3d;
       ++num_points) {
    CAPTURE(num_points);
    const auto [xi, weights] = compute_collocation_points_and_weights<
        Basis::ZernikeB1, Quadrature::GaussRadauUpper>(num_points);
    // The weights are those of the integral over r in [0, 1]
    CHECK(sum(weights) == approx(1.0));
    // The radial functions R_n^m with n <= 2 N - 2 and the same m are
    // orthogonal with the quadrature, since it integrates their products
    // exactly
    double max_error = 0.0;
    for (size_t m = 0; m < 2; ++m) {
      for (size_t n = m; n <= 2 * num_points - 2; n += 2) {
        const DataVector r_n =
            compute_basis_function_value<Basis::ZernikeB1>(n, m, xi);
        for (size_t n2 = m; n2 < n; n2 += 2) {
          const DataVector r_n2 =
              compute_basis_function_value<Basis::ZernikeB1>(n2, m, xi);
          max_error =
              std::max(max_error, std::abs(sum(weights * r_n * r_n2)) /
                                      std::sqrt(sum(weights * square(r_n)) *
                                                sum(weights * square(r_n2))));
        }
      }
    }
    CHECK(max_error < 1.e-13);
  }
  for (const auto parity : {Parity::Even, Parity::Odd}) {
    CAPTURE(parity);
    test_tensor_product(
        TensorProduct<3>{bases::cartoon_sphere_inner,
                         quadratures::cartoon_sphere_inner, parity},
        generator);
    for (const auto quadrature :
         {Quadrature::Gauss, Quadrature::GaussLobatto}) {
      test_tensor_product(
          TensorProduct<3>{bases::cartoon_cylinder_inner<Basis::Legendre>,
                           {{Quadrature::GaussRadauUpper, quadrature,
                             Quadrature::AxialSymmetry}},
                           parity},
          generator);
      test_tensor_product(
          TensorProduct<3>{bases::cartoon_cylinder_inner<Basis::Chebyshev>,
                           {{Quadrature::GaussRadauUpper, quadrature,
                             Quadrature::AxialSymmetry}},
                           parity},
          generator);
    }
  }
}

template <Basis I1Basis, typename Generator>
void test_spherical_shells(const gsl::not_null<Generator*> generator) {
  for (const auto radial_quadrature :
       {Quadrature::Gauss, Quadrature::GaussLobatto}) {
    CAPTURE(I1Basis);
    CAPTURE(radial_quadrature);
    test_family(SphericalShell<I1Basis>{radial_quadrature}, generator);
  }
}

template <typename Generator>
void test_spherical_harmonics(const gsl::not_null<Generator*> generator) {
  CAPTURE(Basis::SphericalHarmonic);
  // Sanity checks of the reference spherical harmonics and weights, which are
  // computed independently of the projection code
  for (size_t l_max = limits::min_spherical_harmonic_mode;
       l_max <= max_tested_l_surface; ++l_max) {
    CAPTURE(l_max);
    const DataVector weights = spherical_surface_weights(l_max);
    CHECK(sum(weights) == approx(4.0 * std::numbers::pi));
    // The Y_lm with l <= l_max are orthonormal with the quadrature, since it
    // integrates their products exactly
    const Matrix& y = ylm_values(l_max);
    const size_t num_modes = num_ylm_modes(l_max);
    Matrix weighted_y_modes(y.rows(), num_modes);
    for (size_t k = 0; k < num_modes; ++k) {
      for (size_t a = 0; a < y.rows(); ++a) {
        weighted_y_modes(a, k) = weights[a] * y(a, k);
      }
    }
    // gram = trans(y_modes) * weighted_y_modes, with y_modes the first
    // num_modes columns of y
    Matrix gram(num_modes, num_modes);
    dgemm_('T', 'N', num_modes, num_modes, y.rows(), 1.0, y.data(), y.spacing(),
           weighted_y_modes.data(), weighted_y_modes.spacing(), 0.0,
           gram.data(), gram.spacing());
    double max_error = 0.0;
    for (size_t k = 0; k < num_modes; ++k) {
      for (size_t k2 = 0; k2 < num_modes; ++k2) {
        max_error =
            std::max(max_error, std::abs(gram(k, k2) - (k == k2 ? 1.0 : 0.0)));
      }
    }
    CHECK(max_error < 1.e-13);
  }
  test_family(SphericalSurface{}, generator);
  test_spherical_shells<Basis::Legendre>(generator);
  test_spherical_shells<Basis::Chebyshev>(generator);
}
template <Basis I1Basis, typename Generator>
void test_full_cylinders(const gsl::not_null<Generator*> generator) {
  for (const auto quadrature : {Quadrature::Gauss, Quadrature::GaussLobatto}) {
    CAPTURE(I1Basis);
    CAPTURE(quadrature);
    test_family(FullCylinder<I1Basis>{quadrature}, generator);
  }
}

template <typename Generator>
void test_zernike_b2(const gsl::not_null<Generator*> generator) {
  CAPTURE(Basis::ZernikeB2);
  // Sanity checks of the reference basis functions and weights, which are
  // computed independently of the projection code
  for (size_t num_radial_points = 1;
       num_radial_points <= max_random_radial_extent_disk;
       ++num_radial_points) {
    const Mesh<2> disk =
        disk_mesh(num_radial_points, 4 * num_radial_points - 3);
    CAPTURE(disk);
    const DataVector weights = disk_weights(disk);
    CHECK(sum(weights) == approx(std::numbers::pi));
    // The modes are orthogonal with the quadrature, since it integrates their
    // products exactly
    const auto modes = disk_modes(disk);
    const auto basis_functions = disk_basis_functions(disk);
    Matrix values(disk.number_of_grid_points(), modes.size());
    Matrix weighted_values(disk.number_of_grid_points(), modes.size());
    for (size_t k = 0; k < modes.size(); ++k) {
      const DataVector values_k = basis_functions(modes[k]);
      for (size_t a = 0; a < values_k.size(); ++a) {
        values(a, k) = values_k[a];
        weighted_values(a, k) = weights[a] * values_k[a];
      }
    }
    const Matrix gram = blaze::trans(values) * weighted_values;
    double max_error = 0.0;
    for (size_t k = 0; k < modes.size(); ++k) {
      for (size_t l = 0; l < k; ++l) {
        max_error = std::max(max_error, std::abs(gram(k, l)) /
                                            std::sqrt(gram(k, k) * gram(l, l)));
      }
    }
    CHECK(max_error < 1.e-13);
  }
  test_family(Disk{}, generator);
  test_full_cylinders<Basis::Legendre>(generator);
  test_full_cylinders<Basis::Chebyshev>(generator);
}
template <typename Generator>
void test_zernike_b3(const gsl::not_null<Generator*> generator) {
  CAPTURE(Basis::ZernikeB3);
  // Sanity checks of the reference basis functions and weights, which are
  // computed independently of the projection code
  for (size_t num_radial_points =
           limits::min(Basis::ZernikeB3, Quadrature::GaussRadauUpper);
       num_radial_points <= max_tested_radial_extent_ball;
       ++num_radial_points) {
    const Mesh<3> ball = ball_mesh(num_radial_points);
    CAPTURE(ball);
    const DataVector weights = ball_weights(ball);
    CHECK(sum(weights) == approx(4.0 * std::numbers::pi / 3.0));
    // The radial basis functions R_n^l with the same l are orthogonal with
    // the radial quadrature, since it integrates their products exactly. With
    // the orthogonality of the Y_lm under the angular quadrature (checked for
    // the spherical-surface meshes), the modes are orthogonal.
    const auto [xi, radial_weights] = compute_collocation_points_and_weights<
        Basis::ZernikeB3, Quadrature::GaussRadauUpper>(num_radial_points);
    double max_error = 0.0;
    for (size_t l = 0; l <= max_ball_mode(ball); ++l) {
      for (size_t n = l; n <= max_ball_mode(ball); n += 2) {
        const DataVector r_n =
            compute_basis_function_value<Basis::ZernikeB3>(n, l, xi);
        for (size_t n2 = l; n2 < n; n2 += 2) {
          const DataVector r_n2 =
              compute_basis_function_value<Basis::ZernikeB3>(n2, l, xi);
          max_error = std::max(
              max_error, std::abs(sum(radial_weights * r_n * r_n2)) /
                             std::sqrt(sum(radial_weights * square(r_n)) *
                                       sum(radial_weights * square(r_n2))));
        }
      }
    }
    CHECK(max_error < 1.e-13);
  }
  test_family(FullSphere{}, generator);
}

// ---------------------------------------------------------------------------
// h-refinement: splitting a parent into children
// ---------------------------------------------------------------------------

// The logical coordinates of the points of the child mesh `target` in its
// parent: in a dimension that is split, the child with size LowerHalf
// (UpperHalf) covers [-1, 0] ([0, 1]) of the parent
template <size_t Dim>
tnsr::I<DataVector, Dim, Frame::ElementLogical> parent_logical_coordinates(
    const Mesh<Dim>& target, const std::array<SegmentSize, Dim>& target_sizes) {
  auto result = logical_coordinates(target);
  for (size_t d = 0; d < Dim; ++d) {
    if (gsl::at(target_sizes, d) == SegmentSize::LowerHalf) {
      result.get(d) = 0.5 * (result.get(d) - 1.0);
    } else if (gsl::at(target_sizes, d) == SegmentSize::UpperHalf) {
      result.get(d) = 0.5 * (result.get(d) + 1.0);
    }
  }
  return result;
}

// The segment sizes of all the children that splitting a parent in some of the
// dimensions `splittable_dims` (at least one) creates: LowerHalf or UpperHalf
// in each split dimension and Full in the others
template <size_t Dim>
std::vector<std::array<SegmentSize, Dim>> all_child_sizes(
    const std::vector<size_t>& splittable_dims) {
  std::vector<std::array<SegmentSize, Dim>> result{};
  size_t num_combinations = 1;
  for (size_t i = 0; i < splittable_dims.size(); ++i) {
    num_combinations *= 3;
  }
  // Each splittable dimension is Full (0), LowerHalf (1) or UpperHalf (2)
  for (size_t combination = 1; combination < num_combinations; ++combination) {
    auto sizes = make_array<Dim>(SegmentSize::Full);
    size_t remainder = combination;
    for (const size_t d : splittable_dims) {
      gsl::at(sizes, d) = remainder % 3 == 0   ? SegmentSize::Full
                          : remainder % 3 == 1 ? SegmentSize::LowerHalf
                                               : SegmentSize::UpperHalf;
      remainder /= 3;
    }
    result.push_back(sizes);
  }
  return result;
}

// All powers (a_0, ..., a_{K-1}) with a_0 + ... + a_{K-1} <= max_degree
template <size_t K>
std::vector<std::array<size_t, K>> powers_up_to_degree(
    const size_t max_degree) {
  std::vector<std::array<size_t, K>> result{};
  for (IndexIterator<K> k(Index<K>(max_degree + 1)); k; ++k) {
    size_t degree = 0;
    for (size_t d = 0; d < K; ++d) {
      degree += (*k)[d];
    }
    if (degree <= max_degree) {
      result.push_back((*k).indices());
    }
  }
  return result;
}

// Splitting the parent mesh `source` into the child mesh `target` (with
// segment sizes `target_sizes`) projects the functions `function(mode, x)`,
// where x are logical coordinates of the parent, exactly
template <size_t Dim, typename Mode, typename F>
void check_split_is_exact(const Mesh<Dim>& source, const Mesh<Dim>& target,
                          const std::array<SegmentSize, Dim>& target_sizes,
                          const std::vector<Mode>& modes, const F& function,
                          const Parity parity = Parity::Uninitialized) {
  CAPTURE(source);
  CAPTURE(target);
  CAPTURE(target_sizes);
  CAPTURE(parity);
  if (modes.empty()) {
    return;
  }
  const auto x_source = logical_coordinates(source);
  const auto x_target = parent_logical_coordinates(target, target_sizes);
  const DataVector projected = Spectral::project(
      stack(source.number_of_grid_points(), modes,
            [&](const Mode& mode) { return function(mode, x_source); }),
      source, target, make_array<Dim>(SegmentSize::Full), target_sizes, false,
      parity);
  check_stacked(
      projected,
      stack(target.number_of_grid_points(), modes,
            [&](const Mode& mode) { return function(mode, x_target); }),
      target.number_of_grid_points(), modes, 1.e-12);
}

// The Cartesian coordinates (with the radius r = (x + 1) / 2 for the logical
// coordinate x in [-1, 1]) of points with polar coordinates (r, phi) or
// spherical coordinates (r, theta, phi)
std::array<DataVector, 2> disk_cartesian_coordinates(const DataVector& x,
                                                     const DataVector& phi) {
  const DataVector r = 0.5 * (x + 1.0);
  return {{r * cos(phi), r * sin(phi)}};
}

std::array<DataVector, 3> ball_cartesian_coordinates(const DataVector& x,
                                                     const DataVector& theta,
                                                     const DataVector& phi) {
  const DataVector r = 0.5 * (x + 1.0);
  return {
      {r * sin(theta) * cos(phi), r * sin(theta) * sin(phi), r * cos(theta)}};
}

// Splits of a tensor-product mesh in its Legendre or Chebyshev dimensions are
// exact for the products of the monomials x^k with k < N (k smaller than the
// extents of both meshes in a dimension that isn't split) and the Fourier
// modes both meshes represent in Fourier dimensions. In the dimensions that
// are split, the child has at least as many points as the parent. In the
// others, it may have fewer.
template <size_t Dim>
void test_split_tensor_product(const std::array<Basis, Dim>& bases,
                               const std::array<Quadrature, Dim>& quadratures) {
  INFO("Split tensor product");
  CAPTURE(bases);
  CAPTURE(quadratures);
  std::vector<size_t> splittable_dims{};
  for (size_t d = 0; d < Dim; ++d) {
    if (gsl::at(bases, d) == Basis::Legendre or
        gsl::at(bases, d) == Basis::Chebyshev) {
      splittable_dims.push_back(d);
    }
  }
  const auto function = [&bases](const Index<Dim>& k, const auto& x) {
    DataVector result(x.get(0).size(), 1.0);
    for (size_t d = 0; d < Dim; ++d) {
      if (gsl::at(bases, d) == Basis::Fourier) {
        result *= compute_basis_function_value<Basis::Fourier>(k[d], x.get(d));
      } else if (gsl::at(bases, d) != Basis::Cartoon) {
        result *= pow(x.get(d), k[d]);
      }
    }
    return result;
  };
  const auto min_extent = [&quadratures](const size_t d) -> size_t {
    return gsl::at(quadratures, d) == Quadrature::GaussLobatto ? 2 : 1;
  };
  // In 1D test many extents, in higher dimensions a small and a medium one
  std::vector<size_t> source_extents_1d{};
  for (size_t extent = min_extent(0); extent <= (Dim == 1 ? 10 : 4);
       extent += (Dim == 1 ? 1 : 4 - min_extent(0))) {
    source_extents_1d.push_back(extent);
  }
  for (const size_t source_extent : source_extents_1d) {
    std::array<size_t, Dim> source_extents{};
    for (size_t d = 0; d < Dim; ++d) {
      gsl::at(source_extents, d) =
          gsl::at(bases, d) == Basis::Cartoon
              ? 1
              : (gsl::at(bases, d) == Basis::Fourier ? 5 : source_extent);
    }
    const Mesh<Dim> source{source_extents, bases, quadratures};
    for (const auto& target_sizes : all_child_sizes<Dim>(splittable_dims)) {
      // The extents of the child: the same, finer, or (in the dimensions that
      // aren't split) coarser
      for (const int variant : {0, 1, 2}) {
        std::array<size_t, Dim> target_extents = source_extents;
        Index<Dim> num_modes{};
        for (size_t d = 0; d < Dim; ++d) {
          size_t& extent = gsl::at(target_extents, d);
          const size_t step = gsl::at(bases, d) == Basis::Fourier ? 2 : 1;
          if (gsl::at(bases, d) == Basis::Cartoon) {
          } else if (gsl::at(target_sizes, d) != SegmentSize::Full) {
            extent += variant == 1 ? 2 : (variant == 2 ? 1 : 0);
          } else if (variant == 1) {
            extent += step;
          } else if (variant == 2 and extent >= min_extent(d) + step) {
            extent -= step;
          }
          num_modes[d] = gsl::at(target_sizes, d) == SegmentSize::Full
                             ? std::min(extent, gsl::at(source_extents, d))
                             : gsl::at(source_extents, d);
        }
        const Mesh<Dim> target{target_extents, bases, quadratures};
        check_split_is_exact(source, target, target_sizes,
                             multi_indices(num_modes), function);
      }
    }
  }
}

template <Basis I1Basis>
void test_split_tensor_products() {
  for (const auto quadrature : {Quadrature::Gauss, Quadrature::GaussLobatto}) {
    test_split_tensor_product<1>({{I1Basis}}, {{quadrature}});
    test_split_tensor_product<2>(make_array<2>(I1Basis),
                                 make_array<2>(quadrature));
    test_split_tensor_product<3>(make_array<3>(I1Basis),
                                 make_array<3>(quadrature));
    test_split_tensor_product<2>(bases::annulus<I1Basis>,
                                 {{quadrature, Quadrature::Equiangular}});
    test_split_tensor_product<3>(
        bases::cylindrical_shell<I1Basis>,
        {{quadrature, Quadrature::Equiangular, quadrature}});
    test_split_tensor_product<3>(bases::cartoon_sphere<I1Basis>,
                                 {{quadrature, Quadrature::SphericalSymmetry,
                                   Quadrature::SphericalSymmetry}});
    test_split_tensor_product<3>(
        bases::cartoon_cylinder<I1Basis>,
        {{quadrature, quadrature, Quadrature::AxialSymmetry}});
  }
}

// Splits of a spherical shell in its radial dimension are exact for the
// functions x^k n_x^a n_y^b n_z^c, with the radial logical coordinate x,
// k < N, the unit radial vector n and a + b + c <= L, the smaller l_max of the
// two meshes
template <Basis I1Basis>
void test_split_spherical_shell(const Quadrature radial_quadrature) {
  INFO("Split spherical shell");
  CAPTURE(I1Basis);
  CAPTURE(radial_quadrature);
  const auto mesh = [&radial_quadrature](const size_t n_r, const size_t l_max) {
    return Mesh<3>{
        {{n_r, l_max + 1, 2 * l_max + 1}},
        bases::spherical_shell<I1Basis>,
        {{radial_quadrature, Quadrature::Gauss, Quadrature::Equiangular}}};
  };
  const auto function = [](const std::array<size_t, 4>& k, const auto& x) {
    const auto n = ball_cartesian_coordinates(DataVector(x.get(0).size(), 1.0),
                                              x.get(1), x.get(2));
    return DataVector{pow(x.get(0), k[0]) * pow(n[0], k[1]) * pow(n[1], k[2]) *
                      pow(n[2], k[3])};
  };
  for (const auto& [n_r, l_max] :
       std::array{std::pair{2_st, 2_st}, std::pair{4_st, 3_st}}) {
    const Mesh<3> source = mesh(n_r, l_max);
    for (const auto side : {SegmentSize::LowerHalf, SegmentSize::UpperHalf}) {
      for (const size_t target_n_r : {n_r, n_r + 2}) {
        for (const size_t target_l_max :
             {std::max(l_max - 1, 2_st), l_max, l_max + 1}) {
          std::vector<std::array<size_t, 4>> modes{};
          for (const auto& angular_powers :
               powers_up_to_degree<3>(std::min(l_max, target_l_max))) {
            for (size_t k = 0; k < n_r; ++k) {
              modes.push_back({{k, angular_powers[0], angular_powers[1],
                                angular_powers[2]}});
            }
          }
          check_split_is_exact(
              source, mesh(target_n_r, target_l_max),
              std::array{side, SegmentSize::Full, SegmentSize::Full}, modes,
              function);
        }
      }
    }
  }
}

// Splits of a ZernikeB1 radial dimension (and, for
// bases::cartoon_cylinder_inner, of the axial dimension y) are exact for the
// functions r^p y^j, where r = (x + 1) / 2 is the radius and p has the parity
// of the data and is at most the degree N represents: 2 N - 2 for even and
// 2 N - 3 for odd data. The lower child has a ZernikeB1 radial dimension with
// at least as many points, and the upper child a Legendre radial dimension
// with at least 2 N - 1 points (as amr::projectors::child_mesh makes it).
template <Basis I1Basis>
void test_split_zernike_b1(const Quadrature quadrature) {
  INFO("Split ZernikeB1");
  CAPTURE(I1Basis);
  CAPTURE(quadrature);
  const auto function = [](const std::array<size_t, 2>& k, const auto& x) {
    return DataVector{pow(0.5 * (x.get(0) + 1.0), k[0]) * pow(x.get(1), k[1])};
  };
  // The radial basis and the radial extents of the children for the parent
  // extent n_r
  const auto radial_children = [&quadrature](const SegmentSize size,
                                             const size_t n_r)
      -> std::vector<std::tuple<Basis, Quadrature, size_t>> {
    if (size == SegmentSize::LowerHalf) {
      return {{Basis::ZernikeB1, Quadrature::GaussRadauUpper, n_r},
              {Basis::ZernikeB1, Quadrature::GaussRadauUpper, n_r + 1}};
    } else if (size == SegmentSize::UpperHalf) {
      return {{Basis::Legendre, quadrature, std::max(2 * n_r - 1, 2_st)},
              {Basis::Legendre, quadrature, 2 * n_r + 1}};
    }
    return {{Basis::ZernikeB1, Quadrature::GaussRadauUpper, n_r},
            {Basis::ZernikeB1, Quadrature::GaussRadauUpper, n_r + 1}};
  };
  for (const auto parity : {Parity::Even, Parity::Odd}) {
    const size_t m = parity == Parity::Odd ? 1 : 0;
    // The powers p = m, m + 2, ... <= 2 N - 2
    const auto radial_powers = [&m](const size_t n_r) {
      std::vector<size_t> result{};
      for (size_t p = m; p + 2 <= 2 * n_r; p += 2) {
        result.push_back(p);
      }
      return result;
    };
    for (const size_t n_r : {1_st, 2_st, 4_st}) {
      {
        INFO("Cartoon sphere");
        const Mesh<3> source{{{n_r, 1, 1}},
                             bases::cartoon_sphere_inner,
                             quadratures::cartoon_sphere_inner};
        for (const auto side :
             {SegmentSize::LowerHalf, SegmentSize::UpperHalf}) {
          for (const auto& [basis, radial_quadrature, extent] :
               radial_children(side, n_r)) {
            std::vector<std::array<size_t, 2>> modes{};
            for (const size_t p : radial_powers(n_r)) {
              modes.push_back({{p, 0}});
            }
            check_split_is_exact(
                source,
                Mesh<3>{{{extent, 1, 1}},
                        {{basis, Basis::Cartoon, Basis::Cartoon}},
                        {{radial_quadrature, Quadrature::SphericalSymmetry,
                          Quadrature::SphericalSymmetry}}},
                std::array{side, SegmentSize::Full, SegmentSize::Full}, modes,
                function, parity);
          }
        }
      }
      {
        INFO("Cartoon cylinder");
        const size_t n_y = 3;
        const Mesh<3> source{{{n_r, n_y, 1}},
                             bases::cartoon_cylinder_inner<I1Basis>,
                             {{Quadrature::GaussRadauUpper, quadrature,
                               Quadrature::AxialSymmetry}}};
        for (const auto& sizes : all_child_sizes<3>({0, 1})) {
          for (const auto& [basis, radial_quadrature, extent] :
               radial_children(sizes[0], n_r)) {
            // y is split or p-refined (it keeps its extent if it is split)
            for (const size_t target_n_y :
                 sizes[1] == SegmentSize::Full
                     ? std::vector<size_t>{n_y - 1, n_y + 1}
                     : std::vector<size_t>{n_y, n_y + 2}) {
              std::vector<std::array<size_t, 2>> modes{};
              for (const size_t p : radial_powers(n_r)) {
                for (size_t j = 0; j < std::min(n_y, target_n_y); ++j) {
                  modes.push_back({{p, j}});
                }
              }
              check_split_is_exact(source,
                                   Mesh<3>{{{extent, target_n_y, 1}},
                                           {{basis, I1Basis, Basis::Cartoon}},
                                           {{radial_quadrature, quadrature,
                                             Quadrature::AxialSymmetry}}},
                                   sizes, modes, function, parity);
            }
          }
        }
      }
    }
  }
}

// The meshes of the children of a disk (or the disk of a full cylinder) with
// `n_r` x `n_phi` points: a disk with at least as many radial points (and the
// same or a different angular extent) for the lower child, and an annulus with
// a Legendre radial dimension and at least 2 N - 1 radial points for the upper
// child
std::vector<Mesh<2>> disk_children(const SegmentSize size, const size_t n_r,
                                   const size_t n_phi) {
  if (size == SegmentSize::LowerHalf) {
    return {disk_mesh(n_r, n_phi), disk_mesh(n_r + 1, 4 * n_r + 1),
            disk_mesh(n_r + 1, n_phi - 4)};
  }
  const auto annulus = [](const size_t annulus_n_r,
                          const size_t annulus_n_phi) {
    return Mesh<2>{{{annulus_n_r, annulus_n_phi}},
                   bases::annulus<>,
                   {{Quadrature::GaussLobatto, Quadrature::Equiangular}}};
  };
  return {annulus(2 * n_r - 1, n_phi), annulus(2 * n_r + 1, n_phi + 4),
          annulus(2 * n_r - 1, n_phi - 4)};
}

// Splits of a disk in its radial dimension are exact for the polynomials
// X^a Y^b in the Cartesian coordinates with a + b <= 2 N - 2 (and at most
// the highest angular mode of both meshes)
void test_split_disk() {
  INFO("Split disk");
  const auto function = [](const std::array<size_t, 2>& k, const auto& x) {
    const auto cartesian = disk_cartesian_coordinates(x.get(0), x.get(1));
    return DataVector{pow(cartesian[0], k[0]) * pow(cartesian[1], k[1])};
  };
  for (const size_t n_r : {2_st, 3_st}) {
    const Mesh<2> source = disk_mesh(n_r, 4 * n_r - 3);
    for (const auto side : {SegmentSize::LowerHalf, SegmentSize::UpperHalf}) {
      for (const auto& target : disk_children(side, n_r, source.extents(1))) {
        check_split_is_exact(
            source, target, std::array{side, SegmentSize::Full},
            powers_up_to_degree<2>(std::min(
                {2 * n_r - 2, source.extents(1) / 2, target.extents(1) / 2})),
            function);
      }
    }
  }
}

// Splits of a full cylinder in its radial dimension, its third dimension z, or
// both, are exact for the polynomials X^a Y^b z^c (see test_split_disk), with
// c < N_z (and smaller than the extents of both meshes if z isn't split)
template <Basis I1Basis>
void test_split_full_cylinder(const Quadrature third_quadrature) {
  INFO("Split full cylinder");
  CAPTURE(I1Basis);
  CAPTURE(third_quadrature);
  const auto function = [](const std::array<size_t, 3>& k, const auto& x) {
    const auto cartesian = disk_cartesian_coordinates(x.get(0), x.get(1));
    return DataVector{pow(cartesian[0], k[0]) * pow(cartesian[1], k[1]) *
                      pow(x.get(2), k[2])};
  };
  const size_t n_r = 2;
  const size_t n_phi = 5;
  const size_t n_z = 3;
  const Mesh<3> source{{{n_r, n_phi, n_z}},
                       bases::full_cylinder<I1Basis>,
                       {{Quadrature::GaussRadauUpper, Quadrature::Equiangular,
                         third_quadrature}}};
  for (const auto& sizes : all_child_sizes<3>({0, 2})) {
    std::vector<Mesh<2>> disks = disk_children(sizes[0], n_r, n_phi);
    if (sizes[0] == SegmentSize::Full) {
      disks = {disk_mesh(n_r, n_phi), disk_mesh(n_r + 1, 4 * n_r + 1)};
    }
    for (const auto& disk : disks) {
      for (const size_t target_n_z : sizes[2] == SegmentSize::Full
                                         ? std::vector<size_t>{n_z - 1, n_z + 1}
                                         : std::vector<size_t>{n_z, n_z + 1}) {
        std::vector<std::array<size_t, 3>> modes{};
        for (const auto& disk_powers : powers_up_to_degree<2>(
                 std::min({2 * n_r - 2, n_phi / 2, disk.extents(1) / 2}))) {
          for (size_t c = 0; c < std::min(n_z, target_n_z); ++c) {
            modes.push_back({{disk_powers[0], disk_powers[1], c}});
          }
        }
        check_split_is_exact(
            source,
            Mesh<3>{
                {{disk.extents(0), disk.extents(1), target_n_z}},
                {{disk.basis(0), disk.basis(1), I1Basis}},
                {{disk.quadrature(0), disk.quadrature(1), third_quadrature}}},
            sizes, modes, function);
      }
    }
  }
}

// Splits of a ball in its radial dimension are exact for the polynomials
// X^a Y^b Z^c in the Cartesian coordinates with a + b + c <= 2 N - 2 (and at
// most the l_max of the child). The lower child is a ball with at least as
// many radial points, and the upper child a spherical shell with a Legendre
// radial dimension with at least 2 N - 1 points.
void test_split_ball() {
  INFO("Split ball");
  const auto function = [](const std::array<size_t, 3>& k, const auto& x) {
    const auto cartesian =
        ball_cartesian_coordinates(x.get(0), x.get(1), x.get(2));
    return DataVector{pow(cartesian[0], k[0]) * pow(cartesian[1], k[1]) *
                      pow(cartesian[2], k[2])};
  };
  const auto shell = [](const size_t n_r, const size_t l_max) {
    return Mesh<3>{{{n_r, l_max + 1, 2 * l_max + 1}},
                   bases::spherical_shell<>,
                   {{Quadrature::GaussLobatto, Quadrature::Gauss,
                     Quadrature::Equiangular}}};
  };
  for (const size_t n_r : {2_st, 3_st}) {
    const Mesh<3> source = ball_mesh(n_r);
    const size_t l_max = 2 * n_r - 2;
    for (const auto& target : {ball_mesh(n_r), ball_mesh(n_r + 1)}) {
      check_split_is_exact(source, target,
                           std::array{SegmentSize::LowerHalf, SegmentSize::Full,
                                      SegmentSize::Full},
                           powers_up_to_degree<3>(l_max), function);
    }
    for (const auto& target :
         {shell(2 * n_r - 1, l_max), shell(2 * n_r + 1, l_max + 2),
          shell(2 * n_r - 1, std::max(l_max - 1, 2_st))}) {
      check_split_is_exact(
          source, target,
          std::array{SegmentSize::UpperHalf, SegmentSize::Full,
                     SegmentSize::Full},
          powers_up_to_degree<3>(std::min(l_max, target.extents(1) - 1)),
          function);
    }
  }
}
// A function on a parent mesh, given its values at logical coordinates of the
// parent
template <size_t Dim>
using ParentFunction = std::function<DataVector(
    const tnsr::I<DataVector, Dim, Frame::ElementLogical>&)>;

// A random combination, with coefficients in [-1, 1], of the functions
// `basis_function(mode, x)` for the `modes`
template <size_t Dim, typename Mode, typename F, typename Generator>
ParentFunction<Dim> random_combination(
    const std::vector<Mode>& modes, F basis_function,
    const gsl::not_null<Generator*> generator) {
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  std::vector<double> coefficients(modes.size());
  for (double& coefficient : coefficients) {
    coefficient = dist(*generator);
  }
  return [modes, coefficients, basis_function = std::move(basis_function)](
             const tnsr::I<DataVector, Dim, Frame::ElementLogical>& x) {
    DataVector result(x.get(0).size(), 0.0);
    for (size_t i = 0; i < modes.size(); ++i) {
      result += coefficients[i] * basis_function(modes[i], x);
    }
    return result;
  };
}

// A parent mesh, the children it is split into in the dimension `split_dim`,
// and a random function represented on the parent
template <size_t Dim>
struct SplitCase {
  Mesh<Dim> parent;
  size_t split_dim;
  Mesh<Dim> lower_child;
  Mesh<Dim> upper_child;
  Parity parity;
  ParentFunction<Dim> function;
  // The integral of data on a mesh covering the given part (Full for the
  // parent) of the parent, in the same measure for the parent and the
  // children, or nullptr if this case doesn't test integrals
  std::function<double(const DataVector&, const Mesh<Dim>&, SegmentSize)>
      integral{};
};

// The values of `data` on `mesh` at the points with index `index` in the
// dimension `dim`
template <size_t Dim>
DataVector values_on_slice(const DataVector& data, const Mesh<Dim>& mesh,
                           const size_t dim, const size_t index) {
  DataVector result(mesh.number_of_grid_points() / mesh.extents(dim));
  size_t k = 0;
  for (IndexIterator<Dim> point(mesh.extents()); point; ++point) {
    if ((*point)[dim] == index) {
      result[k] = data[point.collapsed_index()];
      ++k;
    }
  }
  return result;
}

// The projection of `parent_data` to the child `child` of `parent`, which
// covers the part `size` of the parent in the dimension `split_dim`
template <size_t Dim>
DataVector split_to_child(const DataVector& parent_data,
                          const Mesh<Dim>& parent, const Mesh<Dim>& child,
                          const size_t split_dim, const SegmentSize size,
                          const Parity parity) {
  auto sizes = make_array<Dim>(SegmentSize::Full);
  gsl::at(sizes, split_dim) = size;
  return Spectral::project(parent_data, parent, child,
                           make_array<Dim>(SegmentSize::Full), sizes, false,
                           parity);
}

// Joins the children of `parent` in the dimension `split_dim`: the sum of the
// projections of the data on each child to the parent
template <size_t Dim>
DataVector join_children(const DataVector& lower_data,
                         const DataVector& upper_data,
                         const Mesh<Dim>& lower_child,
                         const Mesh<Dim>& upper_child, const Mesh<Dim>& parent,
                         const size_t split_dim, const Parity parity) {
  auto sizes = make_array<Dim>(SegmentSize::Full);
  gsl::at(sizes, split_dim) = SegmentSize::LowerHalf;
  DataVector result =
      Spectral::project(lower_data, lower_child, parent, sizes,
                        make_array<Dim>(SegmentSize::Full), false, parity);
  gsl::at(sizes, split_dim) = SegmentSize::UpperHalf;
  result +=
      Spectral::project(upper_data, upper_child, parent, sizes,
                        make_array<Dim>(SegmentSize::Full), false, parity);
  return result;
}

// Checks of a split:
// - Splitting projects the function of the parent exactly to each child: the
//   projection is the function at the points of the child.
// - The data on the children is continuous across the interface between
//   them, if both children have points on it.
// - The integral over the parent is the sum of the integrals over the
//   children.
// - Joining the children recovers the parent. If the split dimension is
//   Legendre or Chebyshev, so does joining children with one more point in
//   the split dimension.
template <size_t Dim>
void check_split_case(const SplitCase<Dim>& split_case) {
  const auto& [parent, split_dim, lower_child, upper_child, parity, function,
               integral] = split_case;
  CAPTURE(parent);
  CAPTURE(split_dim);
  CAPTURE(lower_child);
  CAPTURE(upper_child);
  CAPTURE(parity);
  const DataVector parent_data = function(logical_coordinates(parent));
  const auto project_to_child = [&](const Mesh<Dim>& child,
                                    const SegmentSize size) {
    auto sizes = make_array<Dim>(SegmentSize::Full);
    gsl::at(sizes, split_dim) = size;
    const DataVector projected = Spectral::project(
        parent_data, parent, child, make_array<Dim>(SegmentSize::Full), sizes,
        false, parity);
    {
      INFO("Random data is projected exactly");
      CAPTURE(size);
      check_data(projected, function(parent_logical_coordinates(child, sizes)),
                 1.e-12);
    }
    return projected;
  };
  const DataVector lower_data =
      project_to_child(lower_child, SegmentSize::LowerHalf);
  const DataVector upper_data =
      project_to_child(upper_child, SegmentSize::UpperHalf);
  // Whether the child has a point at the upper (or lower) end of the split
  // dimension
  const auto has_point_at_end = [&split_dim](const Mesh<Dim>& child,
                                             const bool upper_end) {
    const Quadrature quadrature = child.quadrature(split_dim);
    return quadrature == Quadrature::GaussLobatto or
           (upper_end and quadrature == Quadrature::GaussRadauUpper);
  };
  if (has_point_at_end(lower_child, true) and
      has_point_at_end(upper_child, false)) {
    INFO("The children are continuous across their interface");
    check_data(values_on_slice(lower_data, lower_child, split_dim,
                               lower_child.extents(split_dim) - 1),
               values_on_slice(upper_data, upper_child, split_dim, 0), 1.e-12);
  }
  if (integral) {
    INFO("The integral over the parent is conserved");
    const double parent_integral =
        integral(parent_data, parent, SegmentSize::Full);
    CHECK(integral(lower_data, lower_child, SegmentSize::LowerHalf) +
              integral(upper_data, upper_child, SegmentSize::UpperHalf) ==
          approx(parent_integral).epsilon(1.e-12).scale(1.0));
  }
  {
    INFO("Joining the children recovers the parent");
    check_data(join_children(lower_data, upper_data, lower_child, upper_child,
                             parent, split_dim, parity),
               parent_data, 1.e-12);
  }
  if (parent.basis(split_dim) == Basis::Legendre or
      parent.basis(split_dim) == Basis::Chebyshev) {
    INFO("Joining children with more points recovers the parent");
    for (const size_t extra_points : {0_st, 1_st}) {
      CAPTURE(extra_points);
      auto child_extents = parent.extents().indices();
      gsl::at(child_extents, split_dim) += extra_points;
      const Mesh<Dim> child{child_extents, parent.basis(), parent.quadrature()};
      check_data(
          join_children(split_to_child(parent_data, parent, child, split_dim,
                                       SegmentSize::LowerHalf, parity),
                        split_to_child(parent_data, parent, child, split_dim,
                                       SegmentSize::UpperHalf, parity),
                        child, child, parent, split_dim, parity),
          parent_data, 1.e-12);
    }
  }
}

// The integral, with the measure r^(d - 1) dr in the radial dimension
// (r in [0, 1] on the parent) and the `angular_weights`, over the part of a
// parent with a Zernike radial dimension that `mesh` covers: the parent and
// its lower child have a Zernike radial dimension, and its upper child a
// Legendre-Gauss-Lobatto radial dimension
double zernike_integral(const DataVector& data, const Mesh<1>& radial_mesh,
                        const SegmentSize size, const size_t d,
                        const DataVector& angular_weights) {
  const size_t n_r = radial_mesh.extents(0);
  DataVector radial_weights{};
  if (size == SegmentSize::UpperHalf) {
    const auto [x, weights] =
        compute_collocation_points_and_weights<Basis::Legendre,
                                               Quadrature::GaussLobatto>(n_r);
    // r = (x + 3) / 4 and dr = dx / 4
    radial_weights = weights * pow(0.25 * (x + 3.0), d - 1) * 0.25;
  } else {
    radial_weights =
        d == 1 ? compute_collocation_points_and_weights<
                     Basis::ZernikeB1, Quadrature::GaussRadauUpper>(n_r)
                     .second
        : d == 2 ? compute_collocation_points_and_weights<
                       Basis::ZernikeB2, Quadrature::GaussRadauUpper>(n_r)
                       .second
                 : compute_collocation_points_and_weights<
                       Basis::ZernikeB3, Quadrature::GaussRadauUpper>(n_r)
                       .second;
    // The weights integrate r^(d - 1) dr up to normalization, and the lower
    // child covers r in [0, 1/2]
    radial_weights *=
        (size == SegmentSize::LowerHalf ? std::pow(0.5, d) : 1.0) /
        (static_cast<double>(d) * sum(radial_weights));
  }
  REQUIRE(data.size() == n_r * angular_weights.size());
  double result = 0.0;
  for (size_t a = 0; a < angular_weights.size(); ++a) {
    for (size_t i = 0; i < n_r; ++i) {
      result += radial_weights[i] * angular_weights[a] * data[i + n_r * a];
    }
  }
  return result;
}

// The value of the 1D basis function k of `basis` at x, where the ZernikeB1
// basis has the angular index m (0 for even and 1 for odd functions)
DataVector basis_function_value(const Basis basis, const size_t k,
                                const size_t m, const DataVector& x) {
  switch (basis) {
    case Basis::Legendre:
      return compute_basis_function_value<Basis::Legendre>(k, x);
    case Basis::Chebyshev:
      return compute_basis_function_value<Basis::Chebyshev>(k, x);
    case Basis::Fourier:
      return compute_basis_function_value<Basis::Fourier>(k, x);
    case Basis::ZernikeB1:
      return compute_basis_function_value<Basis::ZernikeB1>(2 * k + m, m, x);
    case Basis::Cartoon:
      return DataVector(x.size(), 1.0);
    default:
      ERROR("Unexpected basis " << basis);
  }
}

// A random function on the tensor-product `mesh`: a combination of the
// products of the 1D basis functions
template <size_t Dim, typename Generator>
ParentFunction<Dim> random_tensor_product_function(
    const Mesh<Dim>& mesh, const Parity parity,
    const gsl::not_null<Generator*> generator) {
  const size_t m = parity == Parity::Odd ? 1 : 0;
  Index<Dim> num_modes{};
  for (size_t d = 0; d < Dim; ++d) {
    num_modes[d] = mesh.basis(d) == Basis::ZernikeB1 ? mesh.extents(d) - m
                                                     : mesh.extents(d);
  }
  return random_combination<Dim>(
      multi_indices(num_modes),
      [bases = mesh.basis(), m](
          const Index<Dim>& k,
          const tnsr::I<DataVector, Dim, Frame::ElementLogical>& x) {
        DataVector result(x.get(0).size(), 1.0);
        for (size_t d = 0; d < Dim; ++d) {
          result *= basis_function_value(gsl::at(bases, d), k[d], m, x.get(d));
        }
        return result;
      },
      generator);
}

// The modes (n, l, l + m) of the functions R(r) Y_lm(theta, phi) with
// l <= l_max and a radial function of index n < num_radial_modes (for a
// spherical shell), or n = l, l + 2, ... <= n_max (for a ZernikeB3 ball)
std::vector<std::array<size_t, 3>> spherical_modes(
    const size_t num_radial_modes, const size_t l_max, const bool zernike) {
  std::vector<std::array<size_t, 3>> result{};
  for (size_t l = 0; l <= l_max; ++l) {
    for (size_t l_plus_m = 0; l_plus_m <= 2 * l; ++l_plus_m) {
      for (size_t n = zernike ? l : 0; n < num_radial_modes;
           n += zernike ? 2 : 1) {
        result.push_back({{n, l, l_plus_m}});
      }
    }
  }
  return result;
}

DataVector real_ylm(const std::array<size_t, 3>& mode, const DataVector& theta,
                    const DataVector& phi) {
  return ylm::real_spherical_harmonic(
      theta, phi, mode[1],
      static_cast<int>(mode[2]) - static_cast<int>(mode[1]));
}

// The value of the disk function R_n^m(r) cos(m phi) (s = 0) or
// R_n^m(r) sin(m phi) (s = 1) for the disk mode (n, m, s)
DataVector disk_function(const std::array<size_t, 3>& mode, const DataVector& x,
                         const DataVector& phi) {
  const auto [n, m, s] = mode;
  return compute_basis_function_value<Basis::ZernikeB2>(n, m, x) *
         (s == 0 ? DataVector{cos(static_cast<double>(m) * phi)}
                 : DataVector{sin(static_cast<double>(m) * phi)});
}

// The disk modes (n, m, s) with n <= n_max and m <= m_max
std::vector<std::array<size_t, 3>> disk_function_modes(const size_t n_max,
                                                       const size_t m_max) {
  std::vector<std::array<size_t, 3>> result{};
  for (size_t m = 0; m <= m_max; ++m) {
    for (size_t n = m; n <= n_max; n += 2) {
      for (size_t s = 0; s < (m == 0 ? 1 : 2); ++s) {
        result.push_back({{n, m, s}});
      }
    }
  }
  return result;
}

// Split cases for tensor-product meshes, in each Legendre or Chebyshev
// dimension. The children have the same mesh as the parent.
template <size_t Dim, typename Generator>
void add_tensor_product_split_cases(
    const gsl::not_null<std::vector<SplitCase<Dim>>*> cases,
    const std::array<Basis, Dim>& bases,
    const std::array<Quadrature, Dim>& quadratures,
    const std::vector<size_t>& polynomial_extents,
    const gsl::not_null<Generator*> generator) {
  const bool is_hypercube = alg::all_of(bases, [](const Basis basis) {
    return basis == Basis::Legendre or basis == Basis::Chebyshev;
  });
  for (const size_t extent : polynomial_extents) {
    std::array<size_t, Dim> extents{};
    for (size_t d = 0; d < Dim; ++d) {
      gsl::at(extents, d) =
          gsl::at(bases, d) == Basis::Cartoon
              ? 1
              : (gsl::at(bases, d) == Basis::Fourier ? 5 : extent);
    }
    const Mesh<Dim> mesh{extents, bases, quadratures};
    for (size_t d = 0; d < Dim; ++d) {
      if (gsl::at(bases, d) != Basis::Legendre and
          gsl::at(bases, d) != Basis::Chebyshev) {
        continue;
      }
      SplitCase<Dim> split_case{mesh,
                                d,
                                mesh,
                                mesh,
                                Parity::Uninitialized,
                                random_tensor_product_function(
                                    mesh, Parity::Uninitialized, generator)};
      // The unweighted integral (the Jacobian of a child is 1/2)
      if (is_hypercube) {
        split_case.integral = [](const DataVector& data,
                                 const Mesh<Dim>& child_mesh,
                                 const SegmentSize size) {
          return definite_integral(data, child_mesh) *
                 (size == SegmentSize::Full ? 1.0 : 0.5);
        };
      }
      cases->push_back(std::move(split_case));
    }
  }
}

// Split cases for spherical shells in the radial dimension
template <Basis I1Basis, typename Generator>
void add_spherical_shell_split_cases(
    const gsl::not_null<std::vector<SplitCase<3>>*> cases,
    const Quadrature radial_quadrature,
    const gsl::not_null<Generator*> generator) {
  const size_t n_r = 4;
  const size_t l_max = 3;
  const Mesh<3> mesh{
      {{n_r, l_max + 1, 2 * l_max + 1}},
      bases::spherical_shell<I1Basis>,
      {{radial_quadrature, Quadrature::Gauss, Quadrature::Equiangular}}};
  cases->push_back(
      {mesh, 0, mesh, mesh, Parity::Uninitialized,
       random_combination<3>(
           spherical_modes(n_r, l_max, false),
           [](const std::array<size_t, 3>& mode,
              const tnsr::I<DataVector, 3, Frame::ElementLogical>& x) {
             return DataVector{
                 compute_basis_function_value<I1Basis>(mode[0], x.get(0)) *
                 real_ylm(mode, x.get(1), x.get(2))};
           },
           generator)});
}

// Split cases for the ZernikeB1 meshes bases::cartoon_sphere_inner and
// bases::cartoon_cylinder_inner (in their radial dimension, and for the
// latter in y). The upper child of the radial dimension has
// 2 N - 1 Legendre-Gauss-Lobatto points, as amr::projectors::child_mesh gives
// it.
template <typename Generator>
void add_zernike_b1_split_cases(
    const gsl::not_null<std::vector<SplitCase<3>>*> cases,
    const Quadrature y_quadrature, const gsl::not_null<Generator*> generator) {
  for (const auto parity : {Parity::Even, Parity::Odd}) {
    for (const size_t n_r : {2_st, 3_st}) {
      const size_t upper_n_r = 2 * n_r - 1;
      const Mesh<3> sphere{{{n_r, 1, 1}},
                           bases::cartoon_sphere_inner,
                           quadratures::cartoon_sphere_inner};
      SplitCase<3> sphere_case{
          sphere,
          0,
          sphere,
          Mesh<3>{{{upper_n_r, 1, 1}},
                  bases::cartoon_sphere<>,
                  quadratures::cartoon_sphere<>},
          parity,
          random_tensor_product_function(sphere, parity, generator)};
      // The quadrature of a ZernikeB1 dimension integrates only even
      // functions exactly
      if (parity == Parity::Even) {
        sphere_case.integral = [](const DataVector& data, const Mesh<3>& mesh,
                                  const SegmentSize size) {
          return zernike_integral(data, mesh.slice_through(0), size, 1,
                                  DataVector(1, 1.0));
        };
      }
      cases->push_back(std::move(sphere_case));
      const Mesh<3> cylinder{{{n_r, 3, 1}},
                             bases::cartoon_cylinder_inner<>,
                             {{Quadrature::GaussRadauUpper, y_quadrature,
                               Quadrature::AxialSymmetry}}};
      const auto cylinder_function =
          random_tensor_product_function(cylinder, parity, generator);
      cases->push_back({cylinder, 0, cylinder,
                        Mesh<3>{{{upper_n_r, 3, 1}},
                                bases::cartoon_cylinder<>,
                                {{Quadrature::GaussLobatto, y_quadrature,
                                  Quadrature::AxialSymmetry}}},
                        parity, cylinder_function});
      cases->push_back(
          {cylinder, 1, cylinder, cylinder, parity, cylinder_function});
    }
  }
}

// Split cases for disks in the radial dimension. The upper child is an
// annulus with 2 N - 1 Legendre-Gauss-Lobatto radial points.
template <typename Generator>
void add_disk_split_cases(const gsl::not_null<std::vector<SplitCase<2>>*> cases,
                          const gsl::not_null<Generator*> generator) {
  for (const size_t n_r : {2_st, 3_st}) {
    const Mesh<2> disk = disk_mesh(n_r, 4 * n_r - 3);
    const Mesh<2> annulus{
        {{2 * n_r - 1, 4 * n_r - 3}}, bases::annulus<>, quadratures::annulus<>};
    SplitCase<2> split_case{
        disk,
        0,
        disk,
        annulus,
        Parity::Uninitialized,
        random_combination<2>(
            disk_function_modes(2 * n_r - 2, 2 * n_r - 2),
            [](const std::array<size_t, 3>& mode,
               const tnsr::I<DataVector, 2, Frame::ElementLogical>& x) {
              return disk_function(mode, x.get(0), x.get(1));
            },
            generator)};
    // The integral with the area element r dr dphi
    split_case.integral = [](const DataVector& data, const Mesh<2>& mesh,
                             const SegmentSize size) {
      return zernike_integral(
          data, mesh.slice_through(0), size, 2,
          DataVector(
              mesh.extents(1),
              2.0 * std::numbers::pi / static_cast<double>(mesh.extents(1))));
    };
    cases->push_back(std::move(split_case));
  }
}

// Split cases for full cylinders in the radial dimension and in z. The upper
// child of the radial dimension has 2 N - 1 Legendre-Gauss-Lobatto radial
// points.
template <Basis I1Basis, typename Generator>
void add_full_cylinder_split_cases(
    const gsl::not_null<std::vector<SplitCase<3>>*> cases,
    const Quadrature third_quadrature,
    const gsl::not_null<Generator*> generator) {
  const size_t n_r = 2;
  const size_t n_phi = 5;
  const size_t n_z = 3;
  const Mesh<3> cylinder{{{n_r, n_phi, n_z}},
                         bases::full_cylinder<I1Basis>,
                         {{Quadrature::GaussRadauUpper, Quadrature::Equiangular,
                           third_quadrature}}};
  std::vector<std::array<size_t, 4>> modes{};
  for (const auto& disk_mode : disk_function_modes(2 * n_r - 2, n_phi / 2)) {
    for (size_t k = 0; k < n_z; ++k) {
      modes.push_back({{disk_mode[0], disk_mode[1], disk_mode[2], k}});
    }
  }
  const auto function = random_combination<3>(
      modes,
      [](const std::array<size_t, 4>& mode,
         const tnsr::I<DataVector, 3, Frame::ElementLogical>& x) {
        return DataVector{
            disk_function({{mode[0], mode[1], mode[2]}}, x.get(0), x.get(1)) *
            compute_basis_function_value<I1Basis>(mode[3], x.get(2))};
      },
      generator);
  cases->push_back({cylinder, 0, cylinder,
                    Mesh<3>{{{2 * n_r - 1, n_phi, n_z}},
                            {{Basis::Legendre, Basis::Fourier, I1Basis}},
                            {{Quadrature::GaussLobatto, Quadrature::Equiangular,
                              third_quadrature}}},
                    Parity::Uninitialized, function});
  cases->push_back(
      {cylinder, 2, cylinder, cylinder, Parity::Uninitialized, function});
}

// Split cases for balls in the radial dimension. The upper child is a
// spherical shell with 2 N - 1 Legendre-Gauss-Lobatto radial points.
template <typename Generator>
void add_ball_split_cases(const gsl::not_null<std::vector<SplitCase<3>>*> cases,
                          const gsl::not_null<Generator*> generator) {
  for (const size_t n_r : {2_st, 3_st}) {
    const size_t l_max = 2 * n_r - 2;
    const Mesh<3> ball = ball_mesh(n_r);
    SplitCase<3> split_case{
        ball,
        0,
        ball,
        Mesh<3>{{{2 * n_r - 1, l_max + 1, 2 * l_max + 1}},
                bases::spherical_shell<>,
                quadratures::spherical_shell<>},
        Parity::Uninitialized,
        random_combination<3>(
            spherical_modes(l_max + 1, l_max, true),
            [](const std::array<size_t, 3>& mode,
               const tnsr::I<DataVector, 3, Frame::ElementLogical>& x) {
              return DataVector{compute_basis_function_value<Basis::ZernikeB3>(
                                    mode[0], mode[1], x.get(0)) *
                                real_ylm(mode, x.get(1), x.get(2))};
            },
            generator)};
    // The integral with the volume element r^2 dr dOmega. With 2 N - 1
    // radial points, the quadrature of the upper child is exact for N >= 3.
    if (n_r >= 3) {
      split_case.integral = [](const DataVector& data, const Mesh<3>& mesh,
                               const SegmentSize size) {
        return zernike_integral(data, mesh.slice_through(0), size, 3,
                                spherical_surface_weights(mesh.extents(1) - 1));
      };
    }
    cases->push_back(std::move(split_case));
  }
}

template <typename Generator>
void test_split_cases(const gsl::not_null<Generator*> generator) {
  INFO("Split random data");
  std::vector<SplitCase<1>> cases_1d{};
  std::vector<SplitCase<2>> cases_2d{};
  std::vector<SplitCase<3>> cases_3d{};
  for (const auto basis : {Basis::Legendre, Basis::Chebyshev}) {
    for (const auto quadrature :
         {Quadrature::Gauss, Quadrature::GaussLobatto}) {
      const size_t min_extent = quadrature == Quadrature::Gauss ? 1 : 2;
      add_tensor_product_split_cases<1>(make_not_null(&cases_1d), {{basis}},
                                        {{quadrature}}, {min_extent, 3, 6},
                                        generator);
      add_tensor_product_split_cases<2>(
          make_not_null(&cases_2d), make_array<2>(basis),
          make_array<2>(quadrature), {3}, generator);
      add_tensor_product_split_cases<3>(
          make_not_null(&cases_3d), make_array<3>(basis),
          make_array<3>(quadrature), {3}, generator);
      add_tensor_product_split_cases<2>(
          make_not_null(&cases_2d), {{basis, Basis::Fourier}},
          {{quadrature, Quadrature::Equiangular}}, {3}, generator);
      add_tensor_product_split_cases<3>(
          make_not_null(&cases_3d), {{basis, Basis::Fourier, basis}},
          {{quadrature, Quadrature::Equiangular, quadrature}}, {3}, generator);
      add_tensor_product_split_cases<3>(
          make_not_null(&cases_3d), {{basis, Basis::Cartoon, Basis::Cartoon}},
          {{quadrature, Quadrature::SphericalSymmetry,
            Quadrature::SphericalSymmetry}},
          {3}, generator);
      add_tensor_product_split_cases<3>(
          make_not_null(&cases_3d), {{basis, basis, Basis::Cartoon}},
          {{quadrature, quadrature, Quadrature::AxialSymmetry}}, {3},
          generator);
    }
  }
  for (const auto quadrature : {Quadrature::Gauss, Quadrature::GaussLobatto}) {
    add_spherical_shell_split_cases<Basis::Legendre>(make_not_null(&cases_3d),
                                                     quadrature, generator);
    add_spherical_shell_split_cases<Basis::Chebyshev>(make_not_null(&cases_3d),
                                                      quadrature, generator);
    add_zernike_b1_split_cases(make_not_null(&cases_3d), quadrature, generator);
    add_full_cylinder_split_cases<Basis::Legendre>(make_not_null(&cases_3d),
                                                   quadrature, generator);
    add_full_cylinder_split_cases<Basis::Chebyshev>(make_not_null(&cases_3d),
                                                    quadrature, generator);
  }
  add_disk_split_cases(make_not_null(&cases_2d), generator);
  add_ball_split_cases(make_not_null(&cases_3d), generator);
  for (const auto& split_case : cases_1d) {
    check_split_case(split_case);
  }
  for (const auto& split_case : cases_2d) {
    check_split_case(split_case);
  }
  for (const auto& split_case : cases_3d) {
    check_split_case(split_case);
  }
}

// Joining Legendre or Chebyshev children with any extents (fewer, as many, or
// more points than the parent) is the L2 projection of the piecewise data on
// the children to the parent, with the weight function of the basis: the error
// is orthogonal to the basis functions (P_k or T_k) with k < N of the parent.
// (With k = 0, the join conserves the (weighted) integral.) For massive
// operands, the projection from a child to the parent is the transpose of the
// projection from the parent to the child.
template <typename Generator>
void test_joins(const gsl::not_null<Generator*> generator) {
  INFO("Joining children");
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  for (const auto basis : {Basis::Legendre, Basis::Chebyshev}) {
    // Points and weights on each half of the parent (x in [-1, 0] and [0, 1])
    // that integrate the inner products exactly (Legendre) or to round-off
    // (Chebyshev, where x = cos(theta) removes the singularity of the weight
    // function 1 / sqrt(1 - x^2) at the end of the half)
    const auto quadrature_on_half = [&basis](const SegmentSize size,
                                             const size_t num_points) {
      const auto [t, weights] =
          compute_collocation_points_and_weights<Basis::Legendre,
                                                 Quadrature::Gauss>(num_points);
      const double sign = size == SegmentSize::LowerHalf ? -1.0 : 1.0;
      if (basis == Basis::Legendre) {
        return std::pair{DataVector{0.5 * (t + sign)},
                         DataVector{0.5 * weights}};
      }
      const double quarter_pi = 0.25 * std::numbers::pi;
      return std::pair{
          DataVector{
              cos(quarter_pi * (t + 1.0) +
                  (size == SegmentSize::LowerHalf ? 2.0 : 0.0) * quarter_pi)},
          DataVector{quarter_pi * weights}};
    };
    const auto basis_function = [&basis](const size_t k, const DataVector& x) {
      return basis == Basis::Legendre
                 ? compute_basis_function_value<Basis::Legendre>(k, x)
                 : compute_basis_function_value<Basis::Chebyshev>(k, x);
    };
    for (const auto quadrature :
         {Quadrature::Gauss, Quadrature::GaussLobatto}) {
      const size_t min_extent = quadrature == Quadrature::Gauss ? 1 : 2;
      // Small extents, and the largest supported extents (where the
      // integrands have the highest frequencies)
      const size_t max_extent =
          basis == Basis::Legendre
              ? Spectral::maximum_number_of_points<Basis::Legendre,
                                                   Quadrature::Gauss>
              : Spectral::maximum_number_of_points<Basis::Chebyshev,
                                                   Quadrature::Gauss>;
      for (const size_t parent_extent : {min_extent, min_extent + 1, 3_st, 4_st,
                                         5_st, 6_st, max_extent - 2}) {
        const Mesh<1> parent{parent_extent, basis, quadrature};
        for (const size_t lower_extent :
             {std::max(parent_extent - 1, min_extent), parent_extent + 2}) {
          for (const size_t upper_extent :
               {parent_extent, std::max(parent_extent - 1, min_extent)}) {
            const std::array children{Mesh<1>{lower_extent, basis, quadrature},
                                      Mesh<1>{upper_extent, basis, quadrature}};
            const std::array sizes{SegmentSize::LowerHalf,
                                   SegmentSize::UpperHalf};
            CAPTURE(parent);
            CAPTURE(children);
            const std::array children_data{
                make_with_random_values<DataVector>(
                    generator, make_not_null(&dist), DataVector(lower_extent)),
                make_with_random_values<DataVector>(
                    generator, make_not_null(&dist), DataVector(upper_extent))};
            const DataVector parent_data =
                join_children(children_data[0], children_data[1], children[0],
                              children[1], parent, 0, Parity::Uninitialized);
            {
              INFO("Joining is the L2 projection");
              std::vector<double> inner_products(parent_extent, 0.0);
              for (size_t c = 0; c < 2; ++c) {
                const auto [x, weights] = quadrature_on_half(
                    gsl::at(sizes, c), 2 * (parent_extent + lower_extent) + 10);
                // The points x of the parent are at 2 x -+ 1 in the child
                const DataVector x_child =
                    2.0 * x +
                    (gsl::at(sizes, c) == SegmentSize::LowerHalf ? 1.0 : -1.0);
                const DataVector error =
                    matrix_times_vector(
                        interpolation_matrix(gsl::at(children, c), x_child),
                        gsl::at(children_data, c)) -
                    matrix_times_vector(interpolation_matrix(parent, x),
                                        parent_data);
                for (size_t k = 0; k < parent_extent; ++k) {
                  inner_products[k] +=
                      sum(weights * error * basis_function(k, x));
                }
              }
              // Round-off grows with the number of points
              const double tolerance =
                  1.e-14 * square(static_cast<double>(lower_extent));
              for (size_t k = 0; k < parent_extent; ++k) {
                CAPTURE(k);
                CHECK(std::abs(inner_products[k]) <= tolerance);
              }
            }
            {
              INFO("Massive joins are the transpose of splits");
              // The child must have at least as many points as the parent
              const auto& child = children[0];
              if (child.extents(0) < parent_extent) {
                continue;
              }
              const auto parent_values = make_with_random_values<DataVector>(
                  generator, make_not_null(&dist), DataVector(parent_extent));
              for (const auto size : sizes) {
                CAPTURE(size);
                const DataVector restricted = Spectral::project(
                    children_data[0], child, parent, std::array{size},
                    std::array{SegmentSize::Full}, true);
                const DataVector prolonged = Spectral::project(
                    parent_values, parent, child, std::array{SegmentSize::Full},
                    std::array{size});
                CHECK(sum(restricted * parent_values) ==
                      approx(sum(children_data[0] * prolonged))
                          .epsilon(1.e-13)
                          .scale(1.0));
              }
            }
          }
        }
      }
    }
  }
}

// The parent function `function` with the radial logical coordinate of the
// child covering `size` of the parent as its argument
template <size_t Dim>
ParentFunction<Dim> in_child_coordinates(ParentFunction<Dim> function,
                                         const SegmentSize size) {
  return [function = std::move(function),
          size](const tnsr::I<DataVector, Dim, Frame::ElementLogical>& x) {
    auto x_child = x;
    x_child.get(0) =
        2.0 * x.get(0) + (size == SegmentSize::LowerHalf ? 1.0 : -1.0);
    return function(x_child);
  };
}

// A join of the children of a parent with a Zernike radial dimension (of a
// d-dimensional ball), with functions represented on the children and the
// basis functions of the parent (all with parent logical coordinates as their
// argument), and a mesh whose points and weights integrate over the children
template <size_t Dim>
struct ZernikeJoinCase {
  Mesh<Dim> parent;
  Mesh<Dim> lower_child;
  Mesh<Dim> upper_child;
  Parity parity;
  size_t d;
  ParentFunction<Dim> lower_function;
  ParentFunction<Dim> upper_function;
  std::vector<ParentFunction<Dim>> parent_basis;
  // The angular weights of the parent mesh, for zernike_integral
  DataVector parent_angular_weights;
  // A mesh with a Legendre-Gauss radial dimension whose angular points, with
  // the `quadrature_angular_weights`, integrate the products of the functions
  // on the children and the basis functions of the parent exactly
  Mesh<Dim> quadrature_mesh;
  DataVector quadrature_angular_weights;
};

// Joining the children is the L2 projection with the measure r^(d - 1) dr:
// the integral of the product of the joined data and each basis function of
// the parent over the parent equals the sum of the integrals of the product
// of the data on the children and the basis function over the children
template <size_t Dim>
void check_zernike_join_is_l2_projection(
    const ZernikeJoinCase<Dim>& join_case) {
  const auto& [parent, lower_child, upper_child, parity, d, lower_function,
               upper_function, parent_basis, parent_angular_weights,
               quadrature_mesh, quadrature_angular_weights] = join_case;
  CAPTURE(parent);
  CAPTURE(lower_child);
  CAPTURE(upper_child);
  CAPTURE(parity);
  const auto lower_sizes = [] {
    auto sizes = make_array<Dim>(SegmentSize::Full);
    sizes[0] = SegmentSize::LowerHalf;
    return sizes;
  }();
  auto upper_sizes = lower_sizes;
  upper_sizes[0] = SegmentSize::UpperHalf;
  const DataVector joined = join_children(
      lower_function(parent_logical_coordinates(lower_child, lower_sizes)),
      upper_function(parent_logical_coordinates(upper_child, upper_sizes)),
      lower_child, upper_child, parent, 0, parity);
  const auto x_parent = logical_coordinates(parent);
  // The quadrature over each child: r = (x_parent + 1) / 2, and
  // dr = dx_quadrature / 4
  const size_t num_quadrature_points = quadrature_mesh.extents(0);
  const DataVector& radial_weights =
      compute_collocation_points_and_weights<Basis::Legendre,
                                             Quadrature::Gauss>(
          num_quadrature_points)
          .second;
  // The points of the quadrature over each child, and the values of the
  // function on the child times the quadrature weights at them
  const auto quadrature_over_child =
      [&](const ParentFunction<Dim>& child_function,
          const std::array<SegmentSize, Dim>& sizes) {
        auto x = parent_logical_coordinates(quadrature_mesh, sizes);
        DataVector weighted_values = child_function(x);
        for (size_t a = 0; a < quadrature_angular_weights.size(); ++a) {
          for (size_t i = 0; i < num_quadrature_points; ++i) {
            const size_t index = i + num_quadrature_points * a;
            const double r = 0.5 * (x.get(0)[index] + 1.0);
            weighted_values[index] *= 0.25 * radial_weights[i] *
                                      std::pow(r, d - 1) *
                                      quadrature_angular_weights[a];
          }
        }
        return std::pair{std::move(x), std::move(weighted_values)};
      };
  const auto [x_lower, weighted_lower] =
      quadrature_over_child(lower_function, lower_sizes);
  const auto [x_upper, weighted_upper] =
      quadrature_over_child(upper_function, upper_sizes);
  for (size_t k = 0; k < parent_basis.size(); ++k) {
    CAPTURE(k);
    const auto& basis_function = parent_basis[k];
    const double parent_integral = zernike_integral(
        joined * basis_function(x_parent), parent.slice_through(0),
        SegmentSize::Full, d, parent_angular_weights);
    CHECK(parent_integral ==
          approx(sum(weighted_lower * basis_function(x_lower)) +
                 sum(weighted_upper * basis_function(x_upper)))
              .epsilon(1.e-12)
              .scale(1.0));
  }
}

template <typename Generator>
void test_zernike_joins(const gsl::not_null<Generator*> generator) {
  INFO("Joining the children of a Zernike radial dimension");
  for (const size_t n_r : {2_st, 3_st, 4_st}) {
    CAPTURE(n_r);
    // Children with as many points as the parent and more, and an upper child
    // with fewer, as many as (2 N - 1), and more points than it needs to
    // represent the parent exactly
    const std::vector<size_t> lower_extents{n_r, n_r + 1};
    const std::vector<size_t> upper_extents{2, 2 * n_r - 1, 2 * n_r + 1};
    for (const size_t lower_n_r : lower_extents) {
      for (const size_t upper_n_r : upper_extents) {
        CAPTURE(lower_n_r);
        CAPTURE(upper_n_r);
        // The integrands have degree at most
        // max(2 N_lower - 2, N_upper - 1) + 2 N - 2 + 2 in r
        const size_t num_quadrature_points =
            std::max(lower_n_r, (upper_n_r + 1) / 2) + n_r + 1;
        {
          INFO("ZernikeB1");
          for (const auto parity : {Parity::Even, Parity::Odd}) {
            const size_t m = parity == Parity::Odd ? 1 : 0;
            const Mesh<3> parent{{{n_r, 1, 1}},
                                 bases::cartoon_sphere_inner,
                                 quadratures::cartoon_sphere_inner};
            const Mesh<3> lower_child{{{lower_n_r, 1, 1}},
                                      bases::cartoon_sphere_inner,
                                      quadratures::cartoon_sphere_inner};
            const Mesh<3> upper_child{{{upper_n_r, 1, 1}},
                                      bases::cartoon_sphere<>,
                                      quadratures::cartoon_sphere<>};
            std::vector<ParentFunction<3>> parent_basis{};
            for (size_t k = 0; k < n_r - m; ++k) {
              parent_basis.emplace_back(
                  [k,
                   m](const tnsr::I<DataVector, 3, Frame::ElementLogical>& x) {
                    return basis_function_value(Basis::ZernikeB1, k, m,
                                                x.get(0));
                  });
            }
            check_zernike_join_is_l2_projection(ZernikeJoinCase<3>{
                parent, lower_child, upper_child, parity, 1,
                in_child_coordinates(random_tensor_product_function(
                                         lower_child, parity, generator),
                                     SegmentSize::LowerHalf),
                in_child_coordinates(
                    random_tensor_product_function(
                        upper_child, Parity::Uninitialized, generator),
                    SegmentSize::UpperHalf),
                std::move(parent_basis), DataVector(1, 1.0),
                Mesh<3>{{{num_quadrature_points, 1, 1}},
                        bases::cartoon_sphere<>,
                        {{Quadrature::Gauss, Quadrature::SphericalSymmetry,
                          Quadrature::SphericalSymmetry}}},
                DataVector(1, 1.0)});
          }
        }
        {
          INFO("ZernikeB2");
          const size_t n_phi = 4 * n_r - 3;
          const size_t m_max = n_phi / 2;
          const auto disk_basis =
              [](const std::array<size_t, 3>& mode,
                 const tnsr::I<DataVector, 2, Frame::ElementLogical>& x) {
                return disk_function(mode, x.get(0), x.get(1));
              };
          const auto annulus_basis =
              [](const std::array<size_t, 3>& mode,
                 const tnsr::I<DataVector, 2, Frame::ElementLogical>& x) {
                return DataVector{
                    compute_basis_function_value<Basis::Legendre>(mode[0],
                                                                  x.get(0)) *
                    disk_function({{mode[1], mode[1], mode[2]}},
                                  DataVector(x.get(0).size(), 1.0), x.get(1))};
              };
          std::vector<std::array<size_t, 3>> annulus_modes{};
          for (const auto& mode : disk_function_modes(m_max, m_max)) {
            if (mode[0] != mode[1]) {
              continue;
            }
            for (size_t k = 0; k < upper_n_r; ++k) {
              annulus_modes.push_back({{k, mode[1], mode[2]}});
            }
          }
          std::vector<ParentFunction<2>> parent_basis{};
          for (const auto& mode : disk_function_modes(2 * n_r - 2, m_max)) {
            parent_basis.emplace_back(
                [mode, disk_basis](
                    const tnsr::I<DataVector, 2, Frame::ElementLogical>& x) {
                  return disk_basis(mode, x);
                });
          }
          const DataVector angular_weights(
              n_phi, 2.0 * std::numbers::pi / static_cast<double>(n_phi));
          check_zernike_join_is_l2_projection(ZernikeJoinCase<2>{
              disk_mesh(n_r, n_phi), disk_mesh(lower_n_r, n_phi),
              Mesh<2>{{{upper_n_r, n_phi}},
                      bases::annulus<>,
                      quadratures::annulus<>},
              Parity::Uninitialized, 2,
              in_child_coordinates<2>(
                  random_combination<2>(
                      disk_function_modes(2 * lower_n_r - 2, m_max), disk_basis,
                      generator),
                  SegmentSize::LowerHalf),
              in_child_coordinates<2>(
                  random_combination<2>(annulus_modes, annulus_basis,
                                        generator),
                  SegmentSize::UpperHalf),
              std::move(parent_basis), angular_weights,
              Mesh<2>{{{num_quadrature_points, n_phi}},
                      {{Basis::Legendre, Basis::Fourier}},
                      {{Quadrature::Gauss, Quadrature::Equiangular}}},
              angular_weights});
        }
        // Balls with N = 4 take too long, since the functions on the children
        // have many angular modes
        if (n_r <= 3) {
          INFO("ZernikeB3");
          const size_t l_max = 2 * n_r - 2;
          const size_t lower_l_max = 2 * lower_n_r - 2;
          const size_t quadrature_l_max = std::max(l_max, lower_l_max);
          const auto ball_basis =
              [](const std::array<size_t, 3>& mode,
                 const tnsr::I<DataVector, 3, Frame::ElementLogical>& x) {
                return DataVector{
                    compute_basis_function_value<Basis::ZernikeB3>(
                        mode[0], mode[1], x.get(0)) *
                    real_ylm(mode, x.get(1), x.get(2))};
              };
          const auto shell_basis =
              [](const std::array<size_t, 3>& mode,
                 const tnsr::I<DataVector, 3, Frame::ElementLogical>& x) {
                return DataVector{compute_basis_function_value<Basis::Legendre>(
                                      mode[0], x.get(0)) *
                                  real_ylm(mode, x.get(1), x.get(2))};
              };
          std::vector<ParentFunction<3>> parent_basis{};
          for (const auto& mode : spherical_modes(l_max + 1, l_max, true)) {
            parent_basis.emplace_back(
                [mode, ball_basis](
                    const tnsr::I<DataVector, 3, Frame::ElementLogical>& x) {
                  return ball_basis(mode, x);
                });
          }
          check_zernike_join_is_l2_projection(ZernikeJoinCase<3>{
              ball_mesh(n_r), ball_mesh(lower_n_r),
              Mesh<3>{{{upper_n_r, l_max + 1, 2 * l_max + 1}},
                      bases::spherical_shell<>,
                      quadratures::spherical_shell<>},
              Parity::Uninitialized, 3,
              in_child_coordinates<3>(
                  random_combination<3>(
                      spherical_modes(lower_l_max + 1, lower_l_max, true),
                      ball_basis, generator),
                  SegmentSize::LowerHalf),
              in_child_coordinates<3>(
                  random_combination<3>(
                      spherical_modes(upper_n_r, l_max, false), shell_basis,
                      generator),
                  SegmentSize::UpperHalf),
              std::move(parent_basis), spherical_surface_weights(l_max),
              Mesh<3>{{{num_quadrature_points, quadrature_l_max + 1,
                        2 * quadrature_l_max + 1}},
                      bases::spherical_shell<>,
                      {{Quadrature::Gauss, Quadrature::Gauss,
                        Quadrature::Equiangular}}},
              spherical_surface_weights(quadrature_l_max)});
        }
      }
    }
  }
}

// If the upper child of a parent with a Zernike radial dimension has fewer
// than 2 N - 1 radial points, the projection isn't exact, but is the
// (unweighted) L2 projection in the radial dimension: at each angular point,
// the error is orthogonal to the Legendre polynomials P_k(x) with k < N_upper,
// where x is the logical coordinate of the upper child.
template <size_t Dim>
void check_upper_child_is_l2_projection(const Mesh<Dim>& parent,
                                        const Mesh<Dim>& upper_child,
                                        const Parity parity,
                                        const ParentFunction<Dim>& function) {
  CAPTURE(parent);
  CAPTURE(upper_child);
  CAPTURE(parity);
  auto sizes = make_array<Dim>(SegmentSize::Full);
  sizes[0] = SegmentSize::UpperHalf;
  const DataVector projected = Spectral::project(
      function(logical_coordinates(parent)), parent, upper_child,
      make_array<Dim>(SegmentSize::Full), sizes, false, parity);
  // Evaluate the function and the projection at Gauss points of the upper
  // child, which integrate the products of the error and the P_k exactly
  const size_t n_r = upper_child.extents(0);
  const size_t num_angular_points = upper_child.number_of_grid_points() / n_r;
  const size_t num_quadrature_points = n_r + parent.extents(0);
  const auto [x, weights] = compute_collocation_points_and_weights<
      Basis::Legendre, Quadrature::Gauss>(num_quadrature_points);
  const Matrix interpolation =
      interpolation_matrix(upper_child.slice_through(0), x);
  const auto x_upper_child = parent_logical_coordinates(upper_child, sizes);
  tnsr::I<DataVector, Dim, Frame::ElementLogical> x_quadrature(
      num_quadrature_points * num_angular_points);
  for (size_t a = 0; a < num_angular_points; ++a) {
    for (size_t q = 0; q < num_quadrature_points; ++q) {
      x_quadrature.get(0)[q + num_quadrature_points * a] = 0.5 * (x[q] + 1.0);
      for (size_t d = 1; d < Dim; ++d) {
        x_quadrature.get(d)[q + num_quadrature_points * a] =
            x_upper_child.get(d)[n_r * a];
      }
    }
  }
  const DataVector exact = function(x_quadrature);
  DataVector error(exact.size());
  for (size_t a = 0; a < num_angular_points; ++a) {
    for (size_t q = 0; q < num_quadrature_points; ++q) {
      double interpolated = 0.0;
      for (size_t i = 0; i < n_r; ++i) {
        interpolated += interpolation(q, i) * projected[i + n_r * a];
      }
      error[q + num_quadrature_points * a] =
          exact[q + num_quadrature_points * a] - interpolated;
    }
  }
  double worst_inner_product = 0.0;
  for (size_t k = 0; k < n_r; ++k) {
    const DataVector legendre =
        compute_basis_function_value<Basis::Legendre>(k, x);
    for (size_t a = 0; a < num_angular_points; ++a) {
      double inner_product = 0.0;
      for (size_t q = 0; q < num_quadrature_points; ++q) {
        inner_product +=
            weights[q] * legendre[q] * error[q + num_quadrature_points * a];
      }
      worst_inner_product =
          std::max(worst_inner_product, std::abs(inner_product));
    }
  }
  CHECK(worst_inner_product <= 1.e-12 * (1.0 + max(abs(exact))));
  // The child is too coarse for the projection to be exact
  CHECK(max(abs(error)) > 1.e-8);
}

template <typename Generator>
void test_split_to_coarse_upper_child(
    const gsl::not_null<Generator*> generator) {
  INFO("Split to an upper child with fewer than 2 N - 1 radial points");
  for (const size_t n_r : {3_st, 4_st}) {
    for (const size_t upper_n_r : {2_st, 2 * n_r - 2}) {
      CAPTURE(upper_n_r);
      for (const auto parity : {Parity::Even, Parity::Odd}) {
        const Mesh<3> sphere{{{n_r, 1, 1}},
                             bases::cartoon_sphere_inner,
                             quadratures::cartoon_sphere_inner};
        // Odd data has degree at most 2 N - 3, which 2 N - 2 points represent
        // exactly
        check_upper_child_is_l2_projection(
            sphere,
            Mesh<3>{{{parity == Parity::Odd ? std::min(upper_n_r, 2 * n_r - 3)
                                            : upper_n_r,
                      1, 1}},
                    bases::cartoon_sphere<>,
                    quadratures::cartoon_sphere<>},
            parity, random_tensor_product_function(sphere, parity, generator));
      }
      std::vector<SplitCase<2>> disk_cases{};
      add_disk_split_cases(make_not_null(&disk_cases), generator);
      for (const auto& disk_case : disk_cases) {
        if (disk_case.parent.extents(0) != n_r) {
          continue;
        }
        check_upper_child_is_l2_projection(
            disk_case.parent,
            Mesh<2>{{{upper_n_r, disk_case.parent.extents(1)}},
                    bases::annulus<>,
                    quadratures::annulus<>},
            Parity::Uninitialized, disk_case.function);
      }
      std::vector<SplitCase<3>> ball_cases{};
      add_ball_split_cases(make_not_null(&ball_cases), generator);
      for (const auto& ball_case : ball_cases) {
        if (ball_case.parent.extents(0) != n_r) {
          continue;
        }
        const size_t l_max = ball_case.parent.extents(1) - 1;
        check_upper_child_is_l2_projection(
            ball_case.parent,
            Mesh<3>{{{upper_n_r, l_max + 1, 2 * l_max + 1}},
                    bases::spherical_shell<>,
                    quadratures::spherical_shell<>},
            Parity::Uninitialized, ball_case.function);
      }
    }
  }
}

// Splitting a Variables projects each component as a DataVector, with the
// parity of the component for a ZernikeB1 dimension: the x component of a
// vector is odd, the other components even
template <size_t Dim, typename Generator>
void check_split_variables(const Mesh<Dim>& parent, const Mesh<Dim>& child,
                           const std::array<SegmentSize, Dim>& child_sizes,
                           const gsl::not_null<Generator*> generator) {
  CAPTURE(parent);
  CAPTURE(child);
  CAPTURE(child_sizes);
  using vars_tags = tmpl::list<ScalarVar, VectorVar<Dim>>;
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  Variables<vars_tags> parent_vars(parent.number_of_grid_points());
  fill_with_random_values(make_not_null(&parent_vars), generator,
                          make_not_null(&dist));
  const auto child_vars =
      Spectral::project(parent_vars, parent, child,
                        make_array<Dim>(SegmentSize::Full), child_sizes);
  const bool has_parity = parent.basis(0) == Basis::ZernikeB1;
  tmpl::for_each<vars_tags>([&](auto tag_v) {
    using tag = tmpl::type_from<decltype(tag_v)>;
    CAPTURE(db::tag_name<tag>());
    for (size_t i = 0; i < get<tag>(parent_vars).size(); ++i) {
      CAPTURE(i);
      const Parity parity =
          has_parity
              ? (std::is_same_v<tag, VectorVar<Dim>> and i == 0 ? Parity::Odd
                                                                : Parity::Even)
              : Parity::Uninitialized;
      check_data(get<tag>(child_vars)[i],
                 Spectral::project(get<tag>(parent_vars)[i], parent, child,
                                   make_array<Dim>(SegmentSize::Full),
                                   child_sizes, false, parity),
                 1.e-14);
    }
  });
}

template <typename Generator>
void test_split_variables(const gsl::not_null<Generator*> generator) {
  INFO("Split Variables");
  std::vector<SplitCase<2>> cases_2d{};
  std::vector<SplitCase<3>> cases_3d{};
  add_disk_split_cases(make_not_null(&cases_2d), generator);
  add_zernike_b1_split_cases(make_not_null(&cases_3d), Quadrature::Gauss,
                             generator);
  add_full_cylinder_split_cases<Basis::Legendre>(
      make_not_null(&cases_3d), Quadrature::GaussLobatto, generator);
  add_ball_split_cases(make_not_null(&cases_3d), generator);
  add_tensor_product_split_cases<3>(
      make_not_null(&cases_3d), make_array<3>(Basis::Chebyshev),
      make_array<3>(Quadrature::GaussLobatto), {3}, generator);
  const auto check_cases = [&generator](const auto& cases) {
    for (const auto& split_case : cases) {
      constexpr size_t Dim = std::decay_t<decltype(split_case.parent)>::dim;
      auto sizes = make_array<Dim>(SegmentSize::Full);
      gsl::at(sizes, split_case.split_dim) = SegmentSize::LowerHalf;
      check_split_variables(split_case.parent, split_case.lower_child, sizes,
                            generator);
      gsl::at(sizes, split_case.split_dim) = SegmentSize::UpperHalf;
      check_split_variables(split_case.parent, split_case.upper_child, sizes,
                            generator);
    }
  };
  check_cases(cases_2d);
  check_cases(cases_3d);
}
}  // namespace

// [[TimeOut, 10]]
SPECTRE_TEST_CASE("Unit.Numerical.Spectral.AmrProjection",
                  "[NumericalAlgorithms][Spectral][Unit]") {
  MAKE_GENERATOR(generator);
  test_hypercubes(make_not_null(&generator));
  test_annulus_and_cylindrical_shell<Basis::Legendre>(
      make_not_null(&generator));
  test_annulus_and_cylindrical_shell<Basis::Chebyshev>(
      make_not_null(&generator));
  test_cartoon<Basis::Legendre>(make_not_null(&generator));
  test_cartoon<Basis::Chebyshev>(make_not_null(&generator));
  test_cartoon_inner(make_not_null(&generator));
  test_spherical_harmonics(make_not_null(&generator));
  test_zernike_b2(make_not_null(&generator));
  test_zernike_b3(make_not_null(&generator));
}

// [[TimeOut, 10]]
SPECTRE_TEST_CASE("Unit.Numerical.Spectral.AmrProjection.Split",
                  "[NumericalAlgorithms][Spectral][Unit]") {
  MAKE_GENERATOR(generator);
  test_split_tensor_products<Basis::Legendre>();
  test_split_tensor_products<Basis::Chebyshev>();
  for (const auto quadrature : {Quadrature::Gauss, Quadrature::GaussLobatto}) {
    test_split_spherical_shell<Basis::Legendre>(quadrature);
    test_split_spherical_shell<Basis::Chebyshev>(quadrature);
    test_split_zernike_b1<Basis::Legendre>(quadrature);
    test_split_zernike_b1<Basis::Chebyshev>(quadrature);
    test_split_full_cylinder<Basis::Legendre>(quadrature);
    test_split_full_cylinder<Basis::Chebyshev>(quadrature);
  }
  test_split_disk();
  test_split_ball();
  test_split_cases(make_not_null(&generator));
  test_split_to_coarse_upper_child(make_not_null(&generator));
  test_split_variables(make_not_null(&generator));
  test_joins(make_not_null(&generator));
  test_zernike_joins(make_not_null(&generator));
}
}  // namespace Spectral
