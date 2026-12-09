// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <random>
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
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "NumericalAlgorithms/Spectral/Projection.hpp"
#include "NumericalAlgorithms/Spectral/Quadrature.hpp"
#include "NumericalAlgorithms/Spectral/SegmentSize.hpp"
#include "Utilities/ConstantExpressions.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/MakeArray.hpp"
#include "Utilities/TMPL.hpp"

// Tests the p-projection (SegmentSize::Full in every dimension) used by AMR to
// transfer data between meshes that share a basis and quadrature but differ in
// their number of grid points.
//
// The p-projection truncates (or zero-pads) the modes of the basis, so it is
// the L2 projection with the weight function of the basis: w(x) = 1 for
// Legendre and Fourier, and w(x) = 1 / sqrt(1 - x^2) for Chebyshev. Integrals,
// inner products and norms in these tests use this weight function in every
// dimension.
//
// Fourier meshes use Equiangular quadrature and, as for AMR, an odd number of
// points N = 2 M + 1, which represents all harmonics up to M.
namespace Spectral {
namespace {
// The quadratures to test for each basis
template <Basis BasisType>
std::vector<Quadrature> quadratures() {
  if constexpr (BasisType == Basis::Fourier) {
    return {Quadrature::Equiangular};
  } else {
    return {Quadrature::Gauss, Quadrature::GaussLobatto};
  }
}

// The step between tested extents: AMR changes the extents of a Fourier mesh
// by 2, keeping them odd
template <Basis BasisType>
constexpr size_t extent_step = BasisType == Basis::Fourier ? 2 : 1;

// The quadrature used to integrate exactly (see exact_integration_mesh)
template <Basis BasisType>
constexpr Quadrature integration_quadrature =
    BasisType == Basis::Fourier ? Quadrature::Equiangular : Quadrature::Gauss;

// Whether the quadrature of a mesh with `target_extent` points integrates
// (with the weight function) every function represented on a mesh with
// `source_extent` points exactly
template <Basis BasisType>
bool quadrature_is_exact(const Quadrature quadrature,
                         const size_t source_extent,
                         const size_t target_extent) {
  if constexpr (BasisType == Basis::Fourier) {
    // An N-point Equiangular quadrature integrates harmonics up to N - 1
    // exactly, and the source has harmonics up to (N_s - 1) / 2
    return (source_extent - 1) / 2 <= target_extent - 1;
  } else {
    // The source has polynomials up to degree N_s - 1, and an N-point
    // quadrature is exact up to degree 2 N - 1 (Gauss) or 2 N - 3
    // (GaussLobatto)
    const size_t max_exact_degree = quadrature == Quadrature::Gauss
                                        ? 2 * target_extent - 1
                                        : 2 * target_extent - 3;
    return source_extent - 1 <= max_exact_degree;
  }
}

// In 1D, all pairs of extents up to this value are tested, plus pairs with the
// two largest extents (Fourier meshes have up to 81 points, and testing all
// pairs would take too long)
constexpr size_t max_all_pairs_extent_1d = 41;
// Largest extent drawn for randomly chosen multi-dimensional meshes
constexpr size_t max_random_extent_2d = 12;
constexpr size_t max_random_extent_3d = 8;
constexpr size_t number_of_random_mesh_pairs = 6;

struct ScalarVar : db::SimpleTag {
  using type = Scalar<DataVector>;
};

template <size_t Dim>
struct VectorVar : db::SimpleTag {
  using type = tnsr::I<DataVector, Dim>;
};

// Works for both a DataVector and a Variables, as AMR projects both
template <size_t Dim, typename T>
T p_project(const T& source_data, const Mesh<Dim>& source,
            const Mesh<Dim>& target) {
  return Spectral::project(source_data, source, target,
                           make_array<Dim>(SegmentSize::Full),
                           make_array<Dim>(SegmentSize::Full));
}

// Interpolate `source_data` to the collocation points of `target`, with
// barycentric interpolation matrices applied one dimension at a time. This
// doesn't use the projection code.
template <size_t Dim>
DataVector interpolate(const DataVector& source_data, const Mesh<Dim>& source,
                       const Mesh<Dim>& target) {
  std::array<Matrix, Dim> interpolation_matrices{};
  for (size_t d = 0; d < Dim; ++d) {
    gsl::at(interpolation_matrices, d) = interpolation_matrix(
        source.slice_through(d), collocation_points(target.slice_through(d)));
  }
  return apply_matrices(interpolation_matrices, source_data, source.extents());
}

template <size_t Dim>
using LogicalCoords = tnsr::I<DataVector, Dim, Frame::ElementLogical>;

// The tensor-product basis function prod_d Phi_{k_d}(x_d) at the points `x`
template <Basis BasisType, size_t Dim>
DataVector basis_function(const LogicalCoords<Dim>& x, const Index<Dim>& k) {
  DataVector result(x.begin()->size(), 1.0);
  for (size_t d = 0; d < Dim; ++d) {
    result *= compute_basis_function_value<BasisType>(k[d], x.get(d));
  }
  return result;
}

// A mesh on which weighted integrals (see weighted_integration_weights) of
// products of two functions, each represented on `source` or `target`, are
// computed exactly. In each dimension it has N = max(N_s, N_t) points, so both
// functions are represented exactly on it (interpolation to this mesh is
// exact), and:
// - Legendre and Chebyshev: both functions are polynomials of degree at most
//   N - 1, and their product of degree 2 N - 2 is integrated exactly by the
//   N-point Gauss quadrature (exact up to degree 2 N - 1).
// - Fourier: both functions have harmonics up to (N - 1) / 2, and their
//   product, with harmonics up to N - 1, is integrated exactly by the N-point
//   Equiangular quadrature (exact up to harmonic N - 1).
template <Basis BasisType, size_t Dim>
Mesh<Dim> exact_integration_mesh(const Mesh<Dim>& source,
                                 const Mesh<Dim>& target) {
  std::array<size_t, Dim> extents{};
  for (size_t d = 0; d < Dim; ++d) {
    gsl::at(extents, d) = std::max(source.extents(d), target.extents(d));
  }
  return Mesh<Dim>{extents, BasisType, integration_quadrature<BasisType>};
}

// Weights for the integral of a function on `mesh` times the weight function
// of `BasisType` in every dimension: the tensor product of the weights of the
// quadrature of `BasisType`, which include the weight function. `mesh` must be
// a mesh from exact_integration_mesh. The weighted integral of `data` is
// `sum(weights * data)`.
template <Basis BasisType, size_t Dim>
DataVector weighted_integration_weights(const Mesh<Dim>& mesh) {
  DataVector weights(mesh.number_of_grid_points(), 1.0);
  for (size_t d = 0; d < Dim; ++d) {
    const DataVector weights_d =
        compute_collocation_points_and_weights<
            BasisType, integration_quadrature<BasisType>>(mesh.extents(d))
            .second;
    for (IndexIterator<Dim> i(mesh.extents()); i; ++i) {
      weights[i.collapsed_index()] *= weights_d[(*i)[d]];
    }
  }
  return weights;
}

// The monomial prod_d x_d^{a_d} at the points `x`
template <size_t Dim>
DataVector monomial(const LogicalCoords<Dim>& x, const Index<Dim>& powers) {
  DataVector result(x.begin()->size(), 1.0);
  for (size_t d = 0; d < Dim; ++d) {
    result *= pow(x.get(d), powers[d]);
  }
  return result;
}

// The values of `function(index)` at `num_points` points for every multi-index
// in `indices`, one after the other. Spectral::project treats this as data
// with several components, so all functions are projected at once.
template <size_t Dim, typename F>
DataVector stack(const size_t num_points, const Index<Dim>& indices,
                 const F& function) {
  DataVector result(num_points * indices.product());
  size_t offset = 0;
  for (IndexIterator<Dim> index(indices); index; ++index) {
    const DataVector values = function(*index);
    for (size_t i = 0; i < num_points; ++i) {
      result[offset + i] = values[i];
    }
    offset += num_points;
  }
  return result;
}

// Check that the stacked functions `actual` and `expected` (see stack) agree:
// each value must satisfy |a - e| <= epsilon * (1 + max(|a|, |e|)). Only the
// worst function is reported, which keeps the output of a failure small.
template <size_t Dim>
void check_stacked(const DataVector& actual, const DataVector& expected,
                   const size_t num_points, const Index<Dim>& indices,
                   const double epsilon) {
  REQUIRE(actual.size() == expected.size());
  REQUIRE(actual.size() == num_points * indices.product());
  double max_error = 0.0;
  Index<Dim> worst_index{};
  size_t offset = 0;
  for (IndexIterator<Dim> index(indices); index; ++index) {
    for (size_t i = offset; i < offset + num_points; ++i) {
      const double error =
          std::abs(actual[i] - expected[i]) /
          (1.0 + std::max(std::abs(actual[i]), std::abs(expected[i])));
      // A NaN error counts as the worst, so the check fails
      if (std::isnan(error) or error > max_error) {
        max_error = error;
        worst_index = *index;
      }
    }
    offset += num_points;
  }
  CAPTURE(worst_index);
  CHECK(max_error <= epsilon);
}

// Pairs of (source, target) meshes to test. In 1D all pairs of extents up to
// max_all_pairs_extent_1d and the two largest extents are tested. In higher
// dimensions some random pairs are tested, plus hand-picked pairs: one that
// refines the first dimension and coarsens the last (and keeps the middle one
// in 3D) and its reverse, one that keeps every dimension, one that coarsens
// every dimension beyond what the target quadrature integrates exactly (see
// quadrature_is_exact), and ones that refine from and coarsen to the smallest
// allowed mesh. Extents range from the smallest number of points the
// quadrature allows (1 for Gauss and Equiangular, 2 for GaussLobatto) to the
// largest, in steps of extent_step. If `target_at_least_as_fine` is true, only
// pairs where the target has at least as many points as the source in every
// dimension are returned, and the hand-picked pairs refine or keep every
// dimension.
template <Basis BasisType, size_t Dim, typename Generator>
std::vector<std::pair<Mesh<Dim>, Mesh<Dim>>> mesh_pairs(
    const Quadrature quadrature, const gsl::not_null<Generator*> generator,
    const bool target_at_least_as_fine) {
  constexpr size_t step = extent_step<BasisType>;
  const size_t min_extent = limits::min(BasisType, quadrature);
  const size_t max_extent = limits::max(BasisType, quadrature);
  // Map the hand-picked extents below to odd extents for Fourier
  const auto adjust = [](const size_t extent) {
    return step == 1 ? extent : 2 * extent - 1;
  };
  const auto make_mesh = [&quadrature](const std::array<size_t, Dim>& extents) {
    return Mesh<Dim>{extents, BasisType, quadrature};
  };
  std::vector<std::pair<Mesh<Dim>, Mesh<Dim>>> result{};
  if constexpr (Dim == 1) {
    std::vector<size_t> extents{};
    for (size_t extent = min_extent; extent <= max_extent; extent += step) {
      if (extent <= max_all_pairs_extent_1d or extent + 2 * step > max_extent) {
        extents.push_back(extent);
      }
    }
    for (const size_t source_extent : extents) {
      for (const size_t target_extent : extents) {
        if (not target_at_least_as_fine or target_extent >= source_extent) {
          result.emplace_back(make_mesh({{source_extent}}),
                              make_mesh({{target_extent}}));
        }
      }
    }
  } else {
    // Hand-picked pairs
    std::array<size_t, Dim> source_extents{};
    std::array<size_t, Dim> target_extents{};
    for (size_t d = 0; d < Dim; ++d) {
      gsl::at(source_extents, d) = adjust(3 + d);
      // (3, 4) -> (5, 3) in 2D and (3, 4, 5) -> (5, 4, 3) in 3D before
      // adjust, e.g. (5, 7) -> (9, 5) in 2D for Fourier
      gsl::at(target_extents, d) =
          adjust(target_at_least_as_fine ? 5 + 2 * d : 5 - 2 * d / (Dim - 1));
    }
    result.emplace_back(make_mesh(source_extents), make_mesh(target_extents));
    result.emplace_back(make_mesh(source_extents), make_mesh(source_extents));
    if (not target_at_least_as_fine) {
      result.emplace_back(make_mesh(target_extents), make_mesh(source_extents));
      // Beyond what the target quadrature integrates exactly (see
      // quadrature_is_exact)
      result.emplace_back(make_mesh(make_array<Dim>(adjust(7))),
                          make_mesh(make_array<Dim>(adjust(3))));
    }
    // Refining from and coarsening to the smallest allowed mesh
    result.emplace_back(make_mesh(make_array<Dim>(min_extent)),
                        make_mesh(make_array<Dim>(min_extent + step)));
    if (not target_at_least_as_fine) {
      result.emplace_back(make_mesh(make_array<Dim>(min_extent + step)),
                          make_mesh(make_array<Dim>(min_extent)));
    }
    // Random pairs, with extents min_extent + step * j for j in
    // [0, max_random_j]
    const size_t max_random_j =
        (std::min(max_extent,
                  Dim == 2 ? max_random_extent_2d : max_random_extent_3d) -
         min_extent) /
        step;
    const auto extent = [&min_extent](const size_t j) {
      return min_extent + step * j;
    };
    std::uniform_int_distribution<size_t> j_dist(0, max_random_j);
    for (size_t i = 0; i < number_of_random_mesh_pairs; ++i) {
      for (size_t d = 0; d < Dim; ++d) {
        const size_t source_j = j_dist(*generator);
        gsl::at(source_extents, d) = extent(source_j);
        gsl::at(target_extents, d) = extent(
            target_at_least_as_fine ? std::uniform_int_distribution<size_t>(
                                          source_j, max_random_j)(*generator)
                                    : j_dist(*generator));
      }
      result.emplace_back(make_mesh(source_extents), make_mesh(target_extents));
    }
  }
  return result;
}

// Monomials of degree (per dimension) up to that representable on both meshes
// are projected exactly.
template <Basis BasisType, size_t Dim, typename Generator>
void test_monomials_exact(const Quadrature quadrature,
                          const gsl::not_null<Generator*> generator) {
  INFO("Monomials are projected exactly");
  CAPTURE(Dim);
  for (const auto& [source, target] :
       mesh_pairs<BasisType, Dim>(quadrature, generator, false)) {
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
    const Index<Dim> powers{num_common_modes};
    check_stacked(p_project(stack(source.number_of_grid_points(), powers,
                                  [&x_source](const Index<Dim>& power) {
                                    return monomial(x_source, power);
                                  }),
                            source, target),
                  stack(target.number_of_grid_points(), powers,
                        [&x_target](const Index<Dim>& power) {
                          return monomial(x_target, power);
                        }),
                  target.number_of_grid_points(), powers, 1.e-13);
  }
}

// Projecting random data to a mesh with at least as many points in every
// dimension and back recovers the data. Projecting to a mesh that is coarser
// in some dimension and back does not (generically) recover the data.
template <Basis BasisType, size_t Dim, typename Generator>
void test_roundtrip(const Quadrature quadrature,
                    const gsl::not_null<Generator*> generator) {
  INFO("Roundtrip projection");
  CAPTURE(Dim);
  const Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.0);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  for (const auto& [source, target] :
       mesh_pairs<BasisType, Dim>(quadrature, generator, true)) {
    CAPTURE(source);
    CAPTURE(target);
    const auto source_data = make_with_random_values<DataVector>(
        generator, make_not_null(&dist), source.number_of_grid_points());
    const DataVector roundtrip_data =
        p_project(p_project(source_data, source, target), target, source);
    CHECK_ITERABLE_CUSTOM_APPROX(roundtrip_data, source_data, custom_approx);
  }
  {
    INFO("Roundtrip through a coarser mesh loses information");
    for (const auto& [source, target] :
         mesh_pairs<BasisType, Dim>(quadrature, generator, false)) {
      bool is_coarser = false;
      for (size_t d = 0; d < Dim; ++d) {
        is_coarser = is_coarser or target.extents(d) < source.extents(d);
      }
      if (not is_coarser) {
        continue;
      }
      CAPTURE(source);
      CAPTURE(target);
      const auto source_data = make_with_random_values<DataVector>(
          generator, make_not_null(&dist), source.number_of_grid_points());
      const DataVector roundtrip_data =
          p_project(p_project(source_data, source, target), target, source);
      CHECK(max(abs(roundtrip_data - source_data)) > 1.e-8);
    }
  }
}

// Projecting the basis function Phi_k to the target mesh gives zero if any
// k_d exceeds the highest mode of the target mesh in dimension d, and gives
// Phi_k on the target mesh otherwise.
template <Basis BasisType, size_t Dim, typename Generator>
void test_basis_functions(const Quadrature quadrature,
                          const gsl::not_null<Generator*> generator) {
  INFO("Projection of basis functions");
  CAPTURE(Dim);
  for (const auto& [source, target] :
       mesh_pairs<BasisType, Dim>(quadrature, generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    // All basis functions of the source mesh at once
    const auto x_source = logical_coordinates(source);
    const auto x_target = logical_coordinates(target);
    const DataVector projected_data =
        p_project(stack(source.number_of_grid_points(), source.extents(),
                        [&x_source](const Index<Dim>& k) {
                          return basis_function<BasisType>(x_source, k);
                        }),
                  source, target);
    const DataVector expected_data =
        stack(target.number_of_grid_points(), source.extents(),
              [&target, &x_target](const Index<Dim>& k) {
                for (size_t d = 0; d < Dim; ++d) {
                  if (k[d] >= target.extents(d)) {
                    return DataVector(target.number_of_grid_points(), 0.0);
                  }
                }
                return basis_function<BasisType>(x_target, k);
              });
    check_stacked(projected_data, expected_data, target.number_of_grid_points(),
                  source.extents(), 1.e-13);
  }
}

// Projecting to a mesh with at least as many points in every dimension is the
// same as interpolating the source data to the target collocation points, since
// every function on the source mesh is represented exactly on the target mesh.
template <Basis BasisType, size_t Dim, typename Generator>
void test_prolongation_is_interpolation(
    const Quadrature quadrature, const gsl::not_null<Generator*> generator) {
  INFO("Prolongation is interpolation");
  CAPTURE(Dim);
  const Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.0);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  for (const auto& [source, target] :
       mesh_pairs<BasisType, Dim>(quadrature, generator, true)) {
    CAPTURE(source);
    CAPTURE(target);
    const auto source_data = make_with_random_values<DataVector>(
        generator, make_not_null(&dist), source.number_of_grid_points());
    CHECK_ITERABLE_CUSTOM_APPROX(p_project(source_data, source, target),
                                 interpolate(source_data, source, target),
                                 custom_approx);
  }
}

// Projection keeps the weighted integral over the element (the integral for
// Legendre and Fourier), whether the target has more or fewer points than the
// source, because it keeps the lowest (constant) mode.
//
// As a control, interpolating to a coarser mesh does not (generically) keep the
// weighted integral. This only holds if, in some dimension, the target
// quadrature cannot integrate the source functions exactly (see
// quadrature_is_exact). Otherwise interpolation also keeps the weighted
// integral.
//
// For Chebyshev, projecting to a coarser mesh does not (generically) keep the
// unweighted integral: it drops the modes T_k with N_t <= k < N_s, and T_k has
// a nonzero integral for even k.
template <Basis BasisType, size_t Dim, typename Generator>
void test_integral_is_conserved(const Quadrature quadrature,
                                const gsl::not_null<Generator*> generator) {
  INFO("Weighted integral is conserved");
  CAPTURE(Dim);
  const Approx custom_approx = Approx::custom().epsilon(1.e-13).scale(1.0);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  for (const auto& [source, target] :
       mesh_pairs<BasisType, Dim>(quadrature, generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    const auto integration_mesh =
        exact_integration_mesh<BasisType>(source, target);
    // Weighted integral of data on `mesh`, interpolated exactly to the
    // integration mesh
    const DataVector weights =
        weighted_integration_weights<BasisType>(integration_mesh);
    const auto integral = [&integration_mesh, &weights](const DataVector& data,
                                                        const Mesh<Dim>& mesh) {
      return sum(weights * interpolate(data, mesh, integration_mesh));
    };
    const auto source_data = make_with_random_values<DataVector>(
        generator, make_not_null(&dist), source.number_of_grid_points());
    const DataVector projected_data = p_project(source_data, source, target);
    const double source_integral = integral(source_data, source);
    CHECK(integral(projected_data, target) == custom_approx(source_integral));
    bool target_quadrature_is_inexact = false;
    for (size_t d = 0; d < Dim; ++d) {
      target_quadrature_is_inexact =
          target_quadrature_is_inexact or
          not quadrature_is_exact<BasisType>(quadrature, source.extents(d),
                                             target.extents(d));
    }
    if (target_quadrature_is_inexact) {
      INFO("Interpolation to a coarser mesh does not conserve the integral");
      CHECK(
          std::abs(integral(interpolate(source_data, source, target), target) -
                   source_integral) > 1.e-8);
    }
    if constexpr (BasisType == Basis::Chebyshev) {
      bool drops_even_mode = false;
      for (size_t d = 0; d < Dim; ++d) {
        for (size_t k = target.extents(d); k < source.extents(d); ++k) {
          drops_even_mode = drops_even_mode or k % 2 == 0;
        }
      }
      if (drops_even_mode) {
        INFO("Chebyshev projection does not conserve the unweighted integral");
        // The quadrature of each mesh computes the unweighted integral of the
        // polynomial represented by its data exactly
        CHECK(std::abs(definite_integral(projected_data, target) -
                       definite_integral(source_data, source)) > 1.e-8);
      }
    }
  }
}

// Projecting a Variables holding several tensors (as the AMR projectors do)
// gives the same result as projecting each tensor component on its own.
template <Basis BasisType, size_t Dim, typename Generator>
void test_variables(const Quadrature quadrature,
                    const gsl::not_null<Generator*> generator) {
  INFO("Projection of Variables");
  CAPTURE(Dim);
  using vars_tags = tmpl::list<ScalarVar, VectorVar<Dim>>;
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  for (const auto& [source, target] :
       mesh_pairs<BasisType, Dim>(quadrature, generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    Variables<vars_tags> source_vars(source.number_of_grid_points());
    fill_with_random_values(make_not_null(&source_vars), generator,
                            make_not_null(&dist));
    const auto projected_vars = p_project(source_vars, source, target);
    REQUIRE(projected_vars.number_of_grid_points() ==
            target.number_of_grid_points());
    tmpl::for_each<vars_tags>([&](auto tag_v) {
      using tag = tmpl::type_from<decltype(tag_v)>;
      CAPTURE(db::tag_name<tag>());
      const auto& source_tensor = get<tag>(source_vars);
      const auto& projected_tensor = get<tag>(projected_vars);
      for (size_t i = 0; i < source_tensor.size(); ++i) {
        CAPTURE(i);
        CHECK_ITERABLE_APPROX(projected_tensor[i],
                              p_project(source_tensor[i], source, target));
      }
    });
  }
}

// Projecting to the target and back to the source is a projection operator Q
// on the source space (onto the functions representable on both meshes), so
// applying it twice is the same as applying it once: Q Q f = Q f.
template <Basis BasisType, size_t Dim, typename Generator>
void test_idempotence(const Quadrature quadrature,
                      const gsl::not_null<Generator*> generator) {
  INFO("Projection is idempotent");
  CAPTURE(Dim);
  const Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.0);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  for (const auto& [source, target] :
       mesh_pairs<BasisType, Dim>(quadrature, generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    const auto apply_q = [&source, &target](const DataVector& data) {
      return p_project(p_project(data, source, target), target, source);
    };
    const auto source_data = make_with_random_values<DataVector>(
        generator, make_not_null(&dist), source.number_of_grid_points());
    const DataVector q_data = apply_q(source_data);
    CHECK_ITERABLE_CUSTOM_APPROX(apply_q(q_data), q_data, custom_approx);
  }
}

// The defining property of the (weighted) L2 projection P: the error f - P f is
// orthogonal to every function on the target mesh, i.e. to every basis
// function Phi_k with k_d < N_t,d. The weighted integrals are computed exactly
// on the mesh from exact_integration_mesh. Unlike a check with the quadrature
// of the source or target mesh, this also holds for GaussLobatto meshes, whose
// quadrature is not exact for these integrals.
template <Basis BasisType, size_t Dim, typename Generator>
void test_galerkin_orthogonality(const Quadrature quadrature,
                                 const gsl::not_null<Generator*> generator) {
  INFO("Error is orthogonal to the target space");
  CAPTURE(Dim);
  const Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.0);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  for (const auto& [source, target] :
       mesh_pairs<BasisType, Dim>(quadrature, generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    const auto integration_mesh =
        exact_integration_mesh<BasisType>(source, target);
    const auto source_data = make_with_random_values<DataVector>(
        generator, make_not_null(&dist), source.number_of_grid_points());
    const DataVector error =
        interpolate(source_data, source, integration_mesh) -
        interpolate(p_project(source_data, source, target), target,
                    integration_mesh);
    const DataVector weighted_error =
        weighted_integration_weights<BasisType>(integration_mesh) * error;
    const auto x = logical_coordinates(integration_mesh);
    for (IndexIterator<Dim> k(target.extents()); k; ++k) {
      CAPTURE(*k);
      CHECK(sum(weighted_error * basis_function<BasisType>(x, *k)) ==
            custom_approx(0.0));
    }
  }
}

// Since P is an orthogonal projection, the exact (weighted) L2 norms satisfy
// ||f||^2 = ||P f||^2 + ||f - P f||^2, so ||P f|| <= ||f||, with equality
// when the target mesh has at least as many points as the source in every
// dimension.
template <Basis BasisType, size_t Dim, typename Generator>
void test_l2_norm(const Quadrature quadrature,
                  const gsl::not_null<Generator*> generator) {
  INFO("L2 norm");
  CAPTURE(Dim);
  const Approx custom_approx = Approx::custom().epsilon(1.e-12);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  for (const auto& [source, target] :
       mesh_pairs<BasisType, Dim>(quadrature, generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    const auto integration_mesh =
        exact_integration_mesh<BasisType>(source, target);
    const DataVector weights =
        weighted_integration_weights<BasisType>(integration_mesh);
    const auto norm_squared = [&weights](const DataVector& data) {
      return sum(weights * square(data));
    };
    const auto source_data = make_with_random_values<DataVector>(
        generator, make_not_null(&dist), source.number_of_grid_points());
    const DataVector f = interpolate(source_data, source, integration_mesh);
    const DataVector projected_f = interpolate(
        p_project(source_data, source, target), target, integration_mesh);
    const double f_norm_squared = norm_squared(f);
    const double projected_f_norm_squared = norm_squared(projected_f);
    CHECK(f_norm_squared == custom_approx(projected_f_norm_squared +
                                          norm_squared(f - projected_f)));
    CHECK(projected_f_norm_squared <= f_norm_squared * (1.0 + 1.e-12));
    bool target_at_least_as_fine = true;
    for (size_t d = 0; d < Dim; ++d) {
      target_at_least_as_fine =
          target_at_least_as_fine and target.extents(d) >= source.extents(d);
    }
    if (target_at_least_as_fine) {
      CHECK(projected_f_norm_squared == custom_approx(f_norm_squared));
    }
  }
}

// A massive quantity is a residual r_i = int f psi_i dV, where psi_i are the
// nodal basis functions of the mesh. Its p-restriction (from a mesh to one
// with at most as many points in every dimension) is the transpose of the
// prolongation in the opposite direction, which we check with the identity
// <R r, u> = <r, P u> (Euclidean inner products) for random r and u. Since the
// nodal basis functions on each mesh sum to one, the restriction also keeps
// the sum of the residual, sum_i r_i = int f dV.
template <Basis BasisType, size_t Dim, typename Generator>
void test_massive_restriction(const Quadrature quadrature,
                              const gsl::not_null<Generator*> generator) {
  INFO("Massive restriction");
  CAPTURE(Dim);
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  // Swap the meshes of the pairs where the target is at least as fine, so the
  // target (coarse) has at most as many points as the source (fine).
  for (const auto& [coarse, fine] :
       mesh_pairs<BasisType, Dim>(quadrature, generator, true)) {
    CAPTURE(fine);
    CAPTURE(coarse);
    const auto residual = make_with_random_values<DataVector>(
        generator, make_not_null(&dist), fine.number_of_grid_points());
    const auto coarse_data = make_with_random_values<DataVector>(
        generator, make_not_null(&dist), coarse.number_of_grid_points());
    const DataVector restricted_residual = Spectral::project(
        residual, fine, coarse, make_array<Dim>(SegmentSize::Full),
        make_array<Dim>(SegmentSize::Full), true);
    const DataVector prolonged_data = p_project(coarse_data, coarse, fine);
    // Scale of the inner products, by the Cauchy-Schwarz inequality
    const double scale =
        std::sqrt(sum(square(residual)) * sum(square(prolonged_data)));
    const Approx custom_approx = Approx::custom().epsilon(1.e-13).scale(scale);
    CHECK(sum(restricted_residual * coarse_data) ==
          custom_approx(sum(residual * prolonged_data)));
    CHECK(sum(restricted_residual) == Approx::custom().epsilon(1.e-13).scale(
                                          sum(abs(residual)))(sum(residual)));
  }
}

template <Basis BasisType, size_t Dim, typename Generator>
void test_p_projection_for_dim(const Quadrature quadrature,
                               const gsl::not_null<Generator*> generator) {
  if constexpr (BasisType != Basis::Fourier) {
    // Monomials are not periodic. The basis function test checks that
    // functions representable on both meshes are projected exactly.
    test_monomials_exact<BasisType, Dim>(quadrature, generator);
  }
  test_roundtrip<BasisType, Dim>(quadrature, generator);
  test_basis_functions<BasisType, Dim>(quadrature, generator);
  test_prolongation_is_interpolation<BasisType, Dim>(quadrature, generator);
  test_variables<BasisType, Dim>(quadrature, generator);
  test_integral_is_conserved<BasisType, Dim>(quadrature, generator);
  test_idempotence<BasisType, Dim>(quadrature, generator);
  test_galerkin_orthogonality<BasisType, Dim>(quadrature, generator);
  test_l2_norm<BasisType, Dim>(quadrature, generator);
  test_massive_restriction<BasisType, Dim>(quadrature, generator);
}

template <Basis BasisType, typename Generator>
void test_p_projection(const gsl::not_null<Generator*> generator) {
  CAPTURE(BasisType);
  for (const auto quadrature : quadratures<BasisType>()) {
    CAPTURE(quadrature);
    test_p_projection_for_dim<BasisType, 1>(quadrature, generator);
    test_p_projection_for_dim<BasisType, 2>(quadrature, generator);
    test_p_projection_for_dim<BasisType, 3>(quadrature, generator);
  }
}
}  // namespace

SPECTRE_TEST_CASE("Unit.Numerical.Spectral.AmrProjection",
                  "[NumericalAlgorithms][Spectral][Unit]") {
  MAKE_GENERATOR(generator);
  test_p_projection<Basis::Legendre>(make_not_null(&generator));
  test_p_projection<Basis::Chebyshev>(make_not_null(&generator));
  test_p_projection<Basis::Fourier>(make_not_null(&generator));
}
}  // namespace Spectral
