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
// transfer data between meshes that share their bases and quadratures but
// differ in their number of grid points.
//
// The tests are written for a "family" of meshes, which provides the mesh
// pairs to test, data that is representable on a mesh, the basis functions,
// exact interpolation and exact (weighted) integration:
// - TensorProduct: the same basis (Legendre, Chebyshev or Fourier) in every
//   dimension.
//
// The p-projection truncates (or zero-pads) the modes of the basis, so it is
// the L2 projection with the weight function of the basis: w(x) = 1 for
// Legendre and Fourier, and w(x) = 1 / sqrt(1 - x^2) for Chebyshev. Integrals,
// inner products and norms in these tests use this weight function.
//
// Fourier meshes use Equiangular quadrature and, as for AMR, an odd number of
// points N = 2 M + 1, which represents all harmonics up to M.
namespace Spectral {
namespace {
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

// Check that the stacked functions `actual` and `expected` (see stack) agree:
// each value must satisfy |a - e| <= epsilon * (1 + max(|a|, |e|)). Only the
// worst function is reported, which keeps the output of a failure small.
template <typename Mode>
void check_stacked(const DataVector& actual, const DataVector& expected,
                   const size_t num_points, const std::vector<Mode>& modes,
                   const double epsilon) {
  REQUIRE(actual.size() == expected.size());
  REQUIRE(actual.size() == num_points * modes.size());
  double max_error = 0.0;
  Mode worst_mode{};
  size_t offset = 0;
  for (const auto& mode : modes) {
    for (size_t i = offset; i < offset + num_points; ++i) {
      const double error =
          std::abs(actual[i] - expected[i]) /
          (1.0 + std::max(std::abs(actual[i]), std::abs(expected[i])));
      // A NaN error counts as the worst, so the check fails
      if (std::isnan(error) or error > max_error) {
        max_error = error;
        worst_mode = mode;
      }
    }
    offset += num_points;
  }
  CAPTURE(worst_mode);
  CHECK(max_error <= epsilon);
}

// Whether the N-point quadrature of a Legendre or Chebyshev mesh integrates
// polynomials of degree `degree` exactly (with the weight function): up to
// degree 2 N - 1 (Gauss) or 2 N - 3 (GaussLobatto)
bool polynomial_quadrature_is_exact(const Quadrature quadrature,
                                    const size_t num_points,
                                    const size_t degree) {
  return degree + (quadrature == Quadrature::Gauss ? 1 : 3) <= 2 * num_points;
}

// ---------------------------------------------------------------------------
// Tensor-product meshes
// ---------------------------------------------------------------------------

// Meshes with the basis `BasisType` and the same quadrature in every dimension
template <Basis BasisType, size_t Dim>
class TensorProduct {
 public:
  static constexpr size_t dim = Dim;
  static constexpr Basis basis = BasisType;
  // The index of the basis function prod_d Phi_{k_d}(x_d)
  using Mode = Index<Dim>;

  explicit TensorProduct(const Quadrature quadrature)
      : quadrature_(quadrature) {}

  Mesh<Dim> mesh(const std::array<size_t, Dim>& extents) const {
    return Mesh<Dim>{extents, BasisType, quadrature_};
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
  // largest, in steps of 2 (Fourier, since AMR keeps the extents of a Fourier
  // mesh odd) or 1. If `target_at_least_as_fine` is true, only pairs where the
  // target has at least as many points as the source in every dimension are
  // returned, and the hand-picked pairs refine or keep every dimension.
  template <typename Generator>
  std::vector<std::pair<Mesh<Dim>, Mesh<Dim>>> mesh_pairs(
      const gsl::not_null<Generator*> generator,
      const bool target_at_least_as_fine) const {
    constexpr size_t step = BasisType == Basis::Fourier ? 2 : 1;
    const size_t min_extent = limits::min(BasisType, quadrature_);
    const size_t max_extent = limits::max(BasisType, quadrature_);
    // Map the hand-picked extents below to odd extents for Fourier
    const auto adjust = [](const size_t extent) {
      return step == 1 ? extent : 2 * extent - 1;
    };
    std::vector<std::pair<Mesh<Dim>, Mesh<Dim>>> result{};
    if constexpr (Dim == 1) {
      std::vector<size_t> extents{};
      for (size_t extent = min_extent; extent <= max_extent; extent += step) {
        if (extent <= max_all_pairs_extent_1d or
            extent + 2 * step > max_extent) {
          extents.push_back(extent);
        }
      }
      for (const size_t source_extent : extents) {
        for (const size_t target_extent : extents) {
          if (not target_at_least_as_fine or target_extent >= source_extent) {
            result.emplace_back(mesh({{source_extent}}),
                                mesh({{target_extent}}));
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
      result.emplace_back(mesh(source_extents), mesh(target_extents));
      result.emplace_back(mesh(source_extents), mesh(source_extents));
      if (not target_at_least_as_fine) {
        result.emplace_back(mesh(target_extents), mesh(source_extents));
        // Beyond what the target quadrature integrates exactly (see
        // quadrature_is_exact)
        result.emplace_back(mesh(make_array<Dim>(adjust(7))),
                            mesh(make_array<Dim>(adjust(3))));
      }
      // Refining from and coarsening to the smallest allowed mesh
      result.emplace_back(mesh(make_array<Dim>(min_extent)),
                          mesh(make_array<Dim>(min_extent + step)));
      if (not target_at_least_as_fine) {
        result.emplace_back(mesh(make_array<Dim>(min_extent + step)),
                            mesh(make_array<Dim>(min_extent)));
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
        result.emplace_back(mesh(source_extents), mesh(target_extents));
      }
    }
    return result;
  }

  // Every set of values at the grid points is representable on the mesh
  template <typename Generator>
  DataVector random_data(const Mesh<Dim>& mesh,
                         const gsl::not_null<Generator*> generator) const {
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
      gsl::at(interpolation_matrices, d) = interpolation_matrix(
          source.slice_through(d), collocation_points(target.slice_through(d)));
    }
    return apply_matrices(interpolation_matrices, data, source.extents());
  }

  static std::vector<Mode> modes(const Mesh<Dim>& mesh) {
    return multi_indices(mesh.extents());
  }

  bool represents(const Mesh<Dim>& mesh, const Mode& k) const {
    for (size_t d = 0; d < Dim; ++d) {
      if (k[d] >= mesh.extents(d)) {
        return false;
      }
    }
    return true;
  }

  // A function that evaluates the basis function of a mode at the collocation
  // points of `mesh`
  auto basis_functions(const Mesh<Dim>& mesh) const {
    return [x = logical_coordinates(mesh)](const Mode& k) {
      DataVector result(x.begin()->size(), 1.0);
      for (size_t d = 0; d < Dim; ++d) {
        result *= compute_basis_function_value<BasisType>(k[d], x.get(d));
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
  Mesh<Dim> integration_mesh(const Mesh<Dim>& source,
                             const Mesh<Dim>& target) const {
    std::array<size_t, Dim> extents{};
    for (size_t d = 0; d < Dim; ++d) {
      gsl::at(extents, d) = std::max(source.extents(d), target.extents(d));
    }
    return Mesh<Dim>{extents, BasisType, integration_quadrature};
  }

  // Weights for the integral of a function on `mesh` (from integration_mesh)
  // times the weight function of the basis in every dimension: the tensor
  // product of the weights of the quadrature, which include the weight
  // function. The weighted integral of `data` is `sum(weights * data)`.
  DataVector integration_weights(const Mesh<Dim>& mesh) const {
    DataVector weights(mesh.number_of_grid_points(), 1.0);
    for (size_t d = 0; d < Dim; ++d) {
      const DataVector weights_d =
          compute_collocation_points_and_weights<BasisType,
                                                 integration_quadrature>(
              mesh.extents(d))
              .second;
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
      if constexpr (BasisType == Basis::Fourier) {
        // An N-point Equiangular quadrature integrates harmonics up to N - 1
        // exactly, and the source has harmonics up to (N_s - 1) / 2
        if ((source.extents(d) - 1) / 2 > target.extents(d) - 1) {
          return false;
        }
      } else {
        if (not polynomial_quadrature_is_exact(quadrature_, target.extents(d),
                                               source.extents(d) - 1)) {
          return false;
        }
      }
    }
    return true;
  }

 private:
  static constexpr Quadrature integration_quadrature =
      BasisType == Basis::Fourier ? Quadrature::Equiangular : Quadrature::Gauss;
  Quadrature quadrature_;
};

// ---------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------

// Monomials of degree (per dimension) up to that representable on both meshes
// are projected exactly.
template <Basis BasisType, size_t Dim, typename Generator>
void test_monomials_exact(const TensorProduct<BasisType, Dim>& family,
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
    check_stacked(p_project(stack(source.number_of_grid_points(), powers,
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
  const Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.0);
  for (const auto& [source, target] : family.mesh_pairs(generator, true)) {
    CAPTURE(source);
    CAPTURE(target);
    const DataVector source_data = family.random_data(source, generator);
    const DataVector roundtrip_data =
        p_project(p_project(source_data, source, target), target, source);
    CHECK_ITERABLE_CUSTOM_APPROX(roundtrip_data, source_data, custom_approx);
  }
  {
    INFO("Roundtrip through a coarser mesh loses information");
    for (const auto& [source, target] : family.mesh_pairs(generator, false)) {
      if (is_at_least_as_fine(target, source)) {
        continue;
      }
      CAPTURE(source);
      CAPTURE(target);
      const DataVector source_data = family.random_data(source, generator);
      const DataVector roundtrip_data =
          p_project(p_project(source_data, source, target), target, source);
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
    const DataVector projected_data =
        p_project(stack(source.number_of_grid_points(), modes,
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
  const Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.0);
  for (const auto& [source, target] : family.mesh_pairs(generator, true)) {
    CAPTURE(source);
    CAPTURE(target);
    const DataVector source_data = family.random_data(source, generator);
    CHECK_ITERABLE_CUSTOM_APPROX(
        p_project(source_data, source, target),
        family.interpolate(source_data, source, target), custom_approx);
  }
}

// Projection keeps the weighted integral over the element (the integral for
// Legendre and Fourier), whether the target has more or fewer points than the
// source, because it keeps the lowest (constant) mode.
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
    CHECK(integral(p_project(source_data, source, target), target) ==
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
// unweighted integral: it drops the modes T_k with N_t <= k < N_s, and T_k has
// a nonzero integral for even k.
template <size_t Dim, typename Generator>
void test_chebyshev_unweighted_integral(
    const TensorProduct<Basis::Chebyshev, Dim>& family,
    const gsl::not_null<Generator*> generator) {
  INFO("Chebyshev projection does not conserve the unweighted integral");
  for (const auto& [source, target] : family.mesh_pairs(generator, false)) {
    bool drops_even_mode = false;
    for (size_t d = 0; d < Dim; ++d) {
      for (size_t k = target.extents(d); k < source.extents(d); ++k) {
        drops_even_mode = drops_even_mode or k % 2 == 0;
      }
    }
    if (not drops_even_mode) {
      continue;
    }
    CAPTURE(source);
    CAPTURE(target);
    const DataVector source_data = family.random_data(source, generator);
    // The quadrature of each mesh computes the unweighted integral of the
    // polynomial represented by its data exactly
    CHECK(std::abs(definite_integral(p_project(source_data, source, target),
                                     target) -
                   definite_integral(source_data, source)) > 1.e-8);
  }
}

// Projecting a Variables holding several tensors (as the AMR projectors do)
// gives the same result as projecting each tensor component on its own.
template <typename Family, typename Generator>
void test_variables(const Family& family,
                    const gsl::not_null<Generator*> generator) {
  INFO("Projection of Variables");
  constexpr size_t Dim = Family::dim;
  using vars_tags = tmpl::list<ScalarVar, VectorVar<Dim>>;
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  for (const auto& [source, target] : family.mesh_pairs(generator, false)) {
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
template <typename Family, typename Generator>
void test_idempotence(const Family& family,
                      const gsl::not_null<Generator*> generator) {
  INFO("Projection is idempotent");
  const Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.0);
  for (const auto& [source, target] : family.mesh_pairs(generator, false)) {
    CAPTURE(source);
    CAPTURE(target);
    const auto apply_q = [&source, &target](const DataVector& data) {
      return p_project(p_project(data, source, target), target, source);
    };
    const DataVector q_data = apply_q(family.random_data(source, generator));
    CHECK_ITERABLE_CUSTOM_APPROX(apply_q(q_data), q_data, custom_approx);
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
        family.interpolate(p_project(source_data, source, target), target,
                           integration_mesh);
    const auto basis_functions = family.basis_functions(integration_mesh);
    const Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.0);
    for (const auto& mode : family.modes(target)) {
      CAPTURE(mode);
      CHECK(sum(weights * error * basis_functions(mode)) == custom_approx(0.0));
    }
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
    const DataVector projected_f = family.interpolate(
        p_project(source_data, source, target), target, integration_mesh);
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
  constexpr size_t Dim = Family::dim;
  std::uniform_real_distribution<double> dist(-1.0, 1.0);
  // Swap the meshes of the pairs where the target is at least as fine, so the
  // target (coarse) has at most as many points as the source (fine).
  for (const auto& [coarse, fine] : family.mesh_pairs(generator, true)) {
    CAPTURE(fine);
    CAPTURE(coarse);
    const auto residual = make_with_random_values<DataVector>(
        generator, make_not_null(&dist), fine.number_of_grid_points());
    const DataVector coarse_data = family.random_data(coarse, generator);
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

template <Basis BasisType, typename Generator>
void test_tensor_product(const gsl::not_null<Generator*> generator) {
  CAPTURE(BasisType);
  const std::vector<Quadrature> quadratures =
      BasisType == Basis::Fourier
          ? std::vector<Quadrature>{Quadrature::Equiangular}
          : std::vector<Quadrature>{Quadrature::Gauss,
                                    Quadrature::GaussLobatto};
  for (const auto quadrature : quadratures) {
    CAPTURE(quadrature);
    tmpl::for_each<tmpl::integral_list<size_t, 1, 2, 3>>([&](auto dim_v) {
      constexpr size_t Dim = tmpl::type_from<decltype(dim_v)>::value;
      const TensorProduct<BasisType, Dim> family{quadrature};
      if constexpr (BasisType != Basis::Fourier) {
        // Monomials are not periodic. The basis function test checks that
        // functions representable on both meshes are projected exactly.
        test_monomials_exact(family, generator);
      }
      if constexpr (BasisType == Basis::Chebyshev) {
        test_chebyshev_unweighted_integral(family, generator);
      }
      test_family(family, generator);
    });
  }
}

}  // namespace

SPECTRE_TEST_CASE("Unit.Numerical.Spectral.AmrProjection",
                  "[NumericalAlgorithms][Spectral][Unit]") {
  MAKE_GENERATOR(generator);
  test_tensor_product<Basis::Legendre>(make_not_null(&generator));
  test_tensor_product<Basis::Chebyshev>(make_not_null(&generator));
  test_tensor_product<Basis::Fourier>(make_not_null(&generator));
}
}  // namespace Spectral
