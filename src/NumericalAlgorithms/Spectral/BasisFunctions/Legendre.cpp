// Distributed under the MIT License.
// See LICENSE.txt for details.

#include <array>
#include <cmath>
#include <cstddef>
#include <type_traits>
#include <utility>
#include <vector>

#include "DataStructures/DataVector.hpp"
#include "DataStructures/Matrix.hpp"
#include "DataStructures/ModalVector.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"
#include "NumericalAlgorithms/RootFinding/TOMS748.hpp"
#include "NumericalAlgorithms/Spectral/Basis.hpp"
#include "NumericalAlgorithms/Spectral/BasisFunctionNormalizationSquare.hpp"
#include "NumericalAlgorithms/Spectral/BasisFunctionValue.hpp"
#include "NumericalAlgorithms/Spectral/CollocationPointsAndWeights.hpp"
#include "NumericalAlgorithms/Spectral/InverseWeightFunctionValues.hpp"
#include "NumericalAlgorithms/Spectral/Legendre.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "NumericalAlgorithms/Spectral/Quadrature.hpp"
#include "Utilities/ConstantExpressions.hpp"
#include "Utilities/ErrorHandling/Assert.hpp"
#include "Utilities/GenerateInstantiations.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/MakeWithValue.hpp"

namespace Spectral {

// Algorithms to compute Legendre basis functions
// These functions specialize the templates declared in `Spectral.hpp`.

namespace {
template <typename T>
T compute_basis_function_value_impl(const size_t k, const T& x) {
  // Algorithm 20 in Kopriva, p. 60
  switch (k) {
    case 0:
      return make_with_value<T>(x, 1.);
    case 1:
      return x;
    default:
      T L_k_minus_2 = make_with_value<T>(x, 1.);
      T L_k_minus_1 = x;
      T L_k = make_with_value<T>(x, 0.);
      for (size_t j = 2; j <= k; j++) {
        L_k = ((2. * j - 1.) * x * L_k_minus_1 - (j - 1.) * L_k_minus_2) / j;
        L_k_minus_2 = L_k_minus_1;
        L_k_minus_1 = L_k;
      }
      return L_k;
  }
}
}  // namespace

template <>
DataVector compute_basis_function_value<Basis::Legendre>(const size_t k,
                                                         const DataVector& x) {
  return compute_basis_function_value_impl(k, x);
}

template <>
double compute_basis_function_value<Basis::Legendre>(const size_t k,
                                                     const double& x) {
  return compute_basis_function_value_impl(k, x);
}

template <>
DataVector compute_inverse_weight_function_values<Basis::Legendre>(
    const DataVector& x) {
  return DataVector(x.size(), 1.);
}

template <>
double compute_basis_function_normalization_square<Basis::Legendre>(
    const size_t k) {
  return 2. / (2. * k + 1.);
}

// Algorithms to compute Legendre-Gauss quadrature

namespace {
// The unevaluated sum hi + lo of two doubles, with |lo| <= ulp(hi) / 2, which
// carries about 32 significant digits ("double-double" arithmetic, Dekker
// 1971). The error-free transformations need a fused multiply-add.
struct DoubleDouble {
  double hi;
  double lo;
};

// a + b for |a| >= |b| (or a = 0)
DoubleDouble quick_two_sum(const double a, const double b) {
  const double sum = a + b;
  return {sum, b - (sum - a)};
}

DoubleDouble two_sum(const double a, const double b) {
  const double sum = a + b;
  const double b_virtual = sum - a;
  return {sum, (a - (sum - b_virtual)) + (b - b_virtual)};
}

DoubleDouble times(const DoubleDouble& a, const double b) {
  const double product = a.hi * b;
  const double error = std::fma(a.hi, b, -product);
  return quick_two_sum(product, std::fma(a.lo, b, error));
}

DoubleDouble minus(const DoubleDouble& a, const DoubleDouble& b) {
  const DoubleDouble difference = two_sum(a.hi, -b.hi);
  return quick_two_sum(difference.hi, difference.lo + (a.lo - b.lo));
}

DoubleDouble divided_by(const DoubleDouble& a, const double b) {
  const double quotient = a.hi / b;
  // The remainder a - quotient * b, where a.hi - quotient * b is exact
  const double remainder = (std::fma(-quotient, b, a.hi)) + a.lo;
  return quick_two_sum(quotient, remainder / b);
}

// P_n(x), P_{n-1}(x) and P_{n-2}(x) for n >= 2, from the three-term recurrence
// in double-double arithmetic, so that they have full double precision even
// where the recurrence in double loses a few digits to round-off (which grows
// with n).
std::array<DoubleDouble, 3> legendre_values(const size_t n, const double x) {
  ASSERT(n >= 2, "Expected n >= 2, got " << n);
  DoubleDouble l_k_minus_2{0.0, 0.0};
  DoubleDouble l_k_minus_1{1.0, 0.0};
  DoubleDouble l_k{x, 0.0};
  for (size_t k = 2; k <= n; ++k) {
    const auto kk = static_cast<double>(k);
    const DoubleDouble l_k_plus_1 =
        divided_by(minus(times(times(l_k, x), 2.0 * kk - 1.0),
                         times(l_k_minus_1, kk - 1.0)),
                   kk);
    l_k_minus_2 = l_k_minus_1;
    l_k_minus_1 = l_k;
    l_k = l_k_plus_1;
  }
  return {{l_k, l_k_minus_1, l_k_minus_2}};
}

// The node and weight of the Legendre-Gauss quadrature with `num_points`
// points whose node is close to `node_estimate` (within a few ulp).
//
// The weight is w = 2 / ((1 - x^2) P_n'(x)^2) = 2 (1 - x^2) / g(x)^2 with
// g(x) = (1 - x^2) P_n'(x) = n (P_{n-1}(x) - x P_n(x)). Unlike P_n', g is
// stationary at the nodes (g' = -n (n + 1) P_n by Legendre's equation), so the
// rounding of the node doesn't change g to first order. The factor 1 - x^2
// still depends on the node, which is accurate only to round-off (with
// relative error up to about n^2 eps in 1 - x^2 near the ends of the
// interval), so it is corrected to first order with the Newton step
// dx = -P_n / P_n' = -(1 - x^2) P_n / g to the exact node:
// 1 - (x + dx)^2 = (1 - x^2) (1 + 2 x P_n / g). These need P_n and P_{n-1}
// with full precision at the (rounded) node, which `legendre_values`
// provides.
// The node is also refined by one Newton step.
std::pair<double, double> legendre_gauss_node_and_weight(
    const size_t num_points, const double node_estimate) {
  const auto n = static_cast<double>(num_points);
  const auto evaluate = [&num_points, &n](const double x) {
    const auto values = legendre_values(num_points, x);
    const DoubleDouble& p_n = values[0];
    const DoubleDouble g = times(minus(values[1], times(p_n, x)), n);
    return std::pair{p_n.hi + p_n.lo, g.hi + g.lo};
  };
  const auto [p_estimate, g_estimate] = evaluate(node_estimate);
  const double node = node_estimate - (1.0 - node_estimate) *
                                          (1.0 + node_estimate) * p_estimate /
                                          g_estimate;
  const auto [p_n, g] = node == node_estimate
                            ? std::pair{p_estimate, g_estimate}
                            : evaluate(node);
  const double weight = 2.0 * (1.0 - node) * (1.0 + node) / square(g) *
                        (1.0 + 2.0 * node * p_n / g);
  return {node, weight};
}
}  // namespace

template <>
std::pair<DataVector, DataVector>
compute_collocation_points_and_weights<Basis::Legendre, Quadrature::Gauss>(
    const size_t num_points) {
  // Algorithm 23 in Kopriva, p.64, with the weights (and a refinement of the
  // nodes) from `legendre_gauss_node_and_weight`
  ASSERT(num_points >= 1,
         "Legendre-Gauss quadrature requires at least one collocation point.");
  const size_t poly_degree = num_points - 1;
  DataVector x(num_points);
  DataVector w(num_points);
  switch (poly_degree) {
    case 0:
      x[0] = 0.;
      w[0] = 2.;
      break;
    case 1:
      x[0] = -sqrt(1. / 3.);
      x[1] = -x[0];
      w[0] = w[1] = 1.;
      break;
    default:
      for (size_t j = 0; j <= (poly_degree + 1) / 2 - 1; j++) {
        const double root_estimate =
            RootFinder::toms748(
                [num_points](const double coord) {
                  return compute_basis_function_value_impl(num_points, coord);
                },
                -cos((2. * static_cast<double>(j)) * M_PI /
                     (2. * static_cast<double>(poly_degree) + 2.)),
                -cos((2. * static_cast<double>(j) + 2.) * M_PI /
                     (2. * static_cast<double>(poly_degree) + 2.)),
                0.0, 6.0e-16)
                .value();
        const auto [node, weight] =
            legendre_gauss_node_and_weight(num_points, root_estimate);
        x[j] = node;
        x[poly_degree - j] = -node;
        w[j] = w[poly_degree - j] = weight;
      }
      if (poly_degree % 2 == 0) {
        x[poly_degree / 2] = 0.;
        w[poly_degree / 2] =
            legendre_gauss_node_and_weight(num_points, 0.).second;
      }
      break;
  }
  return std::make_pair(std::move(x), std::move(w));
}

// Algorithms to compute Legendre-Gauss-Lobatto quadrature

namespace {
// q(x) = P_{N+1}(x) - P_{N-1}(x), whose roots are the Legendre-Gauss-Lobatto
// nodes (the interior ones are the roots of P_N', and q = (x^2 - 1) P_N'
// (2N + 1) / (N (N + 1))). Algorithm 24 in Kopriva, p. 65 (with the errata at
// https://www.math.fsu.edu/~kopriva/publications/errata.pdf).
double lobatto_q(const size_t poly_degree, const double x) {
  ASSERT(poly_degree >= 2, "Polynomial degree must be at least two.");
  double l_k_minus_2 = 0.;
  double l_k_minus_1 = 1.;
  double l_k = x;
  for (size_t k = 2; k <= poly_degree + 1; k++) {
    const auto kk = static_cast<double>(k);
    const double l_k_plus_1 =
        ((2. * kk - 1.) * x * l_k - (kk - 1.) * l_k_minus_1) / kk;
    l_k_minus_2 = l_k_minus_1;
    l_k_minus_1 = l_k;
    l_k = l_k_plus_1;
  }
  // P_{N+1} - P_{N-1}
  return l_k - l_k_minus_2;
}

// The node and weight of the Legendre-Gauss-Lobatto quadrature with
// `poly_degree` + 1 points whose (interior) node is close to `node_estimate`
// (within a few ulp).
//
// The weight is w = 2 / (N (N + 1) P_N(x)^2), with N = `poly_degree`. P_N is
// stationary at the interior nodes (they are the roots of P_N'), so the
// rounding of the node doesn't change the weight to first order, but P_N
// needs full precision at the (rounded) node, which `legendre_values`
// provides. The node is also refined by one Newton step on
// q = P_{N+1} - P_{N-1}, with q' = (2N + 1) P_N.
std::pair<double, double> legendre_gauss_lobatto_node_and_weight(
    const size_t poly_degree, const double node_estimate) {
  const auto n = static_cast<double>(poly_degree);
  const auto evaluate = [&poly_degree](const double x) {
    const auto values = legendre_values(poly_degree + 1, x);
    const DoubleDouble q = minus(values[0], values[2]);
    return std::pair{values[1].hi + values[1].lo, q.hi + q.lo};
  };
  const auto [p_estimate, q_estimate] = evaluate(node_estimate);
  const double node =
      node_estimate - q_estimate / ((2.0 * n + 1.0) * p_estimate);
  const double p_n = node == node_estimate ? p_estimate : evaluate(node).first;
  return {node, 2.0 / (n * (n + 1.0) * square(p_n))};
}
}  // namespace

template <>
std::pair<DataVector, DataVector> compute_collocation_points_and_weights<
    Basis::Legendre, Quadrature::GaussLobatto>(const size_t num_points) {
  // Algorithm 25 in Kopriva, p. 66, with the weights (and a refinement of the
  // nodes) from `legendre_gauss_lobatto_node_and_weight`
  ASSERT(num_points >= 2,
         "Legendre-Gauss-Lobatto quadrature requires at least two collocation "
         "points.");
  const size_t poly_degree = num_points - 1;
  DataVector x(num_points);
  DataVector w(num_points);
  switch (poly_degree) {
    case 1:
      x[0] = -1.;
      x[1] = 1.;
      w[0] = w[1] = 1.;
      break;
    default:
      x[0] = -1.;
      x[poly_degree] = 1.;
      w[0] = w[poly_degree] = 2. / (poly_degree * (poly_degree + 1.));
      for (size_t j = 1; j < (poly_degree + 1) / 2; j++) {
        const double root_estimate =
            RootFinder::toms748(
                [poly_degree](const double coord) {
                  return lobatto_q(poly_degree, coord);
                },
                -cos((static_cast<double>(j) - 0.25) * M_PI /
                         static_cast<double>(poly_degree) -
                     0.375 / (static_cast<double>(poly_degree) * M_PI *
                              (static_cast<double>(j) - 0.25))),
                -cos((static_cast<double>(j) + 0.75) * M_PI /
                         static_cast<double>(poly_degree) -
                     0.375 / (static_cast<double>(poly_degree) * M_PI *
                              (static_cast<double>(j) + 0.75))),
                0.0, 6.0e-16)
                .value();
        const auto [node, weight] =
            legendre_gauss_lobatto_node_and_weight(poly_degree, root_estimate);
        x[j] = node;
        x[poly_degree - j] = -node;
        w[j] = w[poly_degree - j] = weight;
      }
      if (poly_degree % 2 == 0) {
        x[poly_degree / 2] = 0.;
        w[poly_degree / 2] =
            legendre_gauss_lobatto_node_and_weight(poly_degree, 0.).second;
      }
      break;
  }
  return std::make_pair(std::move(x), std::move(w));
}

template <Basis BasisType>
Matrix spectral_indefinite_integral_matrix(size_t num_points);

template <>
Matrix spectral_indefinite_integral_matrix<Basis::Legendre>(
    const size_t num_points) {
  // Tridiagonal matrix that gives the indefinite integral modulo a constant
  Matrix indef_int(num_points, num_points, 0.0);
  for (size_t i = 1; i < num_points - 1; ++i) {
    indef_int(i, i - 1) = 1.0 / (2.0 * i - 1.0);
    indef_int(i, i + 1) = -1.0 / (2.0 * i + 3.0);
  }
  if (LIKELY(num_points > 1)) {
    indef_int(num_points - 1, num_points - 2) =
        1.0 / (2.0 * (num_points - 1.0) - 1.0);
  }

  // Matrix that ensures that BC at left of interval is 0.0
  Matrix constant(num_points, num_points, 0.0);
  double fac = 1.0;
  for (size_t i = 1; i < num_points; ++i) {
    constant(i, i) = 1.0;
    constant(0, i) = fac;
    fac = -fac;
  }
  return constant * indef_int;
}

namespace {
double evaluate_legendre_segment(gsl::span<const double> coefficients,
                                 const double x) {
  if (coefficients.empty()) {
    return 0.0;
  }
  if (coefficients.size() == 1) {
    return gsl::at(coefficients, 0);
  }
  const size_t n = coefficients.size() - 1;
  double b_k_plus_two = 0.0;
  double b_k_plus_one = 0.0;
  for (int k = static_cast<int>(n); k >= 0; --k) {
    const auto k_double = static_cast<double>(k);
    const double a_k = (2.0 * k_double + 1.0) / (k_double + 1.0) * x;
    const double b_kp1 = -(k_double + 1.0) / (k_double + 2.0);
    const double b_k_current =
        gsl::at(coefficients, k) + a_k * b_k_plus_one + b_kp1 * b_k_plus_two;
    b_k_plus_two = b_k_plus_one;
    b_k_plus_one = b_k_current;
  }
  return b_k_plus_one;
}
}  // namespace

template <size_t Dim>
double evaluate_legendre_series(
    const ModalVector& coefficients, const Mesh<Dim>& mesh,
    const tnsr::I<double, Dim, Frame::ElementLogical>& logical_coords) {
  ASSERT(mesh.number_of_grid_points() == coefficients.size(),
         "Mesh and coefficient sizes do not match: mesh has "
             << mesh.number_of_grid_points() << " points but coefficients hold "
             << coefficients.size() << " entries.");
  for (size_t d = 0; d < Dim; ++d) {
    ASSERT(mesh.basis(d) == Basis::Legendre,
           "evaluate_legendre_series only supports Legendre bases. Found "
               << mesh.basis(d) << " in dimension " << d << ".");
  }
  std::vector<double> working(coefficients.begin(), coefficients.end());
  size_t current_size = working.size();
  for (size_t dim = 0; dim < Dim; ++dim) {
    const size_t extent = mesh.extents(dim);
    ASSERT(extent > 0, "Mesh extent must be non-zero.");
    const size_t num_slices = current_size / extent;
    const double x_dim = logical_coords.get(dim);
    const gsl::span<const double> working_view(working);
    for (size_t slice = 0; slice < num_slices; ++slice) {
      const auto slice_view = working_view.subspan(slice * extent, extent);
      working[slice] = evaluate_legendre_segment(slice_view, x_dim);
    }
    current_size = num_slices;
  }
  ASSERT(current_size == 1,
         "After evaluating all dimensions there should be a single value.");
  return working.front();
}

}  // namespace Spectral

#define DIM(data) BOOST_PP_TUPLE_ELEM(0, data)

#define INSTANTIATE(_, data)                                        \
  template double Spectral::evaluate_legendre_series<DIM(data)>(    \
      const ModalVector& coefficients, const Mesh<DIM(data)>& mesh, \
      const tnsr::I<double, DIM(data), Frame::ElementLogical>&      \
          logical_coords);

GENERATE_INSTANTIATIONS(INSTANTIATE, (1, 2, 3))

#undef INSTANTIATE
#undef DIM
