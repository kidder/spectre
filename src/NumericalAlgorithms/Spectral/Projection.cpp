// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "NumericalAlgorithms/Spectral/Projection.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <functional>
#include <initializer_list>
#include <ostream>
#include <type_traits>
#include <utility>
#include <vector>

#include "DataStructures/ApplyMatrices.hpp"
#include "DataStructures/ComplexDataVector.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/Matrix.hpp"
#include "NumericalAlgorithms/Spectral/Basis.hpp"
#include "NumericalAlgorithms/Spectral/BasisFunctionValue.hpp"
#include "NumericalAlgorithms/Spectral/CollocationPoints.hpp"
#include "NumericalAlgorithms/Spectral/CollocationPointsAndWeights.hpp"
#include "NumericalAlgorithms/Spectral/InterpolationMatrix.hpp"
#include "NumericalAlgorithms/Spectral/MaximumNumberOfPoints.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "NumericalAlgorithms/Spectral/MinimumNumberOfPoints.hpp"
#include "NumericalAlgorithms/Spectral/ModalToNodalMatrix.hpp"
#include "NumericalAlgorithms/Spectral/NodalToModalMatrix.hpp"
#include "NumericalAlgorithms/SphericalHarmonics/Spherepack.hpp"
#include "NumericalAlgorithms/SphericalHarmonics/SpherepackCache.hpp"
#include "Utilities/Algorithm.hpp"
#include "Utilities/Blas.hpp"
#include "Utilities/ConstantExpressions.hpp"
#include "Utilities/ErrorHandling/Assert.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/GenerateInstantiations.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Literals.hpp"
#include "Utilities/MakeArray.hpp"
#include "Utilities/RuntimeCache.hpp"
#include "Utilities/StdHelpers.hpp"

namespace Spectral {
namespace {
void verify_meshes(const Mesh<1>& parent_mesh, const Mesh<1>& child_mesh,
                   const SegmentSize size) {
  constexpr size_t max_points_l =
      maximum_number_of_points<Basis::Legendre, Quadrature::GaussLobatto>;
  constexpr size_t max_points_c =
      maximum_number_of_points<Basis::Chebyshev, Quadrature::GaussLobatto>;
  constexpr size_t max_points_f =
      maximum_number_of_points<Basis::Fourier, Quadrature::Equiangular>;

  // Legendre with Legendre (any segment size)
  const bool both_legendre = parent_mesh.basis(0) == Basis::Legendre and
                             child_mesh.basis(0) == Basis::Legendre;

  // Chebyshev with Chebyshev (any segment size)
  const bool both_chebyshev = parent_mesh.basis(0) == Basis::Chebyshev and
                              child_mesh.basis(0) == Basis::Chebyshev;

  // Fourier with Fourier (full segment only)
  const bool both_fourier = parent_mesh.basis(0) == Basis::Fourier and
                            child_mesh.basis(0) == Basis::Fourier and
                            size == SegmentSize::Full;

  // ZernikeB2 Equiangular with ZernikeB2 Equiangular (full segment only)
  const bool both_zernike =
      parent_mesh.basis(0) == Basis::ZernikeB2 and
      parent_mesh.quadrature(0) == Quadrature::Equiangular and
      child_mesh.basis(0) == Basis::ZernikeB2 and
      child_mesh.quadrature(0) == Quadrature::Equiangular and
      size == SegmentSize::Full;

  // Fourier with ZernikeB2 Equiangular (full segment only)
  const bool fourier_zernike =
      parent_mesh.basis(0) == Basis::Fourier and
      child_mesh.basis(0) == Basis::ZernikeB2 and
      child_mesh.quadrature(0) == Quadrature::Equiangular and
      size == SegmentSize::Full;

  // ZernikeB2 Equiangular with Fourier (full segment only)
  const bool zernike_fourier =
      parent_mesh.basis(0) == Basis::ZernikeB2 and
      parent_mesh.quadrature(0) == Quadrature::Equiangular and
      child_mesh.basis(0) == Basis::Fourier and size == SegmentSize::Full;

  ASSERT(both_legendre or both_chebyshev or both_fourier or both_zernike or
             fourier_zernike or zernike_fourier,
         "Unsupported projection combination. Supported: Legendre <-> Legendre "
         "or Chebyshev <-> Chebyshev (any size), or Fourier <-> Fourier (where "
         "ZernikeB2 with Equiangular quadrature also works) with no "
         "h-refinement (size must be Full). Got parent: "
             << parent_mesh << ", child: " << child_mesh << ", size: " << size);

  [[maybe_unused]] size_t max_points = max_points_f;
  if (both_legendre) {
    max_points = max_points_l;
  } else if (both_chebyshev) {
    max_points = max_points_c;
  }
  ASSERT(parent_mesh.extents(0) <= max_points and
             child_mesh.extents(0) <= max_points,
         "Mesh has more points than supported by its quadrature (at most "
             << max_points << "). Got parent: " << parent_mesh
             << ", child: " << child_mesh);
}

// The projection from a Chebyshev child (covering the half `size` of its
// parent, or all of it for a p-restriction with `size` Full) to its Chebyshev
// parent: the (unweighted) L2 projection of the data on the child (extended by
// zero to the other half of the parent) to the polynomials the parent
// represents, as for the Legendre basis. The residual is orthogonal to all
// polynomials of degree less than N_parent with respect to int f(x) g(x) dx,
// so the projection conserves the unweighted integral int f(x) dx over the
// parent. The projection is sum_k a_k P_k(x) with the Legendre coefficients
// a_k = (2k + 1) / 2 sum_j I(k, j) c_j, where c_j are the Chebyshev
// coefficients of the data on the child and I(k, j) = int P_k(x) T_j(y) dx
// over the part of the parent the child covers, with y the logical coordinate
// of the child: y = 2x - 1 on the upper half [0, 1] and y = x for Full. (On
// the lower half, the integrals are (-1)^(k + j) times those on the upper
// half.) The integrals follow from a recurrence in k, Bonnet's
// (k + 1) P_{k+1} = (2k + 1) x P_k - k P_{k-1}:
//   (k + 1) I(k + 1, j) = (2k + 1) X(k, j) - k I(k - 1, j),
// where X(k, j) = int x P_k(x) T_j(y) dx follows from
// y T_j(y) = (T_{j+1}(y) + T_{|j-1|}(y)) / 2: on the upper half, with
// x = (y + 1) / 2, X(k, j) = (I(k, j + 1) + I(k, |j - 1|)) / 4 + I(k, j) / 2,
// and for Full, with x = y, X(k, j) = (I(k, j + 1) + I(k, |j - 1|)) / 2. The
// recurrence starts from I(0, j) = int T_j(y) dx, which for even j is
// 1 / (1 - j^2) on a half (where dx = dy / 2) and 2 / (1 - j^2) for Full, and
// 0 for odd j. Each step needs one more column j than the next, so the first
// row has N_child + N_parent - 1 columns. Unlike a recurrence in j (which
// multiplies by y = 2x - 1, with |y| up to 3 on the parent), the recurrence
// in k multiplies by x with |x| <= 1, like evaluating the Legendre polynomials
// on [-1, 1], so it is stable.
Matrix chebyshev_child_to_parent_matrix(const Mesh<1>& child_mesh,
                                        const Mesh<1>& parent_mesh,
                                        const SegmentSize size) {
  const size_t n_child = child_mesh.extents(0);
  const size_t n_parent = parent_mesh.extents(0);
  const size_t width = n_child + n_parent - 1;
  const bool full = size == SegmentSize::Full;
  Matrix integrals(n_parent, width, 0.0);
  for (size_t j = 0; j < width; j += 2) {
    const double jj = static_cast<double>(j);
    integrals(0, j) = (full ? 2.0 : 1.0) / (1.0 - jj * jj);
  }
  for (size_t k = 0; k + 1 < n_parent; ++k) {
    const double kk = static_cast<double>(k);
    for (size_t j = 0; j + k + 1 < width; ++j) {
      // Integral of y T_j(y)
      const double y_term =
          j == 0 ? integrals(k, 1)
                 : 0.5 * (integrals(k, j + 1) + integrals(k, j - 1));
      const double x_term = full ? y_term : 0.5 * (y_term + integrals(k, j));
      integrals(k + 1, j) = ((2.0 * kk + 1.0) * x_term -
                             (k == 0 ? 0.0 : kk * integrals(k - 1, j))) /
                            (kk + 1.0);
    }
  }
  // Legendre coefficients of the parent from the Chebyshev coefficients of
  // the child
  Matrix modal_transfer(n_parent, n_child);
  for (size_t k = 0; k < n_parent; ++k) {
    for (size_t j = 0; j < n_child; ++j) {
      const double sign =
          (size == SegmentSize::LowerHalf and (k + j) % 2 == 1) ? -1.0 : 1.0;
      modal_transfer(k, j) =
          sign * (static_cast<double>(k) + 0.5) * integrals(k, j);
    }
  }
  const DataVector& parent_points = collocation_points(parent_mesh);
  Matrix legendre_synthesis(n_parent, n_parent);
  for (size_t k = 0; k < n_parent; ++k) {
    const DataVector p_k =
        compute_basis_function_value<Basis::Legendre>(k, parent_points);
    for (size_t i = 0; i < n_parent; ++i) {
      legendre_synthesis(i, k) = p_k[i];
    }
  }
  return legendre_synthesis * modal_transfer *
         nodal_to_modal_matrix(child_mesh);
}
}  // namespace

template <size_t Dim>
bool needs_projection(const Mesh<Dim>& mesh1, const Mesh<Dim>& mesh2,
                      const std::array<SegmentSize, Dim>& child_sizes) {
  return mesh1 != mesh2 or
         alg::any_of(child_sizes, [](const Spectral::SegmentSize child_size) {
           ASSERT(child_size != Spectral::SegmentSize::Uninitialized,
                  "Received uninitialized child_size.");
           return child_size != Spectral::SegmentSize::Full;
         });
}

const Matrix& projection_matrix_child_to_parent(const Mesh<1>& child_mesh,
                                                const Mesh<1>& parent_mesh,
                                                const SegmentSize size,
                                                const bool operand_is_massive) {
  constexpr size_t max_points_l =
      maximum_number_of_points<Basis::Legendre, Quadrature::GaussLobatto>;
  // Legendre-Gauss meshes may have a single point (Legendre-Gauss-Lobatto
  // meshes have at least two, so those entries are never requested)
  constexpr size_t min_points_l =
      minimum_number_of_points<Basis::Legendre, Quadrature::Gauss>;
  constexpr size_t max_points_c =
      maximum_number_of_points<Basis::Chebyshev, Quadrature::GaussLobatto>;
  constexpr size_t min_points_c =
      minimum_number_of_points<Basis::Chebyshev, Quadrature::Gauss>;
  constexpr size_t max_points_f =
      maximum_number_of_points<Basis::Fourier, Quadrature::Equiangular>;
  // Fourier meshes may have a single point (the zeroth harmonic only)
  constexpr size_t min_points_f =
      minimum_number_of_points<Basis::Fourier, Quadrature::Equiangular>;
  verify_meshes(parent_mesh, child_mesh, size);
  // An ERROR rather than an ASSERT, because it would otherwise silently give
  // wrong values
  if (size != SegmentSize::Full and parent_mesh.basis(0) != Basis::Legendre and
      parent_mesh.basis(0) != Basis::Chebyshev) {
    ERROR(
        "h-restriction (from a child to its parent) is only supported for "
        "the Legendre and Chebyshev bases. Got parent: "
        << parent_mesh << ", child: " << child_mesh << ", size: " << size);
  }

  if (operand_is_massive) {
    ASSERT(parent_mesh.extents(0) <= child_mesh.extents(0),
           "Requested projection matrix from child with fewer points ("
               << child_mesh.extents(0) << ") than the parent ("
               << parent_mesh.extents(0) << ")");
    // The restriction operator for massive quantities is just the interpolation
    // transpose
    const auto compute_matrix =
        [](const Basis parent_basis, const Quadrature parent_quadrature,
           const size_t parent_extent, const Basis child_basis,
           const Quadrature child_quadrature, const size_t child_extent,
           const SegmentSize local_child_size) -> Matrix {
      const auto& prolongation_operator = projection_matrix_parent_to_child(
          {parent_extent, parent_basis, parent_quadrature},
          {child_extent, child_basis, child_quadrature}, local_child_size);
      return blaze::trans(prolongation_operator);
    };
    const static auto cache_legendre = make_runtime_cache<
        CacheEnumeration<Quadrature, Quadrature::Gauss,
                         Quadrature::GaussLobatto>,
        CacheRange<min_points_l, max_points_l + 1>,
        CacheEnumeration<Quadrature, Quadrature::Gauss,
                         Quadrature::GaussLobatto>,
        CacheRange<min_points_l, max_points_l + 1>,
        CacheEnumeration<SegmentSize, SegmentSize::Full, SegmentSize::UpperHalf,
                         SegmentSize::LowerHalf>>(
        [compute_matrix](const Quadrature q_parent, const size_t n_parent,
                         const Quadrature q_child, const size_t n_child,
                         const SegmentSize local_child_size) {
          return compute_matrix(Basis::Legendre, q_parent, n_parent,
                                Basis::Legendre, q_child, n_child,
                                local_child_size);
        });
    const static auto cache_chebyshev = make_runtime_cache<
        CacheEnumeration<Quadrature, Quadrature::Gauss,
                         Quadrature::GaussLobatto>,
        CacheRange<min_points_c, max_points_c + 1>,
        CacheEnumeration<Quadrature, Quadrature::Gauss,
                         Quadrature::GaussLobatto>,
        CacheRange<min_points_c, max_points_c + 1>,
        CacheEnumeration<SegmentSize, SegmentSize::Full, SegmentSize::UpperHalf,
                         SegmentSize::LowerHalf>>(
        [compute_matrix](const Quadrature q_parent, const size_t n_parent,
                         const Quadrature q_child, const size_t n_child,
                         const SegmentSize local_child_size) {
          return compute_matrix(Basis::Chebyshev, q_parent, n_parent,
                                Basis::Chebyshev, q_child, n_child,
                                local_child_size);
        });
    const static auto cache_fourier =
        make_runtime_cache<CacheRange<min_points_f, max_points_f + 1>,
                           CacheRange<min_points_f, max_points_f + 1>>(
            [compute_matrix](const size_t n_parent, const size_t n_child) {
              return compute_matrix(Basis::Fourier, Quadrature::Equiangular,
                                    n_parent, Basis::Fourier,
                                    Quadrature::Equiangular, n_child,
                                    SegmentSize::Full);
            });
    if (parent_mesh.basis(0) == Basis::Legendre) {
      return cache_legendre(parent_mesh.quadrature(0), parent_mesh.extents(0),
                            child_mesh.quadrature(0), child_mesh.extents(0),
                            size);
    } else if (parent_mesh.basis(0) == Basis::Chebyshev) {
      return cache_chebyshev(parent_mesh.quadrature(0), parent_mesh.extents(0),
                             child_mesh.quadrature(0), child_mesh.extents(0),
                             size);
    } else {
      // Both Fourier and ZernikeB2 get here
      // In terms of angular interpolation, ZernikeB2 with Equiangular
      // quadrature is identical to Fourier with Equiangular quadrature, so the
      // matrices do not make a distinction
      return cache_fourier(parent_mesh.extents(0), child_mesh.extents(0));
    }
  }

  if (parent_mesh.basis(0) == Basis::Chebyshev and size != SegmentSize::Full) {
    const static auto cache_chebyshev_halves =
        make_runtime_cache<CacheEnumeration<Quadrature, Quadrature::Gauss,
                                            Quadrature::GaussLobatto>,
                           CacheRange<min_points_c, max_points_c + 1>,
                           CacheEnumeration<Quadrature, Quadrature::Gauss,
                                            Quadrature::GaussLobatto>,
                           CacheRange<min_points_c, max_points_c + 1>,
                           CacheEnumeration<SegmentSize, SegmentSize::UpperHalf,
                                            SegmentSize::LowerHalf>>(
            [](const Quadrature q_parent, const size_t n_parent,
               const Quadrature q_child, const size_t n_child,
               const SegmentSize local_child_size) {
              return chebyshev_child_to_parent_matrix(
                  {n_child, Basis::Chebyshev, q_child},
                  {n_parent, Basis::Chebyshev, q_parent}, local_child_size);
            });
    return cache_chebyshev_halves(
        parent_mesh.quadrature(0), parent_mesh.extents(0),
        child_mesh.quadrature(0), child_mesh.extents(0), size);
  }

  switch (size) {
    case SegmentSize::Full: {
      const auto compute_matrix =
          [](const Basis basis_element, const Quadrature quadrature_element,
             const size_t extents_element, const Basis basis_mortar,
             const Quadrature quadrature_mortar, const size_t extents_mortar) {
            const Mesh<1> mesh_element(extents_element, basis_element,
                                       quadrature_element);
            const Mesh<1> mesh_mortar(extents_mortar, basis_mortar,
                                      quadrature_mortar);

            // The projection in spectral space is just a truncation
            // of the modes. (For the Chebyshev basis, restrictions to fewer
            // points don't get here: truncating Chebyshev modes is the L2
            // projection with the Chebyshev weight function, which doesn't
            // conserve the unweighted integral.)
            const auto& spectral_to_grid_element =
                modal_to_nodal_matrix(mesh_element);
            const auto& grid_to_spectral_mortar =
                nodal_to_modal_matrix(mesh_mortar);
            const auto num_modes = std::min(extents_element, extents_mortar);
            Matrix projection(extents_element, extents_mortar, 0.);
            for (size_t i = 0; i < extents_element; ++i) {
              for (size_t j = 0; j < extents_mortar; ++j) {
                for (size_t k = 0; k < num_modes; ++k) {
                  projection(i, j) += spectral_to_grid_element(i, k) *
                                      grid_to_spectral_mortar(k, j);
                }
              }
            }

            return projection;
          };
      const static auto cache_legendre =
          make_runtime_cache<CacheEnumeration<Quadrature, Quadrature::Gauss,
                                              Quadrature::GaussLobatto>,
                             CacheRange<min_points_l, max_points_l + 1>,
                             CacheEnumeration<Quadrature, Quadrature::Gauss,
                                              Quadrature::GaussLobatto>,
                             CacheRange<min_points_l, max_points_l + 1>>(
              [compute_matrix](const Quadrature q_parent, const size_t n_parent,
                               const Quadrature q_child, const size_t n_child) {
                return compute_matrix(Basis::Legendre, q_parent, n_parent,
                                      Basis::Legendre, q_child, n_child);
              });
      const static auto cache_chebyshev =
          make_runtime_cache<CacheEnumeration<Quadrature, Quadrature::Gauss,
                                              Quadrature::GaussLobatto>,
                             CacheRange<min_points_c, max_points_c + 1>,
                             CacheEnumeration<Quadrature, Quadrature::Gauss,
                                              Quadrature::GaussLobatto>,
                             CacheRange<min_points_c, max_points_c + 1>>(
              [compute_matrix](const Quadrature q_parent, const size_t n_parent,
                               const Quadrature q_child, const size_t n_child) {
                // Restriction to fewer points is the unweighted L2
                // projection, as for the Legendre basis. Prolongation
                // (zero-padding the modes) interpolates exactly.
                if (n_parent < n_child) {
                  return chebyshev_child_to_parent_matrix(
                      {n_child, Basis::Chebyshev, q_child},
                      {n_parent, Basis::Chebyshev, q_parent},
                      SegmentSize::Full);
                }
                return compute_matrix(Basis::Chebyshev, q_parent, n_parent,
                                      Basis::Chebyshev, q_child, n_child);
              });
      const static auto cache_fourier =
          make_runtime_cache<CacheRange<min_points_f, max_points_f + 1>,
                             CacheRange<min_points_f, max_points_f + 1>>(
              [compute_matrix](const size_t n_parent, const size_t n_child) {
                return compute_matrix(Basis::Fourier, Quadrature::Equiangular,
                                      n_parent, Basis::Fourier,
                                      Quadrature::Equiangular, n_child);
              });
      if (parent_mesh.basis(0) == Basis::Legendre) {
        return cache_legendre(parent_mesh.quadrature(0), parent_mesh.extents(0),
                              child_mesh.quadrature(0), child_mesh.extents(0));
      } else if (parent_mesh.basis(0) == Basis::Chebyshev) {
        return cache_chebyshev(parent_mesh.quadrature(0),
                               parent_mesh.extents(0), child_mesh.quadrature(0),
                               child_mesh.extents(0));
      } else {
        // Both Fourier and ZernikeB2 get here
        return cache_fourier(parent_mesh.extents(0), child_mesh.extents(0));
      }
    }

    case SegmentSize::UpperHalf: {
      const static auto cache =
          make_runtime_cache<CacheEnumeration<Quadrature, Quadrature::Gauss,
                                              Quadrature::GaussLobatto>,
                             CacheRange<min_points_l, max_points_l + 1>,
                             CacheEnumeration<Quadrature, Quadrature::Gauss,
                                              Quadrature::GaussLobatto>,
                             CacheRange<min_points_l, max_points_l + 1>>(
              [](const Quadrature quadrature_element,
                 const size_t extents_element,
                 const Quadrature quadrature_mortar,
                 const size_t extents_mortar) {
                const Mesh<1> mesh_element(extents_element, Basis::Legendre,
                                           quadrature_element);
                const Mesh<1> mesh_mortar(extents_mortar, Basis::Legendre,
                                          quadrature_mortar);

                // The transformation from the small interval to the large
                // interval in spectral space (see the header):
                //   T_kj = (2k + 1) / 2 int_0^1 P_k(x) P_j(2x - 1) dx,
                // which vanishes for j > k. The integrals
                //   I(k, j) = int_0^1 P_k(x) P_j(y) dx,  y = 2x - 1,
                // are computed with the three-term recurrence of P_k(x) in the
                // large-interval index k, writing x = (y + 1) / 2 in terms of
                // the small-interval coordinate y:
                //   (k + 1) I(k + 1, j) = (2k + 1) X(k, j) - k I(k - 1, j),
                //   X(k, j) = int_0^1 P_k(x) x P_j(y) dx
                //     = ((j + 1) I(k, j + 1) + j I(k, j - 1)) / (2 (2j + 1))
                //       + I(k, j) / 2,
                // starting from I(0, j) = delta_j0. Since |x| <= 1 on the small
                // interval, the recurrence is numerically stable. (Evaluating
                // the closed form in the header loses accuracy to cancellation,
                // about 1e-10 at 21 points.)
                Matrix integrals(extents_element, extents_element + 1, 0.);
                integrals(0, 0) = 1.;
                for (size_t k = 0; k + 1 < extents_element; ++k) {
                  const double kk = static_cast<double>(k);
                  for (size_t j = 0; j <= k + 1; ++j) {
                    const double jj = static_cast<double>(j);
                    double x_term = (jj + 1.) * integrals(k, j + 1);
                    if (j != 0) {
                      x_term += jj * integrals(k, j - 1);
                    }
                    x_term =
                        x_term / (2. * (2. * jj + 1.)) + 0.5 * integrals(k, j);
                    integrals(k + 1, j) = (2. * kk + 1.) / (kk + 1.) * x_term;
                    if (k != 0) {
                      integrals(k + 1, j) -=
                          kk / (kk + 1.) * integrals(k - 1, j);
                    }
                  }
                }

                const auto& spectral_to_grid_element =
                    modal_to_nodal_matrix(mesh_element);
                const auto& grid_to_spectral_mortar =
                    nodal_to_modal_matrix(mesh_mortar);

                const auto num_modes =
                    std::min(extents_element, extents_mortar);
                Matrix temp(extents_element, num_modes, 0.);
                for (size_t j = 0; j < num_modes; ++j) {
                  for (size_t k = j; k < extents_element; ++k) {
                    const double transformation_entry =
                        (2. * static_cast<double>(k) + 1.) / 2. *
                        integrals(k, j);
                    for (size_t i = 0; i < extents_element; ++i) {
                      temp(i, j) +=
                          spectral_to_grid_element(i, k) * transformation_entry;
                    }
                  }
                }

                Matrix projection(extents_element, extents_mortar, 0.);
                for (size_t i = 0; i < extents_element; ++i) {
                  for (size_t j = 0; j < extents_mortar; ++j) {
                    for (size_t k = 0; k < num_modes; ++k) {
                      projection(i, j) +=
                          temp(i, k) * grid_to_spectral_mortar(k, j);
                    }
                  }
                }

                return projection;
              });
      return cache(parent_mesh.quadrature(0), parent_mesh.extents(0),
                   child_mesh.quadrature(0), child_mesh.extents(0));
    }

    case SegmentSize::LowerHalf: {
      const static auto cache =
          make_runtime_cache<CacheEnumeration<Quadrature, Quadrature::Gauss,
                                              Quadrature::GaussLobatto>,
                             CacheRange<min_points_l, max_points_l + 1>,
                             CacheEnumeration<Quadrature, Quadrature::Gauss,
                                              Quadrature::GaussLobatto>,
                             CacheRange<min_points_l, max_points_l + 1>>(
              [](const Quadrature quadrature_element,
                 const size_t extents_element,
                 const Quadrature quadrature_mortar,
                 const size_t extents_mortar) {
                const Mesh<1> mesh_element(extents_element, Basis::Legendre,
                                           quadrature_element);
                const Mesh<1> mesh_mortar(extents_mortar, Basis::Legendre,
                                          quadrature_mortar);

                // The lower-half matrices are generated from the upper-half
                // matrices using symmetry.
                const auto& projection_upper_half =
                    projection_matrix_child_to_parent(mesh_mortar, mesh_element,
                                                      SegmentSize::UpperHalf);

                Matrix projection_lower_half(extents_element, extents_mortar);
                for (size_t i = 0; i < extents_element; ++i) {
                  for (size_t j = 0; j < extents_mortar; ++j) {
                    projection_lower_half(i, j) = projection_upper_half(
                        extents_element - i - 1, extents_mortar - j - 1);
                  }
                }

                return projection_lower_half;
              });
      return cache(parent_mesh.quadrature(0), parent_mesh.extents(0),
                   child_mesh.quadrature(0), child_mesh.extents(0));
    }

    default:
      ERROR("Invalid SegmentSize");
  }
}

template <size_t Dim>
std::array<std::reference_wrapper<const Matrix>, Dim>
projection_matrix_child_to_parent(
    const Mesh<Dim>& child_mesh, const Mesh<Dim>& parent_mesh,
    const std::array<SegmentSize, Dim>& child_sizes,
    const bool operand_is_massive) {
  static const Matrix identity{};
  auto projection_matrix = make_array<Dim>(std::cref(identity));
  const auto child_mesh_slices = child_mesh.slices();
  const auto parent_mesh_slices = parent_mesh.slices();
  for (size_t d = 0; d < Dim; ++d) {
    const auto child_mesh_slice = gsl::at(child_mesh_slices, d);
    const auto parent_mesh_slice = gsl::at(parent_mesh_slices, d);
    const auto child_size = gsl::at(child_sizes, d);
    if (child_size == SegmentSize::Full and
        child_mesh_slice == parent_mesh_slice) {
      // No projection necessary, keep matrix the identity in this dimension
      continue;
    }
    gsl::at(projection_matrix, d) = projection_matrix_child_to_parent(
        child_mesh_slice, parent_mesh_slice, child_size, operand_is_massive);
  }
  return projection_matrix;
}

const Matrix& projection_matrix_parent_to_child(const Mesh<1>& parent_mesh,
                                                const Mesh<1>& child_mesh,
                                                const SegmentSize size) {
  // Legendre-Gauss and Chebyshev-Gauss meshes may have a single point
  // (Gauss-Lobatto meshes have at least two, so those entries are never
  // requested)
  constexpr size_t min_points =
      std::min(minimum_number_of_points<Basis::Legendre, Quadrature::Gauss>,
               minimum_number_of_points<Basis::Chebyshev, Quadrature::Gauss>);
  constexpr size_t max_points = std::max(
      maximum_number_of_points<Basis::Legendre, Quadrature::GaussLobatto>,
      maximum_number_of_points<Basis::Chebyshev, Quadrature::GaussLobatto>);
  verify_meshes(parent_mesh, child_mesh, size);

  // Without h-refinement, the element-to-mortar projection for Chebyshev and
  // Fourier is the same as child_to_parent with roles swapped (zero-padding
  // or, to fewer points, the L2 projection). Delegate to avoid duplicating the
  // cached computation.
  if (size == SegmentSize::Full and
      (parent_mesh.basis(0) == Basis::Chebyshev or
       parent_mesh.basis(0) == Basis::Fourier or
       parent_mesh.basis(0) == Basis::ZernikeB2)) {
    return projection_matrix_child_to_parent(parent_mesh, child_mesh,
                                             SegmentSize::Full);
  }
  // ERRORs rather than ASSERTs, because AMR can request these projections,
  // which would otherwise silently give wrong values
  if (parent_mesh.basis(0) != Basis::Legendre and
      parent_mesh.basis(0) != Basis::Chebyshev) {
    ERROR(
        "h-prolongation (from a parent to its child) is only supported for "
        "the Legendre and Chebyshev bases. Got parent: "
        << parent_mesh << ", child: " << child_mesh << ", size: " << size);
  }
  if (child_mesh.extents(0) < parent_mesh.extents(0)) {
    ERROR(
        "Requested projection matrix to a child (or mortar) with fewer "
        "points ("
        << child_mesh.extents(0) << ") than the parent (or element) ("
        << parent_mesh.extents(0) << "). Got parent: " << parent_mesh
        << ", child: " << child_mesh << ", size: " << size);
  }

  // Element-to-mortar (and parent-to-child) projections on Legendre and
  // Chebyshev meshes are interpolations, which are exact because the child
  // represents every polynomial the parent represents.
  const auto make_interpolators = [](auto interval_transform) {
    return [interval_transform = std::move(interval_transform)](
               const Basis basis, const Quadrature quadrature_mortar,
               const size_t extents_mortar, const Quadrature quadrature_element,
               const size_t extents_element) {
      if (extents_mortar < extents_element) {
        return Matrix{};
      }
      const Mesh<1> mesh_element(extents_element, basis, quadrature_element);
      const Mesh<1> mesh_mortar(extents_mortar, basis, quadrature_mortar);
      return interpolation_matrix(
          mesh_element, interval_transform(collocation_points(mesh_mortar)));
    };
  };

  switch (size) {
    case SegmentSize::Full: {
      const static auto cache = make_runtime_cache<
          CacheEnumeration<Basis, Basis::Legendre, Basis::Chebyshev>,
          CacheEnumeration<Quadrature, Quadrature::Gauss,
                           Quadrature::GaussLobatto>,
          CacheRange<min_points, max_points + 1>,
          CacheEnumeration<Quadrature, Quadrature::Gauss,
                           Quadrature::GaussLobatto>,
          CacheRange<min_points, max_points + 1>>(
          make_interpolators([](const DataVector& x) { return x; }));
      return cache(parent_mesh.basis(0), child_mesh.quadrature(0),
                   child_mesh.extents(0), parent_mesh.quadrature(0),
                   parent_mesh.extents(0));
    }

    case SegmentSize::UpperHalf: {
      const static auto cache = make_runtime_cache<
          CacheEnumeration<Basis, Basis::Legendre, Basis::Chebyshev>,
          CacheEnumeration<Quadrature, Quadrature::Gauss,
                           Quadrature::GaussLobatto>,
          CacheRange<min_points, max_points + 1>,
          CacheEnumeration<Quadrature, Quadrature::Gauss,
                           Quadrature::GaussLobatto>,
          CacheRange<min_points, max_points + 1>>(make_interpolators(
          [](const DataVector& x) { return DataVector(0.5 * (x + 1.)); }));
      return cache(parent_mesh.basis(0), child_mesh.quadrature(0),
                   child_mesh.extents(0), parent_mesh.quadrature(0),
                   parent_mesh.extents(0));
    }

    case SegmentSize::LowerHalf: {
      const static auto cache = make_runtime_cache<
          CacheEnumeration<Basis, Basis::Legendre, Basis::Chebyshev>,
          CacheEnumeration<Quadrature, Quadrature::Gauss,
                           Quadrature::GaussLobatto>,
          CacheRange<min_points, max_points + 1>,
          CacheEnumeration<Quadrature, Quadrature::Gauss,
                           Quadrature::GaussLobatto>,
          CacheRange<min_points, max_points + 1>>(make_interpolators(
          [](const DataVector& x) { return DataVector(0.5 * (x - 1.)); }));
      return cache(parent_mesh.basis(0), child_mesh.quadrature(0),
                   child_mesh.extents(0), parent_mesh.quadrature(0),
                   parent_mesh.extents(0));
    }

    default:
      ERROR("Invalid SegmentSize");
  }
}

template <size_t Dim>
std::array<std::reference_wrapper<const Matrix>, Dim>
projection_matrix_parent_to_child(
    const Mesh<Dim>& parent_mesh, const Mesh<Dim>& child_mesh,
    const std::array<SegmentSize, Dim>& child_sizes) {
  static const Matrix identity{};
  auto projection_matrix = make_array<Dim>(std::cref(identity));
  const auto child_mesh_slices = child_mesh.slices();
  const auto parent_mesh_slices = parent_mesh.slices();
  for (size_t d = 0; d < Dim; ++d) {
    const auto child_mesh_slice = gsl::at(child_mesh_slices, d);
    const auto parent_mesh_slice = gsl::at(parent_mesh_slices, d);
    const auto child_size = gsl::at(child_sizes, d);
    if (child_size == SegmentSize::Full and
        child_mesh_slice == parent_mesh_slice) {
      // No projection necessary, keep matrix the identity in this dimension
      continue;
    }
    gsl::at(projection_matrix, d) = projection_matrix_parent_to_child(
        parent_mesh_slice, child_mesh_slice, child_size);
  }
  return projection_matrix;
}

template <size_t Dim>
std::array<std::reference_wrapper<const Matrix>, Dim> projection_matrices(
    const Mesh<Dim>& source_mesh, const Mesh<Dim>& target_mesh,
    const std::array<SegmentSize, Dim>& source_sizes,
    const std::array<SegmentSize, Dim>& target_sizes,
    const bool operand_is_massive) {
  static const Matrix identity{};
  auto projection_matrices = make_array<Dim>(std::cref(identity));
  const auto source_mesh_slices = source_mesh.slices();
  const auto target_mesh_slices = target_mesh.slices();
  for (size_t d = 0; d < Dim; ++d) {
    const auto& source_mesh_slice = gsl::at(source_mesh_slices, d);
    const auto& target_mesh_slice = gsl::at(target_mesh_slices, d);
    const auto source_size = gsl::at(source_sizes, d);
    const auto target_size = gsl::at(target_sizes, d);
    if (source_size == target_size) {
      if (source_mesh_slice == target_mesh_slice) {
        // No projection necessary, keep matrix the identity in this dimension
      } else {
        // p-restriction (the L2 projection, which is mode truncation except
        // for the Chebyshev basis) and p-prolongation (mode zero-padding)
        gsl::at(projection_matrices, d) = projection_matrix_child_to_parent(
            source_mesh_slice, target_mesh_slice, SegmentSize::Full,
            operand_is_massive);
      }
    } else if (source_size == SegmentSize::Full) {
      // h-prolongation
      ASSERT(not operand_is_massive,
             "Massive projection is a restriction (child to parent); cannot "
             "prolong a massive quantity from parent to child.");
      gsl::at(projection_matrices, d) = projection_matrix_parent_to_child(
          source_mesh_slice, target_mesh_slice, target_size);
    } else {
      // h-restriction
      ASSERT(target_size == SegmentSize::Full,
             "Cannot project from one half of segment to the other.");
      gsl::at(projection_matrices, d) = projection_matrix_child_to_parent(
          source_mesh_slice, target_mesh_slice, source_size,
          operand_is_massive);
    }
  }
  return projection_matrices;
}

void project_spherical_harmonics(const gsl::not_null<double*> result_data,
                                 const double* const source_data,
                                 const size_t num_components,
                                 const size_t num_radial_points,
                                 const size_t l_max_source,
                                 const size_t l_max_target,
                                 const bool operand_is_massive) {
  const ylm::Spherepack& ylm_source = ylm::get_spherepack_cache(l_max_source);
  const ylm::Spherepack& ylm_target = ylm::get_spherepack_cache(l_max_target);
  const size_t source_points_per_component =
      num_radial_points * ylm_source.physical_size();
  const size_t target_points_per_component =
      num_radial_points * ylm_target.physical_size();
  DataVector source_coefficients(ylm_source.spectral_size() *
                                 num_radial_points);
  DataVector target_coefficients(ylm_target.spectral_size() *
                                 num_radial_points);
  // For massive restriction multiply by the angular quadrature weights:
  // I^T = W_target * P_L2 * W_source^{-1}
  const auto scale_by_angular_weights = [num_radial_points](
                                            double* const data,
                                            const std::vector<double>& weights,
                                            const bool invert) {
    for (size_t angular = 0; angular < weights.size(); ++angular) {
      const double factor = invert ? 1.0 / weights[angular] : weights[angular];
      for (size_t radial = 0; radial < num_radial_points; ++radial) {
        data[angular * num_radial_points + radial] *= factor;
      }
    }
  };
  DataVector weighted_source(operand_is_massive ? source_points_per_component
                                                : 0);
  for (size_t component = 0; component < num_components; ++component) {
    const double* source_component =
        source_data + component * source_points_per_component;
    if (operand_is_massive) {
      std::copy(source_component,
                source_component + source_points_per_component,
                weighted_source.data());
      scale_by_angular_weights(weighted_source.data(),
                               ylm_source.integration_weights(), true);
      source_component = weighted_source.data();
    }
    ylm_source.phys_to_spec_all_offsets(
        make_not_null(source_coefficients.data()),
        make_not_null(source_component), num_radial_points);
    ylm::Spherepack::prolong_or_restrict(
        make_not_null(&target_coefficients), source_coefficients, l_max_source,
        l_max_source, l_max_target, l_max_target, num_radial_points);
    double* const result_component =
        result_data.get() + component * target_points_per_component;
    ylm_target.spec_to_phys_all_offsets(
        make_not_null(result_component),
        make_not_null(target_coefficients.data()), num_radial_points);
    if (operand_is_massive) {
      scale_by_angular_weights(result_component,
                               ylm_target.integration_weights(), false);
    }
  }
}

namespace {
// The matrix that projects the radial dependence of the Zernike modes R_n^m
// (with fixed m) from `from_n_r` to `to_n_r` radial (GaussRadauUpper) points:
// it transforms to the modes R_n^m with n <= 2 N_r - 2, keeps the modes both
// meshes represent, and transforms back. For ZernikeB1, m = 0 for even and
// m = 1 for odd functions.
template <Basis BasisType>
Matrix zernike_radial_projection_matrix(const size_t m, const size_t from_n_r,
                                        const size_t to_n_r) {
  Matrix result(to_n_r, from_n_r, 0.0);
  const size_t from_n_max = 2 * from_n_r - 2;
  const size_t to_n_max = 2 * to_n_r - 2;
  if (m > from_n_max or m > to_n_max) {
    return result;
  }
  const Matrix& nodal_to_modal =
      nodal_to_modal_matrix<BasisType, Quadrature::GaussRadauUpper>(from_n_r, m,
                                                                    from_n_max);
  const Matrix& modal_to_nodal =
      modal_to_nodal_matrix<BasisType, Quadrature::GaussRadauUpper>(to_n_r, m,
                                                                    to_n_max);
  const size_t num_modes =
      std::min(nodal_to_modal.rows(), modal_to_nodal.columns());
  dgemm_('N', 'N', to_n_r, from_n_r, num_modes, 1.0, modal_to_nodal.data(),
         modal_to_nodal.spacing(), nodal_to_modal.data(),
         nodal_to_modal.spacing(), 0.0, result.data(), result.spacing());
  return result;
}
// The matrix that projects the Zernike modes R_n^m (with fixed m, and
// n = m, m + 2, ... <= 2 N - 2) on a radial dimension with `source_n_r`
// (GaussRadauUpper) points to one of the two children it is split into:
// - The lower child (`LowerHalf`, r in [0, 1/2]) has the same Zernike basis.
//   The modes are of the form r^m q(r^2), with q a polynomial, which halving r
//   preserves, so a child with at least as many points represents them
//   exactly: the matrix evaluates them at the child's points.
// - The upper child (`UpperHalf`, r in [1/2, 1]) has a Legendre basis. The
//   matrix is the (unweighted) L2 projection to the polynomials the child
//   represents, which is exact if it has at least 2 N - 1 points.
template <Basis BasisType>
Matrix zernike_radial_split_matrix(const size_t m, const size_t source_n_r,
                                   const Mesh<1>& target_mesh,
                                   const SegmentSize target_size) {
  ASSERT(target_size == SegmentSize::LowerHalf or
             target_size == SegmentSize::UpperHalf,
         "Expected the segment size of a child, got " << target_size);
  const size_t target_n_r = target_mesh.extents(0);
  const size_t n_max = 2 * source_n_r - 2;
  if (m > n_max) {
    return Matrix(target_n_r, source_n_r, 0.0);
  }
  const Matrix& nodal_to_modal =
      nodal_to_modal_matrix<BasisType, Quadrature::GaussRadauUpper>(source_n_r,
                                                                    m, n_max);
  const size_t num_modes = nodal_to_modal.rows();
  // The values of the source modes at the points `child_x` (logical
  // coordinates of the child), mapped to the parent
  const auto mode_values = [&](const DataVector& child_x) {
    const DataVector parent_x = target_size == SegmentSize::LowerHalf
                                    ? DataVector{0.5 * (child_x - 1.0)}
                                    : DataVector{0.5 * (child_x + 1.0)};
    Matrix result(child_x.size(), num_modes);
    for (size_t k = 0; k < num_modes; ++k) {
      const DataVector values =
          compute_basis_function_value<BasisType>(m + 2 * k, m, parent_x);
      for (size_t i = 0; i < child_x.size(); ++i) {
        result(i, k) = values[i];
      }
    }
    return result;
  };
  if (target_size == SegmentSize::LowerHalf) {
    return mode_values(collocation_points(target_mesh)) * nodal_to_modal;
  }
  // The Legendre coefficients (P_k, f) / (P_k, P_k) on the upper child, with a
  // Gauss quadrature that integrates the products exactly (f has degree at
  // most n_max). The quadrature may need more points than a Legendre mesh can
  // have, so don't use the cached matrices.
  const size_t num_quadrature_points = std::max(target_n_r, n_max + 1);
  const auto [quadrature_points, quadrature_weights] =
      compute_collocation_points_and_weights<Basis::Legendre,
                                             Quadrature::Gauss>(
          num_quadrature_points);
  const DataVector& target_points = collocation_points(target_mesh);
  Matrix analysis(target_n_r, num_quadrature_points);
  Matrix synthesis(target_n_r, target_n_r);
  for (size_t k = 0; k < target_n_r; ++k) {
    const DataVector legendre_at_quadrature_points =
        compute_basis_function_value<Basis::Legendre>(k, quadrature_points);
    const double norm =
        sum(quadrature_weights * square(legendre_at_quadrature_points));
    for (size_t q = 0; q < num_quadrature_points; ++q) {
      analysis(k, q) =
          quadrature_weights[q] * legendre_at_quadrature_points[q] / norm;
    }
    const DataVector legendre_at_target_points =
        compute_basis_function_value<Basis::Legendre>(k, target_points);
    for (size_t i = 0; i < target_n_r; ++i) {
      synthesis(i, k) = legendre_at_target_points[i];
    }
  }
  return synthesis * analysis * mode_values(quadrature_points) * nodal_to_modal;
}

// The coefficients of the recurrence Q_{n+2} = (a r^2 + b) Q_n - c Q_{n-2}
// of the Zernike radial polynomials Q_n^m (with n = m, m + 2, ... and
// Q_m^m = r^m) of Matsushima & Marcus (1995), as in
// BasisFunctions/Zernike.cpp, with beta = d - 1 in d dimensions
struct ZernikeRecurrenceCoefficients {
  double a;
  double b;
  double c;
};

ZernikeRecurrenceCoefficients zernike_recurrence_coefficients(const double beta,
                                                              const size_t n,
                                                              const size_t m) {
  const auto nn = static_cast<double>(n);
  const auto mm = static_cast<double>(m);
  if (n == m) {
    return {0.5 * (2.0 * mm + beta + 3.0), -0.5 * (2.0 * mm + beta + 1.0), 0.0};
  }
  const double denominator =
      (nn - mm + 2.0) * (nn + mm + beta + 1.0) * (2.0 * nn + beta - 1.0);
  return {(2.0 * nn + beta + 1.0) * (2.0 * nn + beta - 1.0) *
              (2.0 * nn + beta + 3.0) / denominator,
          -(2.0 * nn + beta + 1.0) *
              (2.0 * nn * (nn + beta + 1.0) + 2.0 * mm * (mm + beta - 1.0) +
               (beta - 1.0) * (beta + 1.0)) /
              denominator,
          (nn - mm) * (nn + mm + beta - 1.0) * (2.0 * nn + beta + 3.0) /
              denominator};
}

// The norm sqrt(int_0^1 Q_n^m(r)^2 r^(d - 1) dr), so that Q_n^m / norm is the
// (orthonormal) Zernike basis function R_n^m (BasisFunctions/Zernike.cpp)
double zernike_norm(const double beta, const size_t n, const size_t m) {
  double norm_squared = 0.5 / (static_cast<double>(m) + 0.5 + 0.5 * beta);
  for (size_t i = m + 2; i <= n; i += 2) {
    const auto ii = static_cast<double>(i);
    norm_squared *= (2.0 * ii + beta - 3.0) / (2.0 * ii + beta + 1.0);
  }
  return std::sqrt(norm_squared);
}

// The moments int_0^(1/2) Q_{m+2k}(r) R_j(2r) r^(d - 1) dr of the parent's
// modes against the basis functions R_j = R_{m+2j}^m of the lower child (in
// the child's coordinate r_c = 2r), for k < `num_parent_modes` and
// j < `num_child_modes`.
//
// The recurrence of the Q_n^m in the parent index k multiplies by
// r^2 = r_c^2 / 4, which maps each basis function of the child to its
// neighbors, r_c^2 R_j = t_up R_{j+1} + t_diag R_j + t_down R_{j-1} (from the
// same recurrence), so the moments mu_j(f) = int_0^(1/2) f R_j(2r) r^(d-1) dr
// satisfy mu_j(r^2 f) = (t_up(j) mu_{j+1}(f) + t_diag(j) mu_j(f)
// + t_down(j) mu_{j-1}(f)) / 4. The recurrence starts from
// Q_m^m = r^m = (r_c / 2)^m, whose only nonzero moment is
// mu_0 = 2^-(m + d) norm(Q_m^m), and each step needs one more column than the
// next. Since r <= 1/2 on the child, it is stable.
std::vector<std::vector<double>> zernike_lower_child_moments(
    const double beta, const size_t d, const size_t m,
    const size_t num_parent_modes, const size_t num_child_modes) {
  const size_t width = num_child_modes + num_parent_modes - 1;
  std::vector<double> t_up(width);
  std::vector<double> t_diag(width);
  std::vector<double> t_down(width, 0.0);
  for (size_t j = 0; j < width; ++j) {
    const size_t n = m + 2 * j;
    const auto [a, b, c] = zernike_recurrence_coefficients(beta, n, m);
    const double norm = zernike_norm(beta, n, m);
    t_up[j] = zernike_norm(beta, n + 2, m) / (a * norm);
    t_diag[j] = -b / a;
    if (j > 0) {
      t_down[j] = c * zernike_norm(beta, n - 2, m) / (a * norm);
    }
  }
  std::vector<std::vector<double>> moments(num_parent_modes);
  moments[0].assign(width, 0.0);
  moments[0][0] =
      std::ldexp(zernike_norm(beta, m, m), -static_cast<int>(m + d));
  for (size_t k = 0; k + 1 < num_parent_modes; ++k) {
    const auto [a, b, c] = zernike_recurrence_coefficients(beta, m + 2 * k, m);
    std::vector<double> next(moments[k].size() - 1);
    const std::vector<double>& current = moments[k];
    for (size_t j = 0; j < next.size(); ++j) {
      const double times_r_squared =
          0.25 * (t_up[j] * current[j + 1] + t_diag[j] * current[j] +
                  (j == 0 ? 0.0 : t_down[j] * current[j - 1]));
      next[j] = a * times_r_squared + b * current[j] -
                (k == 0 ? 0.0 : c * moments[k - 1][j]);
    }
    moments[k + 1] = std::move(next);
  }
  for (auto& row : moments) {
    row.resize(num_child_modes);
  }
  return moments;
}

// The moments int_(1/2)^1 r^power f P_j(4r - 3) dr from the moments
// int_(1/2)^1 f P_j(4r - 3) dr against the Legendre basis of the upper child
// (in the child's coordinate y = 4r - 3), using r = (y + 3) / 4 and
// y P_j = ((j + 1) P_{j+1} + j P_{j-1}) / (2j + 1). Each power of r needs one
// more column, so the result has `power` columns fewer.
std::vector<double> legendre_moments_times_r(std::vector<double> moments,
                                             const size_t power) {
  for (size_t p = 0; p < power; ++p) {
    std::vector<double> next(moments.size() - 1);
    for (size_t j = 0; j < next.size(); ++j) {
      const auto jj = static_cast<double>(j);
      next[j] = 0.25 * (((jj + 1.0) * moments[j + 1] +
                         (j == 0 ? 0.0 : jj * moments[j - 1])) /
                            (2.0 * jj + 1.0) +
                        3.0 * moments[j]);
    }
    moments = std::move(next);
  }
  return moments;
}

// The moments int_(1/2)^1 f_k(r) P_j(4r - 3) dr of f_k = Q_{m+2k} r^(d - 1)
// against the Legendre basis of the upper child (in the child's coordinate
// y = 4r - 3), for k < `num_parent_modes` and j < `num_child_modes`.
//
// The recurrence of the Q_n^m in the parent index k multiplies by r^2, which
// `legendre_moments_times_r` applies to the moments (stably, since
// r <= 1). It starts from f_0 = r^(m + d - 1), whose moments follow from
// int_(1/2)^1 P_j(4r - 3) dr = delta_j0 / 2. But f_0 is only 2^-(m + d - 1)
// times its maximum at r = 1/2, so the (absolute) round-off of its moments,
// about eps max|f_0|, is a large relative error near r = 1/2, which the
// recurrence (whose solution Q_n^m grows fastest there) preserves while
// f_k(1/2) grows to the size of max|f_k|: for m = 20 the moments would lose
// about five digits. So the recurrence instead carries
// h_k = f_k / r^(s_k), with s_k chosen so that h_k is about as large near
// r = 1/2 as its maximum, and h_{k+1} = (a r^2 + b) r^(s_k - s_{k+1}) h_k
// - c r^(s_{k-1} - s_{k+1}) h_{k-1}. The powers s_k don't increase with k (the
// Q_n^m flatten as n grows), so the recurrence only multiplies by powers of
// r, and so does the final f_k = r^(s_k) h_k. The s_k follow from the values
// of f_k on a grid, which the same recurrence gives.
std::vector<std::vector<double>> zernike_upper_child_moments(
    const double beta, const size_t d, const size_t m,
    const size_t num_parent_modes, const size_t num_child_modes) {
  const size_t max_power = m + d - 1;
  // s_k: the largest power of 2 by which |f_k| near r = 1/2 (on [1/2, 0.55])
  // is below its maximum (on [1/2, 1]), and at most s_{k-1}
  std::vector<size_t> powers(num_parent_modes);
  {
    constexpr size_t num_grid_points = 65;
    std::vector<double> r(num_grid_points);
    std::vector<double> measure(num_grid_points);
    std::vector<double> q(num_grid_points);
    std::vector<double> q_previous(num_grid_points, 0.0);
    for (size_t i = 0; i < num_grid_points; ++i) {
      r[i] = 0.5 + 0.5 * static_cast<double>(i) /
                       static_cast<double>(num_grid_points - 1);
      measure[i] = std::pow(r[i], static_cast<double>(d - 1));
      q[i] = std::pow(r[i], static_cast<double>(m));
    }
    size_t power = max_power;
    for (size_t k = 0; k < num_parent_modes; ++k) {
      if (k > 0) {
        const auto [a, b, c] =
            zernike_recurrence_coefficients(beta, m + 2 * (k - 1), m);
        for (size_t i = 0; i < num_grid_points; ++i) {
          const double q_next =
              (a * square(r[i]) + b) * q[i] - (k > 1 ? c * q_previous[i] : 0.0);
          q_previous[i] = q[i];
          q[i] = q_next;
        }
      }
      double max_value = 0.0;
      double max_value_near_half = 0.0;
      for (size_t i = 0; i < num_grid_points; ++i) {
        const double value = std::abs(q[i]) * measure[i];
        max_value = std::max(max_value, value);
        if (r[i] <= 0.55) {
          max_value_near_half = std::max(max_value_near_half, value);
        }
      }
      if (max_value_near_half > 0.0) {
        power = std::min(power, static_cast<size_t>(std::floor(std::log2(
                                    max_value / max_value_near_half))));
      }
      powers[k] = power;
    }
  }
  // Row k of h needs num_child_modes + s_k columns for the final
  // multiplication by r^(s_k), and 2 more for each later step
  std::vector<std::vector<double>> h(num_parent_modes);
  {
    std::vector<double> moments_of_one(
        num_child_modes + 2 * (num_parent_modes - 1) + max_power + 1, 0.0);
    moments_of_one[0] = 0.5;
    h[0] = legendre_moments_times_r(std::move(moments_of_one),
                                    max_power - powers[0]);
  }
  for (size_t k = 0; k + 1 < num_parent_modes; ++k) {
    const auto [a, b, c] = zernike_recurrence_coefficients(beta, m + 2 * k, m);
    const std::vector<double> shifted =
        legendre_moments_times_r(h[k], powers[k] - powers[k + 1]);
    const std::vector<double> times_r_squared =
        legendre_moments_times_r(shifted, 2);
    std::vector<double> next(times_r_squared.size());
    for (size_t j = 0; j < next.size(); ++j) {
      next[j] = a * times_r_squared[j] + b * shifted[j];
    }
    if (k > 0) {
      const std::vector<double> previous =
          legendre_moments_times_r(h[k - 1], powers[k - 1] - powers[k + 1]);
      for (size_t j = 0; j < next.size(); ++j) {
        next[j] -= c * previous[j];
      }
    }
    h[k + 1] = std::move(next);
  }
  std::vector<std::vector<double>> moments(num_parent_modes);
  for (size_t k = 0; k < num_parent_modes; ++k) {
    moments[k] = legendre_moments_times_r(h[k], powers[k]);
    moments[k].resize(num_child_modes);
  }
  return moments;
}

// The matrix that projects data with angular index m on a child of a radial
// dimension with a Zernike basis (ZernikeB1, B2 or B3, in d = 1, 2 or 3
// dimensions) to the parent with `parent_n_r` (GaussRadauUpper) points: the
// L2 projection, with the measure r^(d - 1) dr in which the Zernike modes are
// orthogonal, of the data on the child (extended by zero to the rest of the
// parent) to the modes R_n^m (n = m, m + 2, ... <= 2 N - 2) of the parent. The
// lower child (`LowerHalf`, r in [0, 1/2]) has the same Zernike basis and the
// upper child (`UpperHalf`, r in [1/2, 1]) a Legendre basis. The coefficients
// of the (orthonormal) parent modes are a_k = int R_{m+2k} u r^(d - 1) dr over
// the child, so with the coefficients c_j of the data in the child's basis
// phi_j, a_k = sum_j c_j int R_{m+2k} phi_j r^(d - 1) dr. The integrals follow
// from the recurrence of the Zernike modes in the parent index k (see
// `zernike_lower_child_moments` and `zernike_upper_child_moments`), with no
// quadrature. Since the modes with n = 0 are constant, joining the children
// conserves the integral of the data with the measure r^(d - 1) dr.
template <Basis BasisType>
Matrix zernike_radial_join_matrix(const size_t m, const Mesh<1>& child_mesh,
                                  const SegmentSize child_size,
                                  const size_t parent_n_r) {
  ASSERT(child_size == SegmentSize::LowerHalf or
             child_size == SegmentSize::UpperHalf,
         "Expected the segment size of a child, got " << child_size);
  constexpr size_t d = BasisType == Basis::ZernikeB1   ? 1
                       : BasisType == Basis::ZernikeB2 ? 2
                                                       : 3;
  constexpr double beta = d - 1.0;
  const size_t child_n_r = child_mesh.extents(0);
  const size_t parent_n_max = 2 * parent_n_r - 2;
  const bool is_lower_child = child_size == SegmentSize::LowerHalf;
  const size_t child_n_max = 2 * child_n_r - 2;
  if (m > parent_n_max or (is_lower_child and m > child_n_max)) {
    return Matrix(parent_n_r, child_n_r, 0.0);
  }
  const Matrix& child_nodal_to_modal =
      is_lower_child
          ? nodal_to_modal_matrix<BasisType, Quadrature::GaussRadauUpper>(
                child_n_r, m, child_n_max)
          : nodal_to_modal_matrix(child_mesh);
  const size_t num_child_modes = child_nodal_to_modal.rows();
  const size_t num_parent_modes = (parent_n_max - m) / 2 + 1;
  const std::vector<std::vector<double>> moments =
      is_lower_child ? zernike_lower_child_moments(beta, d, m, num_parent_modes,
                                                   num_child_modes)
                     : zernike_upper_child_moments(beta, d, m, num_parent_modes,
                                                   num_child_modes);
  Matrix modal_transfer(num_parent_modes, num_child_modes);
  for (size_t k = 0; k < num_parent_modes; ++k) {
    const double norm = zernike_norm(beta, m + 2 * k, m);
    for (size_t j = 0; j < num_child_modes; ++j) {
      modal_transfer(k, j) = moments[k][j] / norm;
    }
  }
  const Mesh<1> parent_mesh{parent_n_r, BasisType, Quadrature::GaussRadauUpper};
  const DataVector& parent_points = collocation_points(parent_mesh);
  Matrix synthesis(parent_n_r, num_parent_modes);
  for (size_t k = 0; k < num_parent_modes; ++k) {
    const DataVector values =
        compute_basis_function_value<BasisType>(m + 2 * k, m, parent_points);
    for (size_t i = 0; i < parent_n_r; ++i) {
      synthesis(i, k) = values[i];
    }
  }
  return synthesis * modal_transfer * child_nodal_to_modal;
}

// Projects `num_disks` disks of `source_n_r` x `source_n_phi` points (a
// ZernikeB2 disk) to disks of `target_n_r` x `target_n_phi` points (a ZernikeB2
// disk, or an annulus with a Legendre radial and a Fourier angular dimension),
// applying the radial matrix `radial_matrices[m]` to the angular modes m
void project_disks(const gsl::not_null<double*> result_data,
                   const double* const source_data, const size_t num_disks,
                   const size_t source_n_r, const size_t source_n_phi,
                   const size_t target_n_r, const size_t target_n_phi,
                   const std::vector<Matrix>& radial_matrices,
                   const bool operand_is_massive) {
  ASSERT(source_n_phi % 2 == 1 and target_n_phi % 2 == 1,
         "The number of angular points of a disk must be odd, got "
             << source_n_phi << " (source) and " << target_n_phi
             << " (target).");
  // Each disk u (N_r x N_phi, column-major) is projected as
  // u_target = sum_j R_{m(j)} (u_source A)_j B_j, where j runs over the
  // angular (Fourier) modes 1, cos(phi), sin(phi), cos(2 phi), ... that both
  // disks represent, (.)_j is column j and B_j is row j. For non-massive
  // operands A is the transpose of the Fourier nodal-to-modal matrix of the
  // source, R_m the radial matrix from the source to the target and B the
  // transpose of the Fourier modal-to-nodal matrix of the target. For massive
  // operands we transpose the projection from the target to the source.
  const size_t num_angular_modes = std::min(source_n_phi, target_n_phi);
  ASSERT(radial_matrices.size() > num_angular_modes / 2,
         "Expected a radial matrix for each angular mode m <= "
             << num_angular_modes / 2 << ", got " << radial_matrices.size()
             << " radial matrices.");
  const Matrix& source_nodal_to_modal =
      nodal_to_modal_matrix<Basis::Fourier, Quadrature::Equiangular>(
          source_n_phi);
  const Matrix& source_modal_to_nodal =
      modal_to_nodal_matrix<Basis::Fourier, Quadrature::Equiangular>(
          source_n_phi);
  const Matrix& target_nodal_to_modal =
      nodal_to_modal_matrix<Basis::Fourier, Quadrature::Equiangular>(
          target_n_phi);
  const Matrix& target_modal_to_nodal =
      modal_to_nodal_matrix<Basis::Fourier, Quadrature::Equiangular>(
          target_n_phi);
  const Matrix angular_analysis =
      operand_is_massive ? source_modal_to_nodal
                         : Matrix(blaze::trans(source_nodal_to_modal));
  const Matrix angular_synthesis =
      operand_is_massive ? target_nodal_to_modal
                         : Matrix(blaze::trans(target_modal_to_nodal));
  const size_t source_points_per_disk = source_n_r * source_n_phi;
  const size_t target_points_per_disk = target_n_r * target_n_phi;
  const gsl::span<const double> source_span(source_data,
                                            num_disks * source_points_per_disk);
  const gsl::span<double> result_span(result_data.get(),
                                      num_disks * target_points_per_disk);
  DataVector source_modes(source_n_r * num_angular_modes);
  DataVector target_modes(target_n_r * num_angular_modes);
  for (size_t disk = 0; disk < num_disks; ++disk) {
    const double* const source_disk =
        source_span.subspan(disk * source_points_per_disk).data();
    double* const target_disk =
        result_span.subspan(disk * target_points_per_disk).data();
    dgemm_('N', 'N', source_n_r, num_angular_modes, source_n_phi, 1.0,
           source_disk, source_n_r, angular_analysis.data(),
           angular_analysis.spacing(), 0.0, source_modes.data(), source_n_r);
    for (size_t j = 0; j < num_angular_modes; ++j) {
      const Matrix& radial = radial_matrices[(j + 1) / 2];
      dgemv_('N', target_n_r, source_n_r, 1.0, radial.data(), radial.spacing(),
             &source_modes[j * source_n_r], 1, 0.0,
             &target_modes[j * target_n_r], 1);
    }
    dgemm_('N', 'N', target_n_r, target_n_phi, num_angular_modes, 1.0,
           target_modes.data(), target_n_r, angular_synthesis.data(),
           angular_synthesis.spacing(), 0.0, target_disk, target_n_r);
  }
}

// Projects `num_components` ZernikeB3 balls or spherical shells with
// `source_n_r` radial points and angular resolution `source_l_max` (a ball has
// l_max = 2 N_r - 2) to balls or spherical shells with `target_n_r` radial
// points and angular resolution `target_l_max`, applying the radial matrix
// `radial_matrices[l]` to the modes of angular degree l
void project_balls(const gsl::not_null<double*> result_data,
                   const double* const source_data, const size_t num_components,
                   const size_t source_n_r, const size_t source_l_max,
                   const size_t target_n_r, const size_t target_l_max,
                   const std::vector<Matrix>& radial_matrices,
                   const bool operand_is_massive) {
  ASSERT(radial_matrices.size() > target_l_max,
         "Expected a radial matrix for each angular degree l <= "
             << target_l_max << ", got " << radial_matrices.size()
             << " radial matrices.");
  ASSERT(not operand_is_massive or (source_l_max == 2 * source_n_r - 2 and
                                    target_l_max == 2 * target_n_r - 2),
         "Massive operands can only be projected between ZernikeB3 balls.");
  const ylm::Spherepack& ylm_source = ylm::get_spherepack_cache(source_l_max);
  const ylm::Spherepack& ylm_target = ylm::get_spherepack_cache(target_l_max);
  const size_t source_points_per_component =
      source_n_r * ylm_source.physical_size();
  const size_t target_points_per_component =
      target_n_r * ylm_target.physical_size();
  // For massive operands, conjugate by the quadrature weights
  const auto weights = [](const size_t n_r, const ylm::Spherepack& ylm) {
    const DataVector& radial_weights =
        compute_collocation_points_and_weights<Basis::ZernikeB3,
                                               Quadrature::GaussRadauUpper>(n_r)
            .second;
    const std::vector<double>& angular_weights = ylm.integration_weights();
    DataVector result(n_r * angular_weights.size());
    for (size_t a = 0; a < angular_weights.size(); ++a) {
      for (size_t i = 0; i < n_r; ++i) {
        result[i + n_r * a] = radial_weights[i] * angular_weights[a];
      }
    }
    return result;
  };
  const DataVector source_weights =
      operand_is_massive ? weights(source_n_r, ylm_source) : DataVector{};
  const DataVector target_weights =
      operand_is_massive ? weights(target_n_r, ylm_target) : DataVector{};
  const auto& target_modes = ylm::get_modes_by_degree_cache(target_l_max);
  DataVector weighted_source(operand_is_massive ? source_points_per_component
                                                : 0);
  DataVector source_coefficients(ylm_source.spectral_size() * source_n_r);
  DataVector restricted_coefficients(ylm_target.spectral_size() * source_n_r);
  DataVector target_coefficients(ylm_target.spectral_size() * target_n_r);
  const gsl::span<const double> source_span(
      source_data, num_components * source_points_per_component);
  const gsl::span<double> result_span(
      result_data.get(), num_components * target_points_per_component);
  for (size_t component = 0; component < num_components; ++component) {
    const gsl::span<const double> source_component = source_span.subspan(
        component * source_points_per_component, source_points_per_component);
    const gsl::span<double> result_component = result_span.subspan(
        component * target_points_per_component, target_points_per_component);
    const double* source_component_data = source_component.data();
    if (operand_is_massive) {
      for (size_t i = 0; i < source_points_per_component; ++i) {
        weighted_source[i] = source_component[i] / source_weights[i];
      }
      source_component_data = weighted_source.data();
    }
    // Angular transform at each radial point, and change of l_max
    ylm_source.phys_to_spec_all_offsets(
        make_not_null(source_coefficients.data()),
        make_not_null(source_component_data), source_n_r);
    ylm::Spherepack::prolong_or_restrict(
        make_not_null(&restricted_coefficients), source_coefficients,
        source_l_max, source_l_max, target_l_max, target_l_max, source_n_r);
    // Radial projection of each angular mode, with the radial dimension
    // varying fastest
    target_coefficients = 0.0;
    for (size_t l = 0; l <= target_l_max; ++l) {
      const Matrix& radial_matrix = radial_matrices[l];
      for (size_t k = target_modes.l_start[l]; k < target_modes.l_start[l + 1];
           ++k) {
        const size_t offset = target_modes.offsets[k];
        dgemv_('N', target_n_r, source_n_r, 1.0, radial_matrix.data(),
               radial_matrix.spacing(),
               &restricted_coefficients[offset * source_n_r], 1, 0.0,
               &target_coefficients[offset * target_n_r], 1);
      }
    }
    ylm_target.spec_to_phys_all_offsets(
        make_not_null(result_component.data()),
        make_not_null(target_coefficients.data()), target_n_r);
    if (operand_is_massive) {
      for (size_t i = 0; i < target_points_per_component; ++i) {
        result_component[i] *= target_weights[i];
      }
    }
  }
}

}  // namespace

void project_zernike_b2_disks(const gsl::not_null<double*> result_data,
                              const double* const source_data,
                              const size_t num_disks, const size_t source_n_r,
                              const size_t source_n_phi,
                              const size_t target_n_r,
                              const size_t target_n_phi,
                              const bool operand_is_massive) {
  ASSERT(source_n_phi / 2 <= 2 * source_n_r - 2 and
             target_n_phi / 2 <= 2 * target_n_r - 2,
         "The highest angular mode of a disk, N_phi / 2, can't exceed the "
         "highest radial mode, 2 N_r - 2. Got (N_r, N_phi) = ("
             << source_n_r << ", " << source_n_phi << ") (source) and ("
             << target_n_r << ", " << target_n_phi << ") (target).");
  std::vector<Matrix> radial_matrices{};
  for (size_t m = 0; m <= std::min(source_n_phi, target_n_phi) / 2; ++m) {
    radial_matrices.push_back(
        operand_is_massive
            ? Matrix(blaze::trans(
                  zernike_radial_projection_matrix<Basis::ZernikeB2>(
                      m, target_n_r, source_n_r)))
            : zernike_radial_projection_matrix<Basis::ZernikeB2>(m, source_n_r,
                                                                 target_n_r));
  }
  project_disks(result_data, source_data, num_disks, source_n_r, source_n_phi,
                target_n_r, target_n_phi, radial_matrices, operand_is_massive);
}

void project_zernike_b3_balls(const gsl::not_null<double*> result_data,
                              const double* const source_data,
                              const size_t num_components,
                              const size_t source_n_r, const size_t target_n_r,
                              const bool operand_is_massive) {
  ASSERT(source_n_r >= 2 and target_n_r >= 2,
         "A ZernikeB3 ball needs at least 2 radial points, got "
             << source_n_r << " (source) and " << target_n_r << " (target).");
  const size_t target_l_max = 2 * target_n_r - 2;
  // The radial matrix for the angular degree l
  std::vector<Matrix> radial_matrices{};
  radial_matrices.reserve(target_l_max + 1);
  for (size_t l = 0; l <= target_l_max; ++l) {
    radial_matrices.push_back(
        zernike_radial_projection_matrix<Basis::ZernikeB3>(l, source_n_r,
                                                           target_n_r));
  }
  project_balls(result_data, source_data, num_components, source_n_r,
                2 * source_n_r - 2, target_n_r, target_l_max, radial_matrices,
                operand_is_massive);
}

namespace {
// Whether `mesh` is a ZernikeB2 disk (in its first two dimensions)
template <size_t Dim>
bool is_zernike_b2_disk(const Mesh<Dim>& mesh) {
  return mesh.basis(0) == Basis::ZernikeB2 and
         mesh.quadrature(0) == Quadrature::GaussRadauUpper and
         mesh.basis(1) == Basis::ZernikeB2 and
         mesh.quadrature(1) == Quadrature::Equiangular;
}
}  // namespace

template <typename VectorType, size_t Dim>
void project(const gsl::not_null<VectorType*> result, const VectorType& source,
             const Mesh<Dim>& source_mesh, const Mesh<Dim>& target_mesh,
             const std::array<SegmentSize, Dim>& source_sizes,
             const std::array<SegmentSize, Dim>& target_sizes,
             const bool operand_is_massive, const Parity parity) {
  ASSERT(result->data() != source.data(),
         "The result must not alias the source, because the result is resized "
         "to the target number of grid points.");
  // The source may hold several components laid out component-major (e.g. a
  // `Variables` or the multiple fields of DG boundary data), so infer the
  // component count from its size.
  ASSERT(source.size() % source_mesh.number_of_grid_points() == 0,
         "The source size (" << source.size()
                             << ") must be a multiple of the number of grid "
                                "points in the source mesh ("
                             << source_mesh.number_of_grid_points() << ").");
  const size_t num_components =
      source.size() / source_mesh.number_of_grid_points();
  result->destructive_resize(num_components *
                             target_mesh.number_of_grid_points());
  // Handle ZernikeB3 balls (before spherical shells, so that projections
  // between a ball and a shell are caught). The checks are ERRORs rather than
  // ASSERTs because AMR can request unsupported projections (e.g. massive
  // operands), which would otherwise silently give wrong values.
  if constexpr (Dim == 3) {
    if (source_mesh.basis(0) == Basis::ZernikeB3 or
        target_mesh.basis(0) == Basis::ZernikeB3) {
      const auto full_sizes = make_array<Dim>(SegmentSize::Full);
      const bool source_is_full_ball =
          source_mesh.basis(0) == Basis::ZernikeB3 and
          source_sizes == full_sizes;
      const bool source_is_ball = source_mesh.basis(0) == Basis::ZernikeB3;
      const bool target_is_ball = target_mesh.basis(0) == Basis::ZernikeB3;
      const auto is_shell = [](const Mesh<Dim>& mesh) {
        return mesh.basis(0) == Basis::Legendre and
               mesh.basis(1) == Basis::SphericalHarmonic and
               mesh.basis(2) == Basis::SphericalHarmonic;
      };
      const bool source_is_shell = is_shell(source_mesh);
      const bool target_is_shell = is_shell(target_mesh);
      const auto lower_sizes = std::array{SegmentSize::LowerHalf,
                                          SegmentSize::Full, SegmentSize::Full};
      const auto upper_sizes = std::array{SegmentSize::UpperHalf,
                                          SegmentSize::Full, SegmentSize::Full};
      const bool is_p_projection =
          source_is_full_ball and target_is_ball and target_sizes == full_sizes;
      const bool is_lower_split = source_is_full_ball and target_is_ball and
                                  target_sizes == lower_sizes;
      const bool is_upper_split = source_is_full_ball and target_is_shell and
                                  target_sizes == upper_sizes;
      const bool is_lower_join = source_is_ball and
                                 source_sizes == lower_sizes and
                                 target_is_ball and target_sizes == full_sizes;
      const bool is_upper_join = source_is_shell and
                                 source_sizes == upper_sizes and
                                 target_is_ball and target_sizes == full_sizes;
      if (not(is_p_projection or is_lower_split or is_upper_split or
              is_lower_join or is_upper_join)) {
        using ::operator<<;
        ERROR(
            "Unsupported projection of a ZernikeB3 ball. Supported are the "
            "projection from a ball to a ball (p-refinement), and the "
            "projections between a ball and the children it is split into in "
            "the radial dimension: a ball (LowerHalf) and a spherical shell "
            "with a Legendre radial dimension (UpperHalf). Got source mesh "
            << source_mesh << " with sizes " << source_sizes
            << " and target mesh " << target_mesh << " with sizes "
            << target_sizes);
      }
      ASSERT((source_is_shell or
              source_mesh.extents(1) == 2 * source_mesh.extents(0) - 1) and
                 source_mesh.extents(2) == 2 * source_mesh.extents(1) - 1 and
                 (target_is_shell or
                  target_mesh.extents(1) == 2 * target_mesh.extents(0) - 1) and
                 target_mesh.extents(2) == 2 * target_mesh.extents(1) - 1,
             "ZernikeB3 projection assumes (N_r, 2 N_r - 1, 4 N_r - 3) "
             "points on a ball, and (N_r, L + 1, 2 L + 1) points on a "
             "spherical shell, got source "
                 << source_mesh << " and target " << target_mesh);
      if (is_p_projection and source_mesh == target_mesh) {
        *result = source;
        return;
      }
      if constexpr (std::is_same_v<VectorType, DataVector>) {
        const size_t source_n_r = source_mesh.extents(0);
        const size_t target_n_r = target_mesh.extents(0);
        if (is_p_projection) {
          project_zernike_b3_balls(make_not_null(result->data()), source.data(),
                                   num_components, source_n_r, target_n_r,
                                   operand_is_massive);
          return;
        }
        if (operand_is_massive) {
          ERROR(
              "Massive operands can't be projected between a ZernikeB3 ball "
              "and its children. Got source mesh "
              << source_mesh << " and target mesh " << target_mesh);
        }
        if (is_lower_split and target_n_r < source_n_r) {
          ERROR(
              "The child of a ZernikeB3 ball (LowerHalf) must have at least "
              "as many radial points as its parent. Got source mesh "
              << source_mesh << " and target mesh " << target_mesh);
        }
        const size_t source_l_max = source_mesh.extents(1) - 1;
        const size_t target_l_max = target_mesh.extents(1) - 1;
        const bool is_join = is_lower_join or is_upper_join;
        std::vector<Matrix> radial_matrices{};
        radial_matrices.reserve(target_l_max + 1);
        for (size_t l = 0; l <= target_l_max; ++l) {
          radial_matrices.push_back(
              is_join ? zernike_radial_join_matrix<Basis::ZernikeB3>(
                            l, source_mesh.slice_through(0), source_sizes[0],
                            target_n_r)
                      : zernike_radial_split_matrix<Basis::ZernikeB3>(
                            l, source_n_r, target_mesh.slice_through(0),
                            target_sizes[0]));
        }
        project_balls(make_not_null(result->data()), source.data(),
                      num_components, source_n_r, source_l_max, target_n_r,
                      target_l_max, radial_matrices, false);
        return;
      } else {
        ERROR(
            "Projecting ZernikeB3 balls is only supported for real data. "
            "Got source mesh "
            << source_mesh << " and target mesh " << target_mesh);
      }
    }
  }
  // Handle spherical shells. This is only supported for real data because the
  // Spherepack angular transforms operate on `double`.
  if constexpr (std::is_same_v<VectorType, DataVector> and
                (Dim == 2 or Dim == 3)) {
    constexpr size_t theta_dim = Dim - 2;
    if (source_mesh.basis(theta_dim) == Basis::SphericalHarmonic and
        source_mesh.basis(theta_dim + 1) == Basis::SphericalHarmonic) {
      ASSERT(target_mesh.basis(theta_dim) == Basis::SphericalHarmonic and
                 target_mesh.basis(theta_dim + 1) == Basis::SphericalHarmonic,
             "Both source and target meshes must be spherical-shell meshes.");
      ASSERT(gsl::at(source_sizes, theta_dim) == SegmentSize::Full and
                 gsl::at(source_sizes, theta_dim + 1) == SegmentSize::Full and
                 gsl::at(target_sizes, theta_dim) == SegmentSize::Full and
                 gsl::at(target_sizes, theta_dim + 1) == SegmentSize::Full,
             "Spherical shells don't support angular h-refinement, so "
             "the angular segment sizes must be Full.");
      const size_t l_max_source = source_mesh.extents(theta_dim) - 1;
      const size_t l_max_target = target_mesh.extents(theta_dim) - 1;
      ASSERT(source_mesh.extents(theta_dim + 1) == 2 * l_max_source + 1 and
                 target_mesh.extents(theta_dim + 1) == 2 * l_max_target + 1,
             "Spherical-shell projection assumes m_max == l_max, i.e. "
             "n_phi == 2 * l_max + 1.");
      size_t num_radial_points = 1;
      if constexpr (Dim == 3) {
        // In 3D, project the radial dimension first
        num_radial_points = target_mesh.extents(0);
        const Matrix& radial_matrix = projection_matrices<1>(
            source_mesh.slice_through(0), target_mesh.slice_through(0),
            {{gsl::at(source_sizes, 0)}}, {{gsl::at(target_sizes, 0)}},
            operand_is_massive)[0];
        static const Matrix identity{};
        if (radial_matrix != identity) {
          const auto radial_matrices =
              std::array{std::cref(radial_matrix), std::cref(identity),
                         std::cref(identity)};
          if (l_max_source == l_max_target) {
            // Only radial projection needed, write directly into `result`
            apply_matrices(result, radial_matrices, source,
                           source_mesh.extents());
          } else {
            // First radial, then angular projection
            const auto radially_projected =
                apply_matrices(radial_matrices, source, source_mesh.extents());
            project_spherical_harmonics(
                make_not_null(result->data()), radially_projected.data(),
                num_components, num_radial_points, l_max_source, l_max_target,
                operand_is_massive);
          }
          return;
        }
      }
      if (l_max_source == l_max_target) {
        *result = source;
      } else {
        project_spherical_harmonics(
            make_not_null(result->data()), source.data(), num_components,
            num_radial_points, l_max_source, l_max_target, operand_is_massive);
      }
      return;
    }
  }
  // Handle ZernikeB2 disks and full cylinders. If the radial extent changes,
  // or the radial dimension is split, project each disk with
  // project_disks(). Otherwise the tensor-product projection handles changes
  // of the other extents.
  if constexpr (Dim == 2 or Dim == 3) {
    if (is_zernike_b2_disk(source_mesh) or is_zernike_b2_disk(target_mesh)) {
      // ERRORs rather than ASSERTs, because AMR can request unsupported
      // projections (e.g. massive operands), which would otherwise silently
      // give wrong values
      const auto is_annulus = [](const Mesh<Dim>& mesh) {
        return mesh.basis(0) == Basis::Legendre and
               mesh.basis(1) == Basis::Fourier and
               mesh.quadrature(1) == Quadrature::Equiangular;
      };
      // The segment sizes of the disk dimensions
      const auto disk_sizes = [](const std::array<SegmentSize, Dim>& sizes) {
        return std::array{sizes[0], sizes[1]};
      };
      constexpr auto full = std::array{SegmentSize::Full, SegmentSize::Full};
      constexpr auto lower =
          std::array{SegmentSize::LowerHalf, SegmentSize::Full};
      constexpr auto upper =
          std::array{SegmentSize::UpperHalf, SegmentSize::Full};
      const bool source_is_disk = is_zernike_b2_disk(source_mesh);
      const bool target_is_disk = is_zernike_b2_disk(target_mesh);
      const bool source_is_full_disk =
          source_is_disk and disk_sizes(source_sizes) == full;
      const bool target_is_full_disk =
          target_is_disk and disk_sizes(target_sizes) == full;
      const bool is_p_projection = source_is_full_disk and target_is_full_disk;
      const bool is_lower_split = source_is_full_disk and target_is_disk and
                                  disk_sizes(target_sizes) == lower;
      const bool is_upper_split = source_is_full_disk and
                                  is_annulus(target_mesh) and
                                  disk_sizes(target_sizes) == upper;
      const bool is_lower_join = source_is_disk and
                                 disk_sizes(source_sizes) == lower and
                                 target_is_full_disk;
      const bool is_upper_join = is_annulus(source_mesh) and
                                 disk_sizes(source_sizes) == upper and
                                 target_is_full_disk;
      const bool is_join = is_lower_join or is_upper_join;
      if (not(is_p_projection or is_lower_split or is_upper_split or is_join)) {
        using ::operator<<;
        ERROR(
            "Unsupported projection of a ZernikeB2 disk or full cylinder. "
            "Supported are the projection from a disk to a disk "
            "(p-refinement), and the projections between a disk and the "
            "children it is split into in the radial dimension: a disk "
            "(LowerHalf) and an annulus with a Legendre radial and a Fourier "
            "angular dimension (UpperHalf). Got source mesh "
            << source_mesh << " with sizes " << source_sizes
            << " and target mesh " << target_mesh << " with sizes "
            << target_sizes);
      }
      const size_t source_n_r = source_mesh.extents(0);
      const size_t target_n_r = target_mesh.extents(0);
      if (not is_p_projection or source_n_r != target_n_r) {
        if constexpr (std::is_same_v<VectorType, DataVector>) {
          if (not is_p_projection and operand_is_massive) {
            ERROR(
                "Massive operands can't be projected between a ZernikeB2 "
                "disk and its children. Got source mesh "
                << source_mesh << " and target mesh " << target_mesh);
          }
          if (is_lower_split and target_n_r < source_n_r) {
            ERROR(
                "The child of a ZernikeB2 disk (LowerHalf) must have at least "
                "as many radial points as its parent. Got source mesh "
                << source_mesh << " and target mesh " << target_mesh);
          }
          // In 3D, project the third dimension first (unless its mesh and
          // segment size don't change), then each disk
          const DataVector projected_source = [&]() -> DataVector {
            if constexpr (Dim == 3) {
              static const Matrix identity{};
              const Matrix& third_dim_matrix = projection_matrices<1>(
                  source_mesh.slice_through(2), target_mesh.slice_through(2),
                  {{source_sizes[2]}}, {{target_sizes[2]}},
                  operand_is_massive)[0];
              if (third_dim_matrix != identity) {
                return apply_matrices(
                    std::array{std::cref(identity), std::cref(identity),
                               std::cref(third_dim_matrix)},
                    source, source_mesh.extents());
              }
            }
            return {};
          }();
          const DataVector& disk_source =
              projected_source.size() == 0 ? source : projected_source;
          const size_t source_n_phi = source_mesh.extents(1);
          const size_t target_n_phi = target_mesh.extents(1);
          const size_t num_disks =
              disk_source.size() / (source_n_r * source_n_phi);
          if (is_p_projection) {
            project_zernike_b2_disks(make_not_null(result->data()),
                                     disk_source.data(), num_disks, source_n_r,
                                     source_n_phi, target_n_r, target_n_phi,
                                     operand_is_massive);
          } else {
            std::vector<Matrix> radial_matrices{};
            for (size_t m = 0; m <= std::min(source_n_phi, target_n_phi) / 2;
                 ++m) {
              radial_matrices.push_back(
                  is_join ? zernike_radial_join_matrix<Basis::ZernikeB2>(
                                m, source_mesh.slice_through(0),
                                source_sizes[0], target_n_r)
                          : zernike_radial_split_matrix<Basis::ZernikeB2>(
                                m, source_n_r, target_mesh.slice_through(0),
                                target_sizes[0]));
            }
            project_disks(make_not_null(result->data()), disk_source.data(),
                          num_disks, source_n_r, source_n_phi, target_n_r,
                          target_n_phi, radial_matrices, false);
          }
          return;
        } else {
          ERROR(
              "Changing the radial extent of a ZernikeB2 disk, or splitting "
              "or joining it, is only supported for real data. Got source "
              "mesh "
              << source_mesh << " and target mesh " << target_mesh);
        }
      }
    }
  }
  // Handle a ZernikeB1 radial dimension (bases::cartoon_sphere_inner and
  // bases::cartoon_cylinder_inner, and the 2D face and mortar meshes of
  // the latter), whose projection depends on the parity of the data
  if constexpr (Dim == 2 or Dim == 3) {
    if (source_mesh.basis(0) == Basis::ZernikeB1 or
        target_mesh.basis(0) == Basis::ZernikeB1) {
      // ERRORs rather than ASSERTs, because AMR can request unsupported
      // projections (e.g. massive operands), and projecting with the wrong
      // parity would otherwise silently give wrong values
      const bool source_is_full_b1 =
          source_mesh.basis(0) == Basis::ZernikeB1 and
          source_mesh.quadrature(0) == Quadrature::GaussRadauUpper and
          source_sizes[0] == SegmentSize::Full;
      const bool target_is_b1 =
          target_mesh.basis(0) == Basis::ZernikeB1 and
          target_mesh.quadrature(0) == Quadrature::GaussRadauUpper;
      const bool is_p_projection = source_is_full_b1 and target_is_b1 and
                                   target_sizes[0] == SegmentSize::Full;
      const bool is_lower_split = source_is_full_b1 and target_is_b1 and
                                  target_sizes[0] == SegmentSize::LowerHalf;
      const bool is_upper_split = source_is_full_b1 and
                                  target_mesh.basis(0) == Basis::Legendre and
                                  target_sizes[0] == SegmentSize::UpperHalf;
      const bool target_is_full_b1 =
          target_is_b1 and target_sizes[0] == SegmentSize::Full;
      const bool is_lower_join =
          source_mesh.basis(0) == Basis::ZernikeB1 and
          source_mesh.quadrature(0) == Quadrature::GaussRadauUpper and
          source_sizes[0] == SegmentSize::LowerHalf and target_is_full_b1;
      const bool is_upper_join = source_mesh.basis(0) == Basis::Legendre and
                                 source_sizes[0] == SegmentSize::UpperHalf and
                                 target_is_full_b1;
      if (not(is_p_projection or is_lower_split or is_upper_split or
              is_lower_join or is_upper_join)) {
        ERROR(
            "Unsupported projection of a ZernikeB1 dimension. Supported are "
            "the projection from a ZernikeB1 dimension to a ZernikeB1 "
            "dimension (p-refinement), and the projections between a "
            "ZernikeB1 dimension and the children it is split into: a "
            "ZernikeB1 dimension (LowerHalf) and a Legendre dimension "
            "(UpperHalf). Got source mesh "
            << source_mesh << " with size " << source_sizes[0]
            << " and target mesh " << target_mesh << " with size "
            << target_sizes[0]);
      }
      const size_t source_n_r = source_mesh.extents(0);
      const size_t target_n_r = target_mesh.extents(0);
      // For massive operands, transpose the projection from the target to the
      // source (an empty matrix is the identity). The parity is needed only
      // if the ZernikeB1 extent changes or the dimension is split.
      const Matrix radial_matrix = [&]() -> Matrix {
        if (is_p_projection and source_n_r == target_n_r) {
          return Matrix{};
        }
        if (parity != Parity::Even and parity != Parity::Odd) {
          ERROR(
              "The parity of the data must be Even or Odd to change the "
              "extent of a ZernikeB1 dimension or to split or join it, got "
              << parity << ". Source mesh " << source_mesh << ", target mesh "
              << target_mesh);
        }
        const size_t m = parity == Parity::Even ? 0 : 1;
        if (is_p_projection) {
          if (operand_is_massive) {
            return blaze::trans(
                zernike_radial_projection_matrix<Basis::ZernikeB1>(
                    m, target_n_r, source_n_r));
          }
          return zernike_radial_projection_matrix<Basis::ZernikeB1>(
              m, source_n_r, target_n_r);
        }
        if (operand_is_massive) {
          ERROR(
              "Massive operands can't be projected between a ZernikeB1 "
              "dimension and its children. Got source mesh "
              << source_mesh << " and target mesh " << target_mesh);
        }
        if (is_lower_join or is_upper_join) {
          return zernike_radial_join_matrix<Basis::ZernikeB1>(
              m, source_mesh.slice_through(0), source_sizes[0], target_n_r);
        }
        if (is_lower_split and target_n_r < source_n_r) {
          ERROR(
              "The child of a ZernikeB1 dimension (LowerHalf) must have at "
              "least as many points as its parent. Got source mesh "
              << source_mesh << " and target mesh " << target_mesh);
        }
        return zernike_radial_split_matrix<Basis::ZernikeB1>(
            m, source_n_r, target_mesh.slice_through(0), target_sizes[0]);
      }();
      std::array<SegmentSize, Dim - 1> other_source_sizes{};
      std::array<SegmentSize, Dim - 1> other_target_sizes{};
      for (size_t d = 1; d < Dim; ++d) {
        gsl::at(other_source_sizes, d - 1) = gsl::at(source_sizes, d);
        gsl::at(other_target_sizes, d - 1) = gsl::at(target_sizes, d);
      }
      const auto other_matrices = projection_matrices(
          source_mesh.slice_away(0), target_mesh.slice_away(0),
          other_source_sizes, other_target_sizes, operand_is_massive);
      if constexpr (Dim == 2) {
        apply_matrices(result,
                       std::array<std::reference_wrapper<const Matrix>, 2>{
                           {std::cref(radial_matrix), other_matrices[0]}},
                       source, source_mesh.extents());
      } else {
        apply_matrices(result,
                       std::array<std::reference_wrapper<const Matrix>, 3>{
                           {std::cref(radial_matrix), other_matrices[0],
                            other_matrices[1]}},
                       source, source_mesh.extents());
      }
      return;
    }
  }
  // Fall back to tensor-product projection
  apply_matrices(result,
                 projection_matrices(source_mesh, target_mesh, source_sizes,
                                     target_sizes, operand_is_massive),
                 source, source_mesh.extents());
}

template <size_t DimMinusOne>
size_t hash(const std::array<Spectral::SegmentSize, DimMinusOne>& mortar_size) {
  if constexpr (DimMinusOne == 2) {
    ASSERT(mortar_size[0] != Spectral::SegmentSize::Uninitialized and
               mortar_size[1] != Spectral::SegmentSize::Uninitialized,
           "Cannot hash an uninitialized mortar_size: " << mortar_size[0] << " "
                                                        << mortar_size[1]);
    return (static_cast<size_t>(mortar_size[0]) - 1) % 2 +
           2 * ((static_cast<size_t>(mortar_size[1]) - 1) % 2);
  } else if constexpr (DimMinusOne == 1) {
    ASSERT(mortar_size[0] != Spectral::SegmentSize::Uninitialized,
           "Cannot hash an uninitialized mortar_size: " << mortar_size[0]);
    return (static_cast<size_t>(mortar_size[0]) - 1) % 2;
  } else if constexpr (DimMinusOne == 0) {
    (void)mortar_size;
    return 0;
  } else {
    static_assert(DimMinusOne == 2 or DimMinusOne == 1 or DimMinusOne == 0);
  }
}

template <size_t Dim>
size_t MortarSizeHash<Dim>::operator()(
    const std::array<Spectral::SegmentSize, Dim - 1>& mortar_size) {
  return hash(mortar_size);
}

#define DIM(data) BOOST_PP_TUPLE_ELEM(0, data)
#define INSTANTIATE(r, data)                                                  \
  template bool needs_projection(                                             \
      const Mesh<DIM(data)>& mesh1, const Mesh<DIM(data)>& mesh2,             \
      const std::array<SegmentSize, DIM(data)>& child_sizes);                 \
  template std::array<std::reference_wrapper<const Matrix>, DIM(data)>        \
  projection_matrix_child_to_parent(                                          \
      const Mesh<DIM(data)>& child_mesh, const Mesh<DIM(data)>& parent_mesh,  \
      const std::array<SegmentSize, DIM(data)>& child_sizes,                  \
      bool operand_is_massive);                                               \
  template std::array<std::reference_wrapper<const Matrix>, DIM(data)>        \
  projection_matrix_parent_to_child(                                          \
      const Mesh<DIM(data)>& parent_mesh, const Mesh<DIM(data)>& child_mesh,  \
      const std::array<SegmentSize, DIM(data)>& child_sizes);                 \
  template std::array<std::reference_wrapper<const Matrix>, DIM(data)>        \
  projection_matrices(const Mesh<DIM(data)>& source_mesh,                     \
                      const Mesh<DIM(data)>& target_mesh,                     \
                      const std::array<SegmentSize, DIM(data)>& source_sizes, \
                      const std::array<SegmentSize, DIM(data)>& target_sizes, \
                      bool operand_is_massive);

GENERATE_INSTANTIATIONS(INSTANTIATE, (0, 1, 2, 3))
#undef INSTANTIATE

#define VECTOR(data) BOOST_PP_TUPLE_ELEM(1, data)
#define INSTANTIATE(r, data)                                                  \
  template void project(                                                      \
      gsl::not_null<VECTOR(data)*> result, const VECTOR(data) & source,       \
      const Mesh<DIM(data)>& source_mesh, const Mesh<DIM(data)>& target_mesh, \
      const std::array<SegmentSize, DIM(data)>& source_sizes,                 \
      const std::array<SegmentSize, DIM(data)>& target_sizes,                 \
      bool operand_is_massive, Parity parity);
GENERATE_INSTANTIATIONS(INSTANTIATE, (0, 1, 2, 3),
                        (DataVector, ComplexDataVector))
#undef INSTANTIATE
#undef VECTOR

#define INSTANTIATE(r, data) template class MortarSizeHash<DIM(data)>;
GENERATE_INSTANTIATIONS(INSTANTIATE, (1, 2, 3))
#undef INSTANTIATE

#define INSTANTIATE(r, data)       \
  template size_t hash<DIM(data)>( \
      const std::array<Spectral::SegmentSize, DIM(data)>& mortar_size);
GENERATE_INSTANTIATIONS(INSTANTIATE, (0, 1, 2))
#undef INSTANTIATE

#undef DIM
}  // namespace Spectral
