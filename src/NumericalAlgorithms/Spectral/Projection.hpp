// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <functional>
#include <tuple>

#include "DataStructures/DataVector.hpp"
#include "DataStructures/Matrix.hpp"
#include "DataStructures/Variables.hpp"
#include "NumericalAlgorithms/Spectral/Basis.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "NumericalAlgorithms/Spectral/Parity.hpp"
#include "NumericalAlgorithms/Spectral/ParityFromSymmetry.hpp"
#include "NumericalAlgorithms/Spectral/SegmentSize.hpp"
#include "Utilities/ConstantExpressions.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/TypeTraits/IsA.hpp"

namespace Spectral {
/// Determine whether data needs to be projected between a child mesh and its
/// parent mesh. If no projection is necessary the data may be used as-is.
/// Projection is necessary if the child is either p-refined or h-refined
/// relative to its parent, or both. This operation is symmetric, i.e. it is
/// irrelevant in which order the child and the parent mesh are passed in.
template <size_t Dim>
bool needs_projection(const Mesh<Dim>& mesh1, const Mesh<Dim>& mesh2,
                      const std::array<SegmentSize, Dim>& child_sizes);

/*!
 * \brief The projection matrix from a child mesh to its parent.
 *
 * The projection matrices returned by this function (and by
 * projection_matrix_parent_to_child()) define orthogonal projection operators
 * between the spaces of functions on a parent mesh and its children. These
 * projections are usually the correct way to transfer data between meshes in
 * a mesh-refinement hierarchy, as well as between an element face and its
 * adjacent mortars.
 *
 * These functions assume that the `child_mesh` is at least as fine as the
 * `parent_mesh`, i.e. functions on the `parent_mesh` can be represented exactly
 * on the `child_mesh`. In practice this means that functions can be projected
 * to a mortar (the `child_mesh`) from both adjacent element faces (the
 * `parent_mesh`) without losing accuracy. Similarly, functions in a
 * mesh-refinement hierarchy don't lose accuracy when an element is split
 * (h-refined). For this reason, the `projection_matrix_child_to_parent` is
 * sometimes referred to as a "restriction operator" and the
 * `projection_matrix_parent_to_child` as a "prolongation operator".
 *
 * \par Chebyshev basis
 * Projections to at least as many points (p-prolongation, which zero-pads the
 * Chebyshev modes, and the projection from a parent to a child) interpolate,
 * as for the Legendre basis. Projections to fewer points (p-restriction) and
 * from a child to its parent are the (unweighted) L2 projection, as for the
 * Legendre basis, of the data (on a child extended by zero to the other half
 * of the parent) to the polynomials the target represents. They therefore
 * conserve the integral \f$\int f(x) \mathrm{d}x\f$, which simply
 * truncating the Chebyshev modes (the L2 projection with the Chebyshev weight
 * function \f$1/\sqrt{1-x^2}\f$) would not. Joining children (adding the
 * projections from each child) conserves the integral over the parent, and
 * recovers the data on the parent after a split. For massive operands the
 * restriction is the transpose of the prolongation, as for the Legendre
 * basis.
 *
 * \par Massive quantities
 * If the quantity that should be projected is not a function over the
 * computational grid but a "massive" residual, i.e. a quantity
 * \f$\int_{\Omega_k} f(x) \psi_p(x) \mathrm{d}V\f$ where \f$\psi_p\f$ are the
 * basis functions on the mesh, then pass `true` for the parameter
 * `operand_is_massive` (default is `false`). The restriction operator for this
 * case is just the transpose of the prolongation operator, i.e. just an
 * interpolation matrix transpose. Note that the "massive" residual already
 * takes the difference in element size between parent and children into account
 * by including a Jacobian in the volume element of the integral.
 *
 * \par Implementation details
 * The half-interval projections are based on an equation derived by
 * Saul.  This shows that the projection from the spectral basis for
 * the entire interval to the spectral basis for the upper half
 * interval is
 * \f{equation*}
 * T_{jk} = \frac{2 j + 1}{2} 2^j \sum_{n=0}^{j-k} \binom{j}{k+n}
 * \binom{(j + k + n - 1)/2}{j} \frac{(k + n)!^2}{(2 k + n + 1)! n!}
 * \f}
 *
 * which equals \f$\frac{2 j + 1}{2} \int_0^1 P_j(x) P_k(2 x - 1)
 * \mathrm{d}x\f$. Evaluating this sum in floating point loses accuracy to
 * cancellation (about \f$10^{-10}\f$ at 21 points), so the matrix is instead
 * computed with the three-term recurrence of \f$P_j(x)\f$ in \f$j\f$, writing
 * \f$x\f$ in terms of the coordinate \f$2 x - 1\f$ of the upper half. This is
 * numerically stable because \f$|x| \le 1\f$ on the half interval.
 *
 * \note This and the other matrix-returning projection functions in this file
 * (projection_matrix_parent_to_child(), projection_matrices()) only support
 * tensor-product bases (Legendre, Chebyshev, Fourier, ZernikeB2). They cannot
 * be used for spherical-shell meshes that use the `SphericalHarmonic` basis,
 * because the angular projection couples the \f$\theta\f$ and \f$\phi\f$
 * directions and so cannot be expressed as the per-dimension matrices these
 * functions return. Use Spectral::project() instead whenever spherical-shell
 * meshes must be supported; it dispatches to these matrices for tensor-product
 * meshes and to a Spherepack-based angular projection for spherical-shell
 * meshes.
 */
const Matrix& projection_matrix_child_to_parent(
    const Mesh<1>& child_mesh, const Mesh<1>& parent_mesh, SegmentSize size,
    bool operand_is_massive = false);

/// The projection matrix from a child mesh to its parent, in `Dim` dimensions.
template <size_t Dim>
std::array<std::reference_wrapper<const Matrix>, Dim>
projection_matrix_child_to_parent(
    const Mesh<Dim>& child_mesh, const Mesh<Dim>& parent_mesh,
    const std::array<SegmentSize, Dim>& child_sizes,
    bool operand_is_massive = false);

/// The projection matrix from a parent mesh to one of its children.
///
/// \see projection_matrix_child_to_parent()
const Matrix& projection_matrix_parent_to_child(const Mesh<1>& parent_mesh,
                                                const Mesh<1>& child_mesh,
                                                SegmentSize size);

/// The projection matrix from a parent mesh to one of its children, in `Dim`
/// dimensions
template <size_t Dim>
std::array<std::reference_wrapper<const Matrix>, Dim>
projection_matrix_parent_to_child(
    const Mesh<Dim>& parent_mesh, const Mesh<Dim>& child_mesh,
    const std::array<SegmentSize, Dim>& child_sizes);

/// The projection matrices from a source mesh to a target mesh
/// covering given portions of an element
template <size_t Dim>
std::array<std::reference_wrapper<const Matrix>, Dim> projection_matrices(
    const Mesh<Dim>& source_mesh, const Mesh<Dim>& target_mesh,
    const std::array<SegmentSize, Dim>& source_sizes,
    const std::array<SegmentSize, Dim>& target_sizes,
    bool operand_is_massive = false);

/// Change the angular resolution (`l_max`, with `m_max == l_max`) of volume
/// data on a spherical shell from `source_data` to `result_data`, for
/// `num_components` components each laid out with the radial dimension varying
/// fastest. Uses Spherepack prolong/restrict. \see Spectral::project() for the
/// higher-level interface to call this.
///
/// For non-massive operands this is the L2 (Galerkin) projection,
/// $P_\mathrm{L2}$. For massive operands (`operand_is_massive == true`) the
/// restriction is the transpose of the prolongation (interpolation) operator,
/// $I^T$, which is the L2 projection conjugated by the diagonal matrices $W$ of
/// angular quadrature weights:
/// $I^T = W_\mathrm{target} P_\mathrm{L2} W_\mathrm{source}^{-1}$.
/// This means we divide by the source weights before projecting and multiply by
/// the target weights afterwards. See projection_matrix_child_to_parent() for
/// details on massive operands.
void project_spherical_harmonics(gsl::not_null<double*> result_data,
                                 const double* source_data,
                                 size_t num_components,
                                 size_t num_radial_points, size_t l_max_source,
                                 size_t l_max_target, bool operand_is_massive);

/*!
 * \brief Change the resolution of data on `num_disks` ZernikeB2 disks, stored
 * one after the other, from `source_n_r` radial and `source_n_phi` angular
 * points to `target_n_r` and `target_n_phi` points. \see Spectral::project()
 * for the higher-level interface to call this.
 *
 * Each disk has the radial dimension varying fastest. A disk with \f$N_r\f$
 * radial points and \f$N_\phi = 2 M + 1\f$ angular points represents the
 * functions \f$R_n^m(r) \cos(m \phi)\f$ and \f$R_n^m(r) \sin(m \phi)\f$ with
 * \f$m \leq M\f$ and \f$n = m, m + 2, \ldots \leq 2 N_r - 2\f$, where
 * \f$R_n^m\f$ are the Zernike radial polynomials. The projection transforms
 * to these modes with the quadrature of the source disk, keeps the modes the
 * target disk represents (or zero-pads), and transforms back on the target
 * disk. This is the L2 projection with the area element of the disk.
 *
 * For massive operands (`operand_is_massive == true`) this is instead the
 * transpose of the projection from the target to the source disk, as for
 * other bases (see projection_matrix_child_to_parent()).
 */
void project_zernike_b2_disks(gsl::not_null<double*> result_data,
                              const double* source_data, size_t num_disks,
                              size_t source_n_r, size_t source_n_phi,
                              size_t target_n_r, size_t target_n_phi,
                              bool operand_is_massive);

/*!
 * \brief Change the resolution of data on `num_components` ZernikeB3 balls,
 * stored one after the other, from `source_n_r` to `target_n_r` radial points.
 * \see Spectral::project() for the higher-level interface to call this.
 *
 * A ball with \f$N_r\f$ radial points has \f$L + 1\f$ (Gauss) colatitudinal
 * and \f$2 L + 1\f$ (Equiangular) longitudinal points, where
 * \f$L = 2 N_r - 2\f$, with the radial dimension varying fastest. It
 * represents the functions \f$R_n^\ell(r) Y_{\ell m}(\theta, \phi)\f$ with
 * \f$n = \ell, \ell + 2, \ldots \leq L\f$, where \f$R_n^\ell\f$ are the
 * Zernike radial polynomials. The projection transforms to these modes with
 * the quadrature of the source ball (using Spherepack in the angular
 * dimensions), keeps the modes the target ball represents (or zero-pads), and
 * transforms back on the target ball. This is the L2 projection with the
 * volume element of the ball.
 *
 * For massive operands (`operand_is_massive == true`) the projection is
 * conjugated by the diagonal matrices \f$W\f$ of quadrature weights,
 * \f$W_\mathrm{target} P W_\mathrm{source}^{-1}\f$, which is the transpose
 * of the projection from the target to the source ball (see
 * project_spherical_harmonics()).
 */
void project_zernike_b3_balls(gsl::not_null<double*> result_data,
                              const double* source_data, size_t num_components,
                              size_t source_n_r, size_t target_n_r,
                              bool operand_is_massive);

/// @{
/*!
 * \brief Project volume data from `source_mesh` to `target_mesh`, writing the
 * (resized) result into `*result`.
 *
 * This is the unified entry point for projection regardless of basis. It
 * handles tensor-product meshes, spherical-shell meshes (Legendre radial
 * dimension plus `SphericalHarmonic` angular dimensions with
 * `m_max == l_max`), ZernikeB2 disk and full-cylinder meshes, ZernikeB3
 * full-sphere meshes, and meshes with a ZernikeB1 first dimension:
 * - For tensor-product meshes it delegates to the per-dimension projection
 *   matrices above.
 * - For spherical-shell meshes it projects the radial dimension with the 1D
 *   projection matrix and changes the angular `l_max` with a Spherepack
 *   prolong/restrict. The angular dimensions cannot be h-refined, so their
 *   segment sizes must be `Full`.
 * - For ZernikeB2 disk meshes (2D) and full-cylinder meshes (3D, a disk times
 *   a Legendre or Chebyshev dimension) whose radial extent changes, it
 *   projects each disk with project_zernike_b2_disks() (after projecting the
 *   third dimension with the 1D projection matrix). If only the angular
 *   extent of the disk changes, the tensor-product projection is used: it
 *   agrees with project_zernike_b2_disks() for functions represented on the
 *   disk, and keeps the radial values at each angular mode.
 * - For ZernikeB3 full-sphere (ball) meshes it uses project_zernike_b3_balls().
 * - For meshes whose first dimension is ZernikeB1 (bases::cartoon_sphere_inner
 *   and bases::cartoon_cylinder_inner, and the 2D face and mortar meshes of
 *   the latter) it transforms that dimension to the
 *   Zernike modes \f$R_n^m\f$, with \f$m = 0\f$ for even and \f$m = 1\f$
 *   for odd data (in \f$x\f$), keeps the modes both meshes represent, and
 *   transforms back. The other dimensions use the per-dimension projection
 *   matrices. If the ZernikeB1 extent changes, the data's `parity` must be
 *   `Even` or `Odd`, so all components of `source` must have the same parity.
 *   The `Variables` overload determines the parity of each component from its
 *   tensor indices (see compute_parity_list()).
 *
 * \par h-refinement of Zernike radial dimensions
 * The radial dimension of a ZernikeB1, ZernikeB2 or ZernikeB3 mesh (a parent,
 * with `Full` segment sizes) can be projected to the two children it is split
 * into (see amr::projectors::child_mesh), and back:
 * - The lower child (target size `LowerHalf` in the radial dimension) covers
 *   \f$r \in [0, 1/2]\f$ and has the same mesh as the parent, with at least
 *   as many radial points. It represents the functions of the parent, the
 *   Zernike modes \f$R_n^m(r)\f$ times the angular functions, exactly, since
 *   \f$R_n^m(r/2)\f$ is a combination of the \f$R_{n'}^m(r)\f$ with
 *   \f$n' \leq n\f$, so the projection evaluates them at its points.
 * - The upper child (target size `UpperHalf`) covers \f$r \in [1/2, 1]\f$
 *   and has a Legendre radial dimension: it is an annulus (Legendre times
 *   Fourier), a cylindrical shell, or a spherical shell, or, for a ZernikeB1
 *   dimension, a Legendre dimension. The projection is the (unweighted) L2
 *   projection of each radial mode to the Legendre polynomials, which is exact
 *   if the upper child has at least \f$2 N - 1\f$ radial points, where
 *   \f$N\f$ is the radial extent of the parent.
 *
 * The projection from either child (source size `LowerHalf` or `UpperHalf`
 * in the radial dimension) to its parent (a join) is the L2 projection, with
 * the measure \f$r^{d-1} \mathrm{d}r\f$ in which the Zernike modes of a
 * \f$d\f$-dimensional ball are orthogonal (\f$d = 1, 2, 3\f$ for ZernikeB1,
 * ZernikeB2 and ZernikeB3), of the data on the child to the modes of the
 * parent, independent of the radial extent of the child. Joining the children
 * (adding the projections from each child) therefore conserves the integral of
 * the data over the volume of the parent, and recovers the data on the parent
 * after an exact split.
 *
 * The angular dimensions, and for a full cylinder the third dimension, are
 * projected as for p-refinement (the third dimension may also be split or
 * joined). As for p-refinement, a ZernikeB1 dimension needs the `parity` of
 * the data. Massive operands aren't supported. Unsupported projections of a
 * Zernike radial dimension are `ERROR`s (not only `ASSERT`s), because they
 * would otherwise silently give wrong values.
 *
 * `source_sizes` and `target_sizes` carry h-refinement information (which
 * portion of an element the source/target cover); pass `Full` in every
 * dimension for pure p-refinement.
 *
 * \warning `*result` must not point to `source` (the result is resized to the
 * target number of grid points).
 */
template <typename VectorType, size_t Dim>
void project(gsl::not_null<VectorType*> result, const VectorType& source,
             const Mesh<Dim>& source_mesh, const Mesh<Dim>& target_mesh,
             const std::array<SegmentSize, Dim>& source_sizes,
             const std::array<SegmentSize, Dim>& target_sizes,
             bool operand_is_massive = false,
             Parity parity = Parity::Uninitialized);

template <size_t Dim, typename TagList>
void project(const gsl::not_null<Variables<TagList>*> result,
             const Variables<TagList>& source, const Mesh<Dim>& source_mesh,
             const Mesh<Dim>& target_mesh,
             const std::array<SegmentSize, Dim>& source_sizes,
             const std::array<SegmentSize, Dim>& target_sizes,
             const bool operand_is_massive = false) {
  // Type-erase to the vector implementation with multiple components
  using VectorType = typename Variables<TagList>::vector_type;
  using ValueType = typename Variables<TagList>::value_type;
  result->initialize(target_mesh.number_of_grid_points());
  VectorType result_view(result->data(), result->size());
  // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
  const VectorType source_view(const_cast<ValueType*>(source.data()),
                               source.size());
  // Volume meshes with a ZernikeB1 first dimension are 3D, and the face and
  // mortar meshes of bases::cartoon_cylinder_inner are 2D
  if constexpr (Dim == 2 or Dim == 3) {
    if (source_mesh.basis(0) == Basis::ZernikeB1 or
        target_mesh.basis(0) == Basis::ZernikeB1) {
      // Project each run of consecutive components with the same parity
      constexpr auto parity_run_lengths =
          std::get<0>(compute_parity_list<TagList>());
      const size_t source_num_points = source_mesh.number_of_grid_points();
      const size_t target_num_points = target_mesh.number_of_grid_points();
      size_t component = 0;
      for (size_t run = 0; run < parity_run_lengths.size(); ++run) {
        const size_t run_length = gsl::at(parity_run_lengths, run);
        if (run_length == 0) {
          continue;
        }
        VectorType result_run(&result_view[component * target_num_points],
                              run_length * target_num_points);
        const VectorType source_run(
            // NOLINTNEXTLINE(cppcoreguidelines-pro-type-const-cast)
            const_cast<ValueType*>(&source_view[component * source_num_points]),
            run_length * source_num_points);
        project(make_not_null(&result_run), source_run, source_mesh,
                target_mesh, source_sizes, target_sizes, operand_is_massive,
                run % 2 == 0 ? Parity::Even : Parity::Odd);
        component += run_length;
      }
      return;
    }
  }
  project(make_not_null(&result_view), source_view, source_mesh, target_mesh,
          source_sizes, target_sizes, operand_is_massive);
}

template <size_t Dim, typename T>
T project(const T& source, const Mesh<Dim>& source_mesh,
          const Mesh<Dim>& target_mesh,
          const std::array<SegmentSize, Dim>& source_sizes,
          const std::array<SegmentSize, Dim>& target_sizes,
          const bool operand_is_massive = false,
          [[maybe_unused]] const Parity parity = Parity::Uninitialized) {
  T result{};
  if constexpr (tt::is_a_v<Variables, T>) {
    ASSERT(parity == Parity::Uninitialized,
           "Don't pass a parity when projecting a Variables: the parity of "
           "each component is determined from its tensor indices. Got parity "
               << parity);
    project(make_not_null(&result), source, source_mesh, target_mesh,
            source_sizes, target_sizes, operand_is_massive);
  } else {
    project(make_not_null(&result), source, source_mesh, target_mesh,
            source_sizes, target_sizes, operand_is_massive, parity);
  }
  return result;
}
/// @}

/// @{
/// \brief Performs a perfect hash of the mortars into $2^{d-1}$ slots on the
/// range $[0, 2^{d-1})$.
///
/// This is particularly useful when hashing into statically-sized maps based
/// on the number of dimensions.
template <size_t DimMinusOne>
size_t hash(const std::array<Spectral::SegmentSize, DimMinusOne>& mortar_size);

template <size_t Dim>
struct MortarSizeHash {
  template <size_t MaxSize>
  static constexpr bool is_perfect = MaxSize == two_to_the(Dim);

  size_t operator()(
      const std::array<Spectral::SegmentSize, Dim - 1>& mortar_size);
};
/// @}
}  // namespace Spectral
