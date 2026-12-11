// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <functional>
#include <numbers>
#include <random>
#include <tuple>
#include <type_traits>
#include <utility>
#include <vector>

#include "DataStructures/DataBox/TagName.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/Index.hpp"
#include "DataStructures/IndexIterator.hpp"
#include "DataStructures/Matrix.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Variables.hpp"
#include "Framework/TestHelpers.hpp"
#include "Helpers/DataStructures/MakeWithRandomValues.hpp"
#include "Helpers/NumericalAlgorithms/Spectral/AmrProjection.hpp"
#include "NumericalAlgorithms/LinearOperators/DefiniteIntegral.hpp"
#include "NumericalAlgorithms/Spectral/Basis.hpp"
#include "NumericalAlgorithms/Spectral/BasisFunctionValue.hpp"
#include "NumericalAlgorithms/Spectral/CollocationPointsAndWeights.hpp"
#include "NumericalAlgorithms/Spectral/InterpolationMatrix.hpp"
#include "NumericalAlgorithms/Spectral/LogicalCoordinates.hpp"
#include "NumericalAlgorithms/Spectral/MaximumNumberOfPoints.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "NumericalAlgorithms/Spectral/Parity.hpp"
#include "NumericalAlgorithms/Spectral/Projection.hpp"
#include "NumericalAlgorithms/Spectral/Quadrature.hpp"
#include "NumericalAlgorithms/Spectral/SegmentSize.hpp"
#include "NumericalAlgorithms/SphericalHarmonics/RealSphericalHarmonics.hpp"
#include "Utilities/Algorithm.hpp"
#include "Utilities/ConstantExpressions.hpp"
#include "Utilities/ErrorHandling/Error.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Literals.hpp"
#include "Utilities/MakeArray.hpp"
#include "Utilities/TMPL.hpp"

// Tests the projections that AMR uses between a parent mesh and the children
// it is split into (h-refinement): from the parent to each child (splits) and
// from the children to the parent (joins), for each family of meshes AMR can
// split (see Test_AmrProjectionP.cpp for the p-projection). Splits and joins
// in a Legendre or Chebyshev dimension keep its basis. A Zernike radial
// dimension (ZernikeB1, ZernikeB2 disks and full cylinders, ZernikeB3 balls)
// is split into a lower child with the same Zernike basis and an upper child
// with a Legendre radial dimension (an annulus, cylindrical shell or spherical
// shell).
namespace Spectral {
namespace {
using TestHelpers::AmrProjection::ball_mesh;
using TestHelpers::AmrProjection::check_data;
using TestHelpers::AmrProjection::check_stacked;
using TestHelpers::AmrProjection::disk_mesh;
using TestHelpers::AmrProjection::matrix_times_vector;
using TestHelpers::AmrProjection::multi_indices;
using TestHelpers::AmrProjection::ScalarVar;
using TestHelpers::AmrProjection::spherical_surface_weights;
using TestHelpers::AmrProjection::stack;
using TestHelpers::AmrProjection::VectorVar;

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
// The segment sizes of all the children that a join in the dimensions
// `join_dims` (at least one) combines: LowerHalf or UpperHalf in each joined
// dimension and Full in the others
template <size_t Dim>
std::vector<std::array<SegmentSize, Dim>> join_child_sizes(
    const std::vector<size_t>& join_dims) {
  std::vector<std::array<SegmentSize, Dim>> result{};
  for (size_t child = 0; child < two_to_the(join_dims.size()); ++child) {
    auto sizes = make_array<Dim>(SegmentSize::Full);
    for (size_t i = 0; i < join_dims.size(); ++i) {
      gsl::at(sizes, join_dims[i]) = ((child >> i) & 1) == 1
                                         ? SegmentSize::UpperHalf
                                         : SegmentSize::LowerHalf;
    }
    result.push_back(sizes);
  }
  return result;
}

// The nonempty subsets of `dims`
std::vector<std::vector<size_t>> nonempty_subsets(
    const std::vector<size_t>& dims) {
  std::vector<std::vector<size_t>> result{};
  for (size_t mask = 1; mask < two_to_the(dims.size()); ++mask) {
    std::vector<size_t> subset{};
    for (size_t i = 0; i < dims.size(); ++i) {
      if (((mask >> i) & 1) == 1) {
        subset.push_back(dims[i]);
      }
    }
    result.push_back(std::move(subset));
  }
  return result;
}

// A child mesh and the segment sizes of the part of its parent it covers
template <size_t Dim>
using Child = std::pair<Mesh<Dim>, std::array<SegmentSize, Dim>>;

// Joining the `children` into the parent mesh `parent` (adding the
// projections from each child) projects the functions `function(mode, x)`,
// where x are logical coordinates of the parent, exactly, if each child and
// the parent represent them
template <size_t Dim, typename Mode, typename F>
void check_join_is_exact(const Mesh<Dim>& parent,
                         const std::vector<Child<Dim>>& children,
                         const std::vector<Mode>& modes, const F& function,
                         const Parity parity = Parity::Uninitialized) {
  CAPTURE(parent);
  CAPTURE(parity);
  if (modes.empty()) {
    return;
  }
  const size_t num_points = parent.number_of_grid_points();
  DataVector joined(num_points * modes.size(), 0.0);
  for (const auto& child : children) {
    CAPTURE(child.first);
    CAPTURE(child.second);
    const auto x_child = parent_logical_coordinates(child.first, child.second);
    joined += Spectral::project(
        stack(child.first.number_of_grid_points(), modes,
              [&](const Mode& mode) { return function(mode, x_child); }),
        child.first, parent, child.second, make_array<Dim>(SegmentSize::Full),
        false, parity);
  }
  const auto x_parent = logical_coordinates(parent);
  check_stacked(
      joined,
      stack(num_points, modes,
            [&](const Mode& mode) { return function(mode, x_parent); }),
      num_points, modes, 1.e-12);
}

// Joins of a tensor-product mesh in its Legendre or Chebyshev dimensions are
// exact for the products of the monomials x^k, with k smaller than the extents
// of the parent and all children, and the Fourier modes they all represent in
// Fourier dimensions. The children may have more or fewer points than the
// parent, also in the joined dimensions.
template <size_t Dim>
void test_join_tensor_product(const std::array<Basis, Dim>& bases,
                              const std::array<Quadrature, Dim>& quadratures) {
  INFO("Join tensor product");
  CAPTURE(bases);
  CAPTURE(quadratures);
  std::vector<size_t> joinable_dims{};
  for (size_t d = 0; d < Dim; ++d) {
    if (gsl::at(bases, d) == Basis::Legendre or
        gsl::at(bases, d) == Basis::Chebyshev) {
      joinable_dims.push_back(d);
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
  const auto min_extent = [&bases, &quadratures](const size_t d) -> size_t {
    if (gsl::at(bases, d) == Basis::Fourier) {
      return 1;
    }
    return gsl::at(quadratures, d) == Quadrature::GaussLobatto ? 2 : 1;
  };
  // In 1D test many extents, in higher dimensions a small and a medium one
  std::vector<size_t> parent_extents_1d{};
  for (size_t extent = min_extent(0); extent <= (Dim == 1 ? 10 : 4);
       extent += (Dim == 1 ? 1 : 4 - min_extent(0))) {
    parent_extents_1d.push_back(extent);
  }
  for (const size_t parent_extent : parent_extents_1d) {
    std::array<size_t, Dim> parent_extents{};
    for (size_t d = 0; d < Dim; ++d) {
      gsl::at(parent_extents, d) =
          gsl::at(bases, d) == Basis::Cartoon
              ? 1
              : (gsl::at(bases, d) == Basis::Fourier ? 5 : parent_extent);
    }
    const Mesh<Dim> parent{parent_extents, bases, quadratures};
    for (const auto& join_dims : nonempty_subsets(joinable_dims)) {
      CAPTURE(join_dims);
      const auto children_sizes = join_child_sizes<Dim>(join_dims);
      // The extents of the children: the same as the parent, or some of them
      // finer or coarser (varying between children and dimensions)
      for (const int variant : {0, 1, 2}) {
        Index<Dim> num_modes{parent_extents};
        std::vector<Child<Dim>> children{};
        for (size_t c = 0; c < children_sizes.size(); ++c) {
          std::array<size_t, Dim> extents = parent_extents;
          for (size_t d = 0; d < Dim; ++d) {
            size_t& extent = gsl::at(extents, d);
            const size_t step = gsl::at(bases, d) == Basis::Fourier ? 2 : 1;
            const bool changes = (c + d) % 2 == 0;
            if (gsl::at(bases, d) == Basis::Cartoon or not changes) {
            } else if (variant == 1) {
              extent += step;
            } else if (variant == 2 and extent >= min_extent(d) + step) {
              extent -= step;
            }
            num_modes[d] = std::min(num_modes[d], extent);
          }
          children.emplace_back(Mesh<Dim>{extents, bases, quadratures},
                                children_sizes[c]);
        }
        check_join_is_exact(parent, children, multi_indices(num_modes),
                            function);
      }
    }
  }
}

template <Basis I1Basis>
void test_join_tensor_products() {
  for (const auto quadrature : {Quadrature::Gauss, Quadrature::GaussLobatto}) {
    test_join_tensor_product<1>({{I1Basis}}, {{quadrature}});
    test_join_tensor_product<2>(make_array<2>(I1Basis),
                                make_array<2>(quadrature));
    test_join_tensor_product<3>(make_array<3>(I1Basis),
                                make_array<3>(quadrature));
    test_join_tensor_product<2>(bases::annulus<I1Basis>,
                                {{quadrature, Quadrature::Equiangular}});
    test_join_tensor_product<3>(
        bases::cylindrical_shell<I1Basis>,
        {{quadrature, Quadrature::Equiangular, quadrature}});
    test_join_tensor_product<3>(bases::cartoon_sphere<I1Basis>,
                                {{quadrature, Quadrature::SphericalSymmetry,
                                  Quadrature::SphericalSymmetry}});
    test_join_tensor_product<3>(
        bases::cartoon_cylinder<I1Basis>,
        {{quadrature, quadrature, Quadrature::AxialSymmetry}});
  }
}

// Joins of a spherical shell in its radial dimension are exact for the
// functions x^k n_x^a n_y^b n_z^c (see test_split_spherical_shell), with k
// smaller than the radial extents and a + b + c at most the l_max of the parent
// and both children
template <Basis I1Basis>
void test_join_spherical_shell(const Quadrature radial_quadrature) {
  INFO("Join spherical shell");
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
  const size_t min_n_r = radial_quadrature == Quadrature::GaussLobatto ? 2 : 1;
  const auto lower =
      std::array{SegmentSize::LowerHalf, SegmentSize::Full, SegmentSize::Full};
  const auto upper =
      std::array{SegmentSize::UpperHalf, SegmentSize::Full, SegmentSize::Full};
  for (const auto& [n_r, l_max] :
       std::array{std::pair{2_st, 2_st}, std::pair{4_st, 3_st}}) {
    // The (radial extent, l_max) of the lower and upper child
    for (const auto& [lower_mesh, upper_mesh] :
         {std::pair{std::pair{n_r, l_max}, std::pair{n_r, l_max}},
          std::pair{std::pair{n_r + 2, l_max + 1},
                    std::pair{std::max(n_r - 1, min_n_r), l_max}},
          std::pair{
              std::pair{std::max(n_r - 1, min_n_r), std::max(l_max - 1, 2_st)},
              std::pair{n_r + 1, l_max + 1}}}) {
      const size_t min_radial =
          std::min({n_r, lower_mesh.first, upper_mesh.first});
      const size_t min_l_max =
          std::min({l_max, lower_mesh.second, upper_mesh.second});
      std::vector<std::array<size_t, 4>> modes{};
      for (const auto& angular_powers : powers_up_to_degree<3>(min_l_max)) {
        for (size_t k = 0; k < min_radial; ++k) {
          modes.push_back(
              {{k, angular_powers[0], angular_powers[1], angular_powers[2]}});
        }
      }
      check_join_is_exact(mesh(n_r, l_max),
                          {{mesh(lower_mesh.first, lower_mesh.second), lower},
                           {mesh(upper_mesh.first, upper_mesh.second), upper}},
                          modes, function);
    }
  }
}

// Joins of a ZernikeB1 radial dimension (and, for
// bases::cartoon_cylinder_inner, of the axial dimension y, or both) are exact
// for the functions r^p y^j (see test_split_zernike_b1), with p of the parity
// of the data and at most the degree each mesh represents: 2 N - 2 for even
// and 2 N - 3 for odd data on a ZernikeB1 dimension with N points (the parent,
// and the children covering the lower half of the radial dimension, or all of
// it), and N - 1 on a Legendre radial dimension with N points (the children
// covering the upper half). The children may have more or fewer points than
// the parent.
template <Basis I1Basis>
void test_join_zernike_b1(const Quadrature quadrature) {
  INFO("Join ZernikeB1");
  CAPTURE(I1Basis);
  CAPTURE(quadrature);
  const auto function = [](const std::array<size_t, 2>& k, const auto& x) {
    return DataVector{pow(0.5 * (x.get(0) + 1.0), k[0]) * pow(x.get(1), k[1])};
  };
  const size_t n_y = 3;
  // The extents n - 1, n and n + 1 in y and z
  const auto changed_extent = [](const size_t extent, const size_t variant) {
    return variant == 1 ? extent + 1 : (variant == 2 ? extent - 1 : extent);
  };
  for (const auto parity : {Parity::Even, Parity::Odd}) {
    const size_t m = parity == Parity::Odd ? 1 : 0;
    for (const size_t n_r : {1_st, 2_st, 4_st}) {
      CAPTURE(n_r);
      // The radial extents of children covering the lower half (or all) and
      // the upper half of the radial dimension, for each variant
      const std::array<size_t, 3> zernike_extents{
          {n_r, n_r + 1, std::max(n_r - 1, 1_st)}};
      const std::array<size_t, 3> legendre_extents{
          {std::max(2 * n_r - 1, 2_st), 2 * n_r + 1, 2}};
      for (size_t variant = 0; variant < 3; ++variant) {
        CAPTURE(variant);
        // The child radial mesh for the segment size, and the highest power p
        // it represents
        const auto radial_child =
            [&](const SegmentSize size,
                const size_t child) -> std::pair<Mesh<1>, size_t> {
          // Alternate between the variant and the parent's extent, so that
          // the children of a join in y differ
          const size_t child_variant = child % 2 == 0 ? variant : 0;
          if (size == SegmentSize::UpperHalf) {
            const size_t extent = gsl::at(legendre_extents, child_variant);
            return {Mesh<1>{extent, Basis::Legendre, quadrature}, extent - 1};
          }
          const size_t extent = gsl::at(zernike_extents, child_variant);
          return {
              Mesh<1>{extent, Basis::ZernikeB1, Quadrature::GaussRadauUpper},
              2 * extent - 2};
        };
        // The powers p = m, m + 2, ... <= max_power
        const auto radial_powers = [&m](const size_t max_power) {
          std::vector<size_t> result{};
          for (size_t p = m; p <= max_power; p += 2) {
            result.push_back(p);
          }
          return result;
        };
        {
          INFO("Cartoon sphere");
          const Mesh<3> parent{{{n_r, 1, 1}},
                               bases::cartoon_sphere_inner,
                               quadratures::cartoon_sphere_inner};
          size_t max_power = 2 * n_r - 2;
          std::vector<Child<3>> children{};
          for (const auto& sizes : join_child_sizes<3>({0})) {
            const auto [radial, child_max_power] =
                radial_child(sizes[0], children.size());
            max_power = std::min(max_power, child_max_power);
            children.emplace_back(
                Mesh<3>{{{radial.extents(0), 1, 1}},
                        {{radial.basis(0), Basis::Cartoon, Basis::Cartoon}},
                        {{radial.quadrature(0), Quadrature::SphericalSymmetry,
                          Quadrature::SphericalSymmetry}}},
                sizes);
          }
          std::vector<std::array<size_t, 2>> modes{};
          for (const size_t p : radial_powers(max_power)) {
            modes.push_back({{p, 0}});
          }
          check_join_is_exact(parent, children, modes, function, parity);
        }
        {
          INFO("Cartoon cylinder");
          const Mesh<3> parent{{{n_r, n_y, 1}},
                               bases::cartoon_cylinder_inner<I1Basis>,
                               {{Quadrature::GaussRadauUpper, quadrature,
                                 Quadrature::AxialSymmetry}}};
          for (const auto& join_dims : nonempty_subsets({0, 1})) {
            CAPTURE(join_dims);
            size_t max_power = 2 * n_r - 2;
            size_t num_y_modes = n_y;
            std::vector<Child<3>> children{};
            for (const auto& sizes : join_child_sizes<3>(join_dims)) {
              const size_t child = children.size();
              const auto [radial, child_max_power] =
                  radial_child(sizes[0], child);
              const size_t child_n_y =
                  child % 2 == 1 ? changed_extent(n_y, variant) : n_y;
              max_power = std::min(max_power, child_max_power);
              num_y_modes = std::min(num_y_modes, child_n_y);
              children.emplace_back(
                  Mesh<3>{{{radial.extents(0), child_n_y, 1}},
                          {{radial.basis(0), I1Basis, Basis::Cartoon}},
                          {{radial.quadrature(0), quadrature,
                            Quadrature::AxialSymmetry}}},
                  sizes);
            }
            std::vector<std::array<size_t, 2>> modes{};
            for (const size_t p : radial_powers(max_power)) {
              for (size_t j = 0; j < num_y_modes; ++j) {
                modes.push_back({{p, j}});
              }
            }
            check_join_is_exact(parent, children, modes, function, parity);
          }
        }
      }
    }
  }
}

// The highest degree of the polynomials X^a Y^b that the disk or annulus
// `mesh` represents (the highest radial and angular modes)
size_t max_disk_degree(const Mesh<2>& mesh) {
  return std::min(mesh.basis(0) == Basis::ZernikeB2 ? 2 * mesh.extents(0) - 2
                                                    : mesh.extents(0) - 1,
                  mesh.extents(1) / 2);
}

// The meshes of the children of a disk (or the disk of a full cylinder) with
// `n_r` x `n_phi` points that test_join_disk and test_join_full_cylinder join:
// for each variant a disk (covering the lower half or all of the radial
// dimension) and an annulus (covering the upper half), with more or fewer
// points than the parent
std::array<Mesh<2>, 2> disk_join_children(const size_t variant,
                                          const size_t n_r,
                                          const size_t n_phi) {
  const auto annulus = [](const size_t annulus_n_r,
                          const size_t annulus_n_phi) {
    return Mesh<2>{{{annulus_n_r, annulus_n_phi}},
                   bases::annulus<>,
                   {{Quadrature::GaussLobatto, Quadrature::Equiangular}}};
  };
  switch (variant) {
    case 0:
      return {{disk_mesh(n_r, n_phi), annulus(2 * n_r - 1, n_phi)}};
    case 1:
      return {{disk_mesh(n_r + 1, n_phi + 4), annulus(2, n_phi)}};
    case 2:
      return {{n_r > 2 ? disk_mesh(n_r - 1, n_phi - 4) : disk_mesh(n_r, n_phi),
               annulus(2 * n_r + 1, n_phi + 4)}};
    default:
      ERROR("Unexpected variant " << variant);
  }
}

// Joins of a disk in its radial dimension are exact for the polynomials
// X^a Y^b in the Cartesian coordinates with a + b at most the degree the parent
// and both children represent: 2 N - 2 on a disk and N - 1 on an annulus with
// N radial points, and the highest angular mode
void test_join_disk() {
  INFO("Join disk");
  const auto function = [](const std::array<size_t, 2>& k, const auto& x) {
    const auto cartesian = disk_cartesian_coordinates(x.get(0), x.get(1));
    return DataVector{pow(cartesian[0], k[0]) * pow(cartesian[1], k[1])};
  };
  for (const size_t n_r : {2_st, 3_st}) {
    const Mesh<2> parent = disk_mesh(n_r, 4 * n_r - 3);
    for (size_t variant = 0; variant < 3; ++variant) {
      const auto [lower_child, upper_child] =
          disk_join_children(variant, n_r, parent.extents(1));
      check_join_is_exact(
          parent,
          {{lower_child, {{SegmentSize::LowerHalf, SegmentSize::Full}}},
           {upper_child, {{SegmentSize::UpperHalf, SegmentSize::Full}}}},
          powers_up_to_degree<2>(
              std::min({max_disk_degree(parent), max_disk_degree(lower_child),
                        max_disk_degree(upper_child)})),
          function);
    }
  }
}

// Joins of a full cylinder in its radial dimension, its third dimension z, or
// both, are exact for the polynomials X^a Y^b z^c (see test_join_disk), with
// c smaller than the extents in z
template <Basis I1Basis>
void test_join_full_cylinder(const Quadrature third_quadrature) {
  INFO("Join full cylinder");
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
  const Mesh<3> parent{{{n_r, n_phi, n_z}},
                       bases::full_cylinder<I1Basis>,
                       {{Quadrature::GaussRadauUpper, Quadrature::Equiangular,
                         third_quadrature}}};
  for (const auto& join_dims : nonempty_subsets({0, 2})) {
    CAPTURE(join_dims);
    for (size_t variant = 0; variant < 3; ++variant) {
      size_t max_degree = max_disk_degree(parent.slice_through(0, 1));
      size_t num_z_modes = n_z;
      std::vector<Child<3>> children{};
      for (const auto& sizes : join_child_sizes<3>(join_dims)) {
        const size_t child = children.size();
        // Alternate between the variant and the parent's extents, so that the
        // children of a join in z differ
        const auto disks =
            disk_join_children(child % 2 == 0 ? variant : 0, n_r, n_phi);
        const Mesh<2>& disk =
            sizes[0] == SegmentSize::UpperHalf ? disks[1] : disks[0];
        const size_t child_n_z =
            child % 2 == 1
                ? (variant == 1 ? n_z + 1 : (variant == 2 ? n_z - 1 : n_z))
                : n_z;
        max_degree = std::min(max_degree, max_disk_degree(disk));
        num_z_modes = std::min(num_z_modes, child_n_z);
        children.emplace_back(
            Mesh<3>{
                {{disk.extents(0), disk.extents(1), child_n_z}},
                {{disk.basis(0), disk.basis(1), I1Basis}},
                {{disk.quadrature(0), disk.quadrature(1), third_quadrature}}},
            sizes);
      }
      std::vector<std::array<size_t, 3>> modes{};
      for (const auto& disk_powers : powers_up_to_degree<2>(max_degree)) {
        for (size_t c = 0; c < num_z_modes; ++c) {
          modes.push_back({{disk_powers[0], disk_powers[1], c}});
        }
      }
      check_join_is_exact(parent, children, modes, function);
    }
  }
}

// Joins of a ball in its radial dimension are exact for the polynomials
// X^a Y^b Z^c in the Cartesian coordinates with a + b + c at most the degree
// the parent and both children represent: 2 N - 2 on a ball with N radial
// points, and the smaller of N - 1 and l_max on a spherical shell with N
// radial points
void test_join_ball() {
  INFO("Join ball");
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
    const size_t l_max = 2 * n_r - 2;
    for (const auto& [lower_n_r, upper_n_r, upper_l_max] :
         {std::tuple{n_r, 2 * n_r - 1, l_max}, std::tuple{n_r + 1, 2_st, l_max},
          std::tuple{std::max(n_r - 1, 2_st), 2 * n_r + 1, l_max + 2},
          std::tuple{n_r, 2 * n_r - 1, std::max(l_max - 1, 2_st)}}) {
      check_join_is_exact(
          ball_mesh(n_r),
          {{ball_mesh(lower_n_r),
            {{SegmentSize::LowerHalf, SegmentSize::Full, SegmentSize::Full}}},
           {shell(upper_n_r, upper_l_max),
            {{SegmentSize::UpperHalf, SegmentSize::Full, SegmentSize::Full}}}},
          powers_up_to_degree<3>(
              std::min({l_max, 2 * lower_n_r - 2, upper_n_r - 1, upper_l_max})),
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
SPECTRE_TEST_CASE("Unit.Numerical.Spectral.AmrProjectionH",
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
  test_join_tensor_products<Basis::Legendre>();
  test_join_tensor_products<Basis::Chebyshev>();
  for (const auto quadrature : {Quadrature::Gauss, Quadrature::GaussLobatto}) {
    test_join_spherical_shell<Basis::Legendre>(quadrature);
    test_join_spherical_shell<Basis::Chebyshev>(quadrature);
    test_join_zernike_b1<Basis::Legendre>(quadrature);
    test_join_zernike_b1<Basis::Chebyshev>(quadrature);
    test_join_full_cylinder<Basis::Legendre>(quadrature);
    test_join_full_cylinder<Basis::Chebyshev>(quadrature);
  }
  test_join_disk();
  test_join_ball();
  test_split_cases(make_not_null(&generator));
  test_split_to_coarse_upper_child(make_not_null(&generator));
  test_split_variables(make_not_null(&generator));
  test_joins(make_not_null(&generator));
  test_zernike_joins(make_not_null(&generator));
}
}  // namespace Spectral
