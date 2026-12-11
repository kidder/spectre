// Distributed under the MIT License.
// See LICENSE.txt for details.

#include "Framework/TestingFramework.hpp"

#include <array>
#include <cmath>
#include <cstddef>
#include <limits>
#include <numeric>
#include <optional>
#include <unordered_map>
#include <utility>
#include <vector>

#include "DataStructures/DataBox/DataBox.hpp"
#include "DataStructures/DataBox/Tag.hpp"
#include "DataStructures/DataVector.hpp"
#include "DataStructures/TaggedTuple.hpp"
#include "DataStructures/Tensor/Tensor.hpp"
#include "DataStructures/Tensor/TypeAliases.hpp"
#include "Domain/Amr/Flag.hpp"
#include "Domain/Structure/DirectionMap.hpp"
#include "Domain/Structure/ElementId.hpp"
#include "Domain/Structure/Neighbors.hpp"
#include "Domain/Structure/Side.hpp"
#include "Domain/Structure/Topology.hpp"
#include "Domain/Tags.hpp"
#include "NumericalAlgorithms/Spectral/Basis.hpp"
#include "NumericalAlgorithms/Spectral/LogicalCoordinates.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "NumericalAlgorithms/Spectral/Parity.hpp"
#include "NumericalAlgorithms/Spectral/ParityFromSymmetry.hpp"
#include "NumericalAlgorithms/Spectral/Quadrature.hpp"
#include "ParallelAlgorithms/Amr/Projectors/Mesh.hpp"
#include "ParallelAlgorithms/Amr/Projectors/Tensors.hpp"
#include "ParallelAlgorithms/Amr/Protocols/Projector.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/Literals.hpp"
#include "Utilities/MakeWithValue.hpp"
#include "Utilities/ProtocolHelpers.hpp"
#include "Utilities/TMPL.hpp"

namespace {

struct Tag0 : db::SimpleTag {
  using type = Scalar<DataVector>;
};

template <size_t Dim>
struct Tag1 : db::SimpleTag {
  using type = tnsr::i<DataVector, Dim>;
};

template <size_t Dim>
struct Tag2 : db::SimpleTag {
  using type = tnsr::iJ<DataVector, Dim>;
};

template <typename T>
T f(const T& x, const std::array<double, 3>& c) {
  return c[0] + c[1] * x + c[2] * square(x);
}

template <size_t Dim>
DataVector make_component(
    const tnsr::I<DataVector, Dim, Frame::ElementLogical>& x,
    const double scale) {
  const auto number_of_points = get<0>(x).size();
  DataVector result{number_of_points, scale};
  const auto x_coeffs = std::array{0.75, -1.75, 2.75};
  result *= f(x[0], x_coeffs);
  if constexpr (Dim > 1) {
    const auto y_coeffs = std::array{-0.25, 1.25, -2.25};
    result *= f(x[1], y_coeffs);
  }
  if constexpr (Dim > 2) {
    const auto z_coeffs = std::array{0.125, -1.625, -2.875};
    result *= f(x[2], z_coeffs);
  }
  return result;
}

template <typename TensorType, size_t Dim>
TensorType make_tensor(const tnsr::I<DataVector, Dim, Frame::ElementLogical>& x,
                       const double tensor_scale) {
  TensorType result = make_with_value<TensorType>(
      x, std::numeric_limits<double>::signaling_NaN());
  for (size_t i = 0; i < result.size(); ++i) {
    result[i] = make_component(x, tensor_scale + i);
  }
  return result;
}

template <size_t Dim>
void test_p_refine() {
  const ElementId<Dim> element_id{0};
  const Element<Dim> element{element_id, DirectionMap<Dim, Neighbors<Dim>>{},
                             domain::topologies::hypercube<Dim>};
  const Mesh<Dim> old_mesh{4, Spectral::Basis::Legendre,
                           Spectral::Quadrature::GaussLobatto};
  std::array<size_t, Dim> new_extents{};
  std::iota(new_extents.begin(), new_extents.end(), 3_st);
  const Mesh<Dim> new_mesh{new_extents, Spectral::Basis::Legendre,
                           Spectral::Quadrature::GaussLobatto};
  const auto x_old = logical_coordinates(old_mesh);
  const auto x_new = logical_coordinates(new_mesh);
  auto scalar = make_tensor<typename Tag0::type>(x_old, 1.0);
  auto one_form = make_tensor<typename Tag1<Dim>::type>(x_old, 4.0);
  auto deriv = make_tensor<typename Tag2<Dim>::type>(x_old, 8.0);
  const auto expected_scalar = make_tensor<typename Tag0::type>(x_new, 1.0);
  const auto expected_one_form =
      make_tensor<typename Tag1<Dim>::type>(x_new, 4.0);
  const auto expected_deriv = make_tensor<typename Tag2<Dim>::type>(x_new, 8.0);

  auto box = db::create<
      db::AddSimpleTags<domain::Tags::Mesh<Dim>, domain::Tags::Element<Dim>,
                        Tag0, Tag1<Dim>, Tag2<Dim>>>(
      new_mesh, element, std::move(scalar), std::move(one_form),
      std::move(deriv));

  db::mutate_apply<amr::projectors::ProjectTensors<
      Dim, tmpl::list<Tag0, Tag1<Dim>, Tag2<Dim>>>>(
      make_not_null(&box), std::make_pair(old_mesh, element));
  CHECK_ITERABLE_APPROX(db::get<Tag0>(box), expected_scalar);
  CHECK_ITERABLE_APPROX(db::get<Tag1<Dim>>(box), expected_one_form);
  CHECK_ITERABLE_APPROX(db::get<Tag2<Dim>>(box), expected_deriv);
}

template <size_t Dim>
void test_h_refine() {
  const ElementId<Dim> parent_element_id{0};
  std::array<size_t, Dim> extents{};
  std::iota(extents.begin(), extents.end(), 3_st);
  const Mesh<Dim> mesh{extents, Spectral::Basis::Legendre,
                       Spectral::Quadrature::GaussLobatto};
  const auto parent_x = logical_coordinates(mesh);

  using ElementData =
      tuples::TaggedTuple<domain::Tags::Element<Dim>, domain::Tags::Mesh<Dim>,
                          Tag0, Tag1<Dim>, Tag2<Dim>>;
  const ElementData parent_data{
      Element<Dim>{parent_element_id, {}, domain::topologies::hypercube<Dim>},
      mesh, make_tensor<typename Tag0::type>(parent_x, 1.0),
      make_tensor<typename Tag1<Dim>::type>(parent_x, 4.0),
      make_tensor<typename Tag2<Dim>::type>(parent_x, 8.0)};

  std::unordered_map<ElementId<Dim>, ElementData> children_data{};
  for (size_t child = 0; child < two_to_the(Dim); ++child) {
    auto child_id = parent_element_id;
    auto child_x = parent_x;
    for (size_t d = 0; d < Dim; ++d) {
      const auto side = (child & (1_st << d)) == 0 ? Side::Lower : Side::Upper;
      child_id = child_id.id_of_child(d, side);
      child_x.get(d) *= 0.5;
      child_x.get(d) += side == Side::Upper ? 0.5 : -0.5;
    }
    children_data.emplace(
        child_id,
        ElementData{
            Element<Dim>{child_id, {}, domain::topologies::hypercube<Dim>},
            mesh, make_tensor<typename Tag0::type>(child_x, 1.0),
            make_tensor<typename Tag1<Dim>::type>(child_x, 4.0),
            make_tensor<typename Tag2<Dim>::type>(child_x, 8.0)});
  }

  for (const auto& [child_id, child_data] : children_data) {
    auto box = db::create<
        db::AddSimpleTags<domain::Tags::Mesh<Dim>, domain::Tags::Element<Dim>,
                          Tag0, Tag1<Dim>, Tag2<Dim>>>(
        mesh, get<domain::Tags::Element<Dim>>(child_data),
        typename Tag0::type{}, typename Tag1<Dim>::type{},
        typename Tag2<Dim>::type{});

    db::mutate_apply<amr::projectors::ProjectTensors<
        Dim, tmpl::list<Tag0, Tag1<Dim>, Tag2<Dim>>>>(make_not_null(&box),
                                                      parent_data);

    const auto& expected = children_data.at(child_id);
    CHECK_ITERABLE_APPROX(db::get<Tag0>(box), get<Tag0>(expected));
    CHECK_ITERABLE_APPROX(db::get<Tag1<Dim>>(box), get<Tag1<Dim>>(expected));
    CHECK_ITERABLE_APPROX(db::get<Tag2<Dim>>(box), get<Tag2<Dim>>(expected));
  }

  {
    auto box = db::create<
        db::AddSimpleTags<domain::Tags::Mesh<Dim>, domain::Tags::Element<Dim>,
                          Tag0, Tag1<Dim>, Tag2<Dim>>>(
        mesh, get<domain::Tags::Element<Dim>>(parent_data),
        typename Tag0::type{}, typename Tag1<Dim>::type{},
        typename Tag2<Dim>::type{});

    db::mutate_apply<amr::projectors::ProjectTensors<
        Dim, tmpl::list<Tag0, Tag1<Dim>, Tag2<Dim>>>>(make_not_null(&box),
                                                      children_data);

    CHECK_ITERABLE_APPROX(db::get<Tag0>(box), get<Tag0>(parent_data));
    CHECK_ITERABLE_APPROX(db::get<Tag1<Dim>>(box), get<Tag1<Dim>>(parent_data));
    CHECK_ITERABLE_APPROX(db::get<Tag2<Dim>>(box), get<Tag2<Dim>>(parent_data));
  }
}

template <size_t Dim>
void test_nonuniform_join() {
  const ElementId<Dim> parent_element_id{0};

  using ElementData =
      tuples::TaggedTuple<domain::Tags::Element<Dim>, domain::Tags::Mesh<Dim>,
                          Tag0, Tag1<Dim>, Tag2<Dim>>;

  std::unordered_map<ElementId<Dim>, ElementData> children_data{};
  std::vector<Mesh<Dim>> children_meshes{};
  for (size_t child = 0; child < two_to_the(Dim); ++child) {
    const Mesh<Dim> child_mesh{child + 3, Spectral::Basis::Legendre,
                               Spectral::Quadrature::GaussLobatto};
    children_meshes.push_back(child_mesh);
    auto child_id = parent_element_id;
    auto child_x = logical_coordinates(child_mesh);
    for (size_t d = 0; d < Dim; ++d) {
      const auto side = (child & (1_st << d)) == 0 ? Side::Lower : Side::Upper;
      child_id = child_id.id_of_child(d, side);
      child_x.get(d) *= 0.5;
      child_x.get(d) += side == Side::Upper ? 0.5 : -0.5;
    }
    children_data.emplace(
        child_id,
        ElementData{
            Element<Dim>{child_id, {}, domain::topologies::hypercube<Dim>},
            child_mesh, make_tensor<typename Tag0::type>(child_x, 1.0),
            make_tensor<typename Tag1<Dim>::type>(child_x, 4.0),
            make_tensor<typename Tag2<Dim>::type>(child_x, 8.0)});
  }

  const auto parent_mesh = amr::projectors::parent_mesh(children_meshes);
  const auto parent_x = logical_coordinates(parent_mesh);

  const ElementData parent_data{
      Element<Dim>{parent_element_id, {}, domain::topologies::hypercube<Dim>},
      parent_mesh, make_tensor<typename Tag0::type>(parent_x, 1.0),
      make_tensor<typename Tag1<Dim>::type>(parent_x, 4.0),
      make_tensor<typename Tag2<Dim>::type>(parent_x, 8.0)};

  auto box = db::create<
      db::AddSimpleTags<domain::Tags::Mesh<Dim>, domain::Tags::Element<Dim>,
                        Tag0, Tag1<Dim>, Tag2<Dim>>>(
      parent_mesh, get<domain::Tags::Element<Dim>>(parent_data),
      typename Tag0::type{}, typename Tag1<Dim>::type{},
      typename Tag2<Dim>::type{});

  db::mutate_apply<amr::projectors::ProjectTensors<
      Dim, tmpl::list<Tag0, Tag1<Dim>, Tag2<Dim>>>>(make_not_null(&box),
                                                    children_data);

  auto custom_approx = Approx::custom().scale(1.0).epsilon(1.e-13);
  CHECK_ITERABLE_CUSTOM_APPROX(db::get<Tag0>(box), get<Tag0>(parent_data),
                               custom_approx);
  CHECK_ITERABLE_CUSTOM_APPROX(db::get<Tag1<Dim>>(box),
                               get<Tag1<Dim>>(parent_data), custom_approx);
  CHECK_ITERABLE_CUSTOM_APPROX(db::get<Tag2<Dim>>(box),
                               get<Tag2<Dim>>(parent_data), custom_approx);
}

// The logical coordinate of the parent covering the logical coordinate `x` of
// a child on the `side` of the parent (or of the parent itself, if `side` is
// nullopt)
DataVector parent_coordinate(const DataVector& x,
                             const std::optional<Side>& side) {
  if (not side.has_value()) {
    return x;
  }
  return 0.5 * x + (side.value() == Side::Lower ? -0.5 : 0.5);
}

// A function of the radius r with the given parity: an even polynomial of
// degree 4 or an odd polynomial of degree 3
DataVector radial_function_with_parity(const DataVector& r,
                                       const Spectral::Parity parity) {
  return parity == Spectral::Parity::Even
             ? f(DataVector{square(r)}, {{0.75, -1.75, 2.75}})
             : DataVector{r * (0.5 - 1.5 * square(r))};
}

// A tensor on a mesh with a ZernikeB1 first dimension: components that are
// even in x are even polynomials of degree 4 in the radius r and odd
// components are odd polynomials of degree 3, which meshes with at least 3
// points represent exactly (with N points, even functions up to degree 2 N - 2
// and odd ones up to degree 2 N - 3). On a child (`side`), r is the radius of
// the parent.
template <typename TensorType>
TensorType make_tensor_with_parity(
    const Mesh<3>& mesh, const double tensor_scale,
    const std::optional<Side>& side = std::nullopt) {
  // The logical coordinate is in [-1, 1] and r in [0, 1]
  const DataVector r =
      0.5 * (parent_coordinate(get<0>(logical_coordinates(mesh)), side) + 1.0);
  constexpr auto parities = Spectral::make_component_parity_array<TensorType>();
  TensorType result{mesh.number_of_grid_points()};
  for (size_t i = 0; i < result.size(); ++i) {
    result[i] = (tensor_scale + static_cast<double>(i)) *
                radial_function_with_parity(r, gsl::at(parities, i));
  }
  return result;
}

// p-refinement of a mesh with a ZernikeB1 first dimension, whose projection
// depends on the parity of each tensor component
void test_p_refine_zernike_b1() {
  const ElementId<3> element_id{0};
  const Element<3> element{element_id, DirectionMap<3, Neighbors<3>>{},
                           domain::topologies::cartoon_sphere_inner};
  const auto make_mesh = [](const size_t num_radial_points) {
    return Mesh<3>{{{num_radial_points, 1, 1}},
                   Spectral::bases::cartoon_sphere_inner,
                   Spectral::quadratures::cartoon_sphere_inner};
  };
  for (const auto& [old_mesh, new_mesh] :
       {std::pair{make_mesh(4), make_mesh(3)},
        std::pair{make_mesh(3), make_mesh(5)}}) {
    CAPTURE(old_mesh);
    CAPTURE(new_mesh);
    auto box = db::create<
        db::AddSimpleTags<domain::Tags::Mesh<3>, domain::Tags::Element<3>, Tag0,
                          Tag1<3>, Tag2<3>>>(
        new_mesh, element,
        make_tensor_with_parity<typename Tag0::type>(old_mesh, 1.0),
        make_tensor_with_parity<typename Tag1<3>::type>(old_mesh, 4.0),
        make_tensor_with_parity<typename Tag2<3>::type>(old_mesh, 8.0));
    db::mutate_apply<
        amr::projectors::ProjectTensors<3, tmpl::list<Tag0, Tag1<3>, Tag2<3>>>>(
        make_not_null(&box), std::make_pair(old_mesh, element));
    CHECK_ITERABLE_APPROX(
        db::get<Tag0>(box),
        make_tensor_with_parity<typename Tag0::type>(new_mesh, 1.0));
    CHECK_ITERABLE_APPROX(
        db::get<Tag1<3>>(box),
        make_tensor_with_parity<typename Tag1<3>::type>(new_mesh, 4.0));
    CHECK_ITERABLE_APPROX(
        db::get<Tag2<3>>(box),
        make_tensor_with_parity<typename Tag2<3>::type>(new_mesh, 8.0));
  }
}

// A tensor on a bases::cartoon_cylinder_inner mesh: each component is the
// product of a function of the radius r with the parity of the component (see
// make_tensor_with_parity) and a quadratic polynomial in the axial coordinate
// y of the parent
template <typename TensorType>
TensorType make_cartoon_cylinder_tensor(const Mesh<3>& mesh,
                                        const std::optional<Side>& side,
                                        const double tensor_scale) {
  const auto x = logical_coordinates(mesh);
  const DataVector r = 0.5 * (get<0>(x) + 1.0);
  const DataVector y_part =
      f(parent_coordinate(get<1>(x), side), {{-0.25, 1.25, -2.25}});
  constexpr auto parities = Spectral::make_component_parity_array<TensorType>();
  TensorType result{mesh.number_of_grid_points()};
  for (size_t i = 0; i < result.size(); ++i) {
    result[i] = (tensor_scale + static_cast<double>(i)) *
                radial_function_with_parity(r, gsl::at(parities, i)) * y_part;
  }
  return result;
}

// A tensor on a full-cylinder mesh: each component is the product of a
// function on the disk (Zernike modes up to n = 2 and m = 2) and a quadratic
// polynomial in the axial coordinate z of the parent
template <typename TensorType>
TensorType make_full_cylinder_tensor(const Mesh<3>& mesh,
                                     const std::optional<Side>& side,
                                     const double tensor_scale) {
  const auto x = logical_coordinates(mesh);
  const DataVector r = 0.5 * (get<0>(x) + 1.0);
  const DataVector& phi = get<1>(x);
  const DataVector disk_part = 0.5 - 1.25 * square(r) + 0.75 * r * cos(phi) +
                               1.5 * square(r) * sin(2.0 * phi);
  const DataVector z_part =
      f(parent_coordinate(get<2>(x), side), {{0.125, -1.625, -2.875}});
  TensorType result{mesh.number_of_grid_points()};
  for (size_t i = 0; i < result.size(); ++i) {
    result[i] = (tensor_scale + static_cast<double>(i)) * disk_part * z_part;
  }
  return result;
}

// Split the parent element with mesh `parent_mesh` in `split_dim`, with the
// AMR `flags` (Split in `split_dim`, and p-refinement flags in the other
// dimensions), and check that each child gets the tensors made by
// `make_tensor` on its mesh. Then join the children, and check that the parent
// (with the mesh amr::projectors::parent_mesh gives it) gets the tensors made
// by `make_tensor` on its mesh.
template <typename MakeTensor>
void check_split(const Mesh<3>& parent_mesh,
                 const std::array<domain::Topology, 3>& topologies,
                 const size_t split_dim, const std::array<amr::Flag, 3>& flags,
                 const MakeTensor& make_tensor) {
  CAPTURE(parent_mesh);
  CAPTURE(flags);
  const ElementId<3> parent_id{0};
  using ElementData =
      tuples::TaggedTuple<domain::Tags::Element<3>, domain::Tags::Mesh<3>, Tag0,
                          Tag1<3>, Tag2<3>>;
  const ElementData parent_data{
      Element<3>{parent_id, {}, topologies}, parent_mesh,
      make_tensor(parent_mesh, std::nullopt, 1.0, Tag0{}),
      make_tensor(parent_mesh, std::nullopt, 4.0, Tag1<3>{}),
      make_tensor(parent_mesh, std::nullopt, 8.0, Tag2<3>{})};
  // The tensors have values up to about 100 and vanish at some points, where
  // the projection leaves round-off errors of a few 1e-14
  const Approx custom_approx = Approx::custom().epsilon(1.e-12).scale(1.0);
  std::unordered_map<ElementId<3>, ElementData> children_data{};
  std::vector<Mesh<3>> children_meshes{};
  for (const auto side : {Side::Lower, Side::Upper}) {
    CAPTURE(side);
    const auto child_id = parent_id.id_of_child(split_dim, side);
    const auto child_mesh =
        amr::projectors::child_mesh(parent_mesh, child_id, flags, topologies);
    CAPTURE(child_mesh);
    auto box = db::create<
        db::AddSimpleTags<domain::Tags::Mesh<3>, domain::Tags::Element<3>, Tag0,
                          Tag1<3>, Tag2<3>>>(
        child_mesh, Element<3>{child_id, {}, topologies}, typename Tag0::type{},
        typename Tag1<3>::type{}, typename Tag2<3>::type{});
    db::mutate_apply<
        amr::projectors::ProjectTensors<3, tmpl::list<Tag0, Tag1<3>, Tag2<3>>>>(
        make_not_null(&box), parent_data);
    CHECK_ITERABLE_CUSTOM_APPROX(db::get<Tag0>(box),
                                 make_tensor(child_mesh, side, 1.0, Tag0{}),
                                 custom_approx);
    CHECK_ITERABLE_CUSTOM_APPROX(db::get<Tag1<3>>(box),
                                 make_tensor(child_mesh, side, 4.0, Tag1<3>{}),
                                 custom_approx);
    CHECK_ITERABLE_CUSTOM_APPROX(db::get<Tag2<3>>(box),
                                 make_tensor(child_mesh, side, 8.0, Tag2<3>{}),
                                 custom_approx);
    children_meshes.push_back(child_mesh);
    children_data.emplace(
        child_id, ElementData{Element<3>{child_id, {}, topologies}, child_mesh,
                              db::get<Tag0>(box), db::get<Tag1<3>>(box),
                              db::get<Tag2<3>>(box)});
  }
  {
    INFO("Join the children");
    const auto joined_mesh = amr::projectors::parent_mesh(children_meshes);
    CAPTURE(joined_mesh);
    auto box = db::create<
        db::AddSimpleTags<domain::Tags::Mesh<3>, domain::Tags::Element<3>, Tag0,
                          Tag1<3>, Tag2<3>>>(
        joined_mesh, Element<3>{parent_id, {}, topologies},
        typename Tag0::type{}, typename Tag1<3>::type{},
        typename Tag2<3>::type{});
    db::mutate_apply<
        amr::projectors::ProjectTensors<3, tmpl::list<Tag0, Tag1<3>, Tag2<3>>>>(
        make_not_null(&box), children_data);
    CHECK_ITERABLE_CUSTOM_APPROX(
        db::get<Tag0>(box), make_tensor(joined_mesh, std::nullopt, 1.0, Tag0{}),
        custom_approx);
    CHECK_ITERABLE_CUSTOM_APPROX(
        db::get<Tag1<3>>(box),
        make_tensor(joined_mesh, std::nullopt, 4.0, Tag1<3>{}), custom_approx);
    CHECK_ITERABLE_CUSTOM_APPROX(
        db::get<Tag2<3>>(box),
        make_tensor(joined_mesh, std::nullopt, 8.0, Tag2<3>{}), custom_approx);
  }
}

// Split a bases::cartoon_sphere_inner element in its ZernikeB1 radial
// dimension, and join the children: the lower child keeps the ZernikeB1 mesh,
// and the upper child gets a Legendre radial dimension with 2 N - 1 points (see
// amr::projectors::child_mesh), which represents the data exactly. The
// projections between the parent and both children depend on the parity of
// each tensor component.
void test_split_cartoon_sphere_inner() {
  const auto make_tensor =
      []<typename Tag>(const Mesh<3>& mesh, const std::optional<Side>& side,
                       const double tensor_scale, Tag /*meta*/) {
        return make_tensor_with_parity<typename Tag::type>(mesh, tensor_scale,
                                                           side);
      };
  check_split(Mesh<3>{{{3, 1, 1}},
                      Spectral::bases::cartoon_sphere_inner,
                      Spectral::quadratures::cartoon_sphere_inner},
              domain::topologies::cartoon_sphere_inner, 0,
              {{amr::Flag::Split, amr::Flag::DoNothing, amr::Flag::DoNothing}},
              make_tensor);
}

// Split a bases::cartoon_cylinder_inner element in the axial dimension y,
// while the ZernikeB1 radial dimension keeps its extent or is p-refined or
// p-coarsened. The projection of the radial dimension then depends on the
// parity of each tensor component, and the projection of y on the half of the
// parent each child covers.
void test_split_cartoon_cylinder_inner() {
  const auto make_tensor =
      []<typename Tag>(const Mesh<3>& mesh, const std::optional<Side>& side,
                       const double tensor_scale, Tag /*meta*/) {
        return make_cartoon_cylinder_tensor<typename Tag::type>(mesh, side,
                                                                tensor_scale);
      };
  const auto make_mesh = [](const size_t num_radial_points) {
    return Mesh<3>{{{num_radial_points, 4, 1}},
                   Spectral::bases::cartoon_cylinder_inner<>,
                   Spectral::quadratures::cartoon_cylinder_inner<>};
  };
  for (const auto& [num_radial_points, radial_flag] :
       {std::pair{3_st, amr::Flag::DoNothing},
        std::pair{3_st, amr::Flag::IncreaseResolution},
        std::pair{4_st, amr::Flag::DecreaseResolution}}) {
    check_split(make_mesh(num_radial_points),
                domain::topologies::cartoon_cylinder_inner, 1,
                {{radial_flag, amr::Flag::Split, amr::Flag::DoNothing}},
                make_tensor);
  }
}

// Split a full-cylinder element in the axial dimension z, while the disk keeps
// its extents or is p-refined or p-coarsened. If the radial extent of the disk
// changes, z is projected (on the half of the parent each child covers) before
// each disk.
void test_split_full_cylinder() {
  const auto make_tensor =
      []<typename Tag>(const Mesh<3>& mesh, const std::optional<Side>& side,
                       const double tensor_scale, Tag /*meta*/) {
        return make_full_cylinder_tensor<typename Tag::type>(mesh, side,
                                                             tensor_scale);
      };
  const Mesh<3> parent_mesh{{{3, 9, 4}},
                            Spectral::bases::full_cylinder<>,
                            Spectral::quadratures::full_cylinder<>};
  for (const auto disk_flag :
       {amr::Flag::DoNothing, amr::Flag::IncreaseResolution,
        amr::Flag::DecreaseResolution}) {
    check_split(parent_mesh, domain::topologies::full_cylinder, 2,
                {{disk_flag, disk_flag, amr::Flag::Split}}, make_tensor);
  }
}
}  // namespace

SPECTRE_TEST_CASE("Unit.Amr.Projectors.Tensors", "[ParallelAlgorithms][Unit]") {
  static_assert(
      tt::assert_conforms_to_v<amr::projectors::ProjectTensors<
                                   1, tmpl::list<Tag0, Tag1<1>, Tag2<1>>>,
                               amr::protocols::Projector>);
  test_p_refine<1>();
  test_p_refine<2>();
  test_p_refine<3>();
  test_p_refine_zernike_b1();
  test_split_cartoon_sphere_inner();
  test_split_cartoon_cylinder_inner();
  test_split_full_cylinder();
  test_h_refine<1>();
  test_h_refine<2>();
  test_h_refine<3>();
  test_nonuniform_join<1>();
  test_nonuniform_join<2>();
  test_nonuniform_join<3>();
}
