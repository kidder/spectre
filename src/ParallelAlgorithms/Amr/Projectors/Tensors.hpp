// Distributed under the MIT License.
// See LICENSE.txt for details.

#pragma once

#include <array>
#include <cstddef>
#include <type_traits>
#include <unordered_map>
#include <utility>

#include "DataStructures/DataVector.hpp"
#include "DataStructures/TaggedTuple.hpp"
#include "DataStructures/Variables.hpp"
#include "Domain/Structure/ChildSize.hpp"
#include "Domain/Structure/Element.hpp"
#include "Domain/Structure/ElementId.hpp"
#include "Domain/Tags.hpp"
#include "NumericalAlgorithms/Spectral/Mesh.hpp"
#include "NumericalAlgorithms/Spectral/Parity.hpp"
#include "NumericalAlgorithms/Spectral/ParityFromSymmetry.hpp"
#include "NumericalAlgorithms/Spectral/Projection.hpp"
#include "NumericalAlgorithms/Spectral/SegmentSize.hpp"
#include "ParallelAlgorithms/Amr/Protocols/Projector.hpp"
#include "Utilities/Gsl.hpp"
#include "Utilities/MakeArray.hpp"
#include "Utilities/TMPL.hpp"

namespace amr::projectors {
namespace Tensors_detail {
// The parity (in x) of each component of a tensor of type `TensorType`, which
// Spectral::project needs for meshes with a ZernikeB1 first dimension (volume
// meshes with one are 3D, see Spectral::bases::cartoon_sphere_inner) and
// ignores otherwise
template <size_t Dim, typename TensorType>
std::array<Spectral::Parity, TensorType::size()> component_parities() {
  if constexpr (Dim == 3) {
    return Spectral::make_component_parity_array<TensorType>();
  } else {
    return make_array<TensorType::size()>(Spectral::Parity::Uninitialized);
  }
}
}  // namespace Tensors_detail

/// \brief Update the Tensors corresponding to TensorTags after an AMR
/// change
///
/// There is a specialization for
/// `ProjectTensors<tmpl::list<TensorTags...>>` that can be used if a
/// `tmpl::list` is available.
///
/// \details For each item corresponding to each tag in TensorTags, project
/// the data for each tensor from the old mesh to the new mesh. The parity
/// of each component, which the projection of a ZernikeB1 dimension needs,
/// is determined from its tensor indices (see
/// Spectral::make_component_parity_array()).
///
/// \see ProjectVariables
template <size_t Dim, typename... TensorTags>
struct ProjectTensors : tt::ConformsTo<amr::protocols::Projector> {
  using return_tags = tmpl::list<TensorTags...>;
  using argument_tags =
      tmpl::list<domain::Tags::Element<Dim>, domain::Tags::Mesh<Dim>>;

  static void apply(
      const gsl::not_null<typename TensorTags::type*>... tensors,
      const Element<Dim>& /*element*/, const Mesh<Dim>& new_mesh,
      const std::pair<Mesh<Dim>, Element<Dim>>& old_mesh_and_element) {
    const auto& old_mesh = old_mesh_and_element.first;
    if (old_mesh == new_mesh) {
      return;  // mesh was not refined, so no projection needed
    }
    const auto project_tensor = [&old_mesh, &new_mesh](auto& tensor) {
      const auto parities =
          Tensors_detail::component_parities<Dim,
                                             std::decay_t<decltype(tensor)>>();
      for (size_t i = 0; i < tensor.size(); ++i) {
        tensor[i] =
            Spectral::project(tensor[i], old_mesh, new_mesh,
                              make_array<Dim>(Spectral::SegmentSize::Full),
                              make_array<Dim>(Spectral::SegmentSize::Full),
                              false, gsl::at(parities, i));
      }
    };
    EXPAND_PACK_LEFT_TO_RIGHT(project_tensor(*tensors));
  }

  template <typename... Tags>
  static void apply(const gsl::not_null<typename TensorTags::type*>... tensors,
                    const Element<Dim>& element, const Mesh<Dim>& new_mesh,
                    const tuples::TaggedTuple<Tags...>& parent_items) {
    const auto& element_id = element.id();
    const auto& parent_id = get<domain::Tags::Element<Dim>>(parent_items).id();
    const auto& parent_mesh = get<domain::Tags::Mesh<Dim>>(parent_items);
    const auto child_sizes =
        domain::child_size(element_id.segment_ids(), parent_id.segment_ids());
    const auto project_tensor = [&](auto& new_tensor, const auto& old_tensor) {
      const auto parities = Tensors_detail::component_parities<
          Dim, std::decay_t<decltype(new_tensor)>>();
      for (size_t i = 0; i < new_tensor.size(); ++i) {
        Spectral::project(make_not_null(&new_tensor[i]), old_tensor[i],
                          parent_mesh, new_mesh,
                          make_array<Dim>(Spectral::SegmentSize::Full),
                          child_sizes, false, gsl::at(parities, i));
      }
      return 0;
    };
    expand_pack(project_tensor(*tensors, get<TensorTags>(parent_items))...);
  }

  template <typename... Tags>
  static void apply(
      const gsl::not_null<typename TensorTags::type*>... tensors,
      const Element<Dim>& element, const Mesh<Dim>& new_mesh,
      const std::unordered_map<ElementId<Dim>, tuples::TaggedTuple<Tags...>>&
          children_items) {
    const auto& element_id = element.id();
    bool first_child = true;
    for (const auto& [child_id, child_items] : children_items) {
      const auto& child_mesh = get<domain::Tags::Mesh<Dim>>(child_items);
      const auto child_sizes =
          domain::child_size(child_id.segment_ids(), element_id.segment_ids());
      if (first_child) {
        const auto project_tensor = [&](auto& new_tensor,
                                        const auto& old_tensor) {
          const auto parities = Tensors_detail::component_parities<
              Dim, std::decay_t<decltype(new_tensor)>>();
          for (size_t i = 0; i < new_tensor.size(); ++i) {
            Spectral::project(make_not_null(&new_tensor[i]), old_tensor[i],
                              child_mesh, new_mesh, child_sizes,
                              make_array<Dim>(Spectral::SegmentSize::Full),
                              false, gsl::at(parities, i));
          }
          return 0;
        };
        expand_pack(project_tensor(*tensors, get<TensorTags>(child_items))...);
        first_child = false;
      } else {
        const auto project_tensor = [&](auto& new_tensor,
                                        const auto& old_tensor) {
          const auto parities = Tensors_detail::component_parities<
              Dim, std::decay_t<decltype(new_tensor)>>();
          for (size_t i = 0; i < new_tensor.size(); ++i) {
            new_tensor[i] += Spectral::project(
                old_tensor[i], child_mesh, new_mesh, child_sizes,
                make_array<Dim>(Spectral::SegmentSize::Full), false,
                gsl::at(parities, i));
          }
          return 0;
        };
        expand_pack(project_tensor(*tensors, get<TensorTags>(child_items))...);
      }
    }
  }
};

/// \cond
template <size_t Dim, typename... TensorTags>
struct ProjectTensors<Dim, tmpl::list<TensorTags...>>
    : public ProjectTensors<Dim, TensorTags...> {};
/// \endcond
}  // namespace amr::projectors
