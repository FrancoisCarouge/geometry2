// Copyright 2026 Open Source Robotics Foundation, Inc.
//
// Licensed under the Apache License, Version 2.0 (the "License");
// you may not use this file except in compliance with the License.
// You may obtain a copy of the License at
//
//     http://www.apache.org/licenses/LICENSE-2.0
//
// Unless required by applicable law or agreed to in writing, software
// distributed under the License is distributed on an "AS IS" BASIS,
// WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
// See the License for the specific language governing permissions and
// limitations under the License.

#ifndef TF2_SENSOR_MSGS__IMPL__TYPED_SENSOR_HPP_
#define TF2_SENSOR_MSGS__IMPL__TYPED_SENSOR_HPP_

// The units of the sensor messages' frame changes: a point cloud's points in metres and its
// normals without unit, an IMU's angular velocity and linear acceleration, a magnetic field, and
// their covariances, each rotated as a typed vector or matrix whose elements carry their units.

#include <Eigen/Core>

#include <array>
#include <cstddef>
#include <tuple>
#include <utility>

#include "fcarouge/sparse_linear_algebra.hpp"
#include "fcarouge/typed_linear_algebra.hpp"
#include "mp-units/framework/quantity.h"
#include "mp-units/systems/si.h"
#include "tf2/impl/typed_linear_algebra.hpp"

namespace tf2
{
namespace impl
{
namespace typed_sensor
{

template<auto Reference, typename Representation = double>
using Quantity = mp_units::quantity<Reference, Representation>;

/// A point cloud's coordinates, in metres, and its normals, without unit, as stored: floats.
using Length = Quantity<mp_units::si::metre, float>;
using Direction = Quantity<mp_units::one, float>;
/// An angular rate, its angle a ratio, as tf2's typed twists.
using AngularSpeed = Quantity<mp_units::one / mp_units::si::second>;
using Acceleration = Quantity<mp_units::si::metre / (mp_units::si::second * mp_units::si::second)>;
using MagneticFluxDensity = Quantity<mp_units::si::tesla>;

template<typename Element>
using Inverse = decltype(1 / Element{});

/// A column vector of three elements of one type.
template<typename Element>
using Vector = fcarouge::typed_column_vector<
  fcarouge::sparse_matrix<typename Element::rep, fcarouge::sparse::dense<3, 1>>, Element, Element,
  Element>;

/// The covariance of such a vector, in the square of its unit.
template<typename Element>
using Covariance = fcarouge::typed_matrix<
  fcarouge::sparse_matrix<typename Element::rep, fcarouge::sparse::dense<3, 3>>,
  std::tuple<Element, Element, Element>, std::tuple<Element, Element, Element>>;

/// A rotation of such a vector, without unit, and the inverse rotation, which takes the vector's
/// rotated covariance back: R Σ R⁻¹.
template<typename Element>
using Rotation = fcarouge::typed_matrix<
  fcarouge::sparse_matrix<typename Element::rep, fcarouge::sparse::dense<3, 3>>,
  std::tuple<Element, Element, Element>,
  std::tuple<Inverse<Element>, Inverse<Element>, Inverse<Element>>>;
template<typename Element>
using InverseRotation = fcarouge::typed_matrix<
  fcarouge::sparse_matrix<typename Element::rep, fcarouge::sparse::dense<3, 3>>,
  std::tuple<Inverse<Element>, Inverse<Element>, Inverse<Element>>,
  std::tuple<Element, Element, Element>>;

/// The typed matrix of the numerical values of an untyped 3 x 3 matrix, each element read as a
/// ratio of its unit: a rotation's.
template<typename Typed, typename Untyped>
[[nodiscard]] inline Typed rotation_of(const Untyped & matrix)
{
  Typed result;
  [&]<std::size_t... Index>(std::index_sequence<Index...>) {
    (result.template at<Index / 3, Index % 3>(
      matrix(Index / 3, Index % 3) *
      fcarouge::tla::element_at<Typed, Index / 3, Index % 3>::reference), ...);
  }(std::make_index_sequence<9>{});
  return result;
}

template<typename Element>
[[nodiscard]] inline Vector<Element> vector_of(
  const typename Element::rep x, const typename Element::rep y, const typename Element::rep z)
{
  return Vector<Element>{x * Element::reference, y * Element::reference, z * Element::reference};
}

/// The numerical value of the I-th element of a typed vector, in its unit.
template<std::size_t I, typename Element>
[[nodiscard]] inline typename Element::rep value_of(const Vector<Element> & vector)
{
  return vector.template at<I>().numerical_value_in(Element::unit);
}

/// The covariance [unit²] of a vector rotated by R, R Σ R⁻¹, from and into the messages' row-major
/// arrays.
template<typename Element, typename Untyped>
[[nodiscard]] inline std::array<double, 9> rotate_covariance(
  const std::array<double, 9> & covariance, const Untyped & rotation,
  const Untyped & inverse_rotation)
{
  using Typed = Covariance<Element>;
  Typed sigma;
  [&]<std::size_t... Index>(std::index_sequence<Index...>) {
    (sigma.template at<Index / 3, Index % 3>(
      covariance[Index] * fcarouge::tla::element_at<Typed, Index / 3, Index % 3>::reference), ...);
  }(std::make_index_sequence<9>{});
  const Typed result{rotation_of<Rotation<Element>>(rotation) * sigma *
    rotation_of<InverseRotation<Element>>(inverse_rotation)};
  std::array<double, 9> out;
  [&]<std::size_t... Index>(std::index_sequence<Index...>) {
    ((out[Index] = result.template at<Index / 3, Index % 3>().numerical_value_in(
      fcarouge::tla::element_at<Typed, Index / 3, Index % 3>::unit)), ...);
  }(std::make_index_sequence<9>{});
  return out;
}

}  // namespace typed_sensor
}  // namespace impl
}  // namespace tf2

#endif  // TF2_SENSOR_MSGS__IMPL__TYPED_SENSOR_HPP_
