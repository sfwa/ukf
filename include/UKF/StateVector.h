/*
Copyright (C) 2016 Thiemar Pty Ltd

Permission is hereby granted, free of charge, to any person obtaining a copy
of this software and associated documentation files (the "Software"), to deal
in the Software without restriction, including without limitation the rights
to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
copies of the Software, and to permit persons to whom the Software is
furnished to do so, subject to the following conditions:

The above copyright notice and this permission notice shall be included in
all copies or substantial portions of the Software.

THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
SOFTWARE.
*/

#ifndef STATEVECTOR_H
#define STATEVECTOR_H

#include <Eigen/Core>
#include <cmath>
#include <cstddef>
#include <limits>
#include <tuple>
#include <type_traits>
#include <utility>

#include "UKF/Integrator.h"
#include "UKF/Types.h"

namespace UKF {

namespace Detail {

/*
This variable template defines the dimensionality of a particular
StateVector field. For a normal Eigen column vector, the default
implementation returns the number of rows at compile time.

Template specialisations can be used to define the size of fields which
don't have a MaxRowsAtCompileTime member, or need a custom size for some
reason (eg. the Eigen Quaternion classes).
*/
template <typename T>
constexpr std::size_t StateVectorDimension = T::MaxRowsAtCompileTime;

template <>
inline constexpr std::size_t StateVectorDimension<Quaternion> = 4;

template <>
inline constexpr std::size_t StateVectorDimension<real_t> = 1;

template <>
inline constexpr std::size_t StateVectorDimension<Angle> = 1;

/*
This variable template defines the dimensionality of a particular
StateVector field as it applies to the covariance matrix. For most types,
this is just the same as the StateVectorDimension.

An example of a type which needs a special case is a quaternion – it
needs more special treatment than a simple additive update, so its
representation in the covariance matrix is different to its
representation in the state vector.
*/
template <typename T>
constexpr std::size_t CovarianceDimension = StateVectorDimension<T>;

template <>
inline constexpr std::size_t CovarianceDimension<Quaternion> = 3;

template <typename T>
constexpr T adder(T v) {
  return v;
}

template <typename T, typename... Args>
constexpr T adder(T first, Args... args) {
  return first + adder(args...);
}

/*
Get the dimension of the state vector by summing the dimension of all
fields.
*/
template <typename... Fields>
constexpr std::size_t get_composite_vector_dimension() {
  return adder(StateVectorDimension<Fields>...);
}

/*
Get the dimension of the covariance matrix by summing the dimension of
all fields.
*/
template <typename... Fields>
constexpr std::size_t get_covariance_dimension() {
  return adder(CovarianceDimension<Fields>...);
}

/*
Get the offset of a particular field in a parameter pack of Field objects
by matching the provided key parameter.
*/
template <std::size_t Offset, typename T>
constexpr std::size_t get_field_offset(int Key) {
  return Key == T::key ? Offset : std::numeric_limits<std::size_t>::max();
}

template <std::size_t Offset, typename T1, typename T2, typename... Fields>
constexpr std::size_t get_field_offset(int Key) {
  return Key == T1::key
             ? Offset
             : get_field_offset<Offset +
                                    StateVectorDimension<typename T1::type>,
                                T2, Fields...>(Key);
}

/* Do the same as above, but for the covariance matrix. */
template <std::size_t Offset, typename T>
constexpr std::size_t get_field_covariance_offset(int Key) {
  return Key == T::key ? Offset : std::numeric_limits<std::size_t>::max();
}

template <std::size_t Offset, typename T1, typename T2, typename... Fields>
constexpr std::size_t get_field_covariance_offset(int Key) {
  return Key == T1::key ? Offset
                        : get_field_covariance_offset<
                              Offset + CovarianceDimension<typename T1::type>,
                              T2, Fields...>(Key);
}

/* Get the order of the specified key within the field pack. */
template <std::size_t Offset, typename T>
constexpr std::size_t get_field_order(int Key) {
  return Key == T::key ? Offset : std::numeric_limits<std::size_t>::max();
}

template <std::size_t Offset, typename T1, typename T2, typename... Fields>
constexpr std::size_t get_field_order(int Key) {
  return Key == T1::key ? Offset
                        : get_field_order<Offset + 1, T2, Fields...>(Key);
}

/*
These helper structs allow various functions to determine field types at
compile time based only on the integer key parameter.
*/
template <bool condition, class T, class U>
struct IfHelper {
  using type = U;
};

template <class T, class U>
struct IfHelper<true, T, U> {
  using type = T;
};

template <int Key, typename... Fields>
struct FieldTypesBase {
  using type = void;
};

template <int Key, typename T, typename... Fields>
struct FieldTypesBase<Key, T, Fields...> {
  using type =
      typename IfHelper<Key == T::key, typename T::type,
                        typename FieldTypesBase<Key, Fields...>::type>::type;
};

/*
A `boost::mpl::identity`-like wrapper to avoid inference errors when
specializing function templates.
In some situations when using FieldTypesBase directly only the primary
template gets resolved, resulting in failed substitutions.
This is solved in C++17, e.g. when compiling by GCC8
*/
template <int Key, typename... Fields>
struct FieldTypes : FieldTypesBase<Key, Fields...> {};

template <typename T>
inline T convert_from_segment(const Vector<StateVectorDimension<T>>& state) {
  return static_cast<T>(state);
}

template <>
inline real_t convert_from_segment<real_t>(const Vector<1>& state) {
  return static_cast<real_t>(state(0));
}

template <>
inline Angle convert_from_segment<Angle>(const Vector<1>& state) {
  return Angle(state(0));
}

/*
Principal signed displacement on a circle, with half a turn mapped to -pi.

The reduction runs in double precision against 2 pi split into its nearest
double and the remainder, so a heading many turns out keeps its phase to
about a rounding in either precision. Rounding the period to the stored
precision instead would shift the phase by the period's rounding error once
per turn: about 0.028 rad at a million radians in single precision. Beyond
2^48 rad the turn count is no longer exact, and the standard library's sine
and cosine, which reduce their argument exactly, give the phase.
*/
inline real_t wrap_angle(real_t radians) {
  constexpr real_t pi = real_t(3.14159265358979323846);
  if (radians >= -pi && radians < pi) {
    return radians;
  }
  constexpr double pi_head = 3.141592653589793;
  constexpr double two_pi_head = 6.283185307179586;
  constexpr double two_pi_tail = 2.4492935982947064e-16;
  const double angle = static_cast<double>(radians);
  double reduced;
  if (std::abs(angle) < 3 * pi_head) {
    /* One turn, as for a difference of principal angles. Exact subtraction. */
    reduced = angle > 0 ? (angle - two_pi_head) - two_pi_tail
                        : (angle + two_pi_head) + two_pi_tail;
  } else if (std::abs(angle) < 0x1p48) {
    /* Exact, and at most half a period from zero. */
    const double head = std::remainder(angle, two_pi_head);
    const double turns = std::round((angle - head) / two_pi_head);
    /* The tail term is under 0.011 rad, so at most one more turn is needed. */
    reduced = head - turns * two_pi_tail;
    if (reduced < -pi_head) {
      reduced = (reduced + two_pi_head) + two_pi_tail;
    } else if (reduced > pi_head) {
      reduced = (reduced - two_pi_head) - two_pi_tail;
    }
  } else {
    reduced = std::atan2(std::sin(angle), std::cos(angle));
  }
  const real_t result = static_cast<real_t>(reduced);
  /* Half a turn, or a rounding past either end, is -pi. */
  return result >= pi || result < -pi ? -pi : result;
}

/*
Unwrap around the central sigma point before averaging. This local mean also
works with signed unscented-transform weights. As with a scalar angular
covariance, the distribution must fit within a single chart about its centre.
*/
template <typename Derived>
inline Vector<1> angle_sigma_mean(const Eigen::MatrixBase<Derived>& sigma,
                                  real_t outer_weight) {
  const real_t center = wrap_angle(sigma(0, 0));
  real_t sum = 0;
  for (typename Derived::Index i = 1; i < sigma.cols(); ++i) {
    sum += wrap_angle(wrap_angle(sigma(0, i)) - center);
  }
  return Vector<1>::Constant(wrap_angle(center + outer_weight * sum));
}

template <typename Derived>
inline Matrix<1, Derived::ColsAtCompileTime> angle_sigma_deltas(
    Angle mean, const Eigen::MatrixBase<Derived>& sigma) {
  Matrix<1, Derived::ColsAtCompileTime> deltas;
  const real_t center = wrap_angle(mean.radians());
  for (typename Derived::Index i = 0; i < sigma.cols(); ++i) {
    deltas(i) = wrap_angle(wrap_angle(sigma(0, i)) - center);
  }
  return deltas;
}

/*
Get the size of a particular field in a parameter pack of Field objects
by matching the provided key parameter.
*/
template <typename T>
constexpr std::size_t get_field_size(int Key) {
  return Key == T::key ? StateVectorDimension<typename T::type>
                       : std::numeric_limits<std::size_t>::max();
}

template <typename T1, typename T2, typename... Fields>
constexpr std::size_t get_field_size(int Key) {
  return Key == T1::key ? StateVectorDimension<typename T1::type>
                        : get_field_size<T2, Fields...>(Key);
}

/* Do the same as above, but for the covariance matrix. */
template <typename T>
constexpr std::size_t get_field_covariance_size(int Key) {
  return Key == T::key ? CovarianceDimension<typename T::type>
                       : std::numeric_limits<std::size_t>::max();
}

template <typename T1, typename T2, typename... Fields>
constexpr std::size_t get_field_covariance_size(int Key) {
  return Key == T1::key ? CovarianceDimension<typename T1::type>
                        : get_field_covariance_size<T2, Fields...>(Key);
}

/* Function for creating an array initialised to a specific value. */
template <typename T, std::size_t... Indices>
constexpr std::array<T, sizeof...(Indices)> create_array(
    T value, std::index_sequence<Indices...>) {
  // Cast Indices to void to remove the unused value warning.
  return {{(static_cast<void>(Indices), value)...}};
}

template <std::size_t N, typename T>
constexpr std::array<T, N> create_array(const T& value) {
  return create_array(value, std::make_index_sequence<N>());
}

}  // namespace Detail

namespace Parameters {

/*
This namespace contains the compile-time adjustable parameters used by
various routines, such as sigma point weights and MRP scaling factors.

They are implemented using variable templates, so to change them, the
user simply provides a specialisation for their own version of the state
vector class.

These are the default parameters used for the scaled unscented transform.
See "The Unscented Kalman Filter for Nonlinear Estimation" by Eric A. Wan
and Rudolph van der Merwe for details.

Note that alpha^2 here should be small for correct operation of the
filter. Most literature seems to quote about 1e-3 for alpha (1e-6 for
alpha^2), but the parameters suggested in "Gaussian Processes for State
Space Models and Change Point Detection" by Ryan Tuner (2011) provide a
more stable filter.

In single precision keep alpha^2 well above 1e-6. The outer weight is 1 / (2
alpha^2 (n + kappa)), and it multiplies the rounding of every sigma point, which
is stored to within epsilon of its value: with alpha^2 = 1e-6 and n = 9, a mean
is good to only a few tenths of a percent of the value, and the central weight
of about -7.5e5 leaves the predicted covariance about one significant digit.
*/
template <typename T>
constexpr real_t AlphaSquared = 1.0;
template <typename T>
constexpr real_t Beta = 0.0;
template <typename T>
constexpr real_t Kappa = 3.0;

/*
ScaledDimension is n + lambda = alpha^2 * (n + kappa), the squared sigma
point spread. It is formed directly rather than as n + lambda: for small
alpha, lambda is close to -n, and adding n back would cancel most of its
precision (about 2% of alpha^2 = 1e-6 in single precision). The weights
and the sigma point scaling are derived from it, so customise alpha and
kappa (or this value) rather than Lambda.
*/
template <typename T>
constexpr real_t ScaledDimension =
    AlphaSquared<T> * (T::covariance_size() + Kappa<T>);
template <typename T>
constexpr real_t Lambda = ScaledDimension<T> - T::covariance_size();

/*
Definitions for parameters used to calculated MRP vectors.
See the Markley paper for further details.

Note: By default, we use Gibbs vectors, which have a singularity at 180
degrees. This is to avoid numerical issues calculating the covariance
matrix when the quaternion covariance vector is large and the SUT scaling
parameter alpha is set very small.

The singularity being 180 degrees instead of 360 is not a problem unless
the attitude is expected to change by more than 180 degrees in a single
filter iteration; if it is, setting the MRP_A parameter to 1.0 moves the
singularity to 360 degrees.
*/
template <typename T>
constexpr real_t MRP_A = 0.0;
template <typename T>
constexpr real_t MRP_F = 2.0 * (MRP_A<T> + 1.0);

/*
Definitions for sigma point weights. The naming convention follows that used
in in the paper given above.
*/
template <typename T>
constexpr real_t Sigma_WM0 =
    real_t(1.0) - T::covariance_size() / ScaledDimension<T>;
template <typename T>
constexpr real_t Sigma_WC0 = Sigma_WM0<T> + (1.0 - AlphaSquared<T> + Beta<T>);
template <typename T>
constexpr real_t Sigma_WMI = 1.0 / (2.0 * ScaledDimension<T>);
template <typename T>
constexpr real_t Sigma_WCI = Sigma_WMI<T>;

}  // namespace Parameters

/* Functions requiring things from the "Parameters" namespace. */
namespace Detail {
/* Convert a rotation vector into a quaternion. */
template <typename T>
inline Quaternion rotation_vector_to_quaternion(const Vector<3>& r) {
  real_t x_2 = r.squaredNorm();
  real_t d_q_w =
      (-UKF::Parameters::MRP_A<T> * x_2 +
       UKF::Parameters::MRP_F<T> *
           std::sqrt(x_2 *
                     (real_t(1.0) -
                      UKF::Parameters::MRP_A<T> *
                          UKF::Parameters::MRP_A<T>)+UKF::Parameters::MRP_F<T> *
                     UKF::Parameters::MRP_F<T>)) /
      (UKF::Parameters::MRP_F<T> * UKF::Parameters::MRP_F<T> + x_2);
  Vector<3> d_q_xyz = r * (d_q_w + UKF::Parameters::MRP_A<T>)*(
                              real_t(1.0) / UKF::Parameters::MRP_F<T>);
  Quaternion d_q;
  d_q.vec() = d_q_xyz;
  d_q.w() = d_q_w;

  return d_q;
}

/*
Convert an error quaternion into a rotation vector, using equation 45
from the Kraft paper. The shorter of the two rotations is taken,
whichever sign the quaternion has; Gibbs vectors (MRP_A = 0) do not
depend on the sign. Scaling by the quaternion norm keeps the mapping
invariant to non-unit quaternions for any MRP_A and propagates NaN.
*/
template <typename T>
inline Vector<3> quaternion_to_rotation_vector(Quaternion d_q) {
  /*
  Choose one of the two signs. At exactly half a turn the scalar
  part is zero (either +0 or -0), so the first nonzero vector
  component decides instead.
  */
  const bool negate = d_q.w() < real_t(0) ||
                      (d_q.w() == real_t(0) &&
                       (d_q.x() < real_t(0) ||
                        (d_q.x() == real_t(0) &&
                         (d_q.y() < real_t(0) ||
                          (d_q.y() == real_t(0) && d_q.z() < real_t(0))))));
  if (negate) {
    d_q.coeffs() = -d_q.coeffs();
  }
  const real_t eps = std::numeric_limits<real_t>::epsilon();
  if constexpr (UKF::Parameters::MRP_A<T> != real_t(0)) {
    const real_t norm = d_q.norm();
    const real_t denominator = UKF::Parameters::MRP_A<T> * norm + d_q.w();
    const real_t minimum = eps * (norm > real_t(0) ? norm : real_t(1));
    return UKF::Parameters::MRP_F<T> * d_q.vec() /
           (!(std::abs(denominator) <= minimum) ? denominator : minimum);
  } else {
    const real_t norm_sq = d_q.squaredNorm();
    if (!(d_q.w() * d_q.w() <= eps * eps * norm_sq)) {
      return UKF::Parameters::MRP_F<T> * d_q.vec() / d_q.w();
    }
    const real_t norm = std::sqrt(norm_sq);
    const real_t minimum = eps * (norm > real_t(0) ? norm : real_t(1));
    return UKF::Parameters::MRP_F<T> * d_q.vec() / minimum;
  }
}

/*
Compute the mean of quaternion sigma points in the tangent chart around the
central sigma point. Unlike an ambient Euclidean barycentric average, which
can cancel or invert when the central unscented-transform weight is negative,
a tangent-space mean preserves symmetric sigma distributions for any weight
and any spread within one chart.
*/
template <typename T, typename Derived>
inline Vector<4> quaternion_sigma_mean(const Eigen::MatrixBase<Derived>& sigma,
                                       real_t outer_weight) {
  const Vector<4> center_vec = sigma.col(0);
  const real_t center_norm = center_vec.norm();
  if (!(center_norm > real_t(0)) || !std::isfinite(center_norm)) {
    return Vector<4>::Constant(std::numeric_limits<real_t>::quiet_NaN());
  }
  const Quaternion center(center_vec / center_norm);
  const Quaternion center_conjugate = center.conjugate();
  Vector<3> sum = Vector<3>::Zero();
  for (typename Derived::Index i = 1; i < sigma.cols(); ++i) {
    const Vector<4> point_vec = sigma.col(i);
    const real_t point_sq = point_vec.squaredNorm();
    if (!(point_sq > real_t(0)) || !std::isfinite(point_sq)) {
      const real_t max_abs = point_vec.cwiseAbs().maxCoeff();
      if (!(max_abs > real_t(0)) || !std::isfinite(max_abs)) {
        return Vector<4>::Constant(std::numeric_limits<real_t>::quiet_NaN());
      }
      sum += quaternion_to_rotation_vector<T>(Quaternion(point_vec / max_abs) *
                                              center_conjugate);
      continue;
    }
    /* quaternion_to_rotation_vector is invariant to positive scaling, so
       normalising every outer sigma point is unnecessary on the hot path. */
    sum += quaternion_to_rotation_vector<T>(Quaternion(point_vec) *
                                            center_conjugate);
  }
  const Quaternion mean =
      (rotation_vector_to_quaternion<T>(outer_weight * sum) * center)
          .normalized();
  return Vector<4>(mean.x(), mean.y(), mean.z(), mean.w());
}

/*
The type that holds a field's noise and innovation: its value type,
except that a quaternion's uncertainty is a three-dimensional
rotation and a circular angle's tangent coordinate is a scalar.
*/
template <typename T>
struct CovarianceFieldTypeHelper {
  using type = T;
};

template <>
struct CovarianceFieldTypeHelper<Quaternion> {
  using type = Vector<3>;
};

template <>
struct CovarianceFieldTypeHelper<Angle> {
  using type = real_t;
};

template <typename T>
using CovarianceFieldType = typename CovarianceFieldTypeHelper<T>::type;
}  // namespace Detail

/*
A StateVector object takes a variable number of Fields as template parameters.
Each field has a type (from which the size of the field is inferred) and a
key (used to access the field).
*/
template <int Key, typename T>
class Field {
 public:
  using type = T;
  static const int key = Key;
};

/* Alias for the Eigen type from which StateVector inherits. */
template <typename... Fields>
using StateVectorBaseType =
    Vector<Detail::get_composite_vector_dimension<Fields...>()>;

/*
Templated state vector class. A particular UKF implementation should
specialise this class with a list of fields that make up the state vector.

By default, fields can be Eigen vectors (including Quaternions) or scalar
floating point types (real_t). Support for other types can be added by
specialising the StateVectorDimension variable for the desired class.
*/
template <typename... Fields>
class StateVector : public StateVectorBaseType<typename Fields::type...> {
 public:
  /* Inherit Eigen::Matrix constructors and assignment operators. */
  using Base = StateVectorBaseType<typename Fields::type...>;
  using Base::Base;
  using Base::operator=;

  /* Get size of state vector. */
  static constexpr std::size_t size() {
    return Detail::get_composite_vector_dimension<typename Fields::type...>();
  }

  /* Get size of state vector delta. */
  static constexpr std::size_t covariance_size() {
    return Detail::get_covariance_dimension<typename Fields::type...>();
  }

  static constexpr std::size_t num_sigma() { return 2 * covariance_size() + 1; }

  /* Aliases for types needed during filter iteration. */
  using CovarianceMatrix = Matrix<covariance_size(), covariance_size()>;
  using SigmaPointDistribution = Matrix<size(), num_sigma()>;
  using SigmaPointDeltas = Matrix<covariance_size(), num_sigma()>;
  using StateVectorDelta = Vector<covariance_size()>;

  /* Functions for accessing individual fields. */
  template <int Key>
  typename Detail::FieldTypes<Key, Fields...>::type get_field() const {
    static_assert(Detail::get_field_offset<0, Fields...>(Key) !=
                      std::numeric_limits<std::size_t>::max(),
                  "Specified key not present in state vector");
    return Detail::convert_from_segment<
        typename Detail::FieldTypes<Key, Fields...>::type>(
        Base::template segment<Detail::get_field_size<Fields...>(Key)>(
            Detail::get_field_offset<0, Fields...>(Key)));
  }

  template <int Key, typename T>
  void set_field(T in) {
    static_assert(Detail::get_field_offset<0, Fields...>(Key) !=
                      std::numeric_limits<std::size_t>::max(),
                  "Specified key not present in state vector");
    Base::template segment<Detail::get_field_size<Fields...>(Key)>(
        Detail::get_field_offset<0, Fields...>(Key))
        << in;
  }

  template <int Key>
  void set_field(Angle in) {
    set_field<Key>(in.radians());
  }

  template <int Key>
  void set_field(Quaternion in) {
    static_assert(Detail::get_field_offset<0, Fields...>(Key) !=
                      std::numeric_limits<std::size_t>::max(),
                  "Specified key not present in state vector");
    Base::template segment<Detail::get_field_size<Fields...>(Key)>(
        Detail::get_field_offset<0, Fields...>(Key))
        << in.vec(),
        in.w();
  }

  /* Calculate the mean from a sigma point distribution. */
  static StateVector calculate_sigma_point_mean(
      const SigmaPointDistribution& X) {
    StateVector mean;
    calculate_field_mean<Fields...>(X, mean);

    return mean;
  }

  /*
  Calculate the set of sigma point delta vectors; these are used for
  calculating the a priori covariance and the Kalman gain.
  */
  SigmaPointDeltas calculate_sigma_point_deltas(
      const SigmaPointDistribution& X) const {
    SigmaPointDeltas w_prime;

    /* Calculate the delta vectors. */
    calculate_field_deltas<Fields...>(X, w_prime);

    return w_prime;
  }

  /*
  Calculate the covariance as described in section 3.5.1 of the Kraft
  paper. Note that we operate on the transformed sigma points; there
  appears to be a typographical error in equation 63, but the explanatory
  text makes it clear that this is what is intended.
  The deltas are taken about the mean used to compute them.
  */
  static CovarianceMatrix calculate_sigma_point_covariance(
      const SigmaPointDeltas& w_prime) {
    CovarianceMatrix cov;

    /*
    Calculate the covariance using equation 64 from the Kraft paper, as
    one weighted product over the outer sigma points plus the central
    point's rank-one term.
    */
    cov.noalias() = (Parameters::Sigma_WCI<StateVector> *
                     w_prime.template rightCols<num_sigma() - 1>()) *
                    w_prime.template rightCols<num_sigma() - 1>().transpose();
    cov.noalias() += (Parameters::Sigma_WC0<StateVector> * w_prime.col(0)) *
                     w_prime.col(0).transpose();

    return cov;
  }

  /*
  Create a sigma point distribution using the provided covariance matrix.
  */
  SigmaPointDistribution calculate_sigma_point_distribution(
      const CovarianceMatrix& S) const {
    /* Calculate the sigma point distribution from all the fields. */
    SigmaPointDistribution X;
    calculate_field_sigmas<Fields...>(S, X);

    return X;
  }

  /*
  This function calculates the derivative of the state vector. The
  derivative can be a function of the current state and any number of user-
  supplied non-state inputs.
  It must be implemented if the core does not use "NotUsedIntegrator"
  */
  template <typename... U>
  StateVector derivative(const U&... input) const;

  /*
  Apply the process model to the state vector to calculate the predicted
  state based on the supplied time delta. This is achieved by using a
  numerical integrator and the derivative function.
  */
  template <typename IntegratorType, typename... U>
  StateVector process_model(real_t delta, const U&... input) const {
    return IntegratorType::integrate(delta, *this, input...);
  }

  /*
  Apply the direct process model (without derivative).
  It must be implemented if the core use "NotUsedIntegrator"
  */
  template <typename... U>
  StateVector process_model(real_t delta, const U&... input) const;

  /* Tangent coordinates of this state with respect to reference. */
  StateVectorDelta delta_from(const StateVector& reference) const {
    StateVectorDelta delta;
    (difference_field<Fields>(reference, delta), ...);
    return delta;
  }

  /* Update the state vector using a delta vector. */
  void apply_delta(const StateVectorDelta& delta) {
    apply_field_deltas<Fields...>(delta);
  }

 private:
  /*
  Private functions for creating a sigma point distribution. The field's
  rows of the covariance root are an Eigen expression, read in place, and
  the field type selects the perturbation, so that no overload has to be
  deduced from a block converted to a matrix.

  Quaternion fields construct error quaternions using the MRP method,
  equation 34 from the Markley paper.
  */
  template <typename T, typename Derived>
  static Matrix<Detail::StateVectorDimension<T>, num_sigma()> perturb_state(
      const T& state, const Eigen::MatrixBase<Derived>& cov) {
    Matrix<Detail::StateVectorDimension<T>, num_sigma()> temp;
    if constexpr (std::is_same<T, Quaternion>::value) {
      temp.col(0) << state.vec(), state.w();

      Array<1, covariance_size()> x_2 = cov.colwise().squaredNorm();
      Array<1, covariance_size()> err_w =
          (-Parameters::MRP_A<StateVector> * x_2 +
           Parameters::MRP_F<StateVector> *
               (x_2 *
                (real_t(1.0) -
                 Parameters::MRP_A<StateVector> *
                     Parameters::MRP_A<
                         StateVector>)+Parameters::MRP_F<StateVector> *
                Parameters::MRP_F<StateVector>)
                   .sqrt()) /
          (Parameters::MRP_F<StateVector> * Parameters::MRP_F<StateVector> +
           x_2);
      Array<3, covariance_size()> err_xyz =
          cov.array().rowwise() *
          (err_w + Parameters::MRP_A<StateVector>)*(
              real_t(1.0) / Parameters::MRP_F<StateVector>);

      Quaternion temp_q;
      for (std::size_t i = 0; i < covariance_size(); i++) {
        temp_q =
            Quaternion(err_w(i), err_xyz(0, i), err_xyz(1, i), err_xyz(2, i)) *
            state;
        temp.col(i + 1) << temp_q.vec(), temp_q.w();
      }

      for (std::size_t i = 0; i < covariance_size(); i++) {
        temp_q =
            Quaternion(err_w(i), err_xyz(0, i), err_xyz(1, i), err_xyz(2, i))
                .conjugate() *
            state;
        temp.col(i + covariance_size() + 1) << temp_q.vec(), temp_q.w();
      }
    } else if constexpr (std::is_same_v<T, Angle>) {
      const real_t center = Detail::wrap_angle(state.radians());
      temp(0, 0) = center;
      for (std::size_t i = 0; i < covariance_size(); ++i) {
        temp(0, i + 1) = Detail::wrap_angle(center + cov(0, i));
        temp(0, i + covariance_size() + 1) =
            Detail::wrap_angle(center - cov(0, i));
      }
    } else if constexpr (std::is_arithmetic<T>::value) {
      temp(0) = state;
      temp.template segment<covariance_size()>(1) = cov.array() + state;
      temp.template segment<covariance_size()>(covariance_size() + 1) =
          -(cov.array() - state);
    } else {
      temp.col(0) = state;
      temp.template block<Detail::StateVectorDimension<T>, covariance_size()>(
          0, 1) = cov.colwise() + state;
      temp.template block<Detail::StateVectorDimension<T>, covariance_size()>(
          0, covariance_size() + 1) = -(cov.colwise() - state);
    }

    return temp;
  }

  template <typename T>
  void calculate_field_sigmas(const CovarianceMatrix& S,
                              SigmaPointDistribution& X) const {
    X.template block<Detail::StateVectorDimension<typename T::type>,
                     num_sigma()>(
        Detail::get_field_offset<0, Fields...>(T::key), 0) =
        perturb_state(
            get_field<T::key>(),
            S.template block<Detail::CovarianceDimension<typename T::type>,
                             covariance_size()>(
                Detail::get_field_covariance_offset<0, Fields...>(T::key), 0));
  }

  template <typename T1, typename T2, typename... Tail>
  void calculate_field_sigmas(const CovarianceMatrix& S,
                              SigmaPointDistribution& X) const {
    calculate_field_sigmas<T1>(S, X);
    calculate_field_sigmas<T2, Tail...>(S, X);
  }

  /*
  Private functions for calculating the mean of each field in a sigma point
  distribution. The field type is an explicit template argument and the
  rows of the sigma points are an Eigen expression, so no overload has to
  be chosen from a converted block or a dummy field value; every field
  mean is a vector of the field's stored dimension.

  Calculate the mean as described in section 3.4 of the Kraft paper, using
  the weights from the scaled unscented transform.
  For calculating a priori attitude estimate, we use the algorithm for
  computing the quaternion mean found in "Unscented Filtering in a Unit
  Quaternion Space for Spacecraft Attitude Estimation" by Yee-Jin Cheon.
  The following algorithm implements equation (41d) from that paper.

  Because the weights sum to one, the mean is accumulated as offsets from
  the central sigma point: X0 + WMI * sum(Xi - X0). For small alpha, WM0
  and WMI are large and of opposite sign, so the equivalent W0*X0 +
  WMI*sum(Xi) cancels catastrophically (in single precision with alpha^2 =
  1e-6, a component of 100 can be off by more than 10).

  For a quaternion, the mean is computed in the tangent chart around the
  central sigma point using the same signed offset weights as Euclidean
  fields and angles. q and -q are the same rotation, and a process model
  may return either (one which keeps w >= 0 flips a sigma point that
  crosses 180 degrees); quaternion_to_rotation_vector selects the shorter
  rotation so the mean depends only on the rotations.
  */
  template <typename T, typename Derived>
  static Vector<Detail::StateVectorDimension<T>> sigma_point_mean(
      const Eigen::MatrixBase<Derived>& sigma) {
    if constexpr (std::is_same<T, Quaternion>::value) {
      return Detail::quaternion_sigma_mean<StateVector>(
          sigma, Parameters::Sigma_WMI<StateVector>);
    } else if constexpr (std::is_same_v<T, Angle>) {
      return Detail::angle_sigma_mean(sigma,
                                      Parameters::Sigma_WMI<StateVector>);
    } else {
      return sigma.col(0) +
             Parameters::Sigma_WMI<StateVector> *
                 (sigma.template rightCols<num_sigma() - 1>().colwise() -
                  sigma.col(0))
                     .rowwise()
                     .sum();
    }
  }

  template <typename T>
  static void calculate_field_mean(const SigmaPointDistribution& X,
                                   StateVector& mean) {
    mean.template segment<Detail::StateVectorDimension<typename T::type>>(
        Detail::get_field_offset<0, Fields...>(T::key)) =
        sigma_point_mean<typename T::type>(
            X.template block<Detail::StateVectorDimension<typename T::type>,
                             num_sigma()>(
                Detail::get_field_offset<0, Fields...>(T::key), 0));
  }

  template <typename T1, typename T2, typename... Tail>
  static void calculate_field_mean(const SigmaPointDistribution& X,
                                   StateVector& mean) {
    calculate_field_mean<T1>(X, mean);
    calculate_field_mean<T2, Tail...>(X, mean);
  }

  /*
  Private functions for calculating the delta vectors between each sigma
  point and the mean. They take the field's rows of the sigma points as
  an Eigen expression, so that the block is read in place rather than
  copied into a temporary matrix.
  */
  template <typename T, typename Derived>
  static Matrix<Detail::CovarianceDimension<T>, Derived::ColsAtCompileTime>
  sigma_point_deltas(const T& mean, const Eigen::MatrixBase<Derived>& X) {
    if constexpr (std::is_same<T, Quaternion>::value) {
      Matrix<3, Derived::ColsAtCompileTime> temp;

      /*
      The attitude part of this set of vectors is calculated using
      equation 45 from the Kraft paper.
      */
      for (typename Derived::Index i = 0; i < X.cols(); ++i) {
        temp.col(i) = Detail::quaternion_to_rotation_vector<StateVector>(
            Quaternion(X.col(i)) * mean.conjugate());
      }

      return temp;
    } else if constexpr (std::is_same_v<T, Angle>) {
      return Detail::angle_sigma_deltas(mean, X);
    } else if constexpr (std::is_arithmetic<T>::value) {
      return X.array() - mean;
    } else {
      return X.colwise() - mean;
    }
  }

  template <typename Field>
  void difference_field(const StateVector& reference,
                        StateVectorDelta& delta) const {
    using T = typename Field::type;
    delta.template segment<Detail::CovarianceDimension<T>>(
        Detail::get_field_covariance_offset<0, Fields...>(Field::key)) =
        sigma_point_deltas<T>(
            reference.template get_field<Field::key>(),
            Base::template segment<Detail::StateVectorDimension<T>>(
                Detail::get_field_offset<0, Fields...>(Field::key)));
  }

  template <typename T>
  void calculate_field_deltas(const SigmaPointDistribution& X,
                              SigmaPointDeltas& w_prime) const {
    w_prime.template block<Detail::CovarianceDimension<typename T::type>,
                           num_sigma()>(
        Detail::get_field_covariance_offset<0, Fields...>(T::key), 0) =
        sigma_point_deltas(
            get_field<T::key>(),
            X.template block<Detail::StateVectorDimension<typename T::type>,
                             num_sigma()>(
                Detail::get_field_offset<0, Fields...>(T::key), 0));
  }

  template <typename T1, typename T2, typename... Tail>
  void calculate_field_deltas(const SigmaPointDistribution& X,
                              SigmaPointDeltas& w_prime) const {
    calculate_field_deltas<T1>(X, w_prime);
    calculate_field_deltas<T2, Tail...>(X, w_prime);
  }

  /*
  Private functions to apply a delta vector to the state vector field by
  field. The field's rows of the delta are an Eigen expression, and the
  field type selects the update.

  A quaternion is updated from the MRP vector, equation 45 from the
  Markley paper. The product is renormalised: the error quaternion is unit
  length only up to roundoff, and a core which does not take a mean
  between updates (the parameter estimation core) would otherwise let the
  norm drift (by 0.2 to 0.3 % over 1e5 noisy single precision updates).
  */
  template <typename T, typename Derived>
  static T update_field(const T& state,
                        const Eigen::MatrixBase<Derived>& delta) {
    if constexpr (std::is_same<T, Quaternion>::value) {
      return (Detail::rotation_vector_to_quaternion<StateVector>(
                  Vector<3>(delta)) *
              state)
          .normalized();
    } else if constexpr (std::is_same_v<T, Angle>) {
      /* Wrap the stored angle first, as the sigma points do: a small
         correction added to a large unwrapped angle would round away. */
      return Angle(
          Detail::wrap_angle(Detail::wrap_angle(state.radians()) + delta(0)));
    } else if constexpr (std::is_arithmetic<T>::value) {
      return state + delta(0);
    } else {
      return state + delta;
    }
  }

  template <typename T>
  void apply_field_deltas(const StateVectorDelta& delta) {
    set_field<T::key>(update_field(
        get_field<T::key>(),
        delta.template segment<Detail::get_field_covariance_size<Fields...>(
            T::key)>(
            Detail::get_field_covariance_offset<0, Fields...>(T::key))));
  }

  template <typename T1, typename T2, typename... Tail>
  void apply_field_deltas(const StateVectorDelta& delta) {
    apply_field_deltas<T1>(delta);
    apply_field_deltas<T2, Tail...>(delta);
  }
};

namespace Detail {

/*
After applying a left perturbation q(d), an error originally expressed as
r is represented by the rotation vector of q(r) q(d)*. Its derivative at
r = d maps the old local covariance into the new coordinates. For q(d)
with vector v and scalar w, differentiating r = f v / (a + w) gives

  J = (a+w)/(1+a) (w I + [v]x + a/(1+a w) v v^T).

The scale f is already included in q(d). The two factors containing w
cancel in the outer-product term when a = 1.
*/
template <typename State>
Matrix<3, 3> quaternion_reset_jacobian(const Vector<3>& delta) {
  constexpr real_t a = Parameters::MRP_A<State>;
  const Quaternion q = rotation_vector_to_quaternion<State>(delta);
  const auto& v = q.vec();
  Matrix<3, 3> jacobian;
  jacobian << q.w(), -v.z(), v.y(), v.z(), q.w(), -v.x(), -v.y(), v.x(), q.w();
  const real_t scale = (a + q.w()) / (real_t(1) + a);
  jacobian *= scale;
  if constexpr (a != real_t(0)) {
    const real_t outer =
        a == real_t(1) ? real_t(0.5) : scale * a / (real_t(1) + a * q.w());
    jacobian.noalias() += (outer * v) * v.transpose();
  }
  return jacobian;
}

/* A custom state type retains its own covariance-coordinate convention. */
template <typename State>
struct AttitudeReset {
  static constexpr bool has_quaternion = false;
};

template <typename... Fields>
struct AttitudeReset<StateVector<Fields...>> {
  using State = StateVector<Fields...>;
  static constexpr bool has_quaternion =
      (std::is_same_v<typename Fields::type, Quaternion> || ...);

  template <typename Visitor>
  static void for_each(const typename State::StateVectorDelta& delta,
                       const Visitor& visit) {
    (visit_field<Fields>(delta, visit), ...);
  }

 private:
  template <typename FieldType, typename Visitor>
  static void visit_field(const typename State::StateVectorDelta& delta,
                          const Visitor& visit) {
    if constexpr (std::is_same_v<typename FieldType::type, Quaternion>) {
      constexpr auto offset =
          get_field_covariance_offset<0, Fields...>(FieldType::key);
      const Vector<3> rotation = delta.template segment<3>(offset);
      if ((rotation.array() != real_t(0)).any()) {
        visit(offset, quaternion_reset_jacobian<State>(rotation));
      }
    }
  }
};

/*
Compute the per-row diagonal of a reference covariance after transporting
its attitude blocks by delta, for cancellation-aware covariance checks.
*/
template <typename State>
typename State::StateVectorDelta transported_reference_diagonal(
    const typename State::CovarianceMatrix& reference,
    [[maybe_unused]] const typename State::StateVectorDelta& delta) {
  typename State::StateVectorDelta diag = reference.diagonal();
  if constexpr (AttitudeReset<State>::has_quaternion) {
    AttitudeReset<State>::for_each(
        delta, [&](std::size_t offset, const Matrix<3, 3>& reset) {
          const auto idx =
              static_cast<typename State::CovarianceMatrix::Index>(offset);
          const Matrix<3, 3> block = reference.template block<3, 3>(idx, idx);
          diag.template segment<3>(idx) =
              (reset * block * reset.transpose()).diagonal();
        });
  }
  return diag;
}

/*
Build tangent-space sigma-point deltas directly from the scaled covariance
root used by StateVector::calculate_sigma_point_distribution. Euclidean fields
avoid (x + s) - x cancellation on large state values, while periodic fields
preserve the wrapped tangent deltas of the generated sigma points (Angle
offsets exceeding pi and Quaternion MRP offsets exceeding a half-turn when
MRP_A > 0).
*/
template <typename State>
struct RootSigmaDeltas {
  static constexpr bool direct = false;
};

template <typename... Fields>
struct RootSigmaDeltas<StateVector<Fields...>> {
  using State = StateVector<Fields...>;
  static constexpr bool direct = true;

  static typename State::SigmaPointDeltas from_root(
      const typename State::CovarianceMatrix& scaled_root) {
    constexpr std::size_t n = State::covariance_size();
    typename State::SigmaPointDeltas deltas;
    deltas.col(0).setZero();
    deltas.template middleCols<n>(1) = scaled_root;
    deltas.template rightCols<n>() = -scaled_root;
    (wrap_field<Fields>(deltas), ...);
    return deltas;
  }

 private:
  using Deltas = typename State::SigmaPointDeltas;

  template <typename FieldType>
  static void wrap_field([[maybe_unused]] Deltas& deltas) {
    using T = typename FieldType::type;
    if constexpr (std::is_same_v<T, Angle>) {
      using Index = typename State::SigmaPointDeltas::Index;
      constexpr Index offset = static_cast<Index>(
          get_field_covariance_offset<0, Fields...>(FieldType::key));
      for (Index c = 1; c < deltas.cols(); ++c) {
        deltas(offset, c) = wrap_angle(deltas(offset, c));
      }
    } else if constexpr (std::is_same_v<T, Quaternion> &&
                         Parameters::MRP_A<State> > real_t(0)) {
      using Index = typename State::SigmaPointDeltas::Index;
      constexpr Index offset = static_cast<Index>(
          get_field_covariance_offset<0, Fields...>(FieldType::key));
      constexpr real_t half_turn =
          Parameters::MRP_F<State> / Parameters::MRP_A<State>;
      constexpr real_t half_turn_sq = half_turn * half_turn;
      constexpr Index n = static_cast<Index>(State::covariance_size());
      for (Index c = 0; c < n; ++c) {
        const Vector<3> r = deltas.template block<3, 1>(offset, c + 1);
        const real_t x_2 = r.squaredNorm();
        if (!(x_2 < half_turn_sq)) {
          const Quaternion d_q = rotation_vector_to_quaternion<State>(r);
          deltas.template block<3, 1>(offset, c + 1) =
              quaternion_to_rotation_vector<State>(d_q);
          deltas.template block<3, 1>(offset, c + n + 1) =
              quaternion_to_rotation_vector<State>(d_q.conjugate());
        }
      }
    }
  }
};

}  // namespace Detail

}  // namespace UKF

#endif
