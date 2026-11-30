#include <gtest/gtest.h>

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <limits>
#include <random>

#include "UKF/Core.h"
#include "UKF/Integrator.h"
#include "UKF/MeasurementVector.h"
#include "UKF/StateVector.h"
#include "UKF/Types.h"
#include "comparisons.h"

/*
Set up state vector class. The order of these is changed to prevent
linker collisions with the ones in TestCore.cpp.
*/
enum MyStateFields { Attitude, AngularVelocity, Position, Velocity };

using MyStateVector =
    UKF::StateVector<UKF::Field<Position, UKF::Vector<3>>,
                     UKF::Field<Velocity, UKF::Vector<3>>,
                     UKF::Field<Attitude, UKF::Quaternion>,
                     UKF::Field<AngularVelocity, UKF::Vector<3>>>;

namespace UKF {
namespace Parameters {

/*
A small alpha, as much of the literature uses. Single precision cannot carry
alpha^2 = 1e-6 (see AlphaSquared), so its build uses 1e-2, whose central
weight is still negative.
*/
template <>
constexpr real_t AlphaSquared<MyStateVector> =
    sizeof(real_t) == sizeof(double) ? real_t(1e-6) : real_t(1e-2);
}  // namespace Parameters

/*
State vector process model. One version takes body frame kinematic
acceleration and angular acceleration as inputs, the other doesn't (assumes
zero accelerations).
*/
template <>
template <>
MyStateVector MyStateVector::derivative<UKF::Vector<3>, UKF::Vector<3>>(
    const UKF::Vector<3>& acceleration,
    const UKF::Vector<3>& angular_acceleration) const {
  MyStateVector temp;

  /* Position derivative. */
  temp.set_field<Position>(get_field<Velocity>());

  /* Velocity derivative. */
  temp.set_field<Velocity>(get_field<Attitude>().conjugate() * acceleration);

  /* Attitude derivative. */
  UKF::Quaternion temp_q;
  temp_q.vec() = get_field<AngularVelocity>();
  temp_q.w() = 0;
  temp.set_field<Attitude>(temp_q);

  /* Angular velocity derivative. */
  temp.set_field<AngularVelocity>(angular_acceleration);

  return temp;
}

template <>
template <>
MyStateVector MyStateVector::derivative<>() const {
  return derivative(UKF::Vector<3>(0, 0, 0), UKF::Vector<3>(0, 0, 0));
}

}  // namespace UKF

/*
Set up measurement vector class. The order of these is changed to prevent
linker collisions with the ones in TestCore.cpp.
*/
enum MyMeasurementFields {
  Accelerometer,
  Magnetometer,
  Gyroscope,
  GPS_Position,
  GPS_Velocity
};

using MyMeasurementVector =
    UKF::DynamicMeasurementVector<UKF::Field<GPS_Position, UKF::Vector<3>>,
                                  UKF::Field<GPS_Velocity, UKF::Vector<3>>,
                                  UKF::Field<Accelerometer, UKF::Vector<3>>,
                                  UKF::Field<Magnetometer, UKF::FieldVector>,
                                  UKF::Field<Gyroscope, UKF::Vector<3>>>;

using MyCore =
    UKF::SquareRootCore<MyStateVector, MyMeasurementVector, UKF::IntegratorRK4>;

namespace UKF {
/*
Define measurement model to be used in tests. NOTE: These are just for
testing, don't expect them to make any physical sense whatsoever.
*/
template <>
template <>
UKF::Vector<3>
MyMeasurementVector::expected_measurement<MyStateVector, GPS_Position>(
    const MyStateVector& state) {
  return state.get_field<Position>();
}

template <>
template <>
UKF::Vector<3>
MyMeasurementVector::expected_measurement<MyStateVector, GPS_Velocity>(
    const MyStateVector& state) {
  return state.get_field<Velocity>();
}

template <>
template <>
UKF::Vector<3>
MyMeasurementVector::expected_measurement<MyStateVector, Accelerometer>(
    const MyStateVector& state) {
  return state.get_field<Attitude>() * UKF::Vector<3>(0, 0, -9.8);
}

template <>
template <>
UKF::FieldVector
MyMeasurementVector::expected_measurement<MyStateVector, Magnetometer>(
    const MyStateVector& state) {
  return state.get_field<Attitude>() * UKF::FieldVector(1, 0, 0);
}

template <>
template <>
UKF::Vector<3>
MyMeasurementVector::expected_measurement<MyStateVector, Gyroscope>(
    const MyStateVector& state) {
  return state.get_field<AngularVelocity>();
}

/*
These versions of the predicted measurement functions take kinematic
acceleration and angular acceleration as inputs. Note that in reality, the
inputs would probably be a control vector and the accelerations would be
calculated using the state vector and a dynamics model.
*/
template <>
template <>
UKF::Vector<3>
MyMeasurementVector::expected_measurement<MyStateVector, GPS_Position>(
    const MyStateVector& state,
    [[maybe_unused]] const UKF::Vector<3>& acceleration,
    [[maybe_unused]] const UKF::Vector<3>& angular_acceleration) {
  return state.get_field<Position>();
}

template <>
template <>
UKF::Vector<3>
MyMeasurementVector::expected_measurement<MyStateVector, GPS_Velocity>(
    const MyStateVector& state,
    [[maybe_unused]] const UKF::Vector<3>& acceleration,
    [[maybe_unused]] const UKF::Vector<3>& angular_acceleration) {
  return state.get_field<Velocity>();
}

template <>
template <>
UKF::Vector<3> MyMeasurementVector::expected_measurement<
    MyStateVector, Accelerometer, UKF::Vector<3>>(
    const MyStateVector& state, const UKF::Vector<3>& acceleration,
    [[maybe_unused]] const UKF::Vector<3>& angular_acceleration) {
  return state.get_field<Attitude>() * UKF::Vector<3>(0, 0, -9.8) +
         acceleration;
}

template <>
template <>
UKF::FieldVector MyMeasurementVector::expected_measurement<
    MyStateVector, Magnetometer, UKF::Vector<3>>(
    const MyStateVector& state,
    [[maybe_unused]] const UKF::Vector<3>& acceleration,
    [[maybe_unused]] const UKF::Vector<3>& angular_acceleration) {
  return state.get_field<Attitude>() * UKF::FieldVector(1, 0, 0);
}

template <>
template <>
UKF::Vector<3> MyMeasurementVector::expected_measurement<
    MyStateVector, Gyroscope, UKF::Vector<3>>(
    const MyStateVector& state,
    [[maybe_unused]] const UKF::Vector<3>& acceleration,
    [[maybe_unused]] const UKF::Vector<3>& angular_acceleration) {
  return state.get_field<AngularVelocity>();
}

}  // namespace UKF

/*
Initialise covariances as square roots to be comparable with TestCore.cpp.
*/
MyCore create_initialised_sr_test_filter() {
  MyCore test_filter;
  test_filter.state.set_field<Position>(UKF::Vector<3>(0, 0, 0));
  test_filter.state.set_field<Velocity>(UKF::Vector<3>(0, 0, 0));
  test_filter.state.set_field<Attitude>(UKF::Quaternion(1, 0, 0, 0));
  test_filter.state.set_field<AngularVelocity>(UKF::Vector<3>(0, 0, 0));
  test_filter.root_covariance = MyStateVector::CovarianceMatrix::Zero();
  test_filter.root_covariance.diagonal() << 10000, 10000, 10000, 100, 100, 100,
      1, 1, 5, 10, 10, 10;
  test_filter.root_covariance = test_filter.root_covariance.llt().matrixU();
  test_filter.measurement_root_covariance << 10, 10, 10, 1, 1, 1, 5e-1, 5e-1,
      5e-1, 5e-1, 5e-1, 5e-1, 0.05, 0.05, 0.05;
  test_filter.measurement_root_covariance =
      test_filter.measurement_root_covariance.array().sqrt();

  real_t a, b;
  real_t dt = 0.01;
  a = real_t(std::sqrt(0.1 * dt * dt));
  b = real_t(std::sqrt(0.1 * dt));
  test_filter.process_noise_root_covariance << a, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, a, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, a, 0, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, b, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, b, 0, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, b, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, a, 0, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, a, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, a, 0, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, 0, b, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, b, 0, 0, 0, 0, 0,
      0, 0, 0, 0, 0, 0, 0, b;
  test_filter.process_noise_root_covariance =
      test_filter.process_noise_root_covariance.llt().matrixU();

  return test_filter;
}

using ParameterNoiseState = UKF::StateVector<UKF::Field<120, UKF::Vector<2>>>;
using ParameterNoiseMeasurement =
    UKF::FixedMeasurementVector<UKF::Field<121, UKF::Vector<2>>>;
using ParameterNoiseFilter =
    UKF::SquareRootParameterEstimationCore<ParameterNoiseState,
                                           ParameterNoiseMeasurement>;

TEST(ParameterNoiseTest, CorrelatedPriorAndDiagonalNoise) {
  ParameterNoiseFilter filter;
  filter.state << 2, -3;
  filter.root_covariance << 1, 0, 1, 1;
  filter.process_noise_root_covariance.setIdentity();
  for (int i = 1; i <= 3; ++i) {
    filter.a_priori_step();
    UKF::Matrix<2, 2> expected;
    expected << real_t(1 + i), 1, 1, real_t(2 + i);
    EXPECT_LT(
        (filter.root_covariance * filter.root_covariance.transpose() - expected)
            .norm(),
        real_t(1e-5));
    EXPECT_LT((filter.state - UKF::Vector<2>(2, -3)).norm(), real_t(1e-5));
  }
}

TEST(ParameterNoiseTest, CorrelatedNoiseAndZeroNoise) {
  ParameterNoiseFilter filter;
  filter.state.setZero();
  filter.root_covariance << -1, 0, 0.5, -2;
  filter.process_noise_root_covariance << 0.2, 0, 0.3, 0.4;
  UKF::Matrix<2, 2> expected =
      filter.root_covariance * filter.root_covariance.transpose() +
      filter.process_noise_root_covariance *
          filter.process_noise_root_covariance.transpose();
  filter.a_priori_step();
  EXPECT_LT(
      (filter.root_covariance * filter.root_covariance.transpose() - expected)
          .norm(),
      real_t(1e-5));
  filter.process_noise_root_covariance.setZero();
  filter.a_priori_step();
  EXPECT_LT(
      (filter.root_covariance * filter.root_covariance.transpose() - expected)
          .norm(),
      real_t(1e-5));
}

TEST(SquareRootCoreTest, Initialisation) {
  MyCore test_filter = create_initialised_sr_test_filter();
  ASSERT_EQ(13, test_filter.state.size());
}

/*
All these tests check that the estimated state matches the 'actual' state to
within 2-sigma.
*/
TEST(SquareRootCoreTest, APrioriStep) {
  MyCore test_filter = create_initialised_sr_test_filter();

  ASSERT_TRUE(test_filter.a_priori_step(0.01));

  EXPECT_GT(test_filter.root_covariance.determinant(),
            std::numeric_limits<real_t>::epsilon());
  EXPECT_LT(
      (UKF::Vector<3>(100, 10, -50) - test_filter.state.get_field<Position>())
          .norm(),
      test_filter.root_covariance.diagonal().segment<3>(0).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(20, 0, 0) - test_filter.state.get_field<Velocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(3).norm() * 2);
  EXPECT_LT(2 * std::acos(std::abs(
                    UKF::Quaternion(0.7071, 0, 0, -0.7071)
                        .dot(test_filter.state.get_field<Attitude>()))),
            test_filter.root_covariance.diagonal().segment<3>(6).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(0.5, 0, 0) -
             test_filter.state.get_field<AngularVelocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(9).norm() * 2);
}

TEST(SquareRootCoreTest, APrioriStepWithInputs) {
  MyCore test_filter = create_initialised_sr_test_filter();

  ASSERT_TRUE(test_filter.a_priori_step(0.01, UKF::Vector<3>(0, 0, -5),
                                        UKF::Vector<3>(1, 0, 0)));

  EXPECT_GT(test_filter.root_covariance.determinant(),
            std::numeric_limits<real_t>::epsilon());
  EXPECT_LT(
      (UKF::Vector<3>(100, 10, -50) - test_filter.state.get_field<Position>())
          .norm(),
      test_filter.root_covariance.diagonal().segment<3>(0).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(20, 0, 0) - test_filter.state.get_field<Velocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(3).norm() * 2);
  EXPECT_LT(2 * std::acos(std::abs(
                    UKF::Quaternion(0.7071, 0, 0, -0.7071)
                        .dot(test_filter.state.get_field<Attitude>()))),
            test_filter.root_covariance.diagonal().segment<3>(6).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(0.5, 0, 0) -
             test_filter.state.get_field<AngularVelocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(9).norm() * 2);
}

TEST(SquareRootCoreTest, InnovationStep) {
  MyCore test_filter = create_initialised_sr_test_filter();
  MyMeasurementVector m;

  m.set_field<GPS_Position>(UKF::Vector<3>(100, 10, -50));
  m.set_field<GPS_Velocity>(UKF::Vector<3>(20, 0, 0));
  m.set_field<Accelerometer>(UKF::Vector<3>(0, 0, -9.8));
  m.set_field<Magnetometer>(UKF::FieldVector(0, -1, 0));
  m.set_field<Gyroscope>(UKF::Vector<3>(0.5, 0, 0));

  ASSERT_TRUE(test_filter.a_priori_step(0.01));
  ASSERT_TRUE(test_filter.innovation_step(m));

  /*
  With the field vector, we expect the determinant to be approximately zero,
  so allow for it to be slightly negative due to numerical precision.
  */
  EXPECT_GE(test_filter.innovation_root_covariance.determinant(),
            -std::numeric_limits<real_t>::epsilon());

  ASSERT_TRUE(test_filter.a_posteriori_step());

  EXPECT_GT(test_filter.root_covariance.determinant(),
            std::numeric_limits<real_t>::epsilon());
  EXPECT_LT(
      (UKF::Vector<3>(100, 10, -50) - test_filter.state.get_field<Position>())
          .norm(),
      test_filter.root_covariance.diagonal().segment<3>(0).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(20, 0, 0) - test_filter.state.get_field<Velocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(3).norm() * 2);
  EXPECT_LT(2 * std::acos(std::abs(
                    UKF::Quaternion(0.7071, 0, 0, -0.7071)
                        .dot(test_filter.state.get_field<Attitude>()))),
            test_filter.root_covariance.diagonal().segment<3>(6).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(0.5, 0, 0) -
             test_filter.state.get_field<AngularVelocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(9).norm() * 2);
}

TEST(SquareRootCoreTest, InnovationStepPartialMeasurement) {
  MyCore test_filter = create_initialised_sr_test_filter();
  MyMeasurementVector m;

  m.set_field<Accelerometer>(UKF::Vector<3>(0, 0, -9.8));
  m.set_field<Magnetometer>(UKF::FieldVector(0, -1, 0));
  m.set_field<Gyroscope>(UKF::Vector<3>(0.5, 0, 0));

  ASSERT_TRUE(test_filter.a_priori_step(0.01));
  ASSERT_TRUE(test_filter.innovation_step(m));

  EXPECT_GE(test_filter.innovation_root_covariance.determinant(),
            -std::numeric_limits<real_t>::epsilon());

  ASSERT_TRUE(test_filter.a_posteriori_step());

  EXPECT_GT(test_filter.root_covariance.determinant(),
            std::numeric_limits<real_t>::epsilon());
  EXPECT_LT(
      (UKF::Vector<3>(100, 10, -50) - test_filter.state.get_field<Position>())
          .norm(),
      test_filter.root_covariance.diagonal().segment<3>(0).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(20, 0, 0) - test_filter.state.get_field<Velocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(3).norm() * 2);
  EXPECT_LT(2 * std::acos(std::abs(
                    UKF::Quaternion(0.7071, 0, 0, -0.7071)
                        .dot(test_filter.state.get_field<Attitude>()))),
            test_filter.root_covariance.diagonal().segment<3>(6).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(0.5, 0, 0) -
             test_filter.state.get_field<AngularVelocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(9).norm() * 2);
}

TEST(SquareRootCoreTest, InnovationStepWithInputs) {
  MyCore test_filter = create_initialised_sr_test_filter();
  MyMeasurementVector m;

  m.set_field<GPS_Position>(UKF::Vector<3>(100, 10, -50));
  m.set_field<GPS_Velocity>(UKF::Vector<3>(20, 0, 0));
  m.set_field<Accelerometer>(UKF::Vector<3>(0, 0, -15));
  m.set_field<Magnetometer>(UKF::FieldVector(0, -1, 0));
  m.set_field<Gyroscope>(UKF::Vector<3>(0.5, 0, 0));

  ASSERT_TRUE(test_filter.a_priori_step(0.01, UKF::Vector<3>(0, 0, -5),
                                        UKF::Vector<3>(1, 0, 0)));
  ASSERT_TRUE(test_filter.innovation_step(m, UKF::Vector<3>(0, 0, -5),
                                          UKF::Vector<3>(1, 0, 0)));

  EXPECT_GE(test_filter.innovation_root_covariance.determinant(),
            -std::numeric_limits<real_t>::epsilon());

  ASSERT_TRUE(test_filter.a_posteriori_step());

  EXPECT_GT(test_filter.root_covariance.determinant(),
            std::numeric_limits<real_t>::epsilon());
  EXPECT_LT(
      (UKF::Vector<3>(100, 10, -50) - test_filter.state.get_field<Position>())
          .norm(),
      test_filter.root_covariance.diagonal().segment<3>(0).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(20, 0, 0) - test_filter.state.get_field<Velocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(3).norm() * 2);
  EXPECT_LT(2 * std::acos(std::abs(
                    UKF::Quaternion(0.7071, 0, 0, -0.7071)
                        .dot(test_filter.state.get_field<Attitude>()))),
            test_filter.root_covariance.diagonal().segment<3>(6).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(0.5, 0, 0) -
             test_filter.state.get_field<AngularVelocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(9).norm() * 2);
}

TEST(SquareRootCoreTest, InnovationStepPartialMeasurementWithInputs) {
  MyCore test_filter = create_initialised_sr_test_filter();
  MyMeasurementVector m;

  m.set_field<Accelerometer>(UKF::Vector<3>(0, 0, -15));
  m.set_field<Magnetometer>(UKF::FieldVector(0, -1, 0));
  m.set_field<Gyroscope>(UKF::Vector<3>(0.5, 0, 0));

  ASSERT_TRUE(test_filter.a_priori_step(0.01, UKF::Vector<3>(0, 0, -5),
                                        UKF::Vector<3>(1, 0, 0)));
  ASSERT_TRUE(test_filter.innovation_step(m, UKF::Vector<3>(0, 0, -5),
                                          UKF::Vector<3>(1, 0, 0)));

  EXPECT_GE(test_filter.innovation_root_covariance.determinant(),
            -std::numeric_limits<real_t>::epsilon());

  ASSERT_TRUE(test_filter.a_posteriori_step());

  EXPECT_GT(test_filter.root_covariance.determinant(),
            std::numeric_limits<real_t>::epsilon());
  EXPECT_LT(
      (UKF::Vector<3>(100, 10, -50) - test_filter.state.get_field<Position>())
          .norm(),
      test_filter.root_covariance.diagonal().segment<3>(0).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(20, 0, 0) - test_filter.state.get_field<Velocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(3).norm() * 2);
  EXPECT_LT(2 * std::acos(std::abs(
                    UKF::Quaternion(0.7071, 0, 0, -0.7071)
                        .dot(test_filter.state.get_field<Attitude>()))),
            test_filter.root_covariance.diagonal().segment<3>(6).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(0.5, 0, 0) -
             test_filter.state.get_field<AngularVelocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(9).norm() * 2);
}

TEST(SquareRootCoreTest, APosterioriStep) {
  MyCore test_filter = create_initialised_sr_test_filter();
  MyMeasurementVector m;

  m.set_field<GPS_Position>(UKF::Vector<3>(100, 10, -50));
  m.set_field<GPS_Velocity>(UKF::Vector<3>(20, 0, 0));
  m.set_field<Accelerometer>(UKF::Vector<3>(0, 0, -9.8));
  m.set_field<Magnetometer>(UKF::FieldVector(0, -1, 0));
  m.set_field<Gyroscope>(UKF::Vector<3>(0.5, 0, 0));

  ASSERT_TRUE(test_filter.a_priori_step(0.01));
  ASSERT_TRUE(test_filter.innovation_step(m));
  ASSERT_TRUE(test_filter.a_posteriori_step());

  EXPECT_GT(test_filter.root_covariance.determinant(),
            std::numeric_limits<real_t>::epsilon());
  EXPECT_LT(
      (UKF::Vector<3>(100, 10, -50) - test_filter.state.get_field<Position>())
          .norm(),
      test_filter.root_covariance.diagonal().segment<3>(0).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(20, 0, 0) - test_filter.state.get_field<Velocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(3).norm() * 2);
  EXPECT_LT(2 * std::acos(std::abs(
                    UKF::Quaternion(0.7071, 0, 0, -0.7071)
                        .dot(test_filter.state.get_field<Attitude>()))),
            test_filter.root_covariance.diagonal().segment<3>(6).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(0.5, 0, 0) -
             test_filter.state.get_field<AngularVelocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(9).norm() * 2);
}

TEST(SquareRootCoreTest, FullStep) {
  MyCore test_filter = create_initialised_sr_test_filter();
  MyMeasurementVector m;

  m.set_field<GPS_Position>(UKF::Vector<3>(100, 10, -50));
  m.set_field<GPS_Velocity>(UKF::Vector<3>(20, 0, 0));
  m.set_field<Accelerometer>(UKF::Vector<3>(0, 0, -14.8));
  m.set_field<Magnetometer>(UKF::FieldVector(0, -1, 0));
  m.set_field<Gyroscope>(UKF::Vector<3>(0.5, 0, 0));

  ASSERT_TRUE(test_filter.step(0.01, m, UKF::Vector<3>(0, 0, -5),
                               UKF::Vector<3>(1, 0, 0)));

  EXPECT_GT(test_filter.root_covariance.determinant(),
            std::numeric_limits<real_t>::epsilon());
  EXPECT_LT(
      (UKF::Vector<3>(100, 10, -50) - test_filter.state.get_field<Position>())
          .norm(),
      test_filter.root_covariance.diagonal().segment<3>(0).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(20, 0, 0) - test_filter.state.get_field<Velocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(3).norm() * 2);
  EXPECT_LT(2 * std::acos(std::abs(
                    UKF::Quaternion(0.7071, 0, 0, -0.7071)
                        .dot(test_filter.state.get_field<Attitude>()))),
            test_filter.root_covariance.diagonal().segment<3>(6).norm() * 2);
  EXPECT_LT((UKF::Vector<3>(0.5, 0, 0) -
             test_filter.state.get_field<AngularVelocity>())
                .norm(),
            test_filter.root_covariance.diagonal().segment<3>(9).norm() * 2);
}

using DowndateState = UKF::StateVector<UKF::Field<180, UKF::Vector<2>>>;
using DowndateMeasurement =
    UKF::FixedMeasurementVector<UKF::Field<181, UKF::Vector<2>>>;
struct DowndateIdentityIntegrator {
  template <typename S>
  static S integrate(real_t, const S& state) {
    return state;
  }
};
namespace UKF {
template <>
template <>
UKF::Vector<2> DowndateMeasurement::expected_measurement<DowndateState, 181>(
    const DowndateState& state) {
  return state;
}
}  // namespace UKF
using DowndateFilter = UKF::SquareRootCore<DowndateState, DowndateMeasurement,
                                           DowndateIdentityIntegrator>;
using DowndateParameterFilter =
    UKF::SquareRootParameterEstimationCore<DowndateState, DowndateMeasurement>;

template <typename Filter>
void check_semidefinite_downdate(Filter filter, bool exact_both) {
  DowndateMeasurement z;
  z << 2, -3;
  filter.innovation_step(z);
  filter.a_posteriori_step();
  UKF::Matrix<2, 2> expected;
  expected << 0, 0, 0, exact_both ? real_t(0) : real_t(0.5);
  EXPECT_LT(
      (filter.root_covariance * filter.root_covariance.transpose() - expected)
          .norm(),
      real_t(1e-5));
  EXPECT_NEAR(real_t(2), filter.state(0), real_t(1e-5));
  EXPECT_NEAR(exact_both ? real_t(-3) : real_t(-1.5), filter.state(1),
              real_t(1e-5));
}

template <typename Filter>
void check_invalid_downdate(Filter filter) {
  DowndateMeasurement z;
  z << 2, -3;
  filter.innovation_step(z);
  filter.innovation_root_covariance *= real_t(0.1);
  const DowndateState original_state = filter.state;
  const UKF::Matrix<2, 2> original_root = filter.root_covariance;
  EXPECT_FALSE(filter.a_posteriori_step());
  EXPECT_EQ(real_t(0), (filter.state - original_state).norm());
  EXPECT_EQ(real_t(0), (filter.root_covariance - original_root).norm());
}

TEST(SquareRootDowndateTest, ExactAndPartiallyExactObservations) {
  for (bool exact_both : {false, true}) {
    DowndateFilter filter;
    filter.state.setZero();
    filter.root_covariance.setIdentity();
    filter.process_noise_root_covariance.setZero();
    filter.measurement_root_covariance << 0, exact_both ? 0 : 1;
    filter.a_priori_step(real_t(0));
    check_semidefinite_downdate(filter, exact_both);
    DowndateParameterFilter parameter;
    parameter.state.setZero();
    parameter.root_covariance.setIdentity();
    parameter.process_noise_root_covariance.setZero();
    parameter.measurement_root_covariance = filter.measurement_root_covariance;
    parameter.a_priori_step();
    check_semidefinite_downdate(parameter, exact_both);
  }
}

TEST(SquareRootDowndateTest, FailureDoesNotPartiallyApplyCorrection) {
  DowndateFilter filter;
  filter.state.setZero();
  filter.root_covariance.setIdentity();
  filter.process_noise_root_covariance.setZero();
  filter.measurement_root_covariance.setOnes();
  filter.a_priori_step(real_t(0));
  check_invalid_downdate(filter);
  DowndateParameterFilter parameter;
  parameter.state.setZero();
  parameter.root_covariance.setIdentity();
  parameter.process_noise_root_covariance.setZero();
  parameter.measurement_root_covariance.setOnes();
  parameter.a_priori_step();
  check_invalid_downdate(parameter);
}

template <typename Scalar, int UpLo>
void check_bounded_rank_updates() {
  using Matrix = Eigen::Matrix<Scalar, 3, 3>;
  using Vector = Eigen::Matrix<Scalar, 3, 1>;
  Matrix lower;
  lower << -2, 0, 0, Scalar(0.5), 3, 0, Scalar(-0.3), Scalar(0.2), Scalar(-1.5);
  Vector update;
  update << Scalar(0.25), Scalar(-0.5), Scalar(0.125);
  for (Scalar weight : {Scalar(1.75), Scalar(-0.75)}) {
    const Matrix expected =
        lower * lower.transpose() + weight * update * update.transpose();
    Matrix factor = lower;
    if constexpr (UpLo == Eigen::Upper) {
      factor.transposeInPlace();
    }
    // Sentinel values outside the stored triangle must remain untouched.
    for (int row = 0; row < 3; ++row) {
      for (int column = 0; column < 3; ++column) {
        if ((UpLo == Eigen::Lower && row < column) ||
            (UpLo == Eigen::Upper && row > column)) {
          factor(row, column) = Scalar(17 + row + column);
        }
      }
    }
    ASSERT_EQ(-1, UKF::Detail::rank_update<UpLo>(factor, update, weight));
    const Matrix triangle = factor.template triangularView<UpLo>();
    Matrix actual;
    if constexpr (UpLo == Eigen::Lower) {
      actual = triangle * triangle.transpose();
    } else {
      actual = triangle.transpose() * triangle;
    }
    EXPECT_LT(
        (actual - expected).norm(),
        Scalar(128) * std::numeric_limits<Scalar>::epsilon() * expected.norm());
    for (int row = 0; row < 3; ++row) {
      EXPECT_GT(factor(row, row), Scalar(0));
      for (int column = 0; column < 3; ++column) {
        if ((UpLo == Eigen::Lower && row < column) ||
            (UpLo == Eigen::Upper && row > column)) {
          EXPECT_EQ(Scalar(17 + row + column), factor(row, column));
        }
      }
    }
  }

  // Runtime sizes retain their compile-time storage bound, including zero.
  using BoundedMatrix =
      Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic, 0, 3, 3>;
  using BoundedVector = Eigen::Matrix<Scalar, Eigen::Dynamic, 1, 0, 3, 1>;
  for (int size = 0; size <= 3; ++size) {
    BoundedMatrix factor = BoundedMatrix::Zero(size, size);
    BoundedVector vector = update.head(size);
    if (size > 1) {
      vector(0) = Scalar(0);  // Exercise a leading zero pivot.
    }
    ASSERT_EQ(-1, UKF::Detail::rank_update<UpLo>(factor, vector, Scalar(0)));
    EXPECT_EQ(Scalar(0), factor.squaredNorm());
    const BoundedMatrix expected = Scalar(2) * vector * vector.transpose();
    ASSERT_EQ(-1, UKF::Detail::rank_update<UpLo>(factor, vector, Scalar(2)));
    BoundedMatrix actual;
    if constexpr (UpLo == Eigen::Lower) {
      actual = factor * factor.transpose();
    } else {
      actual = factor.transpose() * factor;
    }
    EXPECT_LE((actual - expected).norm(),
              Scalar(128) * std::numeric_limits<Scalar>::epsilon() *
                  std::max(Scalar(1), expected.norm()));
    const BoundedMatrix unchanged = factor;
    ASSERT_EQ(-1, UKF::Detail::rank_update<UpLo>(factor, vector, Scalar(0)));
    EXPECT_EQ(Scalar(0), (factor - unchanged).norm());
  }

  // Fixed scalar roots are also used by both square-root filter variants.
  Eigen::Matrix<Scalar, 1, 1> scalar_factor, scalar_vector;
  scalar_factor << Scalar(-2);
  scalar_vector << Scalar(1);
  ASSERT_EQ(-1, UKF::Detail::rank_update<UpLo>(scalar_factor, scalar_vector,
                                               Scalar(-1)));
  EXPECT_LT(std::abs(scalar_factor.squaredNorm() - Scalar(3)),
            Scalar(16) * std::numeric_limits<Scalar>::epsilon());
  EXPECT_GT(scalar_factor(0), Scalar(0));
  scalar_factor << Scalar(0);
  ASSERT_EQ(-1, UKF::Detail::rank_update<UpLo>(scalar_factor, scalar_vector,
                                               Scalar(2)));
  EXPECT_LT(std::abs(scalar_factor.squaredNorm() - Scalar(2)),
            Scalar(16) * std::numeric_limits<Scalar>::epsilon());
  scalar_factor << Scalar(1);
  EXPECT_EQ(0, UKF::Detail::rank_update<UpLo>(scalar_factor, scalar_vector,
                                              Scalar(-1)));

  // A zero pivot with a zero entry is a valid (identity) downdate step, so
  // a semidefinite factor must be downdated through it, not rejected.
  Matrix semidefinite;
  semidefinite << 0, 0, 0, 0, 2, 0, 0, Scalar(0.5), 1;
  if constexpr (UpLo == Eigen::Upper) {
    semidefinite.transposeInPlace();
  }
  Vector downdate;
  downdate << 0, 1, Scalar(0.25);
  Matrix expected_semidefinite;
  if constexpr (UpLo == Eigen::Lower) {
    expected_semidefinite = semidefinite * semidefinite.transpose();
  } else {
    expected_semidefinite = semidefinite.transpose() * semidefinite;
  }
  expected_semidefinite -= downdate * downdate.transpose();
  ASSERT_EQ(-1,
            UKF::Detail::rank_update<UpLo>(semidefinite, downdate, Scalar(-1)));
  Matrix actual_semidefinite;
  if constexpr (UpLo == Eigen::Lower) {
    actual_semidefinite = semidefinite * semidefinite.transpose();
  } else {
    actual_semidefinite = semidefinite.transpose() * semidefinite;
  }
  EXPECT_LT((actual_semidefinite - expected_semidefinite).norm(),
            Scalar(128) * std::numeric_limits<Scalar>::epsilon() *
                expected_semidefinite.norm());

  // A negative pivot (as QR may supply) with a zero entry is still returned
  // as a canonical positive pivot, without changing the product.
  Matrix negative_pivot;
  negative_pivot << -1, 0, 0, Scalar(0.5), 2, 0, 0, Scalar(0.5), 1;
  if constexpr (UpLo == Eigen::Upper) {
    negative_pivot.transposeInPlace();
  }
  Matrix expected_negative_pivot;
  if constexpr (UpLo == Eigen::Lower) {
    expected_negative_pivot = negative_pivot * negative_pivot.transpose();
  } else {
    expected_negative_pivot = negative_pivot.transpose() * negative_pivot;
  }
  expected_negative_pivot -= downdate * downdate.transpose();
  ASSERT_EQ(
      -1, UKF::Detail::rank_update<UpLo>(negative_pivot, downdate, Scalar(-1)));
  Matrix actual_negative_pivot;
  if constexpr (UpLo == Eigen::Lower) {
    actual_negative_pivot = negative_pivot * negative_pivot.transpose();
  } else {
    actual_negative_pivot = negative_pivot.transpose() * negative_pivot;
  }
  EXPECT_LT((actual_negative_pivot - expected_negative_pivot).norm(),
            Scalar(128) * std::numeric_limits<Scalar>::epsilon() *
                expected_negative_pivot.norm());
  for (int row = 0; row < 3; ++row) {
    EXPECT_GT(negative_pivot(row, row), Scalar(0));
  }

  Matrix invalid = Matrix::Identity();
  update << Scalar(0.1), Scalar(2), Scalar(0);
  EXPECT_EQ(1, UKF::Detail::rank_update<UpLo>(invalid, update, Scalar(-1)));

  // The input may reference the factor: workspace must be copied first.
  Matrix aliased = lower;
  if constexpr (UpLo == Eigen::Upper) {
    aliased.transposeInPlace();
  }
  const Vector aliased_vector = aliased.col(0);
  const Matrix expected_alias =
      lower * lower.transpose() +
      Scalar(0.5) * aliased_vector * aliased_vector.transpose();
  ASSERT_EQ(
      -1, UKF::Detail::rank_update<UpLo>(aliased, aliased.col(0), Scalar(0.5)));
  Matrix actual_alias;
  if constexpr (UpLo == Eigen::Lower) {
    actual_alias = aliased * aliased.transpose();
  } else {
    actual_alias = aliased.transpose() * aliased;
  }
  EXPECT_LT((actual_alias - expected_alias).norm(),
            Scalar(128) * std::numeric_limits<Scalar>::epsilon() *
                expected_alias.norm());
}

TEST(SquareRootRankUpdateTest, FixedAndBoundedDoublePrecision) {
  check_bounded_rank_updates<double, Eigen::Lower>();
  check_bounded_rank_updates<double, Eigen::Upper>();
}

TEST(SquareRootRankUpdateTest, FixedAndBoundedSinglePrecision) {
  check_bounded_rank_updates<float, Eigen::Lower>();
  check_bounded_rank_updates<float, Eigen::Upper>();
}

/* The square-root cores accept direct process models, like Core. */
using DirectRootState = UKF::StateVector<UKF::Field<190, UKF::Vector<2>>>;
using DirectRootMeasurement =
    UKF::DynamicMeasurementVector<UKF::Field<191, UKF::Vector<2>>,
                                  UKF::Field<192, real_t>>;
namespace UKF {
template <>
template <>
DirectRootState DirectRootState::process_model<>(real_t dt) const {
  DirectRootState next;
  next << (*this)(0) + dt * (*this)(1), (*this)(1);
  return next;
}
template <>
template <>
UKF::Vector<2>
DirectRootMeasurement::expected_measurement<DirectRootState, 191>(
    const DirectRootState& state) {
  return state;
}
template <>
template <>
real_t DirectRootMeasurement::expected_measurement<DirectRootState, 192>(
    const DirectRootState& state) {
  return state(0);
}
}  // namespace UKF

TEST(SquareRootDirectModelTest, PredictsWithDirectProcessModel) {
  UKF::SquareRootCore<DirectRootState, DirectRootMeasurement> filter;
  filter.state << 1, 2;
  filter.root_covariance.setIdentity();
  filter.process_noise_root_covariance.setZero();
  ASSERT_TRUE(filter.a_priori_step(real_t(0.5)));
  const real_t tolerance = precision_tolerance(1e-9, 1e-5);
  EXPECT_LT((filter.state - UKF::Vector<2>(2, 2)).norm(), tolerance);
  UKF::Matrix<2, 2> transition, expected;
  transition << 1, 0.5, 0, 1;
  expected = transition * transition.transpose();
  EXPECT_LT(
      (filter.root_covariance * filter.root_covariance.transpose() - expected)
          .norm(),
      tolerance);
}

TEST(SquareRootDirectModelTest, EmptyMeasurementPredictsOnly) {
  UKF::SquareRootCore<DirectRootState, DirectRootMeasurement> filter;
  filter.state << 1, 2;
  filter.root_covariance.setIdentity();
  filter.process_noise_root_covariance.setZero();
  filter.measurement_root_covariance << 1, 1, 1;
  ASSERT_TRUE(filter.step(real_t(0.5), DirectRootMeasurement()));
  EXPECT_EQ(0, filter.innovation.size());
  EXPECT_LT((filter.state - UKF::Vector<2>(2, 2)).norm(), real_t(1e-9));

  DirectRootMeasurement z;
  z.set_field<192>(real_t(2.5));
  const UKF::Matrix<2, 2> prior =
      filter.root_covariance * filter.root_covariance.transpose();
  ASSERT_TRUE(filter.step(real_t(0), z));
  const UKF::Matrix<2, 2> posterior =
      filter.root_covariance * filter.root_covariance.transpose();
  EXPECT_LT(posterior(0, 0), prior(0, 0));

  UKF::SquareRootParameterEstimationCore<DirectRootState, DirectRootMeasurement>
      parameter;
  parameter.state << 1, 2;
  parameter.root_covariance.setIdentity();
  parameter.process_noise_root_covariance.setZero();
  parameter.measurement_root_covariance << 1, 1, 1;
  ASSERT_TRUE(parameter.step(DirectRootMeasurement()));
  EXPECT_EQ(UKF::Vector<2>(1, 2), UKF::Vector<2>(parameter.state));
}

TEST(SquareRootDirectModelTest, StepsRequireTheirPrerequisites) {
  UKF::SquareRootCore<DirectRootState, DirectRootMeasurement> filter;
  filter.state << 1, 2;
  filter.root_covariance.setIdentity();
  filter.process_noise_root_covariance.setZero();
  filter.measurement_root_covariance << 1, 1, 1;
  DirectRootMeasurement z;
  z.set_field<192>(real_t(2.5));
  EXPECT_FALSE(filter.innovation_step(z));
  EXPECT_FALSE(filter.a_posteriori_step());
  EXPECT_EQ(UKF::Vector<2>(1, 2), UKF::Vector<2>(filter.state));
}

/*
After an exact observation the posterior factor has a zero row. The next
correction must downdate through that zero pivot rather than rebuilding the
factor or failing, and must keep the observed component exact.
*/
TEST(SquareRootDowndateTest, SemidefinitePosteriorKeepsCorrecting) {
  DowndateFilter filter;
  filter.state.setZero();
  filter.root_covariance.setIdentity();
  filter.process_noise_root_covariance.setZero();
  filter.measurement_root_covariance << 0, 1;
  DowndateMeasurement z;
  z << 2, -3;
  for (int i = 0; i < 3; ++i) {
    ASSERT_TRUE(filter.step(real_t(0), z));
    const UKF::Matrix<2, 2> covariance =
        filter.root_covariance * filter.root_covariance.transpose();
    EXPECT_NEAR(real_t(2), filter.state(0), precision_tolerance(1e-9, 1e-6));
    EXPECT_LT(std::abs(covariance(0, 0)), precision_tolerance(1e-12, 1e-12));
    EXPECT_NEAR(real_t(1) / real_t(i + 2), covariance(1, 1),
                precision_tolerance(1e-9, 1e-6));
  }
}

/* step() rolls back a successful prediction when its correction fails. */
TEST(SquareRootDirectModelTest, StepIsAllOrNothing) {
  UKF::SquareRootCore<DirectRootState, DirectRootMeasurement> filter;
  filter.state << 1, 2;
  filter.root_covariance.setIdentity();
  filter.process_noise_root_covariance =
      UKF::Matrix<2, 2>::Identity() * real_t(0.1);
  filter.measurement_root_covariance << 1, 1, 1;
  DirectRootMeasurement z;
  z.set_field<192>(real_t(2.5));
  ASSERT_TRUE(filter.step(real_t(0.5), z));

  const UKF::Vector<2> state = filter.state;
  const UKF::Matrix<2, 2> root = filter.root_covariance;
  filter.measurement_root_covariance(2) =
      std::numeric_limits<real_t>::quiet_NaN();
  EXPECT_FALSE(filter.step(real_t(0.5), z));
  EXPECT_EQ(real_t(0), (UKF::Vector<2>(filter.state) - state).norm());
  EXPECT_EQ(real_t(0), (filter.root_covariance - root).norm());
  EXPECT_EQ(1, filter.innovation.size());

  UKF::SquareRootParameterEstimationCore<DirectRootState, DirectRootMeasurement>
      parameter;
  parameter.state << 1, 2;
  parameter.root_covariance.setIdentity();
  parameter.process_noise_root_covariance =
      UKF::Matrix<2, 2>::Identity() * real_t(0.1);
  parameter.measurement_root_covariance << 1, 1,
      std::numeric_limits<real_t>::quiet_NaN();
  const UKF::Matrix<2, 2> parameter_root = parameter.root_covariance;
  EXPECT_FALSE(parameter.step(z));
  EXPECT_EQ(UKF::Vector<2>(1, 2), UKF::Vector<2>(parameter.state));
  EXPECT_EQ(real_t(0), (parameter.root_covariance - parameter_root).norm());
}

/*
lower_factor must return a lower triangular factor of A^T A with a nonnegative
diagonal whatever the shape and rank of A.
*/
template <typename MatrixType>
void check_lower_factor(const MatrixType& a) {
  using Scalar = typename MatrixType::Scalar;
  using Gram = Eigen::Matrix<
      Scalar, MatrixType::ColsAtCompileTime, MatrixType::ColsAtCompileTime, 0,
      MatrixType::MaxColsAtCompileTime, MatrixType::MaxColsAtCompileTime>;
  const Gram factor = UKF::Detail::lower_factor(a);
  const Gram expected = a.transpose() * a;
  ASSERT_EQ(a.cols(), factor.rows());
  ASSERT_EQ(a.cols(), factor.cols());
  EXPECT_LE(
      (factor * factor.transpose() - expected).norm(),
      Scalar(64) * std::numeric_limits<Scalar>::epsilon() * expected.norm());
  for (int row = 0; row < factor.rows(); ++row) {
    EXPECT_GE(factor(row, row), Scalar(0));
    for (int column = row + 1; column < factor.cols(); ++column) {
      EXPECT_EQ(Scalar(0), factor(row, column));
    }
  }
}

template <typename Scalar>
void check_lower_factors() {
  /* More rows than columns, with columns of very different sizes. */
  Eigen::Matrix<Scalar, 7, 3> tall;
  for (int row = 0; row < 7; ++row) {
    tall.row(row) << Scalar(std::sin(1 + row)), Scalar(1e3 * std::cos(2 * row)),
        Scalar(1e-3 * (row - 3));
  }
  check_lower_factor(tall);

  /* A column that is a combination of two others, and then a zero column. */
  Eigen::Matrix<Scalar, 7, 4> deficient;
  deficient << tall, tall.col(0) - Scalar(2) * tall.col(2);
  check_lower_factor(deficient);
  deficient.col(1).setZero();
  check_lower_factor(deficient);

  /* As many rows as columns, fewer rows than columns, and one column. */
  check_lower_factor(Eigen::Matrix<Scalar, 3, 3>(tall.template topRows<3>()));
  check_lower_factor(Eigen::Matrix<Scalar, 2, 3>(tall.template topRows<2>()));
  check_lower_factor(Eigen::Matrix<Scalar, 7, 1>(tall.col(0)));

  /* Runtime sizes within a compile-time bound, down to no columns at all. */
  using Bounded =
      Eigen::Matrix<Scalar, Eigen::Dynamic, Eigen::Dynamic, 0, 7, 4>;
  for (int columns = 0; columns <= 4; ++columns) {
    check_lower_factor(Bounded(deficient.topLeftCorner(7 - columns, columns)));
  }

  /* A non-finite entry anywhere must reach the factor, for the filter to find.
   */
  for (int row = 0; row < 7; ++row) {
    for (int column = 0; column < 3; ++column) {
      Eigen::Matrix<Scalar, 7, 3> invalid = tall;
      invalid(row, column) = std::numeric_limits<Scalar>::quiet_NaN();
      EXPECT_FALSE(UKF::Detail::lower_factor(invalid).allFinite());
    }
  }
}

TEST(SquareRootFactorTest, LowerFactorOfAnyShapeAndRank) {
  check_lower_factors<double>();
  check_lower_factors<float>();
}

/* The product a triangular factor stands for, whichever triangle holds it. */
template <int UpLo, typename MatrixType>
MatrixType factor_product(const MatrixType& factor) {
  const MatrixType triangle = factor.template triangularView<UpLo>();
  if constexpr (UpLo == Eigen::Lower) {
    return triangle * triangle.transpose();
  } else {
    return triangle.transpose() * triangle;
  }
}

template <typename Scalar, int UpLo>
void check_rank_updates_with_several_vectors() {
  using Matrix = Eigen::Matrix<Scalar, 4, 4>;
  using Vectors = Eigen::Matrix<Scalar, 4, 3>;
  const Scalar epsilon = std::numeric_limits<Scalar>::epsilon();
  Matrix lower;
  lower << 2, 0, 0, 0, Scalar(0.5), 3, 0, 0, Scalar(-0.3), Scalar(0.2),
      Scalar(1.5), 0, Scalar(0.1), Scalar(-0.4), Scalar(0.6), 1;
  Vectors vectors;
  vectors << Scalar(0.25), Scalar(-0.1), Scalar(0.3), Scalar(-0.5), Scalar(0.2),
      Scalar(0.1), Scalar(0.125), Scalar(0.4), Scalar(-0.2), Scalar(0.3),
      Scalar(-0.25), Scalar(0.15);
  for (Scalar weight : {Scalar(1.75), Scalar(-0.5)}) {
    Matrix together = lower;
    if constexpr (UpLo == Eigen::Upper) {
      together.transposeInPlace();
    }
    Matrix in_turn = together;
    ASSERT_EQ(-1, UKF::Detail::rank_update<UpLo>(together, vectors, weight));
    for (int i = 0; i < vectors.cols(); ++i) {
      ASSERT_EQ(
          -1, UKF::Detail::rank_update<UpLo>(in_turn, vectors.col(i), weight));
    }

    /* Both apply the same rotations, only in a different order. */
    EXPECT_LE((together - in_turn).norm(), Scalar(8) * epsilon * lower.norm());
    const Matrix expected =
        lower * lower.transpose() + weight * vectors * vectors.transpose();
    EXPECT_LT((factor_product<UpLo>(together) - expected).norm(),
              Scalar(128) * epsilon * expected.norm());
  }

  /* A downdate fails if its vectors together take more than there is. */
  Matrix invalid = Matrix::Identity();
  vectors.setZero();
  vectors(1, 0) = Scalar(0.6);
  vectors(1, 2) = Scalar(0.9);
  EXPECT_EQ(1, UKF::Detail::rank_update<UpLo>(invalid, vectors, Scalar(-1)));
}

/*
A downdate must pass a pivot which has nothing of its own left beyond
roundoff, rather than fail on it, but only when the rest of its row shows
that: a square-root filter meets such pivots at every field vector.
*/
template <typename Scalar, int UpLo>
void check_downdates_through_negligible_pivots() {
  using Matrix = Eigen::Matrix<Scalar, 3, 3>;
  using Vector = Eigen::Matrix<Scalar, 3, 1>;
  const Scalar epsilon = std::numeric_limits<Scalar>::epsilon();
  auto downdate = [](const Matrix& lower, const Vector& vector,
                     Matrix& factor) {
    factor = lower;
    if constexpr (UpLo == Eigen::Upper) {
      factor.transposeInPlace();
    }
    return UKF::Detail::rank_update<UpLo>(factor, vector, Scalar(-1));
  };

  /* The second row is a multiple of the first, to within roundoff. */
  Matrix lower, factor;
  lower << 2, 0, 0, 1, epsilon, 0, Scalar(0.5), Scalar(0.3), 1;
  Vector vector;
  vector << 0, Scalar(4) * epsilon, Scalar(0.1);
  const Matrix expected =
      lower * lower.transpose() - vector * vector.transpose();
  ASSERT_EQ(-1, downdate(lower, vector, factor));
  EXPECT_LT((factor_product<UpLo>(factor) - expected).norm(),
            Scalar(128) * epsilon * expected.norm());

  /* An entry there which is more than roundoff cannot be removed. */
  vector << 0, Scalar(0.01), 0;
  EXPECT_EQ(1, downdate(lower, vector, factor));

  /* Nor can anything be removed from a row that is zero altogether. */
  lower << 2, 0, 0, 0, 0, 0, Scalar(0.5), Scalar(0.3), 1;
  vector << 0, epsilon, 0;
  EXPECT_EQ(1, downdate(lower, vector, factor));
}

TEST(SquareRootRankUpdateTest, SeveralVectorsAndNegligiblePivots) {
  check_rank_updates_with_several_vectors<double, Eigen::Lower>();
  check_rank_updates_with_several_vectors<double, Eigen::Upper>();
  check_rank_updates_with_several_vectors<float, Eigen::Lower>();
  check_rank_updates_with_several_vectors<float, Eigen::Upper>();
  check_downdates_through_negligible_pivots<double, Eigen::Lower>();
  check_downdates_through_negligible_pivots<double, Eigen::Upper>();
  check_downdates_through_negligible_pivots<float, Eigen::Lower>();
  check_downdates_through_negligible_pivots<float, Eigen::Upper>();
}

/*
Whitening by the innovation root must give the correction of the Kalman gain
without forming it, including when the innovation covariance is singular.
For a gain G, cross-correlation G S S^T and an innovation in the range of S,
the state must change by G times the innovation and its covariance by
G S S^T G^T.
*/
TEST(SquareRootWhitenTest, MatchesKalmanGainForRegularAndSingularRoots) {
  const real_t epsilon = std::numeric_limits<real_t>::epsilon();
  UKF::Matrix<2, 3> gain;
  gain << 0.4, -1, 0.2, -0.3, 0.5, 2;

  /*
  Second rows with a pivot of their own; with none, exactly and to within
  roundoff, so that the column below must be rotated away; and all zero.
  Then a last row with no pivot, and a first row with nothing at all.
  */
  UKF::Matrix<3, 3> roots[6];
  roots[0] << 2, 0, 0, 1, 1.5, 0, 0.5, 0.3, 1;
  roots[1] << 2, 0, 0, 1, 0, 0, 0.5, 0.3, 1;
  roots[2] << 2, 0, 0, 1, epsilon, 0, 0.5, 0.3, 1;
  roots[3] << 2, 0, 0, 0, 0, 0, 0.5, 0.3, 1;
  roots[4] << 2, 0, 0, 1, 1.5, 0, 0.5, 0.3, 0;
  roots[5] << 0, 0, 0, 1, 1.5, 0, 0.5, 0.3, 1;
  for (const UKF::Matrix<3, 3>& root : roots) {
    const UKF::Matrix<3, 3> covariance = root * root.transpose();
    const UKF::Vector<3> innovation = root * UKF::Vector<3>(0.7, -1.2, 0.4);
    UKF::Matrix<2, 3> cross = gain * covariance;
    UKF::Vector<3> whitened = innovation;
    ASSERT_TRUE(UKF::Detail::whiten(cross, whitened, root));

    const UKF::Vector<2> expected_delta = gain * innovation;
    const UKF::Matrix<2, 2> expected_reduction =
        gain * covariance * gain.transpose();
    EXPECT_LT((cross * whitened - expected_delta).norm(),
              real_t(1e3) * epsilon * expected_delta.norm());
    EXPECT_LT((cross * cross.transpose() - expected_reduction).norm(),
              real_t(1e3) * epsilon * expected_reduction.norm());
  }
}

/*
The difference between the estimates of a square-root filter and a standard
filter, with each covariance entry in units of the two standard deviations
that it relates.
*/
template <typename RootFilter, typename Filter>
real_t covariance_difference(const RootFilter& root_filter,
                             const Filter& filter) {
  const auto covariance =
      (root_filter.root_covariance * root_filter.root_covariance.transpose())
          .eval();
  const auto sigma = filter.covariance.diagonal().cwiseSqrt().eval();
  return ((covariance - filter.covariance).array() /
          (sigma * sigma.transpose()).array())
      .abs()
      .maxCoeff();
}

/* The angle between two attitudes, without the cancellation of an arc cosine.
 */
inline real_t attitude_difference(const UKF::Quaternion& a,
                                  const UKF::Quaternion& b) {
  return real_t(2) * (a * b.conjugate()).vec().norm();
}

/*
A field vector's innovation has no component along the predicted field, so
its root covariance is singular. The square-root core must still make the
correction that the standard core makes, here with the field along no axis.
This state vector's central weight is negative, so the downdates for the
central sigma point meet the negligible pivot as well.
*/
TEST(SquareRootCoreTest, FieldVectorCorrectionMatchesStandardCore) {
  ASSERT_LT(UKF::Parameters::Sigma_WC0<MyStateVector>, real_t(0));
  const UKF::Quaternion attitude =
      UKF::Quaternion(0.8, 0.3, -0.4, 0.2).normalized();
  const real_t tolerance = precision_tolerance(1e-6, 1e-3);
  MyCore root_filter = create_initialised_sr_test_filter();
  root_filter.state.set_field<Attitude>(attitude);
  root_filter.root_covariance.diagonal().segment<3>(6).setConstant(real_t(0.1));

  UKF::Core<MyStateVector, MyMeasurementVector, UKF::IntegratorRK4> filter;
  filter.state = root_filter.state;
  filter.covariance =
      root_filter.root_covariance * root_filter.root_covariance.transpose();
  filter.process_noise_covariance =
      root_filter.process_noise_root_covariance *
      root_filter.process_noise_root_covariance.transpose();
  filter.measurement_covariance =
      root_filter.measurement_root_covariance.cwiseAbs2();

  for (int i = 0; i < 6; ++i) {
    MyMeasurementVector m;
    m.set_field<GPS_Position>(UKF::Vector<3>(real_t(1 + i), -2, 0.5));
    m.set_field<GPS_Velocity>(UKF::Vector<3>(0.3, 0, -0.1));
    m.set_field<Accelerometer>(attitude * UKF::Vector<3>(0, 0, -9.8) +
                               UKF::Vector<3>(0.05, -0.02, 0.01));
    if (i != 3) {
      m.set_field<Magnetometer>(
          UKF::FieldVector(attitude * UKF::Vector<3>(1, 0, 0) +
                           UKF::Vector<3>(0.01, -0.02, 0.015)));
    }
    m.set_field<Gyroscope>(UKF::Vector<3>(0.01, -0.02, 0.005));
    ASSERT_TRUE(filter.step(0.01, m));
    ASSERT_TRUE(root_filter.step(0.01, m));

    const MyStateVector::StateVectorDelta sigma =
        filter.covariance.diagonal().cwiseSqrt();
    EXPECT_LT(covariance_difference(root_filter, filter), tolerance);
    EXPECT_LT((root_filter.state.get_field<Position>() -
               filter.state.get_field<Position>())
                  .norm(),
              tolerance * sigma.segment<3>(0).norm());
    EXPECT_LT((root_filter.state.get_field<Velocity>() -
               filter.state.get_field<Velocity>())
                  .norm(),
              tolerance * sigma.segment<3>(3).norm());
    EXPECT_LT(attitude_difference(root_filter.state.get_field<Attitude>(),
                                  filter.state.get_field<Attitude>()),
              tolerance * sigma.segment<3>(6).norm());
    EXPECT_LT((root_filter.state.get_field<AngularVelocity>() -
               filter.state.get_field<AngularVelocity>())
                  .norm(),
              tolerance * sigma.segment<3>(9).norm());
  }
}

/*
The same with the default sigma point parameters, whose central weight is
positive, and with a fixed measurement vector: an attitude observed through
one field vector and one ordinary vector.
*/
using FieldRootState = UKF::StateVector<UKF::Field<195, UKF::Quaternion>>;
using FieldRootMeasurement =
    UKF::FixedMeasurementVector<UKF::Field<196, UKF::FieldVector>,
                                UKF::Field<197, UKF::Vector<3>>>;
namespace UKF {
template <>
template <>
FieldRootState FieldRootState::process_model<>(real_t) const {
  return *this;
}
template <>
template <>
UKF::FieldVector
FieldRootMeasurement::expected_measurement<FieldRootState, 196>(
    const FieldRootState& state) {
  return state.get_field<195>() * UKF::FieldVector(0.4, -0.2, 0.9);
}
template <>
template <>
UKF::Vector<3> FieldRootMeasurement::expected_measurement<FieldRootState, 197>(
    const FieldRootState& state) {
  return state.get_field<195>() * UKF::Vector<3>(0, 0, -9.8);
}
}  // namespace UKF

TEST(SquareRootCoreTest,
     FieldVectorCorrectionMatchesStandardCoreWithPositiveCentralWeight) {
  ASSERT_GT(UKF::Parameters::Sigma_WC0<FieldRootState>, real_t(0));
  const UKF::Quaternion attitude =
      UKF::Quaternion(0.8, 0.3, -0.4, 0.2).normalized();
  UKF::SquareRootCore<FieldRootState, FieldRootMeasurement> root_filter;
  root_filter.state.set_field<195>(UKF::Quaternion(1, 0, 0, 0));
  root_filter.root_covariance = UKF::Vector<3>(0.3, 0.2, 0.4).asDiagonal();
  root_filter.process_noise_root_covariance =
      UKF::Vector<3>(0.01, 0.01, 0.02).asDiagonal();
  root_filter.measurement_root_covariance << 0.05, 0.05, 0.05, 0.5, 0.5, 0.5;

  UKF::Core<FieldRootState, FieldRootMeasurement> filter;
  filter.state = root_filter.state;
  filter.covariance =
      root_filter.root_covariance * root_filter.root_covariance.transpose();
  filter.process_noise_covariance =
      root_filter.process_noise_root_covariance *
      root_filter.process_noise_root_covariance.transpose();
  filter.measurement_covariance =
      root_filter.measurement_root_covariance.cwiseAbs2();

  FieldRootMeasurement z;
  z.set_field<196>(UKF::FieldVector(attitude * UKF::Vector<3>(0.4, -0.2, 0.9)));
  z.set_field<197>(attitude * UKF::Vector<3>(0, 0, -9.8));
  for (int i = 0; i < 8; ++i) {
    ASSERT_TRUE(filter.step(real_t(0.01), z));
    ASSERT_TRUE(root_filter.step(real_t(0.01), z));
    EXPECT_LT(covariance_difference(root_filter, filter),
              precision_tolerance(1e-9, 1e-4));
    EXPECT_LT(attitude_difference(root_filter.state.get_field<195>(),
                                  filter.state.get_field<195>()),
              precision_tolerance(1e-9, 1e-5));
  }

  /* Both filters have turned most of the way to the measured attitude. */
  EXPECT_LT(
      attitude_difference(root_filter.state.get_field<195>(), attitude),
      real_t(0.5) * attitude_difference(UKF::Quaternion(1, 0, 0, 0), attitude));
}

/*
The same attitude filters with the field in teslas, about 5e-5, and its
noise in the same units, must make the same estimates: the field vector's
rotation and its noise Jacobian depend on the field's direction alone.
*/
using TeslaRootMeasurement =
    UKF::FixedMeasurementVector<UKF::Field<223, UKF::FieldVector>,
                                UKF::Field<224, UKF::Vector<3>>>;
namespace UKF {
template <>
template <>
UKF::FieldVector
TeslaRootMeasurement::expected_measurement<FieldRootState, 223>(
    const FieldRootState& state) {
  return state.get_field<195>() *
         UKF::FieldVector(real_t(5e-5) * UKF::Vector<3>(0.4, -0.2, 0.9));
}
template <>
template <>
UKF::Vector<3> TeslaRootMeasurement::expected_measurement<FieldRootState, 224>(
    const FieldRootState& state) {
  return state.get_field<195>() * UKF::Vector<3>(0, 0, -9.8);
}
}  // namespace UKF

TEST(SquareRootCoreTest, FieldVectorInTeslas) {
  const UKF::Quaternion attitude =
      UKF::Quaternion(0.8, 0.3, -0.4, 0.2).normalized();
  UKF::SquareRootCore<FieldRootState, FieldRootMeasurement> root_filter;
  root_filter.state.set_field<195>(UKF::Quaternion(1, 0, 0, 0));
  root_filter.root_covariance = UKF::Vector<3>(0.3, 0.2, 0.4).asDiagonal();
  root_filter.process_noise_root_covariance =
      UKF::Vector<3>(0.01, 0.01, 0.02).asDiagonal();
  root_filter.measurement_root_covariance << 0.05, 0.05, 0.05, 0.5, 0.5, 0.5;
  UKF::SquareRootCore<FieldRootState, TeslaRootMeasurement> tesla_root_filter;
  tesla_root_filter.state = root_filter.state;
  tesla_root_filter.root_covariance = root_filter.root_covariance;
  tesla_root_filter.process_noise_root_covariance =
      root_filter.process_noise_root_covariance;
  tesla_root_filter.measurement_root_covariance << real_t(5e-5) * real_t(0.05),
      real_t(5e-5) * real_t(0.05), real_t(5e-5) * real_t(0.05), 0.5, 0.5, 0.5;

  UKF::Core<FieldRootState, FieldRootMeasurement> filter;
  UKF::Core<FieldRootState, TeslaRootMeasurement> tesla_filter;
  filter.state = tesla_filter.state = root_filter.state;
  filter.covariance = tesla_filter.covariance =
      root_filter.root_covariance * root_filter.root_covariance.transpose();
  filter.process_noise_covariance = tesla_filter.process_noise_covariance =
      root_filter.process_noise_root_covariance *
      root_filter.process_noise_root_covariance.transpose();
  filter.measurement_covariance =
      root_filter.measurement_root_covariance.cwiseAbs2();
  tesla_filter.measurement_covariance =
      tesla_root_filter.measurement_root_covariance.cwiseAbs2();

  const UKF::Vector<3> field = attitude * UKF::Vector<3>(0.4, -0.2, 0.9);
  FieldRootMeasurement z;
  z.set_field<196>(UKF::FieldVector(field));
  z.set_field<197>(attitude * UKF::Vector<3>(0, 0, -9.8));
  TeslaRootMeasurement tesla_z;
  tesla_z.set_field<223>(UKF::FieldVector(real_t(5e-5) * field));
  tesla_z.set_field<224>(z.get_field<197>());
  const real_t tolerance = precision_tolerance(1e-9, 1e-4);
  for (int i = 0; i < 8; ++i) {
    ASSERT_TRUE(root_filter.step(real_t(0.01), z));
    ASSERT_TRUE(tesla_root_filter.step(real_t(0.01), tesla_z));
    ASSERT_TRUE(filter.step(real_t(0.01), z));
    ASSERT_TRUE(tesla_filter.step(real_t(0.01), tesla_z));
    EXPECT_LT(covariance_difference(tesla_root_filter, filter), tolerance);
    EXPECT_LT((tesla_filter.covariance - filter.covariance).norm(),
              tolerance * filter.covariance.norm());
    EXPECT_LT(attitude_difference(tesla_root_filter.state.get_field<195>(),
                                  root_filter.state.get_field<195>()),
              tolerance);
    EXPECT_LT(attitude_difference(tesla_filter.state.get_field<195>(),
                                  filter.state.get_field<195>()),
              tolerance);
  }
  EXPECT_LT(
      attitude_difference(tesla_root_filter.state.get_field<195>(), attitude),
      real_t(0.5) * attitude_difference(UKF::Quaternion(1, 0, 0, 0), attitude));
}

/*
The parameter estimation core applies each correction to the last estimate,
without a mean to renormalise the quaternion in between, so the update must
keep it unit length: otherwise its norm drifts by a few tenths of a percent
in 1e5 noisy single precision updates, and q * v stops being a rotation.
*/
using AttitudeParameterState =
    UKF::StateVector<UKF::Field<225, UKF::Quaternion>>;
using AxesMeasurement =
    UKF::FixedMeasurementVector<UKF::Field<226, UKF::Vector<3>>,
                                UKF::Field<227, UKF::Vector<3>>>;
namespace UKF {
template <>
template <>
UKF::Vector<3>
AxesMeasurement::expected_measurement<AttitudeParameterState, 226>(
    const AttitudeParameterState& state) {
  return state.get_field<225>() * UKF::Vector<3>(1, 0, 0);
}
template <>
template <>
UKF::Vector<3>
AxesMeasurement::expected_measurement<AttitudeParameterState, 227>(
    const AttitudeParameterState& state) {
  return state.get_field<225>() * UKF::Vector<3>(0, 1, 0);
}
}  // namespace UKF

TEST(SquareRootParameterEstimationTest, QuaternionStaysUnitLength) {
  const real_t noise = 0.01;
  UKF::SquareRootParameterEstimationCore<AttitudeParameterState,
                                         AxesMeasurement>
      filter;
  filter.state.set_field<225>(UKF::Quaternion::Identity());
  filter.root_covariance = UKF::Matrix<3, 3>::Identity() * real_t(0.5);
  filter.process_noise_root_covariance =
      UKF::Matrix<3, 3>::Identity() * real_t(1e-3);
  filter.measurement_root_covariance.setConstant(noise);
  const UKF::Quaternion truth(Eigen::AngleAxis<real_t>(
      real_t(0.7), UKF::Vector<3>(1, 2, 3).normalized()));

  /* mt19937 is the same everywhere; a uniform noise of the same deviation. */
  std::mt19937 random(1);
  real_t worst = 0;
  for (int i = 0; i < 10000; ++i) {
    AxesMeasurement z;
    z << truth * UKF::Vector<3>(1, 0, 0), truth * UKF::Vector<3>(0, 1, 0);
    for (int k = 0; k < 6; ++k) {
      z(k) += noise *
              real_t(std::sqrt(12.0) * (double(random()) / 4294967296.0 - 0.5));
    }
    ASSERT_TRUE(filter.step(z)) << i;
    worst = std::max(
        worst, std::abs(filter.state.get_field<225>().norm() - real_t(1)));
  }
  EXPECT_LE(worst, real_t(4) * std::numeric_limits<real_t>::epsilon());
  EXPECT_LT(attitude_difference(filter.state.get_field<225>(), truth),
            real_t(0.01));
}

TEST(SquareRootCoreTest,
     RankUpdateRejectsIndefiniteAndPreservesCrossTermsNearSingularPivot) {
  const real_t sqrt_eps = std::sqrt(std::numeric_limits<real_t>::epsilon());
  UKF::Matrix<3, 3> l = UKF::Matrix<3, 3>::Zero();
  l(0, 0) = real_t(1);
  l(1, 0) = real_t(1);
  l(1, 1) = real_t(0.5) * sqrt_eps;
  l(2, 2) = real_t(1);

  /* An indefinite downdate with |v(1)| > L(1,1) but < sqrt(eps)*||row|| must
     return pivot index 1 and be rejected by calculate_updated_root. Choosing
     v(2) near 1 amplifies the cross-term Schur complement well past 48*eps. */
  UKF::Vector<3> indef_v(real_t(0), real_t(0.8) * sqrt_eps, real_t(0.999));
  UKF::Matrix<3, 3> work = l;
  EXPECT_EQ(1, UKF::Detail::rank_update_lower(work, indef_v, real_t(-1)));
  UKF::Matrix<3, 3> updated;
  EXPECT_FALSE(
      UKF::Detail::calculate_updated_root(l, updated, indef_v, real_t(-1)));

  /* An exact downdate v(1) == L(1,1) must rebuild cleanly and preserve the
     cross term P(1,2) = -v(1)*v(2). */
  UKF::Vector<3> exact_v(real_t(0), l(1, 1), real_t(0.5));
  work = l;
  EXPECT_EQ(1, UKF::Detail::rank_update_lower(work, exact_v, real_t(-1)));
  ASSERT_TRUE(
      UKF::Detail::calculate_updated_root(l, updated, exact_v, real_t(-1)));
  const UKF::Matrix<3, 3> expected =
      l * l.transpose() - exact_v * exact_v.transpose();
  const UKF::Matrix<3, 3> actual = updated * updated.transpose();
  const real_t tol =
      real_t(64) * std::numeric_limits<real_t>::epsilon() * expected.norm();
  EXPECT_LT((actual - expected).cwiseAbs().maxCoeff(), tol);
}

using NonTriangularState = UKF::StateVector<UKF::Field<228, UKF::Vector<2>>>;
using NonTriangularMeas =
    UKF::FixedMeasurementVector<UKF::Field<229, UKF::Vector<2>>>;

namespace UKF {
template <>
template <>
UKF::Vector<2>
NonTriangularMeas::expected_measurement<NonTriangularState, 229>(
    const NonTriangularState& state) {
  return state;
}
}  // namespace UKF

TEST(SquareRootCoreTest, NonLowerTriangularRootCovarianceInMeasurementStep) {
  UKF::Matrix<2, 2> symmetric_root;
  symmetric_root << real_t(1.0), real_t(0.5), real_t(0.5), real_t(1.0);
  const UKF::Matrix<2, 2> prior = symmetric_root * symmetric_root.transpose();

  UKF::Core<NonTriangularState, NonTriangularMeas> standard;
  standard.state << real_t(1), real_t(-2);
  standard.covariance = prior;
  standard.process_noise_covariance.setZero();
  standard.measurement_covariance << real_t(0.25), real_t(0.5);

  UKF::SquareRootCore<NonTriangularState, NonTriangularMeas> root;
  root.state = standard.state;
  root.root_covariance = symmetric_root;
  root.process_noise_root_covariance.setZero();
  root.measurement_root_covariance =
      standard.measurement_covariance.array().sqrt().matrix();

  NonTriangularMeas z;
  z << real_t(2), real_t(-1);
  ASSERT_TRUE(standard.measurement_step(z));
  ASSERT_TRUE(root.measurement_step(z));
  EXPECT_EQ(real_t(0), root.root_covariance(0, 1));
  const real_t tol = precision_tolerance(1e-12, 1e-5);
  EXPECT_LT((root.state - standard.state).norm(), tol);
  const UKF::Matrix<2, 2> root_cov =
      root.root_covariance * root.root_covariance.transpose();
  EXPECT_LT((root_cov - standard.covariance).cwiseAbs().maxCoeff(), tol);
}
