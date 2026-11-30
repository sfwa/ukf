#include <gtest/gtest.h>

#include "UKF/Core.h"
#include "UKF/MeasurementVector.h"

using ScaledState = UKF::StateVector<UKF::Field<0, UKF::Vector<3>>>;
using ScaledMeasurement =
    UKF::FixedMeasurementVector<UKF::Field<1, UKF::Vector<3>>>;

namespace UKF {
template <>
template <>
ScaledState ScaledState::process_model<>(real_t, const real_t&) const {
  return *this;
}

template <>
template <>
UKF::Vector<3> ScaledMeasurement::expected_measurement<ScaledState, 1, real_t>(
    const ScaledState& state, const real_t& scale) {
  return UKF::Vector<3>(state(0), scale * state(1), state(0));
}
}  // namespace UKF

TEST(InnovationScalingTest, IndependentChannelsRetainTheirGainInAnyUnits) {
  for (bool singular : {false, true}) {
    UKF::Core<ScaledState, ScaledMeasurement> filter;
    const real_t scale = real_t(1e-10);
    filter.state.setZero();
    filter.process_noise_covariance.setZero();
    filter.covariance.setIdentity();
    // The first and last measurements observe the same state. They make
    // the innovation singular when both observations are exact.
    const real_t variance = singular ? real_t(0) : real_t(1);
    filter.measurement_covariance << variance, scale * scale, variance;
    ScaledMeasurement z;
    z << 1, scale, 1;
    ASSERT_TRUE(filter.step(real_t(0), z, scale));
    EXPECT_NEAR(singular ? real_t(1) : real_t(2) / real_t(3), filter.state(0),
                real_t(1e-5));
    EXPECT_NEAR(real_t(0.5), filter.state(1), real_t(1e-5));
    EXPECT_NEAR(real_t(0.5), filter.covariance(1, 1), real_t(1e-5));
  }
}

TEST(InnovationScalingTest, ZeroVarianceChannelKeepsAnExactlyZeroRootRow) {
  using Matrix = UKF::Matrix<5, 5>;
  Matrix factor;
  factor << 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 2, 0, 3, 0, 0, -1, 0, 2, 4, 0, 3, 0,
      -1, 2, 1;
  const Matrix covariance = factor * factor.transpose();
  Matrix root;
  ASSERT_TRUE(UKF::Detail::innovation_root(covariance, root));
  EXPECT_EQ(real_t(0), root.row(1).cwiseAbs().maxCoeff());
  UKF::Vector<5> gain;
  gain << 1, 0, 2, -1, 3;
  auto cross = (gain.transpose() * covariance).eval();
  UKF::Vector<5> residual = factor * UKF::Vector<5>::Ones();
  const real_t expected = gain.dot(residual);
  ASSERT_TRUE(UKF::Detail::whiten(cross, residual, root));
  EXPECT_NEAR(expected, (cross * residual)(0), real_t(1e-4));
}

TEST(InnovationScalingTest, SplitPosteriorUsesThePublicInnovationCovariance) {
  UKF::Core<ScaledState, ScaledMeasurement> filter;
  filter.state.setZero();
  filter.covariance.setIdentity();
  filter.process_noise_covariance.setZero();
  filter.measurement_covariance.setOnes();
  ScaledMeasurement z;
  z << 0, 1, 0;
  const real_t scale = 1;
  ASSERT_TRUE(filter.a_priori_step(real_t(0), scale));
  ASSERT_TRUE(filter.innovation_step(z, scale));
  filter.innovation_covariance(1, 1) = 4;
  ASSERT_TRUE(filter.a_posteriori_step());
  EXPECT_NEAR(real_t(0.25), filter.state(1), real_t(1e-5));
  EXPECT_NEAR(real_t(0.75), filter.covariance(1, 1), real_t(1e-5));
}

/*
When a measurement contains a tiny-scale redundant copy of another channel
([e * x, x] with zero noise), both Core (SemidefiniteFactor) and SquareRootCore
(whiten) must eliminate the well-conditioned channel first so a tiny
perturbation on the first channel is not amplified by 1/e.
*/
using RedundantState = UKF::StateVector<UKF::Field<810, real_t>>;
using RedundantMeasurement =
    UKF::FixedMeasurementVector<UKF::Field<811, UKF::Vector<2>>>;

namespace UKF {
template <>
template <>
RedundantState RedundantState::process_model<>(real_t, const real_t&) const {
  return *this;
}

template <>
template <>
UKF::Vector<2>
RedundantMeasurement::expected_measurement<RedundantState, 811, real_t>(
    const RedundantState& state, const real_t& scale) {
  return UKF::Vector<2>(scale * state(0), state(0));
}
}  // namespace UKF

TEST(InnovationScalingTest, RedundantTinyScaleChannelDoesNotAmplifyNoise) {
  const real_t scale =
      sizeof(real_t) == sizeof(float) ? real_t(1e-6) : real_t(1e-14);
  const real_t perturb =
      sizeof(real_t) == sizeof(float) ? real_t(1e-7) : real_t(1e-16);
  RedundantMeasurement z;
  z << scale + perturb, real_t(1);

  UKF::Core<RedundantState, RedundantMeasurement> standard;
  standard.state << real_t(0);
  standard.covariance << real_t(1);
  standard.process_noise_covariance.setZero();
  standard.measurement_covariance.setZero();

  UKF::SquareRootCore<RedundantState, RedundantMeasurement> root;
  root.state << real_t(0);
  root.root_covariance << real_t(1);
  root.process_noise_root_covariance.setZero();
  root.measurement_root_covariance.setZero();

  ASSERT_TRUE(standard.step(real_t(0), z, scale));
  ASSERT_TRUE(root.step(real_t(0), z, scale));
  const real_t tol =
      sizeof(real_t) == sizeof(float) ? real_t(1e-5) : real_t(1e-12);
  EXPECT_NEAR(real_t(1), standard.state(0), tol);
  EXPECT_NEAR(real_t(1), root.state(0), tol);
}
