#ifndef UKF_COVARIANCE_H
#define UKF_COVARIANCE_H

#include <Eigen/Cholesky>
#include <Eigen/Eigenvalues>
#include <Eigen/Householder>
#include <algorithm>
#include <cmath>
#include <limits>

namespace UKF {
namespace Detail {

/*
Return the lower triangular factor L, with a nonnegative diagonal, of the sum
of the outer products of the rows of A: L L^T = A^T A. Its transpose is the
triangular factor of the QR decomposition of A.

Each column of A in turn is reflected onto its diagonal entry by a
Householder reflection I - tau v v^T, where v is one followed by the
essential part which is left below the diagonal. The reflection is applied
to one column at a time, which for matrices as small as a filter's takes
about half as long as Eigen's HouseholderQR. Any non-finite entry of A
reaches L.
*/
template <typename Derived>
auto lower_factor(const Eigen::MatrixBase<Derived>& vectors) {
  using Scalar = typename Derived::Scalar;
  using Index = typename Derived::Index;
  Eigen::Matrix<Scalar, Derived::RowsAtCompileTime, Derived::ColsAtCompileTime,
                Eigen::ColMajor, Derived::MaxRowsAtCompileTime,
                Derived::MaxColsAtCompileTime>
      a = vectors;
  Eigen::Matrix<Scalar, Derived::ColsAtCompileTime, Derived::ColsAtCompileTime,
                Eigen::ColMajor, Derived::MaxColsAtCompileTime,
                Derived::MaxColsAtCompileTime>
      factor;
  factor.setZero(a.cols(), a.cols());
  for (Index k = 0; k < std::min(a.rows(), a.cols()); ++k) {
    const Index rows = a.rows() - k;
    Scalar tau = 0, pivot = 0;
    a.col(k).tail(rows).makeHouseholderInPlace(tau, pivot);
    a(k, k) = Scalar(1);
    for (Index j = k + 1; j < a.cols(); ++j) {
      a.col(j).tail(rows) -=
          (tau * a.col(k).tail(rows).dot(a.col(j).tail(rows))) *
          a.col(k).tail(rows);
    }

    /* Row k of the triangular factor is column k of L, up to its sign. */
    a(k, k) = pivot;
    factor.col(k).tail(a.cols() - k) =
        (pivot < Scalar(0) ? Scalar(-1) : Scalar(1)) *
        a.row(k).tail(a.cols() - k).transpose();
  }
  return factor;
}

/*
Compute a lower triangular factor of a positive semidefinite covariance.
Keep LLT for the usual positive definite case. For a singular covariance,
equilibrate positive rows by their own scale (or a per-row prior diagonal
when accounting for cancellation in covariance updates), clip only
roundoff-sized negative eigenvalues in those unit-variance coordinates, and
triangularize the rescaled spectral factor. Fixed-size state matrices keep all
Eigen storage on the stack.

Return false, leaving root unchanged, if the covariance is not finite, has a
negative variance without a positive reference diagonal, or is indefinite
beyond roundoff. The library reports failures through return values and never
throws, so it can be built with exceptions disabled.

A covariance which is about to be stored should be given as
repaired_covariance as well: if it is semidefinite only within roundoff, it
is replaced with the product of its repaired root. Its roundoff-negative
eigenvalues are tolerated here against the reference scale, but the next
step judges them against the covariance's own, possibly much smaller,
scale, and would fail. A positive definite covariance is left exactly as it
is.
*/
template <typename MatrixType, typename ScaleVector>
bool covariance_root_with_scales(
    const MatrixType& covariance, MatrixType& root,
    const ScaleVector* reference_diagonal = nullptr,
    MatrixType* repaired_covariance = nullptr) {
  using Scalar = typename MatrixType::Scalar;
  using Index = typename MatrixType::Index;
  if (!covariance.allFinite()) {
    return false;
  }
  const Index n = covariance.rows();
  if (n == 0) {
    root.resize(0, 0);
    if (repaired_covariance) {
      repaired_covariance->resize(0, 0);
    }
    return true;
  }
  const Eigen::LLT<MatrixType> llt(covariance);
  if (llt.info() == Eigen::Success) {
    const MatrixType factor = llt.matrixL();
    if (!factor.allFinite()) {
      return false;
    }
    root = factor;
    return true;
  }

  const Scalar max_abs = covariance.cwiseAbs().maxCoeff();
  if (max_abs == Scalar(0)) {
    root.setZero(n, n);
    if (repaired_covariance) {
      repaired_covariance->setZero(n, n);
    }
    return true;
  }

  using DiagVector = typename MatrixType::ColXpr::PlainObject;
  DiagVector scale(n);
  DiagVector inv_scale(n);
  for (Index i = 0; i < n; ++i) {
    const Scalar ref_i = reference_diagonal
                             ? std::max((*reference_diagonal)(i), Scalar(0))
                             : Scalar(0);
    const Scalar diag = covariance(i, i);
    const Scalar var = std::max(diag, ref_i);
    if (var > Scalar(0)) {
      scale(i) = std::sqrt(var);
      inv_scale(i) = Scalar(1) / scale(i);
    } else if (diag < Scalar(0)) {
      /* Without a positive prior variance on this row, a negative diagonal
         cannot be cancellation roundoff from a positive variance. */
      return false;
    } else {
      /* A zero diagonal with no positive reference must have zero off-diagonal
         couplings in a PSD matrix. Scaling by sqrt(row_max) makes the negative
         eigenvalue of [[0, c], [c, d]] linear in |c|/d, independent of any
         unrelated large-scale rows. */
      Scalar row_max = Scalar(0);
      for (Index j = 0; j < n; ++j) {
        row_max = std::max(row_max, std::abs(covariance(i, j)));
        row_max = std::max(row_max, std::abs(covariance(j, i)));
      }
      if (row_max > Scalar(0)) {
        scale(i) = std::sqrt(row_max);
        inv_scale(i) = Scalar(1) / scale(i);
      } else {
        scale(i) = Scalar(1);
        inv_scale(i) = Scalar(1);
      }
    }
  }

  /* Plain loops avoid unrolled Eigen diagonal-product codegen on embedded
     targets while keeping all storage on the stack. */
  MatrixType scaled(n, n);
  for (Index j = 0; j < n; ++j) {
    for (Index i = 0; i < n; ++i) {
      scaled(i, j) = inv_scale(i) * covariance(i, j) * inv_scale(j);
    }
  }
  if (!scaled.allFinite()) {
    return false;
  }
  /* Every valid PSD entry is bounded by 1 in these coordinates, and a full
     cancellation against reference_diagonal leaves roundoff of O(eps) here. */
  const Scalar tolerance =
      Scalar(16) * std::numeric_limits<Scalar>::epsilon() * Scalar(n);
  const Eigen::SelfAdjointEigenSolver<MatrixType> eig(scaled);
  if (eig.info() != Eigen::Success ||
      eig.eigenvalues().minCoeff() < -tolerance) {
    return false;
  }
  MatrixType factor(n, n);
  const auto& eigenvectors = eig.eigenvectors();
  const auto& eigenvalues = eig.eigenvalues();
  for (Index j = 0; j < n; ++j) {
    const Scalar root_val =
        eigenvalues(j) > Scalar(0) ? std::sqrt(eigenvalues(j)) : Scalar(0);
    for (Index i = 0; i < n; ++i) {
      factor(i, j) = scale(i) * eigenvectors(i, j) * root_val;
    }
  }
  MatrixType triangular = lower_factor(factor.transpose());
  if (!triangular.allFinite()) {
    return false;
  }
  for (Index i = 0; i < n; ++i) {
    const Scalar ref_i = reference_diagonal
                             ? std::max((*reference_diagonal)(i), Scalar(0))
                             : Scalar(0);
    if (covariance(i, i) == Scalar(0) && ref_i == Scalar(0)) {
      /* A zero variance in a PSD matrix means an exactly zero row. The
         eigensolver can leave roundoff here, which row-relative whitening
         would mistake for an observable pivot. */
      triangular.row(i).setZero();
    }
  }
  root = triangular;
  if (repaired_covariance) {
    /* Coefficient by coefficient: a general product would need its blocking
       workspace on the stack. */
    *repaired_covariance = triangular.lazyProduct(triangular.transpose());
  }
  return true;
}

template <typename MatrixType>
bool covariance_root(const MatrixType& covariance, MatrixType& root,
                     typename MatrixType::Scalar reference_scale = 0,
                     MatrixType* repaired_covariance = nullptr) {
  using DiagVector = typename MatrixType::ColXpr::PlainObject;
  if (reference_scale > typename MatrixType::Scalar(0)) {
    const DiagVector ref =
        DiagVector::Constant(covariance.rows(), reference_scale);
    return covariance_root_with_scales(covariance, root, &ref,
                                       repaired_covariance);
  }
  return covariance_root_with_scales(covariance, root,
                                     static_cast<const DiagVector*>(nullptr),
                                     repaired_covariance);
}

}  // namespace Detail
}  // namespace UKF
#endif
