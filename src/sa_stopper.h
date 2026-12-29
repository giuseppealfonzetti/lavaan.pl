#ifndef SA_STOPPER_H
#define SA_STOPPER_H

#include <algorithm>
#include <cmath>
#include <limits>
#include <vector>

#include <RcppEigen.h>

namespace sa {

// Outcome of one batch-means stopping check.
struct StopEvaluation {
  int batches = 0;
  int batch_size = 0;
  double ratio = std::numeric_limits<double>::quiet_NaN();
  bool met = false;
};

// Online equal-length batch-means stopper with power-of-two batch doubling.
struct BatchMeansStopper {
  // configuration and batch sizing
  int dim = 0;
  int batch_mult = 1;
  int batch_size = 1;
  int min_batches = 4;
  double beta = 0.755;
  double scale_c = 0.25;
  double tol = 0.75;
  bool pending_merge = false;

  // burn-in reference point and naive SE scale
  Eigen::VectorXd anchor;
  Eigen::VectorXd naive_se;

  // running batch accumulators and stored batch means
  int cur_count = 0;
  int cur_skipped = 0;
  Eigen::VectorXd cur_delta_sum;
  std::vector<Eigen::VectorXd> batches;
  std::vector<int> batch_skipped;

  StopEvaluation last_eval;

  // Build an equal-length batch-means stopper.
  // @param DIM Free parameter dimension.
  // @param ANCHOR Burn-in reference vector for shifted sums.
  // @param NAIVE_SE Reference naive SE vector.
  // @param TOL Stopping threshold on noise / naive SE.
  // @param UNIT_STEPS Effective Newton step length ceil(1 / eta0).
  // @param DECAY Averaging step-size decay exponent.
  // @param MIN_BATCHES Minimum batches before stopping checks.
  // @param SCALE_C Batch-size scale constant.
  // @param INIT_MULT Initial batch length multiplier in UNIT_STEPS.
  BatchMeansStopper(const int DIM, const Eigen::VectorXd &ANCHOR, const Eigen::VectorXd &NAIVE_SE,
                    const double TOL, const int UNIT_STEPS, const double DECAY,
                    const int MIN_BATCHES = 4, const double SCALE_C = 0.25,
                    const int INIT_MULT = 4)
    : dim(DIM),
      batch_mult(std::max(1, INIT_MULT)),
      batch_size(std::max(1, UNIT_STEPS) <= std::numeric_limits<int>::max() / batch_mult
                   ? std::max(1, UNIT_STEPS) * batch_mult
                   : std::numeric_limits<int>::max()),
      min_batches(std::max(2, MIN_BATCHES)),
      beta(0.5 * (1.0 + DECAY)),
      scale_c(SCALE_C),
      tol(TOL),
      anchor(ANCHOR),
      naive_se(NAIVE_SE.cwiseMax(1e-12)),
      cur_delta_sum(Eigen::VectorXd::Zero(DIM)) {
    batches.reserve(16);
    batch_skipped.reserve(16);
  }

  // Average adjacent batch means and double the batch size.
  void merge_pairs() {
    const int half = static_cast<int>(batches.size()) / 2;
    for (int i = 0; i < half; i++) {
      batches[i] = 0.5 * (batches[2 * i] + batches[2 * i + 1]);
      batch_skipped[i] = batch_skipped[2 * i] + batch_skipped[2 * i + 1];
    }
    batches.resize(half);
    batch_skipped.resize(half);
    if (batch_mult <= std::numeric_limits<int>::max() / 2 &&
        batch_size <= std::numeric_limits<int>::max() / 2) {
      batch_mult *= 2;
      batch_size *= 2;
    }
  }

  // Record one averaging iterate and return true when a batch closes.
  // @param ITERATE Current free-space iterate.
  // @param SKIPPED Whether the step was skipped.
  bool add(const Eigen::VectorXd &ITERATE, const bool SKIPPED) {
    cur_count++;
    if (SKIPPED) cur_skipped++;
    cur_delta_sum.noalias() += ITERATE - anchor;

    if (cur_count < batch_size) return false;

    batches.push_back(cur_delta_sum / static_cast<double>(batch_size));
    batch_skipped.push_back(cur_skipped);
    cur_count = 0;
    cur_skipped = 0;
    cur_delta_sum.setZero();

    // double batch size when c * (K * m)^beta > m and batch count is even
    const double tau = static_cast<double>(batches.size()) * static_cast<double>(batch_mult);
    const double target = scale_c * std::pow(tau, beta);
    while (static_cast<double>(batch_mult) < target &&
           batches.size() >= 2 &&
           (batches.size() % 2 == 0) &&
           batch_size <= std::numeric_limits<int>::max() / 2) {
      merge_pairs();
    }
    pending_merge = (static_cast<double>(batch_mult) < target) && (batches.size() % 2 != 0);
    return true;
  }

  // Whether enough batches are stored and no merge is pending.
  bool should_check() const {
    return !pending_merge && static_cast<int>(batches.size()) >= min_batches;
  }

  // Compute the current batch-means noise ratio and stopping verdict.
  StopEvaluation evaluate() {
    const int K = static_cast<int>(batches.size());
    StopEvaluation ev;
    ev.batches = K;
    ev.batch_size = batch_size;

    if (K < 2 || dim <= 0) {
      last_eval = ev;
      return ev;
    }

    Eigen::VectorXd overall_mean = Eigen::VectorXd::Zero(dim);
    for (int k = 0; k < K; k++) overall_mean.noalias() += batches[k];
    overall_mean /= static_cast<double>(K);

    Eigen::VectorXd var_sum = Eigen::VectorXd::Zero(dim);
    for (int k = 0; k < K; k++) {
      var_sum.array() += (batches[k] - overall_mean).array().square();
    }

    const double denom = static_cast<double>(K) * static_cast<double>(K - 1);
    const Eigen::VectorXd noise_sd = (var_sum / denom).cwiseMax(0.0).cwiseSqrt();
    ev.ratio = (noise_sd.array() / naive_se.array()).maxCoeff();
    ev.met = (K >= min_batches) && (batch_skipped.back() == 0) &&
             std::isfinite(ev.ratio) && (ev.ratio <= tol);

    last_eval = ev;
    return ev;
  }
};

}  // namespace sa

#endif
