#ifndef WORKERS_H
#define WORKERS_H

#include <RcppEigen.h>
#include <RcppParallel.h>
#include "pairs.h"

namespace workers {

// Pairwise log-likelihood and gradient over a set of pairs.
struct PairLoglik : public RcppParallel::Worker {
  const model::Matrices &par;
  const pairs::GroupData &data;
  const std::vector<int> &pair_indices;
  const pairs::Order order;
  // sums over the pairs
  double ll = 0.0;
  Eigen::VectorXd gradient;

  // Worker over the pairs in PAIR_INDICES.
  // @param PAR Model matrices.
  // @param DATA Group data.
  // @param PAIR_INDICES Pairs to visit.
  // @param ORDER Value or gradient.
  PairLoglik(const model::Matrices &PAR, const pairs::GroupData &DATA, const std::vector<int> &PAIR_INDICES,
             const pairs::Order ORDER)
    : par(PAR),
      data(DATA),
      pair_indices(PAIR_INDICES),
      order(ORDER),
      gradient(Eigen::VectorXd::Zero(ORDER == pairs::Order::value ? 0 : PAR.structure.d)) {}

  // Split copy with zero sums.
  // @param O Worker to split.
  PairLoglik(const PairLoglik &O, RcppParallel::Split) : PairLoglik(O.par, O.data, O.pair_indices, O.order) {}

  // Add the pairs BEGIN to END.
  // @param BEGIN First position in PAIR_INDICES.
  // @param END One past the last position.
  void operator()(std::size_t BEGIN, std::size_t END);
  // Add the sums of another split.
  // @param O Split worker.
  void join(const PairLoglik &O);
};

// Pairwise gradient and Hessian over all pairs. Keeps each pair's local
// gradient, parameter indices and cell scores for the case scores. Under
// the gradient order, only the indices and cell scores.
struct PairHessian : public RcppParallel::Worker {
  const model::Matrices &par;
  const pairs::GroupData &data;
  const pairs::Order order;
  // outputs per pair
  std::vector<Eigen::MatrixXd> &cell_scores;
  std::vector<std::vector<int>> &score_index;
  std::vector<Eigen::VectorXd> &pair_gradient;
  // sums over the pairs
  Eigen::MatrixXd hessian;
  Eigen::VectorXd gradient;

  // Worker over all pairs of a group.
  // @param PAR Model matrices.
  // @param DATA Group data.
  // @param ORDER Hessian, or gradient for the case scores only.
  // @param CELL_SCORES Local score per table cell, per pair.
  // @param SCORE_INDEX Model parameter indices, per pair.
  // @param PAIR_GRADIENT Local gradient, per pair.
  PairHessian(const model::Matrices &PAR, const pairs::GroupData &DATA, const pairs::Order ORDER,
              std::vector<Eigen::MatrixXd> &CELL_SCORES, std::vector<std::vector<int>> &SCORE_INDEX,
              std::vector<Eigen::VectorXd> &PAIR_GRADIENT)
    : par(PAR),
      data(DATA),
      order(ORDER),
      cell_scores(CELL_SCORES),
      score_index(SCORE_INDEX),
      pair_gradient(PAIR_GRADIENT),
      hessian(Eigen::MatrixXd::Zero(ORDER == pairs::Order::hessian ? PAR.structure.d : 0,
                                    ORDER == pairs::Order::hessian ? PAR.structure.d : 0)),
      gradient(Eigen::VectorXd::Zero(PAR.structure.d)) {}

  // Split copy with zero sums.
  // @param O Worker to split.
  PairHessian(const PairHessian &O, RcppParallel::Split)
    : PairHessian(O.par, O.data, O.order, O.cell_scores, O.score_index, O.pair_gradient) {}

  // Add the pairs BEGIN to END.
  // @param BEGIN First pair.
  // @param END One past the last pair.
  void operator()(std::size_t BEGIN, std::size_t END);
  // Add the sums of another split.
  // @param O Split worker.
  void join(const PairHessian &O);
};

// Output of PairFisher. Full matrix, diagonal, diagonal blocks, or the
// product with a direction.
enum class FisherMode { matrix, diagonal, block_diagonal, matvec };

// Parameters split into diagonal blocks.
struct BlockPartition {
  // block of each parameter and its position in the block
  std::vector<int> block_id;
  std::vector<int> local_pos;
  // parameters of each block
  std::vector<std::vector<int>> members;
};

// Expected pairwise Fisher information over a set of pairs.
struct PairFisher : public RcppParallel::Worker {
  const model::Matrices &par;
  const pairs::GroupData &data;
  const std::vector<int> &pair_indices;
  const FisherMode mode;
  const Eigen::VectorXd *direction;
  const BlockPartition *partition;
  // output of the mode, the others stay empty
  Eigen::MatrixXd fisher;
  Eigen::VectorXd vector_out;
  std::vector<Eigen::MatrixXd> block_out;

  // Worker over the pairs in PAIR_INDICES.
  // @param PAR Model matrices.
  // @param DATA Group data.
  // @param PAIR_INDICES Pairs to visit.
  // @param MODE Output.
  // @param DIRECTION Direction for matvec, null otherwise.
  // @param PARTITION Blocks for block_diagonal, null otherwise.
  PairFisher(const model::Matrices &PAR, const pairs::GroupData &DATA, const std::vector<int> &PAIR_INDICES,
             const FisherMode MODE, const Eigen::VectorXd *DIRECTION = nullptr,
             const BlockPartition *PARTITION = nullptr)
    : par(PAR),
      data(DATA),
      pair_indices(PAIR_INDICES),
      mode(MODE),
      direction(DIRECTION),
      partition(PARTITION),
      fisher(Eigen::MatrixXd::Zero(MODE == FisherMode::matrix ? PAR.structure.d : 0,
                                   MODE == FisherMode::matrix ? PAR.structure.d : 0)),
      vector_out(Eigen::VectorXd::Zero((MODE == FisherMode::diagonal || MODE == FisherMode::matvec) ? PAR.structure.d : 0)) {
    if (MODE == FisherMode::block_diagonal && PARTITION) {
      block_out.reserve(PARTITION->members.size());
      for (const auto &m : PARTITION->members) {
        const int sz = static_cast<int>(m.size());
        block_out.emplace_back(Eigen::MatrixXd::Zero(sz, sz));
      }
    }
  }

  // Split copy with zero sums.
  // @param O Worker to split.
  PairFisher(const PairFisher &O, RcppParallel::Split)
    : PairFisher(O.par, O.data, O.pair_indices, O.mode, O.direction, O.partition) {}

  // Add the pairs BEGIN to END.
  // @param BEGIN First position in PAIR_INDICES.
  // @param END One past the last position.
  void operator()(std::size_t BEGIN, std::size_t END);
  // Add the sums of another split.
  // @param O Split worker.
  void join(const PairFisher &O);
};

// Pairwise and univariate scores of each unit, from the cell scores cached
// by PairHessian or from the unit rows.
struct CaseScores : public RcppParallel::Worker {
  const model::Matrices &par;
  const pairs::GroupData &data;
  const std::vector<Eigen::MatrixXd> &cell_scores;
  const std::vector<std::vector<int>> &score_index;
  const Eigen::Ref<const Eigen::MatrixXd> univariate_scores;
  const Eigen::Ref<const Eigen::VectorXd> uweights;
  Eigen::MatrixXd &scores;

  // Worker over the unit rows.
  // @param PAR Model matrices.
  // @param DATA Group data.
  // @param CELL_SCORES Local score per table cell, per pair, or empty.
  // @param SCORE_INDEX Model parameter indices, per pair.
  // @param UNIVARIATE_SCORES Model score per category, by stratum.
  // @param UWEIGHTS Unit weights of the univariate terms.
  // @param SCORES Scores, parameters by units.
  CaseScores(const model::Matrices &PAR, const pairs::GroupData &DATA,
             const std::vector<Eigen::MatrixXd> &CELL_SCORES, const std::vector<std::vector<int>> &SCORE_INDEX,
             const Eigen::Ref<const Eigen::MatrixXd> UNIVARIATE_SCORES,
             const Eigen::Ref<const Eigen::VectorXd> UWEIGHTS, Eigen::MatrixXd &SCORES)
    : par(PAR),
      data(DATA),
      cell_scores(CELL_SCORES),
      score_index(SCORE_INDEX),
      univariate_scores(UNIVARIATE_SCORES),
      uweights(UWEIGHTS),
      scores(SCORES) {}

  // Add the scores of units BEGIN to END.
  // @param BEGIN First unit.
  // @param END One past the last unit.
  void operator()(std::size_t BEGIN, std::size_t END);
};

// Saturated pairwise log-likelihood, with gradient and Hessian blocks in
// the item parameters and the pair correlations.
struct SaturatedLoglik : public RcppParallel::Worker {
  const model::Items &items;
  const pairs::GroupData &data;
  const pairs::Reduced &reduced;
  const Eigen::Ref<const Eigen::VectorXd> rho;
  const pairs::Order order;
  Eigen::MatrixXd &pattern_scores;
  // sums over the pairs. Hessian blocks item by item, item by rho, and rho
  // diagonal
  double ll = 0.0;
  Eigen::VectorXd gradient, hrr;
  Eigen::MatrixXd htt, htr;

  // Worker over all pairs.
  // @param ITEMS Item layout.
  // @param DATA Group data.
  // @param REDUCED Saturated reduced form.
  // @param RHO Pair correlations.
  // @param NITEM Number of item parameters.
  // @param ORDER Derivative order.
  // @param PATTERN_SCORES Location score per table cell, or empty.
  SaturatedLoglik(const model::Items &ITEMS, const pairs::GroupData &DATA, const pairs::Reduced &REDUCED,
                  const Eigen::Ref<const Eigen::VectorXd> RHO, const int NITEM, const pairs::Order ORDER,
                  Eigen::MatrixXd &PATTERN_SCORES)
    : items(ITEMS),
      data(DATA),
      reduced(REDUCED),
      rho(RHO),
      order(ORDER),
      pattern_scores(PATTERN_SCORES),
      gradient(Eigen::VectorXd::Zero(ORDER == pairs::Order::value ? 0 : NITEM + RHO.size())),
      hrr(Eigen::VectorXd::Zero(ORDER == pairs::Order::hessian ? RHO.size() : 0)),
      htt(Eigen::MatrixXd::Zero(ORDER == pairs::Order::hessian ? NITEM : 0,
                                ORDER == pairs::Order::hessian ? NITEM : 0)),
      htr(Eigen::MatrixXd::Zero(ORDER == pairs::Order::hessian ? NITEM : 0,
                                ORDER == pairs::Order::hessian ? RHO.size() : 0)) {}

  // Split copy with zero sums.
  // @param O Worker to split.
  SaturatedLoglik(const SaturatedLoglik &O, RcppParallel::Split)
    : items(O.items),
      data(O.data),
      reduced(O.reduced),
      rho(O.rho),
      order(O.order),
      pattern_scores(O.pattern_scores),
      gradient(Eigen::VectorXd::Zero(O.gradient.size())),
      hrr(Eigen::VectorXd::Zero(O.hrr.size())),
      htt(Eigen::MatrixXd::Zero(O.htt.rows(), O.htt.cols())),
      htr(Eigen::MatrixXd::Zero(O.htr.rows(), O.htr.cols())) {}

  // Add the pairs BEGIN to END.
  // @param BEGIN First pair.
  // @param END One past the last pair.
  void operator()(std::size_t BEGIN, std::size_t END);
  // Add the sums of another split.
  // @param O Split worker.
  void join(const SaturatedLoglik &O);
};

// Saturated scores of each unit in the item parameters and the pair
// correlations.
struct SaturatedCaseScores : public RcppParallel::Worker {
  const model::Items &items;
  const pairs::GroupData &data;
  const pairs::Reduced &reduced;
  const Eigen::Ref<const Eigen::VectorXd> rho;
  const Eigen::Ref<const Eigen::MatrixXd> pattern_scores, univariate_scores;
  const Eigen::Ref<const Eigen::VectorXd> uweights;
  Eigen::MatrixXd &score_tau, &score_rho;

  // Worker over the unit rows.
  // @param ITEMS Item layout.
  // @param DATA Group data.
  // @param REDUCED Saturated reduced form.
  // @param RHO Pair correlations.
  // @param PATTERN_SCORES Location score per table cell, from SaturatedLoglik.
  // @param UNIVARIATE_SCORES Item-parameter score per category, by stratum.
  // @param UWEIGHTS Unit weights of the univariate terms.
  // @param SCORE_TAU Item-parameter scores, by units.
  // @param SCORE_RHO Correlation scores, pairs by units.
  SaturatedCaseScores(const model::Items &ITEMS, const pairs::GroupData &DATA, const pairs::Reduced &REDUCED,
                      const Eigen::Ref<const Eigen::VectorXd> RHO,
                      const Eigen::Ref<const Eigen::MatrixXd> PATTERN_SCORES,
                      const Eigen::Ref<const Eigen::MatrixXd> UNIVARIATE_SCORES,
                      const Eigen::Ref<const Eigen::VectorXd> UWEIGHTS,
                      Eigen::MatrixXd &SCORE_TAU, Eigen::MatrixXd &SCORE_RHO)
    : items(ITEMS),
      data(DATA),
      reduced(REDUCED),
      rho(RHO),
      pattern_scores(PATTERN_SCORES),
      univariate_scores(UNIVARIATE_SCORES),
      uweights(UWEIGHTS),
      score_tau(SCORE_TAU),
      score_rho(SCORE_RHO) {}

  // Add the scores of units BEGIN to END.
  // @param BEGIN First unit.
  // @param END One past the last unit.
  void operator()(std::size_t BEGIN, std::size_t END);
};

}

#endif
