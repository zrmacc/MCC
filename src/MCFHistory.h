#ifndef MCC_MCF_HISTORY_H
#define MCC_MCF_HISTORY_H

#include <RcppArmadillo.h>
#include <cmath>
#include <unordered_map>

struct MCFHistory {
  arma::vec subjects;
  arma::vec times;
  arma::uvec subject_at_row;
  arma::uvec time_at_row;
  arma::uvec last_at_risk;
  arma::uvec death_at;

  MCFHistory(const arma::vec& idx, const arma::vec& status,
             const arma::vec& time, const arma::vec& weights) {
    const arma::uword rows = idx.n_elem;
    if (rows == 0 || status.n_elem != rows || time.n_elem != rows ||
        weights.n_elem != rows) {
      Rcpp::stop("Supply non-empty history vectors of equal length.");
    }
    for (arma::uword row = 0; row < rows; ++row) {
      if (!std::isfinite(idx(row)) || !std::isfinite(time(row)) ||
          time(row) < 0.0 || !std::isfinite(weights(row))) {
        Rcpp::stop("Subject indices and weights must be finite and times must be finite and non-negative.");
      }
      if (status(row) != 0.0 && status(row) != 1.0 && status(row) != 2.0) {
        Rcpp::stop("Status must be coded as 0 (censoring), 1 (event), or 2 (death).");
      }
    }

    subjects = arma::unique(idx);
    times = arma::unique(time);
    std::unordered_map<double, arma::uword> subject_position;
    std::unordered_map<double, arma::uword> time_position;
    subject_position.reserve(subjects.n_elem);
    time_position.reserve(times.n_elem);
    for (arma::uword i = 0; i < subjects.n_elem; ++i) {
      subject_position.emplace(subjects(i), i);
    }
    for (arma::uword j = 0; j < times.n_elem; ++j) {
      time_position.emplace(times(j), j);
    }

    subject_at_row.set_size(rows);
    time_at_row.set_size(rows);
    // Subjects without a terminal row stay at risk through the final time.
    // An index equal to the size of the grid indicates no recorded exit.
    const arma::uword no_exit = times.n_elem;
    last_at_risk.set_size(subjects.n_elem);
    last_at_risk.fill(no_exit);
    death_at = last_at_risk;
    for (arma::uword row = 0; row < rows; ++row) {
      const arma::uword i = subject_position.at(idx(row));
      const arma::uword j = time_position.at(time(row));
      subject_at_row(row) = i;
      time_at_row(row) = j;
      if (status(row) != 1.0) {
        if (last_at_risk(i) != no_exit) {
          Rcpp::stop("A subject has multiple observation terminating events.");
        }
        last_at_risk(i) = j;
        if (status(row) == 2.0) death_at(i) = j;
      }
    }
    for (arma::uword row = 0; row < rows; ++row) {
      if (time_at_row(row) > last_at_risk(subject_at_row(row))) {
        Rcpp::stop("A subject has an event after the observation terminating time.");
      }
    }
    last_at_risk.elem(arma::find(last_at_risk == no_exit)).fill(no_exit - 1);
  }
};

Rcpp::DataFrame ScalarMCFInfluence(
    const MCFHistory& history, const arma::vec& status, const arma::vec& weights,
    const arma::vec& event_rate, const arma::vec& hazard, const arma::vec& survival,
    const arma::vec& prop_risk, double tau, bool pointwise);

#endif
