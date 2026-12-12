// [[Rcpp::depends(RcppArmadillo)]]
#include "MCFHistory.h"
#include "SurvivalLeft.h"

Rcpp::DataFrame ScalarMCFInfluence(
    const MCFHistory& history, const arma::vec& status, const arma::vec& weights,
    const arma::vec& event_rate, const arma::vec& hazard, const arma::vec& survival,
    const arma::vec& prop_risk, double tau, bool pointwise
) {
  const arma::uword m = history.times.n_elem;
  if (event_rate.n_elem != m || hazard.n_elem != m || survival.n_elem != m ||
      prop_risk.n_elem != m) {
    Rcpp::stop("Curve columns must match the length of the time grid.");
  }
  const arma::vec left_survival = SurvivalLeft(survival);
  arma::vec safe_risk = prop_risk;
  safe_risk.elem(arma::find(safe_risk == 0.0)).fill(arma::datum::inf);

  // An MCF value includes whole jumps up to tau. An area weights each
  // jump by the time it contributes to the integral through tau.
  arma::vec jump_multiplier;
  if (pointwise) {
    jump_multiplier = arma::conv_to<arma::vec>::from(history.times <= tau);
  } else {
    jump_multiplier = arma::clamp(tau - history.times, 0.0, arma::datum::inf);
  }
  const arma::vec a = (jump_multiplier % left_survival) / safe_risk;

  // A death affects only later recurrent jumps. Propagate the remaining
  // weighted event sum backward without dividing by 1 minus the hazard.
  arma::vec b(m);
  double remaining = 0.0;
  for (arma::uword j = m; j > 0; ) {
    --j;
    b(j) = left_survival(j) * remaining / safe_risk(j);
    remaining = jump_multiplier(j) * event_rate(j) + (1.0 - hazard(j)) * remaining;
  }
  const arma::vec event_prefix = arma::cumsum(a % event_rate);
  const arma::vec death_prefix = arma::cumsum(b % hazard);

  arma::vec influence(history.subjects.n_elem, arma::fill::zeros);
  for (arma::uword row = 0; row < status.n_elem; ++row) {
    if (status(row) == 1.0) {
      influence(history.subject_at_row(row)) += a(history.time_at_row(row)) * weights(row);
    }
  }
  for (arma::uword i = 0; i < history.subjects.n_elem; ++i) {
    const arma::uword last = history.last_at_risk(i);
    const arma::uword death = history.death_at(i);
    influence(i) -= event_prefix(last);
    if (death < m) influence(i) -= b(death);
    influence(i) += death_prefix(last);
  }
  return Rcpp::DataFrame::create(
    Rcpp::Named("idx") = history.subjects,
    Rcpp::Named("psi") = influence
  );
}

//' Calculate AUC Influence Function Contributions 
//'
//' @param event_rate Event rate. 
//' @param grid_time Times at which the (event_rate, haz, nar, surv) are
//'   evaluated.
//' @param idx Unique subject index. 
//' @param haz Hazard.
//' @param nar Number at risk.
//' @param status Status indicator for a single subject.
//' @param surv Survival. 
//' @param time Observation times for a single subject.
//' @param weights Jump weights.
//' @return Numeric variance.
//' @noRd 
// [[Rcpp::export]]
SEXP PsiAUC(
    const arma::colvec event_rate, const arma::colvec grid_time, const arma::colvec idx,
    const arma::colvec haz, const arma::colvec nar, const arma::colvec status,
    const arma::colvec surv, const double tau, const arma::colvec time,
    const arma::colvec weights
) {
  const MCFHistory history(idx, status, time, weights);
  if (history.times.n_elem != grid_time.n_elem || !arma::all(history.times == grid_time)) {
    Rcpp::stop("Unique times do not match grid times.");
  }
  return ScalarMCFInfluence(history, status, weights, event_rate, haz, surv,
                           nar / nar(0), tau, false);
}

// Calculate MCF influence contributions at the last grid time <= tau.
// [[Rcpp::export]]
SEXP PsiMCF(
    const arma::colvec idx, const arma::colvec event_rate, const arma::colvec haz,
    const arma::colvec mcf, const arma::colvec prop_risk, const arma::colvec status,
    const arma::colvec surv, const arma::colvec time, const arma::colvec weights,
    const double tau
) {
  const MCFHistory history(idx, status, time, weights);
  return ScalarMCFInfluence(history, status, weights, event_rate, haz, surv,
                           prop_risk, tau, true);
}
