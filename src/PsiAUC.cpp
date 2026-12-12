// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <unordered_map>
#include "SubjectRiskEnd.h"
#include "SurvivalLeft.h"

// For debugging: Rcpp::Rcout << << std::endl; 

// ----------------------------------------------------------------------------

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
    const arma::colvec event_rate,
    const arma::colvec grid_time,
    const arma::colvec idx,
    const arma::colvec haz,
    const arma::colvec nar,
    const arma::colvec status,
    const arma::colvec surv,
    const double tau,
    const arma::colvec time,
    const arma::colvec weights
){

  // Unique times.
  const arma::colvec unique_times = arma::unique(time);

  // Confirm that all unique values of time are present in grid_time.
  if (unique_times.n_elem != grid_time.n_elem || !arma::all(unique_times == grid_time)) {
    Rcpp::stop("Unique times do not match grid times.");
  }

  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();

  // Left continuous survival function.
  const arma::colvec surv_left = SurvivalLeft(surv);

  // Proportion at risk.
  const arma::colvec prop_risk = nar / nar(0);

  // Safe version of proportion at risk:
  // Summand is set to zero where proportion at risk is zero.
  arma::colvec prop_risk_safe = prop_risk;
  prop_risk_safe.elem(arma::find(prop_risk_safe == 0.0)).fill(arma::datum::inf);

  // Clamp temporal difference at zero.
  arma::colvec w = tau - grid_time;
  w = arma::clamp(w, 0.0, arma::datum::inf);

  // a_k = w_k * surv_left_k / prop_risk_k
  arma::colvec a = (w % surv_left) / prop_risk_safe;

  // Backward derivative of the survival product. At k, future is the
  // remaining weighted event sum per unit survival AFTER the death jump.
  // Thus b equals the strict-future increment divided by y_k(1 - haz_k)
  // whenever haz_k < 1, but stays well-defined at an exhausted risk set.
  arma::colvec b(grid_time.n_elem);
  double future = 0.0;
  for (arma::uword k = grid_time.n_elem; k > 0; ) {
    --k;
    b(k) = surv_left(k) * future / prop_risk_safe(k);
    future = w(k) * event_rate(k) + (1.0 - haz(k)) * future;
  }

  // Prefix sums:
  // pref_a[k] = sum_{m<=k} a_m * rate_m.
  arma::colvec pref_a = arma::cumsum(a % event_rate);
  // pref_b[k] = sum_{m<=k} b_m * haz_m.
  arma::colvec pref_b = arma::cumsum(b % haz);

  // Time -> index map.
  const int n_times = grid_time.size();
  std::unordered_map<double, arma::uword> time_pos;
  time_pos.reserve(n_times);
  for (arma::uword j = 0; j < n_times; ++j) {
    time_pos.emplace(grid_time(j), j);
  }

  // Allocate output structures. 
  arma::colvec id = arma::zeros(n);
  arma::colvec influence = arma::zeros(n);

  // Loop over subjects.
  for (int i = 0; i < n; ++i) {

    // Current subject.
    const double key = unique_idx(i);
    const arma::uvec indices = arma::find(idx == key);

    // Subject data.
    const arma::colvec subj_time = time.elem(indices);
    const arma::colvec subj_status = status.elem(indices);
    const arma::colvec subj_weight = weights.elem(indices);

    const double t_last = SubjectRiskEnd(subj_time, subj_status, grid_time(n_times - 1));
    const arma::uword j_star = time_pos[t_last];

    // Sum contributions at the subject's event rows: sum a[k] * weight_k.
    double sum_events = 0.0;
    for (arma::uword r = 0; r < subj_status.n_elem; ++r) {
      if (subj_status(r) == 1.0) {
        arma::uword k = time_pos[subj_time(r)];
        sum_events += a(k) * subj_weight(r);
      }
    }

    // Death jump term: - b[k_death] if the subject dies; 0 otherwise.
    double death_jump = 0.0;
    for (arma::uword r = 0; r < subj_status.n_elem; ++r) {
      if (subj_status(r) == 2.0) {
        arma::uword k = time_pos[subj_time(r)];
        death_jump = b(k);
        break;
      }
    }

    // Influence.
    double psi_i = sum_events - pref_a(j_star) - death_jump + pref_b(j_star);

    // Store.
    id[i] = key;
    influence[i] = psi_i;
  }

	// Output.
	return Rcpp::DataFrame::create(
		Rcpp::Named("idx")=id,
		Rcpp::Named("psi")=influence
	);
}
