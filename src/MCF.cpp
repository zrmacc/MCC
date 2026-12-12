// [[Rcpp::depends(RcppArmadillo)]]
#include <RcppArmadillo.h>
#include <cmath>
#include <unordered_map>
#include "SubjectRiskEnd.h"
#include "SurvivalLeft.h"

// For debugging: Rcpp::Rcout << << std::endl; 

// ----------------------------------------------------------------------------

// Differentiate the empirical survival product and MCF sum directly. The
// survival derivative is updated after the recurrent increment at each time.
// This retains all empirical jump terms without division by 1 - haz, including
// when the final death exhausts its risk set.
static arma::colvec MCFDerivativePath(
    const arma::colvec& event,
    const arma::colvec& death,
    const arma::colvec& risk,
    const arma::colvec& event_rate,
    const arma::colvec& haz,
    const arma::colvec& surv_left,
    const arma::colvec& prop_risk
) {
  arma::colvec psi(event.n_elem);
  double survival_derivative = 0.0;
  double mcf_derivative = 0.0;
  for (arma::uword j = 0; j < event.n_elem; ++j) {
    const double rate_derivative = (event(j) - risk(j) * event_rate(j)) / prop_risk(j);
    const double hazard_derivative = (death(j) - risk(j) * haz(j)) / prop_risk(j);
    mcf_derivative += surv_left(j) * rate_derivative + event_rate(j) * survival_derivative;
    psi(j) = mcf_derivative;
    survival_derivative = (1.0 - haz(j)) * survival_derivative - surv_left(j) * hazard_derivative;
  }
  return psi;
}

// Calculate Variance of MCF
// 
// @param idx Unique subject index. 
// @param event_rate Event rate. 
// @param haz Hazard.
// @param mcf Mean cumulative function.
// @param prop_risk Proportion at risk.
// @param status Status indicators.
// @param surv Survival. 
// @param time Observation times.
// @param weights Jump weights.
// @return Numeric vector of estimated variances at each distinct time.
arma::colvec VarMCF(
    const arma::colvec idx,
    const arma::colvec event_rate,
    const arma::colvec haz,
    const arma::colvec mcf,
    const arma::colvec prop_risk,
    const arma::colvec status,
    const arma::colvec surv, 
    const arma::colvec time,
    const arma::colvec weights
){
  
  // Subjects.
  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();
  
  // Unique times.
  const arma::colvec unique_times = arma::unique(time);
  const int n_times = unique_times.size();
  
  // Variance vector.
  arma::colvec var = arma::zeros(n_times);

  // Left-continuous versions for integration.
  const arma::colvec surv_left = SurvivalLeft(surv);

  // Safe version of proportion at risk:
  // Summand is set to zero where proportion at risk is zero.
  arma::colvec prop_risk_safe = prop_risk;
  prop_risk_safe.elem(arma::find(prop_risk_safe == 0.0)).fill(arma::datum::inf);

  // Time -> index map.
  std::unordered_map<double, arma::uword> time_pos;
  time_pos.reserve(static_cast<size_t>(n_times));
  for (arma::uword j = 0; j < static_cast<arma::uword>(n_times); ++j) {
    time_pos.emplace(unique_times(j), j);
  }

  // Initialize.
  arma::colvec event(n_times);
  arma::colvec death(n_times);
  arma::colvec ind_risk(n_times);
  
  // Loop over subjects.
  for(int i=0; i<n; i++) {

    // Zero event, death, and ind_risk.
    event.zeros();
    death.zeros();
    ind_risk.zeros();
    
    // Current subject.
    const double key = unique_idx(i);
    const arma::uvec indices = arma::find(idx == key);
    
    // Subject's time and status.
    const arma::colvec subj_time = time.elem(indices);
    const arma::colvec subj_status = status.elem(indices);
    const arma::colvec subj_weight = weights.elem(indices);
    
    // Find index for last time the subject was at risk.
    const double t_last = SubjectRiskEnd(subj_time, subj_status, unique_times(n_times - 1));
    const arma::uword j_star = time_pos[t_last];
    ind_risk.subvec(0, j_star).ones();

    // Find positions of subject's events.
    for (arma::uword r = 0; r < subj_status.n_elem; ++r) {
      if (subj_status(r) == 1.0) {
        const arma::uword k = time_pos[subj_time(r)];
        event(k) += subj_weight(r);
      }
    }

    // Set death, if present.
    for (arma::uword r = 0; r < subj_status.n_elem; ++r) {
      if (subj_status(r) == 2.0) {
        const arma::uword k = time_pos[subj_time(r)];
        death(k) = 1.0;
        break;
      }
    }
    
    const arma::colvec psi = MCFDerivativePath(
      event, death, ind_risk, event_rate, haz, surv_left, prop_risk_safe);
      
      // Variance contribution.
      var += (psi % psi) / n;
  }

  return var;
}


// ----------------------------------------------------------------------------

//' Calculate MCF Influence Function Contributions at Truncation Time
//'
//' Returns the influence function for the mean cumulative function (MCF) at
//' the single time point tau. One row per subject. The variance of the MCF at
//' tau is (1/n^2) * sum_i psi_i^2.
//'
//' @param idx Unique subject index.
//' @param event_rate Event rate (weighted).
//' @param haz Hazard (of death).
//' @param mcf Mean cumulative function.
//' @param prop_risk Proportion at risk.
//' @param status Status indicators.
//' @param surv Survival.
//' @param time Observation times.
//' @param weights Jump weights.
//' @param tau Truncation time; influence at largest grid time <= tau.
//' @return Data.frame with columns idx, psi (one row per subject).
//' @noRd
// [[Rcpp::export]]
SEXP PsiMCF(
    const arma::colvec idx,
    const arma::colvec event_rate,
    const arma::colvec haz,
    const arma::colvec mcf,
    const arma::colvec prop_risk,
    const arma::colvec status,
    const arma::colvec surv,
    const arma::colvec time,
    const arma::colvec weights,
    const double tau
) {

  const arma::colvec unique_idx = arma::unique(idx);
  const int n = unique_idx.size();

  const arma::colvec unique_times = arma::unique(time);
  const int n_times = unique_times.size();

  arma::uword j_eff = 0;
  for (arma::uword j = 0; j < static_cast<arma::uword>(n_times); ++j) {
    if (unique_times(j) <= tau) {
      j_eff = j;
    }
  }

  const arma::colvec surv_left = SurvivalLeft(surv);

  arma::colvec prop_risk_safe = prop_risk;
  prop_risk_safe.elem(arma::find(prop_risk_safe == 0.0)).fill(arma::datum::inf);

  std::unordered_map<double, arma::uword> time_pos;
  time_pos.reserve(static_cast<size_t>(n_times));
  for (arma::uword j = 0; j < static_cast<arma::uword>(n_times); ++j) {
    time_pos.emplace(unique_times(j), j);
  }

  arma::colvec idx_out(n);
  arma::colvec psi_out(n);

  arma::colvec event(n_times);
  arma::colvec death(n_times);
  arma::colvec ind_risk(n_times);

  for (int i = 0; i < n; ++i) {

    event.zeros();
    death.zeros();
    ind_risk.zeros();

    const double key = unique_idx(i);
    const arma::uvec indices = arma::find(idx == key);

    const arma::colvec subj_time = time.elem(indices);
    const arma::colvec subj_status = status.elem(indices);
    const arma::colvec subj_weight = weights.elem(indices);

    const double t_last = SubjectRiskEnd(subj_time, subj_status, unique_times(n_times - 1));
    const arma::uword j_star = time_pos[t_last];
    ind_risk.subvec(0, j_star).ones();

    for (arma::uword r = 0; r < subj_status.n_elem; ++r) {
      if (subj_status(r) == 1.0) {
        const arma::uword k = time_pos[subj_time(r)];
        event(k) += subj_weight(r);
      }
    }

    for (arma::uword r = 0; r < subj_status.n_elem; ++r) {
      if (subj_status(r) == 2.0) {
        const arma::uword k = time_pos[subj_time(r)];
        death(k) = 1.0;
        break;
      }
    }

    const arma::colvec psi = MCFDerivativePath(
      event, death, ind_risk, event_rate, haz, surv_left, prop_risk_safe);

    idx_out(i) = key;
    psi_out(i) = tau < unique_times(0) ? 0.0 : psi(j_eff);
  }

  return Rcpp::DataFrame::create(
    Rcpp::Named("idx") = idx_out,
    Rcpp::Named("psi") = psi_out
  );
}


// ----------------------------------------------------------------------------

//' Calculate Mean Cumulative Function
//' 
//' Tabulates the mean cumulative function. See equation 2.1 of 
//'  <doi:10.1111/j.0006-341X.2000.00554.x>.
//'  
//' @param idx Unique subject index. 
//' @param status Status, coded as 0 for censoring, 1 for event, 2 for death. 
//' @param time Observation time.
//' @param weights Jump weights.
//' @param calc_var Calculate variance of the MCF?
//' @return Data.frame with these columns:
//' \itemize{
//'    \item `times`, distinct observation times.
//'    \item `censor`, number of censorings.
//'    \item `death`, number of deaths.
//'    \item `event`, number of events.
//'    \item `haz`, instantaneous hazard (of death).
//'    \item `surv`, survival probability.
//'    \item `event_rate`, instantaneous event rate.
//'    \item `mcf`, mean cumulative function. 
//'    \item `se_mcf`, standard error of the MCF.
//' }
//' @noRd
// [[Rcpp::export]]
SEXP CalcMCFCpp(
	const arma::colvec idx,
	const arma::colvec status,
	const arma::colvec time,
	const arma::colvec weights,
	const bool calc_var = true
){

  if (idx.is_empty() || status.n_elem != idx.n_elem || time.n_elem != idx.n_elem ||
      weights.n_elem != idx.n_elem) {
    Rcpp::stop("Supply non-empty history vectors of equal length.");
  }
  std::unordered_map<double, double> terminal_times;
  for (arma::uword row = 0; row < idx.n_elem; ++row) {
    if (!std::isfinite(idx(row)) || !std::isfinite(time(row)) || time(row) < 0.0 ||
        !std::isfinite(weights(row))) {
      Rcpp::stop("Subject indices and weights must be finite and times must be finite and non-negative.");
    }
    if (status(row) != 0.0 && status(row) != 1.0 && status(row) != 2.0) {
      Rcpp::stop("Status must be coded as 0 (censoring), 1 (event), or 2 (death).");
    }
    if (status(row) != 1.0 && !terminal_times.emplace(idx(row), time(row)).second) {
      Rcpp::stop("A subject has multiple observation terminating events.");
    }
  }
  for (arma::uword row = 0; row < idx.n_elem; ++row) {
    const auto terminal = terminal_times.find(idx(row));
    if (terminal != terminal_times.end() && time(row) > terminal->second) {
      Rcpp::stop("A subject has an event after the observation terminating time.");
    }
  }

	// Tabulte the number of censorings, events, and deaths,
	// at each unique event time.

	// Subjects.
	const arma::colvec unique_idx = arma::unique(idx);
	const int n = unique_idx.size();

	// Unique times.
	const arma::colvec unique_times = arma::unique(time);
	const int n_times = unique_times.size();

	// Censoring, death, event, and NAR counts:
	// Length = number of unique times.
	arma::colvec censor(n_times);
	arma::colvec death(n_times);
	arma::colvec event(n_times);
	arma::colvec event_weighted(n_times);
	arma::colvec nar(n_times);

	// Loop over unique times.
	double current_nar = n;
	for(int i=0; i<n_times; i++) {

		// Store initial number at risk.
		nar(i) = current_nar;

		// Logical vector of indices for the current event time.
		arma::uvec indices = arma::find(time == unique_times(i));

    // Get status and weights at the indices.
    arma::vec current_status = status.elem(indices);
    arma::vec current_weights = weights.elem(indices);

		// Count occurrences of each event type.
    int n_zeros = arma::accu(current_status == 0.0);
    int n_ones = arma::accu(current_status == 1.0);
    int n_twos = arma::accu(current_status == 2.0);

    // Store event types.
    censor(i) = n_zeros;
    event(i) = n_ones;
    death(i) = n_twos;

    // Store weighted event sum.
    event_weighted(i) = arma::accu(current_weights % (current_status == 1.0));

		// Update NAR.
		current_nar -= n_zeros + n_twos;
	}

	// Hazard (of death).
	const arma::colvec haz = death / nar;

	// Survival probability.
	const arma::colvec surv = arma::cumprod(1 - haz);

	// Left continuous version of survival function.
	const arma::colvec surv_left = SurvivalLeft(surv);

	// Event rate.
	const arma::colvec event_rate = event / nar;

	// Weighted event rate.
	const arma::colvec weighted_event_rate = event_weighted / nar;

	// Mean cumulative function.
	const arma::colvec mcf = arma::cumsum(surv_left % weighted_event_rate);

	// Proportion at risk.
	const arma::colvec prop_risk = nar / nar(0);

	// Variance vector.
	arma::colvec var = arma::zeros(n_times);

	// Calculate variance.
	if (calc_var) {

		var = VarMCF(idx, weighted_event_rate, haz, mcf, 
			prop_risk, status, surv, time, weights);

	}

	// Standard error
	const arma::colvec se = arma::sqrt(var / n);

	// Output.
	return Rcpp::DataFrame::create(
		Rcpp::Named("time")=unique_times,
		Rcpp::Named("censor")=censor,
		Rcpp::Named("death")=death,
		Rcpp::Named("events")=event,
		Rcpp::Named("nar")=nar,
		Rcpp::Named("haz")=haz,
		Rcpp::Named("surv")=surv,
		Rcpp::Named("event_rate")=event_rate,
		Rcpp::Named("weighted_event_rate")=weighted_event_rate,
		Rcpp::Named("mcf")=mcf,
		Rcpp::Named("var_mcf")=var,
		Rcpp::Named("se_mcf")=se
	);

}
