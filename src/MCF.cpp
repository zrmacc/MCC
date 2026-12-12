// [[Rcpp::depends(RcppArmadillo)]]
#include "MCFHistory.h"
#include "SurvivalLeft.h"
#include <vector>

namespace {

arma::vec CurveVariance(const MCFHistory& history, const arma::vec& status,
                        const arma::vec& weights, const arma::vec& event_rate,
                        const arma::vec& hazard, const arma::vec& left_survival,
                        const arma::vec& at_risk) {
  const arma::uword n = history.subjects.n_elem;
  const arma::uword m = history.times.n_elem;
  std::vector<std::vector<arma::uword>> event_rows(n);
  for (arma::uword row = 0; row < status.n_elem; ++row) {
    if (status(row) == 1.0) event_rows[history.subject_at_row(row)].push_back(row);
  }

  arma::vec variance(m, arma::fill::zeros);
  arma::vec events(m, arma::fill::zeros);
  const arma::vec prop_risk = at_risk / n;
  for (arma::uword i = 0; i < n; ++i) {
    for (const auto row : event_rows[i]) {
      events(history.time_at_row(row)) += weights(row);
    }

    // Recurrent jumps use survival before the terminal jump at the same time.
    double survival_derivative = 0.0;
    double mcf_derivative = 0.0;
    for (arma::uword j = 0; j < m; ++j) {
      const double risk = j <= history.last_at_risk(i);
      const double death = j == history.death_at(i);
      const double event_derivative = (events(j) - risk * event_rate(j)) / prop_risk(j);
      const double hazard_derivative = (death - risk * hazard(j)) / prop_risk(j);
      mcf_derivative += left_survival(j) * event_derivative +
        event_rate(j) * survival_derivative;
      variance(j) += mcf_derivative * mcf_derivative / n;
      survival_derivative = (1.0 - hazard(j)) * survival_derivative -
        left_survival(j) * hazard_derivative;
    }
    for (const auto row : event_rows[i]) events(history.time_at_row(row)) = 0.0;
  }
  return variance;
}

struct MCFCurve {
  const MCFHistory& history;
  arma::vec censor, death, events, weighted_events, at_risk, hazard, survival;
  arma::vec event_rate, weighted_event_rate, mcf, variance;

  MCFCurve(const MCFHistory& history, const arma::vec& status,
           const arma::vec& weights, bool calc_var) : history(history) {
    const arma::uword n = history.subjects.n_elem;
    const arma::uword m = history.times.n_elem;
    censor.zeros(m);
    death.zeros(m);
    events.zeros(m);
    weighted_events.zeros(m);
    for (arma::uword row = 0; row < status.n_elem; ++row) {
      const arma::uword j = history.time_at_row(row);
      if (status(row) == 1.0) {
        ++events(j);
        weighted_events(j) += weights(row);
      } else if (status(row) == 0.0) {
        ++censor(j);
      } else {
        ++death(j);
      }
    }
    at_risk.set_size(m);
    double remaining = n;
    for (arma::uword j = 0; j < m; ++j) {
      at_risk(j) = remaining;
      remaining -= censor(j) + death(j);
    }

    hazard = death / at_risk;
    survival = arma::cumprod(1.0 - hazard);
    const arma::vec left_survival = SurvivalLeft(survival);
    event_rate = events / at_risk;
    weighted_event_rate = weighted_events / at_risk;
    mcf = arma::cumsum(left_survival % weighted_event_rate);
    variance.zeros(m);
    if (calc_var) {
      variance = CurveVariance(history, status, weights, weighted_event_rate,
                               hazard, left_survival, at_risk);
    }
  }

  Rcpp::DataFrame as_data_frame() const {
    const arma::vec se = arma::sqrt(variance / history.subjects.n_elem);
    return Rcpp::DataFrame::create(
      Rcpp::Named("time") = history.times,
      Rcpp::Named("censor") = censor,
      Rcpp::Named("death") = death,
      Rcpp::Named("events") = events,
      Rcpp::Named("nar") = at_risk,
      Rcpp::Named("haz") = hazard,
      Rcpp::Named("surv") = survival,
      Rcpp::Named("event_rate") = event_rate,
      Rcpp::Named("weighted_event_rate") = weighted_event_rate,
      Rcpp::Named("mcf") = mcf,
      Rcpp::Named("var_mcf") = variance,
      Rcpp::Named("se_mcf") = se
    );
  }
};

} // namespace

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
    const arma::colvec idx, const arma::colvec status, const arma::colvec time,
    const arma::colvec weights, const bool calc_var = true
) {
  const MCFHistory history(idx, status, time, weights);
  return MCFCurve(history, status, weights, calc_var).as_data_frame();
}

// Tabulate the curve and compute a scalar influence function using the same index.
// [[Rcpp::export]]
Rcpp::List FitMCFCpp(
    const arma::vec& idx, const arma::vec& status, const arma::vec& time,
    const arma::vec& weights, double tau, bool pointwise, bool calc_var
) {
  const MCFHistory history(idx, status, time, weights);
  const MCFCurve curve(history, status, weights, calc_var);
  const Rcpp::DataFrame psi = ScalarMCFInfluence(
    history, status, weights, curve.weighted_event_rate, curve.hazard, curve.survival,
    curve.at_risk / history.subjects.n_elem, tau, pointwise);
  return Rcpp::List::create(Rcpp::Named("mcf") = curve.as_data_frame(),
                            Rcpp::Named("psi") = psi);
}
