#ifndef MCC_SUBJECT_RISK_END_H
#define MCC_SUBJECT_RISK_END_H

#include <RcppArmadillo.h>

// The tabulation removes a subject only at a terminal row. With no such row,
// the subject remains at risk through the end of the grid.
inline double SubjectRiskEnd(const arma::colvec& time, const arma::colvec& status,
                             double grid_end) {
  for (arma::uword row = 0; row < status.n_elem; ++row) {
    if (status(row) == 0.0 || status(row) == 2.0) {
      return time(row);
    }
  }
  return grid_end;
}

#endif
