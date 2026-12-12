#ifndef MCC_SURVIVAL_LEFT_H
#define MCC_SURVIVAL_LEFT_H

#include <RcppArmadillo.h>

inline arma::colvec SurvivalLeft(const arma::colvec& survival) {
  arma::colvec left(survival.n_elem, arma::fill::ones);
  if (survival.n_elem > 1) {
    left.tail(survival.n_elem - 1) = survival.head(survival.n_elem - 1);
  }
  return left;
}

#endif
