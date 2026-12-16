#ifndef XF_H
#define XF_H

#include <Rinternals.h>

/* kernels.c */
SEXP xf_glm_working(SEXP, SEXP, SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP xf_poisson_dev(SEXP, SEXP, SEXP);
SEXP xf_binomial_ll(SEXP, SEXP, SEXP, SEXP);
SEXP xf_glm_state(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP xf_glm_check_sums(SEXP, SEXP, SEXP, SEXP, SEXP);
SEXP xf_malloc_mmap_threshold(SEXP);

#endif
