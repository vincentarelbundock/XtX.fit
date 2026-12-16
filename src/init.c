#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include "xf.h"

static const R_CallMethodDef CallEntries[] = {
    {"xf_glm_working", (DL_FUNC) &xf_glm_working, 7},
    {"xf_poisson_dev", (DL_FUNC) &xf_poisson_dev, 3},
    {"xf_binomial_ll", (DL_FUNC) &xf_binomial_ll, 4},
    {"xf_glm_state", (DL_FUNC) &xf_glm_state, 5},
    {"xf_glm_check_sums", (DL_FUNC) &xf_glm_check_sums, 5},
    {"xf_malloc_mmap_threshold", (DL_FUNC) &xf_malloc_mmap_threshold, 1},
    {NULL, NULL, 0}
};

void R_init_xtx_fit(DllInfo *dll)
{
    R_registerRoutines(dll, NULL, CallEntries, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
}
