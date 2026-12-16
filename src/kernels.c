/* Fused one-pass kernels of the fitting code, in memory (R/kernels.R):
   each computes, from plain double vectors, what a step of a fit needs in
   one pass, with the arithmetic of the R code it replaces, to the last
   bit. */

#include <R.h>
#include <Rinternals.h>
#include <float.h>
#include <math.h>
#include <string.h>
#include <limits.h>
#include <Rmath.h>
#ifdef __GLIBC__
#include <malloc.h>
#endif
#include "xf.h"

/* The working weights and responses of IRLS (col_irls_working() in memory),
   from the prior weights W, eta, mu, the response y, the offset off
   (length 1 or n) and the family's variance v and d mu / d eta me at mu:
   good = W > 0 & me != 0 (NA as R's & gives it), w2 = W me me / v and
   z = (eta - off) + (y - mu) / me where good (0 where not, NA where good
   is NA), and the counts of the checks of xf_irls_working() (xtx.fit), as its R code
   gives them: W > 0 and v missing, W > 0 and v == 0, W > 0 and me
   missing, good, and rows where w2 or z is not finite.  list(w2, z, counts). */
SEXP xf_glm_working(SEXP W_, SEXP eta_, SEXP mu_, SEXP y_, SEXP off_, SEXP v_, SEXP me_)
{
    R_xlen_t n = XLENGTH(eta_);
    SEXP args[6] = {W_, mu_, y_, off_, v_, me_};
    for (int a = 0; a < 6; a++) {
	R_xlen_t na = XLENGTH(args[a]);
	if (na != n && na != 1) error("internal error: lengths of the working columns");
    }
    const double *W = REAL_RO(W_), *eta = REAL_RO(eta_), *mu = REAL_RO(mu_), *y = REAL_RO(y_),
	*off = REAL_RO(off_), *v = REAL_RO(v_), *me = REAL_RO(me_);
    int sW = XLENGTH(W_) == n, smu = XLENGTH(mu_) == n, sy = XLENGTH(y_) == n,
	soff = XLENGTH(off_) == n, sv = XLENGTH(v_) == n, sme = XLENGTH(me_) == n;
    SEXP out = PROTECT(allocVector(VECSXP, 3));
    double *w2 = REAL(SET_VECTOR_ELT(out, 0, allocVector(REALSXP, n)));
    double *zz = REAL(SET_VECTOR_ELT(out, 1, allocVector(REALSXP, n)));
    double *cnt = REAL(SET_VECTOR_ELT(out, 2, allocVector(REALSXP, 5)));
    double c0 = 0, c1 = 0, c2 = 0, c3 = 0, c4 = 0;
    for (R_xlen_t i = 0; i < n; i++) {
	double Wi = W[sW ? i : 0], mei = me[sme ? i : 0], vi = v[sv ? i : 0];
	/* W > 0 and me != 0 as logicals: 1, 0 or NA */
	int wpos = ISNAN(Wi) ? NA_LOGICAL : (Wi > 0);
	int menz = ISNAN(mei) ? NA_LOGICAL : (mei != 0);
	int good = (wpos == 0 || menz == 0) ? 0 : ((wpos == NA_LOGICAL || menz == NA_LOGICAL) ? NA_LOGICAL : 1);
	/* (W > 0) & !xtx_c_notnan(v), (W > 0) & v == 0, (W > 0) & !xtx_c_notnan(me) */
	if (wpos == 1 && ISNAN(vi)) c0++;
	if (wpos == 1 && !ISNAN(vi) && vi == 0) c1++;
	if (wpos == 1 && ISNAN(mei)) c2++;
	double a, b;
	if (good == NA_LOGICAL) {
	    a = NA_REAL;
	    b = NA_REAL;
	} else if (good) {
	    c3++;
	    double t1 = Wi * mei;
	    double t2 = t1 * mei;
	    a = t2 / vi;
	    double d1 = eta[i] - off[soff ? i : 0];
	    double d2 = y[sy ? i : 0] - mu[smu ? i : 0];
	    double d3 = d2 / mei;
	    b = d1 + d3;
	} else {
	    a = 0;
	    b = 0;
	}
	w2[i] = a;
	zz[i] = b;
	if (!R_FINITE(a) || !R_FINITE(b)) c4++;
    }
    cnt[0] = c0; cnt[1] = c1; cnt[2] = c2; cnt[3] = c3; cnt[4] = c4;
    UNPROTECT(1);
    return out;
}

/* The Poisson deviance residuals of xf_glm_cf() in memory:
   y > 0 ? 2 w (y log(y / m) - (y - m)) : 2 m w, NA where y > 0 is NA
   (y, m, w of length 1 or n). */
SEXP xf_poisson_dev(SEXP y_, SEXP m_, SEXP w_)
{
    R_xlen_t ny = XLENGTH(y_), nm = XLENGTH(m_), nw = XLENGTH(w_);
    R_xlen_t n = ny > nm ? ny : nm;
    if (nw > n) n = nw;
    if ((ny != n && ny != 1) || (nm != n && nm != 1) || (nw != n && nw != 1))
	error("internal error: lengths of the deviance columns");
    const double *y = REAL_RO(y_), *m = REAL_RO(m_), *w = REAL_RO(w_);
    SEXP out = PROTECT(allocVector(REALSXP, n));
    double *o = REAL(out);
    for (R_xlen_t i = 0; i < n; i++) {
	double yi = y[ny == 1 ? 0 : i], mi = m[nm == 1 ? 0 : i], wi = w[nw == 1 ? 0 : i];
	if (ISNAN(yi)) {
	    o[i] = NA_REAL;
	} else if (yi > 0) {
	    double r = yi / mi;
	    /* R's log() */
	    double l = r > 0 ? log(r) : (r == 0 ? R_NegInf : R_NaN);
	    double a = yi * l;
	    double b = yi - mi;
	    double c = a - b;
	    double tw = 2 * wi;
	    o[i] = tw * c;
	} else {
	    double tm = 2 * mi;
	    o[i] = tm * wi;
	}
    }
    UNPROTECT(1);
    return out;
}

/* R's log() */
static double xf_rlog(double x)
{
    return x > 0 ? log(x) : (x == 0 ? R_NegInf : R_NaN);
}

/* The weighted binomial log densities of the AIC (xf_glm_final() in
   memory), with kk = round(m y), mm = round(m):
   ifelse(m > 0, w / m, 0) * (lgamma(mm + 1) - lgamma(kk + 1) -
   lgamma(mm - kk + 1) + ifelse(kk > 0, kk log(mu), 0) +
   ifelse(mm - kk > 0, (mm - kk) log(1 - mu), 0)), NA where a test is NA
   (m, y, w, mu of length 1 or n). */
SEXP xf_binomial_ll(SEXP m_, SEXP y_, SEXP w_, SEXP mu_)
{
    SEXP a[4] = {m_, y_, w_, mu_};
    R_xlen_t n = 0;
    for (int j = 0; j < 4; j++) if (XLENGTH(a[j]) > n) n = XLENGTH(a[j]);
    for (int j = 0; j < 4; j++)
	if (XLENGTH(a[j]) != n && XLENGTH(a[j]) != 1) error("internal error: lengths of the columns");
    const double *m = REAL_RO(m_), *y = REAL_RO(y_), *w = REAL_RO(w_), *mu = REAL_RO(mu_);
    int sm = XLENGTH(m_) == n, sy = XLENGTH(y_) == n, sw = XLENGTH(w_) == n, smu = XLENGTH(mu_) == n;
    SEXP out = PROTECT(allocVector(REALSXP, n));
    double *o = REAL(out);
    for (R_xlen_t i = 0; i < n; i++) {
	double mi = m[sm ? i : 0], yi = y[sy ? i : 0], wi = w[sw ? i : 0], mui = mu[smu ? i : 0];
	double my = mi * yi;
	double kk = nearbyint(my);
	double mm = nearbyint(mi);
	double f = ISNAN(mi) ? NA_REAL : (mi > 0 ? wi / mi : 0.0);
	double d = mm - kk;
	double l1 = lgammafn(mm + 1);
	double l2 = lgammafn(kk + 1);
	double l3 = lgammafn(d + 1);
	double t2 = ISNAN(kk) ? NA_REAL : (kk > 0 ? kk * xf_rlog(mui) : 0.0);
	double om = 1 - mui;
	double t3 = ISNAN(d) ? NA_REAL : (d > 0 ? d * xf_rlog(om) : 0.0);
	double s = l1 - l2;
	s = s - l3;
	s = s + t2;
	s = s + t3;
	o[i] = f * s;
    }
    UNPROTECT(1);
    return out;
}

/* The sums and counts of the checks of a GLM (xf_glm_checks()) in one pass,
   from the response y, the prior weights w, the trials nt and, for a
   two-column response, its columns a and b (else NULL), with the arithmetic
   of the R code: sums in long double, as R's sum(), where a missing value
   propagates, and counts of TRUE conditions, where a missing one is not
   counted.  The order is that of xf_glm_check_names (glm.R). */
SEXP xf_glm_check_sums(SEXP y_, SEXP w_, SEXP nt_, SEXP a_, SEXP b_)
{
    R_xlen_t n = XLENGTH(y_);
    int two = a_ != R_NilValue;
    if (XLENGTH(w_) != n || XLENGTH(nt_) != n || (two && (XLENGTH(a_) != n || XLENGTH(b_) != n)))
	error("internal error: lengths of the columns");
    const double *y = REAL_RO(y_), *w = REAL_RO(w_), *nt = REAL_RO(nt_),
	*a = two ? REAL_RO(a_) : NULL, *b = two ? REAL_RO(b_) : NULL;
    long double one = 0, sw = 0, swy = 0, slw = 0, ly = 0;
    double nz = 0, maxn = 0, nzero = 0, neg = 0, infw = 0, nonint = 0,
	out01 = 0, frac = 0, frac2 = 0, negy = 0, nonposy = 0, zeroy = 0;
    for (R_xlen_t i = 0; i < n; i++) {
	double yi = y[i], wi = w[i];
	double o = 0 * yi;
	one += o + 1;
	sw += wi;
	double wy = wi * yi;
	swy += wy;
	/* (comparisons with NaN are false, but != is true) */
	if (!ISNAN(wi) && wi != 0) nz++;
	if (wi == 0) nzero++;
	if (wi < 0) neg++;
	if (fabs(wi) == R_PosInf) infw++;
	if (nt[i] > 1) maxn++;
	if (ISNAN(wi)) slw += NA_REAL;
	else if (wi > 0) slw += log(wi);
	if (ISNAN(yi)) ly += NA_REAL;
	else if (yi > 0) {
	    double t = wi * log(yi);
	    ly += t;
	}
	if (!ISNAN(yi) && yi != nearbyint(yi)) nonint++;
	if (yi < 0 || yi > 1) out01++;
	if (fabs(wy - nearbyint(wy)) > 0.001) frac++;
	if (two && (fabs(a[i] - nearbyint(a[i])) > 0.001 || fabs(b[i] - nearbyint(b[i])) > 0.001)) frac2++;
	if (yi < 0) negy++;
	if (yi <= 0) nonposy++;
	if (yi == 0) zeroy++;
    }
    double res[] = {(double) one, nz, (double) sw, (double) swy, maxn, (double) slw, nzero, neg, infw,
		    (double) ly, nonint, out01, frac, frac2, negy, nonposy, zeroy};
    int k = sizeof(res) / sizeof(res[0]);
    SEXP out = PROTECT(allocVector(REALSXP, k));
    memcpy(REAL(out), res, sizeof(res));
    UNPROTECT(1);
    return out;
}

/* The state of an IRLS step (xf_irls()) at eta and mu in one pass, from the
   response y and the prior weights w: c(the deviance, the number of rows
   where eta or mu are not valid, the number of fitted values numerically at
   the boundary).  `codes`: the deviance (xf_glm_dev_names), the validity of
   mu (xf_glm_validmu_names), that of eta (0 any, 1 finite and not zero, 2
   finite and positive) and the boundary (0 none, 1 binomial, 2 poisson).
   The arithmetic is that of the dev.resids() of R's families and of
   xf_glm_cf(), the sum in long double as R's sum(). */
SEXP xf_glm_state(SEXP y_, SEXP mu_, SEXP w_, SEXP eta_, SEXP codes_)
{
    R_xlen_t n = XLENGTH(eta_);
    if (XLENGTH(y_) != n || XLENGTH(mu_) != n || XLENGTH(w_) != n || XLENGTH(codes_) != 4)
	error("internal error: lengths of the columns");
    const double *y = REAL_RO(y_), *mu = REAL_RO(mu_), *w = REAL_RO(w_), *eta = REAL_RO(eta_);
    const int *codes = INTEGER_RO(codes_);
    int devk = codes[0], vmu = codes[1], veta = codes[2], bnd = codes[3];
    const double beps = 10 * DBL_EPSILON;
    long double dev = 0;
    double invalid = 0, boundary = 0;
    for (R_xlen_t i = 0; i < n; i++) {
	double yi = y[i], m = mu[i], wi = w[i], e = eta[i], d = 0, r;
	switch (devk) {
	case 0: /* gaussian */
	    r = yi - m;
	    d = wi * (r * r);
	    break;
	case 1: /* binomial: R's y_log_y() */
	    d = 2 * wi * ((yi != 0 ? yi * log(yi / m) : 0) +
			  (1 - yi != 0 ? (1 - yi) * log((1 - yi) / (1 - m)) : 0));
	    break;
	case 2: /* poisson, as xf_poisson_dev() */
	    if (ISNAN(yi)) d = NA_REAL;
	    else if (yi > 0) d = 2 * wi * (yi * xf_rlog(yi / m) - (yi - m));
	    else d = 2 * m * wi;
	    break;
	case 3: /* Gamma */
	    d = -2 * wi * (log(yi == 0 ? 1 : yi / m) - (yi - m) / m);
	    break;
	case 4: /* quasi, variance mu^2 */
	    d = -2 * wi * (log((yi == 0 ? 1 : yi) / m) - (yi - m) / m);
	    if (d < 0) d = 0;
	    break;
	case 5: /* inverse gaussian */
	    r = yi - m;
	    d = wi * (r * r) / (yi * (m * m));
	    break;
	}
	dev += d;
	int ok = 1;
	if (veta == 1) ok = R_FINITE(e) && e != 0;
	else if (veta == 2) ok = R_FINITE(e) && e > 0;
	if (vmu == 1) ok = ok && R_FINITE(m) && m > 0 && m < 1;
	else if (vmu == 2) ok = ok && !ISNAN(m) && m > 0 && m < 1;
	else if (vmu == 3) ok = ok && R_FINITE(m) && m > 0;
	else if (vmu == 4) ok = ok && !ISNAN(m) && m > 0;
	if (!ok) invalid++;
	/* (comparisons with NaN are false) */
	if (bnd == 1 && (m > 1 - beps || m < beps)) boundary++;
	else if (bnd == 2 && m < beps) boundary++;
    }
    SEXP out = PROTECT(allocVector(REALSXP, 3));
    REAL(out)[0] = (double) dev;
    REAL(out)[1] = invalid;
    REAL(out)[2] = boundary;
    UNPROTECT(1);
    return out;
}

/* glibc: allocations of at least `bytes` from mmap, returned to the system
   when freed (mallopt(M_MMAP_THRESHOLD), which also stops glibc from raising
   that threshold as it does by default).  See xf_malloc_tune() (utils.R).
   TRUE when set. */
SEXP xf_malloc_mmap_threshold(SEXP bytes_)
{
#if defined(__GLIBC__) && defined(M_MMAP_THRESHOLD)
    int b = asInteger(bytes_);
    if (b == NA_INTEGER || b < 0) error("internal error: a threshold in bytes");
    return ScalarLogical(mallopt(M_MMAP_THRESHOLD, b) == 1);
#else
    (void) bytes_;
    return ScalarLogical(FALSE);
#endif
}
