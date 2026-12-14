## Argument checks of lm_xtx() and glm_xtx(), on every path (a design
## matrix, a formula), in one order:
##
##  1. how the fit is called: with a design, no `data`, `subset`,
##     `na.action`, `contrasts` or unknown arguments; with a formula, no
##     `y` (xf_check_call());
##  2. with a formula, `na.action` (xf_check_na());
##  3. the options of the fit (xf_check_fit_args()): `tol`, `model`.
##
## The checks of the data (response, weights, offset: xf_check(),
## xf_glm_checks()) are not here: they are sums over the rows, computed in
## the same pass (remotely, the same query) as the sums the fit needs.

## Is the first argument of a fit a design matrix (its response is then
## `y`)? A remote design is not fitted directly: its data and a formula are.
xf_is_design <- function(formula) {
    if (inherits(formula, "xtx_remote"))
        stop("A remote design is not fitted directly: give a formula and the remote data, as in ",
             "lm_xtx(y ~ x, con, table = \"t\").", call. = FALSE)
    inherits(formula, "xtx_matrix")
}

## Step 1. `design`: whether the first argument is a design; `given`: which
## arguments that apply only to a formula were given (a named logical);
## `y` the response argument; `...` the unknown arguments, unevaluated.
xf_check_call <- function(design, given, y, ...) {
    if (!design) {
        if (!is.null(y)) stop("`y` applies only when the first argument is a design matrix.", call. = FALSE)
        return(invisible())
    }
    if (any(given))
        stop("With a design matrix, give the response as `y`; ",
             xf_and(sprintf("`%s`", names(given))), " do not apply.", call. = FALSE)
    if (...length()) stop("Unknown arguments: ", paste(...names(), collapse = ", "), call. = FALSE)
    invisible()
}

## "a, b and c"
xf_and <- function(x) {
    if (length(x) < 2L) return(x)
    paste(paste(x[-length(x)], collapse = ", "), "and", x[length(x)])
}

## Step 2. `na.action`, given with a formula: na.omit, na.exclude, na.fail
## or, for a linear model (`glm = FALSE`), na.pass (na_action.R).
xf_check_na <- function(na.action, glm = FALSE) {
    xf_na_kind(na.action, c("omit", "exclude", "fail", if (!glm) "pass"))
    invisible()
}

## Step 3. `tol`: NULL for a GLM (its tolerance comes from `control`).
xf_check_fit_args <- function(model, tol = NULL) {
    if (!is.null(tol)) checkmate::assert_number(tol, lower = 0, finite = TRUE)
    checkmate::assert_flag(model)
    invisible()
}
