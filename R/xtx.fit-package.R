#' xtx.fit: linear and generalized linear models on 'XtX' design matrices
#'
#' [lm_xtx()] and [glm_xtx()] fit linear and generalized linear models from
#' the products of the design matrices of 'XtX' ([XtX::design_matrix()]),
#' without forming the dense model matrix. Results match [stats::lm()] and
#' [stats::glm()] up to rounding. The same code fits data frames, design
#' matrices and remote data (DuckDB tables, Parquet files; see
#' [remote_fits]).
#'
#' The package holds everything that is about fitting: the input stage,
#' weighted least squares, GLM families as functions of columns and the
#' fits themselves. It reaches 'XtX' only through its documented, exported
#' functions: [XtX::design_matrix()], [XtX::design_matrices()], the base R methods of designs and
#' columns ([XtX::design_methods]: products, `qr()`, `with()`, row
#' subsets), [XtX::design_statistic()], [XtX::design_groups()] and
#' [XtX::quadratic_diagonal()].
#' @useDynLib xtx.fit, .registration = TRUE, .fixes = "C_"
#' @keywords internal
#' @importFrom XtX design_groups design_matrices design_matrix design_statistic quadratic_diagonal qr.coef
#' @importMethodsFrom XtX rowSums
#' @import stats
"_PACKAGE"

NULL

