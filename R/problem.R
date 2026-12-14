## The input stage of the fits (xf_problem()): a formula and a data frame
## or remote data, or a design matrix, turned into the design of the rows
## used and the response, weights and offset as columns over them (vectors
## in memory; remote columns of 'XtX' remotely), with one code path for
## linear models and GLMs.

## xf_problem() turns the arguments of a fit into the design of the rows
## used and the columns of those rows:
##  * a formula and a data frame: a model frame, as lm() and glm() build it
##    (`subset`, `weights`, `na.action` and `offset` of the call evaluated
##    as model.frame() evaluates them);
##  * a formula and remote data (a DuckDB connection, with `table` in
##    `dots`, or Parquet paths): a remote design of the rows where no model
##    variable, response, weight or offset is missing (and where `subset` is
##    TRUE), with the response, weights and offset as remote columns
##    (with() of 'XtX': SQL, or evaluated in R into a temporary table);
##  * a design matrix, with `y`, `weights` and `offset` vectors (taken from
##    `frame`).
##
## Arguments: `call`, the matched call of the fit (`weights`, `offset`,
## `subset` and `na.action` are taken from it, unevaluated); `env`, the
## environment of the call; `formula`, a model formula or a design matrix;
## `data`, a data frame, remote data or NULL; `contrasts`, as in
## model.matrix(); `dots`, the arguments of remote data given in `...` of
## the fit (xf_remote_keys; other names are an error); `family`, NULL for a
## linear model (a numeric response) or a xf_column_family() (the response
## is then taken as glm() takes it); `frame`, the fit's own environment,
## from which the vectors given with a design matrix are taken.
##
## Returns a list: `x` (the design of the rows used), `cols` (the columns of
## the rows: the response `y`, the weights `w` and the offset `off`, or NULL;
## with `family`, as glm()'s `initialize` sees them, xf_glm_cols(): also the
## trials `n`, the columns `a` and `b` of a two-column response, the
## response as given `y0` and the flags `cbind` and `weighted`), `frame`
## (the model frame, in memory), `na.action`, `nall` (the number of rows
## used), `terms`, `formula`, `contrasts`, `xlevels`, `env` (the formula's
## environment), `intercept`, `offset_call` (the `offset` argument as
## given) and `design` (whether the first argument was a design matrix).
xf_problem <- function(call, env, formula, data = NULL, contrasts = NULL, dots = list(), family = NULL,
                       frame = NULL) {
    design <- inherits(formula, "xtx_matrix")
    P <- if (design) {
        xf_problem_design(formula, xf_frame_arg(call, frame, "y"), xf_frame_arg(call, frame, "weights"),
                          xf_frame_arg(call, frame, "offset"), family)
    } else if (xf_is_remote_data(data)) {
        xf_malloc_tune()
        xf_problem_remote(call, env, formula, data, contrasts, dots, family)
    } else {
        if (length(dots)) stop("Unknown arguments: ", paste(names(dots), collapse = ", "), call. = FALSE)
        xf_problem_memory(call, env, contrasts, family)
    }
    P$design <- design
    if (!design) P$offset_call <- call$offset
    r <- xf_response(P$response, family)
    P$cols <- if (is.null(family)) {
        list(y = r$y, w = P$w, off = P$off)
    } else {
        xf_glm_cols(r$y, r$a, r$b, P$w %||% xf_const(P$x, 1), P$off, family, r$cbind, weighted = !is.null(P$w))
    }
    P[c("response", "w", "off")] <- NULL
    ## (on a design no rows are dropped: missing values are errors)
    if (design && !is.null(family)) xf_glm_check_design(P$cols)
    P
}

## In memory: the model frame, its terms, response (as in the frame: a
## vector, factor or matrix), weights, offset (offset() terms and the
## `offset` argument) and the design (with the frame's predvars).
xf_problem_memory <- function(call, env, contrasts, family) {
    mf <- call[c(1L, match(c("formula", "data", "subset", "weights", "na.action", "offset"), names(call), 0L))]
    mf$drop.unused.levels <- TRUE
    mf[[1L]] <- quote(stats::model.frame)
    mf <- eval(mf, env)
    mt <- attr(mf, "terms")
    if (attr(mt, "response") == 0L) stop("The formula has no response.", call. = FALSE)
    resp <- xf_response_memory(mf[[1L]])
    if (is.null(family)) xf_response_check(resp, NULL)
    w <- as.vector(stats::model.weights(mf))
    if (!is.null(w) && !is.numeric(w)) stop("'weights' must be a numeric vector", call. = FALSE)
    if (!is.null(w) && length(w) != nrow(mf)) stop(xf_scale_length_msg(nrow(mf)), call. = FALSE)
    off <- as.vector(stats::model.offset(mf))
    if (!is.null(off)) xf_offset_length(length(off), nrow(mf))
    ## (doubles: what the kernels read without a copy)
    if (!is.null(w) && !is.double(w)) w <- as.double(w)
    if (!is.null(off) && !is.double(off)) off <- as.double(off)
    X <- design_matrix(mt, mf, contrasts.arg = contrasts)
    list(x = X, response = resp, w = w, off = off, frame = mf, na.action = attr(mf, "na.action"),
         nall = nrow(mf), terms = mt, formula = stats::formula(mt), contrasts = xf_contrasts(X),
         xlevels = stats::.getXlevels(mt, mf), env = environment(mt), intercept = attr(mt, "intercept") > 0L)
}

## The contrasts of a design, as attr(model.matrix(), "contrasts") (from the
## dense matrix of its first row).
xf_contrasts <- function(X) {
    if (nrow(X) == 0L) return(NULL)
    attr(as.matrix(X[1L, ]), "contrasts")
}

xf_scale_length_msg <- function(n) {
    sprintf("A design matrix can only be scaled by a number or a numeric vector of length %d (one value per row).", n)
}

## Remotely: the remote design of the right-hand side of the formula, on
## the rows where the model variables (XtX::design_matrix() drops the
## others), the response, weights and offsets are present and where
## `subset` is TRUE, with the response, weights and offset as remote
## columns of it. The expressions (the response and offset() terms of the
## formula, `weights`, `offset` and `subset` of the call) are R expressions
## over the columns of the remote data, evaluated by with() of 'XtX' in the
## formula's environment: SQL where they have a translation, in R into a
## temporary table otherwise. A string is the name of a column, and a
## DBI::SQL() expression is SQL.
xf_problem_remote <- function(call, env, formula, source, contrasts, dots, family) {
    nms <- names(dots) %||% rep("", length(dots))
    if (any(!nms %in% xf_remote_keys))
        stop("Unknown arguments: ", paste(nms[!nms %in% xf_remote_keys], collapse = ", "), call. = FALSE)
    if (!inherits(formula, "formula") || length(formula) != 3L) stop("The formula has no response.", call. = FALSE)
    lhs <- formula[[2L]]
    cb <- is.call(lhs) && identical(lhs[[1L]], as.name("cbind"))
    if (is.null(family) && cb && length(lhs) > 2L) stop("Multivariate responses are not supported.", call. = FALSE)
    kind <- xf_na_kind(eval(call$na.action, env), c("omit", "fail"))
    fenv <- environment(formula) %||% env
    ## the design of the right-hand side (the rows with complete model
    ## variables; offset() terms are kept in its terms, not in its columns)
    rhs <- formula
    rhs[[2L]] <- NULL
    D0 <- do.call(design_matrix, c(list(rhs, source, contrasts.arg = contrasts), dots))
    xf_remote_init(D0)
    tt <- stats::terms(D0)
    ## the expressions of the columns, evaluated on a design
    vars <- attr(tt, "variables")
    offs <- lapply(attr(tt, "offset"), function(i) vars[[i + 1L]][[2L]])
    if (!is.null(call$offset)) offs <- c(offs, list(call$offset))
    resp <- if (cb) as.list(lhs)[-1L] else list(lhs)
    sql_only <- identical(dots$engine, "sql")
    ev <- function(D, e) xf_remote_eval(D, e, fenv, sql_only)
    ## na.fail: no row may be missing a model variable (the design drops
    ## them), a response, a weight or an offset
    if (kind == "fail" && nrow(D0) != nrow(do.call(design_matrix, c(list(~1, source), dots))))
        stop("missing values in object", call. = FALSE)
    ## the rows: no missing response, weight or offset, and `subset`
    keep <- NULL
    and <- function(k) keep <<- if (is.null(keep)) k else keep & k
    present <- function(v) {
        na <- is.na(v)
        if (xf_is_column(na) && dim(na)[2L] > 1L) rowSums(na) == 0 else !na
    }
    for (e in c(resp, list(call$weights), offs)) if (!is.null(e)) and(present(ev(D0, e)))
    if (kind == "fail" && !is.null(keep) && xf_sums(xf_count(keep, negate = TRUE)) > 0)
        stop("missing values in object", call. = FALSE)
    if (!is.null(call$subset)) {
        s <- ev(D0, call$subset)
        and(!is.na(s) & s)
    }
    D <- D0
    if (!is.null(keep) && xf_sums(xf_count(keep, negate = TRUE)) > 0) D <- D0[keep, ]
    n <- nrow(D)
    if (n == 0) stop("0 (non-NA) cases", call. = FALSE)
    w <- if (!is.null(call$weights)) ev(D, call$weights)
    off <- if (length(offs)) Reduce(`+`, lapply(offs, function(e) ev(D, e)))
    response <- xf_response_remote(D, resp, cb, ev)
    ## (the response is checked before the weights and offset, as in memory)
    xf_response_check(response, family)
    xf_remote_check(w, off, n)
    list(x = D, response = response, w = w, off = off, na.action = NULL, nall = n,
         terms = stats::terms(formula), formula = formula, contrasts = contrasts, xlevels = NULL, env = fenv,
         intercept = attr(tt, "intercept") > 0L)
}

## The value of an expression over the rows of remote design D, as with()
## of 'XtX' gives it in environment `env`: a column (a number stays a
## number). A string names a column of the remote data.
xf_remote_eval <- function(D, e, env, sql_only = FALSE) {
    run <- function(e) {
        if (!sql_only) return(eval(call("with", D, e), env))
        ## (engine = "sql": an expression without a SQL translation is an
        ## error, not evaluated in R)
        withCallingHandlers(eval(call("with", D, e), env), message = function(m) {
            if (startsWith(conditionMessage(m), "Evaluated in R"))
                stop(sprintf("`engine = \"sql\"`: `%s` has no SQL translation.", paste(deparse(e), collapse = " ")),
                     call. = FALSE)
        })
    }
    v <- run(e)
    if (is.character(v) && length(v) == 1L) v <- run(as.name(v))
    v
}

## The checks of remote weights and offset that the input stage makes in
## memory: one column each, numeric (one query, and a query per column
## only when it fails, to name it).
xf_remote_check <- function(w, off, n) {
    k <- function(v) if (xf_is_column(v)) dim(v)[2L] else 1L
    if (!is.null(w) && k(w) > 1L) stop(xf_scale_length_msg(n), call. = FALSE)
    if (!is.null(off) && k(off) > 1L) xf_offset_length(k(off) * n, n)
    cols <- Filter(xf_is_column, list(weights = w, offset = off))
    if (!length(cols)) return(invisible())
    num <- function(v) !inherits(tryCatch(xf_sums(v * 0), error = function(e) e), "error")
    if (!inherits(tryCatch(do.call(xf_sums, unname(lapply(cols, function(v) v * 0))), error = function(e) e), "error"))
        return(invisible())
    if (!is.null(cols$weights) && !num(cols$weights)) stop("'weights' must be a numeric vector", call. = FALSE)
    if (!is.null(cols$offset) && !num(cols$offset)) stop("'offset' must be numeric", call. = FALSE)
    invisible()
}

## The response of remote data in the form of xf_response_memory(): a text
## column (a factor, whose first level is its smallest value) or a numeric
## one; two columns for cbind().
xf_response_remote <- function(D, resp, cb, ev) {
    cols <- lapply(resp, function(e) ev(D, e))
    ## (cbind() of one column is that column, as in memory)
    if (cb && length(cols) > 1L) return(list(kind = "matrix", ncol = length(cols), cols = cols))
    y <- cols[[1L]]
    text <- inherits(tryCatch(sum(y * 0), error = function(e) e), "error")
    if (!text) return(list(kind = "numeric", ncol = 1L, y = y))
    if (!is.name(resp[[1L]]))
        stop("Remotely, a text response must be a column of the data.", call. = FALSE)
    lv <- design_groups(D, as.character(resp[[1L]]))$levels[[1L]]
    list(kind = "factor", ncol = 1L, y = y, levels = as.character(lv))
}

xf_frame_arg <- function(call, frame, nm) {
    if (is.null(call[[nm]])) return(NULL)
    get(nm, envir = frame)
}
xf_problem_design <- function(x, y, weights, offset, family) {
    checkmate::assert_class(x, "xtx_matrix")
    n <- nrow(x)
    if (is.null(family)) {
        if (is.matrix(y) && ncol(y) == 1L) y <- drop(y)
        checkmate::assert_numeric(y, len = n)
    } else {
        if (is.null(y)) stop("Give the response as `y`.", call. = FALSE)
        if (NROW(y) != n) stop(sprintf("The response must have %d values.", n), call. = FALSE)
    }
    if (!is.null(weights)) checkmate::assert_numeric(weights, len = n)
    if (!is.null(offset)) checkmate::assert_numeric(offset, len = n)
    tt <- tryCatch(stats::terms(x), error = function(e) NULL)
    list(x = x, response = xf_response_memory(y), w = if (!is.null(weights)) as.double(weights),
         off = if (!is.null(offset)) as.double(offset), exclude = FALSE, nall = n,
         intercept = if (!is.null(tt)) attr(tt, "intercept") > 0L else "(Intercept)" %in% colnames(x))
}
xf_offset_length <- function(noff, n) {
    if (noff != n)
        stop(gettextf("number of offsets is %d, should equal %d (number of observations)", noff, n), call. = FALSE)
}
xf_response_check <- function(resp, k) {
    num <- resp$kind %in% c("numeric", "logical")
    if (is.null(k)) {
        ## (cbind() of a factor column: its codes, as in memory)
        one <- resp$kind == "matrix" && resp$ncol == 1L && length(resp$cols) == 1L
        if (!num && !one && !(resp$kind == "matrix" && resp$ncol > 1L))
            stop("The response must be numeric.", call. = FALSE)
        if (resp$ncol > 1L) stop("Multivariate responses are not supported.", call. = FALSE)
        return(invisible())
    }
    ## cbind() with other than two columns
    if (resp$kind == "matrix" && resp$ncol != 2L)
        stop("A two-column response needs two columns (successes and failures).", call. = FALSE)
    if (resp$kind == "factor" && !k$binomial) stop("A factor response needs a binomial family.", call. = FALSE)
    if (resp$kind == "other") stop("The response must be numeric, logical or a factor.", call. = FALSE)
    ## (an expression evaluated in R that gives a matrix: remotely the two
    ## columns are named)
    if (num && resp$ncol > 1L)
        stop("Remotely, give a two-column response as cbind() of two columns (successes and failures).",
             call. = FALSE)
    invisible()
}
xf_response <- function(resp, k) {
    xf_response_check(resp, k)
    if (resp$kind == "matrix" && is.null(k)) return(list(y = resp$cols[[1L]], cbind = FALSE))
    if (resp$kind == "matrix") return(list(a = resp$cols[[1L]], b = resp$cols[[2L]], cbind = TRUE))
    list(y = if (resp$kind == "factor") xf_ifelse(resp$y == resp$levels[1L], 0, 1) else resp$y, cbind = FALSE)
}
xf_response_memory <- function(Y) {
    plain <- function(v) {
        if (!is.null(attributes(v))) attributes(v) <- NULL
        if (!is.double(v)) storage.mode(v) <- "double"
        v
    }
    if (length(dim(Y)) == 1L) dim(Y) <- NULL
    if (is.matrix(Y) && ncol(Y) == 1L) Y <- Y[, 1L]
    num <- is.numeric(Y) || is.logical(Y)
    if (is.matrix(Y)) {
        if (!num) return(list(kind = "other", ncol = ncol(Y)))
        return(list(kind = "matrix", ncol = ncol(Y), cols = list(as.double(Y[, 1L]), as.double(Y[, 2L]))))
    }
    ## (a character response is a factor, as remotely)
    if (is.character(Y)) Y <- factor(Y)
    if (is.factor(Y)) return(list(kind = "factor", ncol = 1L, y = Y, levels = levels(Y)))
    if (!num) return(list(kind = "other", ncol = 1L))
    list(kind = "numeric", ncol = 1L, y = plain(Y))
}
xf_glm_cols <- function(y, a, b, w, off, k, cb, weighted) {
    y0 <- y
    if (cb) {
        if (!k$binomial)
            stop("A two-column response (successes and failures) needs a binomial family.", call. = FALSE)
        nt <- a + b
        y <- xf_ifelse(nt == 0, 0, a / nt)
        w <- w * nt
    } else {
        nt <- xf_const(y, 1)
        if (k$binomial) y <- xf_ifelse(w == 0, 0, y)
    }
    ## (trials weight the rows of a two-column response; y0 the response as
    ## given)
    list(y = y, w = w, n = nt, off = off, cbind = cb, a = a, b = b, weighted = weighted || cb, y0 = y0)
}
xf_glm_check_design <- function(cols) {
    y <- if (cols$cbind) cols$a + cols$b else cols$y0
    s <- xf_sums(xf_count(is.na(y)),
                 if (cols$weighted && !cols$cbind) xf_count(is.na(cols$w)) else 0,
                 if (!is.null(cols$off)) xf_count(is.finite(cols$off), negate = TRUE) else 0)
    bad <- is.na(s) | s > 0
    if (bad[1L]) stop("NA/NaN/Inf in 'y'", call. = FALSE)
    if (bad[2L]) stop(xf_weights_msg, call. = FALSE)
    if (bad[3L]) stop("NA/NaN/Inf in 'offset'", call. = FALSE)
}
