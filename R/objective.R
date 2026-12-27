## All derivatives are with respect to eta. Weighting and the chain rule
## through the design are shared by every objective.
xo_objective <- function(objective, y, delta, tau) {
    if (is.function(objective)) objective <- objective()
    if (inherits(objective, "family")) {
        f <- objective
        key <- paste(f$family, f$link)
        if (key == "gaussian identity") objective <- "least_squares"
        else if (key %in% c("binomial logit", "quasibinomial logit")) objective <- "logistic"
        else if (key %in% c("poisson log", "quasipoisson log")) objective <- "poisson"
        else {
            ## Half deviance and Fisher scoring curvature. Invalid trial
            ## points can be rejected by backtracking without taking logs.
            valid <- function(e) f$valideta(e) && f$validmu(f$linkinv(e))
            objective <- list(
                loss = function(y, e) {
                    if (!valid(e)) return(rep(Inf, length(y)))
                    f$dev.resids(y, f$linkinv(e), rep(1, length(y))) / 2
                },
                gradient = function(y, e) {
                    mu <- f$linkinv(e)
                    (mu - y) * f$mu.eta(e) / f$variance(mu)
                },
                hessian = function(y, e) f$mu.eta(e)^2 / f$variance(f$linkinv(e))
            )
        }
    }
    if (is.character(objective)) {
        checkmate::assert_string(objective)
        if (objective == "logistic" && any(y < 0 | y > 1))
            stop("Logistic responses must be in [0, 1].")
        if (objective == "poisson" && any(y < 0)) stop("Poisson responses must be nonnegative.")
        if (objective == "quantile")
            return(list(loss = function(y, e) pmax(tau * (y - e), (tau - 1) * (y - e))))
        kind <- match(objective, c("least_squares", "logistic", "poisson", "huber"))
        if (is.na(kind)) stop("Unknown objective.")
        return(list(kind = kind))
    }
    if (!is.list(objective) || !is.function(objective$loss) ||
        (!is.null(objective$gradient) && !is.function(objective$gradient)) ||
        (!is.null(objective$hessian) && !is.function(objective$hessian)))
        stop("Supply loss, gradient and optionally hessian functions.")
    objective[c("loss", "gradient", "hessian")]
}

xo_kernel <- function(kind, y, w, delta) {
    if (kind == 4L) XtX::row_kernel("huber", y, w, delta = delta)
    else XtX::row_kernel(c("gaussian", "logit", "poisson")[[kind]], y, w)
}

xo_penalty <- function(penalty, X) {
    if (is.null(penalty)) penalty <- list()
    xo_names(penalty, c("lambda", "alpha", "factor", "groups", "nonnegative"), "penalty")
    p <- ncol(X)
    lambda <- penalty$lambda %||% 0
    alpha <- penalty$alpha %||% 0
    nonnegative <- penalty$nonnegative %||% FALSE
    checkmate::assert_number(lambda, lower = 0, finite = TRUE)
    checkmate::assert_number(alpha, lower = 0, upper = 1, finite = TRUE)
    checkmate::assert_flag(nonnegative)
    scale <- penalty$factor %||% rep(1, p)
    if (is.null(penalty$factor)) scale[which(colnames(X) == "(Intercept)")] <- 0
    xo_vector(scale, p, "penalty factors")
    if (any(scale < 0)) stop("Penalty factors must be nonnegative.")
    ridge <- lambda * (1 - alpha) * scale
    lasso <- lambda * alpha * scale
    groups <- penalty$groups
    if (!is.null(groups)) {
        if (!is.atomic(groups) || length(groups) != p || anyNA(groups))
            stop("Supply one group per coefficient.")
        groups <- split(seq_len(p), groups, drop = TRUE)
        if (any(vapply(groups, function(j) length(unique(lasso[j])) > 1L, logical(1))))
            stop("Use equal penalty factors within each group.")
    }
    norm <- function(b) sqrt(sum(b^2))
    value <- function(b) {
        if (nonnegative && any(b < 0)) return(Inf)
        if (is.null(groups)) return(sum(lasso * abs(b)))
        sum(vapply(groups, function(j) lasso[j[1L]] * norm(b[j]), numeric(1)))
    }
    prox <- function(b, step) {
        if (nonnegative) b <- pmax(b, 0)
        if (is.null(groups)) return(sign(b) * pmax(abs(b) - step * lasso, 0))
        for (j in groups) {
            r <- norm(b[j])
            if (r > 0) b[j] <- b[j] * max(0, 1 - step * lasso[j[1L]] / r)
        }
        b
    }
    list(ridge = ridge, value = value, prox = prox, nonsmooth = any(lasso > 0) || nonnegative)
}
