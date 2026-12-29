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

## One definition for ordinary vectors, matrix-free solvers and XtX graphs.
## Bind the data once, leaving only row arithmetic inside the block.
xo_rows <- function(kind, y, w, delta) {
    force(kind)
    force(y)
    force(w)
    force(delta)
    active <- if (!is.null(w) && any(w == 0)) w != 0
    if (!is.null(active)) y <- y * active
    function(e, second = TRUE) {
        if (!is.null(active)) e <- e * active
        if (kind == 1L) {
            g <- e - y
            v <- (0.5 * g) * g
            if (second) h <- w %||% rep(1, length(y))
        } else if (kind == 2L) {
            ## Use the smaller tail on either side of zero. Subtracting
            ## plogis(e) from one loses the tail at large positive e.
            neg <- e < 0
            base <- (1 - neg) - y
            t <- exp(-abs(e))
            inv <- 1 / (1 + t)
            tail <- t * inv
            v <- log1p(t) + base * e
            g <- base - (1 - 2 * neg) * tail
            if (second) h <- tail * inv
        } else if (kind == 3L) {
            mu <- exp(e)
            v <- mu - y * e
            g <- mu - y
            if (second) h <- mu
        } else {
            r <- e - y
            a <- abs(r)
            inside <- a < delta
            clip <- a * inside + delta * (1 - inside)
            v <- clip * (a - 0.5 * clip)
            g <- sign(r) * clip
            if (second) h <- 1 * inside
        }
        if (!is.null(w)) {
            v <- w * v
            g <- w * g
            if (second && kind != 1L) h <- w * h
        }
        list(value = sum(v), gradient = g, hessian = if (second) h)
    }
}

xo_products <- function(X, b, rows, offset, second, keep_eta = FALSE) {
    # Ordinary matrix arithmetic is eager. A dense XtX design captures
    # the same operations and can accumulate weighted products in tiles.
    if (is.matrix(X) && (is.null(colnames(X)) || checkmate::testMatrix(X, col.names = "unique")))
        X <- XtX::design_matrix(X)
    ans <- XtX::design_fuse({
        eta <- X %*% b
        if (is.matrix(X)) eta <- as.vector(eta)
        if (!is.null(offset)) eta <- eta + offset
        state <- rows(eta, second)
        out <- list(value = state$value, gradient = crossprod(X, state$gradient))
        if (second) out$hessian <- crossprod(X, state$hessian * X)
        if (keep_eta) out$eta <- eta
        out
    })
    ans$gradient <- as.vector(ans$gradient)
    if (keep_eta) ans$eta <- as.vector(ans$eta)
    ans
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
