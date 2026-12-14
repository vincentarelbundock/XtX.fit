## The na.action of a fit: the functions that a fit accepts, and the padding
## of results on the rows of the fit to the rows of the data.

## The kind of an na.action function ("omit", "exclude", "fail", "pass"),
## among `allowed`; NULL is na.omit, as the default of the fits.
xf_na_kind <- function(na.action, allowed = c("omit", "exclude", "fail", "pass")) {
    if (is.null(na.action)) return("omit")
    for (nm in allowed) {
        f <- get(paste0("na.", nm), envir = asNamespace("stats"))
        if (identical(na.action, f) || identical(na.action, paste0("na.", nm))) return(nm)
    }
    stop(sprintf("`na.action` must be %s.", paste(paste0("na.", allowed), collapse = ", ")), call. = FALSE)
}

## A vector of results on the rows of design x, named by its rows, padded
## by napredict() or naresid() of the fit's na.action.
xf_na_pad <- function(na_act, v, x, pad = stats::napredict) {
    names(v) <- dimnames(x)[[1L]]
    pad(na_act, v)
}
