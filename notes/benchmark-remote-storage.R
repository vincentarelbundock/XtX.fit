# Rscript notes/benchmark-remote-storage.R 3
# Rscript notes/benchmark-remote-storage.R 29
# The generated Parquet file is temporary. Requires duckdb, DBI, arrow.
library(XtX)
library(xtx.fit)
library(DBI)
main <- function(p) {
    stopifnot(p %in% c(3L,29L))
    options(xtx.threads = 1L)
    con <- dbConnect(duckdb::duckdb())
    file <- tempfile(fileext = ".parquet")
    on.exit({dbDisconnect(con); unlink(file)})
    dbExecute(con, "SET threads = 1")
    dbExecute(con, "SET memory_limit = '128MB'")
    dbGetQuery(con, "SELECT setseed(0.42)")
    predictors <- c("x", "z", "b", paste0("x", seq_len(26L)))[seq_len(p)]
    expressions <- paste("random() AS", predictors, collapse = ", ")
    dbExecute(con, sprintf(paste(
        "COPY (SELECT *, CAST(random() < 1/(1+exp(-0.3-x+z-2*b)) AS INTEGER) AS y",
        "FROM (SELECT %s FROM range(1000000))) TO %s (FORMAT PARQUET)"
    ), expressions, dbQuoteString(con, file)))
    dbExecute(con, sprintf("CREATE VIEW d AS SELECT * FROM %s", dbQuoteString(con, file)))
    dbExecute(con, "SET max_temp_directory_size = '0B'")
    log <- new.env()
    old <- options(xtx.sql_log = log)
    on.exit(options(old), add = TRUE)
    form <- reformulate(predictors, response = "y")
    t <- system.time(default <- glm_xtx(form, binomial(), con, table = "d"))
    options(old)
    stopifnot(default$converged, !any(grepl("CREATE TEMPORARY TABLE", log$sql, fixed = TRUE)))
    s <- system.time(reduced <- glm_xtx(form, binomial(), con, table = "d",
        optimizer = list(method = "reduce", control = list(compress = FALSE))))
    err <- max(abs(coef(default) - coef(reduced)))
    cov_err <- max(abs(vcov(default) - vcov(reduced)))
    stopifnot(reduced$converged, err < 1e-6, cov_err < 1e-6)
    data.frame(n = 1e6, p, default_seconds = t[["elapsed"]], reduce_seconds = s[["elapsed"]],
               default_iter = default$iter, reduce_iter = reduced$iter, passes = reduced$passes,
               coef_err = err, cov_err, sql_statements = length(log$sql))
}
print(main(as.integer(commandArgs(TRUE)[1L])))
