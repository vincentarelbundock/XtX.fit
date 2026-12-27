args <- commandArgs(TRUE)
test <- args[1L]
method <- args[2L]
reps <- as.integer(args[3L])
suppressPackageStartupMessages({library(DBI);library(duckdb);library(XtX);library(xtx.fit);library(dbreg)})
options(xtx.threads=1L)
con <- dbConnect(duckdb(shared_home=FALSE),config=list(threads="1",memory_limit="128MB"))
invisible(dbExecute(con,"SET threads=1"))
invisible(dbExecute(con,"SET memory_limit='128MB'"))
print(dbGetQuery(con,"SELECT current_setting('threads'),current_setting('memory_limit')"))
file <- paste0(test,".parquet")
invisible(dbExecute(con,sprintf("create view obs as select * from read_parquet('%s')",file)))
n <- dbGetQuery(con,"select count(*) n from obs")$n
p <- if(test=="wide")29L else 3L
glm <- test!="wide"
f <- reformulate(paste0("x",seq_len(p)),"y")
fam <- if(glm)binomial() else gaussian()
run <- function(){
 if(method=="arrow"){
   requireNamespace("arrow",quietly=TRUE)
   arrow::set_cpu_count(1L)
   reader <- arrow::ParquetFileReader$create(file, mmap=FALSE)
   count <- 0L
   read <- function(i){count <<- count+1L;as.data.frame(reader$ReadRowGroup(i-1L))}
   prototype <- as.data.frame(matrix(0,1L,p+1L))
   names(prototype)<- c(paste0("x",seq_len(p)), "y")
   D <- design_matrix(reformulate(paste0("x",seq_len(p))), read, n_chunks = reader$num_row_groups, prototype = prototype)
   z <- optimize_xtx(D, "y", objective=fam, method="reduce", control=list(compress=FALSE))
   stopifnot(count==z$passes*reader$num_row_groups)
   return(z)
 }
 if(method %in% c("auto","moments")) return(dbreg(f,conn=con,table="obs",strategy=method, family=if(glm)fam else "gaussian",vcov="iid"))
 opt <- switch(method,sql=NULL,adaptive=list(method="reduce",control=list(compress=TRUE)),stream=list(method="reduce",control=list(compress=FALSE)))
 if(glm) glm_xtx(f, family=fam, data=con,table="obs",chunk_size=32768L,optimizer=opt) else lm_xtx(f,data=con,table="obs",chunk_size=32768L,optimizer=opt)
}
getmem <- function(key) as.numeric(sub(".*?([0-9]+) kB.*","\\1",grep(key,readLines("/proc/self/status"),value=TRUE)))/1024
dir <- file.path("/sys/fs/cgroup",sub("^0::","",readLines("/proc/self/cgroup")[1L]))
cap <- readLines(file.path(dir,"memory.max"))
swap <- readLines(file.path(dir,"memory.swap.max"))
message(test," ",method," ",cap," ",swap)
for(i in seq_len(reps)){
 gc()
 invisible(dbExecute(con,"CALL enable_logging('FileSystem')"))
 t <- proc.time()[3L]
 fit <- tryCatch(run(), error=function(e)e)
 ok <- !inherits(fit,"error")
 if(ok){
   b <- coef(fit)
   V <- as.matrix(vcov(fit))
   if(!length(V)||!length(b))stop("missing covariance")
   if(glm && method %in% c("auto","moments")) V <- V*(n-length(b))/(n-1)
 } else {message(conditionMessage(fit));b <- V <- NULL}
 ms <- unname(proc.time()[3L]-t)*1000
 rss <- getmem("VmHWM")
 invisible(dbExecute(con,"CALL disable_logging()"))
 reads <- dbGetQuery(con,sprintf("select query_id,sum(bytes)::DOUBLE as bytes,min(pos) as start from duckdb_logs_parsed('FileSystem') where path like '%%%s' and op='READ' group by 1 order by 1",file))
 invisible(dbExecute(con,"CALL truncate_duckdb_logs()"))
 write.csv(reads,sprintf("%s-%s-%d-reads.csv",test,method,i),row.names=FALSE)
 pick <- function(v)if(is.null(v)) NA else v
 row <- data.frame(test,method,i,n,p=p+1L,cap,swap,threads=1L,ok,ms,rss,bytes=file.size(file),bytes_read=sum(reads$bytes),reads_ratio=sum(reads$bytes)/file.size(file),queries=sum(reads$bytes>1e6),passes=pick(fit[["passes"]]),iter=pick(if(is.null(fit[["iterations"]]))fit[["iter"]] else fit[["iterations"]]),strategy=pick(fit[["strategy"]]),converged=pick(fit[["converged"]]),error=if(ok)NA_character_ else substr(conditionMessage(fit),1,135))
 print(row)
 saveRDS(list(row=row,b=b,V=V),sprintf("%s-%s-%d.rds",test,method,i))
 if(!ok)break
}
dbDisconnect(con,shutdown=TRUE)
