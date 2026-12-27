files <- list.files(c(".", "candidate", "deep", "push", "pushdeep", "olddeep"), pattern="-\\d.rds$", full.names=TRUE)
raw <- do.call(rbind,lapply(files,function(file){
  z <- readRDS(file)
  m <- z$row
  if(!m$ok || m$cap == "max")return(NULL)
  reference <- readRDS(file.path(if(m$n>4e6)"deep" else ".",paste0(m$test,"-moments-1.rds")))
  stopifnot(identical(names(reference$b),names(z$b)),length(z$b)==m$p,nrow(z$V)==m$p)
  provenance <- dirname(file)
  m$source <- if(m$method %in% c("moments","auto"))"dbreg" else if(provenance %in% c("push","pushdeep"))"pushdown" else if(provenance %in% c(".","olddeep"))"previous" else "current"
  m$coef_error <- max(abs(reference$b-z$b))
  m$cov_error <- max(abs(reference$V-z$V))
  m$peak_mib <- m$rss
  m$cap_mib <- as.numeric(m$cap)/2^20
  if(m$method=="arrow")m$reads_ratio <- NA_real_
  m
}))
res <- do.call(rbind,lapply(split(raw,interaction(raw$source,raw$test,raw$n,raw$method,drop=TRUE)),function(z){
  data.frame(z[1L,c("test","n","p","source","method","strategy","cap_mib","bytes","threads")], reps=nrow(z),ms=median(z$ms),peak_mib=round(max(z$peak_mib),1L),
      passes=z$passes[1L],file_equiv=round(median(z$reads_ratio),3L),max_coef=max(z$coef_error),max_cov=max(z$cov_error))
}))
res <- res[order(res$n,res$test,res$source,res$method),]
print(res[,c(1,2,4,5,10:16)],row.names=FALSE,digits=4)
write.csv(res,"results.csv",row.names=FALSE)
write.csv(raw,"samples.csv",row.names=FALSE)
