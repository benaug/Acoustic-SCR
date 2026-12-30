source("Testing/design.R")
survey.plan <- function(models,replicates,expected=NA_real_,chains=3L,first.seed=814000L){
  p <- expand.grid(model=models,replicate=seq_len(replicates),expected=expected,stringsAsFactors=FALSE)
  p$script <- paste0("testscript ",unname(examples[p$model]),".R")
  stopifnot(all(file.exists(p$script)),chains>=2,chains<=99,replicates<=1000)
  p$chains <- chains
  p$survey.seed <- first.seed+p$replicate
  p$chain.seed <- 10000000L+first.seed*10L+seq_len(nrow(p))*100L
  p$iterations <- p$burnin <- p$individuals <- p$calls <- p$splits <- NA_integer_
  p
}
run.surveys <- function(p,out,workers){
  p$id <- sprintf("%s-%s-%03d",p$model,ifelse(is.na(p$expected),"default",p$expected),p$replicate)
  stopifnot(!anyDuplicated(p$id),workers>=1,nrow(p)>0)
  dir.create(out,recursive=TRUE,showWarnings=FALSE)
  out <- normalizePath(out,winslash="/",mustWork=TRUE)
  manifest <- file.path(out,"plan.rds")
  files <- c(list.files(pattern="[.]R$"),"Testing/design.R","Testing/fit-survey.R","Testing/run-surveys.R")
  hashes <- tools::md5sum(files)
  if(file.exists(manifest)){
    stopifnot(identical(p,readRDS(manifest)),identical(hashes,readRDS(file.path(out,"sources.rds"))))
  }else{
    stopifnot(!length(list.files(out)))
    saveRDS(hashes,file.path(out,"sources.rds"))
    saveRDS(p,manifest)
    write.csv(p,file.path(out,"plan.csv"),row.names=FALSE)
    writeLines(capture.output(sessionInfo(),print(sapply(c("nimble","coda","fields"),packageVersion))),
               file.path(out,"session.txt"))
  }
  Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1,MAKEFLAGS="-j1")
  cl <- parallel::makePSOCKcluster(min(workers,nrow(p)))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,setwd,getwd())
  status <- parallel::parLapplyLB(cl,seq_len(nrow(p)),fit.survey,p=p,out=out,chunk.size=1)
  status <- do.call(rbind,status)
  write.csv(status,file.path(out,"status.csv"),row.names=FALSE)
  status
}
fit.survey <- function(i,p,out){
  path <- file.path(out,p$id[i])
  report <- paste0(path,"-status.csv")
  if(file.exists(report)&&file.exists(paste0(path,".rds"))&&read.csv(report)$status==0){
    return(read.csv(report))
  }
  log <- paste0(path,".log")
  err <- paste0(path,".err")
  exe <- file.path(R.home("bin"),if(.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  elapsed <- system.time(status <- system2(exe,c("--vanilla","Testing/fit-survey.R",shQuote(out),i),
                                           stdout=log,stderr=err))
  capacity <- any(grepl("exceeded capacity|Insufficient call slots|Too few slots|Raise M|leave room",
                        c(readLines(log,warn=FALSE),readLines(err,warn=FALSE))))
  z <- data.frame(id=p$id[i],status=as.integer(status),capacity=capacity,seconds=unname(elapsed[3]))
  write.csv(z,report,row.names=FALSE)
  z
}
