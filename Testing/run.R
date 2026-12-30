#Rscript --vanilla Testing/run.R [quick|groups|exact|smoke|posterior|trimming|split|all|calibration] [workers] [output] [iterations] [chains] [warmup] [stationary slots for split or trimming]
#Run from Acoustic-SCR or Testing. An existing nonempty results directory is protected.
if(!file.exists("Testing/design.R")&&file.exists("design.R")){
  setwd("..")
}
stopifnot(file.exists("Testing/design.R"),file.exists("check-DA.R"))
source("Testing/design.R")
args <- commandArgs(TRUE)
arg <- function(i,default){
  if(length(args)>=i) return(args[i])
  default
}
mode <- match.arg(arg(1,"quick"),c("quick","groups","exact","smoke","posterior","trimming","split","all","calibration"))
workers <- as.integer(arg(2,2))
out <- arg(3,file.path("Testing","results",paste0(mode,"-",format(Sys.time(),"%Y%m%d-%H%M%S"))))
smoke <- mode=="smoke"
iterations <- as.integer(arg(4,if(smoke) 40 else 2000))
chains <- as.integer(arg(5,if(smoke||mode=="calibration") 1 else 3))
warmup <- as.integer(arg(6,if(smoke) 10 else 500))
slots <- as.integer(arg(7,NA_integer_))
if(length(args)>6) stopifnot(mode %in% c("split","trimming"),is.finite(slots),slots>0,length(args)==7)
stopifnot(workers>0,chains>=1,chains<1000,warmup>=0,iterations>=warmup+10)
if(mode=="calibration"){
  stopifnot(iterations>=warmup+100)
}
if(mode %in% c("all","posterior","trimming","split")){
  stopifnot(chains>=2,iterations>=warmup+100)
}
pkgs <- c("nimble","coda","fields","RColorBrewer")
versions <- vapply(pkgs,function(p) as.character(packageVersion(p)),character(1))
if(dir.exists(out)&&length(list.files(out,all.files=TRUE,no..=TRUE))) stop("Use a new results directory.")
dir.create(out,recursive=TRUE,showWarnings=FALSE)
out <- normalizePath(out,winslash="/",mustWork=TRUE)
cat("Results in",out,"\n")
writeLines(capture.output(print(versions),sessionInfo()),file.path(out,"session.txt"))
src <- c(list.files(pattern="[.]R$"),list.files("Testing",pattern="[.]R$",full.names=TRUE))
write.csv(data.frame(file=src,md5=unname(tools::md5sum(src))),file.path(out,"sources.csv"),row.names=FALSE)
write.csv(data.frame(mode,workers,iterations,chains,warmup,slots),file.path(out,"settings.csv"),row.names=FALSE)
Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1,MAKEFLAGS="-j1")
quick <- list(stationary=c("check-stationary-index.R"),
              poisson=c("check-ID.R","--tiles"),ztNB=c("check-ID.R","ztNB","--tiles"),
              mobile=c("check-mobile-knownID.R","--tiles"),
              mobile.id=c("check-mobile-ID.R","--tiles"),
              counts=c("Testing/counts.R"))
exact <- list(membership=c("Testing/membership.R"),
              membership.zt=c("Testing/membership.R","ztNB"),
              partitions=c("check-mobile-ID.R","--tiles","--compiled"),
              collapsed=c("check-mobile-ID.R","--tiles","--compiled","--collapsed"))
jobs <- list()
if(mode=="calibration"){
  #Here the fifth argument counts independent datasets per model.
  for(r in seq_len(chains)){
    for(m in names(examples)){
      jobs[[paste(m,r,sep="-")]] <- c("Testing/calibrate.R",out,m,r,iterations,warmup)
    }
  }
}
if(mode %in% c("quick","all")){
  jobs <- quick
}
stationary <- list(group.pois=c("Testing/partitions.R"),group.zt=c("Testing/partitions.R","ztNB"))
if(mode %in% c("groups","exact","all")){
  jobs <- c(jobs,stationary)
}
if(mode %in% c("exact","all")){
  jobs <- c(jobs,exact)
}
if(mode %in% c("smoke","posterior","trimming","split","all")){
  if(mode=="trimming"){
    #Retain the original job IDs and sampling seeds for the three flagged models.
    plan <- subset(plan,model %in% c("uz","mk","mu")&option %in% c("reference","dense"))
  }
  if(mode=="split"){
    plan <- subset(plan,model %in% c("up","uz")&option %in% c("reference","no.split"))
  }
  if(smoke){
    plan <- subset(plan,option=="reference")
  }
  write.csv(plan,file.path(out,"plan.csv"),row.names=FALSE)
  for(job in plan$job){
    jobs[[job]] <- c("Testing/fit.R",out,job,iterations,chains,warmup)
    if(!is.na(slots)&&plan$model[plan$job==job] %in% c("up","uz")){
      jobs[[job]] <- c(jobs[[job]],slots)
    }
  }
}
#Keep NIMBLE registrations, compiled objects and sampler state in separate processes.
launch <- function(job,jobs,out){
  start <- Sys.time()
  executable <- file.path(R.home("bin"),if(.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
  log <- file.path(out,paste0(job,".log"))
  err <- file.path(out,paste0(job,".err"))
  status <- tryCatch(system2(executable,c("--vanilla",shQuote(jobs[[job]])),stdout=log,stderr=err),
                     error=function(e){
                       writeLines(conditionMessage(e),err)
                       1L
                     })
  capacity <- any(grepl("exceeded capacity|Insufficient call slots|Too few slots",c(readLines(log,warn=FALSE),readLines(err,warn=FALSE))))
  result <- data.frame(job,status,capacity,seconds=as.numeric(difftime(Sys.time(),start,units="secs")))
  write.csv(result,file.path(out,paste0(job,"-status.csv")),row.names=FALSE)
  result
}
execute <- function(){
  cl <- parallel::makePSOCKcluster(min(workers,length(jobs)))
  on.exit(parallel::stopCluster(cl))
  parallel::clusterCall(cl,setwd,getwd())
  do.call(rbind,parallel::parLapplyLB(cl,names(jobs),launch,jobs=jobs,out=out))
}
status <- execute()
print(status,row.names=FALSE)
write.csv(status,file.path(out,"status.csv"),row.names=FALSE)
if(any(status$status!=0)) stop("Failed jobs: ",paste(status$job[status$status!=0],collapse=", "),". Inspect the .err and .log files.")
if(mode %in% c("smoke","posterior","trimming","split","all")){
  source("Testing/summarize.R")
  summarize.study(out)
}
if(mode=="calibration"){
  ranks <- do.call(rbind,lapply(status$job,function(job){
    read.csv(file.path(out,paste0(job,"-ranks.csv")))
  }))
  ranks$capacity <- status$capacity[match(paste(ranks$model,ranks$replicate,sep="-"),status$job)]
  write.csv(ranks,file.path(out,"ranks.csv"),row.names=FALSE)
  metrics <- aggregate(cbind(bias=ranks$mean-ranks$truth,mae=abs(ranks$mean-ranks$truth),
                             coverage90=ranks$covered,mean.rank=ranks$rank,
                             low.ess=ranks$ess<100,capacity=ranks$capacity),
                       by=ranks[c("model","parameter")],FUN=mean)
  metrics$replicates <- chains
  write.csv(metrics,file.path(out,"recovery.csv"),row.names=FALSE)
  if(chains<50) message("Pilot only. Too few surveys to assess calibration.")
}
if(any(status$capacity)) warning("Capacity warnings detected. Check the status table before interpreting results.")
cat("Completed",mode,"checks.\n")
