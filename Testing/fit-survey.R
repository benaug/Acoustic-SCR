#One simulated survey per R process. Run the study from study.R.
options(device=function(...) pdf(NULL),warn=1)
args <- commandArgs(TRUE)
out <- args[1]
job <- readRDS(file.path(out,"plan.rds"))[as.integer(args[2]),]
mobile <- job$model %in% c("mk","mu")
unknown <- job$model %in% c("up","uz","mu")
code <- parse(job$script)
assignment <- function(e,name){
  is.call(e)&&identical(e[[1]],as.name("<-"))&&identical(e[[2]],as.name(name))
}
find.line <- function(name){
  idx <- which(vapply(code,assignment,logical(1),name=name))
  stopifnot(length(idx)==1)
  idx
}
line <- find.line("start.time2")
run <- code[[line+1]]
stopifnot(identical(run[[1]],quote(Cmcmc$run)),is.numeric(run[[2]]))
iterations <- if(is.na(job$iterations)) run[[2]] else job$iterations
#Re-use exactly the example's simulation, starting values, MCMC and monitors.
#Keep the landscape seed. Match populations within each pair of ID models.
seeds <- which(vapply(code,function(e) is.call(e)&&identical(e[[1]],quote(set.seed)),logical(1)))
stopifnot(length(seeds)==2)
code[[seeds[2]]][[2]] <- job$survey.seed
if(!is.na(job$expected)){
  code[[find.line("D.beta0")]][[3]] <- quote(log(job$expected/(cellArea*sum(InSS*exp(D.beta1*D.cov)))))
}
if(!is.na(job$individuals)){
  code[[find.line(if(mobile) "M.s" else "M")]][[3]] <- job$individuals
}
if(mobile&&!is.na(job$calls)){
  code[[find.line("M.u")]][[3]] <- job$calls
}
if(!is.na(job$burnin)){
  code[[find.line("adapt.until")]][[3]] <- job$burnin
}
if(job$model=="mu"&&!is.na(job$splits)){
  code[[find.line("cluster.ups")]][[3]] <- job$splits
}
for(i in seq_len(line-1)){
  eval(code[[i]],.GlobalEnv)
}
stopifnot(nt==1,nt2==1,iterations>adapt.until,adapt.until>=0,
          !length(conf$getUnsampledNodes()),is.finite(Cmodel$calculate()))
eval(code[[find.line("truth")]],.GlobalEnv)
detected <- if(unknown) data$truth$n.ind.obs else data$capture$n.ind.obs
if(!is.na(job$expected)) stopifnot(abs(data$truth$lambda-job$expected)<1e-6)
if(unknown){
  n.obs <- data$capture$n.obs
  pair.share <- function(z) sum(choose(tabulate(z),2))/choose(n.obs,2)
  if(n.obs>1){
    truth <- c(truth,pair.share=pair.share(data$truth$clusterID.obs))
  }
}
run.chain <- function(chain){
  #The pivot and search grid are constants. Keep signal starts fixed and
  #rerun the example initializer for new mobile movement starts and ID groups.
  set.seed(job$chain.seed+chain)
  b <- if(chain==1) nimbuild else eval(code[[find.line("nimbuild")]][[3]],.GlobalEnv)
  stopifnot(identical(b$constants,constants))
  Cmodel$setInits(b$Niminits)
  if(mobile){
    Cmodel$z.s[] <- b$Nimdata$z.s
    Cmodel$z.u[] <- b$Nimdata$z.u
    if(!unknown){
      Cmodel$callID[] <- b$Nimdata$callID
    }
  }else{
    Cmodel$z[] <- b$Nimdata$z
  }
  stopifnot(is.finite(Cmodel$calculate()))
  time <- system.time(Cmcmc$run(iterations,reset=TRUE,progressBar=FALSE))
  x <- as.matrix(Cmcmc$mvSamples)
  y <- as.matrix(Cmcmc$mvSamples2)
  stopifnot(nrow(x)==iterations,nrow(y)==iterations)
  if(!mobile){
    k <- if(unknown) y[,paste0("calls.detected[",seq_len(M),"]"),drop=FALSE] else Nimdata$calls.detected
    x <- reconstructCalls(x,y,k)$primary
    if(unknown){
      x <- cbind(x,n.ind.obs=rowSums(k>0))
    }
  }
  if("pair.share" %in% names(truth)){
    prefix <- if(mobile) "callID" else "ID"
    ids <- y[,paste0(prefix,"[",seq_len(n.obs),"]"),drop=FALSE]
    x <- cbind(x,pair.share=apply(ids,1,pair.share))
  }
  stopifnot(all(is.finite(x)),abs(Cmodel$getLogProb()-Cmodel$calculate())<1e-6)
  cat("Completed chain",chain,"in",time[3],"seconds\n")
  list(draws=x[,names(truth),drop=FALSE],seconds=unname(time[3]),
       start.N=b$Niminits$N.ind,start.sigma=if(mobile) b$Niminits$sigma.u else NA_real_)
}
runs <- lapply(seq_len(job$chains),run.chain)
result <- list(job=job,truth=truth,iterations=iterations,burnin=adapt.until,
               detected=detected,recorded=data$capture$n.obs,
               M=if(mobile) M.s else M,M.u=if(mobile) M.u else NA,
               splits=if(job$model=="mu") cluster.ups else NA,runs=runs)
saveRDS(result,file.path(out,paste0(job$id,".rds")))
