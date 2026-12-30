#Internal worker. Each scenario gets a fresh R session and one compiled model.
source("Testing/design.R")
args <- commandArgs(TRUE)
out <- args[1]
task <- plan[match(args[2],plan$job),]
iterations <- as.integer(args[3])
chains <- as.integer(args[4])
warmup <- as.integer(args[5])
stopifnot(!is.na(task$id),iterations>warmup,chains>=1)
cat("Building",task$job,"\n")
slots <- if(length(args)>=6) as.integer(args[6]) else NULL
build.example(task,warmup,slots)
if(!is.null(slots)) stopifnot(M==slots)
mobile <- task$model %in% c("mk","mu")
unknown <- task$model %in% c("up","uz","mu")
size <- if(mobile) M.s else M

#Check the actual compiled proposal scales and learned anchor weights.
samplers <- conf$getSamplers()
types <- vapply(samplers,function(x) x$name,character(1))
if(!mobile) center.indices <- which(types=="sSampler")
tuning <- function(){
  s <- Cmcmc$samplerFunctions
  if(mobile) return(list(calls=s[[u.index]]$getScales()))
  values <- list(centers=vapply(center.indices,function(i) s[[i]]$getScale(),numeric(1)))
  if(use.joint.slope) values$slope <- s[[slope.index]]$getScale()
  if(unknown&&use.split.merge&&constants$n.calls>1&&adaptive.anchors&&warmup>=2){
    stopifnot(samplers[[cluster.index]]$control$sm.adapt==warmup)
    values$anchors <- s[[cluster.index]]$getAnchorCDF()
  }
  values
}
initial.tuning <- tuning()
stopifnot(length(initial.tuning[[1]])>0)
if(!mobile){
  expected.scale <- 0.5*inits$sigma.d/abs(inits$beta1)
  n.centers <- if(unknown) M else length(center.ids)
  stopifnot(length(initial.tuning$centers)==n.centers,all(initial.tuning$centers==expected.scale))
}

initial <- Cmodel$calculate()
stopifnot(is.finite(initial))
#Only the search and sampler options may differ between comparisons.
inputs <- list(capture=data$capture,starts=Niminits,design=data$constants,
               primary=parameters,secondary=parameters2)
saveRDS(inputs,file.path(out,paste0(task$job,"-inputs.rds")))
save.chain <- function(chain){
  #Restore mutable data nodes as well as the usual NIMBLE initial values.
  Cmodel$setInits(Niminits)
  if(mobile){
    Cmodel$z.s[] <- Nimdata$z.s
    Cmodel$z.u[] <- Nimdata$z.u
    if(!unknown){
      Cmodel$callID[] <- Nimdata$callID
    }
  }else{
    Cmodel$z[] <- Nimdata$z
  }
  stopifnot(abs(initial-Cmodel$calculate())<1e-7)
  #Independent streams for each model, option and repetition.
  seed <- 127000L+task$id*1000L+chain
  set.seed(seed)
  #Check reset before the first scale update or anchor freeze.
  first <- min(20L,max(1L,warmup-1L))
  Cmcmc$run(first,reset=TRUE,progressBar=FALSE)
  before <- as.matrix(Cmcmc$mvSamples)
  stopifnot(nrow(before)==first,identical(tuning(),initial.tuning))
  cache1 <- Cmodel$getLogProb()-Cmodel$calculate()
  if(warmup>first) Cmcmc$run(warmup-first,reset=FALSE,progressBar=FALSE)
  frozen <- tuning()
  Cmcmc$run(iterations-max(first,warmup),reset=FALSE,progressBar=FALSE)
  stopifnot(identical(tuning(),frozen))
  changed <- vapply(names(frozen),function(k) sum(frozen[[k]]!=initial.tuning[[k]]),numeric(1))
  cat("Tuning fixed after",warmup,"iterations. Values changed during warmup:",
      paste(names(changed),changed,collapse=", "),"\n")
  mvSamples <- as.matrix(Cmcmc$mvSamples)
  mvSamples2 <- as.matrix(Cmcmc$mvSamples2)
  stopifnot(nrow(mvSamples)==iterations,identical(before,mvSamples[seq_len(first),,drop=FALSE]))
  #Check cached values and raw histories BEFORE refreshing the final model.
  if(!mobile){
    k <- Nimdata$calls.detected
    if(unknown){
      k <- mvSamples2[,paste0("calls.detected[",seq_len(M),"]"),drop=FALSE]
    }
    counts <- reconstructCalls(mvSamples,mvSamples2,k)
    mvSamples <- counts$primary
    mvSamples2 <- counts$secondary
    if(unknown){
      mvSamples <- cbind(mvSamples,n.ind.obs=rowSums(k>0))
    }
  }
  source("check-DA.R",local=TRUE)
  cache2 <- Cmodel$getLogProb()-Cmodel$calculate()
  stopifnot(is.finite(cache1),is.finite(cache2),max(abs(c(cache1,cache2)))<1e-7)
  #A label-invariant ID summary, even when the active labels change.
  if(unknown){
    prefix <- if(mobile) "callID" else "ID"
    n <- data$capture$n.obs
    ids <- mvSamples2[,paste0(prefix,"[",seq_len(n),"]"),drop=FALSE]
    together <- apply(ids,1,function(z) sum(choose(tabulate(z),2))/choose(n,2))
    mvSamples <- cbind(mvSamples,pair.share=together)
  }
  radius <- signal.radius(mvSamples[,"beta0"],mvSamples[,"beta1"],mvSamples[,"sigma.d"],constants$mindB)
  stopifnot(all(is.finite(radius)))
  info <- data.frame(task,chain=chain,seed=seed,iterations=iterations,warmup=warmup,
                     initial=initial,cache.error=max(abs(c(cache1,cache2))),
                     slots=size,max.N=max(mvSamples[,"N.ind"]),call.slots=if(mobile) M.u else NA,
                     max.calls=max(mvSamples[,"N.call"]),radius.median=median(radius),
                     above.cap=if(constants$sparse.obs) mean(radius>nimbuild$trimming$radius.cap) else NA)
  list(info=info,draws=cbind(mvSamples,radius=radius))
}
runs <- vector("list",chains)
for(chain in seq_len(chains)){
  runs[[chain]] <- save.chain(chain)
  print(runs[[chain]]$info)
  gc()
}
saveRDS(runs,file.path(out,paste0(task$job,".rds")))
cat("PASS",task$job,"\n")
