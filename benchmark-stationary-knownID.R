# From the Acoustic-SCR root, run Rscript --vanilla benchmark-stationary-knownID.R
# Add ztNB for positive call counts. Optional second argument is an output folder.
# Each worker builds one search in its own R session. Only one samples at a time.
# Add --2x2 to compare fine bins and tiles with vector and scalar accumulation.
# Use "both" for both call models. Build in parallel, time sequentially.
args <- commandArgs(TRUE)
compare.scalar <- "--2x2" %in% args
legacy <- "--legacy" %in% args
check.only <- "--check" %in% args
args <- setdiff(args,c("--2x2","--legacy","--check"))
family.name <- if(length(args)) match.arg(args[1],c("Poisson","ztNB","both")) else "Poisson"
families <- if(family.name=="both") c("Poisson","ztNB") else family.name
out <- if(length(args)>1) args[2] else "."
stopifnot(dir.exists(out))
modes <- c("all","adaptive")
if(legacy) modes <- c("fine","rows","tile")
if(compare.scalar){
  modes <- c("fine","tile","fine.scalar","tile.scalar")
}
setup.search <- function(mode,family.name,short.run){
  options(device=function(...) pdf(NULL))
  suffix <- if(family.name=="ztNB") " ztNB" else ""
  script <- paste0("testscript stationary knownID",suffix,".R")
  code <- parse(script)
  # The archived three-search and 2x2 comparisons use the previous indexes.
  historical <- !mode %in% c("adaptive","all")
  for(expr in code){
    if(identical(expr,quote(start.time2 <- Sys.time()))) break
    if(short.run && is.call(expr) && identical(expr[[1]],as.name("<-")) &&
       identical(expr[[2]],as.name("adapt.until"))) expr[[3]] <- 50L
    if(identical(expr,quote(trim <- "adaptive"))){
      assign("trim",if(historical) "all" else mode,.GlobalEnv)
    }else if(is.call(expr) && identical(expr[[1]],as.name("<-")) &&
             identical(expr[[2]],as.name("nimbuild"))){
      start <- Sys.time()
      eval(expr,.GlobalEnv)
      b <- nimbuild
      if(historical){
        b$constants$sparse.obs <- TRUE
        b$constants$scalar.obs <- endsWith(mode,".scalar")
        if(b$constants$scalar.obs) b$constants$nHits <- rowSums(b$n.detect)
        if(startsWith(mode,"tile")){
          # Reproduce the original tile geometry in the historical comparison.
          index <- stationaryTileIndex(b$constants$X,xlim,ylim,tile.width=0.5,radius.cap=3)
        }else{
          index <- aruSpatialIndex(b$constants$X,adaptive=mode=="rows")
        }
        b$constants$aruIndex <- index
        b$constants$indexSize <- length(index)
        b$Nimdata$history <- rep(1,M)
        assign("nimbuild",b,.GlobalEnv)
      }
      setup.seconds <- as.numeric(difftime(Sys.time(),start,units="secs"))
    }else{
      eval(expr,.GlobalEnv)
    }
  }
  stopifnot(exists("Cmcmc"),constants$sparse.obs==(mode!="all"),
            (constants$trim.mode==1)==(mode=="adaptive"))
  bytes <- function(x) if(is.null(x)) 0 else as.numeric(object.size(x))
  storage <- bytes(constants$aruIndex)+bytes(constants$trap.order)+bytes(constants$tile.info)
  list(meta=data.frame(mode=mode,setup.seconds=setup.seconds,index.bytes=storage,
                       radius.ref=nimbuild$trimming$radius.ref,
                       tile.width=nimbuild$trimming$tile.width,radius.cap=nimbuild$trimming$radius.cap,
                       hits.bytes=bytes(constants$nHits)+bytes(Nimdata$detected),
                       J=constants$J,detected=data$capture$n.ind.obs,calls=data$capture$n.obs,
                       log.prob=Cmodel$calculate(),R=as.character(getRversion()),
                       nimble=as.character(getNamespaceVersion("nimble"))),
       observed=data$capture,starts=Niminits)
}

sample.search <- function(seed,iterations,check){
  Cmodel$setInits(Niminits)
  Cmodel$z[] <- Nimdata$z
  stopifnot(is.finite(Cmodel$calculate()))
  set.seed(seed)
  gc()
  start <- Sys.time()
  Cmcmc$run(iterations,reset=TRUE)
  elapsed <- as.numeric(difftime(Sys.time(),start,units="secs"))
  draws <- as.matrix(Cmcmc$mvSamples)
  stopifnot(nrow(draws)==iterations,all(is.finite(draws)))
  if(check){
    samples <- reconstructCalls(draws,as.matrix(Cmcmc$mvSamples2),Nimdata$calls.detected)
    mvSamples <- samples$primary
    mvSamples2 <- samples$secondary
    source("check-DA.R",local=TRUE)
  }
  radius <- pmax(0,(draws[,"beta0"]-constants$mindB+8.3*draws[,"sigma.d"])/abs(draws[,"beta1"]))
  stopifnot(iterations>adapt.until)
  used <- draws[(adapt.until+1):iterations,,drop=FALSE]
  ess <- coda::effectiveSize(used[,c("N.ind","beta1","sigma.d","lambda.C","D0","D.beta1")])
  list(draws=draws,stats=data.frame(seed=seed,iterations=iterations,seconds=elapsed,
      N=mean(used[,"N.ind"]),max.N=max(draws[,"N.ind"]),ess.N=unname(ess[1]),
      ess.beta1=unname(ess[2]),ess.sigma.d=unname(ess[3]),ess.lambda.C=unname(ess[4]),
      ess.D0=unname(ess[5]),ess.D.beta1=unname(ess[6]),above.2=mean(radius>2),above.3=mean(radius>3)))
}

time.family <- function(cl,built,family.name){
  label <- if(compare.scalar) "stationary-2x2-" else if(legacy) "stationary-" else "stationary-trim-"
  if(check.only) label <- paste0(label,"check-")
  prefix <- file.path(out,paste0(label,family.name,"-"))
  for(b in built){
    stopifnot(identical(b$observed,built[[1]]$observed),identical(b$starts,built[[1]]$starts),
              abs(b$meta$log.prob-built[[1]]$meta$log.prob)<1e-9)
  }
  indices <- do.call(rbind,lapply(built,function(b) b$meta))
  print(indices)
  write.csv(indices,paste0(prefix,"index.csv"),row.names=FALSE)
  # Balance positions in the timing order. The first short run warms each worker.
  orders <- rbind(c(1,2,3),c(3,2,1),c(2,3,1),c(1,3,2),c(3,1,2),c(2,1,3))
  if(compare.scalar){
    orders <- rbind(c(1,2,4,3),c(2,3,1,4),c(3,4,2,1),c(4,1,3,2))
  }
  if(length(modes)==2) orders <- rbind(c(1,2),c(2,1),c(2,1),c(1,2))
  if(check.only) orders <- orders[1,,drop=FALSE]
  for(i in seq_along(modes)){
    parallel::clusterCall(cl[i],function(){
      set.seed(511)
      Cmcmc$run(50,reset=TRUE)
      TRUE
    })
  }
  results <- list()
  for(r in seq_len(nrow(orders))){
    runs <- list()
    for(i in orders[r,]){
      iterations <- if(check.only) 100L else 2000L
      runs[[modes[i]]] <- parallel::clusterCall(cl[i],sample.search,4100+r,iterations,TRUE)[[1]]
    }
    for(mode in modes){
      z <- runs[[mode]]
      entry <- data.frame(mode=mode,position=match(mode,modes[orders[r,]]),z$stats,
                          max.draw.diff=max(abs(z$draws-runs[[modes[1]]]$draws)))
      results[[length(results)+1]] <- entry
      print(entry)
    }
    write.csv(do.call(rbind,results),paste0(prefix,"runs.csv"),row.names=FALSE)
  }
  tab <- do.call(rbind,results)
  print(aggregate(cbind(seconds,ess.N.per.sec=ess.N/seconds,ess.beta1.per.sec=ess.beta1/seconds,
                        ess.sd.per.sec=ess.sigma.d/seconds)~mode,tab,median))
}
benchmark <- function(){
  tasks <- expand.grid(mode=modes,family=families,stringsAsFactors=FALSE)
  cl <- parallel::makePSOCKcluster(nrow(tasks),outfile="")
  on.exit(parallel::stopCluster(cl))
  built <- parallel::clusterMap(cl,setup.search,tasks$mode,tasks$family,
                                MoreArgs=list(short.run=check.only),USE.NAMES=FALSE)
  for(family in families){
    take <- which(tasks$family==family)
    time.family(cl[take],built[take],family)
  }
}
benchmark()
