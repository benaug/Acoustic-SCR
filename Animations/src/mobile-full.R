# Run from Acoustic-SCR. Only the in-memory copy records accepted events.
dest <- normalizePath(commandArgs(TRUE)[1],winslash="/")
options(device=function(...) pdf(NULL))
instrument <- function(){
 file <- readLines("Nimble Functions mobile unknownID.R")
 k <- grep("^IDSamplerMergeSplit *<-",file)
 stopifnot(length(k)==1)
 f <- file[k:length(file)]
 inject <- function(s,a,b){
  stopifnot(sum(grepl(a,s,fixed=TRUE))==1)
  sub(a,b,s,fixed=TRUE)
 }
 f <- inject(f,"splits <- 0","events <- matrix(0,cluster.ups,5)
    splits <- 0")
 f <- inject(f,"attempts <<- attempts+1","attempts <<- attempts+1
      events[up,1] <<- 0")
 f <- inject(f,"touched[g] <- 1","events[up,1] <<- 1
          if(!split) events[up,1] <<- -1
          events[up,2] <<- g
          events[up,3] <<- h
          events[up,4] <<- a
          events[up,5] <<- b
          touched[g] <- 1")
 f <- inject(f,"getMoves=function(){","getEvents=function(){
      returnType(double(2))
      return(events)
    },
    getMoves=function(){")
 eval(parse(text=f),.GlobalEnv)
}
for(e in parse("testscript mobile unknownID.R")){
 if(identical(e,quote(start.time2 <- Sys.time())))break
 eval(e,.GlobalEnv)
 if(identical(e,quote(source("Nimble Functions mobile unknownID.R"))))instrument()
}
stopifnot(length(conf$getUnsampledNodes())==0)
sm <- Cmcmc$samplerFunctions[[cluster.index]]
cat("Warmup",adapt.until,"calls",n.calls,"\n")
Cmcmc$run(adapt.until,reset=FALSE,progressBar=FALSE)
v <- sm$getMoves()
hits <- which(!is.na(data$capture$dB.obs),arr.ind=TRUE)
grab <- function(i){
 Cmcmc$run(1,reset=FALSE,progressBar=FALSE)
 z <- which(Cmodel$z.s[]==1)
 called <- which(Cmodel$z.u[]==1)
 stopifnot(all(head(called,n.calls)==seq_len(n.calls)),length(called)==Cmodel$N.call[1])
 ids <- as.numeric(Cmodel$callID[])[called]
 u <- as.matrix(Cmodel$u)[called,,drop=FALSE]
 s <- as.matrix(Cmodel$s)[z,,drop=FALSE]
 stopifnot(all(tabulate(ids,M.s)==Cmodel$calls[]))
 ev <- sm$getEvents()
 ev <- ev[ev[,1]!=0,,drop=FALSE]
 stopifnot(length(z)==Cmodel$N.ind[1],all(ids%in%z),length(unique(ids[seq_len(n.calls)]))==Cmodel$n.ind.obs[1],
           all(is.finite(s)),all(is.finite(u)))
 list(iter=i+adapt.until,centers=cbind(z,s),ids=ids,u=u,events=ev)
}
frames <- lapply(1:240,grab)
total <- sm$getMoves()-v
post <- as.matrix(Cmcmc$mvSamples)
e <- do.call(rbind,lapply(frames,"[[","events"))
err <- Cmodel$getLogProb()-Cmodel$calculate()
stopifnot(nrow(post)==adapt.until+length(frames),all(total==c(sum(e[,1]==1),sum(e[,1]==-1),cluster.ups*length(frames))),
 all(tail(post[,"N.ind"],length(frames))==sapply(frames,function(f)nrow(f$centers))),abs(err)<1e-6)
ans <- list(xlim=xlim,ylim=ylim,X=X,nDetected=n.calls,hits=unname(hits),attempts=cluster.ups,frames=frames)
jsonlite::write_json(ans,file.path(dest,"mobile-full.json"),digits=5,auto_unbox=TRUE)
cat("Verified",length(frames),"frames",nrow(hits),"detections",total,"cache",err,"\n")
