#Stationary callers with unknown individual IDs and zero-truncated negative binomial call counts.
scenario <- "S2_stationary_unknownID_ztNB"
source(if(dir.exists("Testing")) "Testing/Acoustic.helpers.R" else "Acoustic.helpers.R",local=TRUE)

#Run directly for one dataset or let Fit_all.R supply the dataset and seed.
d <- 1
refit <- FALSE #TRUE archives an existing fit and refits the same dataset
n.iters <- 25000
adapt.until <- 3000 #last iteration of custom sampler tuning
M <- 200 #individual slots
args <- if(interactive()) character() else commandArgs(TRUE)
if(length(args)>=1){
  d <- as.integer(args[1])
}
seed <- 50300+d
if(length(args)>=2){
  seed <- as.integer(args[2])
}
if(length(args)>=3){
  n.iters <- as.integer(args[3])
}
stopifnot(is.finite(d),d>=1,is.finite(seed),is.finite(n.iters),n.iters>adapt.until+1,adapt.until>=0)
paths <- study.files(scenario,d)
dir.create(dirname(paths$fit),showWarnings=FALSE)

fit.single <- function(){
  old <- setwd(repo)
  on.exit(setwd(old))
  data <- read.study(paths$data,"data")
  check.data(data,scenario,d)
  if(file.exists(paths$fit)&&!refit){
    check.fit(read.study(paths$fit,"out"),scenario,d,paths$data)
    message(paths$fit," already exists. Skipping fit.")
    return(invisible(NULL))
  }
  if(data$truth$N>=M) stop("Increase the number of individual slots.")

  library(nimble)
  library(coda)
  source("sim.Acoustic.ss.ztNB.R")
  source("NimbleModel Acoustic SCR Stationary unknownID ztNB.R")
  source("Nimble Functions stationary unknownID ztNB.R")
  source("init.data.stationary.unknownID.R")

  #The membership sampler connects N.ind to the observations.
  nimbleOptions(determinePredictiveNodesInModel=FALSE,
                buildInterfacesForCompiledNestedNimbleFunctions=TRUE)

  ####Fit model in NIMBLE####
  set.seed(seed)
  inits <- list(beta0=max(data$capture$dB.obs,na.rm=TRUE),beta1=rnorm(1,-15,1),
                sigma.d=rnorm(1,2,0.1),theta.C=1)
  trim <- "adaptive" #or "all"
  #Start with a rough radius. Use the posterior median for future fits if it is far off.
  radius.ref <- NULL #use the starting signal parameters or give one distance for all chains
  tile.width <- NULL #defaults to radius.ref/5
  radius.cap <- NULL #defaults to 3*radius.ref. Above the cap check all ARUs.
  nimbuild <- init.data.stationary.unknownID(data=data,M=M,inits=inits,
                                             trim=trim,radius.ref=radius.ref,tile.width=tile.width,
                                             radius.cap=radius.cap)
  Niminits <- nimbuild$Niminits
  constants <- nimbuild$constants
  Nimdata <- nimbuild$Nimdata

  #Set parameters to monitor.
  parameters <- c("beta0","beta1","alpha","sigma.d","lambda.C","theta.C","N.ind",
                  "D0","D.beta1","lambda.ind")
  parameters2 <- c("calls.detected","log.q","z") #save log.q to reconstruct missed calls
  nt <- 1 #thinning rate for parameters
  nt2 <- nt #keep the same draws for counts, IDs and locations

  #Choose the density and abundance updates before configuring the MCMC.
  D.sampler <- "AF_slice" #or "separate" for Gibbs D0 and RW D.beta1
  N.sampler <- "gibbs" #or "birth.death"
  stopifnot(length(D.sampler)==1,D.sampler %in% c("AF_slice","separate"))
  stopifnot(length(N.sampler)==1,N.sampler %in% c("gibbs","birth.death"))
  block.D <- D.sampler=="AF_slice"

  #Choose the activity center and ID updates.
  rotate.s <- TRUE #one detecting ARU across the current group of calls
  reflect.s <- TRUE #two detecting ARUs. Set both switches to FALSE for the original updates.
  fast.ID <- TRUE #FALSE restores the original single-call Gibbs sampler
  use.split.merge <- TRUE #FALSE keeps only the single-call Gibbs updates for ID
  adaptive.anchors <- TRUE #FALSE uses the original Group SCR proposal throughout
  count.split <- TRUE #FALSE proposes assignments using acoustic histories alone
  use.joint.slope <- TRUE #FALSE restores the scalar beta1 random walk
  slope.adaptive <- TRUE #FALSE keeps the joint proposal SD fixed at 2

  #Build the model and configure the MCMC.
  Rmodel <- nimbleModel(code=NimModel,constants=constants,data=Nimdata,check=FALSE,inits=Niminits)
  config.nodes <- c("theta.C","sigma.d","alpha")
  if(!use.joint.slope){
    config.nodes <- c(config.nodes,"beta1")
  }
  if(!block.D){
    config.nodes <- c("D.beta1",config.nodes)
  }
  conf <- configureMCMC(Rmodel,nodes=config.nodes,monitors=parameters,thin=nt,
                        monitors2=parameters2,thin2=nt2,useConjugacy=FALSE)

  #Update the density parameters together or separately.
  if(block.D){
    conf$addSampler(target=c("D0","D.beta1"),type="AF_slice",control=list(adaptive=TRUE),silent=TRUE)
  }else{
    conf$addSampler(target="D0",type="poissonRateSampler",control=list(cellArea=constants$cellArea),silent=TRUE)
  }

  #Update the call rate with undetected calls integrated out.
  conf$addSampler(target="lambda.C",type="slice",silent=TRUE)
  #Update assignments first, then refresh all individuals without a detected call.
  #ID enters through groupCalls. Register its sampler on the observed history nodes.
  id.type <- "IDSamplerFast"
  if(!fast.ID){
    id.type <- "IDSampler"
  }
  conf$addSampler(target="history",type=id.type,allowData=TRUE,
                  control=list(M=M,n.calls=constants$n.calls,mindB=constants$mindB,
                               first=constants$first,aru=constants$aru,excess=constants$excess),silent=TRUE)
  if(use.split.merge&&constants$n.calls>1){
    #Group SCR split-merge moves between detected individuals.
    cluster.ups <- 10
    p.split <- 0.5 #original proposal only
    sm.adapt <- adapt.until #learn anchor weights through burn-in
    p.uncertain <- 0.8 #remaining proposals select spatially close calls
    anchor.sd <- max(constants$grid[3],constants$pivot) #fixed scale for ARU centroid distances
    prop.multiplier <- 1 #spatial scale in detection radii
    conf$addSampler(target="history",type="IDSamplerMergeSplit",allowData=TRUE,
                    control=list(M=M,n.calls=constants$n.calls,J=constants$J,X=constants$X,
                                 grid=constants$grid,mindB=constants$mindB,first=constants$first,
                                 aru=constants$aru,excess=constants$excess,cluster.ups=cluster.ups,
                                 adaptive.anchors=adaptive.anchors,sm.adapt=sm.adapt,
                                 p.uncertain=p.uncertain,anchor.sd=anchor.sd,
                                 p.split=p.split,count.split=count.split,prop.multiplier=prop.multiplier),silent=TRUE)
    cluster.index <- length(conf$getSamplers())
  }
  if(N.sampler=="gibbs"){
    conf$addSampler(target=c("N.ind","s"),type="directIndividualSampler",
                    control=list(M=M,grid=constants$grid,J=constants$J,
                                 mindB=constants$mindB),silent=TRUE)
  }else{
    conf$addSampler(target="N.ind",type="zSampler",
                    control=list(M=M,z.ups=max(1,round(M*0.5)),
                                 grid=constants$grid,J=constants$J,mindB=constants$mindB),silent=TRUE)
  }

  geometry.index <- integer(M)
  for(i in seq_len(M)){
    target <- paste0("s[",i,", 1:2]")
    conf$addSampler(target=target,type="sSampler",
                    control=list(i=i,xlim=data$constants$xlim,ylim=data$constants$ylim,
                                 grid=constants$grid,adaptUntil=adapt.until,direct=N.sampler=="gibbs"),silent=TRUE)
    if(rotate.s||reflect.s){
      conf$addSampler(target=target,type="centerGeometrySampler",
                      control=list(i=i,rotate=rotate.s,reflect=reflect.s,burnin=adapt.until),silent=TRUE)
      geometry.index[i] <- length(conf$getSamplers())
    }
  }

  #Recompute the strongest ARU for each currently detected individual.
  if(use.joint.slope){
    conf$addSampler(target="beta1",type="slopeCenterSampler",
                    control=list(pivot=constants$pivot,M=M,scale=2,adaptive=slope.adaptive,
                                 adaptInterval=50,adaptUntil=adapt.until,targetRate=0.44),silent=TRUE)
    slope.index <- length(conf$getSamplers())
  }

  #Build and compile.
  if(!is.finite(Rmodel$calculate())) stop("Check initial values.")
  if(length(conf$getUnsampledNodes())) stop("Check the sampler configuration.")
  Rmcmc <- buildMCMC(conf)
  Cmodel <- compileNimble(Rmodel)
  Cmcmc <- compileNimble(Rmcmc,project=Rmodel)
  Cmcmc$run(0) #clear the initial empty row

  ####Run the model####
  start.time <- Sys.time()
  messages <- capture.output(Cmcmc$run(n.iters,reset=FALSE,progressBar=FALSE))
  elapsed <- Sys.time()-start.time
  capacity <- capacity.messages(messages)
  if(length(capacity)){
    message("Check augmentation for dataset ",d,". See out$capacity.")
  }
  mvSamples <- as.matrix(Cmcmc$mvSamples)
  mvSamples2 <- as.matrix(Cmcmc$mvSamples2)

  #Reconstruct missed calls from the aligned draws.
  k <- mvSamples2[,paste0("calls.detected[",seq_len(M),"]"),drop=FALSE]
  samples <- reconstructCalls(mvSamples,mvSamples2,k)
  mvSamples <- cbind(samples$primary,n.ind.obs=rowSums(k>0))
  sm.stats <- NULL
  if(use.split.merge&&data$capture$n.obs>1){
    sm.stats <- Cmcmc$samplerFunctions[[cluster.index]]$getMoves()
    names(sm.stats) <- c("splits","merges","attempts")
  }
  out <- list(mvSamples=mvSamples,sm.stats=sm.stats,seed=seed,time=elapsed,
              M=M,M.u=NA_integer_,capacity=capacity,refit=refit,
              n.iters=n.iters,adapt.until=adapt.until,nt=nt,data.seed=data$seed,
              data.md5=unname(tools::md5sum(paths$data)),scenario=scenario)
  check.fit(out,scenario,d,paths$data)
  save.study(out,"out",paths$fit,refit)
  message("Saved ",paths$fit)
}
fit.single()
