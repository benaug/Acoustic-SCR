#Mobile callers with unknown individual IDs and Poisson call counts.
scenario <- "S3_mobile_unknownID"
source(if(dir.exists("Testing")) "Testing/Acoustic.helpers.R" else "Acoustic.helpers.R",local=TRUE)

#Run directly for one dataset or let Fit_all.R supply the dataset and seed.
d <- 1
refit <- FALSE #TRUE archives an existing fit and refits the same dataset
n.iters <- 40000
adapt.until <- 5000 #last iteration of custom sampler tuning
M.s <- 200 #individual slots
M.u <- 2000 #call slots, including missed calls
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
  if(data$truth$N>=M.s) stop("Increase the number of individual slots.")
  if(data$truth$n.call>=M.u) stop("Increase M.u for this dataset.")

  library(nimble)
  library(coda)
  source("sim.Acoustic.ss.R")
  source("NimbleModel Acoustic SCR Mobile unknownID.R")
  source("Nimble Functions mobile unknownID.R")
  source("init.data.mobile.unknownID.R")

  #The membership sampler connects N.ind to the observations.
  nimbleOptions(determinePredictiveNodesInModel=FALSE,
                buildInterfacesForCompiledNestedNimbleFunctions=TRUE)

  ####Fit model in NIMBLE####
  set.seed(seed)
  inits <- list(beta0=max(data$capture$dB.obs,na.rm=TRUE),beta1=rnorm(1,-15,1),
                sigma.d=rnorm(1,2,0.1))
  trim <- "adaptive" #or "all"
  #Start with a rough radius. Use the posterior median for future fits if it is far off.
  radius.ref <- NULL #use the starting signal parameters or give one distance for all chains
  tile.width <- NULL #defaults to radius.ref/5
  radius.cap <- NULL #defaults to 3*radius.ref. Above the cap check all ARUs.
  fast.obs <- TRUE #FALSE stores both distances and means and uses all ARUs
  nimbuild <- init.data.mobile.unknownID(data=data,M.s=M.s,M.u=M.u,inits=inits,
                                         sigma.u=abs(rnorm(1,0.25,0.10)),
                                         trim=trim,radius.ref=radius.ref,tile.width=tile.width,
                                         radius.cap=radius.cap,fast.obs=fast.obs)
  Niminits <- nimbuild$Niminits
  constants <- nimbuild$constants
  Nimdata <- nimbuild$Nimdata
  n.calls <- data$capture$n.obs

  #Set parameters to monitor.
  parameters <- c("beta0","beta1","alpha","sigma.d","lambda.C","N.ind","N.call",
                  "D0","D.beta1","lambda.ind","sigma.u","n.ind.obs")
  nt <- 1 #thinning rate for parameters

  #Choose the density and abundance updates before configuring the MCMC.
  D.sampler <- "AF_slice" #or "separate" for Gibbs D0 and RW D.beta1
  N.sampler <- "gibbs" #or "birth.death"
  stopifnot(length(D.sampler)==1,D.sampler %in% c("AF_slice","separate"))
  stopifnot(length(N.sampler)==1,N.sampler %in% c("gibbs","birth.death"))
  block.D <- D.sampler=="AF_slice"

  #Choose the call location and ID updates.
  use.joint.ID <- TRUE #FALSE restores the separate ID and location updates
  fast.ID <- TRUE #FALSE restores the original joint parent weights
  use.split.merge <- TRUE #FALSE skips the additional split-merge moves
  cluster.ups <- 30 #split-merge attempts per iteration
  collapse.rate <- TRUE #integrate lambda.C over the split-merge sweep
  rotate.calls <- TRUE #add an angular move to joint updates for single-ARU calls
  fast.miss <- TRUE #screen missed calls before filling cache rows
  fast.grid <- TRUE #FALSE integrates over the full grid
  u.adaptive <- TRUE
  reflect.calls <- TRUE #FALSE skips the extra move for two-ARU calls
  u.passes <- 1

  #Build the model and configure the MCMC.
  Rmodel <- nimbleModel(code=NimModel,constants=constants,data=Nimdata,check=FALSE,inits=Niminits)
  config.nodes <- c("sigma.d","alpha","beta1")
  if(!block.D){
    config.nodes <- c("D.beta1",config.nodes)
  }
  conf <- configureMCMC(Rmodel,nodes=config.nodes,monitors=parameters,thin=nt,useConjugacy=FALSE)

  #Update the density parameters together or separately.
  if(block.D){
    conf$addSampler(target=c("D0","D.beta1"),type="AF_slice",control=list(adaptive=TRUE),silent=TRUE)
  }else{
    conf$addSampler(target="D0",type="poissonRateSampler",control=list(cellArea=constants$cellArea),silent=TRUE)
  }

  #The collapsed sweep includes its own exact draw of lambda.C.
  joint.rate <- use.split.merge&&n.calls>1&&collapse.rate
  if(!joint.rate){
    conf$addSampler(target="lambda.C",type="poissonRateSampler",silent=TRUE)
  }

  #Update the assignments before classifying parents as detected or undetected.
  #In joint mode, each location proposal is followed by a conditional ID draw.
  u.control <- list(n.calls=n.calls,J=constants$J,mindB=constants$mindB,
                    scale=0.2,adaptive=u.adaptive,passes=u.passes,reflect=reflect.calls,joint.ID=use.joint.ID,
                    fast.ID=fast.ID,
                    rotate=use.joint.ID&&rotate.calls,
                    adaptInterval=50,adaptUntil=adapt.until,targetRate=0.35)
  if(use.joint.ID){
    conf$addSampler(target="u",type="uSampler",control=u.control,silent=TRUE)
    u.index <- length(conf$getSamplers())
  }else{
    conf$addSampler(target="calls",type="IDSampler",
                    control=list(M.s=M.s,n.calls=n.calls),silent=TRUE)
  }
  if(use.split.merge&&n.calls>1){
    split.targets <- "calls"
    if(joint.rate){
      split.targets <- c("calls","lambda.C")
    }
    conf$addSampler(target=split.targets,type="IDSamplerMergeSplit",
                    control=list(n.calls=n.calls,M.s=M.s,M.u=M.u,grid=constants$grid,
                                 cluster.ups=cluster.ups,collapse.rate=joint.rate,fast.grid=fast.grid),silent=TRUE)
    cluster.index <- length(conf$getSamplers())
  }

  #callSampler counts the current detected IDs before redrawing missed calls.
  call.targets <- "calls"
  if(N.sampler=="gibbs"){
    call.targets <- c("calls","N.ind")
  }
  conf$addSampler(target=call.targets,type="callSampler",
                  control=list(n.calls=n.calls,fast.miss=fast.miss,direct=N.sampler=="gibbs",grid=constants$grid,
                               J=constants$J,M.s=M.s,M.u=M.u,mindB=constants$mindB),silent=TRUE)
  if(N.sampler=="birth.death"){
    conf$addSampler(target="N.ind",type="zSampler",
                    control=list(M=M.s,M.u=M.u,n.calls=n.calls,fast.miss=fast.miss,
                                 z.ups=max(1,round(M.s*0.5)),
                                 grid=constants$grid,J=constants$J,mindB=constants$mindB),silent=TRUE)
  }

  #Preserve the original sweep order when conditioning on the sampled IDs.
  if(!use.joint.ID){
    conf$addSampler(target="u",type="uSampler",control=u.control,silent=TRUE)
    u.index <- length(conf$getSamplers())
  }
  conf$addSampler(target=c("s","sigma.u"),type="sSampler",
                  control=list(M.s=M.s,M.u=M.u,grid=constants$grid,fast.grid=fast.grid,
                               updateCenter=rep(1,M.s),sigma.u.max=constants$sigma.u.max),silent=TRUE)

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
  sm.stats <- NULL
  if(use.split.merge&&data$capture$n.obs>1){
    sm.stats <- Cmcmc$samplerFunctions[[cluster.index]]$getMoves()
    names(sm.stats) <- c("splits","merges","attempts")
  }
  out <- list(mvSamples=mvSamples,sm.stats=sm.stats,seed=seed,time=elapsed,
              M=M.s,M.u=M.u,capacity=capacity,refit=refit,
              n.iters=n.iters,adapt.until=adapt.until,nt=nt,data.seed=data$seed,
              data.md5=unname(tools::md5sum(paths$data)),scenario=scenario)
  check.fit(out,scenario,d,paths$data)
  save.study(out,"out",paths$fit,refit)
  message("Saved ",paths$fit)
}
fit.single()
