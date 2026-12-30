#Open the Acoustic-SCR project or work from its Testing folder.
repo <- normalizePath(if(file.exists("sim.Acoustic.ss.R")) "." else "..",winslash="/")
testing <- file.path(repo,"Testing")
if(!file.exists(file.path(repo,"sim.Acoustic.ss.R"))) stop("Start in Acoustic-SCR or Acoustic-SCR/Testing.")

study.files <- function(scenario,d){
  prefix <- sub("_.*","",scenario)
  datasets <- file.path(testing,paste0(scenario,"_datasets"))
  fits <- file.path(testing,paste0(scenario,"_fits"))
  list(data=file.path(datasets,paste0(prefix,"_data_",d,".RData")),
       fit=file.path(fits,paste0(prefix,"_",d,".chain_1.RData")),
       log=file.path(fits,paste0(prefix,"_",d,".log")))
}

#Write completed objects under their final names. Keep the previous chain on a refit.
save.study <- function(object,name,file,refit=FALSE){
  tmp <- tempfile(tmpdir=dirname(file))
  on.exit(unlink(tmp))
  box <- new.env(parent=emptyenv())
  box[[name]] <- object
  save(list=name,file=tmp,envir=box)
  if(file.exists(file)){
    if(!refit) stop("Output already exists. Check ",file)
    backup <- tempfile(pattern=paste0(basename(file),".previous-"),tmpdir=dirname(file))
    if(!file.rename(file,backup)) stop("Cannot archive ",file)
  }
  if(!file.rename(tmp,file)) stop("Cannot save ",file)
}

read.study <- function(file,name){
  box <- new.env(parent=emptyenv())
  if(!file.exists(file)) stop("Missing ",file)
  if(!name %in% load(file,envir=box)) stop("Missing ",name," in ",file)
  box[[name]]
}

check.data <- function(data,scenario,d){
  if(!identical(data$scenario,scenario)||!isTRUE(data$seed==32347+d)||
     !isTRUE(abs(data$truth$lambda-50)<1e-6)){
    stop("Check the saved dataset for ",scenario," replicate ",d)
  }
}

simulate.datasets <- function(scenario,n.datasets,sim.file,simulate.one){
  old <- setwd(repo)
  on.exit(setwd(old))
  source(sim.file)
  dir.create(dirname(study.files(scenario,1)$data),showWarnings=FALSE)
  for(d in seq_len(n.datasets)){
    file <- study.files(scenario,d)$data
    if(file.exists(file)){
      check.data(read.study(file,"data"),scenario,d)
      next
    }
    data <- simulate.one(32347+d)
    data$scenario <- scenario
    data$seed <- 32347+d
    check.data(data,scenario,d)
    save.study(data,"data",file)
  }
  message(scenario," has ",n.datasets," datasets.")
}

check.fit <- function(out,scenario,d,data.file){
  if(!identical(out$scenario,scenario)||!isTRUE(out$data.seed==32347+d)||
     !identical(out$data.md5,unname(tools::md5sum(data.file)))){
    stop("Dataset and fit do not match for ",scenario," replicate ",d)
  }
  if(!is.matrix(out$mvSamples)||!all(c("N.ind","N.call") %in% colnames(out$mvSamples))||
     nrow(out$mvSamples)!=out$n.iters%/%out$nt||any(!is.finite(out$mvSamples))||
     !isTRUE(out$adapt.until>=0&&out$adapt.until<out$n.iters)) stop("Check the saved samples for replicate ",d)
}

#The Gibbs samplers can retry an overflowing proposal and still save a draw below M.
capacity.messages <- function(lines){
  grep("exceeded capacity|Insufficient call slots|Too few .*slots|Increase M[. ]",lines,value=TRUE)
}

#Run one chain in a fresh R session and check the saved file before proceeding.
run.single <- function(d,scenario,testing){
  source(file.path(testing,"Acoustic.helpers.R"),local=TRUE)
  paths <- study.files(scenario,d)
  existing <- file.exists(paths$fit)
  problem <- tryCatch({
    if(!file.exists(paths$data)) stop("Missing ",paths$data)
    if(!existing){
      exe <- file.path(R.home("bin"),if(.Platform$OS.type=="windows") "Rscript.exe" else "Rscript")
      script <- file.path(testing,paste0("Fit_",scenario,"_single.R"))
      code <- system2(exe,c("--vanilla",shQuote(script),d,50300+d),
                      stdout=paths$log,stderr=paths$log,invisible=TRUE)
      if(code!=0) stop("See ",paths$log)
    }
    out <- read.study(paths$fit,"out")
    check.fit(out,scenario,d,paths$data)
    if(!isTRUE(out$seed==50300+d)) stop("Check the MCMC seed for replicate ",d)
    NA_character_
  },error=function(e) conditionMessage(e))
  data.frame(scenario,d,existing,problem)
}

#One cluster for the six scenarios. Keep going when another replicate fails.
run.study <- function(scenarios,n.datasets,n.cores,simulate,fit,process){
  stopifnot(n.datasets>=1,n.cores>=1,length(scenarios)>0)
  old <- setwd(repo)
  on.exit(setwd(old))
  if(fit){
    cl <- parallel::makePSOCKcluster(min(n.cores,n.datasets))
    on.exit(parallel::stopCluster(cl),add=TRUE)
    parallel::clusterCall(cl,function(repo){
      setwd(repo)
      Sys.setenv(OMP_NUM_THREADS=1,OPENBLAS_NUM_THREADS=1,MKL_NUM_THREADS=1,
                 BLIS_NUM_THREADS=1,MAKEFLAGS="-j1")
      NULL
    },repo)
  }
  failures <- list()
  for(scenario in scenarios){
    message(Sys.time(),"  ",scenario)
    env <- new.env(parent=globalenv())
    env$study.n <- n.datasets
    problem <- tryCatch({
      if(simulate){
        source(file.path(testing,paste0("Simulate Datasets ",scenario,".R")),local=env)
      }
      if(fit){
        path <- study.files(scenario,1)
        dir.create(dirname(path$fit),showWarnings=FALSE)
        status <- parallel::parLapplyLB(cl,seq_len(n.datasets),run.single,
                                       scenario=scenario,testing=testing,chunk.size=1)
        status <- do.call(rbind,status)
        write.csv(status,file.path(dirname(path$fit),"status.csv"),row.names=FALSE)
        failed <- !is.na(status$problem)
        if(any(failed)) stop("Check status.csv for datasets ",paste(status$d[failed],collapse=", "))
      }
      if(process){
        source(file.path(testing,paste0("Process Fits ",scenario,".R")),local=env)
      }
      NULL
    },error=function(e) conditionMessage(e))
    if(!is.null(problem)){
      failures[[scenario]] <- problem
      message(scenario,"  ",problem)
    }
  }
  failures
}
