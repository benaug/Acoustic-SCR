#One factor changes at a time, relative to the corresponding example.
examples <- c(sp="stationary knownID",sz="stationary knownID ztNB",
              up="stationary unknownID",uz="stationary unknownID ztNB",
              mk="mobile knownID",mu="mobile unknownID")
changes <- list(reference=list(),dense=list(trim="all"),birth=list(N.sampler="birth.death"),
                separate=list(D.sampler="separate"),scalar=list(use.joint.slope=FALSE),
                no.split=list(use.split.merge=FALSE))
plan <- expand.grid(model=names(examples),option=names(changes),stringsAsFactors=FALSE)
plan <- subset(plan,!(option=="scalar"&model %in% c("mk","mu"))&
                    !(option=="no.split"&!model %in% c("up","uz","mu")))
plan$job <- paste(plan$model,plan$option,sep="-")
plan$id <- seq_len(nrow(plan))
plan$script <- paste0("testscript ",examples[plan$model],".R")
rownames(plan) <- NULL

#Reuse each example's simulation, initialization, samplers and compilation.
#Stop before its interactive run. Require every requested switch to be found.
build.example <- function(task,warmup,slots=NULL){
  code <- parse(task$script)
  options(device=function(...) pdf(NULL))
  override <- c(changes[[task$option]],list(adapt.until=warmup))
  if(!is.null(slots)) override$M <- slots
  seen <- character()
  for(expr in code){
    if(identical(expr,quote(start.time2 <- Sys.time()))) break
    if(is.call(expr)&&identical(expr[[1]],as.name("<-"))&&is.name(expr[[2]])){
      name <- as.character(expr[[2]])
      if(name %in% names(override)){
        seen <- c(seen,name)
        expr[[3]] <- override[[name]]
      }
    }
    eval(expr,.GlobalEnv)
  }
  stopifnot(setequal(seen,names(override)),!anyDuplicated(seen),exists("Cmcmc",.GlobalEnv),
            length(conf$getUnsampledNodes())==0,nt==1,nt2==1,
            constants$sparse.obs==(task$option!="dense"),nimbuild$trimming$indexed==constants$sparse.obs)
  invisible(NULL)
}
