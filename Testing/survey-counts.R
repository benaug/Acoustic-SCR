#Preview the data each scenario produces without fitting the models.
#Run this file from the Acoustic-SCR folder.
source("Testing/design.R")
source("sim.Acoustic.ss.ztNB.R")
survey.counts <- function(model,expected,reps=100,seed=610000L){
  code <- parse(paste0("testscript ",examples[[model]],".R"))
  lookup <- function(name){
    which(vapply(code,function(e) is.call(e)&&identical(e[[1]],quote(`<-`))&&
                   identical(e[[2]],as.name(name)),logical(1)))
  }
  for(i in lookup("lambda.C"):lookup("D.beta1")){
    if(!as.character(code[[i]][[1]]) %in% c("par","image","points")){
      eval(code[[i]])
    }
  }
  D.beta0 <- log(expected/(cellArea*sum(InSS*exp(D.beta1*D.cov))))
  do.call(rbind,lapply(seq_len(reps),function(i){
    set.seed(seed+i)
    data <- eval(code[[lookup("data")]][[3]])
    loc <- data$truth$s.obs
    d <- as.matrix(dist(loc))
    diag(d) <- Inf
    near <- rowSums(d<=0.5)>0
    data.frame(model,expected,replicate=i,seed=seed+i,N=data$truth$N,detected=nrow(loc),
               calls=data$truth$n.call,recorded=data$capture$n.obs,near=mean(near),
               multiple=mean(rowSums(!is.na(data$capture$dB.obs))>=2))
  }))
}
#Callers with a detected neighbor within two mobile movement SDs.
preview <- rbind(survey.counts("sp",40),survey.counts("sz",40),
                 survey.counts("mk",40),survey.counts("mk",60),survey.counts("mk",80))
dir.create("Testing/results",showWarnings=FALSE)
write.csv(preview,"Testing/results/survey-counts.csv",row.names=FALSE)
print(aggregate(cbind(N,detected,calls,recorded,near,multiple)~model+expected,preview,mean))
