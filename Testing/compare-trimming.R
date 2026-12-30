#Rscript --vanilla Testing/compare-trimming.R Testing/results/posterior Testing/results/trimming
#Compare the all-recorder and adaptive fits on the same surveys in both runs.
args <- commandArgs(TRUE)
if(length(args)!=2) stop("Supply the original posterior and longer trimming directories.")
original <- args[1]
long <- args[2]
read.table.from <- function(path,name) read.csv(file.path(path,paste0(name,".csv")))
jobs <- read.table.from(long,"plan")
stopifnot(nrow(jobs)==6,all(table(jobs$model,jobs$option)==1),
          setequal(jobs$model,c("uz","mk","mu")),setequal(jobs$option,c("reference","dense")))
before <- read.table.from(original,"settings")
after <- read.table.from(long,"settings")
stopifnot(after$iterations-after$warmup>before$iterations-before$warmup)
for(job in jobs$job){
  file <- paste0(job,"-inputs.rds")
  x <- readRDS(file.path(original,file))
  y <- readRDS(file.path(long,file))
  #The number of stationary slots may change, so its augmented starts can differ.
  if(!identical(x$capture,y$capture)||!identical(x$design,y$design)){
    stop("Different survey in ",job)
  }
}
screen <- function(path){
  x <- read.table.from(path,"comparisons")
  x <- subset(x,option=="dense" & model %in% jobs$model)
  stopifnot(!anyDuplicated(x[c("model","parameter")]))
  data.frame(model=x$model,parameter=x$parameter,adaptive=x$mean.ref,all.recorders=x$mean,
             rhat.adaptive=x$rhat.ref,rhat.all=x$rhat,ess.adaptive=x$ess.ref,ess.all=x$ess,
             z=x$z,result=x$result)
}
a <- screen(original)
b <- screen(long)
tab <- merge(a,b,by=c("model","parameter"),suffixes=c(".short",".long"))
stopifnot(nrow(tab)==nrow(a),nrow(tab)==nrow(b))
focus <- subset(tab,result.short=="inconclusive")
write.csv(tab,file.path(long,"before-after.csv"),row.names=FALSE)
write.csv(focus,file.path(long,"follow-up.csv"),row.names=FALSE)
print(with(tab,table(result.short,result.long)))
print(transform(focus[c("model","parameter","adaptive.long","all.recorders.long","z.long","result.long")],
                max.rhat=pmax(focus$rhat.adaptive.long,focus$rhat.all.long),
                min.ess=pmin(focus$ess.adaptive.long,focus$ess.all.long)),row.names=FALSE,digits=5)
