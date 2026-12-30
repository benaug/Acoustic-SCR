#Rscript --vanilla Testing/plot-split.R Testing/results/split
#Display how each chain explores ID groupings and total abundance.
args <- commandArgs(TRUE)
stopifnot(length(args)==1)
out <- args[1]
settings <- read.csv(file.path(out,"settings.csv"))
stopifnot(settings$mode %in% c("split","posterior","all"))
block <- max(1L,settings$iterations%/%80L)
runs <- list()
for(m in c("up","uz")){
  for(o in c("reference","no.split")){
    job <- paste(m,o,sep="-")
    x <- readRDS(file.path(out,paste0(job,".rds")))
    runs[[job]] <- do.call(rbind,lapply(x,function(b){
      draws <- b$draws[,c("n.ind.obs","N.ind"),drop=FALSE]
      end <- pmin(nrow(draws),ceiling(seq_len(nrow(draws))/block)*block)
      tab <- aggregate(draws,by=list(iteration=end),FUN=mean)
      data.frame(model=m,option=o,chain=b$info$chain,tab)
    }))
  }
}
runs <- do.call(rbind,runs)
write.csv(runs,file.path(out,"trace-blocks.csv"),row.names=FALSE)
png(file.path(out,"split-traces.png"),width=1680,height=1060,res=145)
par(mfrow=c(2,2),mar=c(3.1,4.3,2.2,1.3),oma=c(3,0,3.9,0),las=1,
    fg="#203247",col.axis="#34495D",col.lab="#203247",family="sans")
cols <- c(reference="#00766C",no.split="#C1491E")
for(p in c("n.ind.obs","N.ind")){
  lim <- range(runs[[p]])
  for(m in c("up","uz")){
    tab <- subset(runs,model==m)
    plot(0,type="n",xlim=c(0,settings$iterations),ylim=lim,xaxs="i",xlab="",ylab="",
         bty="n",axes=FALSE)
    usr <- par("usr")
    rect(0,usr[3],settings$warmup,usr[4],col="#E5EBF2",border=NA)
    abline(h=axTicks(2),col="#DBE2EA")
    axis(2,lwd=0,lwd.ticks=1,col.ticks="#BECAD7",cex.axis=.85)
    axis(1,lwd=0,lwd.ticks=1,col.ticks="#BECAD7",cex.axis=.85)
    for(o in names(cols)){
      for(i in seq_len(settings$chains)){
        s <- subset(tab,option==o&chain==i)
        lines(s$iteration,s[[p]],lwd=1.5,col=adjustcolor(cols[o],alpha.f=.78))
      }
    }
    if(p=="n.ind.obs") title(main=if(m=="up") "Poisson calls" else "Zero-truncated negative binomial calls",cex.main=1)
    if(m=="up") mtext(if(p=="n.ind.obs") "Detected callers" else "Total callers",side=2,line=2.8,las=0)
  }
}
mtext("Stationary unknown ID",side=3,outer=TRUE,line=2,cex=1.3,font=2,col="#203247")
mtext("Split-merge enabled",side=3,outer=TRUE,line=.15,at=.29,col=cols[1],font=2)
mtext("Single-call updates only",side=3,outer=TRUE,line=.15,at=.51,col=cols[2],font=2)
mtext("Gray shading marks warmup",side=3,outer=TRUE,line=.15,at=.77,col="#526174")
mtext(sprintf("Iteration     |     Each line shows one chain averaged over blocks of %d draws",block),
      side=1,outer=TRUE,line=1,col="#34495D")
invisible(dev.off())
