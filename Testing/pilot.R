#Open this file in R from the Acoustic-SCR project and run it.
source("Testing/run-surveys.R")
workers <- 10
out <- "Testing/results/density-pilot"
mobile <- survey.plan("mu",3,c(40,60,80),first.seed=491000L)
other <- survey.plan(c("mk","sp","sz","up","uz"),3,40,first.seed=491000L)
p <- rbind(mobile,other)
p$chain.seed <- 20000000L+100L*seq_len(nrow(p))
p$individuals <- ifelse(p$model %in% c("mk","mu"),200,150)
p$calls[p$model %in% c("mk","mu")] <- 2000
status <- run.surveys(p,out,workers)
print(status)
