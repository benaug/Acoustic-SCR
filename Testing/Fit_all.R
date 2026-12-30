#Open this file from the Acoustic-SCR project. Run the three steps in order
#or set simulate and process to FALSE to run only the six single-fit scripts.
n.datasets <- 100
n.cores <- 20 #one fresh NIMBLE session per simultaneous fit
simulate <- TRUE
fit <- TRUE
process <- TRUE
scenarios <- c("S1_stationary_knownID","S1_stationary_unknownID",
               "S2_stationary_knownID_ztNB","S2_stationary_unknownID_ztNB",
               "S3_mobile_knownID","S3_mobile_unknownID")

source(if(dir.exists("Testing")) "Testing/Acoustic.helpers.R" else "Acoustic.helpers.R")
failures <- run.study(scenarios,n.datasets,n.cores,simulate,fit,process)
if(length(failures)){
  print(failures)
  stop("Some scenarios need attention. Completed fits are saved.")
}
