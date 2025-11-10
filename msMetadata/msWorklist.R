###########################################################################
# make a worklist from user inputs

# arguments
# initials  your initials. Required.
# sample.names  a vector of sample names or the name of a column in the covariates object to use as sample names.  Required.
# covariates  optional object of covariates to include in the output. If included, the covariates object must include a column that matches the sample.names argument input exactly in length and order.
# start.position  specify the well to start injections.  The default position is Plate 1, position A1 (P1-A1).  This can be changed to a new starting position, i.e. P2-A1 to start on Plate 2.  Alternatively, the name of a column in the covariates object containing Plate positions using P#-[LETTER]# notation can be used to manually specifiy every position.
# data.file.path  the desired file path to be read by the Mass Spec.  The default is D:\MassHunter\Data\Data_, where MMDD is appended after the underscore.
# file.date Date to append to the file path in mmddyy format.  If left blank, the default is to use the current date.
# ms.method Append the method to the Final Path specification.  Default is NULL.
# ion.mode  Append the mode to the Final Path specification.  Default is NULL.
# project Append the project to the Final Path specification.  Default is NULL.
# block Append the block to the Final Path specification.  Default is NULL.
# other Append other information to the Final Path specification.  Default is NULL.
# random.samples  Randomize the sample order.  Default is FALSE, leaving the samples in the order specified above.  Set to TRUE to randomize all samples or speci
# output.file
# output.path

# examples
# minumum working example
# msWorklist(initials="JAM", sample.names=rep(c("case", "control"), 3))



msWorklist <- function(initials=NULL, sample.names=NULL, covariates=NULL, start.position="P1-A1", data.file.path=file.path("D:", "MassHunter", "Data", "Data_", fsep="\\"), file.date="mmddyy", ms.method=NULL, ion.mode=NULL, project=NULL, block=NULL, other=NULL, random.samples=FALSE, output.file=FALSE, output.path=file.path("~", "Desktop", "worklist")) {
  
  if(is.null(sample.names)) {
    stop("Error: sample.names must be specified")
  }
  
  else if(is.null(covariates)) {
    sample.names <- sample.names
  }
  
  else {
    if(!is.data.table(covariates)) {
      covariates <- data.table(covariates)
    }
    
    if(length(sample.names)==nrow(covariates)) {
      sample.names <- sample.names
    }
    
    else {
 #     tryCatch(is.vector(covariates[, get(sample.names)]), finally=print("sample.names is neither a vector of sample names nor a column name in your covariates"))
      sample.col <- sample.names
      sample.names <- covariates[, get(sample.names)]
    }
  }
  
  pp <- setorder(data.table(expand.grid(LETTERS[1:8], 1:9)), "Var1")
  pp <- data.table(reshape2::melt(list(P1=pp, P2=pp), id.vars=1:2))
  pp[, position := paste0(L1, "-", Var1, Var2)]
  
  
  if(length(start.position) == 1 & all(start.position %in% "P1-A1")) {
    plate.position <- pp[1:length(sample.names), position]
  }
  
  else if(length(start.position) > 1 & (length(start.position) == length(sample.names)) & all(isTRUE(grepl("P[1-9]-[A-G][1-9]", start.position)))) {
    plate.position <- start.position
  }
    
  else if(length(start.position) == 1 & start.position != "P1-A1" & grepl("P[1-9]-[A-G][1-9]", start.position)) {
    start.index <- which(pp[, position]==start.position)
    if((start.index + length(sample.names)) > 144) {stop("Not enough positions in the plate if you start at the requested position")}
    plate.position <- pp[start.index:(start.index + (length(sample.names) - 1)), position]
  }
  
  else {
    stop("Error: the start.position argument is not correctly specified")
  }
  
  
  counter <- sprintf("%03d", 1:length(sample.names))
  
  
  if(is.null(initials) | is.null(sample.names)) {
    stop("Error: initials and sample.names arguments must be included")
  }
     
     else if(file.date=="mmddyy") {
       file.data <- file.path("", format(Sys.time(), "%m%d%y"), fsep="\\")
       path.date <- paste0(data.file.path, format(Sys.time(), "%m%d"))
     }
     
     else {
       if(nchar(file.date==6)) {
         file.date <- file.date
         path.date <- gsub("..$", "", file.date)
       }
       else {stop("The file.date argument must be either mmddyy to use the today's date, or must be a user defiled date of the format mmddyy")}
     }  
     
  
     if(isFALSE(random.samples)) {"Samples will not be randomized in the worklist"}
  
     else if(isTRUE(random.samples)) {
       print("All samples will be randomized")
       sample.names <- sample(sample.names)
     }
  
     else if(length(sample.names) <= length(random.samples)) {stop("The number of samples to randomized is greater than the number of samples")}
  
     else {
       sample.names[random.samples] <- sample(sample.names[random.samples])
     }
  
      if(is.data.table(covariates)) {
        covariates <- covariates[order(match(get(sample.col), sample.names)),]
    }
     
  
    ms.details <- c(ms.method, project, block, ion.mode, other)
    
    if(!is.null(ms.details)) {
      ms.details <- paste0(ms.details, collapse="_")
      ms.details <- paste0("_", ms.details)
    }
    
    
     worklist <- data.table(
       "Plate Position"=plate.position,
       Counter=paste0(initials, counter),
       Injection=sample.names,
       "Letter Code"=0,
       "Injection Code"=sample.names,
       " "="",
       "Final Path"=paste0(path.date, file.data, initials, counter, "_", sample.names, ms.details),
       covariates
     )
     
     if(output.file==FALSE) {worklist}
     
     else {
     fwrite(worklist, file=paste0(output.path, initials, format(Sys.time(), "%m%d%y"), ".csv"))
     }
     
}

###########################################################################