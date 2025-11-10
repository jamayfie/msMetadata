###########################################################################
##### Parse a .d file for metadata

# arguments:
# path.d  file path to a .d file to parse
# ion.mode  specify "positive", "negative", or a file path to an mzML/mzXML file to parse ion polarity, preferably the same sample as the .d file in path.d
# output.path desired path for the output file.  The default puts a file named metadata_hhmmss_mmddyy.txt on the desktop of a Mac, but will fail on a PC because there isn't a Desktop folder.  The path and the name of the file can be changed, but a time and date stamp is always appended to avoid overwriting previous files.

# examples
# positive mode, normal phase
# dParse("~/Desktop/051719AKR08_Rv_1.d", ion.mode="positive) 
# positive mode, reversed phase, using the corresponding mzXML file to parse ion mode
# dParse("~/Desktop/010925IGO005_RP_EBC_PilotIII_135A_pos.d", ion.mode="~/Desktop/010925IGO005_RP_EBC_PilotIII_135A_pos.mzXML") 
# negative mode, changing the output file location and name
# dParse("~/Desktop/012225TC43_RPQ2_Blank_neg.d", ion.mode="~/Desktop/012225TC43_RPQ2_Blank_neg.mzML", output.path="~/my_folder/report") 


dParse <- function(path.d, ion.mode=c("positive", "negative", "path.to.mzXML.file"), output.path=file.path("~", "Desktop", "metadata")) {
  
  require(xml2)
  require(XML)

  if (is.null(ion.mode) | length(ion.mode) > 1) {
    stop("'ion.mode' argument must be specified as: 'positive','negative', 'or must be a path to an mzXML/mzML file to parse the ion mode'")
  }
  else if (ion.mode %in% "positive" | ion.mode %in% "negative") {
    xml_polarity <- ion.mode
    print(paste0(ion.mode, " ion mode selected and will appear on the metadata besed on this input.  To parse the ion mode enter a path to an mzXML/mzML file instead."))
    }
  else if (grepl("mzXML$", ion.mode) | grepl("mzML$", ion.mode)) {
    xml_polarity <- readMSData(ion.mode, mode="onDisk")
    xml_polarity <- ifelse(polarity(xml_polarity)[1]==0, "negative", 
      ifelse(polarity(xml_polarity)[1]==1, "positive", "unknown"))
    if(xml_polarity=="unknown") {
      stop("ion mode could not be determined")
    }
    print(paste0(xml_polarity, " ion mode parsed from ", ion.mode))
  }
  else {stop("'ion.mode' argument must be specified as: 'positive','negative', 'or must be a path to an mzXML/mzML file to parse the ion mode'")
  }
  
  # list files in the AcqData folder
  files.d <- list.files(paste0(path.d, "/AcqData"), full.names=TRUE)
  
  # get device information from Devices.xml
  xml_data.devices <- xmlParse(files.d[grepl("Devices.xml", files.d)])
  
  device.df <- xmlToDataFrame(nodes=getNodeSet(xml_data.devices, "//Device"))
  device.dt <- data.table(device.df)[, .(Name, ModelNumber, SerialNumber)]
  
  # get method information from BinPump.xml
  files.m <- list.files(files.d[grepl("m$", files.d)], full.names=TRUE)
  
  # get injection info from HiP-ALS_1.xml
  xml_data.i <- xmlParse(files.m[grepl("ALS_1\\.xml", files.m)])
  data.injection <- data.table(xmlToDataFrame(nodes=getNodeSet(xml_data.i, "//Injection"))$InjectionVolume)
  setnames(data.injection, "V1", "volume (microliters)")
  
  xml_data.m <- xmlParse(files.m[grepl("BinPump.*xml", files.m)])
  data.m.df <- xmlToDataFrame(nodes=getNodeSet(xml_data.m, "//TimetableEntry"))
  data.m.flow <- data.table(data.m.df)[!is.na(Flow), .(Time, Flow)]
  data.m.percent <-  data.table(data.m.df)[!is.na(PercentA), .(Time, PercentA, PercentB)]
  data.m.dt <- data.m.flow[data.m.percent, on="Time"]
  
  # get solvent information from BinPump.xml
  data.m.solvent <- xmlToDataFrame(nodes=getNodeSet(xml_data.m, "//SolventComposition"))
  data.solvent.dt <- data.table(t(data.m.solvent))
  
  # data.solvent.dt[, composition := tstrsplit(V1, " ")[[2]]]
  # logic to estimate buffer composition
  data.solvent.dt[, composition := ifelse(grepl(" Hex.*(IPA|Propanol)", V1), "hexane:2-propanol", 
    ifelse(grepl("(CHEX|Cyclohexane).*(IPA|Propanol)|(IPA|Propanol).*(CHEX|Cyclohexane)", V1), "cyclohexane:2-propanol",
    ifelse(grepl("(Methanol|MeOH).*(H2O|water)|(H2O|water).*(Methanol|MeOH)", V1), "methanol:water", 
    ifelse(grepl("(Methanol|MeOH).*(IPA|Propanol)|(IPA|Propanol).*(Methanol|MeOH)", V1), "methanol:2-propanol", "unknown"))))]
  
  # ratios are correct but order and convention are a mess
  # replace based on protocol for Emilie method or reversed phase
  data.solvent.dt[, ratio := ifelse(grepl("methanol:2-propanol", composition), "30:70",
    ifelse(grepl("^hexane:2-propanol", composition), "70:30",
    ifelse(grepl("methanol:water", composition), "95:5",
    ifelse(grepl("cyclohexane:1-propanol", composition), "10:90", "unknown"
      ))))]
  
  # check ratios
  data.solvent.dt[, protocol := ifelse(grepl("methanol:2-propanol", composition) & grepl("30", V1), "normal phase Emilie method",
    ifelse(grepl("^hexane:2-propanol", composition) & grepl("30", V1), "normal phase Emilie method",
    ifelse(grepl("methanol:water", composition) & grepl("5|95", V1), "reversed phase",
    ifelse(grepl("cyclohexane:1-propanol", composition) & grepl("10|90", V1), "reversed phase", "unknown"
      ))))]

  # additives
  data.solvent.dt[, additives := ifelse(grepl("normal", protocol) & grepl("30", V1), "0.01% ammonium hydroxide; 0.02% formic acid",
    ifelse(grepl("reversed", protocol) & grepl("10", V1), "3mM ammonium formate",
      ifelse(grepl("reversed", protocol) & grepl("5", V1), "2mM ammonium formate", "unknown")))]
  
  # make text more human readable
  data.m.solvent <- data.solvent.dt[, V1 := NULL]
  

  # extrapolate column
  data.m.column <- ifelse(all(grepl("normal", data.solvent.dt[, protocol])==TRUE), "inertsil diol, 3 μM, 150 mm × 2.1 mm (GL Sciences)",
    ifelse(all(grepl("reversed", data.solvent.dt[, protocol])==TRUE), "Poroshell 120, 2.7 µm, 4.6 mm x 100 mm (Agilent)", "unknown"))
  
  
  # output
  metadata.list <- list(device.title=data.table(" "="Instrument metadata"),
    device=device.dt,
    mode.title=data.table(" "="Mode metadata"),                    
    mode=data.table("ion mode"=xml_polarity),
    injection.title=data.table(" "="Injection metadata"),
    injection=data.injection, 
    column.title=data.table(" "="Column metadata"),
    column=data.table(column=data.m.column), 
    method.title=data.table(" "="Method metadata"),
    method=data.m.dt, 
    solvent.title=data.table(" "="Solvent metadata"),
    solvent=data.m.solvent)
  
  
  withCallingHandlers(
    lapply(metadata.list, function(i) write.table(i, 
      file=paste0(output.path, format(Sys.time(), "_%H%M%S_%m%d%Y"), ".txt"), 
      append=T, sep="\t", quote=F, row.names=F, col.names=T)),
    warning = function(w) {
      if (grepl("appending column names to file", conditionMessage(w))) { 
        invokeRestart("muffleWarning")
      }
    })
  
  
  # warning messages
  ifelse(any(unlist(data.solvent.dt)=="unknown"), 
         "WARNING: unknown solvent, ratio, or protocol.  If you intentionally deviated from standard Emilie/normal or reversed phase method, reagents may not parse correctly.  Replace by hand or notify Jake.", 
         "The output file is data stamped to avoid rewriting files.  dParse attempts to detect the Emilie normal or reversed phase method with 95 methanol:5 water.  If successful, it replaces text parsed from the .d files with the standard protocol.  If unsuccessful, dParse attempts to flag the deviation.  If you intentionally deviated from expected  solvents, ratios, additives, or columns, fix by hand or ask to have a new protocol added to dParse.  Always check the output.")
  
}



###########################################################################