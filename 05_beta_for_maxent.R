### script beta for maxent ###

# Victor Leandro Silva
# 04-12-2025

rm(list = ls())

# packages
library(dismo)
library(raster)
library(tidyverse)
library(geosphere)
library(cluster)
library(tripack)
library(terra)
library(sf)

###---------------------------------------------------------------------------###

## import data
# occ
# directory
pacht = "F:/Mode_bird_caatinga/Occ_spThin"
setwd(pacht)
dir()

ti <- dir(pattern = ".csv")

w = 1
while (w < 440) {
  setwd(pacht)
  # occurrences
  occ <- readr::read_csv2(ti[w])
  tx <- unlist(stringr::str_split(ti[w],'.csv'))
  tx <- unique(tx[[1]])
  
  ###---------------------------------------------------------------------------###
  ### List variable per species
  pacht_01 = "F:/Mode_bird_caatinga"
  setwd(pacht_01)
  dir()
  var_sp <- read_csv2("Species_variables.csv")
  
  ## shape for native range
  setwd("F:/Mode_bird_caatinga/shape_buffer")
  range.output <- st_read(paste(tx,".shp"))
  
  # select list species 
  da_cor <- var_sp %>%
    filter(taxa == tx)
  da_cor
  
  ## variables presente
  # directory
  pacht_02 = "F:/Mode_bird_caatinga/variables/Global"
  setwd(pacht_02)
  
  # import rasters
  var <- raster::stack(da_cor$variable)
  var <- terra::crop(var,range.output)%>%
    mask(range.output)

  
  ###---------------------------------------------------------------------------###
  ### preparing data - train and test presence data
  xy <- occ %>% 
    dplyr::select(Longitude, Latitude) %>%
    data.frame()
  xy
  
  ## coordinates for background
  bc.species <- read_csv2(paste(tx,".csv"))
  bc.species
  colnames(bc.species) <- c("Longitude", "Latitude")
  bc.species
  
  
  ###---------------------------------------------------------------------------###
  setwd("F:/Mode_bird_caatinga/maxent_AIC")
  dir.create(paste(tx))
  
  folders <- list.dirs(path = getwd())
  
  ##make sequence of betas to use
  betas <- array(dim = c(24, 2))
  betas[,1] <- "betamultiplier="
  betas[,2] <- c(seq(0.2,1, 0.2), seq(2, 20, 1))
  betas <- data.frame(betas)
  betas[,3] <- paste(betas[,1], betas[,2],sep = '')
  names(betas)[3] <- 'setbeta'
  betas[,2] <- as.character(betas[,2])
  
  setwd(folders[grep(tx,folders)][1])  
  allbetas <- data.frame(array(dim = c(24, 7)))
  names(allbetas) <- c('species','beta','no.params','no.pres','loglik','AIC','AICc')
  allbetas[,1] <- tx
  
  k = 1
  for (k in 1:nrow(betas)){
    xm <- maxent(x = var, p = xy, a =bc.species, 
                 args = c(betas[k,"setbeta"],"responsecurves=TRUE",
                          "writebackgroundpredictions=TRUE"), 
                 path = folders[grep(tx,folders)][1])
    
    save(xm, file = paste(tx, betas[k,"X2"], "xm.RData", sep = '_'))
    
    #get lambdas info out of xm
    lambdas <- data.frame(strsplit(xm@lambdas, ','))
    lambdas <- t(lambdas)
    lambdas <- data.frame(lambdas)
    rownames(lambdas) <- 1:nrow(lambdas)
    #vitalconstants <- lambdas[(nrow(lambdas)-3):nrow(lambdas),1:2]
    lambdas <- lambdas[-((nrow(lambdas)-3):nrow(lambdas)),]
    colnames(lambdas) <- c('variable','lambda_estimate','min','max')
    lambdas$lambda_estimate <- as.numeric(as.character(lambdas$lambda_estimate))
    
    #read and write predictions at presences
    pres.raw <- read.csv('species_samplePredictions.csv')
    write.csv(pres.raw,paste(tx, betas[k,"X2"], "pres.predictions.csv", sep = '_') )
    
    #calculate AICc
    no.params <- length(which(lambdas$lambda_estimate != 0))
    no.pres <- xm@results[1]
    loglik <- sum(log(pres.raw$Raw.prediction))
    AIC <- (2*no.params) -(2*loglik)
    AICc <- AIC + (((2*no.params)*(no.params+1))/(no.pres-no.params-1))
    allbetas[k,2:7] <-c(betas[k,"X2"], no.params, no.pres, loglik, AIC, AICc)
  }
  write.csv(allbetas, file = paste(tx,"allbetas.csv", sep="_"))
  
  #make output data frame for beta results
  bestbetas <- data.frame(array(dim = c(31, 5)))
  names(bestbetas) <- c('species','no.pres','no.params default','no.params best','bestbeta')
  
  
  i = 1
  for (i in 1:31){
    #load beta file
    inpath <- folders[grep(tx,folders)][1]
    f <- list.files(path = inpath, pattern = 'allbetas')
    setwd(inpath)
    data <- read.csv(f)
    
    
    bestbetas[i,1] <- as.character(data$species[1])
    bestbetas[i,2] <- data$no.pres[1]
    bestbetas[i,3] <- data[which(data$beta == 1),'no.params']
    
    if(max(data$no.pres) > min(data$no.params))
      bestbetas[i,5] <- min(data[which(data$AICc == min(data[which(data$no.params < data$no.pres&data$no.params >0),'AICc'])),'beta'])
    
    if((max(data$no.pres) > min(data$no.params)))
      bestbetas[i,4] <- data[which(data$beta == bestbetas[i,5]),'no.params']
  }
  
  #load beta file
  inpath <- folders[grep(tx,folders)][1]
  f <- list.files(path = inpath, pattern = 'allbetas')
  setwd(inpath)
  data <- read.csv(f)
  
  pdf(file = paste(tx,"betaplots.pdf",sep = '_'))
  par(mfrow = c(1,2))
  plot(data$no.params, data$loglik, main = tx, ylab = "LogLik", xlab = 'No. Parameters', sub = paste("Best Beta =",bestbetas$bestbeta[i], sep = ' '), type = 'o')
  plot(data$no.params, data$AICc, main = tx, ylab = "AICc", xlab = 'No. Parameters', sub = paste("Best Beta =",bestbetas$bestbeta[i], sep = ' '), type = 'o')
  dev.off()