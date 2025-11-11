### script enm dismo - single algorithm ###

# Victor Leandro Silva
# 04-12-2025

rm(list = ls())

# packages
library(dismo)
library(raster)
Sys.setenv(JAVA_HOME="C:/Program Files/Java/jre1.8.0_451")
options(java.parameters = "-Xmx2g")
library(rJava)
library(tidyverse)
library(raster)
library(tidyr)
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

## variables for predict area (caatinga)
# directory
setwd("F:/Mode_bird_caatinga/variables/Caatinga/Current")
# import rasters
var.caatinga <- raster::stack(da_cor$variable)

##  2. future variable
#sp245_2041_2060
setwd("F:/Mode_bird_caatinga/variables/Caatinga/ssp245_2041-2060")
ssp245_2041_2060_caa <- raster::stack(da_cor$variable)

setwd("F:/Mode_bird_caatinga/variables/Neotropico/ssp245_2041-2060")
ssp245_2041_2060_neo <- raster::stack(da_cor$variable)%>%
  terra::crop(range.output) %>%
  mask(range.output)

#ssp245_2081_2100
setwd("F:/Mode_bird_caatinga/variables/Caatinga/ssp245_2081-2100")
ssp245_2081_2100_caa  <- raster::stack(da_cor$variable)

setwd("F:/Mode_bird_caatinga/variables/Neotropico/ssp245_2081-2100")
ssp245_2081_2100_neo  <- raster::stack(da_cor$variable)%>%
  terra::crop(range.output) %>%
  mask(range.output)

#ssp370_2041_2060
setwd("F:/Mode_bird_caatinga/variables/Caatinga/ssp370_2041-2060")
ssp370_2041_2060_caa <- raster::stack(da_cor$variable)

setwd("F:/Mode_bird_caatinga/variables/Neotropico/ssp370_2041-2060")
ssp370_2041_2060_neo  <- raster::stack(da_cor$variable)%>%
  terra::crop(range.output) %>%
  mask(range.output)

#ssp370_2081_2100
setwd("F:/Mode_bird_caatinga/variables/Caatinga/ssp370_2081-2100")
ssp370_2081_2100_caa  <- raster::stack(da_cor$variable)

setwd("F:/Mode_bird_caatinga/variables/Neotropico/ssp370_2081-2100")
ssp370_2081_2100_neo  <- raster::stack(da_cor$variable)%>%
  terra::crop(range.output) %>%
  mask(range.output)

#ssp585_2041-2060
setwd("F:/Mode_bird_caatinga/variables/Caatinga/ssp585_2041-2060")
ssp585_2041_2060_caa  <- raster::stack(da_cor$variable)

setwd("F:/Mode_bird_caatinga/variables/Neotropico/ssp585_2041-2060")
ssp585_2041_2060_neo  <- raster::stack(da_cor$variable)%>%
  terra::crop(range.output) %>%
  mask(range.output)

#ssp585_2081-2100
setwd("F:/Mode_bird_caatinga/variables/Caatinga/ssp585_2081-2100")
ssp585_2081_2100_caa  <- raster::stack(da_cor$variable)

setwd("F:/Mode_bird_caatinga/variables/Neotropico/ssp585_2081-2100")
ssp585_2081_2100_neo  <- raster::stack(da_cor$variable)%>%
  terra::crop(range.output) %>%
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

###---------------------------------------------------------------------------###
### enms ###
setwd("F:/Mode_bird_caatinga")
  Maxent <- maxent(var,xy, a = bc.species, args = c(betas[which(betas$X2 == bestbetas[i,"bestbeta"]),"setbeta"],
                                                    "outputformat=logistic", "responsecurves=true", 
                                    "writebackgroundpredictions","replicates=10"), 
                                    path=paste(getwd(),"/Results/", tx, sep=""))
  
  # Range map current
  r.pres <- predict(Maxent,var)
  ##average rasters from each replicate to get single suitability map
  r.pres <- stackApply(r.pres, 
                       indices = rep(1,nlayers(r.pres)), 
                       fun = "mean", na.rm = T)
  #current
  writeRaster(r.pres,filename=paste(getwd(),"/Results_global/Current/",tx, ".tif", sep=""), overwrite=T)
  rm(r.pres)
  
  # Predict Caatinga
  r.pres.caa <- predict(Maxent,var.caatinga)
  ##average rasters from each replicate to get single suitability map
  r.pres.caa <- stackApply(r.pres.caa, 
                           indices = rep(1,nlayers(r.pres.caa)), 
                           fun = "mean", na.rm = T)
  #current
  writeRaster(r.pres.caa,filename=paste(getwd(),"/Results_caatinga/Current/",tx, ".tif", sep=""), overwrite=T)
  rm(r.pres.caa)
  
  # Range map ssp245_2041-2060
  r.ssp245_2041_2060_neo <- predict(Maxent,ssp245_2041_2060_neo)
  ##average rasters from each replicate to get single suitability map
  r.ssp245_2041_2060_neo <- stackApply(r.ssp245_2041_2060_neo, 
                                       indices = rep(1,nlayers(r.ssp245_2041_2060_neo)), 
                                       fun = "mean", na.rm = T)
  writeRaster(r.ssp245_2041_2060_neo,filename=paste(getwd(),"/Results_global/ssp245_2041-2060/",tx, ".tif", sep=""), overwrite=T)
  rm(r.ssp245_2041_2060_neo)
  
  # Predict Caatinga
  r.ssp245_2041_2060_caa <- predict(Maxent,ssp245_2041_2060_caa)
  ##average rasters from each replicate to get single suitability map
  r.ssp245_2041_2060_caa <- stackApply(r.ssp245_2041_2060_caa, 
                                       indices = rep(1,nlayers(r.ssp245_2041_2060_caa)), 
                                       fun = "mean", na.rm = T)
  writeRaster(r.ssp245_2041_2060_caa,filename=paste(getwd(),"/Results_caatinga/ssp245_2041-2060/",tx, ".tif", sep=""), overwrite=T)
  rm(r.ssp245_2041_2060_caa)
  
  # Range map ssp245_2081-2100
  r.ssp245_2081_2100_neo <- predict(Maxent,ssp245_2081_2100_neo)
  ##average rasters from each replicate to get single suitability map
  r.ssp245_2081_2100_neo <- stackApply(r.ssp245_2081_2100_neo, 
                                       indices = rep(1,nlayers(r.ssp245_2081_2100_neo)), 
                                       fun = "mean", na.rm = T)
  writeRaster(r.ssp245_2081_2100_neo,filename=paste(getwd(),"/Results_global/ssp245_2081-2100/",tx, ".tif", sep=""), overwrite=T)
  rm(r.ssp245_2081_2100_neo)
  
  # Predict Caatinga
  r.ssp245_2081_2100_caa <- predict(Maxent,ssp245_2081_2100_caa)
  ##average rasters from each replicate to get single suitability map
  r.ssp245_2081_2100_caa <- stackApply(r.ssp245_2081_2100_caa, 
                                       indices = rep(1,nlayers(r.ssp245_2081_2100_caa)), 
                                       fun = "mean", na.rm = T)
  writeRaster(r.ssp245_2081_2100_caa,filename=paste(getwd(),"/Results_caatinga/ssp245_2081-2100/",tx, ".tif", sep=""), overwrite=T)
  rm(r.ssp245_2081_2100_caa)
  
  # Range map ssp370_2041-2060
  r.ssp370_2041_2060_neo <- predict(Maxent,ssp370_2041_2060_neo)
  ##average rasters from each replicate to get single suitability map
  r.ssp370_2041_2060_neo <- stackApply(r.ssp370_2041_2060_neo, 
                                       indices = rep(1,nlayers(r.ssp370_2041_2060_neo)), 
                                       fun = "mean", na.rm = T)
  writeRaster(r.ssp370_2041_2060_neo,filename=paste(getwd(),"/Results_global/ssp370_2041-2060/",tx, ".tif", sep=""), overwrite=T)
  rm(r.ssp370_2041_2060_neo)
  
  # Predict Caatinga
  r.ssp370_2041_2060_caa <- predict(Maxent,ssp370_2041_2060_caa)
  ##average rasters from each replicate to get single suitability map
  r.ssp370_2041_2060_caa <- stackApply(r.ssp370_2041_2060_caa, 
                                       indices = rep(1,nlayers(r.ssp370_2041_2060_caa)), 
                                       fun = "mean", na.rm = T)
  writeRaster(r.ssp370_2041_2060_caa,filename=paste(getwd(),"/Results_caatinga/ssp370_2041-2060/",tx, ".tif", sep=""), overwrite=T)
  rm(r.ssp370_2041_2060_caa)
  
  # Range map ssp370_2081-2100
  r.ssp370_2081_2100_neo <- predict(Maxent,ssp370_2081_2100_neo)
  ##average rasters from each replicate to get single suitability map
  r.ssp370_2081_2100_neo <- stackApply(r.ssp370_2081_2100_neo, 
                                       indices = rep(1,nlayers(r.ssp370_2081_2100_neo)), 
                                       fun = "mean", na.rm = T)
  writeRaster(r.ssp370_2081_2100_neo,filename=paste(getwd(),"/Results_global/ssp370_2081-2100/",tx, ".tif", sep=""), overwrite=T)
  rm(r.ssp370_2081_2100_neo)
  
  # Predict Caatinga
  r.ssp370_2081_2100_caa <- predict(Maxent,ssp370_2081_2100_caa)
  ##average rasters from each replicate to get single suitability map
  r.ssp370_2081_2100_caa <- stackApply(r.ssp370_2081_2100_caa, 
                                       indices = rep(1,nlayers(r.ssp370_2081_2100_caa)), 
                                       fun = "mean", na.rm = T)
  writeRaster(r.ssp370_2081_2100_caa,filename=paste(getwd(),"/Results_caatinga/ssp370_2081-2100/",tx, ".tif", sep=""), overwrite=T)
  rm(r.ssp370_2081_2100_caa)
  
  # Range map ssp585_2041-2060
  r.ssp585_2041_2060_neo <- predict(Maxent,ssp585_2041_2060_neo)
  ##average rasters from each replicate to get single suitability map
  r.ssp585_2041_2060_neo <- stackApply(r.ssp585_2041_2060_neo, 
                                       indices = rep(1,nlayers(r.ssp585_2041_2060_neo)), 
                                       fun = "mean", na.rm = T)
  writeRaster(r.ssp585_2041_2060_neo,filename=paste(getwd(),"/Results_global/ssp585_2041-2060/",tx, ".tif", sep=""), overwrite=T)
  rm(r.ssp585_2041_2060_neo)
  
  # Predict Caatinga
  r.ssp585_2041_2060_caa <- predict(Maxent,ssp585_2041_2060_caa)
  ##average rasters from each replicate to get single suitability map
  r.ssp585_2041_2060_caa <- stackApply(r.ssp585_2041_2060_caa, 
                                       indices = rep(1,nlayers(r.ssp585_2041_2060_caa)), 
                                       fun = "mean", na.rm = T)
  writeRaster(r.ssp585_2041_2060_caa,filename=paste(getwd(),"/Results_caatinga/ssp585_2041-2060/",tx, ".tif", sep=""), overwrite=T)
  rm(r.ssp585_2041_2060_caa)
  
  # Range map ssp585_2081-2100
  r.ssp585_2081_2100_neo <- predict(Maxent,ssp585_2081_2100_neo)
  ##average rasters from each replicate to get single suitability map
  r.ssp585_2081_2100_neo <- stackApply(r.ssp585_2081_2100_neo, 
                                       indices = rep(1,nlayers(r.ssp585_2081_2100_neo)), 
                                       fun = "mean", na.rm = T)
  writeRaster(r.ssp585_2081_2100_neo,filename=paste(getwd(),"/Results_global/ssp585_2081-2100/",tx, ".tif", sep=""), overwrite=T)
  rm(r.ssp585_2081_2100_neo)
  
  # Predict Caatinga
  r.ssp585_2081_2100_caa <- predict(Maxent,ssp585_2081_2100_caa)
  ##average rasters from each replicate to get single suitability map
  r.ssp585_2081_2100_caa <- stackApply(r.ssp585_2081_2100_caa, 
                                       indices = rep(1,nlayers(r.ssp585_2081_2100_caa)), 
                                       fun = "mean", na.rm = T)
  writeRaster(r.ssp585_2081_2100_caa,filename=paste(getwd(),"/Results_caatinga/ssp585_2081-2100/",tx, ".tif", sep=""), overwrite=T)
  rm(r.ssp585_2081_2100_caa)
  
  
  #Binirio presente global
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_global/Current/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Global/Current/",tx,".tif",sep=""), overwrite=T)
  #Binirio presente Caatinga
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_caatinga/Current/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Caatinga/Current/",tx,".tif",sep=""), overwrite=T)
  
  #Binirio ssp245_2041-2060 global
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_global/ssp245_2041-2060/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Global/ssp245_2041-2060/",tx,".tif",sep=""), overwrite=T)
  #Binirio ssp245_2041-2060 Caatinga
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_caatinga/ssp245_2041-2060/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Caatinga/ssp245_2041-2060/",tx,".tif",sep=""), overwrite=T)
  
  #Binirio ssp245_2081-2100 global
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_global/ssp245_2081-2100/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Global/ssp245_2081-2100/",tx,".tif",sep=""), overwrite=T)
  #Binirio ssp245_2041-2060 Caatinga
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_caatinga/ssp245_2081-2100/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Caatinga/ssp245_2081-2100/",tx,".tif",sep=""), overwrite=T)
  
  #Binirio ssp370_2041-2060 global
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_global/ssp370_2041-2060/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Global/ssp370_2041-2060/",tx,".tif",sep=""), overwrite=T)
  #Binirio ssp245_2041-2060 Caatinga
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_caatinga/ssp370_2041-2060/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Caatinga/ssp370_2041-2060/",tx,".tif",sep=""), overwrite=T)
  
  #Binirio ssp370_2081-2100 global
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_global/ssp370_2081-2100/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Global/ssp370_2081-2100/",tx,".tif",sep=""), overwrite=T)
  #Binirio ssp370_2081-2100 Caatinga
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_caatinga/ssp370_2081-2100/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Caatinga/ssp370_2081-2100/",tx,".tif",sep=""), overwrite=T)
  
  #Binirio ssp585_2041-2060 global
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_global/ssp585_2041-2060/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Global/ssp585_2041-2060/",tx,".tif",sep=""), overwrite=T)
  #Binirio ssp585_2041-2060 Caatinga
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_caatinga/ssp585_2041-2060/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Caatinga/ssp585_2041-2060/",tx,".tif",sep=""), overwrite=T)
  
  #Binirio ssp585_2081-2100 global
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_global/ssp585_2081-2100/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Global/ssp585_2081-2100/",tx,".tif",sep=""), overwrite=T)
  #Binirio ssp585_2081-2100 Caatinga
  results<-read.csv(paste(getwd(),"/Results/", tx,"/","maxentResults.csv",sep=""),h=T) ## open .csv file that contains threshold value
  r<-raster(paste(getwd(),"/Results_caatinga/ssp585_2081-2100/",tx,".tif",sep="")) ## creates raster objects
  bin05<-r>results$X10.percentile.training.presence.Logistic.threshold
  writeRaster(bin05,filename=paste(getwd(),"/binarios/Caatinga/ssp585_2081-2100/",tx,".tif",sep=""), overwrite=T)
  
  
  # 2.3 evaluation
  wd <- paste(getwd(),"/Results/", tx, sep="")
  setwd(wd)
  getwd()
  
  files<-list.files(pattern="_samplePredictions.csv")# select only the file with samplePredictions name
  filesname<-sub("_samplePredictions.csv","",files)# delete the "samplePredictions" from your file name
  tss_rep <- as.data.frame(matrix(ncol = 1, nrow = 0))# create a data frame with one column
  colnames(tss_rep)<-c("tss")# name the column TSS
  
  lapply(filesname, function(name){
    
    sp<-name
    
    presence <- read.csv(paste(sp,"_samplePredictions.csv",sep=""))
    background <- read.csv(paste(sp,"_backgroundPredictions.csv",sep=""))
    pp <- presence$Logistic.prediction      # get the column of predictions
    testpp <- pp[presence$Test.or.train=="test"]    # select only test points
    bb <- background$Logistic
    max_res<-read.csv("maxentResults.csv")
    
    names(max_res)[79]<-"thresh"
    threshold1<-max_res[,c("Species","thresh")]
    threshold<-threshold1[,2]
    
    lowtest<-length(which(testpp <= threshold))
    hightest<-length(which(testpp >= threshold))
    highbb<-length(which(bb >= threshold))
    lowbb<-length(which(bb <= threshold))
    
    sensitivity<-(hightest)/(hightest+lowtest)
    specificity<-(lowbb)/(highbb+lowbb)
    
    tss<-sensitivity+specificity-1
    
    tsssp<-as.data.frame(sp)
    tsssp[1]<-tss
    colnames(tsssp)<-c("tss")
    
    rbind(tss_rep,tsssp)->>tss_rep
    write.csv(tss_rep,file="TSS.csv")
  })
  w <- w + 1
  
}
 

