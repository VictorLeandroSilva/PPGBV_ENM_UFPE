### script download occurrences - spocc ###


## memory
rm(list = ls())

## packages

library(sf)
library(tidyverse)
library(spThin)
library(CoordinateCleaner)


###---------------------------------------------------------------------------------------###
# dir geral
pacth_01 = "F:/Mode_bird_passado/Occ"
setwd(pacth_01)
dir()

li <- dir(pattern = ".csv")

###---------------------------------------------------------------------------------------###
i <- 1
while (i < 17) {

  ## occ
  # directory
  setwd(pacth_01)
  sp <- read_csv2(li[i])
  tx <- unlist(stringr::str_split(li[i],'.csv'))
  tx <- unique(tx[[1]])
  ## clear data
  
  # 1. registers and date
  occ.cl <- sp %>% 
    dplyr::distinct(longitude, latitude, .keep_all = TRUE) %>% # remove duplicates
    dplyr::filter(!is.na(longitude)) %>% # remove Longitude with NAs
    dplyr::filter(!is.na(latitude)) #%>%
    #filter(Longitude >= -117 & Longitude <= -32 & Latitude >= -56 & Latitude <= 30) %>%
    #drop_na()#%>% # remove Latitude with NAs
    #dplyr::filter(date > "1990-01-01") # filter by date
  occ.cl
  occ.cl <- as.data.frame(occ.cl)
###---------------------------------------------------------------------------------------###
  # 2. CoordinateCleaner
  cl <- clean_coordinates(x = occ.cl, 
                          lon = "longitude",
                          lat = "latitude",
                          species = "name",
                          tests = c("capitals", 
                                    "centroids","institutions", 
                                    "outliers", "seas", 
                                    "zeros"))

  ###---------------------------------------------------------------------------------------###
  thinned_dataset_full <-
    thin(loc.data = cl, 
          lat.col = "latitude", long.col = "longitude", 
          spec.col = "name", 
          thin.par = 10, reps = 100, 
          locs.thinned.list.return = TRUE, 
          write.files = FALSE, 
          write.log.file = FALSE)
  
  df <- thinned_dataset_full[[1]] %>%
    drop_na() %>%
    mutate(name = tx)

  # export
  pacth_04 = "F:/Mode_bird_passado/Occ_spThin"
  setwd(pacth_04)
  readr::write_csv(df, paste0(tx,".csv"))
  getwd()

  i <- i+1
}
###---------------------------------------------------------------------------------------###
