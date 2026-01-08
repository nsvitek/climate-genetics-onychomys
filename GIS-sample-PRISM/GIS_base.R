# # Base script of family to process environmental data from a series of localities.

# # Dependencies ------
library(dismo) #circles
library(dplyr)
library(terra)
library(tidyterra)
library(sf)
library(ggplot2)
# library(reshape2)
library(readxl) #used in sourced scripts: GIS_specimens_[critter name]
library(sp)

scriptsdir<-"C://scripts/climate-genetics-onychomys/GIS-sample-PRISM"
datadir<-"D:/Dropbox/Documents/Dissertation/modern/onychomys_leucogaster"

#lost packages ----
# library(geosphere)
# library(gtools)
# library(maptools)
# library(raster)
# library(rasterVis)
# library(rgdal)
# library(rgeos)
# library(vegan)

# # Load locality coordinates -------
setwd(scriptsdir)
source("GIS_specimens_oleu.R") #makes specimen_coords, or cleaned coordinates for specimens

# incorporate specimen location uncertainty (coordinateuncertaintyinmeters) -----
# Make coordinates into circles and put everything in one datum & projection
specimen_circles<-list()
for (i in 1:nrow(specimen_coords)){
  specimen_circles[[i]]<-c(specimen_coords$decimallongitude[i],specimen_coords$decimallatitude[i]) %>%
    matrix(.,ncol=2) %>%
    circles(.,d=specimen_coords$coordinateuncertaintyinmeters[i],lonlat=T) %>%
    .@polygons
}
specimen_circles<-do.call(bind,specimen_circles)

# TODO: deal with growing season duration separately: needs interpolation ----
#load the map of updated growing season duration (somewhere along the way, first draft of GSD looked weird)
setwd(paste(datadir,"/../environment",sep=""))
phenology<-rast("dur_mean.tif")
# #check
# plot(phenology)
# points(specimen_coords$decimallongitude,specimen_coords$decimallatitude)
# plot(specimen_circles, add=TRUE, col="orange")

#interpolate NAs
phenology_int<-focal(phenology,fun=mean, NAonly=T, na.rm=T)
for (j in 1:50){phenology_int<-focal(phenology_int,fun=mean, NAonly=T, na.rm=T)}
# #check 
# plot(phenology_int)
# points(specimen_coords$decimallongitude,specimen_coords$decimallatitude, pch=16, col="red")

# load in other environmental data  -----
# source("GIS_map-load.R") #read and process maps of environmental data
#Instead, do this: 
setwd(paste(datadir,"/../environment",sep=""))
most.maps<-list.files(getwd(),pattern = "environment*.*\\.tif$") %>% stack %>% rast

#project the growing season duration map so it matches the other maps
gsd.map<-project(phenology_int,most.maps[[1]],method="cubic")
#combine the two map sets into one object
all.maps<-c(most.maps,gsd.map)

# pull and average data for each circle ---
#PROBLEM: it's extracting the point, not taking the average
specimen_vals<-terra::extract(all.maps, vect(specimen_circles),fun="mean",na.rm=T,  weights=TRUE, exact=TRUE, touches=TRUE) 

#put specimen names as row names
row.names(specimen_vals)<-specimen_coords$filename

#simplify column names WORK HERE
colnames(specimen_vals)
colnames(specimen_vals)<-c("ID","landcover",
                           "net_primary_productivity","SKIP_GSD",
                           "NDVI_amp","NDVI_cumulative",
                           "NDVI_max","NDVI_max_time",
                           "season_end_NDVI","season_end_time",
                           "season_start_NDVI","seaon_start_time",
                           "dew_point_temperature_mean","elevation",
                           "precipitation_mean","temperature_max",
                           "temperature_mean","temperature_min",
                           "vapor_pressure_max","vapor_pressure_min","growing_season_duration")

# #evidence of a problem
# ggplot(data=specimen_vals,aes(x=SKIP_GSD,y=growing_season_duration)) + geom_point()

specimen_trim<-specimen_vals %>% select(c(dew_point_temperature_mean,precipitation_mean,temperature_max,temperature_mean,
                                          temperature_min,vapor_pressure_max,vapor_pressure_min, net_primary_productivity,
                                          growing_season_duration,elevation))

#put together all parts of dataset
specimen_environment<-cbind(specimen_coords[,2:ncol(specimen_coords)],specimen_trim)

# Save environmental data as a table -------
setwd(datadir)
write.csv(specimen_environment,"oleu_environment_2026_larger_uncertainty.csv",quote=FALSE,row.names=TRUE)
