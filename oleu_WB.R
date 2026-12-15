#set file locations -----
# scriptsdir <- "C://cygwin/home/N.S/scripts/scripts"
scriptsdir <- "C://scripts/climate-genetics-onychomys"
# datadir <- "D:/Dropbox/Documents/Dissertation/modern/onychomys_leucogaster"
datadir <- "C:/Users/nsvit/Dropbox/Documents/Dissertation/modern/onychomys_leucogaster"

# source(paste(scriptsdir,"/erinaceomorph_dependencies.R",sep=""))
library(readxl)
library(dplyr)
library(ggplot2)
library(ggthemes) #also ptol
library(reshape2) #used in error eval
library(geomorph) #reading, formatting, analyzing morphometric data, two.b.pls
library(Rvcg) #importing/exporting 3d files
# library(plot3D)
library(scales) #for rescale for colors, not cutting anymore
library(khroma)
setwd(scriptsdir)
source("../observer-free-morphotype-characterization/rearrange3ddat.R")
source("../observer-free-morphotype-characterization/figpiece3d.R")

ncut<-256
raintable<-color("sunset")(ncut) #set gradient color scheme
ramp<-color("sunset")

# read in raw metadata ------
setwd(paste(datadir,"/output",sep=""))
raw_metadata<-read_excel(paste(datadir,"onychomys_ct.xlsx",sep="/"))
raw_metadata$gengroup<-substr(raw_metadata$population,1,2)

# read metadata/linear measurements ----
# takes raw_metadata from oleu_base. If not running those scrips, uncomment line below
# source(paste(scriptsdir,"/oleu_linear_error.R",sep=""))
# linear_metadata<-metadata %>% filter(is.na(m1_length_1)==FALSE) %>%
#   mutate(m1.length=(m1_length_1+m1_length_2+m1_length_3)/3,
#                  m1.width=(m1_width_1 + m1_width_2 + m1_width_3)/3)
# linear_metadata<-mutate(linear_metadata,m1.area=m1.length*m1.width,m1.proportion=m1.width/m1.length) %>%
#   select(.,filename,stateprovince,county,population,m1.length,m1.width,m1.area,m1.proportion,cropped)
# 
# # #exploration figures for linear data
# n<-nrow(raw_metadata) #number of specimens
# ggplot(data=linear_metadata,aes(x=m1.length,y=m1.width, color = population, fill=gengroup))+
#   geom_point(alpha=1,size=2)
# 
# ggplot(data=linear_metadata,aes(x=population,y=m1.area, fill=gengroup))+
#   geom_boxplot()
# 
# ggplot(data=linear_metadata,aes(x=population,y=m1.proportion, fill=gengroup))+
#   geom_violin()

# #proportions look slightly different between Colorado Plateao and Interior Plains. Really?
# aov(data=linear_metadata[which(linear_metadata$gengroup!="wb"),], m1.proportion~gengroup) %>% summary

# read shape coordinate data -----
# shapedir<-"morphology/oleu_crop4x_191231_1024" #no cs
shapedir<-"morphology/ony_DE_1024_220103" #no cs, post-review error output


#read in pseudolandmark data
molars<-read.morphologika(paste(datadir,shapedir,
                                "morphologika_unscaled_high.txt",sep="/")) %>%
  preprocess(.)

# match metadata and coordinate data ---------
label_error<-dimnames(molars$scaled)[[3]] %>% strsplit(.,split="[_-]")
#create variables based on file names
specimen<-crop<-NULL
for (i in 1:length(label_error)){
  specimen[i]<-paste(label_error[[i]][1],label_error[[i]][2],sep="-")
  crop[i]<-label_error[[i]][5]
}

#take averages of replicate shapes
avg.shapes<-matrix(NA, nrow=nrow(molars$m2d)/2,ncol=ncol(molars$m2d))
#uses an inelegant for-loop, but gets the job done.
for (i in 1:length(unique(specimen))){
  pick.pairs<-which(specimen==unique(specimen)[i])
  avg.shapes[i,]<-colMeans(molars$m2d[pick.pairs,])
}

# plot3d(arrayspecs(avg.shapes,p=1024,k=3)[,,1]) #check to make sure it worked
shapes<-avg.shapes
rownames(shapes)<-specimen[which(crop==1)]

#clean space
freeze<-c(freeze, "shapes")
rm(list = setdiff(ls(),freeze))
# # error -----
# setwd(paste(datadir,"/output_postreview/results_error",sep="")) #move to folder for keeping error-related results
# freeze<-ls() #take a snapshop of objects in environment
# source(paste(scriptsdir,"/oleu_error.R",sep=""))
# rm(list = setdiff(ls(),freeze)) #clean up environment, also removes freeze
# setwd("../")

#new analyses of difference wb vs others ----
str(shapes)
dim(raw_metadata)
str(raw_metadata)

metadata_order<-raw_metadata[match(rownames(shapes),raw_metadata$filename),]
metadata_order$WB<-metadata_order$gengroup
metadata_order$WB[which(metadata_order$gengroup!="wb")]<-"other"
#the numeric factor is annoying but it's what gets the regression plot to work below
m1_gdf<-geomorph.data.frame(coords=shapes,wb=as.numeric(factor(metadata_order$WB))) #arrayspecs(shapes,p=1024,k=3)

model_wb<-procD.lm(coords ~ wb, data=m1_gdf)

summary(model_wb)
plot(model_wb,type="PC",predictor=m1_gdf$wb, col=c("red","blue")[factor(m1_gdf$wb)])
plot(model_wb,type="regression",predictor=m1_gdf$wb, reg.type="RegScore",
     col=c("red","blue")[factor(m1_gdf$wb)])


#model shapes -----

meanshape.other<-t(matrix(colMeans(shapes[which(m1_gdf$wb==1),]),3,dim(shapes)[2]/3))
meanshape.wb<-t(matrix(colMeans(shapes[which(m1_gdf$wb==2),]),3,dim(shapes)[2]/3))

color_wb<-shpdif(meanshape.other,meanshape.wb,ramp,alter="none",outlier=TRUE)


plot3d(x=meanshape.other,col=color_wb,size=10,axes=F,xlab="",ylab="",zlab="")
writePLY(paste("shape_notwb.ply",sep=""),format="ascii",pointRadius=0.005)
close3d()

plot3d(x=meanshape.wb,col=color_wb, size=10,axes=F,xlab="",ylab="",zlab="")
writePLY(paste("shape_nwb.ply",sep=""),format="ascii",pointRadius=0.005)
close3d()

#plot PC shapes -----
pca_wb<-gm.prcomp(m1_gdf$coords)
plot(pca_wb)

#PC1 max shape
pc.trans.1<-t(matrix(max(pca_wb$x[,1])*pca_wb$rotation[,1],3,dim(shapes)[2]/3))
# #calculate mean shape
meanshape<-t(matrix(colMeans(shapes),3,dim(shapes)[2]/3))
pc1.max<-meanshape+pc.trans.1

pc.trans.2<-t(matrix(min(pca_wb$x[,1])*pca_wb$rotation[,1],3,dim(shapes)[2]/3))
# #calculate mean shape
meanshape<-t(matrix(colMeans(shapes),3,dim(shapes)[2]/3))
pc1.min<-meanshape+pc.trans.2

color_pc1<-shpdif(pc1.max,pc1.min,ramp,alter="none",outlier=TRUE)

plot3d(x=pc1.max,col=color_pc1,size=10,axes=F,xlab="",ylab="",zlab="")
writePLY(paste("pc1_max.ply",sep=""),format="ascii",pointRadius=0.005)
close3d()

#PC1 min shape

plot3d(x=pc1.min,col=color_pc1,size=10,axes=F,xlab="",ylab="",zlab="")
writePLY(paste("pc1_min.ply",sep=""),format="ascii",pointRadius=0.005)
close3d()
