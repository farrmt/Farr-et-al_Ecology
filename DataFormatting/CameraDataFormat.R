#-Library-#
library(tidyverse)

#-Load data-#
FF.data <- read.csv("~/Library/CloudStorage/OneDrive-UW/Projects/seaduck_detection/data/FF.csv")
Obs1.data <- read.csv("~/Library/CloudStorage/OneDrive-UW/Projects/seaduck_detection/data/Obs1.csv")
Obs2.data <- read.csv("~/Library/CloudStorage/OneDrive-UW/Projects/seaduck_detection/data/Obs2.csv")
seat <- read.csv("~/Library/CloudStorage/OneDrive-UW/Projects/seaduck_detection/data/seat.csv")

#-Species-#
commonnames <- c("Barrow.s.goldeneye",
                 "black.scoter",
                 "bufflehead",
                 "common.goldeneye",
                 "common.merganser",
                 "Harlequin.duck",
                 "hooded.merganser",
                 "long.tailed.duck",
                 "red.breasted.merganser", 
                 "surf.scoter",
                 "white.winged.scoter"
)

nspecies <- length(commonnames)
nreps <- dim(FF.data)[1]
nobs <- 2

seat <- as.matrix(seat)

FF <- array(0, dim = c(nspecies, nreps))
OBS <- array(0, dim = c(nspecies, nreps, nobs))

for(i in 1:nspecies){
  if(commonnames[i] %in% colnames(FF.data)){
    FF[i,] <- as.numeric(unlist(FF.data %>% select(commonnames[i])))
    OBS[i,,1] <- as.numeric(unlist(Obs1.data %>% select(commonnames[i])))
    OBS[i,,2] <- as.numeric(unlist(Obs2.data %>% select(commonnames[i])))
  }
}

FF.total <- apply(FF, 2, sum)
OBS.total <- apply(OBS, c(2,3), sum)

#-Compile Data-#
camera.list <- list(nreps = nreps, nobs = nobs, FF = FF, FF.total = FF.total,
                 OBS = OBS, OBS.total = OBS.total, seat = seat)
  
save(camera.list, file = "./DataFormatting/FormattedCameraData.Rds")
