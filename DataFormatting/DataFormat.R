#-----------------------#
#----Data Formatting----#
#-----------------------#

#-----------#
#-Libraries-#
#-----------#

library(sf)
library(tidyverse)
library(lubridate)
library(stars)
library(parallel)
library(doParallel)
library(foreach)
library(compositions)
library(terra)

#-----------#
#-Functions-#
#-----------#

skip.fun <- function(flags = flags){
  flags <- tryCatch(
    {
      skip.site <- flags %>% group_by(L1) %>% summarise(nsite = max(site.group))
      skip.site <- data.frame(L1 = rep(skip.site$L1, skip.site$nsite), site.group = unlist(sapply(skip.site$nsite, function(x) seq(1,x,1))))
      skip.site <- skip.site[which(!do.call(paste, skip.site) %in% do.call(paste, flags %>% select(L1, site.group))),]
      
      skip.site.ID <- mapply(function(x,y) which(flags$site.group == min(flags$site.group[flags$site.group >= x & flags$L1 == y]) & flags$L1 == y), skip.site$site.group, skip.site$L1)  
      
      skip.loci <- flags[skip.site.ID,]
      skip.loci$x <- skip.loci$site.group - skip.site$site.group
      skip.loci <- skip.loci %>% mutate(seg = seg + site.length * x,
                                        site.group = site.group - x)
      skip.loci <- skip.loci %>% select(-x)
      
      rbind(flags, skip.loci) %>%
        arrange(site.group)
      
    },
    error = function(cond){
      return(flags)
    }
    
  )
  return(flags)
}
multi.fun <- function(x){
  x <- x[,1:2]
  x <- as.data.frame(x)
  x <- as.matrix(x)
  x <- st_linestring(x)
  return(x)
}    
site.fun <- function(obj, site.length = 1000){
  geom <- st_geometry(obj)
  att <- st_drop_geometry(obj)
  
  tran.length <- as.numeric(st_length(geom)) #Transect length
  
  coords <- data.frame(st_coordinates(geom))
  coords <- coords %>% group_by(L1) %>% mutate(ID = seq(1:n()))
  coords <- full_join(coords %>% group_by(L1) %>% filter(ID != n()),
                      coords %>% group_by(L1) %>% filter(ID != 1) %>% mutate(ID = seq(1:n())),
                      by = c("L1", "ID"))
  
  coords <- coords %>% mutate(length = sqrt((X.y - X.x)^2 + (Y.y - Y.x)^2),
                              cumsum = cumsum(length))
  
  coords <- coords %>% mutate(site.group = floor(cumsum/site.length))
  
  coords <- coords %>% group_by(L1) %>% mutate(begin.seg = ifelse(duplicated(site.group), 0, 1))
  
  flags <- coords %>% filter(begin.seg == 1) %>%
    filter(site.group != 0) %>%
    group_by(L1) %>%
    ungroup(L1) %>%
    select(!begin.seg)
  
  flags <- flags %>% mutate(diff.X = X.y - X.x,
                            diff.Y = Y.y - Y.x,
                            seg = cumsum - floor(cumsum/site.length)*site.length)
  
  flags <- skip.fun(flags = flags)
  
  flags <- flags %>% mutate(seg.x = cos(atan(abs(diff.Y)/abs(diff.X))) * seg,
                            seg.y = sin(atan(abs(diff.Y)/abs(diff.X))) * seg,
                            X.z = ifelse(is.na(log(diff.X)),
                                         X.y + seg.x,
                                         X.y - seg.x),
                            Y.z = ifelse(is.na(log(diff.Y)),
                                         Y.y + seg.y,
                                         Y.y - seg.y))
  
  
  
  new.loci <- flags %>% select(L1, ID, site.group, X.z, Y.z) %>%
    rename(X = X.z, Y = Y.z)  %>%
    mutate(ID = ID - 0.5)
  
  site <- left_join(data.frame(st_coordinates(geom)) %>%
                      group_by(L1) %>% mutate(ID = seq(1:n()) -  1) %>%
                      ungroup(L1),
                    coords %>% select(L1, ID, site.group),
                    by = c("L1", "ID")) %>%
    mutate(site.group = ifelse(is.na(site.group), 0, site.group))
  
  
  site <- rbind(site, new.loci) %>% 
    arrange(L1, site.group, ID) %>%
    mutate(L1 = factor(L1),
           site.group = factor(site.group)) %>%
    group_by(L1) %>%
    mutate(ID = seq(1:n())) %>%
    ungroup(L1)
  
  site <- left_join(site %>% group_by(L1) %>% filter(ID != n()),
                    site %>% group_by(L1) %>% filter(ID != 1) %>% mutate(ID = seq(1:n())) %>% select(!site.group),
                    by = c("L1", "ID"))
  
  site <- site %>% mutate(length = sqrt((X.y - X.x)^2 + (Y.y - Y.x)^2),
                          cumsum = cumsum(length),
                          site.group = as.numeric(site.group)) %>% 
    group_by(L1, site.group) %>% 
    mutate(site.cumsum = sum(length)) %>% 
    ungroup(L1, site.group)
  
  site <- site %>% group_by(L1) %>% mutate(site.group = ifelse(tran.length[L1] > site.length & site.cumsum < (site.length/2), site.group - 1, site.group))
  
  site <- site %>% 
    group_by(L1, site.group) %>% 
    mutate(site.cumsum = sum(length)) %>% 
    ungroup(L1, site.group)
  
  site <- rbind(site %>% select(X.x, Y.x, L1, site.group, ID) %>% rename(X = X.x, Y = Y.x),
                site %>% select(X.y, Y.y, L1, site.group, ID) %>% rename(X = X.y, Y = Y.y)) %>%
    arrange(L1, site.group, ID) %>%
    select(!ID)
  
  site <- site[!duplicated(site), ]
  
  n.sites <- site %>% group_by(L1) %>% summarise(nsite = n_distinct(site.group)) %>% select(nsite) %>% .$nsite
  # site <- st_sfc(lapply(split(site[,1:2], f = ~ site$site.group + site$L1, drop = T), multi.fun), crs = st_crs("EPSG:26910"))
  site <- st_sfc(lapply(site %>% group_split(L1, site.group), multi.fun), crs = st_crs("EPSG:26910"))
  site <- st_set_geometry(att[rep(1:nrow(att), n.sites), ], site)
  site <- site %>% mutate(Shape_Length = st_length(.))
  return(site)
}
site.id.fun <- function(x, y){
  tmp <- data %>% filter(TransectID == x)
  siteID <- tmp[min(unlist(st_intersects(y, tmp))), "siteID"]
  siteID <- st_drop_geometry(siteID)
  return(siteID)
}

marine_modal <- function(x, ...) {
  
  # Remove NA values
  x <- x[!is.na(x)]
  
  # Remove land category
  x <- x[x != 99]
  
  # If nothing remains, return NA
  if(length(x) == 0) {
    return(NA)
  }
  
  # Unique substrate classes
  ux <- unique(x)
  
  # Count frequencies
  counts <- tabulate(match(x, ux))
  
  # Return most common class
  ux[which.max(counts)]
}

#-Directory-#
dsn <- "../Data/MidwinterAerialSeabirdSurveys/MidwinterAerialSeabirdSurveys.gdb"

#-Load data-#
layer.names <- st_layers(dsn)$name

for(i in 1:length(layer.names)){
  object <- with_tz(st_read(dsn, layer.names[i]), "UTC") %>% force_tz("America/Los_Angeles")
  if(is(object, "sf")){
    if("MULTISURFACE" %in% st_geometry_type(object)){
      input <- file.path(tempdir(), "input.shp")
      st_write(object, dsn = input)
      output <- file.path(tempdir(), "output.shp")
      gdalUtilities::ogr2ogr(input, output, explodecollections = T, nlt = 'CONVERT_TO_LINEAR')
      object <- st_read(output)
      file.remove(input)
      file.remove(output)
      rm(input, output)
    }
  }
  assign(paste(layer.names[i]), object)
  rm(object)
}

#-Species information-#

#Common name of sea ducks
commonnames <- c("Red-breasted merganser", 
                 "Common merganser",
                 "Hooded merganser",
                 "Bufflehead",
                 "Barrow's goldeneye",
                 "Common goldeneye",
                 "White-winged scoter",
                 "American (Black) Scoter",
                 "Surf scoter",
                 "Harlequin duck",
                 "Long-tailed duck"
) 

#Extract species codes
sppcodes <- Species$PSEMP_SpeciesCode[Species$TaxoCommonName %in% commonnames]

#-------------------#
#-Study information-#
#-------------------#

#Years surveyed
year <- PSEMP_SurveyRoutes %>% 
  st_drop_geometry(.) %>%
  summarise(year = unique(SurveyYear)) %>%
  mutate(year = as.numeric(year)) %>%
  arrange(year) %>% .$year

#Number of survey years
nyears <- length(year)

#Year ID
yearID <- year - 1993

#Basin shapefile
basin.data <- PSEMP_Analysis_Strata %>%
  st_transform(., crs = st_crs("EPSG:26910")) %>%
  st_make_valid(.) %>%
  group_by(Basin) %>%
  summarise(geometry = st_union(geometry)) %>%
  mutate(Shape_Area = units::set_units(st_area(.), km^2))

#Basin raster
nbasins <- max(basin.site, na.rm = T)
basin.data$ID <- 1:nbasins
basinRast <- terra::rast(nrows = 250, ncols = 225,
                         xmin = 353687.5, xmax = 578687.5,
                         ymin = 5193999, ymax = 5443999)
terra::crs(basinRast) <- terra::crs(bathmask)
basinRast <- terra::resample(terra::rast(st_rasterize(basin.data %>% select(ID))), basinRast, method = "near")

#Puget Sound shapefile
PugetSound <- PSEMP_Analysis_Strata

#----------------------------#
#-Format data into transects-#
#----------------------------#

#Initiate transect and observation data objects
transect.data <- obs.data <- data.frame()

clustID <- makeCluster(7)

registerDoParallel(clustID)

transect.data <- foreach(t = 1:nyears, .combine = rbind) %dopar% {
  library(sf)
  library(tidyverse)
  library(lubridate)
  library(stars)

  obj <- PSEMP_SurveyRoutes %>%
    st_zm(., drop = TRUE) %>%
    filter(SurveyYear== year[t]) %>%
    filter(duplicated(TransectID) == F) %>%
    st_transform(., crs = st_crs("EPSG:26910")) %>%
    st_cast(., "LINESTRING") %>%
    mutate(Shape_Length = st_length(.))
  
  obj <- obj %>% st_buffer(., dist = 88, endCapStyle = "FLAT") %>%
    st_intersection(., basin.data) %>%
    mutate(Shape_Area = st_area(.)) %>%
    arrange(TransectID, -Shape_Area) %>%
    filter(duplicated(TransectID) == F) %>%
    st_drop_geometry(.) %>%
    right_join(., obj, by = c("TransectID", "LAST_DateTime", "FirstDateTime", "TransectCode",
                              "SurveyYear", "Shape_Length")) %>%
    select(-Shape_Area) %>%
    st_set_geometry(., value = "Shape")
  
  data <- site.fun(obj = obj, site.length = 10000)
  
  data <- data %>% st_buffer(., dist = 88, 
                             endCapStyle = "FLAT") %>%
    mutate(Shape_Area = units::set_units(st_area(.), km^2))
  
  data$siteID <- 1:dim(data)[1]
  
  data
  
}

stopCluster(clustID)

obs.data <- data.frame()

for(t in 1:nyears){

  obj <- PSEMP_SurveyObservations %>%
    st_zm(., drop = TRUE) %>%
    filter(SurveyYear== year[t]) %>%
    st_transform(., crs = st_crs("EPSG:26910"))
  
  data <- transect.data %>% filter(SurveyYear == year[t])

  obj <- obj %>% rowwise() %>% mutate(site.id.fun(TransectID, Shape))


  obj <- obj %>%
    filter(PSEMP_SpeciesCode %in% sppcodes) %>%
    left_join(., data %>%
                st_drop_geometry(.) %>%
                select("SurveyYear", "TransectID", "siteID"),
               by = c("SurveyYear", "TransectID", "siteID"))
  
  
  obs.data <- rbind(obs.data, obj)
  
}

transect.data <- transect.data %>% mutate(Basin = as.numeric(as.factor(Basin)),
                                          SurveyYear = as.numeric(as.factor(SurveyYear)))

transect.data <- transect.data %>% drop_na(Basin)

obs.data <- obs.data %>% drop_na(siteID) 
obs.num <- obs.data %>%
  select(SurveyYear, siteID, PSEMP_SpeciesCode, ObservationCount) %>%
  rename(year = SurveyYear, species = PSEMP_SpeciesCode, count = ObservationCount) %>%
  mutate(yearID = as.numeric(factor(year)),
         speciesID = as.numeric(factor(species)))

nsites <- transect.data %>% st_drop_geometry(.) %>% group_by(SurveyYear) %>% summarise(nsite = n()) %>% .$nsite

#Observation data
obs.array <- array(data = NA, dim = c(length(sppcodes), nyears, max(nsites)))

#Set abundances to zero
for(t in 1:nyears){
  obs.array[,t,1:nsites[t]] <- 0
}

#Add observed counts
for(i in 1:dim(obs.num)[1]){
  obs.array[obs.num$speciesID[i], obs.num$yearID[i], obs.num$siteID[i]] <- obs.num$count[i]
}

#----------------#
#-Covariate data-#
#----------------#

#Pacific Decadal Oscillation
PDO <- read.csv(file = "../Data/pdo.csv", header = TRUE)
PDO <- reshape2::melt(PDO, id.vars = "Year")
colnames(PDO) <- c("Year", "Month", "PDO")
PDO$PDO <- as.numeric(PDO$PDO)
PDO <- as.data.frame(PDO)
PDO <- PDO %>% filter(Year >= 1993 & Year <= max(year) & Month %in% c("Nov", "Dec", "Jan", "Feb", "Mar")) %>% 
  filter(!((Year == 1993) & Month %in% c("Jan", "Feb", "Mar")) &
         !((Year == max(year)) & Month %in% c("Nov", "Dec"))) %>%
  mutate(SurveyYear = ifelse(Month %in% c("Jan", "Feb", "Mar"), Year - 1993, Year - 1992)) %>%
  group_by(SurveyYear) %>% summarise(PDO = mean(PDO, na.rm = T)) %>% select(PDO) %>% .$PDO
PDO <- apply(cbind(PDO[-length(PDO)], PDO[-1]), 1, mean)
PDO <- resid(lm(PDO ~ c(1:length(PDO))))
PDO.stan <- (PDO - mean(PDO))/sd(PDO)

PDO.c <- NULL
PDO.c[1] <- PDO.stan[1]
for(i in 2:length(PDO.stan)){
  PDO.c[i] <- PDO.c[i-1] + PDO.stan[i]
}

PDO.c <- PDO.c[which(1994:max(year) %in% year)]

#North Pacific Gyre Oscillation
NPGO <- read.csv(file = "../Data/npgo.csv", header = TRUE)
NPGO <- reshape2::melt(NPGO, id.vars = "Year")
colnames(NPGO) <- c("Year", "Month", "NPGO")
NPGO <- NPGO %>% filter(Year >= 1993 & Year <= max(year) & Month %in% c("Nov", "Dec", "Jan", "Feb", "Mar")) %>% 
  filter(!((Year == 1993) & Month %in% c("Jan", "Feb", "Mar")) &
           !((Year == max(year)) & Month %in% c("Nov", "Dec"))) %>%
  mutate(SurveyYear = ifelse(Month %in% c("Jan", "Feb", "Mar"), Year - 1993, Year - 1992)) %>%
  group_by(SurveyYear) %>% summarise(NPGO = mean(NPGO, na.rm = T)) %>% select(NPGO) %>% .$NPGO
NPGO <- apply(cbind(NPGO[-length(NPGO)], NPGO[-1]), 1, mean)
NPGO <- resid(lm(NPGO ~ c(1:length(NPGO))))
NPGO.stan <- (NPGO - mean(NPGO))/sd(NPGO)
#NPGO <- NPGO[which(1994:2023 %in% year)]

NPGO.c <- NULL
NPGO.c[1] <- NPGO.stan[1]
for(i in 2:length(NPGO.stan)){
  NPGO.c[i] <- NPGO.c[i-1] + NPGO.stan[i]
}

NPGO.c <- NPGO.c[which(1994:max(year) %in% year)]

#Sea Surface Temperature
SSTfiles <- list.files(path = "../Data/sst_monthly/", full.names = T)
SST <- terra::rast(SSTfiles)
SST <- SST[[seq(1, 2*length(SSTfiles), by = 2)]]
SST <- terra::crop(SST, st_bbox(basin.data %>% summarise(geometry = st_union(geometry)) %>% st_buffer(., dist = 15000) %>% st_transform(., crs = st_crs(SST))))
SST <- terra::project(SST, "EPSG:26910")

transect.data$SST <- NA

sstimp <- sstimpmask <- list()
for(t in 1:nyears){
  sstID <- which(terra::time(SST) >= as.Date(paste0(year[t] - 2, "-11-01")) &
                   terra::time(SST) < as.Date(paste0(year[t], "-04-01")))
  sstMean <- terra::mean(SST[[sstID]])
  sstRast <- terra::rast(nrows = 250, ncols = 225,
                         xmin = 353687.5, xmax = 578687.5,
                         ymin = 5193999, ymax = 5443999)
  terra::crs(sstRast) <- terra::crs(SST)
  sstdf <- data.frame(cbind(terra::crds(sstMean, na.rm = T), terra::values(sstMean, na.rm = T)))
  colnames(sstdf)[3] <- "sea_surface_temperature"
  sstimpfun <- gstat::gstat(id = "sea_surface_temperature", formula = sea_surface_temperature~1, locations = ~x+y, data = sstdf, nmax = 8)
  sstimp[[t]] <- terra::interpolate(sstRast, sstimpfun, debug.level = 0, index = 1)
  sstimpmask[[t]] <- terra::mask(sstimp[[t]], terra::vect(PugetSound))
  transect.data[transect.data$SurveyYear == t,]$SST <- terra::extract(sstimp[[t]], transect.data %>% filter(SurveyYear == t), fun = mean, na.rm =T)[,2]
}

sstMean <- terra::mean(SST[[terra::time(SST) < as.Date(paste0(max(year), "-04-01"))]])
sstRast <- terra::rast(nrows = 250, ncols = 225,
                       xmin = 353687.5, xmax = 578687.5,
                       ymin = 5193999, ymax = 5443999)
terra::crs(sstRast) <- terra::crs(SST)
sstdf <- data.frame(cbind(terra::crds(sstMean, na.rm = T), terra::values(sstMean, na.rm = T)))
colnames(sstdf)[3] <- "sea_surface_temperature"
sstimpfun <- gstat::gstat(id = "sea_surface_temperature", formula = sea_surface_temperature~1, locations = ~x+y, data = sstdf, nmax = 8)
muSST <- terra::interpolate(sstRast, sstimpfun, debug.level = 0, index = 1)
muSST <- terra::mask(muSST, terra::vect(PugetSound))

transect.data$SSTa <- transect.data$SST - mean(terra::values(muSST), na.rm = T)
transect.data$SSTa_stand <- NA
for(t in 1:nyears){
  sstimpmask[[t]] <- sstimpmask[[t]] - mean(terra::values(muSST), na.rm = T)
  sstimpmask[[t]] <- (sstimpmask[[t]] - mean(transect.data[transect.data$SurveyYear == t,]$SSTa))/sd(transect.data[transect.data$SurveyYear == t,]$SSTa)
  transect.data[transect.data$SurveyYear == t,]$SSTa_stand <- (transect.data[transect.data$SurveyYear == t,]$SSTa - mean(transect.data[transect.data$SurveyYear == t,]$SSTa))/sd(transect.data[transect.data$SurveyYear == t,]$SSTa)
}

#Bathymetry
bathymetry <- terra::rast("/Users/farrm/OneDrive - UW/Projects/Seaduck/Data/Marine Environmental Layers/Final_EnvLayers/Bathymetry.tif")
bathymetry <- terra::project(bathymetry, terra::crs("EPSG:26910"))
bathymetry <- terra::crop(bathymetry, st_bbox(basin.data %>% summarise(geometry = st_union(geometry)) %>% st_buffer(., dist = 15000)))
transect.data$depth <- terra::extract(bathymetry, transect.data, fun = mean, na.rm = T)[,2]
transect.data[is.na(transect.data$depth),"depth"] <- 0
transect.data[transect.data$depth > 0,"depth"] <- 0
transect.data$depth <- transect.data$depth * -1
mean.depth <- mean(transect.data$depth)
sd.depth <- sd(transect.data$depth)
transect.data$depth.stand <- (transect.data$depth - mean.depth)/sd.depth

bathmask <- terra::mask(bathymetry, terra::vect(PugetSound))
depthRast <- terra::rast(nrows = 250, ncols = 225,
                       xmin = 353687.5, xmax = 578687.5,
                       ymin = 5193999, ymax = 5443999)
terra::crs(depthRast) <- terra::crs(bathmask)
depthRast <- terra::resample(bathmask, depthRast)
depthRast <- depthRast * -1
depthRast <- (depthRast - mean.depth)/sd.depth

#-----------------------#
#-Convert data to array-#
#-----------------------#

basin.site <- depth.site <- ssta.site <- area <- array(data = NA, dim = c(nyears, max(nsites)))


for(i in 1:dim(transect.data)[1]){
  t <- transect.data$SurveyYear[i]
  j <- transect.data$siteID[i]
  basin.site[t,j] <- transect.data$Basin[i]
  area[t,j] <- as.numeric(transect.data$Shape_Length[i]) * 100 / 1e6
  ssta.site[t,j] <- transect.data$SSTa_stand[i]
  depth.site[t,j] <- transect.data$depth.stand[i]
} 

#--------------#
#-Compile Data-#
#--------------#

data.list <- list(n = obs.array)

con.list <- list(nspecies = length(sppcodes), nyears = nyears, nsites = nsites, nbasins = nbasins,
                 basin.site = basin.site, area = area, ssta.site = ssta.site, depth.site = depth.site,
                 PDO.c = PDO.c, NPGO.c = NPGO.c, year = yearID)

pred.list <- list(basin.data = basin.data,
                  nbasins = nbasins,
                  year = year,
                  transect.data = transect.data)

save(data.list, file = "FormattedData_10km.Rds")
save(con.list, file = "FormattedCon_10km.Rds")
save(pred.list, file = "FormattedPred_10km.Rds")

terra::writeRaster(basinRast, filename = "basinRast.tif", overwrite = T)
terra::writeRaster(depthRast, filename = "depthRast.tif", overwrite = T)
terra::writeRaster(terra::rast(sstimpmask), filename = "sstRast.tif", overwrite = T)