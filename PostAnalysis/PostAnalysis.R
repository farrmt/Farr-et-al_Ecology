#---------#
#-Library-#
#---------#

library(coda)
library(nimble)
library(spatstat)
library(sf)
library(stars)
library(tidyverse)
library(grid)
library(ggthemes)

#-----------------------#
#-Load simulation files-#
#-----------------------#

filenames <- c(list.files(path = "./PostAnalysis/simulation_output/", pattern = "output", full.names = TRUE),
               list.files(path = "/Volumes/Farr_UW/Projects/Seaduck/simulation_output/", pattern = "output", full.names = TRUE))

load(filenames[1])

output$iter <- 1
out <- output

for(i in 2:length(filenames)){
  load(filenames[i])
  output$iter <- i
  out <- rbind(out, output)
  print(i)
}

#------------------------#
#-Format simulation data-#
#------------------------#

out <- out %>% group_by(iter) %>% filter(!nimble::any_nan(rhat)) %>%
  ungroup(.)

data <- out %>%
  mutate(ab = mean - truth,
         prb = ((mean - truth)/abs(truth) * 100),
         cv = sd/abs(mean),
         se = (mean - truth)^2) %>%
  group_by(model, parameter, parameter.type) %>% 
  summarise(iters = n(), 
            percent.converged = sum(rhat < 1.1)/n(), 
            rmse = sqrt(mean(se[rhat < 1.1])),
            ab.q0 = quantile(ab[rhat < 1.1], probs = c(0.025)),
            ab.iqrL = quantile(ab[rhat < 1.1], probs = c(0.25)) - 
              (diff(quantile(ab[rhat < 1.1], probs = c(0.25, 0.75))) * 1.5),
            ab.q1 = quantile(ab[rhat < 1.1], probs = c(0.25)),
            ab.q2 = quantile(ab[rhat < 1.1], probs = c(0.5)),
            ab.q3 = quantile(ab[rhat < 1.1], probs = c(0.75)),
            ab.iqrH = quantile(ab[rhat < 1.1], probs = c(0.75)) + 
              (diff(quantile(ab[rhat < 1.1], probs = c(0.25, 0.75))) * 1.5), 
            ab.q4 = quantile(ab[rhat < 1.1], probs = c(0.975)),
            prb.q0 = quantile(prb[rhat < 1.1], probs = c(0.025)),
            prb.q1 = quantile(prb[rhat < 1.1], probs = c(0.25)),
            prb.q2 = quantile(prb[rhat < 1.1], probs = c(0.5)),
            prb.q3 = quantile(prb[rhat < 1.1], probs = c(0.75)),
            prb.q4 = quantile(prb[rhat < 1.1], probs = c(0.975)),
            cv.q0 = quantile(cv[rhat < 1.1], probs = c(0.025)),
            cv.iqrL = quantile(cv[rhat < 1.1], probs = c(0.25)) - 
              (diff(quantile(cv[rhat < 1.1], probs = c(0.25, 0.75))) * 1.5),
            cv.q1 = quantile(cv[rhat < 1.1], probs = c(0.25)),
            cv.q2 = quantile(cv[rhat < 1.1], probs = c(0.5)),
            cv.q3 = quantile(cv[rhat < 1.1], probs = c(0.75)),
            cv.iqrH = quantile(cv[rhat < 1.1], probs = c(0.75)) + 
              (diff(quantile(cv[rhat < 1.1], probs = c(0.25, 0.75))) * 1.5), 
            cv.q4 = quantile(cv[rhat < 1.1], probs = c(0.975))) 


sci.num <- function(x) {
  if(x < 0.1){
    return(format(x, scientific = TRUE))
  }else{
    return(x)
  }
}

rmse.summary <- data %>%
  mutate(parameter = fct_recode(parameter, "beta0" = "mu.b0",
                                "beta1" = "mu.b1",
                                "gamma0" = "mu.g0",
                                "gamma1" = "mu.g1")) %>%
  select("model", "parameter", "parameter.type", "rmse")

#----------#
#-Figure 2-#
#----------#

Figure2 <- ggplotGrob(rmse.summary %>% filter(model != "auxiliary",
                                              parameter %in% c("beta0", "beta1", "gamma0", "gamma1")) %>%
                        mutate(model = fct_recode(model,
                                                  "Integrated community model" = "integrated.cm" ,
                                                  "Informed prior multi-species model" = "prior.cm",
                                                  "Fixed auxiliary value multi-species model" = "aux.cm",
                                                  "Non-integrated multi-species model" = "sdm.cm",
                                                  "Integrated single-species model" = "integrated.ss",
                                                  "Informed prior single-species model" = "prior.ss",
                                                  "Fixed auxiliary value single-species model" = "aux.ss",
                                                  "Non-integrated single-species model" = "sdm.ss")) %>%
                        ggplot(data = ., aes(x = rmse, y = model, col = model, shape = model)) +
                        geom_point(size = 2.5) +
                        facet_wrap(parameter~parameter.type, ncol = 3, scales = "free") +
                        scale_color_manual(
                          values = c(
                            "Integrated community model"                 = "#3C5488",
                            "Integrated single-species model"            = "#9E9AC8",
                            "Informed prior multi-species model"         = "#4DBBD5",
                            "Informed prior single-species model"        = "#91D1C2",
                            "Fixed auxiliary value multi-species model"  = "#00A087",
                            "Fixed auxiliary value single-species model" = "#7FC97F",
                            "Non-integrated multi-species model"         = "#E6AB02", #"#E64B35", 
                            "Non-integrated single-species model"        = "#F6E8A6" #"#FFB185", 
                          ),
                          labels = function(x) stringr::str_wrap(x, 20),
                          name = "Model"
                        ) +
                        scale_shape_manual(
                          values = c(
                            "Integrated community model"                 = 16,
                            "Informed prior multi-species model"         = 16,
                            "Fixed auxiliary value multi-species model"  = 16,
                            "Non-integrated multi-species model"         = 16,
                            "Integrated single-species model"            = 15,
                            "Informed prior single-species model"        = 15,
                            "Fixed auxiliary value single-species model" = 15,
                            "Non-integrated single-species model"    = 15
                          ),
                          labels = function(x) stringr::str_wrap(x, 20),
                          name = "Model"
                        ) +
                        scale_x_continuous(
                          breaks = function(lims) {
                            rng <- diff(lims)
                            raw <- lims[1] + c(0.25, 0.75) * rng
                            d <- diff(raw)
                            base <- 10^floor(log10(d))
                            step <- base * c(1, 2, 5)[which.min(abs(d / base - c(1, 2, 5)))]
                            snapped <- round(raw / step) * step
                            snapped
                          },
                          expand = expansion(mult = 0.5)
                        ) +
                        theme_few() +
                        theme(text = element_text(family = "Times New Roman"),
                              plot.margin = unit(c(-0.0625, 0, 0, 0), "in"),
                              #legend.position = "none",
                              legend.title = element_blank(),
                              #legend.spacing.y = unit(1.5, "in"),
                              legend.key.height = unit(1, "in"),
                              strip.text = element_text(color = "white"),
                              axis.title.y = element_blank(),
                              axis.text.y = element_blank(),
                              axis.text.x = element_text(size = 8),
                              axis.ticks.y = element_blank(),
                              axis.title.x = element_blank()))

param.lab <- c(expression(mu[beta[0]]), expression(beta['0,i=common']), expression(beta['0,i=rare']), 
               expression(mu[beta[1]]), expression(beta['1,i=common']), expression(beta['1,i=rare']), 
               expression(mu[gamma[0]]), expression(gamma['0,i=common']), expression(gamma['0,i=rare']), 
               expression(mu[gamma[1]]), expression(gamma['1,i=common']), expression(gamma['1,i=rare']))

stripid <- grep("strip", Figure2$layout$name)

loc <- Figure2$layout[stripid,1:4]
loc <- loc %>% arrange(t,l)

for(i in 1:dim(loc)[1]){
  Figure2 <- gtable::gtable_add_grob(Figure2, textGrob(param.lab[i], gp = gpar(fontsize = 10, fontface = 2)),
                                     t = loc$t[i], l = loc$l[i])
}

strip_rows <- Figure2$layout |>
  dplyr::filter(grepl("^strip-t", name)) |>
  dplyr::pull(t) |>
  unique()

Figure2$heights[strip_rows] <- unit(0.75, "cm")

tiff(file = "./PostAnalysis/ICM_manuscript/Figure2.tiff", res = 600, width = 6.5, height = 8, units = "in")
gridExtra::grid.arrange(Figure2, textGrob(
  "Root Mean Squared Error",
  x = 0.5, hjust = 0.5,
  gp = gpar(
    fontfamily = "Times New Roman",
    fontsize = 10
  )), heights = c(1, 0.05))
dev.off()

#-----------------------#
#-Load case study files-#
#-----------------------#

load("./DataAnalysis/ICM_manuscriptmodels/singledatamodel_out.Rds")
load("./DataAnalysis/ICM_manuscriptmodels/fixedmodel_out.Rds")
load("./DataAnalysis/ICM_manuscriptmodels/priormodel_out.Rds")
load("./DataAnalysis/ICM_manuscriptmodels/integratedcommunitymodel_out.Rds")

load("./DataFormatting/FormattedData_10km.Rds")
load("./DataFormatting/FormattedCon_10km.Rds")
load("./DataFormatting/FormattedCameraData.Rds")
load("./DataFormatting/FormattedPred_10km.Rds")
basinRast <- terra::rast("./DataFormatting/basinRast.tif")
depthRast <- terra::rast("./DataFormatting/depthRast.tif")
sstRast <- terra::rast("./DataFormatting/sstRast.tif")

#------------------------#
#-Format case study data-#
#------------------------#

output <- data.frame(rbind(cbind(summary(out.singledata$samples)[[2]], rownames(summary(out.singledata$samples)[[2]]), "Non-integrated"),
                           cbind(summary(out.fixed$samples)[[2]], rownames(summary(out.fixed$samples)[[2]]), "Fixed Auxiliary Value"),
                           cbind(summary(out.prior$samples)[[2]], rownames(summary(out.prior$samples)[[2]]),"Informed Prior"),
                           cbind(summary(out.integrated$samples)[[2]], rownames(summary(out.integrated$samples)[[2]]),"Integrated Community Model")))
colnames(output) <- c("q2.5", "q25", "q50", "q75", "q97.5", "params", "model")
rownames(output) <- NULL
output <- output %>% mutate(q2.5 = as.numeric(q2.5), q25 = as.numeric(q25), q50 = as.numeric(q50), q75 = as.numeric(q75), q97.5 = as.numeric(q97.5))

#-----------------------#
#-Abundance predictions-#
#-----------------------#

abundance <- data.frame(model = NA, species = NA, year = NA, basin = NA, 
                        mean.abundance = NA, 
                        lower.abundance = NA, 
                        upper.abundance = NA)

mean.abundance <- lower.abundance <- upper.abundance <- list()
species <- c("BAGO", "BLSC", "BUFF", "COGO", "COME", "HADU",
             "HOME", "LTDU", "RBME", "SUSC", "WWSC")
modelname <- c("out.singledata", "out.fixed", "out.prior", "out.integrated")

for(k in 1:4){
  for(i in 1:con.list$nspecies){
    beta0 <- summary(get(modelname[k])$samples)[[1]][paste0("beta0[", i, "]"),"Mean"]
    beta1 <- summary(get(modelname[k])$samples)[[1]][paste0("beta1[", i, "]"),"Mean"]
    beta2 <- summary(get(modelname[k])$samples)[[1]][paste0("beta2[", i, "]"),"Mean"]
    beta3 <- summary(get(modelname[k])$samples)[[1]][paste0("beta3[", i, "]"),"Mean"]
    gamma1 <- summary(get(modelname[k])$samples)[[1]][paste0("gamma1[", i, "]"),"Mean"]
    gamma2 <- summary(get(modelname[k])$samples)[[1]][paste0("gamma2[", i, "]"),"Mean"]
    gamma0 <- pred.list$basin.data
    gamma0$est <- summary(get(modelname[k])$samples2)[[1]][grep(paste0("\\[", i, ","), attributes(summary(get(modelname[k])$samples2)[[1]])$dimnames[[1]]), "Mean"]
    gamma0Rast <- terra::rast(nrows = 250, ncols = 225,
                              xmin = 353687.5, xmax = 578687.5,
                              ymin = 5193999, ymax = 5443999)
    terra::crs(gamma0Rast) <- terra::crs(basinRast)
    gamma0Rast <- terra::resample(terra::rast(st_rasterize(gamma0 %>% select(est))), gamma0Rast)
    
    Lbeta0 <- summary(get(modelname[k])$samples)[[2]][paste0("beta0[", i, "]"),"2.5%"]
    Lbeta1 <- summary(get(modelname[k])$samples)[[2]][paste0("beta1[", i, "]"),"2.5%"]
    Lbeta2 <- summary(get(modelname[k])$samples)[[2]][paste0("beta2[", i, "]"),"2.5%"]
    Lbeta3 <- summary(get(modelname[k])$samples)[[2]][paste0("beta3[", i, "]"),"2.5%"]
    Lgamma1 <- summary(get(modelname[k])$samples)[[2]][paste0("gamma1[", i, "]"),"2.5%"]
    Lgamma2 <- summary(get(modelname[k])$samples)[[2]][paste0("gamma2[", i, "]"),"2.5%"]
    Lgamma0 <- pred.list$basin.data
    Lgamma0$est <- summary(get(modelname[k])$samples2)[[2]][grep(paste0("\\[", i, ","), attributes(summary(get(modelname[k])$samples2)[[1]])$dimnames[[1]]), "2.5%"]
    Lgamma0Rast <- terra::rast(nrows = 250, ncols = 225,
                               xmin = 353687.5, xmax = 578687.5,
                               ymin = 5193999, ymax = 5443999)
    terra::crs(Lgamma0Rast) <- terra::crs(basinRast)
    Lgamma0Rast <- terra::resample(terra::rast(st_rasterize(Lgamma0 %>% select(est))), Lgamma0Rast)
    
    Ubeta0 <- summary(get(modelname[k])$samples)[[2]][paste0("beta0[", i, "]"),"97.5%"]
    Ubeta1 <- summary(get(modelname[k])$samples)[[2]][paste0("beta1[", i, "]"),"97.5%"]
    Ubeta2 <- summary(get(modelname[k])$samples)[[2]][paste0("beta2[", i, "]"),"97.5%"]
    Ubeta3 <- summary(get(modelname[k])$samples)[[2]][paste0("beta3[", i, "]"),"97.5%"]
    Ugamma1 <- summary(get(modelname[k])$samples)[[2]][paste0("gamma1[", i, "]"),"97.5%"]
    Ugamma2 <- summary(get(modelname[k])$samples)[[2]][paste0("gamma2[", i, "]"),"97.5%"]
    Ugamma0 <- pred.list$basin.data
    Ugamma0$est <- summary(get(modelname[k])$samples2)[[2]][grep(paste0("\\[", i, ","), attributes(summary(get(modelname[k])$samples2)[[1]])$dimnames[[1]]), "97.5%"]
    Ugamma0Rast <- terra::rast(nrows = 250, ncols = 225,
                               xmin = 353687.5, xmax = 578687.5,
                               ymin = 5193999, ymax = 5443999)
    terra::crs(Ugamma0Rast) <- terra::crs(basinRast)
    Ugamma0Rast <- terra::resample(terra::rast(st_rasterize(Ugamma0 %>% select(est))), Ugamma0Rast)
    
    
    mean.abundance[[modelname[k]]][[species[i]]][[paste0("year", 1)]] <- exp(beta0 + 
                                                                               beta1 * depthRast + 
                                                                               beta2 * depthRast * depthRast +
                                                                               beta3 * sstRast[[1]])
    
    lower.abundance[[modelname[k]]][[species[i]]][[paste0("year", 1)]] <- exp(Lbeta0 + 
                                                                                Lbeta1 * depthRast + 
                                                                                Lbeta2 * depthRast * depthRast +
                                                                                Lbeta3 * sstRast[[1]])
    
    upper.abundance[[modelname[k]]][[species[i]]][[paste0("year", 1)]] <- exp(Ubeta0 + 
                                                                                Ubeta1 * depthRast + 
                                                                                Ubeta2 * depthRast * depthRast +
                                                                                Ubeta3 * sstRast[[1]])
    abundance <- rbind(abundance, data.frame(model = modelname[k],
                                             species = species[i],
                                             year = pred.list$year[1],
                                             basin = "Salish Sea",
                                             mean.abundance =  sum(terra::values(mean.abundance[[modelname[k]]][[species[i]]][[paste0("year", 1)]]), na.rm = T),
                                             lower.abundance = sum(terra::values(lower.abundance[[modelname[k]]][[species[i]]][[paste0("year", 1)]]), na.rm = T),
                                             upper.abundance = sum(terra::values(upper.abundance[[modelname[k]]][[species[i]]][[paste0("year", 1)]]), na.rm = T)))
    
    for(b in 1:con.list$nbasins){
      basinIDRast <- basinRast
      terra::values(basinIDRast) <- ifelse(terra::values(basinRast) == b, 1, 0)
      
      abundance <- rbind(abundance, data.frame(model = modelname[k],
                                               species = species[i],
                                               year = pred.list$year[1],
                                               basin = pred.list$basin.data$Basin[b],
                                               mean.abundance =  sum(terra::values(mean.abundance[[modelname[k]]][[species[i]]][[paste0("year", 1)]]) * terra::values(basinIDRast), na.rm = T),
                                               lower.abundance = sum(terra::values(lower.abundance[[modelname[k]]][[species[i]]][[paste0("year", 1)]]) * terra::values(basinIDRast), na.rm = T),
                                               upper.abundance = sum(terra::values(upper.abundance[[modelname[k]]][[species[i]]][[paste0("year", 1)]]) * terra::values(basinIDRast), na.rm = T)))
    }
    
    for(t in 2:con.list$nyears){
      
      mean.abundance[[modelname[k]]][[species[i]]][[paste0("year", t)]] <- exp(beta0 + 
                                                                                 beta1 * depthRast + 
                                                                                 beta2 * depthRast * depthRast +
                                                                                 beta3 * sstRast[[t]] +
                                                                                 gamma0Rast * (con.list$year[t] - 1) +
                                                                                 gamma1 * con.list$PDO.c[t-1] +
                                                                                 gamma2 * con.list$NPGO.c[t-1])
      
      lower.abundance[[modelname[k]]][[species[i]]][[paste0("year", t)]] <- exp(Lbeta0 + 
                                                                                  Lbeta1 * depthRast + 
                                                                                  Lbeta2 * depthRast * depthRast +
                                                                                  Lbeta3 * sstRast[[t]] +
                                                                                  Lgamma0Rast * (con.list$year[t] - 1) +
                                                                                  Lgamma1 * con.list$PDO.c[t-1] +
                                                                                  Lgamma2 * con.list$NPGO.c[t-1])
      
      upper.abundance[[modelname[k]]][[species[i]]][[paste0("year", t)]] <- exp(Ubeta0 + 
                                                                                  Ubeta1 * depthRast + 
                                                                                  Ubeta2 * depthRast * depthRast +
                                                                                  Ubeta3 * sstRast[[t]] +
                                                                                  Ugamma0Rast * (con.list$year[t] - 1) +
                                                                                  Ugamma1 * con.list$PDO.c[t-1] +
                                                                                  Ugamma2 * con.list$NPGO.c[t-1])
      
      abundance <- rbind(abundance, data.frame(model = modelname[k],
                                               species = species[i],
                                               year = pred.list$year[t],
                                               basin = "Salish Sea",
                                               mean.abundance =  sum(terra::values(mean.abundance[[modelname[k]]][[species[i]]][[paste0("year", t)]]), na.rm = T),
                                               lower.abundance = sum(terra::values(lower.abundance[[modelname[k]]][[species[i]]][[paste0("year", t)]]), na.rm = T),
                                               upper.abundance = sum(terra::values(upper.abundance[[modelname[k]]][[species[i]]][[paste0("year", t)]]), na.rm = T)))
      
      for(b in 1:con.list$nbasins){
        basinIDRast <- basinRast
        terra::values(basinIDRast) <- ifelse(terra::values(basinRast) == b, 1, 0)
        
        abundance <- rbind(abundance, data.frame(model = modelname[k],
                                                 species = species[i],
                                                 year = pred.list$year[t],
                                                 basin = pred.list$basin.data$Basin[b],
                                                 mean.abundance =  sum(terra::values(mean.abundance[[modelname[k]]][[species[i]]][[paste0("year", t)]]) * terra::values(basinIDRast), na.rm = T),
                                                 lower.abundance = sum(terra::values(lower.abundance[[modelname[k]]][[species[i]]][[paste0("year", t)]]) * terra::values(basinIDRast), na.rm = T),
                                                 upper.abundance = sum(terra::values(upper.abundance[[modelname[k]]][[species[i]]][[paste0("year", t)]]) * terra::values(basinIDRast), na.rm = T)))
        
      }
    }
  }
}

abundance <- abundance[-1,]

basin.name <- c("Salish Sea", "Admirality Inlet", "Central Puget Sound", "East Strait of Juan de Fuca",
                "Hood Canal", "San Juan Islands", "South Puget Sound", "Strait of Georgia",
                "West Strait of Juan de Fuca", "Whidbey Basin")

species.name <- c("BAGO", "BLSC", "BUFF", "COGO", "COME", "HADU",
                  "HOME", "LTDU", "RBME", "SUSC", "WWSC")

# abundance$model <- factor(abundance$model, levels = c("WDFW current", "Non-integrated", "Fixed Auxiliary Value", "Informed Prior", "Integrated Community Model"),
#                           labels = c("WDFW current model", "Non-integrated model", "Fixed auxiliary model", "Informed prior model", "Integrated community model"))

abundance$model <- factor(abundance$model, levels = c("out.singledata", "out.fixed", "out.prior", "out.integrated"),
                          labels = c("Non-integrated multi-species model", "Fixed auxiliary value multi-species model", "Informed prior multi-species model", "Integrated community model"))
#----------#
#-Figure 3-#
#----------#

Figure3A <- ggplotGrob(output %>% filter(params %in% c(paste0("mu.g0[", 1:11, "]"), "mu.gamma0")) %>%
  mutate(params = factor(params, levels = c(paste0("mu.g0[", 1:11, "]"), "mu.gamma0"),
                         # labels = c("BAGO", "BLSC", "BUFF", "COGO", "COME", "HADU",
                         #            "HOME", "LTDU", "RBME", "SUSC", "WWSC", "Community")),
                         labels = c("Barrow's Goldeneye", "Black Scoter", "Bufflehead", "Common Goldeneye", "Common Merganser", "Harlequin Duck",
                                    "Hooded Merganser", "Long-tailed Duck", "Red-breasted Merganser", "Surf Scoter", "White-winged Scoter", "Community")),
         model = factor(model, levels = c("Non-integrated", "Fixed Auxiliary Value", "Informed Prior", "Integrated Community Model"),
                        labels = c("Non-integrated multi-species model", "Fixed auxiliary value multi-species model", "Informed prior multi-species model", "Integrated community model"))) %>%                    
  ggplot(data = ., aes(y = params)) +
  geom_vline(xintercept = 1, col = "black", linewidth = 1, linetype = 2) +
  geom_boxplot(aes(xmin = exp(q2.5), xlower = exp(q25), xmiddle = exp(q50), xupper = exp(q75), xmax = exp(q97.5), color = model),
               stat = "identity", linewidth = 0.5, alpha = 0.75) +
    scale_y_discrete(
      labels = function(x) stringr::str_wrap(x, 10)
    ) +
  scale_color_manual(
    values = c(
      "Integrated community model"                 = "#3C5488",
      "Informed prior multi-species model"         = "#4DBBD5",
      "Fixed auxiliary value multi-species model"  = "#00A087",
      "Non-integrated multi-species model"         = "#E6AB02" #"#E64B35" 
    ),
    labels = function(x) stringr::str_wrap(x, 20),
    name = "Model"
  ) +
  theme_few() +
  theme(text = element_text(family = "Times New Roman"),
        #axis.text.y = element_text(angle = 45, hjust = 0.5),
        legend.position = "none",
        strip.text = element_blank(),
        strip.background = element_blank()) +
  facet_grid(~model) +
  xlab("Mean Population Growth") +
  ylab("") +
  xlim(c(0.85, 1.15)))

Figure3B <- ggplotGrob(abundance %>% 
  group_by(model, basin, year) %>%
  summarize(community.mean.abundance = sum(mean.abundance)/1000,
            community.lower.abundance = sum(lower.abundance)/1000,
            community.upper.abundance = sum(upper.abundance)/1000) %>%
  filter(basin == "Salish Sea") %>%
  ggplot(.) +
  geom_line(aes(x = year, y = community.mean.abundance, color = model), size = 1.125) +
  geom_line(aes(x = year, y = community.lower.abundance, color = model), linetype = 2, size = 0.75) +
  geom_line(aes(x = year, y = community.upper.abundance, color = model), linetype = 2, size = 0.75) +
  facet_grid(~model) +
  scale_color_manual(
    values = c(
      "Integrated community model"                 = "#3C5488",
      "Informed prior multi-species model"         = "#4DBBD5",
      "Fixed auxiliary value multi-species model"  = "#00A087",
      "Non-integrated multi-species model"         = "#E6AB02" #"#E64B35" 
    ),
    labels = function(x) stringr::str_wrap(x, 20),
    name = "Model"
  ) +
  theme_few() +
  theme(text = element_text(family = "Times New Roman"),
        legend.position = "none",
        legend.title = element_blank(),
        strip.text = element_blank(),
        strip.background = element_blank()) +
   ylab("Community-wide\npredicted abundance\n(thousands)") +
  xlab("Year"))

Legend <- ggplotGrob(abundance %>% 
                       group_by(model, basin, year) %>%
                       summarize(community.mean.abundance = sum(mean.abundance)/1000,
                                 community.lower.abundance = sum(lower.abundance)/1000,
                                 community.upper.abundance = sum(upper.abundance)/1000) %>%
                       filter(basin == "Salish Sea") %>%
                       ggplot(.) +
                       geom_point(aes(x = year, y = community.mean.abundance, color = model), size = 1.5) +
                        facet_grid(~model) +
                       scale_color_manual(
                         values = c(
                           "Integrated community model"                 = "#3C5488",
                           "Informed prior multi-species model"         = "#4DBBD5",
                           "Fixed auxiliary value multi-species model"  = "#00A087",
                           "Non-integrated multi-species model"     = "#E6AB02" #"#E64B35" 
                         ),
                         labels = function(x) stringr::str_wrap(x, 20),
                         name = "Model"
                       ) +
                       theme_few() +
                       theme(text = element_text(family = "Times New Roman", size = 12),
                             legend.position = "bottom",
                             legend.title = element_blank(),
                             strip.text = element_blank(),
                             strip.background = element_blank()) +
                       ylab("Community-wide\npredicted abundance\n(thousands)") +
                       xlab("Year") +
                       guides(color = guide_legend(override.aes = list(size = 2.5))))$grobs[[26]]

Figure3B$widths <- Figure3A$widths

idx <- which(Figure3B$layout$name == "ylab-l")
Figure3B$grobs[[22]]$children[[1]]$vjust <- 1.5

tiff(filename = "./PostAnalysis/ICM_manuscript/Figure3.tiff", res = 600, width = 6.5, height = 8, units = "in")
gridExtra::grid.arrange(Figure3A, Figure3B, Legend, heights = c(2,1,0.5))
dev.off()

#-----------#
#-Figure S1-#
#-----------#

depth.range.stan <- seq(min(con.list$depth.site, na.rm = T), quantile(con.list$depth.site, na.rm = T, prob = 0.95), length.out = 50)

depth.range <- seq(0, 275, length.out = 50)

depth.df <- full_join(output %>% filter(params %in% c(paste0("beta0[", 1:11, "]"), "mu.beta0")) %>%
                        mutate(species = factor(rep(c("BAGO", "BLSC", "BUFF", "COGO", "COME", "HADU",
                                                      "HOME", "LTDU", "RBME", "SUSC", "WWSC", "Community"), 4), 
                                                levels = c("BAGO", "BLSC", "BUFF", "COGO", "COME", "HADU",
                                                           "HOME", "LTDU", "RBME", "SUSC", "WWSC", "Community"),
                                                labels = c("Barrow's Goldeneye", "Black Scoter", "Bufflehead", "Common Goldeneye", "Common Merganser", "Harlequin Duck",
                                                           "Hooded Merganser", "Long-tailed Duck", "Red-breasted Merganser", "Surf Scoter", "White-winged Scoter", "Community"))) %>%     
                        reshape2::melt(., id = c(id = c("model", "species", "params"))) %>% select("model", "species", "variable", "value"),
                      full_join(output %>% filter(params %in% c(paste0("beta1[", 1:11, "]"), "mu.beta1")) %>%
                                  mutate(species = factor(rep(c("BAGO", "BLSC", "BUFF", "COGO", "COME", "HADU",
                                                                "HOME", "LTDU", "RBME", "SUSC", "WWSC", "Community"), 4), 
                                                          levels = c("BAGO", "BLSC", "BUFF", "COGO", "COME", "HADU",
                                                                     "HOME", "LTDU", "RBME", "SUSC", "WWSC", "Community"),
                                                          labels = c("Barrow's Goldeneye", "Black Scoter", "Bufflehead", "Common Goldeneye", "Common Merganser", "Harlequin Duck",
                                                                     "Hooded Merganser", "Long-tailed Duck", "Red-breasted Merganser", "Surf Scoter", "White-winged Scoter", "Community"))) %>%     
                                  reshape2::melt(., id = c(id = c("model", "species", "params"))) %>% select("model", "species", "variable", "value"), 
                                output %>% filter(params %in% c(paste0("beta2[", 1:11, "]"), "mu.beta2")) %>%
                                  mutate(species = factor(rep(c("BAGO", "BLSC", "BUFF", "COGO", "COME", "HADU",
                                                                "HOME", "LTDU", "RBME", "SUSC", "WWSC", "Community"), 4), 
                                                          levels = c("BAGO", "BLSC", "BUFF", "COGO", "COME", "HADU",
                                                                     "HOME", "LTDU", "RBME", "SUSC", "WWSC", "Community"),
                                                          labels = c("Barrow's Goldeneye", "Black Scoter", "Bufflehead", "Common Goldeneye", "Common Merganser", "Harlequin Duck",
                                                                     "Hooded Merganser", "Long-tailed Duck", "Red-breasted Merganser", "Surf Scoter", "White-winged Scoter", "Community"))) %>%
                                  reshape2::melt(., id = c(id = c("model", "species", "params"))) %>% select("model", "species", "variable", "value"), by = c("model", "species", "variable")))

colnames(depth.df)[3:6] <- c("quantile", "beta0", "beta1", "beta2")

depth.df <- do.call("rbind", replicate(length(depth.range.stan), depth.df, simplify = F))
depth.df$depth.stan <- rep(depth.range.stan, each = 240)
depth.df$depth <- rep(depth.range, each = 240)
#depth.df$depth <- rep(depth.range, each = 240)
depth.df <- depth.df %>% mutate(lambda = exp(beta0 + beta1 * depth.stan + beta2 * depth.stan * depth.stan))                      
depth.df <- depth.df %>% mutate(model = factor(model, levels = c("Non-integrated", "Fixed Auxiliary Value", "Informed Prior", "Integrated Community Model"),
                                               labels = c("Non-integrated multi-species model", "Fixed auxiliary value multi-species model", "Informed prior multi-species model", "Integrated community model")))


FigureS1 <- ggplot() +
  geom_line(data = depth.df %>% filter(quantile == "q50" & species != "Community"), aes(x = depth, y = lambda, colour = species), size = 0.5) +
  geom_line(data = depth.df %>% filter(quantile == "q50" & species == "Community"), aes(x = depth, y = lambda, colour = species), size = 1) +
  geom_line(data = depth.df %>% filter(quantile == "q2.5" & species == "Community"), aes(x = depth, y = lambda), size = 1, linetype = 2) +
  geom_line(data = depth.df %>% filter(quantile == "q97.5" & species == "Community"), aes(x = depth, y = lambda), size = 1, linetype = 2) +
  facet_grid(~model, labeller = label_wrap_gen(width = 20)) +
  scale_color_manual(values = c("#3A9AB2FF", "#6FB2C1FF", "#91BAB6FF", "#A5C2A3FF", "#BDC881FF", "#DCCB4EFF", "#E3B710FF", "#E79805FF", "#EC7A05FF", "#EF5703FF", "#F11B00FF", "black")) +
  theme_few() +
  theme(text = element_text(family = "Times New Roman"),
        #axis.text.y = element_text(angle = 45, hjust = 0.5),
        legend.position = "bottom",
        legend.direction = "horizontal",
        legend.title = element_blank(),
        #strip.text = element_blank(),
        strip.background = element_blank()) +
  xlab("Depth (m)") +
  ylab(expression(paste("Population density per ", km^2)))

tiff(filename = "./PostAnalysis/ICM_manuscript/FigureS1_alt.tiff", res = 600, width = 6.5, height = 8, units = "in")
FigureS1
dev.off()

#-----------#
#-Figure S2-#
#-----------#

FigureS2 <- output %>% filter(params %in% c(paste0("beta3[", 1:11, "]"), "mu.beta3")) %>%
  mutate(params = factor(params, levels = c(paste0("beta3[", 1:11, "]"), "mu.beta3"),
                         labels = c("Barrow's Goldeneye", "Black Scoter", "Bufflehead", "Common Goldeneye", "Common Merganser", "Harlequin Duck",
                                    "Hooded Merganser", "Long-tailed Duck", "Red-breasted Merganser", "Surf Scoter", "White-winged Scoter", "Community")),
         model = factor(model, levels = c("Non-integrated", "Fixed Auxiliary Value", "Informed Prior", "Integrated Community Model"),
                        labels = c("Non-integrated multi-species model", "Fixed auxiliary value multi-species model", "Informed prior multi-species model", "Integrated community model"))) %>%                    
  ggplot(data = ., aes(y = params)) +
  geom_vline(xintercept = 0, col = "black", linewidth = 0.75, linetype = 2) +
  geom_boxplot(aes(xmin = q2.5, xlower = q25, xmiddle = q50, xupper = q75, xmax = q97.5, color = model),
               stat = "identity", linewidth = 0.25, alpha = 0.75) +
  scale_y_discrete(
    labels = function(x) stringr::str_wrap(x, 10)
  ) +
  scale_color_manual(
    values = c(
      "Integrated community model"                 = "#3C5488",
      "Informed prior multi-species model"         = "#4DBBD5",
      "Fixed auxiliary value multi-species model"  = "#00A087",
      "Non-integrated multi-species model"     = "#E6AB02" #"#E64B35" 
    ),
    labels = function(x) stringr::str_wrap(x, 20),
    name = "Model"
  ) +
  theme_few() +
  theme(text = element_text(family = "Times New Roman"),
        #axis.text.y = element_text(angle = 45, hjust = 0.5),
        legend.position = "none",
        #legend.direction = "horizontal",
        #legend.title = element_blank(),
        #strip.text = element_blank(),
        strip.background = element_blank()) +
  facet_grid(~model, labeller = label_wrap_gen(width = 20)) +
  xlab("Effect of sea surface temperature anomalies (log-scale)") +
  ylab("")

tiff(filename = "./PostAnalysis/ICM_manuscript/FigureS2_alt.tiff", res = 600, width = 6.5, height = 8, units = "in")
FigureS2
dev.off()

#-----------#
#-Figure S3-#
#-----------#

FigureS3 <- output %>% filter(params %in% c(paste0("gamma1[", 1:11, "]"), "mu.gamma1",
                                            paste0("gamma2[", 1:11, "]"), "mu.gamma2")) %>%
  mutate(params = factor(params, levels = c(paste0("gamma1[", 1:11, "]"), "mu.gamma1",
                                            paste0("gamma2[", 1:11, "]"), "mu.gamma2"),
                         # labels = c("BAGO", "BLSC", "BUFF", "COGO", "COME", "HADU",
                         #            "HOME", "LTDU", "RBME", "SUSC", "WWSC", "Community")),
                         labels = rep(c("Barrow's Goldeneye", "Black Scoter", "Bufflehead", "Common Goldeneye", "Common Merganser", "Harlequin Duck",
                                        "Hooded Merganser", "Long-tailed Duck", "Red-breasted Merganser", "Surf Scoter", "White-winged Scoter", "Community"), 2)),
         model = factor(model, levels = c("Non-integrated", "Fixed Auxiliary Value", "Informed Prior", "Integrated Community Model"),
                        labels = c("Non-integrated multi-species model", "Fixed auxiliary value multi-species model", "Informed prior multi-species model", "Integrated community model")),
         covariate = rep(c(rep(c("PDO", "NPGO"), each = 11), "PDO", "NPGO"), 4)) %>%                    
  ggplot(data = ., aes(y = params)) +
  geom_vline(xintercept = 0, col = "black", linewidth = 0.75, linetype = 2) +
  geom_boxplot(aes(xmin = q2.5, xlower = q25, xmiddle = q50, xupper = q75, xmax = q97.5, color = model),
               stat = "identity", linewidth = 0.25, alpha = 0.75) +
  scale_y_discrete(
    labels = function(x) stringr::str_wrap(x, 10)
  ) +
  scale_color_manual(
    values = c(
      "Integrated community model"                 = "#3C5488",
      "Informed prior multi-species model"         = "#4DBBD5",
      "Fixed auxiliary value multi-species model"  = "#00A087",
      "Non-integrated multi-species model"     = "#E6AB02" #"#E64B35" 
    ),
    labels = function(x) stringr::str_wrap(x, 20),
    name = "Model"
  ) +
  theme_few() +
  theme(text = element_text(family = "Times New Roman"),
        #axis.text.y = element_text(angle = 45, hjust = 0.5),
        legend.position = "none",
        #legend.direction = "horizontal",
        #legend.title = element_blank(),
        #strip.text = element_blank(),
        strip.background = element_blank()) +
  facet_grid(covariate~model, labeller = label_wrap_gen(width = 20)) +
  xlab("Log-scale effect") +
  ylab("")

tiff(filename = "./PostAnalysis/ICM_manuscript/FigureS3_alt.tiff", res = 600, width = 6.5, height = 8, units = "in")
FigureS3
dev.off()
