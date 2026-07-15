library(tidyverse)
library(coda)
library(grid)
library(ggthemes)

# filenames <- list.files(path = "./DataAnalysis/SimulationOut", pattern = "Iter", full.names = TRUE)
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

# out %>% filter(parameter == "beta0") %>% 
#   mutate(prb = ((mean - truth)/abs(truth) * 100), cv = sd/mean) %>%
#   group_by(model, parameter.type) %>% summarise(mean(prb), mean(cv))
# 
# out %>% filter(parameter == "gamma0") %>% 
#   mutate(prb = ((mean - truth)/abs(truth) * 100), cv = sd/mean) %>%
#   group_by(model, parameter.type) %>% summarise(mean(prb), mean(cv))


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

ggplot(data = data %>% filter(parameter == "gamma0" & model != "auxiliary")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_boxplot(aes(x = model, ymin = ab.iqrL, lower = ab.q1, middle = ab.q2, upper = ab.q3, ymax = ab.iqrH), 
               stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
  facet_wrap(~parameter.type, scales = "free_y") +
  labs(y = "absolute bias", x = "model type") +
  theme_bw()

ggplot(data = data %>% filter(parameter == "gamma0" & model %in% c("aux.cm", "integrated.cm", "prior.cm", "sdm.cm"))) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_boxplot(aes(x = model, ymin = ab.iqrL, lower = ab.q1, middle = ab.q2, upper = ab.q3, ymax = ab.iqrH), 
               stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
  facet_wrap(~parameter.type, scales = "free_y") +
  labs(y = "absolute bias", x = "model type") +
  theme_bw()

ggplot(data = data %>% filter(parameter == "gamma0" & model != "auxiliary")) +
  geom_boxplot(aes(x = model, ymin = cv.iqrL, lower = cv.q1, middle = cv.q2, upper = cv.q3, ymax = cv.iqrH), 
               stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
  facet_wrap(~parameter.type, scales = "free_y") +
  labs(y = "coefficient of variation", x = "model type") +
  theme_bw()

ggplot(data = data %>% filter(parameter == "gamma0" & model %in% c("aux.cm", "integrated.cm", "prior.cm", "sdm.cm"))) +
  geom_boxplot(aes(x = model, ymin = cv.iqrL, lower = cv.q1, middle = cv.q2, upper = cv.q3, ymax = cv.iqrH), 
               stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
  facet_wrap(~parameter.type, scales = "free_y") +
  labs(y = "coefficient of variation", x = "model type") +
  theme_bw()

ggplot(data = data %>% filter(parameter == "beta0" & model != "auxiliary")) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_boxplot(aes(x = model, ymin = ab.iqrL, lower = ab.q1, middle = ab.q2, upper = ab.q3, ymax = ab.iqrH), 
               stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
  facet_wrap(~parameter.type, scales = "free_y") +
  labs(y = "absolute bias", x = "model type") +
  theme_bw()

ggplot(data = data %>% filter(parameter == "beta0" & model %in% c("aux.cm", "integrated.cm", "prior.cm"))) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "red") +
  geom_boxplot(aes(x = model, ymin = ab.iqrL, lower = ab.q1, middle = ab.q2, upper = ab.q3, ymax = ab.iqrH), 
               stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
  facet_wrap(~parameter.type, scales = "free_y") +
  labs(y = "absolute bias", x = "model type") +
  theme_bw()


ggplot(data = data %>% filter(parameter == "beta0" & model != "auxiliary")) +
  geom_boxplot(aes(x = model, ymin = cv.iqrL, lower = cv.q1, middle = cv.q2, upper = cv.q3, ymax = cv.iqrH), 
               stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
  facet_wrap(~parameter.type, scales = "free_y") +
  labs(y = "coefficient of variation", x = "model type") +
  theme_bw()

ggplot(data = data %>% filter(parameter == "beta0" & model %in% c("aux.cm", "integrated.cm", "prior.cm"))) +
  geom_boxplot(aes(x = model, ymin = cv.iqrL, lower = cv.q1, middle = cv.q2, upper = cv.q3, ymax = cv.iqrH), 
               stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
  facet_wrap(~parameter.type, scales = "free_y") +
  labs(y = "coefficient of variation", x = "model type") +
  theme_bw()





ggplot(data = out %>% filter(parameter == "sd.b0") %>% mutate(ab = mean - truth)) + 
  geom_point(aes(x = truth, y = ab)) +
  facet_grid(parameter.type ~ model)

out %>% group_by(parameter) %>% summarise(max(truth), min(truth))


data.summary <- rbind(data %>%
    mutate(parameter = fct_recode(parameter, "beta0" = "mu.b0",
                                "beta1" = "mu.b1",
                                "gamma0" = "mu.g0",
                                "gamma1" = "mu.g1"),
           metric = "absolute bias") %>%
    select("model", "parameter", "parameter.type", "metric", "ab.iqrL", "ab.q1", "ab.q2", "ab.q3", "ab.iqrH") %>%
      rename("iqrL" = "ab.iqrL", "q1" = "ab.q1", "q2" = "ab.q2", "q3" = "ab.q3", "iqrH" = "ab.iqrH"),
    data %>%
      mutate(parameter = fct_recode(parameter, "beta0" = "mu.b0",
                                    "beta1" = "mu.b1",
                                    "gamma0" = "mu.g0",
                                    "gamma1" = "mu.g1"),
             metric = "CV") %>%
      select("model", "parameter", "parameter.type", "metric", "cv.iqrL", "cv.q1", "cv.q2", "cv.q3", "cv.iqrH") %>%
      rename("iqrL" = "cv.iqrL", "q1" = "cv.q1", "q2" = "cv.q2", "q3" = "cv.q3", "iqrH" = "cv.iqrH"))

data.summary <- data.summary %>%
  mutate(iqrL = ifelse(metric == "CV" & iqrL < 0, 0, iqrL))

Legend <- ggplotGrob(data.summary %>% filter(model %in% c("aux.cm", "integrated.cm", "prior.cm"),
                                             metric == "absolute bias",
                                             parameter == "beta0") %>%
                       mutate(model = factor(model, levels = c("aux.cm", "prior.cm", "integrated.cm"))) %>% 
                       ggplot(data = .) +
                       geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
                       geom_boxplot(aes(x = model, ymin = iqrL, lower = q1, middle = q2, upper = q3, ymax = iqrH, color = model), 
                                    stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
                       facet_wrap(~parameter.type,
                                  nrow = 1, scales = "free") +
                       labs(y = "Absolute bias", x = "") +
                       #scale_x_discrete(labels = c("Fixed auxiliary value\nmulti-species model", "Informed prior\nmulti-species model", "Integrated\ncommunity model")) +
                       scale_color_brewer(labels = c("Fixed auxiliary value\nmulti-species model", "Informed prior\nmulti-species model", "Integrated\ncommunity model"), palette = "Paired") +
                       theme_few() +
                       theme(text = element_text(size = 14, family = "Times New Roman"),
                              legend.position = "bottom",
                             legend.title = element_blank(),
                             strip.text = element_text(color = "white"),
                             axis.text.x = element_blank(),
                             axis.ticks.x = element_blank()))$grobs[[26]]$grobs[[1]]

Fig2A <- ggplotGrob(data.summary %>% filter(model %in% c("aux.cm", "integrated.cm", "prior.cm"),
                        metric == "absolute bias",
                        parameter == "beta0") %>%
  mutate(model = factor(model, levels = c("aux.cm", "prior.cm", "integrated.cm"))) %>% 
  ggplot(data = .) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
  geom_boxplot(aes(x = model, ymin = iqrL, lower = q1, middle = q2, upper = q3, ymax = iqrH, color = model), 
               stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
  facet_wrap(~parameter.type,
             nrow = 1, scales = "free") +
  labs(y = "Absolute bias", x = "") +
  scale_color_brewer(palette = "Paired") +
  theme_few() +
  theme(text = element_text(family = "Times New Roman"),
        plot.margin = unit(c(0, 0, -0.0625, 0), "in"),
        legend.position = "none",
        strip.text = element_text(color = "white"),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank()))

param.lab <- c(expression(mu[beta[0]]), expression(beta['0,i=common']), expression(beta['0,i=rare']))

loc <- Fig2A$layout[grep("strip", Fig2A$layout$name),1:4]
loc <- loc %>% arrange(t,l)

for(i in 1:3){
  Fig2A <- gtable::gtable_add_grob(Fig2A, textGrob(param.lab[i], gp = gpar(fontsize = 10, fontface = 2)),
                                   t = loc$t[i], l = loc$l[i])
}


Fig2B <- ggplotGrob(data.summary %>% filter(model %in% c("aux.cm", "integrated.cm", "prior.cm"),
                                            metric == "absolute bias",
                                            parameter == "gamma0") %>%
                      mutate(model = factor(model, levels = c("aux.cm", "prior.cm", "integrated.cm"))) %>% 
                      ggplot(data = .) +
                      geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
                      geom_boxplot(aes(x = model, ymin = iqrL, lower = q1, middle = q2, upper = q3, ymax = iqrH, color = model), 
                                   stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
                      facet_wrap(~parameter.type,
                                 nrow = 1, scales = "free") +
                      labs(y = "", x = "") +
                      scale_color_brewer(palette = "Paired") +
                      theme_few() +
                      theme(text = element_text(family = "Times New Roman"),
                            plot.margin = unit(c(0, 0, -0.0625, 0), "in"),
                            legend.position = "none",
                            strip.text = element_text(color = "white"),
                            axis.text.x = element_blank(),
                            axis.ticks.x = element_blank()))

param.lab <- c(expression(mu[gamma[0]]), expression(gamma['0,i=common']), expression(gamma['0,i=rare']))

loc <- Fig2B$layout[grep("strip", Fig2B$layout$name),1:4]
loc <- loc %>% arrange(t,l)

for(i in 1:3){
  Fig2B <- gtable::gtable_add_grob(Fig2B, textGrob(param.lab[i], gp = gpar(fontsize = 10, fontface = 2)),
                                   t = loc$t[i], l = loc$l[i])
}

Fig2C <- ggplotGrob(data.summary %>% filter(model %in% c("aux.cm", "integrated.cm", "prior.cm"),
                                            metric == "CV",
                                            parameter == "beta0") %>%
                      mutate(model = factor(model, levels = c("aux.cm", "prior.cm", "integrated.cm"))) %>% 
                      ggplot(data = .) +
                      geom_boxplot(aes(x = model, ymin = iqrL, lower = q1, middle = q2, upper = q3, ymax = iqrH, color = model), 
                                   stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
                      facet_wrap(~parameter.type,
                                 nrow = 1, scales = "free") +
                      labs(y = "Coefficient of variation", x = "") +
                      scale_color_brewer(palette = "Paired") +
                      theme_few() +
                      theme(text = element_text(family = "Times New Roman"),
                            plot.margin = unit(c(-0.0625, 0, 0, 0), "in"),
                            legend.position = "none",
                            strip.text = element_text(color = "white"),
                            axis.text.x = element_blank(),
                            axis.ticks.x = element_blank()))

Fig2C$widths <- Fig2A$widths

Fig2D <- ggplotGrob(data.summary %>% filter(model %in% c("aux.cm", "integrated.cm", "prior.cm"),
                                            metric == "CV",
                                            parameter == "gamma0") %>%
                      mutate(model = factor(model, levels = c("aux.cm", "prior.cm", "integrated.cm"))) %>% 
                      ggplot(data = .) +
                      geom_boxplot(aes(x = model, ymin = iqrL, lower = q1, middle = q2, upper = q3, ymax = iqrH, color = model), 
                                   stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
                      facet_wrap(~parameter.type,
                                 nrow = 1, scales = "free") +
                      labs(y = "", x = "") +
                      scale_color_brewer(palette = "Paired") +
                      theme_few() +
                      theme(text = element_text(family = "Times New Roman"),
                            plot.margin = unit(c(-0.0625, 0, 0, 0), "in"),
                            legend.position = "none",
                            strip.text = element_text(color = "white"),
                            axis.text.x = element_blank(),
                            axis.ticks.x = element_blank()))

Fig2D$widths <- Fig2B$widths

tiff(file = "./PostAnalysis/Figure2.tiff", res = 600, width = 6.5, height = 5, units = "in")
gridExtra::grid.arrange(gridExtra::arrangeGrob(Fig2A, Fig2B, nrow = 1, padding = unit(0, "in")),
                        gridExtra::arrangeGrob(Fig2C, Fig2D, nrow = 1, padding = unit(0, "in")),
                        Legend, 
                        layout_matrix = matrix(rep(c(1,1,1,2,2,2,3), 2), nrow = 7), padding = unit(0, "in"))
dev.off()

#----------------------#
#-Alternative Figure 2-#
#----------------------#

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
      "Non-integrated multi-species model"         = "#E64B35",
      "Non-integrated single-species model"        = "#FFB185"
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
  # scale_x_continuous(
  #   breaks = function(lims) {
  #     pretty(lims, n = 3)
  #   }) +
  scale_x_continuous(
    breaks = 2) +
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

tiff(file = "./PostAnalysis/Figure2_alt.tiff", res = 600, width = 6.5, height = 8, units = "in")
gridExtra::grid.arrange(Figure2)
dev.off()

#-------------------------------#
#-Supplemental tables & figures-#
#-------------------------------#

TableS1 <- data %>% 
  mutate(model = fct_recode(model,
    "Integrated community model" = "integrated.cm" ,
    "Informed prior multi-species model" = "prior.cm",
    "Fixed auxiliary value multi-species model" = "aux.cm",
    "Single-visit count multi-species model" = "sdm.cm",
    "Integrated single-species model" = "integrated.ss",
    "Informed prior single-species model" = "prior.ss",
    "Fixed auxiliary value single-species model" = "aux.ss",
    "Single-visit count single-species model" = "sdm.ss"),
    `absolute bias` = paste0(round(ab.q2, digits = 3), 
                             " (", round(ab.q1, digits = 3), 
                             ", ", round(ab.q3, digits = 3), ")"),
    `coefficient of variation` = paste0(round(cv.q2, digits = 3), 
                             " (", round(cv.q1, digits = 3), 
                             ", ", round(cv.q3, digits = 3), ")")) %>% 
  select(c(model, parameter, parameter.type, `absolute bias`, `coefficient of variation`))

TableS1 <- data %>% filter(model != "auxiliary") %>%
  filter(parameter %in% c("beta0", "beta1", "gamma0", "gamma1", "mu.b0", "mu.b1", "mu.g0", "mu.g1", "sd.b0", "sd.b1", "sd.g0", "sd.g1")) %>%
  mutate(model = fct_recode(model,
                            "Integrated community model" = "integrated.cm" ,
                            "Informed prior multi-species model" = "prior.cm",
                            "Fixed auxiliary value multi-species model" = "aux.cm",
                            "Non-integrated multi-species model" = "sdm.cm",
                            "Integrated single-species model" = "integrated.ss",
                            "Informed prior single-species model" = "prior.ss",
                            "Fixed auxiliary value single-species model" = "aux.ss",
                            "Non-integrated single-species model" = "sdm.ss"),
         parameter.type = fct_recode(parameter.type,
                                     "Common Species" = "max.spec",
                                     "Rare Species" = "min.spec",
                                     "Community-level" = "community"),
         # `absolute bias` = paste0(round(ab.q2, digits = 3), 
         #                          " (", round(ab.q1, digits = 3), 
         #                          ", ", round(ab.q3, digits = 3), ")"),
         # `coefficient of variation` = paste0(round(cv.q2, digits = 3), 
         #                                     " (", round(cv.q1, digits = 3), 
         #                                     ", ", round(cv.q3, digits = 3), ")"),
         `rmse` = paste0(round(rmse, digits = 3))) %>% 
  arrange(parameter, parameter.type, model) %>%
  # select(c(model, parameter, parameter.type, `absolute bias`, `coefficient of variation`, `rmse`))
  select(c(model, parameter, parameter.type, `rmse`))

write.csv(TableS1, file = "./PostAnalysis/TableS1.csv")

#-Environmental covariates-#

FigS1A <- ggplotGrob(data.summary %>% filter(model %in% c("aux.cm", "integrated.cm", "prior.cm"),
                                            metric == "absolute bias",
                                            parameter == "beta1") %>%
                      mutate(model = factor(model, levels = c("aux.cm", "prior.cm", "integrated.cm"))) %>% 
                      ggplot(data = .) +
                      geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
                      geom_boxplot(aes(x = model, ymin = iqrL, lower = q1, middle = q2, upper = q3, ymax = iqrH, color = model), 
                                   stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
                      facet_wrap(~parameter.type,
                                 nrow = 1, scales = "free") +
                      labs(y = "Absolute bias", x = "") +
                      scale_color_brewer(palette = "Paired") +
                      theme_few() +
                      theme(plot.margin = unit(c(0, 0, -0.0625, 0), "in"),
                            legend.position = "none",
                            strip.text = element_text(color = "white"),
                            axis.text.x = element_blank(),
                            axis.ticks.x = element_blank()))

param.lab <- c(expression(mu[beta[1]]), expression(beta['1,i=common']), expression(beta['1,i=rare']))

loc <- FigS1A$layout[grep("strip", FigS1A$layout$name),1:4]
loc <- loc %>% arrange(t,l)

for(i in 1:3){
  FigS1A <- gtable::gtable_add_grob(FigS1A, textGrob(param.lab[i], gp = gpar(fontsize = 10, fontface = 2)),
                                   t = loc$t[i], l = loc$l[i])
}


FigS1B <- ggplotGrob(data.summary %>% filter(model %in% c("aux.cm", "integrated.cm", "prior.cm"),
                                            metric == "absolute bias",
                                            parameter == "gamma1") %>%
                      mutate(model = factor(model, levels = c("aux.cm", "prior.cm", "integrated.cm"))) %>% 
                      ggplot(data = .) +
                      geom_hline(yintercept = 0, linetype = "dashed", color = "black") +
                      geom_boxplot(aes(x = model, ymin = iqrL, lower = q1, middle = q2, upper = q3, ymax = iqrH, color = model), 
                                   stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
                      facet_wrap(~parameter.type,
                                 nrow = 1, scales = "free") +
                      labs(y = "", x = "") +
                      scale_color_brewer(palette = "Paired") +
                      theme_few() +
                      theme(plot.margin = unit(c(0, 0, -0.0625, 0), "in"),
                            legend.position = "none",
                            strip.text = element_text(color = "white"),
                            axis.text.x = element_blank(),
                            axis.ticks.x = element_blank()))

param.lab <- c(expression(mu[gamma[1]]), expression(gamma['1,i=common']), expression(gamma['1,i=rare']))

loc <- FigS1B$layout[grep("strip", FigS1B$layout$name),1:4]
loc <- loc %>% arrange(t,l)

for(i in 1:3){
  FigS1B <- gtable::gtable_add_grob(FigS1B, textGrob(param.lab[i], gp = gpar(fontsize = 10, fontface = 2)),
                                   t = loc$t[i], l = loc$l[i])
}

FigS1C <- ggplotGrob(data.summary %>% filter(model %in% c("aux.cm", "integrated.cm", "prior.cm"),
                                            metric == "CV",
                                            parameter == "beta1") %>%
                      mutate(model = factor(model, levels = c("aux.cm", "prior.cm", "integrated.cm"))) %>% 
                      ggplot(data = .) +
                      geom_boxplot(aes(x = model, ymin = iqrL, lower = q1, middle = q2, upper = q3, ymax = iqrH, color = model), 
                                   stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
                      facet_wrap(~parameter.type,
                                 nrow = 1, scales = "free") +
                      labs(y = "Coefficient of variation", x = "") +
                      scale_color_brewer(palette = "Paired") +
                      theme_few() +
                      theme(plot.margin = unit(c(-0.0625, 0, 0, 0), "in"),
                            legend.position = "none",
                            strip.text = element_text(color = "white"),
                            axis.text.x = element_blank(),
                            axis.ticks.x = element_blank()))

FigS1C$widths <- FigS1A$widths

FigS1D <- ggplotGrob(data.summary %>% filter(model %in% c("aux.cm", "integrated.cm", "prior.cm"),
                                            metric == "CV",
                                            parameter == "gamma1") %>%
                      mutate(model = factor(model, levels = c("aux.cm", "prior.cm", "integrated.cm"))) %>% 
                      ggplot(data = .) +
                      geom_boxplot(aes(x = model, ymin = iqrL, lower = q1, middle = q2, upper = q3, ymax = iqrH, color = model), 
                                   stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
                      facet_wrap(~parameter.type,
                                 nrow = 1, scales = "free") +
                      labs(y = "", x = "") +
                      scale_color_brewer(palette = "Paired") +
                      theme_few() +
                      theme(plot.margin = unit(c(-0.0625, 0, 0, 0), "in"),
                            legend.position = "none",
                            strip.text = element_text(color = "white"),
                            axis.text.x = element_blank(),
                            axis.ticks.x = element_blank()))

FigS1D$widths <- FigS1B$widths

tiff(file = "./PostAnalysis/FigureS1.tiff", res = 600, width = 6.5, height = 5, units = "in")
gridExtra::grid.arrange(gridExtra::arrangeGrob(FigS1A, FigS1B, nrow = 1, padding = unit(0, "in")),
                        gridExtra::arrangeGrob(FigS1C, FigS1D, nrow = 1, padding = unit(0, "in")),
                        Legend, 
                        layout_matrix = matrix(rep(c(1,1,1,2,2,2,3), 2), nrow = 7), padding = unit(0, "in"))
dev.off()

#-All models-#
FigS2A <- ggplotGrob(data.summary %>% filter(model != "auxiliary",
                                             metric == "absolute bias",
                                             parameter == "beta0") %>%
                       mutate(model = factor(model, levels = c("sdm.ss", "aux.ss", "prior.ss", "integrated.ss", 
                                                               "sdm.cm", "aux.cm", "prior.cm", "integrated.cm"))) %>% 
                       ggplot(data = .) +
                       geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
                       geom_boxplot(aes(y = model, xmin = iqrL, xlower = q1, xmiddle = q2, xupper = q3, xmax = iqrH), 
                                    stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
                       scale_y_discrete(labels = c(
                         "integrated.cm" = "Integrated\ncommunity model",
                         "prior.cm" = "Informed prior\nmulti-species model",
                         "aux.cm" = "Fixed auxiliary value\nmulti-species model",
                         "sdm.cm" = "Single-visit count\nmulti-species model",
                         "integrated.ss" = "Integrated\n single-species model",
                         "prior.ss" = "Informed prior\nsingle-species model",
                         "aux.ss" = "Fixed auxiliary value\nsingle-species model",
                         "sdm.ss" = "Single-visit count\nsingle-species model")) +
                       facet_grid(~parameter.type,
                                  scales = "free", drop = FALSE) +
                       labs(y = "", x = "") +
                       theme_few() +
                       theme(plot.margin = unit(c(0, 0, 0, 0), "in"),
                             legend.position = "none",
                             strip.text = element_text(color = "white")))

param.lab <- c(expression(mu[beta[0]]), expression(beta['0,i=common']), expression(beta['0,i=rare']))

loc <- FigS2A$layout[grep("strip", FigS2A$layout$name),1:4]
loc <- loc %>% arrange(t,l)

for(i in 1:3){
  FigS2A <- gtable::gtable_add_grob(FigS2A, textGrob(param.lab[i], gp = gpar(fontsize = 10, fontface = 2)),
                                    t = loc$t[i], l = loc$l[i])
}


FigS2B <- ggplotGrob(data.summary %>% filter(model != "auxiliary",
                                             metric == "absolute bias",
                                             parameter == "gamma0") %>%
                       mutate(model = factor(model, levels = c("sdm.ss", "aux.ss", "prior.ss", "integrated.ss", 
                                                               "sdm.cm", "aux.cm", "prior.cm", "integrated.cm"))) %>% 
                       ggplot(data = .) +
                       geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
                       geom_boxplot(aes(y = model, xmin = iqrL, xlower = q1, xmiddle = q2, xupper = q3, xmax = iqrH), 
                                    stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
                       facet_grid(~parameter.type,
                                  scales = "free", drop = FALSE) +
                       labs(y = "", x = "") +
                       theme_few() +
                       theme(plot.margin = unit(c(0, 0, 0, 0), "in"),
                             legend.position = "none",
                             axis.text.y = element_blank(),
                             axis.ticks.y = element_blank(),
                             strip.text = element_text(color = "white")))

param.lab <- c(expression(mu[gamma[0]]), expression(gamma['0,i=common']), expression(gamma['0,i=rare']))

loc <- FigS2B$layout[grep("strip", FigS2B$layout$name),1:4]
loc <- loc %>% arrange(t,l)

for(i in 1:3){
  FigS2B <- gtable::gtable_add_grob(FigS2B, textGrob(param.lab[i], gp = gpar(fontsize = 10, fontface = 2)),
                                    t = loc$t[i], l = loc$l[i])
}

FigS2C <- ggplotGrob(data.summary %>% filter(model != "auxiliary",
                                             metric == "CV",
                                             parameter == "beta0") %>%
                       mutate(model = factor(model, levels = c("sdm.ss", "aux.ss", "prior.ss", "integrated.ss", 
                                                               "sdm.cm", "aux.cm", "prior.cm", "integrated.cm"))) %>% 
                       ggplot(data = .) +
                       geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
                       geom_boxplot(aes(y = model, xmin = iqrL, xlower = q1, xmiddle = q2, xupper = q3, xmax = iqrH), 
                                    stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
                       scale_y_discrete(labels = c(
                         "integrated.cm" = "Integrated\ncommunity model",
                         "prior.cm" = "Informed prior\nmulti-species model",
                         "aux.cm" = "Fixed auxiliary value\nmulti-species model",
                         "sdm.cm" = "Single-visit count\nmulti-species model",
                         "integrated.ss" = "Integrated\n single-species model",
                         "prior.ss" = "Informed prior\nsingle-species model",
                         "aux.ss" = "Fixed auxiliary value\nsingle-species model",
                         "sdm.ss" = "Single-visit count\nsingle-species model")) +
                       facet_grid(~parameter.type,
                                  scales = "free", drop = FALSE) +
                       labs(y = "", x = "Coefficient of variation") +
                       theme_few() +
                       theme(plot.margin = unit(c(0, 0, 0, 0), "in"),
                             legend.position = "none",
                             strip.text = element_text(color = "white")))

FigS2C$widths <- FigS2A$widths

FigS2D <- ggplotGrob(data.summary %>% filter(model != "auxiliary",
                                             metric == "CV",
                                             parameter == "gamma0") %>%
                       mutate(model = factor(model, levels = c("sdm.ss", "aux.ss", "prior.ss", "integrated.ss", 
                                                               "sdm.cm", "aux.cm", "prior.cm", "integrated.cm"))) %>% 
                       ggplot(data = .) +
                       geom_vline(xintercept = 0, linetype = "dashed", color = "black") +
                       geom_boxplot(aes(y = model, xmin = iqrL, xlower = q1, xmiddle = q2, xupper = q3, xmax = iqrH), 
                                    stat = "identity", position = position_dodge2(preserve = "single"), alpha = 0.5) +
                       facet_grid(~parameter.type,
                                  scales = "free", drop = FALSE) +
                       labs(y = "", x = "Coefficient of variation") +
                       theme_few() +
                       theme(plot.margin = unit(c(0, 0, 0, 0), "in"),
                             legend.position = "none",
                             strip.text = element_text(color = "white")))

FigS2D$widths <- FigS2B$widths

tiff(file = "./PostAnalysis/FigureS1.tiff", res = 600, width = 6.5, height = 5, units = "in")
gridExtra::grid.arrange(gridExtra::arrangeGrob(FigS2A, FigS2B, nrow = 1, padding = unit(0, "in"), 
                                               bottom = grid::textGrob("Absolute bias", just=c("center","bottom"), 
                                                                       gp=grid::gpar(fontsize=12))),
                        gridExtra::arrangeGrob(FigS2C, FigS2D, nrow = 1, padding = unit(0, "in")),
                        layout_matrix = matrix(rep(c(1,1,1,1,2,3,3,3,3,4), 2), nrow = 7), padding = unit(0, "in"))
dev.off()

#------------------#
#----CASE STUDY----#
#------------------#

mean.growth <- summary(out)[[1]][paste0("gamma0[", rep(1:10, each = 9), ", ", rep(1:9, 10), "]"), "Mean"]
l95.growth <- summary(out)[[2]][paste0("gamma0[", rep(1:10, each = 9), ", ", rep(1:9, 10), "]"), "2.5%"]
u95.growth <- summary(out)[[2]][paste0("gamma0[", rep(1:10, each = 9), ", ", rep(1:9, 10), "]"), "97.5%"]

apply(matrix(mean.growth, nrow = 10, ncol = 9, byrow = T), MARGIN = 2, mean)
table(apply(matrix(mean.growth, nrow = 10, ncol = 9, byrow = T), MARGIN = 1, which.min))
table(apply(matrix(mean.growth, nrow = 10, ncol = 9, byrow = T), MARGIN = 1, which.max))

TableS2 <-  cbind(matrix(paste0(round(mean.growth, digits = 3),
                         " (", round(l95.growth, digits = 3),
                         ", ", round(u95.growth, digits = 3), ")"
                         ), nrow = 10, ncol = 9, byrow = T),
                  paste0(round(summary(out)[[1]][paste0("mu.g0[", 1:10, "]"), "Mean"], digits = 3),
                         " (", round(summary(out)[[2]][paste0("mu.g0[", 1:10, "]"), "2.5%"], digits = 3),
                         ", ", round(summary(out)[[2]][paste0("mu.g0[", 1:10, "]"), "97.5%"], digits = 3), ")"
                  ))
                  

colnames(TableS2) <- c("Admirality Inlet", "Central Puget Sound", "East Strait of Juan de Fuca", "Hood Canal",
                       "San Juan Islands", "South Puget Sound", "Strait of Georgia", "West Strait of Juan de Fuca",
                       "Whidbey Basin", "Salish Sea")

rownames(TableS2) <- c("Barrow's goldeneye",
                       "Black Scoter",
                       "Bufflehead",
                       "Common goldeneye",
                       "Common merganser",
                       "Harlequin duck",
                       #"Hooded merganser",
                       "Long-tailed duck",
                       "Red-breasted merganser",
                       "Surf scoter",
                       "White-winged scoter") 
