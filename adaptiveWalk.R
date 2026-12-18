# Adaptive walk figures

# Add predictors to quant gen data
d_qg <- AddCombosToDF(d_qg)

# Proportion of each model that adapted
d_prop_adapted <- d_qg %>% group_by(model, nloci, tau, r) %>%
  filter(gen == 59950) %>%
  summarise(n = n(),
                   nAdapted = sum(isAdapted),
                   pAdapted = mean(isAdapted)
  )

# Average over nloci
# How many adapted in low recombination scenarios?
d_prop_adapted <- d_qg %>%
  mutate(r_cut = cut(r, breaks = c(0, 1e-7, 1),
                     labels = c("Low", "High"))) %>%
  group_by(model, tau, r_cut) %>%
  filter(gen == 59950) %>%
  summarise(n = n(),
            nAdapted = sum(isAdapted),
            pAdapted = mean(isAdapted)
  )
d_prop_adapted

# Output to table
stargazer(d_prop_adapted)

# Summarise phenotype trajectories
d_adapted_sum <- d_qg %>%
  group_by(gen, model, nloci, tau, r) %>%
  filter(isAdapted, gen >= 49500) %>%
  mutate(gen = gen - 50000) %>%
  group_by(gen, model, nloci, tau, r) %>%
  summarise(meanPhenomean = mean(phenomean),
            SEPhenomean = se(phenomean),
            sdPhenomean = sd(phenomean),
            meanPhenovar = mean(phenovar),
            sdPhenovar = sd(phenovar),
            SEH = se(meanH),
            meanH = mean(meanH)
            )

d_adapted_fig_prop <- d_qg %>%
  group_by(gen, model, nloci, tau, r) %>%
  filter(gen >= 49500) %>%
  mutate(gen = gen - 50000) %>%
  group_by(gen, model, nloci, tau, r) %>%
  summarise(n = n(),
            nAdapted = sum(isAdapted),
            pAdapted = mean(isAdapted)
  )

# Fig 1 - Survivorship curve
d_qg %>%
  distinct() %>%
  group_by(seed, modelindex) %>%
  mutate(timeToAdapt = first(gen[gen > 50000 & between(phenomean, 1.9, 2.1)]) - 50000) %>%
  ungroup() %>%
  filter(gen > 50000, r %in% r_subsample,
         nloci == 1024 | nloci == 4, tau == 0.0125) %>%
  select(modelindex, seed, model, r, nloci, timeToAdapt) %>%
  group_by(modelindex, seed, model, nloci, r) %>%
  slice_head(n = 1) %>%
  mutate(status = !is.na(timeToAdapt),
         status = factor(status, levels = c("FALSE", "TRUE"),
                         labels = c("Maladapted", "Adapted"))) %>%
  ungroup() -> d_qg_surv

# Mean time to adapt per model
d_qg_surv %>%
  filter(!is.na(timeToAdapt)) %>%
  group_by(model, r) %>%
  summarise(meanTTA = mean(timeToAdapt),
            CITTA = CI(timeToAdapt)) -> d_tta
d_tta

# What is the proportional change in tta going from low to high recombination?
d_tta %>%
  filter(log10(r) != -5) %>%
  summarise(propChange = abs(diff(meanTTA)) / max(meanTTA))

d_qg_surv$timeToAdapt[is.na(d_qg_surv$timeToAdapt)] <- 10000

d_qg_surv <- d_qg_surv %>%
  mutate(model_r = interaction(model, r, nloci, sep = "_"))

# Proportion adapted as stacked area plot
d_surv <- cuminc(Surv(timeToAdapt, status) ~ model_r, 
                      data = d_qg_surv)$tidy %>%
  rename(Adapted = cum.event,
         model_r = strata) %>%
  mutate(Maladapted = 1 - (Adapted/48),
         Adapted = Adapted/48) %>%
  pivot_longer(cols = c(Adapted, Maladapted),
               names_to = "category",
               values_to = "p") %>%
  select(time, model_r, category, p)

d_surv <- d_surv %>%
  separate_wider_delim(model_r, names = c("model", "r", "nloci"), delim = "_") %>%
  mutate(r = as.numeric(r),
         nloci = as.numeric(nloci),
         model = factor(model, levels = c("Add", "K", "ODE"),
                        labels = c("Additive", "K+", "K-")))

ggplot(d_surv %>% filter(nloci == 4),
       aes(x = time, y = p, fill = category)) +
  facet_nested("Recombination rate (log10)" + log10(r) ~ "Model" + model) +
  geom_area() +
  scale_fill_manual(values = rev(paletteer_d("MetBrewer::Egypt", n = 2))) +
  labs(x = "Generations post-optimum shift", y = "Proportion of simulations", fill = "Outcome") +
  scale_x_continuous(labels = scales::comma) +
  theme_bw() +
  theme(legend.position = "bottom",
        text = element_text(size = 14)) -> plt_surv_nloci4

ggplot(d_surv %>% filter(nloci == 1024),
       aes(x = time, y = p, fill = category)) +
  facet_nested("Recombination rate (log10)" + log10(r) ~ "Model" + model) +
  geom_area() +
  scale_fill_manual(values = rev(paletteer_d("MetBrewer::Egypt", n = 2))) +
  labs(x = "Generations post-optimum shift", y = "Proportion of simulations", fill = "Outcome") +
  scale_x_continuous(labels = scales::comma) +
  theme_bw() +
  theme(legend.position = "bottom",
        text = element_text(size = 14)) -> plt_surv_nloci1024

leg <- get_legend(plt_surv_nloci1024)

plt_surv <- plot_grid(plt_surv_nloci4 + theme(legend.position = "none",
                                              panel.spacing = unit(1, "lines")),
                      plt_surv_nloci1024 + theme(legend.position = "none",
                                                 panel.spacing = unit(1, "lines")),
                      nrow = 2,
                      labels = "AUTO")

plot_grid(plt_surv,
          leg,
          nrow = 2,
          rel_heights = c(1, 0.1))

ggsave("plt_surv.png", device = png, dpi = 600, 
       bg = "white", height = 9.2, width = 8.5)




# Small fx only: Fig. 1
SPACER <- 0.2
ggplot(d_adapted_sum %>% filter(tau == 0.0125, r %in% r_subsample),
       aes(x = gen, y = meanPhenomean, colour = model)) +
  facet_grid(log10(r)~nloci) +
  geom_line() +
  geom_hline(yintercept = 2, linetype = "dashed") +
  geom_text(data = d_adapted_fig_prop %>%
              filter(gen == -500, tau == 0.0125, r %in% r_subsample) %>%
              mutate(pAdapted = round(pAdapted, digits = 3)),
            aes(x = 6500,
                y = 0.85 + SPACER * as.numeric(factor(model, levels = c("Add", "K", "ODE"))),
                label = paste("p =", pAdapted), colour = model, hjust = 0),
            show.legend = F) +
  geom_ribbon(aes(ymin = meanPhenomean - sdPhenomean,
                  ymax = meanPhenomean + sdPhenomean, fill = model), colour = NA,
              alpha = 0.2) +
  scale_y_continuous(sec.axis = sec_axis(~ ., name = "Recombination rate (log10)",
                                         breaks = NULL, labels = NULL)) +
  scale_x_continuous(labels = scales::comma,
                     sec.axis = sec_axis(~ ., name = "Number of QTLs",
                                         breaks = NULL, labels = NULL)) +
  scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-")) +
  scale_fill_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                    labels = c("Additive", "K+", "K-"), guide = "none") +
  labs(x = "Generations post-optimum shift", y = "Mean phenotype",
       colour = "Model") +
  theme_bw() +
  theme(legend.position = "bottom", text = element_text(size = 12),
        panel.spacing = unit(0.75, "lines"))
ggsave("plt_adapt_smlfx.png", width = 12, height = 5, device = png, dpi = 350)

#######
# Mean Z (K+) as a function of mean Z (K-) and mean Z(Additive) (Supp fig 5)
d_adapted_permod_sum <- d_adapted_sum %>%
  filter(tau == 0.0125, r %in% r_subsample, nloci == 1024) %>%
  select(gen, model, nloci, tau, r, meanPhenomean, SEPhenomean) %>%
  pivot_wider(names_from = "model",
              values_from = c("meanPhenomean", "SEPhenomean")
              )

ggplot(d_adapted_permod_sum,
       aes(x = meanPhenomean_ODE, y = meanPhenomean_K, colour = factor(log10(r))),
       group = as.factor(gen)) +
  geom_line() +
  geom_ribbon(aes(xmin = meanPhenomean_ODE - SEPhenomean_ODE,
                  xmax = meanPhenomean_ODE + SEPhenomean_ODE,
                  ymin = meanPhenomean_K - SEPhenomean_K,
                  ymax = meanPhenomean_K + SEPhenomean_K,
                  fill = factor(log10(r))),
              colour = NA,
              show.legend = F, alpha = 0.5) +
  geom_hline(yintercept = 2, linetype = "dashed") +
  scale_colour_manual(values = c("#41476BFF", "#9E6374FF", "#EFBC82FF")) +
  scale_fill_manual(values = c("#41476BFF", "#9E6374FF", "#EFBC82FF")) +
  labs(x = "Mean phenotype (K-)", y = "Mean phenotype (K+)",
       colour = "Recombination rate (log10)") +
  theme_bw() +
  theme(legend.position = "bottom", text = element_text(size = 12),
        panel.spacing = unit(0.75, "lines")) -> plt_meanpheno_KvsODE

ggplot(d_adapted_permod_sum,
       aes(x = meanPhenomean_Add, y = meanPhenomean_K, colour = factor(log10(r))),
       group = as.factor(gen)) +
  geom_line() +
  geom_ribbon(aes(xmin = meanPhenomean_Add - SEPhenomean_Add,
                  xmax = meanPhenomean_Add + SEPhenomean_Add,
                  ymin = meanPhenomean_K - SEPhenomean_K,
                  ymax = meanPhenomean_K + SEPhenomean_K,
                  fill = factor(log10(r))),
              colour = NA,
              show.legend = F, alpha = 0.5) +
  geom_hline(yintercept = 2, linetype = "dashed") +
  scale_colour_manual(values = c("#41476BFF", "#9E6374FF", "#EFBC82FF")) +
  scale_fill_manual(values = c("#41476BFF", "#9E6374FF", "#EFBC82FF")) +
  labs(x = "Mean phenotype (Additive)", y = "Mean phenotype (K+)",
       colour = "Recombination rate (log10)") +
  theme_bw() +
  theme(legend.position = "bottom", text = element_text(size = 12),
        panel.spacing = unit(0.75, "lines")) -> plt_meanpheno_KvsAdd

ggplot(d_adapted_permod_sum,
       aes(x = meanPhenomean_Add, y = meanPhenomean_ODE, colour = factor(log10(r))),
       group = as.factor(gen)) +
  geom_line() +
  geom_ribbon(aes(xmin = meanPhenomean_Add - SEPhenomean_Add,
                  xmax = meanPhenomean_Add + SEPhenomean_Add,
                  ymin = meanPhenomean_ODE - SEPhenomean_ODE,
                  ymax = meanPhenomean_ODE + SEPhenomean_ODE,
                  fill = factor(log10(r))),
              colour = NA,
              show.legend = F, alpha = 0.5) +
  geom_hline(yintercept = 2, linetype = "dashed") +
  scale_colour_manual(values = c("#41476BFF", "#9E6374FF", "#EFBC82FF")) +
  scale_fill_manual(values = c("#41476BFF", "#9E6374FF", "#EFBC82FF")) +
  labs(x = "Mean phenotype (Additive)", y = "Mean phenotype (K-)",
       colour = "Recombination rate (log10)") +
  theme_bw() +
  theme(legend.position = "bottom", text = element_text(size = 12),
        panel.spacing = unit(0.75, "lines")) -> plt_meanpheno_ODEvsAdd

leg_meanpheno <- get_legend(plt_meanpheno_KvsODE)

plt_meanpheno_permodel <-
  plot_grid(plt_meanpheno_KvsAdd + theme(legend.position = "none"),
          plt_meanpheno_KvsODE + theme(legend.position = "none"),
          plt_meanpheno_ODEvsAdd + theme(legend.position = "none"),
          nrow = 1,
          labels = "AUTO")

plot_grid(plt_meanpheno_permodel,
            leg_meanpheno,
            nrow = 2,
          rel_heights = c(1, 0.1))
ggsave("plt_adapt_permod.png", width = 12, height = 4.5, bg = "white",
       device = png, dpi = 350)


# Burn-in evolution of molecular components vs phenotype (Fig. SY)
d_qg_burnin <- d_qg %>%
  filter(gen <= 50000, tau == 0.0125, model == "K") %>%
  select(gen, seed, r, nloci, phenomean, aZ, bZ, KZ, KXZ) %>%
  pivot_longer(cols = 5:9, names_to = "trait", values_to = "meanTrait")

burnin_labels <- c(
  "aZ" = TeX("$\\alpha_Z$", output = "character"),
  "bZ" = TeX("$\\beta_Z$", output = "character"),
  "KXZ" = TeX("$K_{XZ}$", output = "character"),
  "KZ" = TeX("$K_Z$", output = "character"),
  "phenomean" = TeX("$Z$", output = "character")
)

ggplot(d_qg_burnin,
       aes(x = gen, y = meanTrait,
           group = interaction(r, nloci, seed))) +
  facet_nested("Trait/Molecular component" + trait ~ .,
               labeller = labeller(trait = as_labeller(burnin_labels, default = label_parsed))) +
  geom_line(alpha = 0.8, colour = "grey") +
  scale_x_continuous(labels = scales::comma) +
  labs(x = "Generation", y = "Mean phenotype/molecular component value") +
  theme_bw() +
  theme(legend.position = "bottom", text = element_text(size = 12),
        panel.spacing = unit(0.75, "lines"))
ggsave("plt_sysdrift.png", width = 5, height = 6, bg = "white",
       device = png, dpi = 350)



# Time to adaptation
d_adaptTime <- d_qg %>% filter(gen >= 49500) %>%
  mutate(gen = gen - 50000,
                isAdapted = between(phenomean, 1.9, 2.1),
                isAdapting = between(phenomean, 1.0, 1.9)) %>%
  group_by(seed, model, nloci, tau, r) %>%
  mutate(adaptTime = ifelse(any(isAdapted), min(gen[isAdapted]), -1),
                initRespTime = ifelse(any(isAdapting), min(gen[isAdapting]), -1)) %>%
  distinct(seed, model, nloci, tau, r, .keep_all = T) %>%
  ungroup()

# Distribution of adaptation times for larger effect sizes
ggplot(d_adaptTime %>% filter(adaptTime > -1,
                              r %in% r_subsample,
                              tau > 0.0125) %>%
         mutate(r_title = "Recombination rate (log10)",
                tau_title = "Mutational effect size variance"),
       aes(x = adaptTime, fill = model), alpha = 0.4) +
  facet_nested(r_title + log10(r) ~ tau_title + tau) +
  scale_fill_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                    labels = c("Additive", "K+", "K-")) +
  scale_x_continuous(labels = scales::comma) +
  geom_density(alpha = 0.6) +
  theme_bw() +
  theme(legend.position = "bottom", text = element_text(size = 14)) +
  labs(x = "Time to adaptation (Generations)", y = "Density", fill = "Model")
ggsave("sfig_timetoadaptation_largetau.png", device = png, width = 10, height = 6)

# Average adaptation time in the larger effect size models
mean(d_adaptTime[d_adaptTime$tau > 0.0125,]$adaptTime)
CI(d_adaptTime[d_adaptTime$tau > 0.0125,]$adaptTime)

# Mean phenotype figures for large effect models
{
  ggplot(d_adapted_sum %>% filter(tau == 0.0125),
         aes(x = gen, y = meanPhenomean, colour = model),
         group = as.factor(seed)) +
    facet_grid(log10(r)~nloci) +
    geom_line() +
    geom_hline(yintercept = 2, linetype = "dashed") +
    ggtitle("Tau = 0.0125") +
    geom_ribbon(aes(ymin = meanPhenomean - sdPhenomean,
                    ymax = meanPhenomean + sdPhenomean, fill = model), colour = NA,
                alpha = 0.2) +
    scale_y_continuous(sec.axis = sec_axis(~ ., name = "Recombination rate (log10)",
                                           breaks = NULL, labels = NULL)) +
    scale_x_continuous(labels = scales::comma,
                       sec.axis = sec_axis(~ ., name = "Number of QTLs",
                                           breaks = NULL, labels = NULL)) +
    scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                        labels = c("Additive", "K+", "K-")) +
    scale_fill_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-"), guide = "none") +
    labs(x = "Generations post-optimum shift", y = "Mean phenotype",
         colour = "Model") +
    theme_bw() +
    theme(legend.position = "bottom", text = element_text(size = 14)) -> adapt_grid_smlFX
  ggsave("adapt_grid_smlFX.png", adapt_grid_smlFX, width = 14, height = 10, device = png)

  ggplot(d_adapted_sum %>% filter(tau == 0.125),
         aes(x = gen, y = meanPhenomean, colour = model),
         group = as.factor(seed)) +
    facet_grid(log10(r)~nloci) +
    geom_line() +
    geom_hline(yintercept = 2, linetype = "dashed") +
    ggtitle("Tau = 0.125") +
    geom_ribbon(aes(ymin = meanPhenomean - sdPhenomean,
                    ymax = meanPhenomean + sdPhenomean, fill = model), colour = NA,
                alpha = 0.2) +
    scale_y_continuous(sec.axis = sec_axis(~ ., name = "Recombination rate (log10)",
                                           breaks = NULL, labels = NULL)) +
    scale_x_continuous(labels = scales::comma,
                       sec.axis = sec_axis(~ ., name = "Number of QTLs",
                                           breaks = NULL, labels = NULL)) +
    scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                        labels = c("Additive", "K+", "K-")) +
    scale_fill_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-"), guide = "none") +
    labs(x = "Generations post-optimum shift", y = "Mean phenotype",
         colour = "Model") +
    theme_bw() +
    theme(legend.position = "bottom", text = element_text(size = 14)) -> adapt_grid_medFX
  ggsave("adapt_grid_medFX.png", adapt_grid_medFX, width = 14, height = 10, device = png)

  ggplot(d_adapted_sum %>% filter(tau == 1.25),
         aes(x = gen, y = meanPhenomean, colour = model),
         group = as.factor(seed)) +
    facet_grid(log10(r)~nloci) +
    geom_line() +
    geom_hline(yintercept = 2, linetype = "dashed") +
    ggtitle("Tau = 1.25") +
    geom_ribbon(aes(ymin = meanPhenomean - sdPhenomean,
                    ymax = meanPhenomean + sdPhenomean, fill = model), colour = NA,
                alpha = 0.2) +
    scale_y_continuous(sec.axis = sec_axis(~ ., name = "Recombination rate (log10)",
                                           breaks = NULL, labels = NULL)) +
    scale_x_continuous(labels = scales::comma,
                       sec.axis = sec_axis(~ ., name = "Number of QTLs",
                                           breaks = NULL, labels = NULL)) +
    scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                        labels = c("Additive", "K+", "K-")) +
    scale_fill_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-"), guide = "none") +
    labs(x = "Generations post-optimum shift", y = "Mean phenotype",
         colour = "Model") +
    theme_bw() +
    theme(legend.position = "bottom", text = element_text(size = 14)) -> adapt_grid_lrgFX
  ggsave("adapt_grid_lrgFX.png", adapt_grid_lrgFX, width = 14, height = 10, device = png)

  adapt_grid <- plot_grid(adapt_grid_smlFX, adapt_grid_medFX, adapt_grid_lrgFX,
                          labels = "AUTO", nrow = 3)

  ggsave("adapt_grid.png", adapt_grid, width = 14, height = 30, device = png)
}

# Adaptive walk following randomised starting points
d_qg_rs <- data.table::fread(paste0(DATA_PATH, "slim_qg_randomisedStarts.csv"), header = F,
                          sep = ",", colClasses = c("integer", "factor", "factor",
                                                    rep("numeric", times = 12)),
                          col.names = c("gen", "seed", "modelindex", "meanH", "VA",
                                        "phenomean", "phenovar", "dist", "w", "deltaPheno",
                                        "deltaw", "aZ", "bZ", "KZ", "KXZ"),
                          fill = T)

# Add on optPerc
d_qg_rs %>%
  distinct() %>%
  group_by(seed, modelindex) %>%
  mutate(isAdapted = any(gen >= 59800 & between(phenomean, 1.9, 2.1))) %>%
  ungroup() -> d_qg_rs

d_qg_rs$optPerc <- d_qg_rs$phenomean - 1
d_qg_rs$optPerc <- cut(d_qg_rs$optPerc, c(-Inf, 0.25, 0.5, 0.75, Inf))

d_qg_rs_optPerc <- d_qg_rs %>% select(gen, seed, modelindex, optPerc, isAdapted) %>% filter(gen >= 49500)

d_qg_rs <- AddCombosToDF(d_qg_rs)

# Proportion of each model that adapted
d_prop_adapted_rs <- d_qg_rs %>% group_by(model, nloci, tau, r) %>%
  filter(gen == 59950) %>%
  summarise(n = n(),
            nAdapted = sum(isAdapted),
            pAdapted = mean(isAdapted)
  )

# Average over nloci
# How many adapted in low recombination scenarios?
d_prop_adapted_rs <- d_qg_rs %>%
  group_by(model, tau, log10(r)) %>%
  filter(gen == 59950) %>%
  summarise(n = n(),
            nAdapted = sum(isAdapted),
            pAdapted = mean(isAdapted)
  )
d_prop_adapted_rs

d_adapted_rs_sum <- d_qg_rs %>%
  filter(isAdapted, gen >= 49500) %>%
  mutate(gen = gen - 50000) %>%
  group_by(gen, model, nloci, tau, r) %>%
  summarise(meanPhenomean = mean(phenomean),
            SEPhenomean = se(phenomean),
            sdPhenomean = sd(phenomean),
            meanPhenovar = mean(phenovar),
            sdPhenovar = sd(phenovar))

d_qg_rs %>%
  distinct() %>%
  group_by(seed, modelindex) %>%
  mutate(timeToAdapt = first(gen[gen > 50000 & between(phenomean, 1.9, 2.1)]) - 50000) %>%
  ungroup() %>%
  filter(gen > 50000) %>%
  select(modelindex, seed, model, r, timeToAdapt) %>%
  group_by(modelindex, seed, model, r) %>%
  slice_head(n = 1) %>%
  mutate(status = !is.na(timeToAdapt),
         status = factor(status, levels = c("FALSE", "TRUE"),
                         labels = c("Maladapted", "Adapted"))) %>%
  ungroup() -> d_qg_rs_surv

d_qg_rs_surv$timeToAdapt[is.na(d_qg_rs_surv$timeToAdapt)] <- 10000

d_qg_rs_surv <- d_qg_rs_surv %>%
  mutate(model_r = interaction(model, r, sep = "_"))

# Proportion adapted as stacked area plot
d_surv_rs <- cuminc(Surv(timeToAdapt, status) ~ model_r, 
                 data = d_qg_rs_surv)$tidy %>%
  rename(Adapted = cum.event,
         model_r = strata) %>%
  mutate(Maladapted = 1 - (Adapted/48),
         Adapted = Adapted/48) %>%
  pivot_longer(cols = c(Adapted, Maladapted),
               names_to = "category",
               values_to = "p") %>%
  select(time, model_r, category, p)

d_surv_rs <- d_surv_rs %>%
  separate_wider_delim(model_r, names = c("model", "r"), delim = "_") %>%
  mutate(r = as.numeric(r),
         model = factor(model, levels = c("Add", "K", "ODE"),
                        labels = c("Additive", "K+", "K-")))

ggplot(d_surv_rs,
       aes(x = time, y = p, fill = category)) +
  facet_nested("Recombination rate (log10)" + log10(r) ~ "Model" + model) +
  geom_area() +
  scale_fill_manual(values = rev(paletteer_d("MetBrewer::Egypt", n = 2))) +
  labs(x = "Generations post-optimum shift", y = "Proportion of simulations", fill = "Outcome") +
  scale_x_continuous(labels = scales::comma) +
  theme_bw() +
  theme(legend.position = "bottom",
        text = element_text(size = 14),
        panel.spacing = unit(1, "lines")) -> plt_rs_walk


# Plot the simulations where different molecular components contributed to
# adaptation
z = qnorm(1 - 0.05/2)
d_rs_key <- d_qg_rs %>%
  group_by(seed, model, r) %>%
  summarise(covZ_aZ = cor(deltaPheno, aZ),
            covZ_bZ = cor(deltaPheno, bZ),
            covZ_KZ = cor(deltaPheno, KZ),
            covZ_KXZ = cor(deltaPheno, KXZ)) %>%
  ungroup() %>%
  group_by(seed, model, r) %>%
    mutate(
      keyTrait = match(max(abs(covZ_aZ), abs(covZ_bZ),
                           abs(covZ_KZ), abs(covZ_KXZ), na.rm = T),
                       c(abs(covZ_aZ), abs(covZ_bZ),
                         abs(covZ_KZ), abs(covZ_KXZ)))) %>%
  ungroup() %>%
  group_by(model, r) %>%
  summarise(nKey_aZ = sum(keyTrait == 1),
            nKey_bZ = sum(keyTrait == 2),
            nKey_KZ = sum(keyTrait == 3),
            nKey_KXZ = sum(keyTrait == 4)) %>%
  pivot_longer(cols = starts_with("nKey"),
               names_prefix = "nKey_",
               names_to = "key",
               values_to = "n") %>%
  ungroup() %>%
  mutate(p = n / 48,
         CI_min = (p + -z*sqrt(p*(1-p)/48)),
         CI_max = (p + z*sqrt(p*(1-p)/48)),
  )

ggplot(d_rs_key,
       aes(x = key, y = p, fill = model)) +
  facet_nested("Recombination rate (log10)" + factor(log10(r)) ~ .) +
  geom_col(position = position_dodge(0.9), colour = "black") +
  geom_errorbar(aes(ymin = CI_min, ymax = CI_max), colour = "black",
                width = 0.3, position = position_dodge(0.9)) +
  scale_fill_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1)[2:3],
                      labels = c("K+", "K-")) +
  scale_x_discrete(labels = parse(text = burnin_labels[1:4])) +
  labs(x = "Key molecular component", y = "Proportion of replicates",
       fill = "Model") +
  theme_bw() +
  theme(legend.position = "bottom", text = element_text(size = 14)) -> plt_rs_keytraits

plt_rs <- plot_grid(plt_rs_walk,
            plt_rs_keytraits,
            nrow = 1,
            rel_widths = c(1, 0.5),
            labels = "AUTO")
plt_rs
ggsave("plt_rs.png", width = 10, height = 5.2, device = png, dpi = 600, 
       bg = "white")

# Compare key molecular components
t_rs_key <- (d_qg_rs %>%
                    group_by(seed, model, r) %>%
                    summarise(covZ_aZ = cor(deltaPheno, aZ),
                              covZ_bZ = cor(deltaPheno, bZ),
                              covZ_KZ = cor(deltaPheno, KZ),
                              covZ_KXZ = cor(deltaPheno, KXZ)) %>%
                    ungroup() %>%
                    group_by(seed, model, r) %>%
                    mutate(
                      keyTrait = match(max(abs(covZ_aZ), abs(covZ_bZ),
                                           abs(covZ_KZ), abs(covZ_KXZ), na.rm = T),
                                       c(abs(covZ_aZ), abs(covZ_bZ),
                                         abs(covZ_KZ), abs(covZ_KXZ)))) %>%
                    ungroup() %>%
                    select(model, r, keyTrait))

t_rs_key %>%
  group_by(model) %>%
  summarise(nKey_aZ = sum(keyTrait == 1),
            nKey_bZ = sum(keyTrait == 2),
            nKey_KZ = sum(keyTrait == 3),
            nKey_KXZ = sum(keyTrait == 4)) %>%
  pivot_longer(cols = starts_with("nKey"),
               names_prefix = "nKey_",
               names_to = "key",
               values_to = "n") %>%
  mutate(p = n / (48*3)) # 3 recombination treatments


summary(lm(keyTrait ~ model + factor(log10(r)),
    data = t_rs_key))

fisher.test(table(t_rs_key %>% filter(model == "K") %>% select(-model)))

# Plot heterozygosity over time - elevated in K+ if balancing selection is maintaining
# polymorphism
ggplot(d_adapted_sum %>% filter(tau == 0.0125, r %in% r_subsample, nloci == 1024),
       aes(x = gen, y = meanH, colour = model)) +
  facet_nested("Recombination rate (log10)" + log10(r)~.) +
  geom_line() +
  geom_ribbon(aes(ymin = meanH - SEH,
                  ymax = meanH + SEH, fill = model), colour = NA,
              alpha = 0.2) +
  scale_x_continuous(labels = scales::comma) +
  scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-")) +
  scale_fill_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                    labels = c("Additive", "K+", "K-"), guide = "none") +
  labs(x = "Generations post-optimum shift", y = "Mean genome-wide heterozygosity",
       colour = "Model") +
  theme_bw() +
  theme(legend.position = "bottom", text = element_text(size = 12),
        panel.spacing = unit(0.75, "lines"))
ggsave("plt_meanH_smlfx.png", width = 5, height = 8, device = png, dpi = 350)

