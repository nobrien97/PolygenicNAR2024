# G matrix and additive variance figures/analysis

# Load VA for Z
d_h2 <- read.csv(paste0(DATA_PATH, "d_VA_Z.csv"))
d_h2 <- d_h2[,-1]

# summarise
d_h2_sum <- d_h2 %>%
  filter(r %in% r_subsample) %>%
  group_by(optPerc, model, tau, r, method, isAdapted) %>%
  summarise(meanH2Z = mean(h2_Z, na.rm = T),
                   CIH2Z = CI(h2_Z, na.rm = T),
                   meanVAZ = mean(VA_Z, na.rm = T),
                   CIVAZ = CI(VA_Z, na.rm = T))
d_h2_sum$model <- as.factor(d_h2_sum$model)

# Additive variance
# Small effects as separate figure - Fig 2
ggplot(d_h2 %>% filter(isAdapted) %>%
         mutate(r_title = "Recombination rate (log10)",
                nloci_title = "Number of loci",
                tau_title = "Mutational effect size variance") %>%
         filter(method == "mkr", r %in% r_subsample, tau == 0.0125),
       aes(x = optPerc, y = VA_Z, colour = model)) +
  facet_nested(r_title + log10(r) ~ .) +
  geom_quasirandom(dodge.width = 0.9) +
  geom_point(data = d_h2_sum %>% filter(isAdapted) %>%
               mutate(r_title = "Recombination rate (log10)",
                      nloci_title = "Number of loci",
                      tau_title = "Mutational effect size variance") %>%
               filter(method == "mkr", r %in% r_subsample, tau == 0.0125),
             aes(x = optPerc, y = meanVAZ, group = model), colour = "black",
             shape = 21, fill = "white", size = 2, position = position_dodge(0.9),
             stroke = 1) +
  coord_cartesian(ylim = c(0, 0.2)) +
  labs(x = "Progress to the optimum",
       y = TeX("Additive variance $(V_A)$"),
       colour = "Model") +
  scale_x_discrete(labels = c("25%", "50%", "75%", "100%")) +
  scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-")) +
  theme_bw() +
  guides(colour = guide_legend(override.aes=list(shape = 15, size = 5))) +
  theme(text = element_text(size = 14),
        legend.position = "bottom")
ggsave("plt_va_sml.png", device = png, bg = "white",
       width = 560*4, height = (980*4)/3, dpi = 350, units = "px")

ggplot(d_h2_sum %>% filter(isAdapted) %>%
         mutate(r_title = "Recombination rate (log10)",
                nloci_title = "Number of loci",
                tau_title = "Mutational effect size variance") %>%
         filter(method == "mkr", r %in% r_subsample, tau == 0.0125),
  aes(x = optPerc, y = meanVAZ, fill = model)) + 
  facet_nested(r_title + log10(r) ~ .) +
  geom_col(colour = "black", 
           position = position_dodge(0.9)) +
  geom_errorbar(aes(ymin = meanVAZ - CIVAZ, ymax = meanVAZ + CIVAZ),
                colour = "black", width = 0.3, position = position_dodge(0.9)) +
  coord_cartesian(ylim = c(0, 0.2)) +
  labs(x = "Progress to the optimum",
       y = TeX("Mean additive variance $(V_A)$"),
       fill = "Model") +
  scale_x_discrete(labels = c("25%", "50%", "75%", "100%")) +
  scale_fill_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-")) +
  theme_bw() +
  guides(colour = guide_legend(override.aes=list(shape = 15, size = 5))) +
  theme(text = element_text(size = 14),
        legend.position = "bottom")
ggsave("plt_va.png", device = png, bg = "white",
       width = 4.2, height = 6.8, dpi = 600)


# Larger effects
ggplot(d_h2 %>% filter(isAdapted) %>%
         mutate(r_title = "Recombination rate (log10)",
                nloci_title = "Number of loci",
                tau_title = "Mutational effect size variance") %>%
         filter(method == "mkr", r %in% r_subsample, tau == 0.0125),
       aes(x = optPerc, y = VA_Z, colour = model)) +
  facet_nested(r_title + log10(r) ~ tau_title + tau) +
  geom_quasirandom(dodge.width = 0.9) +
  geom_point(data = d_h2_sum %>% filter(isAdapted) %>%
               mutate(r_title = "Recombination rate (log10)",
                      nloci_title = "Number of loci",
                      tau_title = "Mutational effect size variance") %>%
               filter(method == "mkr", r %in% r_subsample, tau == 0.0125),
             aes(x = optPerc, y = meanVAZ, group = model), colour = "black",
             shape = 3, size = 2, position = position_dodge(0.9)) +
  coord_cartesian(ylim = c(0, 0.2)) +
  labs(x = "Progress to the optimum",
       y = TeX("Additive variance $(V_A)$"),
       colour = "Model") +
  scale_x_discrete(labels = c("25%", "50%", "75%", "100%")) +
  scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-")) +
  theme_bw() +
  guides(colour = guide_legend(override.aes=list(shape = 15, size = 5))) +
  theme(text = element_text(size = 14),
        legend.position = "bottom") -> plt_add_va_sml

ggplot(d_h2 %>% filter(isAdapted) %>%
         mutate(r_title = "Recombination rate (log10)",
                nloci_title = "Number of loci",
                tau_title = "Mutational effect size variance") %>%
         filter(method == "mkr", r %in% r_subsample, tau == 0.125),
       aes(x = optPerc, y = VA_Z, colour = model)) +
  facet_nested(r_title + log10(r) ~ tau_title + tau) +
  geom_quasirandom(dodge.width = 0.9) +
  geom_point(data = d_h2_sum %>% filter(isAdapted) %>%
               mutate(r_title = "Recombination rate (log10)",
                      nloci_title = "Number of loci",
                      tau_title = "Mutational effect size variance") %>%
               filter(method == "mkr", r %in% r_subsample, tau == 0.125),
             aes(x = optPerc, y = meanVAZ, group = model), colour = "black",
             shape = 3, size = 2, position = position_dodge(0.9)) +
  coord_cartesian(ylim = c(0, 0.7)) +
  labs(x = "Progress to the optimum",
       y = TeX("Additive variance $(V_A)$"),
       colour = "Model") +
  scale_x_discrete(labels = c("25%", "50%", "75%", "100%")) +
  scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-")) +
  theme_bw() +
  guides(colour = guide_legend(override.aes=list(shape = 15, size = 5))) +
  theme(text = element_text(size = 14),
        legend.position = "bottom") -> plt_add_va_med

ggplot(d_h2 %>% filter(isAdapted) %>%
         mutate(r_title = "Recombination rate (log10)",
                nloci_title = "Number of loci",
                tau_title = "Mutational effect size variance") %>%
         filter(method == "mkr", r %in% r_subsample, tau == 1.25),
       aes(x = optPerc, y = VA_Z, colour = model)) +
  facet_nested(r_title + log10(r) ~ tau_title + tau) +
  geom_quasirandom(dodge.width = 0.9) +
  geom_point(data = d_h2_sum %>% filter(isAdapted) %>%
               mutate(r_title = "Recombination rate (log10)",
                      nloci_title = "Number of loci",
                      tau_title = "Mutational effect size variance") %>%
               filter(method == "mkr", r %in% r_subsample, tau == 1.25),
             aes(x = optPerc, y = meanVAZ, group = model), colour = "black",
             shape = 3, size = 2, position = position_dodge(0.9)) +
  coord_cartesian(ylim = c(0, 2.5)) +
  scale_x_discrete(labels = c("25%", "50%", "75%", "100%")) +
  labs(x = "Progress to the optimum",
       y = TeX("Additive variance $(V_A)$"),
       colour = "Model") +
  scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-")) +
  theme_bw() +
  guides(colour = guide_legend(override.aes=list(shape = 15, size = 5))) +
  theme(text = element_text(size = 14),
        legend.position = "bottom") -> plt_add_va_lrg

leg <- get_legend(plt_add_va_lrg)

plt_add_va <- plot_grid(plt_add_va_sml + theme(legend.position = "none"),
                        plt_add_va_med + theme(legend.position = "none"),
                        plt_add_va_lrg + theme(legend.position = "none"),
                        ncol = 1, labels = "AUTO")

plt_add_va <- plot_grid(plt_add_va,
                        leg, nrow = 2, rel_heights = c(1, 0.05))
plt_add_va
ggsave("plt_va.png", device = png, bg = "white",
       width = 560*4, height = 980*4, units = "px")

# Infinitesimal expects zero change in additive variance due to selection
# So see how much it changes between timepoints
# Scale by the total variance as well -> a large effect model will produce a lot
# of variance, so the differences are more likely to be greater
d_h2 %>%
  group_by(model, seed, tau, r, nloci, isAdapted, method) %>%
  filter(n() > 1) %>%
  summarise(totalDeltaVA = sum(diff(VA_Z))/sum(VA_Z),
            totalDeltaVANoScale = sum(diff(VA_Z))) -> d_h2_deltaVA

d_h2_deltaVA %>%
  group_by(model, tau, r, method, isAdapted) %>%
  summarise(meanDeltaVA = mean(totalDeltaVA, na.rm = T),
            seDeltaVA = se(totalDeltaVA, na.rm = T),
            meanDeltaVANoScale = mean(totalDeltaVANoScale, na.rm = T),
            seDeltaVANoScale = se(totalDeltaVANoScale, na.rm = T)) -> d_h2_deltaVA_sum

# Within models
d_h2_deltaVA %>%
  group_by(model, isAdapted) %>%
  summarise(meanDeltaVANoScale = mean(totalDeltaVANoScale, na.rm = T),
            CIDeltaVANoScale = CI(totalDeltaVANoScale, na.rm = T))

ggplot(d_h2_deltaVA %>% filter(isAdapted) %>%
         mutate(r_title = "Recombination rate (log10)",
                nloci_title = "Number of loci",
                tau_title = "Mutational effect size variance") %>%
         filter(method == "mkr", r %in% r_subsample, tau == 0.0125),
       aes(x = model, y = totalDeltaVANoScale, colour = model)) +
  facet_nested(r_title + log10(r) ~ .) +
  geom_quasirandom(dodge.width = 0.9) +
  geom_point(data = d_h2_deltaVA_sum %>% filter(isAdapted) %>%
               mutate(r_title = "Recombination rate (log10)",
                      nloci_title = "Number of loci",
                      tau_title = "Mutational effect size variance") %>%
               filter(method == "mkr", r %in% r_subsample, tau == 0.0125),
             aes(x = model, y = meanDeltaVANoScale, group = model), colour = "black",
             shape = 3, size = 2, position = position_dodge(0.9),
             stroke = 1) +
  labs(x = "Model",
       y = TeX("Change in additive variance $(\\Delta V_A)$"),
       colour = "Model") +
  scale_x_discrete(labels = c("Additive", "K+", "K-")) +
  scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades",
                                           3, direction = -1),
                      guide = "none",
                      labels = c("Additive", "K+", "K-")) +
  theme_bw() +
  theme(text = element_text(size = 14),
        legend.position = "bottom")

ggsave("plt_deltaVA.png", device = png, width = 9, height = 4)

###########################################################
# Molecular G comparisons on data w/o Z included
# molecular components scaled
d_h2 <- read.csv(paste0(DATA_PATH, "d_VA_noZ.csv"))

d_h2_sum <- d_h2 %>%
  filter(r %in% r_subsample) %>%
  group_by(optPerc, model, tau, r, method, isAdapted) %>%
  summarise(meanH2a = mean(h2_a, na.rm = T),
                   seH2a = se(h2_a, na.rm = T),
                   meanVAa = mean(VA_a, na.rm = T),
                   seVAa = se(VA_a, na.rm = T))
d_h2_sum$model <- as.factor(d_h2_sum$model)

# G matrix analysis
d_h2$optPerc <- factor(d_h2$optPerc)

d_h2 %>% filter(isAdapted) %>%
  filter(model != "Add", tau == 0.0125, r %in% r_subsample) %>%
  group_by(modelindex, optPerc, method, isAdapted) %>%
  group_split(.) -> split_h2

# Separate into model indices
# each sublist is replicates of a model index
sourceCpp("./getCovarianceMatrices.cpp")
lapply(split_h2, function(x) {extractCovarianceMatrices(as.data.frame(x))}) -> cov_matrices
lapply(split_h2, function(x) {data.frame(optPerc = x$optPerc, seed = x$seed, modelindex = x$modelindex, isAdapted = x$isAdapted)}) -> cov_matrix_modelindex

# We want to know if certain architectures are more/less important for describing
# variation between simulations and which components are most important for describing
# those differences

h2_mat <- unlist(cov_matrices, recursive = F)

# get ids from the matrix
cov_matrix_modelindex <- GetMatrixIDs(split_h2)


# Distance between G matrices
# Analysis across all timepoints, timepoint doesn't affect the tree structure
sourceCpp("./distanceFunctions.cpp")

dist_matrix <- distanceMatrix(h2_mat)
colnames(dist_matrix) <- paste("Matrix", 1:nrow(dist_matrix))
rownames(dist_matrix) <- colnames(dist_matrix)

id <- rbindlist(cov_matrix_modelindex,
                fill = T)
id$label <- as.character(1:nrow(id))
id$modelindex <- as.factor(id$modelindex)
id <- AddCombosToDF(id)
id$nloci_group <- "[4, 64)"
id$nloci_group[id$nloci >= 64 & id$nloci < 1024] <- "[64, 256]"
id$nloci_group[id$nloci == 1024] <- "[1024]"
id$nloci_group <- factor(id$nloci_group, levels = c("[4, 64)", "[64, 256]", "[1024]"))

id$clus <- -1

# Evolvability metrics
# First convert to nearest positive definite matrix
h2_pd <- lapply(h2_mat, function(x) {
  if (!is.positive.definite(x)) {as.matrix(nearPD(x)$mat)}
})

# Calculate distance between matrices: how much have we had to change them?
h2_pd_dist <- data.frame(id = integer(length(h2_pd)),
                         dist = numeric(length(h2_pd)),
                         meanValue = numeric(length(h2_pd)))

for (i in seq_along(h2_pd)) {
  h2_pd_dist[i,]$id <- i
  h2_pd_dist[i,]$dist <- sqrt(sum((h2_pd[[i]][-3,-3] - h2_mat[[i]][-3,-3])^2))
  h2_pd_dist[i,]$meanValue <- mean(h2_mat[[i]][-3,-3])
}

# Plot the Frobenius norm scaled by the mean of the elements of the original matrix
ggplot(h2_pd_dist, aes(x = factor(0), y = dist / meanValue)) +
  geom_boxplot(width = 0.1) +
  labs(y = "Frobenius norm / mean value", x = "") +
  theme_bw() +
  theme(text = element_text(size = 12),
        axis.text.x = element_blank(),
        axis.ticks.x = element_blank())

quantile(h2_pd_dist$dist / h2_pd_dist$meanValue)


d_ecr <- CalcECRA(h2_pd,
                  id, noZ = T)
d_ecr <- AddCombosToDF(d_ecr)

# Remove Z -> not included in this model
d_ecr <- d_ecr %>% select(-cev_Z)

# Outliers
lofscores <- lofactor(d_ecr$cev, 20)
threshold <- 1.5
outliers <- lofscores > threshold

plot(density(lofscores[lofscores < 4]))

plot(lofscores, pch = 1, col = ifelse(outliers, "red", "blue"),
     main = "LOF Outlier Detection (k = 15)", xlab = "Data Point",
     ylab = "LOF Score")
legend("topright", legend = c("Outlier", "Inlier"), col = c("red", "blue"),
       pch = 1)
boxplot(d_ecr[!outliers,]$cev)

# filter out outliers
d_ecr <- d_ecr[!outliers,]

# Need to calculate cev means separately for the K- and K+ models
# K- shouldn't mean over cev_KZ and KXZ

d_ecr_sum <- d_ecr %>%
  filter(optPerc == "(0.75, Inf]") %>%
  group_by(optPerc, model, r) %>%
  summarise_if(is.numeric, list(mean = mean, CI = CI))

# Evolvability: Fig. 6
ggplot(d_ecr_sum %>%
         mutate(r_title = "Recombination rate (log10)",
                nloci_title = "Number of loci"),
       aes(x = model, y = cev_mean, fill = model)) +
  facet_nested(r_title + log10(r)~.) +
  geom_col(colour = "black") +
  geom_errorbar(aes(ymin = cev_mean - cev_CI, ymax = cev_mean + cev_CI),
                width = 0.3, colour = "black") +
  scale_fill_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1)[2:3],
                      labels = c("K+", "K-"), breaks = c("K", "ODE")) +
  labs(x = "Model", y = "Mean conditional evolvability") +
  scale_x_discrete(labels = c("K+", "K-")) +
  theme_bw() +
  theme(legend.position = "none",
        text = element_text(size = 14)) -> plt_cev

ggplot(d_ecr_sum %>%
         mutate(r_title = "Recombination rate (log10)",
                nloci_title = "Number of loci"),
       aes(x = model, y = res_mean, fill = model)) +
  facet_nested(r_title + log10(r)~.) +
  geom_col(colour = "black") +
  geom_errorbar(aes(ymin = res_mean - res_CI, ymax = res_mean + res_CI),
                width = 0.3, colour = "black") +
  scale_fill_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1)[2:3],
                      labels = c("K+", "K-"), breaks = c("K", "ODE")) +
  labs(x = "Model", y = "Mean respondability") +
  scale_x_discrete(labels = c("K+", "K-")) +
  theme_bw() +
  theme(legend.position = "none",
        text = element_text(size = 14)) -> plt_res

ggplot(d_ecr_sum %>%
         mutate(r_title = "Recombination rate (log10)",
                nloci_title = "Number of loci"),
       aes(x = model, y = aut_mean, fill = model)) +
  facet_nested(r_title + log10(r)~.) +
  geom_col(colour = "black") +
  geom_errorbar(aes(ymin = aut_mean - aut_CI, ymax = aut_mean + aut_CI),
                width = 0.3, colour = "black") +
  scale_fill_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1)[2:3],
                      labels = c("K+", "K-"), breaks = c("K", "ODE")) +
  scale_x_discrete(labels = c("K+", "K-")) +
  labs(x = "Model", y = "Mean autonomy") +
  theme_bw() +
  theme(legend.position = "none",
        text = element_text(size = 14)) -> plt_aut

ggplot(d_ecr_sum %>%
         mutate(r_title = "Recombination rate (log10)",
                nloci_title = "Number of loci"),
       aes(x = model, y = ev_mean, fill = model)) +
  facet_nested(r_title + log10(r)~.) +
  geom_col(colour = "black") +
  geom_errorbar(aes(ymin = ev_mean - ev_CI, ymax = ev_mean + ev_CI),
                width = 0.3, colour = "black") +
  scale_fill_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1)[2:3],
                      labels = c("K+", "K-"), breaks = c("K", "ODE")) +
  scale_x_discrete(labels = c("K+", "K-")) +
  labs(x = "Model", y = "Mean evolvability") +
  theme_bw() +
  theme(legend.position = "none",
        text = element_text(size = 14)) -> plt_ev

leg <- get_legend(plt_ev)

plt_evol <- plot_grid(plt_ev + theme(legend.position = "none"),
                      plt_cev + theme(legend.position = "none"),
                      plt_res + theme(legend.position = "none"),
                      plt_aut + theme(legend.position = "none"),
                      ncol = 2, labels = "AUTO", label_size = 14)

plt_evol <- plot_grid(plt_evol,
                      leg, nrow = 2, rel_heights = c(1, 0.05))
plt_evol
ggsave("plt_evol_noZ.png", device = png, bg = "white", dpi = 600,
       width = 7.5, height = 7.5)

# Compare K+ and K- among recombination rates
# (nloci doesn't affect, neither does optPerc)
# Variance differs between groups, use gls to account for unequal variance
library(nlme)
summary(gls.cev <- gls(cev ~ model * as.factor(r), d_ecr,
                       weights = varIdent(form = ~ 1 | model * as.factor(r))))
plot(gls.cev)
#report(gls.cev)

anova(gls.cev)

# Marginal means
library(emmeans)
library(xtable)
em.cev <- emmeans(gls.cev, ~ model * r)
pairs(em.cev, simple = "model")
pairs(em.cev, simple = "r")
plot(em.cev, comparisons = T)

xtable(em.cev)


# Format to a nice table
library(stargazer)
stargazer(gls.cev)

# Repeat for autonomy, respondability, evolvability
summary(gls.aut <- gls(aut ~ model * as.factor(r), d_ecr,
                       weights = varIdent(form = ~ 1 | model * as.factor(r))))

anova(gls.aut)
plot(gls.aut)
em.aut <- emmeans(gls.aut, ~ model * r)
pairs(em.aut, simple = "model")
pairs(em.aut, simple = "r")
plot(em.aut) # one of the comparisons has negative length because error is so small (ODE 0.1)

xtable(em.aut)

stargazer(gls.aut)

summary(gls.res <- gls(res ~ model * as.factor(r), d_ecr,
                       weights = varIdent(form = ~ 1 | model * as.factor(r))))
plot(gls.res)
anova(gls.res)

em.res <- emmeans(gls.res, ~ model * r)
pairs(em.res, simple = "model")
pairs(em.res, simple = "r")
plot(em.res, comparisons = T)
stargazer(gls.res)

xtable(em.res)


summary(gls.ev <- gls(ev ~ model * as.factor(r), d_ecr,
                      weights = varIdent(form = ~ 1 | model * as.factor(r))))
plot(gls.ev)
anova(gls.ev)
em.ev <- emmeans(gls.ev, ~ model * r, type = "response")
pairs(em.ev, simple = "model")
pairs(em.ev, simple = "r")
plot(em.ev, comparisons = T)

stargazer(gls.ev)
xtable(em.ev)

##############################
# Comparing the shape of G matrices with PCA similarity

# Bootstrap PCA similarity factor test:
# sample two matrices at random within group, get PCA similarity
# compare mean similarity between groups
# data input: dataframe with ids and a column with the matrix

krz_in <- id %>%
  mutate(g = h2_pd,
                group = interaction(model, r))

# Remove null matrices (no nearest matrix found)
krz_in <- krz_in[!sapply(krz_in$g,is.null)];


# Bootstrap in ten parts for RAM reasons
# This is slow: uncomment to run, otherwise read in precalculated data
# Generate seeds
# # newseed <- sample(1:.Machine$integer.max, 10)
# # 1360932387 1900268993  991875895 1523108407  197897667  199526283 2070940443
# # 128221287 1383031956  970870370
# newseed <- c(1360932387, 1900268993,  991875895, 1523108407, 197897667, 199526283,
#              2070940443, 128221287, 1383031956, 970870370)
#
# bootPCASim <- vector(mode = "list", length = 10)
#
# for (i in seq_along(newseed)) {
#   # Set seed
#   set.seed(newseed[i])
#
#   # Run replicate
#   res <- mcreplicate::mc_replicate(1000, bootKrzCorFn(krz_in, "group", T))
#   bootPCASim[[i]] <- unnest(as.data.frame(t(res)), cols = everything())
# }
#
# # Output list into combined df
# bootPCASim2 <- bind_rows(bootPCASim)
#
# bootPCASim <- bootPCASim2 %>%
#   separate(group1, c("model1", "r1"), "\\.",
#            extra = "merge") %>%
#   separate(group2, c("model2", "r2"), "\\.",
#            extra = "merge") %>%
#   mutate(r1 = log10(as.numeric(r1)),
#          r2 = log10(as.numeric(r2)),
#          model1 = factor(model1, levels = c("ODE", "K")),
#          model2 = factor(model2, levels = c("ODE", "K"))) %>%
#   rename(PCASim = krzCor)

#saveRDS(bootPCASim, "d_bootPCASim.RDS")
bootPCASim <- readRDS(paste0(DATA_PATH, "d_bootPCASim.RDS"))

# Plot
# Split into three by model
bootPCASim <- bootPCASim %>%
  mutate(modelCombo = ifelse(model1 != model2, "Mix",
                             as.character(model1)),
         rCombo = ifelse(r1 != r2,
                         paste(as.character(r1),
                               as.character(r2), sep = "_"),
                         as.character(r1))) %>%
  filter(modelCombo != "Mix")

# recomb by modelCombo
bootPCASim_sum <- bootPCASim %>%
  group_by(r1, r2, modelCombo) %>%
  summarise(meanPCASim = mean(PCASim),
            varPCASim = var(PCASim),
            count = n())

# PCA similarity: Fig. 7
ggplot(bootPCASim_sum, aes(
  x = as.factor(r1), y = as.factor(r2)
)) +
  facet_nested(. ~ "Model comparison" + modelCombo,
               labeller = labeller(modelCombo = as_labeller(c("K" = "K+ vs K+",
                                                              "ODE" = "K- vs K-")))) +
  theme_bw() +
  geom_point(aes(fill = meanPCASim, size = varPCASim), colour = "black",
             shape = 21, stroke = 1) +
  scale_fill_viridis_c(breaks = seq(0.5, 1, by = 0.25),
                       limits = c(0.5, 1)) +
  scale_size_continuous(range = c(1, 20),
                        limits = c(0.0001, 0.04), 
                        breaks = c(0.001, 0.01, 0.03)) +
  labs(x = "Recombination rate 1 (log10)", y = "Recombination rate 2 (log10)",
       fill = "Mean PCA Similarity", size = "Var(PCA Similarity)") +
  guides(
    fill = guide_colorbar(barwidth = 10, position = "bottom",
                          title.vjust = 0.9),
    size = guide_legend(position = "right",
                        title.hjust = 0)
  ) +
  theme(text = element_text(size = 14))

ggsave("PCASim_r_modelCombo_noZ.png", device = png, dpi = 600,
       width = 7.4, height = 4)

# beta regression
# Distributions
ggplot(bootPCASim,
       aes(x = rCombo, y = PCASim)) +
  geom_quasirandom(dodge.width = 0.9)

plot(density(bootPCASim$PCASim))

# Definitely different between models, none are normally distributed

# Floating point error: clamp to 1
bootPCASim <- bootPCASim %>%
  mutate(PCASim = raster::clamp(PCASim, 0, 1))

# Run regression: this is slow! Uncomment to run, otherwise load in saved object
# br.pcasim <- betareg(PCASim ~ modelCombo * as.factor(rCombo) | modelCombo * as.factor(rCombo),
#                      bootPCASim)

# Save output
# saveRDS(br.pcasim, "betareg_pcaSim_big.RDS")
br.pcasim <- readRDS(paste0(DATA_PATH, "betareg_pcaSim_big.RDS"))
summary(br.pcasim)
plot(br.pcasim)

car::Anova(br.pcasim, type = 3, test.statistic = "F")

# Response is on log-odds scale
em.pcasim <- emmeans(br.pcasim, ~modelCombo * as.factor(rCombo))
em.pcasim <- regrid(em.pcasim)
pairs(em.pcasim, simple = "modelCombo")
pairs(em.pcasim, simple = "rCombo")
plot(em.pcasim, comparisons = T)
pwpp(em.pcasim, by = "modelCombo", type = "response")
emmip(br.pcasim,  ~ modelCombo | rCombo)
joint_tests(em.pcasim)
xtable(em.pcasim)

# fractional logit: easier to get confidence intervals in response scale,
# similar results to betareg
fl.pcasim <- glm(PCASim ~ modelCombo * as.factor(rCombo),
                 data = bootPCASim,
                 family = quasibinomial())
summary(fl.pcasim)
plot(fl.pcasim)
em.fl.pcasim <- emmeans(fl.pcasim, ~modelCombo * as.factor(rCombo))
em.fl.pcasim <- regrid(em.fl.pcasim)
pairs(em.fl.pcasim, simple = "modelCombo")
pairs(em.fl.pcasim, simple = "rCombo")
pwpp(em.fl.pcasim, by = "modelCombo")
emmip(em.fl.pcasim,  ~ modelCombo | rCombo)
xtable(em.fl.pcasim)


# Does additive variance prior to the optimum shift predict rate of adaptation?
d_qg_roa <- d_qg %>%
  group_by(seed, modelindex) %>%
  filter(gen > 49500) %>%
  mutate(roa = abs(phenomean - lag(phenomean)))

# mean
d_qg_roa_sum <- d_qg_roa %>%
  group_by(seed, modelindex) %>%
  summarise(meanROA = mean(roa),
            CIROA = CI(roa))

# Add to VA
d_h2_roa <- inner_join(d_h2 %>% mutate(seed = factor(seed),
                                       modelindex = factor(modelindex)),
                       d_qg_roa %>%
                         select(gen, seed, modelindex, optPerc, isAdapted, roa),
                       by = c("gen", "seed", "modelindex", "optPerc", "isAdapted"))

# Summarise
d_h2_roa_sum <- d_h2_roa %>% filter(r %in% r_subsample) %>%
  group_by(optPerc, isAdapted, model, nloci, tau, r) %>%
  filter(!all(is.na(roa))) %>%
  summarise(meanROA = mean(roa, na.rm = T),
            maxROA = max(roa, na.rm = T),
            CIROA = CI(roa, na.rm = T),
            meanVA = mean(VA_Z, na.rm = T),
            maxVA = max(VA_Z, na.rm = T),
            CIVA = CI(VA_Z, na.rm = T))

# Mean ROA
ggplot(d_h2_roa_sum %>%
         mutate(r_title = "Recombination rate (log10)") %>%
         filter(r %in% r_subsample, tau == 0.0125),
       aes(x = meanVA, y = meanROA, colour = model)) +
  facet_nested(r_title + log10(r) ~ .) +
  geom_quasirandom() +
  labs(y = "Mean rate of phenotypic response",
       x = TeX("Mean additive variance $(V_A)$"),
       colour = "Model") +
  scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-")) +
  theme_bw() +
  guides(colour = guide_legend(override.aes=list(shape = 15, size = 5))) +
  theme(text = element_text(size = 14),
        legend.position = "bottom")
ggsave("plt_meanROA_meanVA.png", device = png, bg = "white",
       width = 520*4, height = (720*4), dpi = 350, units = "px")

ggplot(d_h2_roa %>%
         mutate(r_title = "Recombination rate (log10)") %>%
         filter(r %in% r_subsample, tau == 0.0125),
       aes(x = VA_Z, y = roa, colour = model)) +
  facet_nested(r_title + log10(r) ~ .) +
  geom_quasirandom(shape = 1, alpha = 0.5) +
  labs(y = "Rate of phenotypic response",
       x = TeX("Additive variance $(V_A)$"),
       colour = "Model") +
  scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-")) +
  theme_bw() +
  guides(colour = guide_legend(override.aes=list(shape = 15, size = 5))) +
  theme(text = element_text(size = 14),
        legend.position = "bottom")
ggsave("plt_roa_VA", device = png, bg = "white",
       width = 520*4, height = (720*4), dpi = 350, units = "px")


# Maximum rate per seed
d_h2_roa_max <- d_h2_roa %>% filter(r %in% r_subsample) %>%
  group_by(optPerc, isAdapted, seed, model, nloci, tau, r) %>%
  filter(!all(is.na(roa))) %>%
  summarise(maxROA = max(roa, na.rm = T),
            maxVA = max(VA_Z, na.rm = T),
            meanVA = mean(VA_Z, na.rm = T))

# Max ROA
ggplot(d_h2_roa_max %>%
         mutate(r_title = "Recombination rate (log10)") %>%
         filter(r %in% r_subsample, tau == 0.0125),
       aes(x = meanVA, y = maxROA, colour = model)) +
  facet_nested(r_title + log10(r) ~ .) +
  geom_quasirandom(shape = 1, alpha = 0.5) +
  labs(y = "Maximum rate of phenotypic response",
       x = TeX("Mean additive variance $(V_A)$"),
       colour = "Model") +
  scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-")) +
  theme_bw() +
  guides(colour = guide_legend(override.aes=list(shape = 15, size = 5))) +
  theme(text = element_text(size = 14),
        legend.position = "bottom")
ggsave("plt_maxROA_meanVA.png", device = png, bg = "white",
       width = 520*4, height = (720*4), dpi = 350, units = "px")

ggplot(d_h2_roa_max %>%
         mutate(r_title = "Recombination rate (log10)") %>%
         filter(r %in% r_subsample, tau == 0.0125),
       aes(x = maxVA, y = maxROA, colour = model)) +
  facet_nested(r_title + log10(r) ~ .) +
  geom_quasirandom(shape = 1, alpha = 0.5) +
  labs(y = "Maximum rate of phenotypic response",
       x = TeX("Maximum additive variance $(V_A)$"),
       colour = "Model") +
  scale_colour_manual(values = paletteer_d("nationalparkcolors::Everglades", 3, direction = -1),
                      labels = c("Additive", "K+", "K-")) +
  theme_bw() +
  guides(colour = guide_legend(override.aes=list(shape = 15, size = 5))) +
  theme(text = element_text(size = 14),
        legend.position = "bottom")
ggsave("plt_maxROA_maxVA.png", device = png, bg = "white",
       width = 520*4, height = (720*4), dpi = 350, units = "px")

# Median matrix for each group
d_h2_pd <- Reduce(rbind.data.frame, lapply(h2_pd, as.vector))

d_h2_pd$optPerc <- id$optPerc
d_h2_pd$seed <- id$seed
d_h2_pd$modelindex <- id$modelindex

d_h2_pd <- AddCombosToDF(d_h2_pd)

d_h2_pd %>%
  filter(tau == 0.0125, optPerc == "(0.75, Inf]") %>%
  group_by(optPerc, model, r) %>%
  summarise(Gmedian = Gmedian(pick(1:25))) -> Gmedians

matrix(Gmedians$Gmedian[2,], nrow = 5,
       dimnames = list(colnames(h2_pd[[1]]),
                       rownames(h2_pd[[1]])))[-3,-3]
matrix(Gmedians$Gmedian[5,], nrow = 5,
       dimnames = list(colnames(h2_pd[[1]]),
                       rownames(h2_pd[[1]])))[-3,-3]

