# library(MCMCglmm)
library(ggtree)
library(ape)
library(phytools)
library(nlme)
library(tidyr)
library(tibble)
library(dplyr)
library(ggplot2)
library(readr)
library(stringr)
library(treeio)
library(ggrepel)
library(purrr)
# library(geiger)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

recode_trait <- function(Trait){
  return(case_when(Trait == "delta_circ_buf" ~ "Circularity response to [buffer] at low pH",
                   Trait == "delta_area_buf" ~ "Area response to [buffer] at low pH",
                   Trait == "delta_circ_pH" ~ "Circularity response to low pH",
                   Trait == "delta_area_pH" ~ "Area response to low pH",
                   Trait == "growth_nominal_10NaCl" ~ "Spot growth response to NaCl",
                   Trait == "norm_growth_in_10NaCl" ~ "Norm. growth response NaCl",
                   Trait == "growth_nominal_0.01H2O2" ~ "Spot growth response to H2O2",
                   Trait == "norm_growth_in_0.01H2O2" ~ "Norm. growth response to H2O2",
                   Trait == "mean_circ_std" ~ "Colony circularity SD medium",
                   Trait == "mean_area_std" ~ "Colony area SD medium",
                   Trait == "log_biofilm_abs" ~ "Biofilm density",
                   Trait == "norm_growth_15PEG3350" ~ "Norm. growth response PEG3350",
                   Trait == "norm_growth_at_32C" ~ "Norm. growth response 32C/28C",
                   Trait == "CFU_per_OD600" ~ "CFU per OD600",
                   Trait == "des_viability_log10_ratio" ~ "Desiccation resistance",
                   Trait == "pH_d5" ~ "pH of spent medium",
                   Trait == "delta_pH_buffer_added" ~ "pH lability of spent medium",
                   Trait == "growth_nominal_100ugHygB" ~ "Spot growth on 100 mg/L HygB",
                   Trait == "norm_growth_Csource_citrate" ~ "Norm. growth response C source citrate",
                   Trait == "norm_growth_Csource_fructose" ~ "Norm. growth response C source fructose",
                   Trait == "norm_growth_Csource_malate" ~ "Norm. growth response C source malate",
                   Trait == "norm_growth_Csource_galactose" ~ "Norm. growth response C source galactose",
                   Trait == "norm_growth_Csource_sucrose" ~ "Norm. growth response C source sucrose",
                   Trait == "norm_growth_Csource_xylose" ~ "Norm. growth response C source xylose",
                   Trait == "norm_growth_Nsource_proline" ~ "Norm. growth response N source proline",
                   Trait == "norm_growth_Nsource_serine" ~ "Norm. growth response N source serine",
                   Trait == "norm_growth_Nsource_GABA" ~ "Norm. growth response N source GABA",
                   Trait == "norm_growth_Nsource_nitrate" ~ "Norm. growth response N source nitrate",
                   Trait == "norm_growth_Nsource_glutamate" ~ "Norm. growth response N source glutamate",
                   Trait == "delta_Ap" ~ "Lettuce leaf disc degradation",
                   Trait == "delta_Bc" ~ "Biocontrol on B. cinerea on lettuce leaf disc"))
}

IID_to_strain <- read_delim("../data/IID_to_strain_all_as_strain.txt")
pheno <- read_delim("../data/phenotype.txt")
plant_col_mfs <- read_csv("../../Plant_effects/Isolate_library_inoc/2025_02_26_lettuce_colonization_model_fits_comb.csv")%>%
  mutate(Strain = factor(strain),
         timepoint = factor(timepoint)) %>%
  left_join(IID_to_strain, by = "Strain")
plant_col_mfs_nb <- read_csv("../../Plant_effects/Isolate_library_inoc/2025_02_26_lettuce_colonization_model_fits_negbin_comb.csv")%>%
  mutate(Strain = factor(strain),
         timepoint = factor(timepoint)) %>%
  left_join(IID_to_strain, by = "Strain")
plant_col_raw <- read_csv("../../Plant_effects/Isolate_library_inoc/2025_02_26_lettuce_colonization_raw_counts_comb.csv")%>%
  mutate(Strain = sid,
         timepoint = factor(timepoint),
         rep = factor(rep),
         sid = factor(sid)) %>%
  left_join(IID_to_strain, by = "Strain")
plant_col_raw %>%
  filter(timepoint == 0) %>%
  group_by(sid) %>%
  summarize(mean_per_query = mean(per_query),
            sd_per_query = sd(per_query))# %>%
  # view()
tree <- treeio::read.beast("../data/phylo/20241223_Ap_vars_iqtree_sample_reads_align.names_fixed.nexus")
tree
tips_to_drop <- tree@phylo$tip.label[!tree@phylo$tip.label %in% plant_col_mfs$Strain]
trim_tree <- ape::drop.tip(tree@phylo, tips_to_drop)
plot(trim_tree)
trim_tree

pheno %>%
  filter(IID %in% plant_col_mfs$Accession) %>%
  # column_to_rownames(var = "IID") %>%
  mutate(across(norm_growth_at_32C:last_col(), ~ ifelse(.x == -9, NA, .x))) -> pheno_masked
view(pheno)
rownames(pheno_masked)

plant_col_raw %>%
  mutate(IID = Accession) %>%
  left_join(pheno_masked, by = "IID") -> test_data_raw #%>%
# column_to_rownames(var = "IID") %>%
# view()
plant_col_mfs %>%
  mutate(IID = Accession) %>%
  left_join(pheno_masked, by = "IID") -> test_data_mfs
test_data_mfs %>%
  filter(timepoint == "8dpi-1dpi") %>%
  column_to_rownames(var = "Strain") -> test_data_mfs_8
test_data_mfs %>%
  filter(timepoint == "1dpi-inoc") %>%
  column_to_rownames(var = "Strain") -> test_data_mfs_1

plant_col_mfs_nb %>%
  mutate(IID = Accession) %>%
  left_join(pheno_masked, by = "IID") -> test_data_mfs_nb
test_data_mfs_nb %>%
  filter(timepoint == "8dpi-1dpi") %>%
  column_to_rownames(var = "Strain") -> test_data_mfs_nb_8
test_data_mfs_nb %>%
  filter(timepoint == "1dpi-inoc") %>%
  column_to_rownames(var = "Strain") -> test_data_mfs_nb_1

test_data_mfs_nb_1 %>%
  write.csv("../data/test_data_mfs_nb_1.csv")

trait <- "norm_growth_Csource_sucrose"
f <- paste("beta ~", trait)
print(f)
na_tips <- rownames(test_data_mfs_1)[is.na(test_data_mfs_1[[trait]])]
na_free_tree <- ape::drop.tip(trim_tree, na_tips)
m0 <- do.call("gls", list(as.formula(f), correlation = corBrownian(phy = na_free_tree, form= ~strain),
                                    data = test_data_mfs_nb_1, method = "ML"))
m0_res <- as.data.frame(cbind(summary(m0)$tTable, confint(m0)))[2,]
m0_res
m0_sum <- summary(m0)
line_df <- data.frame(norm_growth_Csource_sucrose = seq(-3, 3, by= 0.01))
line_df$y = coef(m0_sum)[2]*line_df$x + coef(m0_sum)[1]
line_df$y
predict(m0, line_df, intervals = "confidence", level = 0.95)
y <- predict(m0, newdata = line_df, interval = "confidence", level = 0.95)

test_data_mfs_nb_1 %>%
  ggplot(aes(x = norm_growth_Csource_sucrose,
             y = beta, ymax = beta+se, ymin = beta-se)) +
  geom_pointrange() +
  geom_abline(intercept = coef(m0_sum)[1],
              slope = coef(m0_sum)[2],
              color = "blue") +
  labs(x = "Normalized growth on sucrose vs. glucose",
       y = "Log fold enrichment 1 dpi vs inoculum") -> g
g
ggsave("../figs/2025_03_10_sucrose_vs_beta_1-0_scatter.svg", g, width = 6, height = 5)

trait <- "Est_scaled_Bc5DPI"
f <- paste("beta ~", trait)
print(f)
na_tips <- rownames(test_data_mfs_1)[is.na(test_data_mfs_1[[trait]])]
na_free_tree <- ape::drop.tip(trim_tree, na_tips)
m0 <- do.call("gls", list(as.formula(f), correlation = corBrownian(phy = na_free_tree, form= ~strain),
                          data = test_data_mfs_nb_1, method = "ML"))
m0_res <- as.data.frame(cbind(summary(m0)$tTable, confint(m0)))[2,]
m0_res

test_data_mfs_nb_1 %>%
  ggplot(aes(x = Est_scaled_Bc5DPI,
             y = beta, ymax = beta+se, ymin = beta-se)) +
  geom_pointrange() +
  geom_abline(intercept = coef(m0_sum)[1],
              slope = coef(m0_sum)[2],
              color = "blue") +
  labs(x = "Leaf degradation with Ap and Bc",
       y = "Log fold enrichment 1 dpi vs inoculum") -> g
g
ggsave("../figs/2025_04_23_Bc5DPI_vs_beta_1-0_scatter.svg", g, width = 6, height = 5)

# view(test_data_mfs_8)
# plot(trim_tree)
# phylo.effect <- rbv(trim_tree, 1, nodes = "TIPS", scale = F)
# phylo.effect["AMF009",]
# test_data_mfs_8$phylo.effect <- phylo.effect[rownames(test_data_mfs_8),]
# 
# m0 <- gls(beta ~ scaled_desiccation, correlation = corBrownian(phy = trim_tree, form= ~strain),
#                  data = test_data_mfs_8, method = "ML")
# res_sum <- summary(m0)
# res_sum$coefficients
# res_sum$tTable[2,]
# res_sum
# plot(predict(m0) ~ test_data_mfs_8$scaled_desiccation)
# plot(resid(m0) ~ test_data_mfs_8$scaled_desiccation)
# plot(test_data_mfs_8$beta ~ test_data_mfs_8$scaled_desiccation)
# abline(a = coef(res_sum)[1], b = coef(res_sum)[2])
# confint(m0)
# m0$coefficients
# 
# m1 <- gls(beta ~ mean_area_std, correlation = corBrownian(phy = trim_tree, form= ~strain),
#           data = test_data_mfs_8, method = "ML")
# res_sum <- summary(m1)
# res_sum$coefficients
# res_sum$tTable[2,]
# res_sum
# plot(predict(m1) ~ test_data_mfs_8$mean_area_std)
# plot(resid(m1) ~ test_data_mfs_8$mean_area_std)
# plot(test_data_mfs_8$beta ~ test_data_mfs_8$mean_area_std)
# abline(a = coef(res_sum)[1], b = coef(res_sum)[2])
# confint(m1)
# 
# 
# phylo.effect
# 
# phylo.effect
# dummy_phenos <- data.frame(Strain = rownames(phylo.effect),
#                            rand_var = rnorm(dim(phylo.effect)[1], 0, 1),
#                            phylo.effect=phylo.effect,
#                            dummy_1=phylo.effect+rnorm(dim(phylo.effect)[1], 0, 0.1),
#                            dummy_2=phylo.effect+rnorm(dim(phylo.effect)[1], 0, 0.5),
#                            dummy_3=phylo.effect+rnorm(dim(phylo.effect)[1], 0, 1),
#                            dummy_4=phylo.effect+rnorm(dim(phylo.effect)[1], 0, 2))
# dummy_phenos
# 
# m4 <- gls(dummy_1 ~ phylo.effect, correlation = corBrownian(phy = trim_tree),
#           data = dummy_phenos, method = "ML")
# summary(m4)
# 
# 
# plot(resid(m0) ~ predict(m0))
# hist(test_data_mfs_8$beta)
# 
# view(test_data_mfs_8)
# pglsModel_nb <- gls(beta ~ delta_area_pH, correlation = corBrownian(phy = na_free_tree, form= ~strain),
#                     data = test_data_mfs_nb_1, method = "ML", weights=~1/se)
# pglsModel_nb
#                                     
# pglsModel_nb <- do.call("gls", list(as.formula(f), correlation = corBrownian(phy = na_free_tree, form= ~strain),
#                                     data = test_data_mfs_nb_1, method = "ML", weights=~1/se))

pgls_res_list_1 <- list()
pgls_res_list_nb_1 <- list()
pgls_res_list_w_1 <- list()
pgls_res_list_w_nb_1 <- list()
test_data_mfs_1 %>%
  filter(is.na(.data[[trait]]))

for (trait in colnames(pheno_masked)[3:dim(pheno_masked)[2]]){
  # trait <- "delta_area_pH"
  f <- paste("beta ~", trait)
  print(f)
  na_tips <- rownames(test_data_mfs_1)[is.na(test_data_mfs_1[[trait]])]
  na_free_tree <- ape::drop.tip(trim_tree, na_tips)
  # Unweighted linear
  pglsModel <- do.call("gls", list(as.formula(f), correlation = corBrownian(phy = na_free_tree, form= ~strain),
                                   data = test_data_mfs_1 %>%
                                     filter(!is.na(.data[[trait]])),
                                   method = "ML"))
  pgls_res_list_1[[trait]] <- as.data.frame(cbind(summary(pglsModel)$tTable, confint(pglsModel)))[2,]
  # Unweighted neg. binomial
  pglsModel_nb <- do.call("gls", list(as.formula(f), correlation = corBrownian(phy = na_free_tree, form= ~strain),
                                      data = test_data_mfs_nb_1%>%
                                        filter(!is.na(.data[[trait]])),
                                      method = "ML"))
  pgls_res_list_nb_1[[trait]] <- as.data.frame(cbind(summary(pglsModel_nb)$tTable, confint(pglsModel_nb)))[2,]
  # Weighted linear
  pglsModelw <- do.call("gls", list(as.formula(f), correlation = corBrownian(phy = na_free_tree, form= ~strain),
                                    data = test_data_mfs_1%>%
                                      filter(!is.na(.data[[trait]])),
                                    method = "ML", weights=~1/se))
  pgls_res_list_w_1[[trait]] <- as.data.frame(cbind(summary(pglsModelw)$tTable, confint(pglsModelw)))[2,]
  # Weighted neg. binomial
  pglsModelw_nb <- do.call("gls", list(as.formula(f), correlation = corBrownian(phy = na_free_tree, form= ~strain),
                                       data = test_data_mfs_nb_1%>%
                                         filter(!is.na(.data[[trait]])),
                                       method = "ML", weights=~1/se))
  pgls_res_list_w_nb_1[[trait]] <- as.data.frame(cbind(summary(pglsModelw_nb)$tTable, confint(pglsModelw_nb)))[2,]
  
}

# names(pgls_res_list)
na_tips
# pgls_res_list
pgls_res_list_1 %>%
  list_rbind() %>%
  rownames_to_column(var = "Trait") %>%
  mutate(Trait_name = recode_trait(Trait),
         model = "Unweighted Gaussian",
         timepoint = "1dpi-inoc") -> res_df_1
pgls_res_list_w_1 %>%
  list_rbind() %>%
  rownames_to_column(var = "Trait") %>%
  mutate(Trait_name = recode_trait(Trait),
         model = "Weighted Gaussian",
         timepoint = "1dpi-inoc") -> res_df_w_1
pgls_res_list_nb_1 %>%
  list_rbind() %>%
  rownames_to_column(var = "Trait") %>%
  mutate(Trait_name = recode_trait(Trait),
         model = "Unweighted Neg. Binomial Mixed Effects",
         timepoint = "1dpi-inoc") -> res_df_nb_1
pgls_res_list_w_nb_1 %>%
  list_rbind() %>%
  rownames_to_column(var = "Trait") %>%
  mutate(Trait_name = recode_trait(Trait),
         model = "Weighted Neg. Binomial Mixed Effects",
         timepoint = "1dpi-inoc") -> res_df_w_nb_1
res_df_1 %>%
  arrange(`t-value`) %>%
  mutate(Trait = factor(Trait, levels = Trait)) %>%
  ggplot(aes(y = Trait, x = Value, xmin = `2.5 %`, xmax = `97.5 %`)) +
  geom_pointrange() +
  geom_vline(xintercept = 0, lty = 2) +
  labs(x = "Coefficient (log fold enrichment 1dpi vs inoc/trait z-score)") -> g
g
# ggsave("../figs/2025_02_24_trait_effects_on_colonization_1dpi_inoc.svg", g, width = 6, height = 5)

res_df_w_1 %>%
  arrange(`t-value`) %>%
  mutate(Trait = factor(Trait, levels = Trait)) %>%
  ggplot(aes(y = Trait, x = Value, xmin = `2.5 %`, xmax = `97.5 %`)) +
  geom_pointrange() +
  geom_vline(xintercept = 0, lty = 2) +
  labs(x = "Coefficient (log fold enrichment 1dpi vs inoc/trait z-score)") -> g
g
# ggsave("../figs/2025_02_24_trait_effects_on_colonization_weighted_1dpi_inoc.svg", g, width = 6, height = 5)

res_df_nb_1 %>%
  arrange(`t-value`) %>%
  mutate(Trait = factor(Trait, levels = Trait)) %>%
  ggplot(aes(y = Trait, x = Value, xmin = `2.5 %`, xmax = `97.5 %`)) +
  geom_pointrange() +
  geom_vline(xintercept = 0, lty = 2) +
  labs(x = "Coefficient (log fold enrichment 1dpi vs inoc/trait z-score)") -> g
g
# ggsave("../figs/2025_02_24_trait_effects_on_colonization_nb_1dpi_inoc.svg", g, width = 6, height = 5)

res_df_w_nb_1 %>%
  filter(!is.na(Trait_name)) %>%
  arrange(`t-value`) %>%
  mutate(Trait_name = factor(Trait_name, levels = Trait_name)) %>%
  ggplot(aes(y = Trait_name, x = Value, xmin = `2.5 %`, xmax = `97.5 %`)) +
  geom_pointrange() +
  geom_vline(xintercept = 0, lty = 2) +
  labs(x = "Coefficient (log fold enrichment 1dpi vs inoc/trait z-score)",
       y = "Trait") -> g
g
ggsave("../figs/2025_02_26_trait_effects_on_colonization_nb_weighted_2exps_1dpi_inoc.svg", g, width = 6, height = 5)
res_df_w_nb_1 %>%
  write.csv("../data/colonization_nb_0-1_trait_effects.csv")

pgls_res_list_8 <- list()
pgls_res_list_nb_8 <- list()
pgls_res_list_w_8 <- list()
pgls_res_list_w_nb_8 <- list()
for (trait in colnames(pheno_masked)[3:dim(pheno_masked)[2]]){
  # trait <- "delta_area_pH"
  f <- paste("beta ~", trait)
  print(f)
  na_tips <- rownames(test_data_mfs_8)[is.na(test_data_mfs_8[[trait]])]
  na_free_tree <- ape::drop.tip(trim_tree, na_tips)
  # Unweighted linear
  pglsModel <- do.call("gls", list(as.formula(f), correlation = corBrownian(phy = na_free_tree, form= ~strain),
                                   data = test_data_mfs_8%>%
                                     filter(!is.na(.data[[trait]])),
                                   method = "ML"))
  pgls_res_list_8[[trait]] <- as.data.frame(cbind(summary(pglsModel)$tTable, confint(pglsModel)))[2,]
  # Unweighted neg. binomial
  pglsModel_nb <- do.call("gls", list(as.formula(f), correlation = corBrownian(phy = na_free_tree, form= ~strain),
                                      data = test_data_mfs_nb_8%>%
                                        filter(!is.na(.data[[trait]])),
                                      method = "ML"))
  pgls_res_list_nb_8[[trait]] <- as.data.frame(cbind(summary(pglsModel_nb)$tTable, confint(pglsModel_nb)))[2,]
  # Weighted linear
  pglsModelw <- do.call("gls", list(as.formula(f), correlation = corBrownian(phy = na_free_tree, form= ~strain),
                                    data = test_data_mfs_8%>%
                                      filter(!is.na(.data[[trait]])),
                                    method = "ML", weights=~1/se))
  pgls_res_list_w_8[[trait]] <- as.data.frame(cbind(summary(pglsModelw)$tTable, confint(pglsModelw)))[2,]
  # Weighted neg. binomial
  pglsModelw_nb <- do.call("gls", list(as.formula(f), correlation = corBrownian(phy = na_free_tree, form= ~strain),
                                       data = test_data_mfs_nb_8%>%
                                         filter(!is.na(.data[[trait]])),
                                       method = "ML", weights=~1/se))
  pgls_res_list_w_nb_8[[trait]] <- as.data.frame(cbind(summary(pglsModelw_nb)$tTable, confint(pglsModelw_nb)))[2,]
  
}

# names(pgls_res_list)
na_tips
# pgls_res_list
pgls_res_list_8 %>%
  list_rbind() %>%
  rownames_to_column(var = "Trait") %>%
  mutate(Trait_name = recode_trait(Trait),
         model = "Unweighted Gaussian",
         timepoint = "8dpi-1dpi") -> res_df_8
pgls_res_list_w_8 %>%
  list_rbind() %>%
  rownames_to_column(var = "Trait") %>%
  mutate(Trait_name = recode_trait(Trait),
         model = "Weighted Gaussian",
         timepoint = "8dpi-1dpi") -> res_df_w_8
pgls_res_list_nb_8 %>%
  list_rbind() %>%
  rownames_to_column(var = "Trait") %>%
  mutate(Trait_name = recode_trait(Trait),
         model = "Unweighted Neg. Binomial Mixed Effects",
         timepoint = "8dpi-1dpi") -> res_df_nb_8
pgls_res_list_w_nb_8 %>%
  list_rbind() %>%
  rownames_to_column(var = "Trait") %>%
  mutate(Trait_name = recode_trait(Trait),
         model = "Weighted Neg. Binomial Mixed Effects",
         timepoint = "8dpi-1dpi") -> res_df_w_nb_8
res_df_8 %>%
  arrange(`t-value`) %>%
  mutate(Trait = factor(Trait, levels = Trait)) %>%
  ggplot(aes(y = Trait, x = Value, xmin = `2.5 %`, xmax = `97.5 %`)) +
  geom_pointrange() +
  geom_vline(xintercept = 0, lty = 2) +
  labs(x = "Coefficient (log fold enrichment 8dpi vs 1dpi/trait z-score)") -> g
g
# ggsave("../figs/2025_02_24_trait_effects_on_colonization_8dpi_1dpi.svg", g, width = 6, height = 5)

res_df_w_8 %>%
  arrange(`t-value`) %>%
  mutate(Trait = factor(Trait, levels = Trait)) %>%
  ggplot(aes(y = Trait, x = Value, xmin = `2.5 %`, xmax = `97.5 %`)) +
  geom_pointrange() +
  geom_vline(xintercept = 0, lty = 2) +
  labs(x = "Coefficient (log fold enrichment 8dpi vs 1dpi/trait z-score)") -> g
g
# ggsave("../figs/2025_02_24_trait_effects_on_colonization_weighted_8dpi_1dpi.svg", g, width = 6, height = 5)

res_df_nb_8 %>%
  arrange(`t-value`) %>%
  mutate(Trait = factor(Trait, levels = Trait)) %>%
  ggplot(aes(y = Trait, x = Value, xmin = `2.5 %`, xmax = `97.5 %`)) +
  geom_pointrange() +
  geom_vline(xintercept = 0, lty = 2) +
  labs(x = "Coefficient (log fold enrichment 8dpi vs 1dpi/trait z-score)") -> g
g
# ggsave("../figs/2025_02_24_trait_effects_on_colonization_nb_8dpi_1dpi.svg", g, width = 6, height = 5)

res_df_w_nb_8 %>%
  filter(!is.na(Trait_name)) %>% # These all have other transformed variables
  arrange(`t-value`) %>%
  mutate(Trait_name = factor(Trait_name, levels = Trait_name)) %>%
  ggplot(aes(y = Trait_name, x = Value, xmin = `2.5 %`, xmax = `97.5 %`)) +
  geom_pointrange() +
  geom_vline(xintercept = 0, lty = 2) +
  labs(x = "Coefficient (log fold enrichment 8dpi vs 1dpi/trait z-score)",
       y = "Trait") -> g
g
ggsave("../figs/2025_02_26_trait_effects_on_colonization_nb_weighted_2exps_8dpi_1dpi.svg", g, width = 6, height = 5)

rbind(res_df_1 %>% 
        arrange(`t-value`) %>%
        mutate(Trait = factor(Trait, levels = Trait)),
      res_df_nb_1, res_df_w_1, res_df_w_nb_1) %>%
  mutate(model = factor(model)) %>%
  ggplot(aes(y = Trait, x = Value, xmin = `2.5 %`, xmax = `97.5 %`)) +
  geom_pointrange() +
  geom_vline(xintercept = 0, lty = 2) +
  labs(x = "Coefficient (log fold enrichment 1dpi vs inoc/trait z-score)") +
  facet_wrap(~model, nrow = 1, scales = "free_x") -> g
g
ggsave("../figs/2025_02_26_trait_effects_on_colonization_all_models_2exps_1dpi_inoc.svg", g, width = 12, height = 6)

rbind(res_df_8 %>% 
        arrange(`t-value`) %>%
        mutate(Trait = factor(Trait, levels = Trait)),
      res_df_nb_8, res_df_w_8, res_df_w_nb_8) %>%
  mutate(model = factor(model)) %>%
  ggplot(aes(y = Trait, x = Value, xmin = `2.5 %`, xmax = `97.5 %`)) +
  geom_pointrange() +
  geom_vline(xintercept = 0, lty = 2) +
  labs(x = "Coefficient (log fold enrichment 8dpi vs 1dpi/trait z-score)") +
  facet_wrap(~model, nrow = 1, scales = "free_x") -> g
g
ggsave("../figs/2025_02_26_trait_effects_on_colonization_all_models_2exps_8dpi_1dpi.svg", g, width = 12, height = 6)

res_df_w_nb_1 %>% 
  arrange(`t-value`) %>%
  mutate(Trait = factor(Trait, levels = Trait))
res_df_w_nb_8 %>% 
  arrange(`t-value`) %>%
  mutate(Trait = factor(Trait, levels = Trait))
### Export parameter estimates
res_df_w_nb_1 %>%
  write.csv("../data/colonization_w_nb_0-1_trait_effects.csv")
res_df_w_nb_8 %>%
  write.csv("../data/colonization_w_nb_1-8_trait_effects.csv")
view(res_df_w_nb_1)
view(res_df_w_nb_8)
summary(pglsModel)
# All
rbind(res_df_1,
      res_df_w_1,
      res_df_nb_1,
      res_df_w_nb_1,
      res_df_1,
      res_df_w_8,
      res_df_nb_8,
      res_df_w_nb_8) %>%
  write.csv("../data/colonization_all_models_all_trait_effects.csv")

###
colnames(pheno)
IID_to_strain <- read_delim("../data/IID_to_strain_all_as_strain.txt")


pheno %>%
  rename(Accession = IID) %>%
  mutate(across(delta_area_pH:scaled_desiccation,
                ~ ifelse(.x == -9, NA, .x))) %>%
  left_join(IID_to_strain, by = "Accession") %>%
  column_to_rownames(var = "IID")-> pheno_na

pheno_na
resp1 <- "Est_scaled_Ap2DPI"
resp2 <- "Est_scaled_Bc5DPI"

pgls_res_list_ap <- list()
pgls_res_list_bc <- list()

for (trait in colnames(pheno_masked)[3:dim(pheno_masked)[2]]){
  if (!(trait == resp1 | trait == resp2)){
    f1 <- paste(resp1, "~", trait)
    f2 <- paste(resp2, "~", trait)
    
    print(f1)
    print(f2)
    
    na_tips <- rownames(pheno_na)[is.na(pheno_na[[trait]])]
    na_free_tree <- ape::drop.tip(as.phylo(tree), na_tips)
    print(length(na_free_tree$tip.label))
    # rownames(pheno_na)[!is.na(pheno_na[[trait]])]
    
    pheno_na %>%
      filter(!Strain %in% na_tips) -> filt_pheno
    m1 <- do.call("gls", list(as.formula(f1), correlation = corBrownian(phy = na_free_tree, form= ~Strain),
                              data = filt_pheno, method = "ML"))
    pgls_res_list_ap[[trait]] <- as.data.frame(cbind(summary(m1)$tTable, confint(m1)))[2,]
    m2 <- do.call("gls", list(as.formula(f2), correlation = corBrownian(phy = na_free_tree, form= ~Strain),
                              data = filt_pheno, method = "ML"))
    pgls_res_list_bc[[trait]] <- as.data.frame(cbind(summary(m2)$tTable, confint(m2)))[2,]
  }
}
pgls_res_list_ap %>%
  list_rbind() %>%
  rownames_to_column(var = "Trait") %>%
  mutate(Trait_name = recode_trait(Trait),
         Phenotype = "Direct Ap leaf damage") -> res_df_ap
pgls_res_list_bc %>%
  list_rbind() %>%
  rownames_to_column(var = "Trait") %>%
  mutate(Trait_name = recode_trait(Trait),
         Phenotype = "Prevention of B. cinerea leaf damage") -> res_df_bc

res_df_ap %>%
  arrange(`t-value`) %>%
  mutate(Trait = factor(Trait, levels = Trait)) %>%
  ggplot(aes(y = Trait, x = Value, xmin = `2.5 %`, xmax = `97.5 %`)) +
  geom_pointrange() +
  geom_vline(xintercept = 0, lty = 2) +
  labs(x = "Coefficient (effect size on Ap-induced leaf damage)") -> g
g
ggsave("../figs/2025_04_23_trait_effects_Ap_leaf_damage.svg", g, width = 7, height = 6)


res_df_bc %>%
  arrange(`t-value`) %>%
  mutate(Trait = factor(Trait, levels = Trait)) %>%
  ggplot(aes(y = Trait, x = Value, xmin = `2.5 %`, xmax = `97.5 %`)) +
  geom_pointrange() +
  geom_vline(xintercept = 0, lty = 2) +
  labs(x = "Coefficient (effect size on control of B. cinerea leaf damage)") -> g
g
ggsave("../figs/2025_04_23_trait_effects_Bcin_control.svg", g, width = 7, height = 6)
### Plot each strain over time
plant_col_raw %>%
  filter(log2_per_query != -Inf) %>%
  group_by(sid, timepoint) %>%
  summarize(mean = mean(log2_per_query)) -> mean_read_cts
mean_read_cts %>%
  ggplot(aes(x = timepoint, y = mean)) +
  geom_point(alpha = 0.2) +
  geom_line(aes(group = sid), alpha = 0.3) +
  geom_text_repel(data = mean_read_cts %>%
              filter(timepoint == 8),
            aes(label = sid), x = 3, nudge_x = 0.3) + 
  # facet_wrap(~exp) +
  labs(x = "Timepoint (dpi)",
       y = "Abundance (log2 reads mapped/isolate)") -> g
g
ggsave("../figs/2025_05_10_colonization_timecourse_lines.svg", g, width = 4, height= 8)

plant_col_raw %>%
  filter(log2_per_query != -Inf) %>%
  group_by(sid, timepoint, exp) %>%
  summarize(mean = mean(log2_per_query)) -> mean_read_cts_exp
mean_read_cts_exp %>%
  ggplot(aes(x = timepoint, y = mean)) +
  facet_wrap(~exp) +
  geom_point(alpha = 0.2) +
  geom_line(aes(group = sid), alpha = 0.3) +
  geom_text_repel(data = mean_read_cts_exp %>%
                    filter(timepoint == 8),
                  aes(label = sid), x = 3, nudge_x = 0.3) + 
  labs(x = "Timepoint (dpi)",
       y = "Abundance (log2 reads mapped/isolate)") -> g
g
ggsave("../figs/2025_05_10_colonization_timecourse_lines_by_exp.svg", g, width = 8, height= 8)
### Ordered heatmap with strains and traits
res_df_w_nb_1 <-
  read.csv("../data/colonization_nb_0-1_trait_effects.csv") %>%
  dplyr::rename(`t-value` = t.value)
test_data_mfs_nb_1 <-
  read.csv("../data/test_data_mfs_nb_1.csv")
res_df_w_nb_1
res_df_w_nb_1 %>%
  arrange(`t-value`) -> res_col_df
res_col_df
test_data_mfs_nb_1 %>%
  mutate(strain = reorder(strain, beta)) %>%
  pivot_longer(cols = norm_growth_at_32C:last_col(),
               names_to = "trait_var",
               values_to = "z_score") %>%
  mutate(Trait = recode_trait(trait_var),
         Trait = factor(Trait, levels = res_col_df$Trait_name)) %>%
  filter(!is.na(Trait)) %>%
  ggplot(aes(x = strain, y = Trait, fill = z_score)) +
  geom_tile() +
  scale_fill_gradient2(low = "red", high="blue",
                       mid = "lightyellow", midpoint = 0) +
  labs(fill = "Trait value\n(z-score)") +
  theme(axis.text.x = element_text(angle = -90, hjust = 0, vjust = 0.5),
        
        )-> g
g
ggsave("../figs/2025_05_15_strains_traits_sorted_heatmap.svg", g, width = 14, height = 4.5)
  
