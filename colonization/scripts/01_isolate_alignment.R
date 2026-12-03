library(tidyr)
library(dplyr)
library(ggplot2)
library(tibble)
library(stringr)
library(purrr)
library(lme4)
library(readr)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
### Lettuce experiment 1, inoculated Oct 8, 2024
# Sequencing was performed in two batches due to intially testing the 1-0 sample
res_list_exp1 <- list()
prefix <- "../data/read_alignments/2024_11_08_aln_lettuce/"
exp1_files <- list.files(paste0(prefix))
exp1_files
for (i in exp1_files){
  rep <- as.double(str_extract(i, "(?<=lettuce_)[1-4]"))
  time <- as.double(str_extract(i, "[0-8](?=\\.fastq)"))
  print(paste(i, rep, time))
  data <- read_delim(paste0(prefix, i),
                     col_names = c("qid", "qlen", "qstart", "qend", "strand",
                                   "sid", "slen", "sstart", "send", "matches",
                                   "aln_len", "qual")) %>%
    mutate(pid = matches/aln_len) # percent id
  
  data %>% # Take only best hits based on pids, and only over 95%
    left_join(data %>%
                group_by(qid) %>%
                summarize(max_id = max(pid)),
              by = "qid") %>%
    filter(pid == max_id,
           pid >= 0.95) -> max_hits
  # Get per query score which divides equal best hits between subjects
  max_hits %>%
    left_join(max_hits %>%
                group_by(qid) %>%
                summarize(n_hits = n()), by = "qid") %>%
    mutate(per_query_hit = 1/n_hits) %>%
    group_by(sid) %>%
    summarize(count = n(),
              per_query = sum(per_query_hit)) %>%
    mutate(rep = rep, timepoint = time, exp = "1") -> res_df
  res_df -> res_list_exp1[[paste0(rep, "-", time)]]
}
# Unique strains present as hits
res_list_exp1 %>%
  list_rbind() %>%
  pull(var = "sid")  %>%
  unique(.) -> iso_vec
iso_vec

data.frame(isolate = iso_vec) %>%
  write.csv("../data/ref/isolates.csv")

# Experimental timepoints and reps
full_df <- data.frame(sid = rep(iso_vec, each=12),
                      rep = rep(c(1, 2, 3, 4), each = 3),
                      timepoint = rep(c(0, 1, 8), 4))
full_df

# Combine, and do log transformations
full_df %>%
  left_join(res_list_exp1 %>%
              list_rbind(),
            by = c("sid", "rep", "timepoint")) %>%
  mutate(across(count:per_query, ~ ifelse(is.na(.x), 0, .x))) %>%
  mutate(timepoint = as.factor(timepoint),
         rep = as.character(rep),
         log10_per_query = log10(per_query),
         log2_per_query = log2(per_query),
         log_per_query = log(per_query)) -> long_hit_data_exp1

# Lets just check this one
long_hit_data_exp1 %>%
  filter(sid == "JL1023")
# Output raw counts
long_hit_data_exp1 %>%
  write.csv("../data/counts/lettuce_colonization_raw_counts_exp1.csv")

# For example
i <- "JL1023"

long_hit_data_exp1 %>%
  ggplot(aes(x = per_query)) +
  geom_histogram()

var(long_hit_data_exp1$per_query)
mean(long_hit_data_exp1$per_query)
long_hit_data_exp1 %>%
           filter(sid == i, timepoint != 8)

m1 <- lm(log2_per_query ~ timepoint,
         data = long_hit_data_exp1 %>%
           filter(sid == i, timepoint != 8))
summary(m1)
m2 <- glmer.nb(per_query ~ timepoint + (1|rep),
         data = long_hit_data_exp1 %>%
           filter(sid == i, timepoint != 8))
a <- summary(m2)
coef(a)
predict(m2)
resid(m2)
emmeans::emmeans(m2, ~ timepoint)

long_hit_data_exp1 %>%
  filter(sid == i, timepoint != 8) -> m2_data
plot(m2_data$per_query ~ resid(m2))

# Linear model fits (excluding zeroes due to log transform)
res_list_mf_exp1 <- list()
for (i in unique(long_hit_data_exp1$sid)){
  # Effect for inoc to 1 dpi
  m1 <- lm(log_per_query ~ timepoint,
           data = long_hit_data_exp1 %>%
             filter(sid == i, timepoint != 8, per_query > 0))
  m1_s <- summary(m1)
  # Effect for 1 dpi to 8 dpi
  m2 <- lm(log_per_query ~ timepoint,
           data = long_hit_data_exp1 %>%
             filter(sid == i, timepoint != 0, per_query > 0))
  m2_s <- summary(m2)
  # Extract coefficients
  res_list_mf_exp1[[i]] <- data.frame(strain = i,
                                 timepoint = factor(c("0-1", "1-8")),
                                 beta = c(coef(m1_s)[2,1],
                                          coef(m2_s)[2,1]),
                                 se = c(coef(m1_s)[2,2],
                                        coef(m2_s)[2,2]),
                                 t = c(coef(m1_s)[2,3],
                                       coef(m2_s)[2,3]),
                                 p = c(coef(m1_s)[2,4],
                                       coef(m2_s)[2,4]))
  rownames(res_list_mf_exp1[[i]]) <- 1:2
}
# Negative binomal model
res_list_mf_nb_exp1 <- list()
for (i in unique(long_hit_data_exp1$sid)){
  # Effect for inoc to 1 dpi
  m1 <- glmer.nb(per_query ~ timepoint + (1|rep),
                 data = long_hit_data_exp1 %>%
                   filter(sid == i, timepoint != 8))
  m1_s <- summary(m1)
  # Effect for 1 dpi to 8 dpi
  m2 <- glmer.nb(per_query ~ timepoint + (1|rep),
                 data = long_hit_data_exp1 %>%
                   filter(sid == i, timepoint != 0))
  m2_s <- summary(m2)
  # Extract coefficients
  res_list_mf_nb_exp1[[i]] <- data.frame(strain = i,
                                 timepoint = factor(c("0-1", "1-8")),
                                 beta = c(coef(m1_s)[2,1],
                                          coef(m2_s)[2,1]),
                                 se = c(coef(m1_s)[2,2],
                                        coef(m2_s)[2,2]),
                                 t = c(coef(m1_s)[2,3],
                                       coef(m2_s)[2,3]),
                                 p = c(coef(m1_s)[2,4],
                                       coef(m2_s)[2,4]))
  rownames(res_list_mf_nb_exp1[[i]]) <- 1:2
}

res_list_mf_exp1 %>%
  list_rbind() -> model_fit_res_df_exp1
model_fit_res_df_exp1 %>%
  mutate(timepoint = case_when(timepoint == "0-1" ~ "1dpi-inoc",
                               timepoint == "1-8" ~ "8dpi-1dpi")) %>%
  write.csv("../data/model_fits/lettuce_colonization_model_fits_exp1.csv")
res_list_mf_nb_exp1 %>%
  list_rbind() -> model_fit_res_df_nb_exp1
model_fit_res_df_nb_exp1 %>%
  mutate(timepoint = case_when(timepoint == "0-1" ~ "1dpi-inoc",
                               timepoint == "1-8" ~ "8dpi-1dpi")) %>%
  write.csv("../data/model_fits/lettuce_colonization_model_fits_negbin_exp1.csv")

model_fit_res_df_exp1 %>%
  filter(timepoint == "1-8") %>%
  arrange(beta)

model_fit_res_df_exp1 %>%
  ggplot(aes(x = timepoint, y = beta)) +
  geom_boxplot() +
  geom_jitter() +
  scale_y_log10()

model_fit_res_df_exp1 %>%
  ggplot(aes(x = timepoint, y = se)) +
  geom_boxplot() +
  geom_jitter() +
  scale_y_log10()

model_fit_res_df_exp1 %>%
  filter(timepoint == "1-8") %>%
  ggplot(aes(y = beta, x = reorder(strain, beta))) +
  geom_point() +
  geom_linerange(aes(ymin = beta-se, ymax = beta+se)) +
  theme(axis.text.x = element_text(angle = -90, vjust = 0.5, size = 8)) +
  geom_hline(yintercept = 0, lty = 2) +
  labs(y = "Log fold-enrichment in 8dpi vs 1dpi",
       x = "Isolate") -> g
g  
ggsave("../figs/isolate_enrichment_effect_size_8-1_exp1.svg", g, width = 10, height = 4)
model_fit_res_df_exp1 %>%
  filter(timepoint == "0-1") %>%
  ggplot(aes(y = beta, x = reorder(strain, beta))) +
  geom_point() +
  geom_linerange(aes(ymin = beta-se, ymax = beta+se)) +
  geom_hline(yintercept = 0, lty = 2) +
  theme(axis.text.x = element_text(angle = -90, vjust = 0.5, size = 8)) +
  labs(y = "Log2 fold-enrichment in 1dpi vs inoculum",
       x = "Isolate") -> g
g  
ggsave("../figs/isolate_enrichment_effect_size_1-0_exp1.svg", g, width = 10, height = 4)

model_fit_res_df_nb_exp1 %>%
  filter(timepoint == "1-8") %>%
  ggplot(aes(y = beta, x = reorder(strain, beta))) +
  geom_point() +
  geom_linerange(aes(ymin = beta-se, ymax = beta+se)) +
  theme(axis.text.x = element_text(angle = -90, vjust = 0.5, size = 8)) +
  geom_hline(yintercept = 0, lty = 2) +
  labs(y = "Log fold-enrichment in 8dpi vs 1dpi",
       x = "Isolate") -> g
g  
ggsave("../figs/isolate_enrichment_effect_size_negbin_8-1_exp1.svg", g, width = 10, height = 4)

model_fit_res_df_nb_exp1 %>%
  filter(timepoint == "0-1") %>%
  ggplot(aes(y = beta, x = reorder(strain, beta))) +
  geom_point() +
  geom_linerange(aes(ymin = beta-se, ymax = beta+se)) +
  theme(axis.text.x = element_text(angle = -90, vjust = 0.5, size = 8)) +
  geom_hline(yintercept = 0, lty = 2) +
  labs(y = "Log fold-enrichment in 1dpi vs inoculum",
       x = "Isolate") -> g
g  
ggsave("../figs/isolate_enrichment_effect_size_negbin_1-0_exp1.svg", g, width = 10, height = 4)


model_fit_res_df_exp1 %>%
  left_join(model_fit_res_df_nb_exp1, by = c("timepoint", "strain")) %>%
  filter(timepoint == "0-1") %>%
  ggplot(aes(x = beta.x, y = beta.y)) +
  geom_point() +
  geom_linerange(aes(ymin = beta.y-se.y, ymax = beta.y+se.y), alpha = 0.4) +
  geom_linerange(aes(xmin = beta.x-se.x, xmax = beta.x+se.x), alpha = 0.4) +
  labs(x = "Log fold enrichment 1dpi vs inoc (Gaussian)",
       y = "Log fold enrichment 1dpi vs inoc (Neg. Binom.)") -> g
g
ggsave("../figs/isolate_enrichment_negbin_vs_gaus_effect_size_1-0_exp1.svg", g, width = 4, height = 4)

model_fit_res_df_exp1 %>%
  left_join(model_fit_res_df_nb_exp1, by = c("timepoint", "strain")) %>%
  filter(timepoint == "1-8") %>%
  ggplot(aes(x = beta.x, y = beta.y)) +
  geom_point() +
  geom_linerange(aes(ymin = beta.y-se.y, ymax = beta.y+se.y), alpha = 0.4) +
  geom_linerange(aes(xmin = beta.x-se.x, xmax = beta.x+se.x), alpha = 0.4) +
  labs(x = "Log fold enrichment 8dpi vs 1dpi (Gaussian)",
       y = "Log fold enrichment 8dpi vs 1dpi (Neg. Binom.)")-> g
g
ggsave("../figs/isolate_enrichment_negbin_vs_gaus_effect_size_8-1_exp1.svg", g, width = 4, height = 4)
### Experiment 2, inoculated Dec 18, 2024
res_list_exp2 <- list()
prefix <- "../data/read_alignments/2025_02_24_aln_lettuce/"
exp2_files <- list.files(paste0(prefix))
exp2_files
for (i in exp2_files){
  rep <- as.double(str_extract(i, "(?<=Lett2_)[1-4]")) #This differs from exp1
  time <- as.double(str_extract(i, "[0-8](?=\\.fastq)"))
  print(paste(i, rep, time))
  data <- read_delim(paste0(prefix, i),
                     col_names = c("qid", "qlen", "qstart", "qend", "strand",
                                   "sid", "slen", "sstart", "send", "matches",
                                   "aln_len", "qual")) %>%
    mutate(pid = matches/aln_len) # percent id
  
  data %>% # Take only best hits based on pids, and only over 95%
    left_join(data %>%
                group_by(qid) %>%
                summarize(max_id = max(pid)),
              by = "qid") %>%
    filter(pid == max_id,
           pid >= 0.95) -> max_hits
  # Get per query score which divides equal best hits between subjects
  max_hits %>%
    left_join(max_hits %>%
                group_by(qid) %>%
                summarize(n_hits = n()), by = "qid") %>%
    mutate(per_query_hit = 1/n_hits) %>%
    group_by(sid) %>%
    summarize(count = n(),
              per_query = sum(per_query_hit)) %>%
    mutate(rep = rep, timepoint = time, exp = "1") -> res_df
  res_df -> res_list_exp2[[paste0(rep, "-", time)]]
}
res_list_exp2

# Combine, and do log transformations
full_df %>%
  left_join(res_list_exp2 %>%
              list_rbind(),
            by = c("sid", "rep", "timepoint")) %>%
  mutate(across(count:per_query, ~ ifelse(is.na(.x), 0, .x))) %>%
  mutate(timepoint = as.factor(timepoint),
         rep = as.character(rep),
         log10_per_query = log10(per_query),
         log2_per_query = log2(per_query),
         log_per_query = log(per_query)) -> long_hit_data_exp2

# Lets just check this one
long_hit_data_exp2 %>%
  filter(sid == "JL1023")
# Output raw counts
long_hit_data_exp2 %>%
  write.csv("../data/counts/lettuce_colonization_raw_counts_exp2.csv")

# For example
i <- "JL1023"

long_hit_data_exp2 %>%
  ggplot(aes(x = per_query)) +
  geom_histogram()

var(long_hit_data_exp2$per_query)
mean(long_hit_data_exp2$per_query)
long_hit_data_exp2 %>%
  filter(sid == i, timepoint != 8)

m1 <- lm(log2_per_query ~ timepoint,
         data = long_hit_data_exp2 %>%
           filter(sid == i, timepoint != 8))
summary(m1)
m2 <- glmer.nb(per_query ~ timepoint + (1|rep),
               data = long_hit_data_exp2 %>%
                 filter(sid == i, timepoint != 8))
a <- summary(m2)
coef(a)
predict(m2)
resid(m2)
emmeans::emmeans(m2, ~ timepoint)

long_hit_data_exp2 %>%
  filter(sid == i, timepoint != 8) -> m2_data
plot(m2_data$per_query ~ resid(m2))

# Linear model fits (excluding zeroes due to log transform)
res_list_mf_exp2 <- list()
for (i in unique(long_hit_data_exp2$sid)){
  # Effect for inoc to 1 dpi
  m1 <- lm(log_per_query ~ timepoint,
           data = long_hit_data_exp2 %>%
             filter(sid == i, timepoint != 8, per_query > 0))
  m1_s <- summary(m1)
  # Effect for 1 dpi to 8 dpi
  m2 <- lm(log_per_query ~ timepoint,
           data = long_hit_data_exp2 %>%
             filter(sid == i, timepoint != 0, per_query > 0))
  m2_s <- summary(m2)
  # Extract coefficients
  res_list_mf_exp2[[i]] <- data.frame(strain = i,
                                      timepoint = factor(c("0-1", "1-8")),
                                      beta = c(coef(m1_s)[2,1],
                                               coef(m2_s)[2,1]),
                                      se = c(coef(m1_s)[2,2],
                                             coef(m2_s)[2,2]),
                                      t = c(coef(m1_s)[2,3],
                                            coef(m2_s)[2,3]),
                                      p = c(coef(m1_s)[2,4],
                                            coef(m2_s)[2,4]))
  rownames(res_list_mf_exp2[[i]]) <- 1:2
}
# Negative binomal model
res_list_mf_nb_exp2 <- list()
for (i in unique(long_hit_data_exp2$sid)){
  # Effect for inoc to 1 dpi
  m1 <- glmer.nb(per_query ~ timepoint + (1|rep),
                 data = long_hit_data_exp2 %>%
                   filter(sid == i, timepoint != 8))
  m1_s <- summary(m1)
  # Effect for 1 dpi to 8 dpi
  m2 <- glmer.nb(per_query ~ timepoint + (1|rep),
                 data = long_hit_data_exp2 %>%
                   filter(sid == i, timepoint != 0))
  m2_s <- summary(m2)
  # Extract coefficients
  res_list_mf_nb_exp2[[i]] <- data.frame(strain = i,
                                         timepoint = factor(c("0-1", "1-8")),
                                         beta = c(coef(m1_s)[2,1],
                                                  coef(m2_s)[2,1]),
                                         se = c(coef(m1_s)[2,2],
                                                coef(m2_s)[2,2]),
                                         t = c(coef(m1_s)[2,3],
                                               coef(m2_s)[2,3]),
                                         p = c(coef(m1_s)[2,4],
                                               coef(m2_s)[2,4]))
  rownames(res_list_mf_nb_exp2[[i]]) <- 1:2
}

res_list_mf_exp2 %>%
  list_rbind() -> model_fit_res_df_exp2
model_fit_res_df_exp2 %>%
  mutate(timepoint = case_when(timepoint == "0-1" ~ "1dpi-inoc",
                               timepoint == "1-8" ~ "8dpi-1dpi")) %>%
  write.csv("../data/model_fits/lettuce_colonization_model_fits_exp2.csv")
res_list_mf_nb_exp2 %>%
  list_rbind() -> model_fit_res_df_nb_exp2
model_fit_res_df_nb_exp2 %>%
  mutate(timepoint = case_when(timepoint == "0-1" ~ "1dpi-inoc",
                               timepoint == "1-8" ~ "8dpi-1dpi")) %>%
  write.csv("../data/model_fits/lettuce_colonization_model_fits_negbin_exp2.csv")

model_fit_res_df_exp2 %>%
  filter(timepoint == "1-8") %>%
  arrange(beta)

model_fit_res_df_exp2 %>%
  ggplot(aes(x = timepoint, y = beta)) +
  geom_boxplot() +
  geom_jitter() +
  scale_y_log10()

model_fit_res_df_exp2 %>%
  ggplot(aes(x = timepoint, y = se)) +
  geom_boxplot() +
  geom_jitter() +
  scale_y_log10()

model_fit_res_df_exp2 %>%
  filter(timepoint == "1-8") %>%
  ggplot(aes(y = beta, x = reorder(strain, beta))) +
  geom_point() +
  geom_linerange(aes(ymin = beta-se, ymax = beta+se)) +
  theme(axis.text.x = element_text(angle = -90, vjust = 0.5, size = 8)) +
  geom_hline(yintercept = 0, lty = 2) +
  labs(y = "Log fold-enrichment in 8dpi vs 1dpi",
       x = "Isolate") -> g
g  
ggsave("../figs/isolate_enrichment_effect_size_8-1_exp2.svg", g, width = 10, height = 4)
model_fit_res_df_exp2 %>%
  filter(timepoint == "0-1") %>%
  ggplot(aes(y = beta, x = reorder(strain, beta))) +
  geom_point() +
  geom_linerange(aes(ymin = beta-se, ymax = beta+se)) +
  geom_hline(yintercept = 0, lty = 2) +
  theme(axis.text.x = element_text(angle = -90, vjust = 0.5, size = 8)) +
  labs(y = "Log2 fold-enrichment in 1dpi vs inoculum",
       x = "Isolate") -> g
g  
ggsave("../figs/isolate_enrichment_effect_size_1-0_exp2.svg", g, width = 10, height = 4)

model_fit_res_df_nb_exp2 %>%
  filter(timepoint == "1-8") %>%
  ggplot(aes(y = beta, x = reorder(strain, beta))) +
  geom_point() +
  geom_linerange(aes(ymin = beta-se, ymax = beta+se)) +
  theme(axis.text.x = element_text(angle = -90, vjust = 0.5, size = 8)) +
  geom_hline(yintercept = 0, lty = 2) +
  labs(y = "Log fold-enrichment in 8dpi vs 1dpi",
       x = "Isolate") -> g
g  
ggsave("../figs/isolate_enrichment_effect_size_negbin_8-1_exp2.svg", g, width = 10, height = 4)

model_fit_res_df_nb_exp2 %>%
  filter(timepoint == "0-1") %>%
  ggplot(aes(y = beta, x = reorder(strain, beta))) +
  geom_point() +
  geom_linerange(aes(ymin = beta-se, ymax = beta+se)) +
  theme(axis.text.x = element_text(angle = -90, vjust = 0.5, size = 8)) +
  geom_hline(yintercept = 0, lty = 2) +
  labs(y = "Log fold-enrichment in 1dpi vs inoculum",
       x = "Isolate") -> g
g  
ggsave("../figs/isolate_enrichment_effect_size_negbin_1-0_exp2.svg", g, width = 10, height = 4)


model_fit_res_df_exp2 %>%
  left_join(model_fit_res_df_nb_exp2, by = c("timepoint", "strain")) %>%
  filter(timepoint == "0-1") %>%
  ggplot(aes(x = beta.x, y = beta.y)) +
  geom_point() +
  geom_linerange(aes(ymin = beta.y-se.y, ymax = beta.y+se.y), alpha = 0.4) +
  geom_linerange(aes(xmin = beta.x-se.x, xmax = beta.x+se.x), alpha = 0.4) +
  labs(x = "Log fold enrichment 1dpi vs inoc (Gaussian)",
       y = "Log fold enrichment 1dpi vs inoc (Neg. Binom.)") -> g
g
ggsave("../figs/isolate_enrichment_negbin_vs_gaus_effect_size_1-0_exp2.svg", g, width = 4, height = 4)

model_fit_res_df_exp2 %>%
  left_join(model_fit_res_df_nb_exp2, by = c("timepoint", "strain")) %>%
  filter(timepoint == "1-8") %>%
  ggplot(aes(x = beta.x, y = beta.y)) +
  geom_point() +
  geom_linerange(aes(ymin = beta.y-se.y, ymax = beta.y+se.y), alpha = 0.4) +
  geom_linerange(aes(xmin = beta.x-se.x, xmax = beta.x+se.x), alpha = 0.4) +
  labs(x = "Log fold enrichment 8dpi vs 1dpi (Gaussian)",
       y = "Log fold enrichment 8dpi vs 1dpi (Neg. Binom.)")-> g
g
ggsave("../figs/isolate_enrichment_negbin_vs_gaus_effect_size_8-1_exp2.svg", g, width = 4, height = 4)
### End of exp1/exp2 model fitting
### Checked up to here: 12/2/26-12:15PM

### Estimates using combined counts
model_fit_res_df_nb_2410 <- read.csv("../data/model_fits/lettuce_colonization_model_fits_negbin_exp1.csv") %>%
  arrange(strain, timepoint)

model_fit_res_df_nb_2412 <- read.csv("../data/model_fits/lettuce_colonization_model_fits_negbin_exp2.csv") %>%
  arrange(strain, timepoint)

m0 <- lm(model_fit_res_df_nb_2410$beta ~ model_fit_res_df_nb_2412$beta)
summary(m0)

long_hit_data_2410 <- read.csv("../data/counts/lettuce_colonization_raw_counts_exp1.csv") %>%
  mutate(exp = "2410")
long_hit_data_2412 <- read.csv("../data/counts/lettuce_colonization_raw_counts_exp2.csv") %>%
  mutate(exp = "2412")

rbind(long_hit_data_2410, long_hit_data_2412) -> comb_raw_counts
comb_raw_counts %>%
  write.csv("../data/counts/lettuce_colonization_raw_counts_comb.csv")

dim(long_hit_data_2410)
dim(long_hit_data_2412)

comb_raw_counts

res_list_mf_comb <- list()
for (i in unique(comb_raw_counts$sid)){
  m1 <- lm(log_per_query ~ timepoint,
           data = comb_raw_counts %>%
             filter(sid == i, timepoint != 8, per_query > 0))
  m1_s <- summary(m1)
  m2 <- lm(log_per_query ~ timepoint,
           data = comb_raw_counts %>%
             filter(sid == i, timepoint != 0, per_query > 0))
  m2_s <- summary(m2)
  res_list_mf_comb[[i]] <- data.frame(strain = i,
                                 timepoint = factor(c("0-1", "1-8")),
                                 beta = c(coef(m1_s)[2,1],
                                          coef(m2_s)[2,1]),
                                 se = c(coef(m1_s)[2,2],
                                        coef(m2_s)[2,2]),
                                 t = c(coef(m1_s)[2,3],
                                       coef(m2_s)[2,3]),
                                 p = c(coef(m1_s)[2,4],
                                       coef(m2_s)[2,4]))
  rownames(res_list_mf_comb[[i]]) <- 1:2
}
res_list_mf_nb_comb <- list()
for (i in unique(comb_raw_counts$sid)){
  m1 <- glmer.nb(per_query ~ timepoint + (1|rep) + (1|exp),
                 data = comb_raw_counts %>%
                   filter(sid == i, timepoint != 8))
  m1_s <- summary(m1)
  m2 <- glmer.nb(per_query ~ timepoint + (1|rep) + (1|exp),
                 data = comb_raw_counts %>%
                   filter(sid == i, timepoint != 0))
  m2_s <- summary(m2)
  res_list_mf_nb_comb[[i]] <- data.frame(strain = i,
                                    timepoint = factor(c("0-1", "1-8")),
                                    beta = c(coef(m1_s)[2,1],
                                             coef(m2_s)[2,1]),
                                    se = c(coef(m1_s)[2,2],
                                           coef(m2_s)[2,2]),
                                    t = c(coef(m1_s)[2,3],
                                          coef(m2_s)[2,3]),
                                    p = c(coef(m1_s)[2,4],
                                          coef(m2_s)[2,4]))
  rownames(res_list_mf_nb_comb[[i]]) <- 1:2
}

res_list_mf_comb %>%
  list_rbind() -> model_fit_res_df_comb
model_fit_res_df_comb
model_fit_res_df_comb %>%
  mutate(timepoint = case_when(timepoint == "0-1" ~ "1dpi-inoc",
                               timepoint == "1-8" ~ "8dpi-1dpi")) %>%
  write.csv("../data/model_fits/lettuce_colonization_model_fits_comb.csv")
res_list_mf_nb_comb %>%
  list_rbind() -> model_fit_res_df_nb_comb
model_fit_res_df_nb_comb %>%
  mutate(timepoint = case_when(timepoint == "0-1" ~ "1dpi-inoc",
                               timepoint == "1-8" ~ "8dpi-1dpi")) %>%
  write.csv("../data/model_fits/lettuce_colonization_model_fits_negbin_comb.csv")


model_fit_res_df_nb_comb %>%
  filter(timepoint == "1-8") %>%
  ggplot(aes(y = beta, x = reorder(strain, beta))) +
  geom_point() +
  geom_linerange(aes(ymin = beta-se, ymax = beta+se)) +
  theme(axis.text.x = element_text(angle = -90, vjust = 0.5, size = 8)) +
  geom_hline(yintercept = 0, lty = 2) +
  labs(y = "Log fold-enrichment in 8dpi vs 1dpi",
       x = "Isolate") -> g
g  
ggsave("../figs/isolate_enrichment_negbin_effect_size_8-1_comb.svg", g, width = 10, height = 4)

model_fit_res_df_nb_comb %>%
  filter(timepoint == "0-1") %>%
  ggplot(aes(y = beta, x = reorder(strain, beta))) +
  geom_point() +
  geom_linerange(aes(ymin = beta-se, ymax = beta+se)) +
  theme(axis.text.x = element_text(angle = -90, vjust = 0.5, size = 8)) +
  geom_hline(yintercept = 0, lty = 2) +
  labs(y = "Log fold-enrichment in 1dpi vs inoculum",
       x = "Isolate") -> g
g  
ggsave("../figs/isolate_enrichment_negbin_effect_size_1-0_comb.svg", g, width = 10, height = 4)
# Don't include EXF11013 or EXF11014 (which were only used in exp2)
model_fit_res_df_nb_comb %>%
  filter(timepoint == "1-8",
         !strain %in% c("EXF11013", "EXF11014")) %>%
  ggplot(aes(y = beta, x = reorder(strain, beta))) +
  geom_point() +
  geom_linerange(aes(ymin = beta-se, ymax = beta+se)) +
  theme(axis.text.x = element_text(angle = -90, vjust = 0.5, size = 8)) +
  geom_hline(yintercept = 0, lty = 2) +
  labs(y = "Log fold-enrichment in 8dpi vs 1dpi",
       x = "Isolate") -> g
g  
ggsave("../figs/isolate_enrichment_negbin_effect_size_common_only_8-1_comb.svg", g, width = 10, height = 4)

model_fit_res_df_nb_comb %>%
  filter(timepoint == "0-1",
         !strain %in% c("EXF11013", "EXF11014")) %>%
  ggplot(aes(y = beta, x = reorder(strain, beta))) +
  geom_point() +
  geom_linerange(aes(ymin = beta-se, ymax = beta+se)) +
  theme(axis.text.x = element_text(angle = -90, vjust = 0.5, size = 8)) +
  geom_hline(yintercept = 0, lty = 2) +
  labs(y = "Log fold-enrichment in 1dpi vs inoculum",
       x = "Isolate") -> g
g  
ggsave("../figs/isolate_enrichment_negbin_effect_size_common_only_1-0_comb.svg", g, width = 10, height = 4)

# Compare the extremes
model_fit_res_df_nb_comb %>%
  filter(timepoint == "0-1",
         strain %in% c("JL1058", "JL1161"))