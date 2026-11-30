library(tidyr)
library(tibble)
library(dplyr)
library(ggplot2)
library(stringr)
library(plotly)
library(readr)
library(DESeq2)
library(data.table)
library(purrr)
library(topGO)
library(plotly)
library(htmlwidgets)
library(ALL)
library(seqinr)
library(rstatix)
library(ggrepel)
library(ggVennDiagram)

# library(package = affyLib, character.only = TRUE)

setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

NBB1_names <- read_delim("../data/metadata/NBB1_names.txt", delim = "\t")
Scer_names <- read_delim("../data/metadata/JL1058_v3_Scer_names.txt", delim = "\t")
gene_to_gene <- read_delim("../data/metadata/gene_to_gene.txt", delim = "\t")
gene_to_gene
gene_info <- read_delim("../data/metadata/gene_info.txt", delim = "\t")
treat_info <- read_delim("../data/metadata/sample_treatments.txt",
                         col_types = "iffff")
koala <- read_delim("../data/metadata/JL1058_v3_BRAKER_GhostKOALA_hits.txt",
                    col_names = c("transcript", "keggID"), delim = "\t") %>%
  mutate(geneID = str_split_i(transcript, "\\.", 1))
geneID2GO <- readMappings("../data/metadata/AurpulNBB1_geneid2go.map")
geneID2GO_IPS <- readMappings("../data/metadata/JL1058_v3_from_IPS_geneid2go.map")

gene_to_gene_E150 <- read_delim("../data/metadata/gene_to_gene_EXF150.txt", delim = '\t')

# Large dataframe below
IPS_cols <- c("transcript", "MD5", "length", "source", "accession", "description", "start", "stop", "score", "status", "date", "IP_accession", "IP_description", "GO_terms")
ips_data <- read_delim("../../../Microbial_traits/Aureobasidium/Genome_seqs/JL1058_v3_BRAKER_InterProScan_no_MetaCyc.tsv",
                       col_names = IPS_cols) %>%
  mutate(GeneID = str_split_i(transcript, "\\.t", 1))

files <- list.files("../data/read_quant_v3/")
count_df <- data.frame(fread(paste0("../data/read_quant_v3/", files[1])))[c(1,2)]
colnames(count_df) <- c("GeneID", str_split_i(files[1], "\\.", 1))
count_df
for (i in 2:length(files)){
  colname <- str_split_i(files[i], "\\.", 1)
  print(colname)
  count_df[[colname]] <- data.frame(fread(paste0("../data/read_quant_v3/", files[i])))$V2
}
count_df[5:dim(count_df)[1],] -> count_df_no_head

rownames(count_df_no_head) <- count_df_no_head$GeneID
count_df_no_head[,2:dim(count_df_no_head)[2]] -> count_df_deseq
write.table(count_df_deseq, "../data/count_df_deseq_v3.txt", sep="\t")

count_df_deseq <- read.table("../data/count_df_deseq_v3.txt", sep = "\t") # We need rownames, so we're using read.table
count_df_deseq <- count_df_deseq[,treat_info$FilePrefix %>%
                 str_replace_all("-", ".")]

dds_data = DESeqDataSetFromMatrix(countData = count_df_deseq,
                                  colData = treat_info,
                                  design = ~ Genotype)
dds_full <- DESeq(dds_data)
dds_full


count_df_deseq_exp1 <- read.table("../../2026_05_03_JL1058_dSTB2/data/count_df_deseq_v3.txt", sep = "\t") # We need rownames, so we're using read.table
treat_info_exp1 <- read_delim("../../2026_05_03_JL1058_dSTB2/data/metadata/sample_treatments.txt",
                         col_types = "iffff")

dds_data_exp1 = DESeqDataSetFromMatrix(countData = count_df_deseq_exp1,
                                  colData = treat_info_exp1,
                                  design = ~ Genotype)
dds_full_exp1 <- DESeq(dds_data_exp1)
counts_table_exp1 <- counts(dds_full_exp1, normalized = T)
counts_table_exp2 <- counts(dds_full, normalized = T)

cbind(count_df_deseq_exp1[,1:8],
      count_df_deseq[,c(1:4, 9:12)]) -> count_df_exp1_exp2

treat_info_exp1_exp2 <- data.frame(Genotype = rep(rep(c("WT", "stb2d"),
                                                      each = 4),
                                                  times = 2),
                                   Experiment = rep(c("Exp1", "Exp2"), each = 8))
dds_data_exp1_exp2 = DESeqDataSetFromMatrix(countData = count_df_exp1_exp2,
                                       colData = treat_info_exp1_exp2,
                                       design = ~ Experiment + Genotype)
dds_exp1_exp2 <- DESeq(dds_data_exp1_exp2)
results(dds_exp1_exp2, contrast = c("Genotype", "WT", "stb2d"))

res_exp_effect <- results(dds_exp1_exp2, contrast = c("Experiment", "Exp1", "Exp2"))


counts2_pca <- prcomp(t(counts_table_exp2))
counts2_pca$x %>%
  as.data.frame() %>%
  rownames_to_column(var = "sample") %>%
  mutate(genotype = str_extract(sample, "WT|rmd5d|stb2d|sin3d")) -> counts2_pca_df

counts2_pca_df %>%
  ggplot(aes(x = PC1, y = PC2, color = genotype)) +
  geom_point()

counts_table_exp1 %>%
  as.data.frame() %>%
  dplyr::select(contains("dSTB2")) %>%
  mutate(mean_exp1 = rowSums(.)/4) %>%
  dplyr::select(mean_exp1) %>%
  rownames_to_column(var = "GeneID") %>%
  left_join(counts_table_exp2 %>%
              as.data.frame() %>%
              dplyr::select(contains("stb2d")) %>%
              mutate(mean_exp2 = rowSums(.)/4) %>%
              dplyr::select(mean_exp2) %>%
              rownames_to_column(var = "GeneID"),
            by = "GeneID") %>%
  ggplot(aes(x = mean_exp1, y = mean_exp2)) +
  geom_point(alpha = 0.05) +
  scale_y_log10() +
  scale_x_log10()

treat_info
run_deseq <- function(count_df_deseq, treat_info, col_prefs, treats, alpha = 0.05, return_dds=F){
  sub_counts <- count_df_deseq %>%
    dplyr::select(contains(col_prefs))
  sub_treat <- treat_info %>%
    filter(TreatmentShort %in% treats) %>%
    mutate(Treatment = factor(TreatmentShort, levels = treats))
  dds_data = DESeqDataSetFromMatrix(countData = sub_counts,
                                    colData = sub_treat,
                                    design = ~ Treatment)
  dds = DESeq(dds_data)
  if (return_dds){
    return(dds)
  }
  else {
    print(resultsNames(dds)[2])
    res <- results(dds, name = resultsNames(dds)[2], alpha = alpha)
    summary(res)
    return(res)
  }
}
make_gene_df <- function(res_dds, lfc_thresh = 0){
  res_dds %>%
    as.data.frame() %>%
    rownames_to_column(var = "GeneID") %>%
    mutate(dir = case_when(log2FoldChange > lfc_thresh ~ "up",
                           log2FoldChange < -1*lfc_thresh ~ "down",
                           .default = NA)) %>%
    return()
}

results(dds_full)

genes_to_plot <- list("g7646" = "STB2",
                      # "g7647" = "RMD5",
                      # "g539"  = "SIN3",
                      # "g10233" = "AAD14",
                      # "g10243" = "CUZ1",
                      # "g10198" = "Putative effector",
                      # "g5261" = "OXP1",
                      # "g10153" = "PAN-3 domain",
                      # "g3389" = "BIM1-like",
                      "g8237" = "HDAC RpdA-Rpd3")
for (i in names(genes_to_plot)){
  plotCounts(dds_full, gene=i, intgroup = "Genotype", returnData = T)%>%
    rownames_to_column(var = "File") %>%
    mutate(rep = str_split_i(str_extract(File, "[1-4]\\.24"),
                                   "\\.", 1)) %>%
    ggplot(aes(x = Genotype, y = count, color = Genotype)) +
    geom_boxplot() +
    geom_text(aes(label = rep)) +
    theme(legend.position = "none") +
    scale_y_log10()+
    labs(y = "Read Count",
         title = paste(i, genes_to_plot[[i]], sep = "/")) -> g
  g
  ggsave(paste("../figs/2026_07_12_read_count", i, genes_to_plot[[i]], "boxplot.svg", sep = "_"),
         g, width = 3.333, height = 3.75)
}
plotCounts(dds_full, gene=i, intgroup = "Genotype", returnData = T)%>%
  view()

dds_res_dfs <- list()
gene_dfs <- list()
genes_up <- list()
genes_down <- list()
genes_sig <- list()
p_thresh = 0.05
for (i in c("rmd5d", "stb2d", "sin3d")){
  dds_res_dfs[[i]] <- run_deseq(count_df_deseq, treat_info,
                                c("WT", i),
                                c("WT", i))
  gene_dfs[[i]] <- make_gene_df(dds_res_dfs[[i]])
  genes_up[[i]] <- gene_dfs[[i]] %>%
    filter(padj < p_thresh,
           log2FoldChange > 0) %>%
    pull(var = "GeneID")
  genes_down[[i]] <- gene_dfs[[i]] %>%
    filter(padj < p_thresh,
           log2FoldChange < 0) %>%
    pull(var = "GeneID")
  genes_sig[[i]] <- gene_dfs[[i]] %>%
    filter(padj < p_thresh) %>%
    pull(var = "GeneID")
}
genos <- c("rmd5Δ", "stb2Δ", "sin3Δ")

gene_df_stb2_exp2 <- dds_res_dfs[["stb2d"]]
gene_df_stb2_exp1 <- make_gene_df(results(dds_full_exp1))

gene_df_stb2_exp2 %>%
  as.data.frame() %>%
  view()

gene_df_stb2_exp1 %>%
  as.data.frame() %>%
  dplyr::rename(lfc_exp1 = log2FoldChange) %>%
  left_join(gene_df_stb2_exp2 %>%
              as.data.frame() %>%
              rownames_to_column(var = "GeneID") %>%
              dplyr::rename(lfc_exp2 = log2FoldChange),
            by = "GeneID") %>%
  mutate(is_STB2 = ifelse(GeneID == "g7646", "yes", "no")) %>%
  ggplot(aes(x = lfc_exp1, y = lfc_exp2)) +
  geom_point(aes(color = is_STB2), alpha = 0.1) +
  scale_color_manual(breaks = c("yes", "no"),
                       values = c("red", "black")) +
  labs(x = "Log2FC Exp. 1",
       y = "Log2FC Exp. 2") +
  theme(legend.position = "none")-> g
g
ggsave("../figs/2026_08_17_stb2_exp1_exp2_corr.png", g, width = 6, height = 5)

gene_df_stb2_exp1 %>%
  as.data.frame() %>%
  dplyr::rename(lfc_exp1 = log2FoldChange)

gene_dfs[["rmd5d"]] %>%
  ggplot(aes(x = padj)) + 
  geom_histogram()

ggVennDiagram(genes_up,
              category.names = genos) +
  scale_fill_gradient(low="grey90",high = "blue") -> g_up

ggVennDiagram(genes_up[1:2],
              category.names = genos[1:2]) +
  scale_fill_gradient(low="grey90",high = "blue") +
  labs(fill = "count\nDEGs\nup")-> g_up_rmdstb
g_up_rmdstb

ggVennDiagram(genes_down,
              category.names = genos) +
  scale_fill_gradient(low="grey90",high = "red") -> g_down

ggVennDiagram(genes_down[1:2],
              category.names = genos[1:2]) +
  scale_fill_gradient(low="grey90",high = "red") +
  labs(fill = "count\nDEGs\ndown")-> g_dwn_rmdstb
g_dwn_rmdstb

ggVennDiagram(genes_sig,
              category.names = genos) +
  scale_fill_gradient(low="grey90",high = "magenta") -> g_all


ggsave("../figs/venn_genes_up.svg", g_up, width = 8, height = 6)
ggsave("../figs/venn_genes_down.svg", g_down, width = 8, height = 6)
ggsave("../figs/venn_genes_all.svg", g_all, width = 8, height = 6)
#
gene_dfs[["rmd5d"]] %>%
  dplyr::rename(rmd5d_lfc = log2FoldChange,
                rmd5d_padj = padj) %>%
  left_join(gene_dfs[["stb2d"]] %>%
              dplyr::rename(stb2d_lfc = log2FoldChange,
                            stb2d_padj = padj), by = "GeneID") %>%
  left_join(gene_dfs[["sin3d"]] %>%
              dplyr::rename(sin3d_lfc = log2FoldChange,
                            sin3d_padj = padj), by = "GeneID") -> gene_corr_df

m0 <- lm(sin3d_lfc ~ stb2d_lfc,
         data = gene_corr_df)
sum_m0 <- summary(m0)
sum_m0

m1 <- lm(rmd5d_lfc ~ stb2d_lfc,
         data = gene_corr_df)
sum_m1 <- summary(m1)
sum_m1
gene_corr_df %>%
  ggplot(aes(x = stb2d_lfc, y = sin3d_lfc)) +
  geom_point(alpha = 0.1) +
  # geom_density_2d() + 
  geom_hline(yintercept = c(-1, 1), lty = 2) +
  geom_vline(xintercept = c(-1, 1), lty = 2) +
  geom_smooth(method = "lm") #+
  # annotate(geom = "text", x = -5, y = 3,
  #          label = paste("R^2 =", ""))
  
gene_corr_df %>%
  ggplot(aes(x = stb2d_lfc, y = rmd5d_lfc)) +
  geom_point(alpha = 0.1) +
  # geom_density_2d() + 
  geom_hline(yintercept = c(-1, 1), lty = 2) +
  geom_vline(xintercept = c(-1, 1), lty = 2) +
  geom_smooth(method = "lm")


  ggplot(aes(x = sin3d_lfc, y = rmd5d_lfc)) +
  geom_point(alpha = 0.1) +
  # geom_density_2d() + 
  geom_hline(yintercept = c(-1, 1), lty = 2) +
  geom_vline(xintercept = c(-1, 1), lty = 2) +
  geom_smooth(method = "lm")

gene_corr_df %>%
  left_join(gene_to_gene, by = "GeneID") %>%
  mutate(across(c(GeneID, product, NBB_id, Scer_name, Scer_eval), ~ ifelse(is.na(.x), "NA", .x))) %>%
  mutate(GeneInfo = str_c("GeneID: ", GeneID,
                          "\nProduct: ", product,
                          "\nNBB7.2.1 ID: ", NBB_id,
                          "\nScer name: ", Scer_name,
                          "\nScer evalue: ", Scer_eval),
         significance = case_when((rmd5d_padj < 0.05) & (stb2d_padj < 0.05) ~ "Both significant",
                                  (rmd5d_padj < 0.05) ~ "rmd5Δ only",
                                  (stb2d_padj < 0.05) ~ "stb2Δ only",
                                  .default = "Neither")) %>%
  filter(significance != "Neither") %>%
  plot_ly() %>%
  add_trace(type = "scatter", x = ~stb2d_lfc, y = ~rmd5d_lfc,
            hovertext = ~GeneInfo, color = ~significance) -> g
g

gene_corr_df %>%
  left_join(gene_to_gene, by = "GeneID") %>%
  mutate(across(c(GeneID, product, NBB_id, Scer_name, Scer_eval), ~ ifelse(is.na(.x), "NA", .x))) %>%
  mutate(GeneInfo = str_c("GeneID: ", GeneID,
                          "\nProduct: ", product,
                          "\nNBB7.2.1 ID: ", NBB_id,
                          "\nScer name: ", Scer_name,
                          "\nScer evalue: ", Scer_eval),
         significance = case_when((sin3d_padj < 0.05) & (abs(sin3d_lfc) > 1) ~ "LFC & P-value",
                                  (abs(sin3d_lfc) > 1) ~ "LFC only",
                                  (sin3d_padj < 0.05) ~ "Significant only",
                                  .default = "Neither")) %>%
  # filter(significance != "Neither") %>%
  plot_ly() %>%
  add_trace(type = "scatter", y = ~-log10(sin3d_padj), x = ~sin3d_lfc,
            hovertext = ~GeneInfo, color = ~significance) -> g
g
gene_corr_df %>%
  ggplot(aes(x = rmd5d_lfc, y = -log10(rmd5d_padj))) +
  geom_point() +
  geom_vline(xintercept = c(-1, 1), lty = 2) +
  geom_hline(yintercept = c(-log10(0.05)), lty = 2)

gene_corr_df %>%
  ggplot(aes(x = stb2d_lfc, y = -log10(stb2d_padj))) +
  geom_point() +
  geom_vline(xintercept = c(-1, 1), lty = 2) +
  geom_hline(yintercept = c(-log10(0.05)), lty = 2)

gene_corr_df %>%
  ggplot(aes(x = sin3d_lfc, y = -log10(sin3d_padj))) +
  geom_point() +
  geom_vline(xintercept = c(-1, 1), lty = 2) +
  geom_hline(yintercept = c(-log10(0.05)), lty = 2)

gene_dfs[["rmd5d"]] %>%
  left_join(gene_to_gene, by = "GeneID") %>%
  arrange(padj, log2FoldChange) %>%
  view()
### Volcano plots

gene_dfs[["rmd5d"]] %>%
  mutate(class = case_when(padj <= 0.05 & abs(log2FoldChange) >= 1 ~ "P-value & Log2FC",
                           padj <= 0.05 ~ "P-value only",
                           abs(log2FoldChange) >= 1 ~ "Log2FC only",
                           .default = "NS")) %>%
  ggplot(aes(x = log2FoldChange, y = -log10(padj), color = class)) +
  geom_point(alpha = 0.4) +
  labs(x = "Log2 fold change (rmd5Δ vs WT)",
       y = "-Log10(Padjusted)",
       color = "Significance") +
  # geom_text_repel(aes(label = name_to_use), max.overlaps = 100,
  #                 size = 2, nudge_y = 5) +
  geom_hline(yintercept = -log10(0.05), lty = 2) +
  geom_vline(xintercept = c(-1, 1), lty = 2) -> g
g
ggsave("../figs/volcano_plot_rmd5d_v_WT.svg", g, width = 8, height = 6)
ggsave("../figs/volcano_plot_rmd5d_v_WT.png", g, width = 8, height = 6)

gene_dfs[["stb2d"]] %>%
  mutate(class = case_when(padj <= 0.05 & abs(log2FoldChange) >= 1 ~ "P-value & Log2FC",
                           padj <= 0.05 ~ "P-value only",
                           abs(log2FoldChange) >= 1 ~ "Log2FC only",
                           .default = "NS")) %>%
  ggplot(aes(x = log2FoldChange, y = -log10(padj), color = class)) +
  geom_point(alpha = 0.4) +
  labs(x = "Log2 fold change (stb2Δ vs WT)",
       y = "-Log10(Padjusted)",
       color = "Significance") +
  # geom_text_repel(aes(label = name_to_use), max.overlaps = 100,
  #                 size = 2, nudge_y = 5) +
  geom_hline(yintercept = -log10(0.05), lty = 2) +
  geom_vline(xintercept = c(-1, 1), lty = 2) -> g
g
ggsave("../figs/volcano_plot_stb2d_v_WT.svg", g, width = 8, height = 6)
ggsave("../figs/volcano_plot_stb2d_v_WT.png", g, width = 8, height = 6)

gene_dfs[["sin3d"]] %>%
  mutate(class = case_when(padj <= 0.05 & abs(log2FoldChange) >= 1 ~ "P-value & Log2FC",
                           padj <= 0.05 ~ "P-value only",
                           abs(log2FoldChange) >= 1 ~ "Log2FC only",
                           .default = "NS")) %>%
  ggplot(aes(x = log2FoldChange, y = -log10(padj), color = class)) +
  geom_point(alpha = 0.4) +
  labs(x = "Log2 fold change (sin3Δ vs WT)",
       y = "-Log10(Padjusted)",
       color = "Significance") +
  # geom_text_repel(aes(label = name_to_use), max.overlaps = 100,
  #                 size = 2, nudge_y = 5) +
  geom_hline(yintercept = -log10(0.05), lty = 2) +
  geom_vline(xintercept = c(-1, 1), lty = 2) -> g
g
ggsave("../figs/volcano_plot_sin3d_v_WT.svg", g, width = 8, height = 6)
ggsave("../figs/volcano_plot_sin3d_v_WT.png", g, width = 8, height = 6)

gene_dfs[["sin3d"]] %>%
  filter(padj < 0.05) %>%
  left_join(gene_to_gene, by = "GeneID") %>%
  left_join(gene_to_gene_E150, by = "GeneID") %>%
  view()

### Individual GO term enrichment
GO_from_vec <- function(sig_genes, all_genes, ont, geneID2GO_IPS, n = 20){
  geneList <- factor(as.integer(all_genes %in% sig_genes))
  names(geneList) <- all_genes
  
  GOdata <- new("topGOdata", ontology = ont, allGenes = geneList,
                annot = annFUN.gene2GO, gene2GO = geneID2GO_IPS)
  resultFisher <- runTest(GOdata, algorithm = "classic", statistic = "fisher")
  # n=20
  GenTable(GOdata, classicFisher = resultFisher, topNodes = n, numChar = 100) %>%
    mutate(pval = as.numeric(classicFisher),
           GO.ID_term = paste0(Term, " (", GO.ID, ")")) %>%
    arrange(-pval) %>%
    # tibble()
    mutate(GO.ID_term = factor(GO.ID_term, levels = GO.ID_term)) %>%
    return()
}
GO_enrich_IPS <- function(result, ont, treat_name, n = 20, both = F) {
  gene_vec <- result$GeneID
  
  result %>%
    filter(padj < 0.05,
           dir == "up") %>%
    pull(var = "GeneID") -> sig_gene_list_up
  
  result %>%
    filter(padj < 0.05,
           dir == "down") %>%
    pull(var = "GeneID") -> sig_gene_list_dwn
  
  GO_from_vec(sig_gene_list_up, gene_vec, ont, geneID2GO_IPS, n = n) %>%
    mutate(Direction = "up")-> out_up
  GO_from_vec(sig_gene_list_dwn, gene_vec, ont, geneID2GO_IPS, n = n) %>%
    mutate(Direction = "down")-> out_dwn
  if (both) {
    result %>%
      filter(padj < 0.05) %>%
      pull(var = "GeneID") -> sig_gene_list
    GO_from_vec(sig_gene_list, gene_vec, ont, geneID2GO_IPS, n = n) %>%
      mutate(Direction = "both") -> out_both
    return(rbind(out_both, out_up, out_dwn))
  } else {
    return(rbind(out_up, out_dwn))
  }
}
GO_enrich_plot <- function(enrich_df, ont){
  enrich_df %>% 
    filter(Direction != "both") %>%
    arrange(-pval) %>%
    mutate(GO.ID_term = factor(GO.ID_term, levels = unique(GO.ID_term)),
           Term = factor(Term, levels = unique(Term))) %>%
    ggplot(aes(x = log10(pval), y = Term, size = Significant, color = Direction)) +
    geom_point() +
    theme(axis.text.x = element_text(angle = -30, hjust = 0, vjust = 0.5)) +
    scale_x_reverse() +
    scale_y_discrete(labels = label_wrap_gen(width = 40)) +
    facet_wrap(~Direction, scales = "free_y") +
    labs(x = "Log10 p-value",
         y = "GO Term",
         size = "Number of\ngenes",
         title = ont) %>%
    return()
}

C <- 0.45

gene_dfs[["stb2d"]] %>%
  GO_enrich_IPS("BP", "stb2Δ") %>%
  GO_enrich_plot("Biological Process - InterProScan") -> g
g
ggsave("../figs/GO_enrich_BP_IPS_STB2d_facet.svg", g, width = 26.66*C, height = 15*C)

gene_dfs[["rmd5d"]] %>%
  GO_enrich_IPS("BP", "rmd5Δ") %>%
  GO_enrich_plot("Biological Process - InterProScan") -> g
# g
ggsave("../figs/GO_enrich_BP_IPS_RMD5d_facet.svg", g, width = 26.66*C, height = 15*C)

gene_dfs[["sin3d"]] %>%
  GO_enrich_IPS("BP", "sin3Δ") %>%
  GO_enrich_plot("Biological Process - InterProScan") -> g
# g
ggsave("../figs/GO_enrich_BP_IPS_SIN3d_facet.svg", g, width = 26.66*C, height = 15*C)

res_exp_effect %>%
  make_gene_df() %>%
  GO_enrich_IPS("BP", "Exp2") %>%
  GO_enrich_plot("Biological Process - InterProScan") -> g
g
ggsave("../figs/GO_enrich_BP_IPS_Exp1_v_2_facet.svg", g, width = 26.66*C, height = 15*C)


genes_stb2_rmd5 <- list()


c(genes_up[c("stb2d", "rmd5d")], genes_down[c("stb2d", "rmd5d")]) %>%
  names()

koala %>%
  filter(keggID == "K06067")

intersect(genes_up[["rmd5d"]],
          genes_down[["stb2d"]])

ggVennDiagram(c(genes_up[c("stb2d", "rmd5d", "sin3d")],
                genes_down[c("stb2d", "rmd5d", "sin3d")]),
              category.names = c("stb2Δ up", "rmd5Δ up", "sin3Δ up",
                                "stb2Δ down", "rmd5Δ down", "sin3Δ down")) +
  scale_fill_gradient(low="grey90",high = "blue") -> g
g

genes <- factor(rep(c("0", "1"),
                length = length(gene_dfs[["stb2d"]]$GeneID)))
names(genes) <- gene_dfs[["stb2d"]]$GeneID

GOdata <- new("topGOdata", ontology = "BP",
              allGenes = genes,
              annot = annFUN.gene2GO, gene2GO = geneID2GO_IPS)

genesInTerm(GOdata, whichGO = "GO:1901566")
#KEGG
for (gene in c("stb2d", "rmd5d", "sin3d")){
  koala %>%
    filter(geneID %in% genes_up[[gene]],
           !is.na(keggID)) %>%
    dplyr::select(geneID, keggID) %>%
    write_delim(paste0("../data/sequences/kegg_up_", gene,".txt"),
                col_names = F, delim = "\t")
  koala %>%
    filter(geneID %in% genes_down[[gene]],
           !is.na(keggID)) %>%
    dplyr::select(geneID, keggID) %>%
    write_delim(paste0("../data/sequences/kegg_down_", gene,".txt"),
                col_names = F, delim = "\t")
  
}


### GO enrichment between combos
intersect(genes_up[["rmd5d"]], genes_up[["stb2d"]]) -> up_both
intersect(genes_down[["rmd5d"]], genes_down[["stb2d"]]) -> down_both

class(up_both)
GO_from_vec(up_both, gene_dfs[["stb2d"]]$GeneID, "BP", geneID2GO_IPS) %>%
  mutate(Direction = "Up in both") -> out_up_both
GO_from_vec(down_both, gene_dfs[["stb2d"]]$GeneID, "BP", geneID2GO_IPS) %>%
  mutate(Direction = "Down in both")-> out_down_both
rbind(out_up_both, out_down_both) %>%
  GO_enrich_plot("Biological Process - InterProScan") -> g
g
ggsave("../figs/GO_enrich_RMD5_STB2_BP_IPS_Exp2_facet.svg", g, width = 26.66*C, height = 15*C)

out_up_both

geneList <- factor(as.integer(gene_dfs[["stb2d"]]$GeneID %in% up_both))
names(geneList) <- gene_dfs[["stb2d"]]$GeneID

GOdata <- new("topGOdata", ontology = "BP", allGenes = geneList,
              annot = annFUN.gene2GO, gene2GO = geneID2GO_IPS)

ips_data %>% 
  filter(GeneID %in% genesInTerm(GOdata, whichGO = "GO:0071423")[[1]]) %>%
  view() #malate transmembrane transport
ips_data %>% 
  filter(GeneID %in% genesInTerm(GOdata, whichGO = "GO:0044282")[[1]]) %>%
  view() #small molecule catabolic process
heterochro_genes <- c()
for (i in names(geneID2GO_IPS)){
  if ("GO:0031507" %in% geneID2GO_IPS[[i]]) {
    heterochro_genes <- c(heterochro_genes, i)
  }
}
heterochro_genes
heterochro_genes %in% gene_lists[[i]]
geneID2GO_IPS[[i]]
i
### Location bias
gtf <- read_delim("../data/metadata/JL1058_v3_BRAKER.gtf",
                  col_names = c("chrom", "source", "locus_type", "start", "end", "score", "strand", "frame", "id")) %>%
  filter(locus_type == "gene")
gtf %>%
  filter(id %in% genes_up[["rmd5d"]]) -> gtf_up_rmd5
gtf %>%
  filter(id %in% genes_up[["stb2d"]]) -> gtf_up_stb2
gtf %>%
  filter(id %in% genes_up[["sin3d"]]) -> gtf_up_sin3

gtf %>%
  filter(id %in% genes_down[["rmd5d"]]) -> gtf_down_rmd5
gtf %>%
  filter(id %in% genes_down[["stb2d"]]) -> gtf_down_stb2
gtf %>%
  filter(id %in% genes_down[["sin3d"]]) -> gtf_down_sin3

gtf_up_rmd5 %>%
  write.table("../data/sequences/up_in_dRMD5.gtf", sep = "\t", col.names = F, row.names = F, quote = F)
gtf_up_stb2 %>%
  write.table("../data/sequences/up_in_dSTB2.gtf", sep = "\t", col.names = F, row.names = F, quote = F)
gtf_up_sin3 %>%
  write.table("../data/sequences/up_in_dSIN3.gtf", sep = "\t", col.names = F, row.names = F, quote = F)

gtf_down_rmd5 %>%
  write.table("../data/sequences/down_in_dRMD5.gtf", sep = "\t", col.names = F, row.names = F, quote = F)
gtf_down_stb2 %>%
  write.table("../data/sequences/down_in_dSTB2.gtf", sep = "\t", col.names = F, row.names = F, quote = F)
gtf_down_sin3 %>%
  write.table("../data/sequences/down_in_dSIN3.gtf", sep = "\t", col.names = F, row.names = F, quote = F)
gene_corr_df %>%
  left_join(gtf %>%
              dplyr::rename(GeneID = id),
            by = "GeneID") %>%
  mutate(highlight = ifelse(chrom == "contig_13", "contig_13", "other")) %>%
  ggplot(aes(x = stb2d_lfc, y = rmd5d_lfc, color = highlight)) +
  scale_color_manual(breaks = c("contig_13", "other"),
                     values = c("red", "black")) +
  geom_point(alpha = 0.1) -> g
g

### Positions

contigs_JL1058 <- read_delim("../data/metadata/JL1058_v3_RM.fasta.fai",
                             col_names = c("chrom", "length"))
contigs_JL1058

telomeres_JL1058 <- read_delim("../../../Microbial_traits/Aureobasidium/Genome_seqs/JL1058_v3_telomere_pos.txt") %>%
  pivot_longer(cols = `5' telomere`:`3' telomere`,
               names_to = "side",
               values_to = "present") %>%
  filter(present == "Yes") %>%
  left_join(contigs_JL1058, by = "chrom") %>%
  mutate(position = case_when(side == "3' telomere" ~ length,
                              .default = 0))
gtf_up_stb2 %>%
  mutate(dir = "Up in stb2Δ") %>%
  rbind(gtf_up_sin3 %>%
          mutate(dir = "Up in sin3Δ")) %>%
  mutate(center = (start-end)/2 + start) %>%
  ggplot() +
  geom_point(aes(y = center, x = chrom, color = dir),
             alpha = 0.3, shape = 16,
             position = position_dodge(width = 0.4)) +
  geom_linerange(data = contigs_JL1058,
                 aes(x = chrom, ymin = 0, ymax = length)) +
  geom_point(data = telomeres_JL1058,
             aes(y = position, x = chrom), color = "black", shape = 15) +
  scale_x_discrete(limits = contigs_JL1058$chrom[rev(order(contigs_JL1058$length))],
                   labels = str_remove(contigs_JL1058$chrom[rev(order(contigs_JL1058$length))],
                                       "contig_[0]{0,1}")) +
  scale_color_manual(breaks = c("Up in stb2Δ", "Up in sin3Δ"),
                     values = c("blue", "red")) +
  labs(y = "Position (bp)",
       x = "Contig",
       color = "Direction") +
  theme_minimal() +
  theme(panel.grid = element_blank())-> g_JL1058_comb
g_JL1058_comb

ggsave("../figs/DEGs_comb_positions_JL1058.svg",
       g_JL1058_comb, width = 6, height = 4)

counts_table_exp2
counts_table_exp2 %>%
  as.data.frame() %>%
  rownames_to_column(var = "id") %>%
  left_join(gtf %>% dplyr::select(id, chrom),
            by = "id") %>%
  pivot_longer(cols = starts_with("FFJWF8"),
               names_to = "sample",
               values_to = "norm_count") %>%
  mutate(genotype = str_extract(sample, "WT|stb2d|sin3d|rmd5d"),
         chrom = str_remove(chrom, "contig_[0]{0,1}")) %>%
  group_by(chrom, id, genotype) %>%
  summarize(mean_norm_count = mean(norm_count))-> mean_reads_per_gene

mean_reads_per_gene %>%
  ggplot(aes(x = factor(chrom, levels = as.character(1:13)), y = mean_norm_count, color = genotype, fill = genotype)) +
  geom_violin(alpha = 0.1) +
  geom_point(position = position_jitterdodge(jitter.width = 0.2),
             alpha = 0.2) +
  scale_y_log10() +
  scale_color_manual(breaks = c("WT", "rmd5d", "stb2d", "sin3d"),
                     labels = c("WT", "rmd5Δ", "stb2Δ", "sin3Δ"),
                     values = c("blue", "red", "magenta", "yellow"),
                     ) +
  scale_fill_manual(breaks = c("WT", "rmd5d", "stb2d", "sin3d"),
                    labels = c("WT", "rmd5Δ", "stb2Δ", "sin3Δ"),
                    values = c("blue", "red", "magenta", "yellow"),
                    ) +
  labs(x = "Contig", y = "Mean normalized read count",
       fill = "Genotype", color = "Genotype") -> g
g
ggsave("../figs/norm_read_counts_by_chrom_by_geno.svg", g, width = 6, height = 4)
ggsave("../figs/norm_read_counts_by_chrom_by_geno.png", g, width = 10, height = 4)
# Chrom 13 only, both experiments

counts_table_exp2 %>%
  as.data.frame() %>%
  rownames_to_column(var = "id") %>%
  left_join(gtf %>% dplyr::select(id, chrom),
            by = "id") %>%
  filter(chrom == "contig_13") %>%
  pivot_longer(cols = starts_with("FFJWF8"),
               names_to = "sample",
               values_to = "norm_count") %>%
  mutate(genotype = str_extract(sample, "WT|stb2d|sin3d|rmd5d"),
         chrom = str_remove(chrom, "contig_[0]{0,1}"),
         group = str_c(genotype, "-Exp2"), 
         exp = "Experiment 2") %>%
  group_by(chrom, id, group, exp, genotype) %>%
  summarize(mean_norm_count = mean(norm_count))-> mean_reads_chr13_exp2

counts_table_exp1 %>%
  as.data.frame() %>%
  rownames_to_column(var = "id") %>%
  left_join(gtf %>% dplyr::select(id, chrom),
            by = "id") %>%
  filter(chrom == "contig_13") %>%
  pivot_longer(cols = starts_with("WN6FWX"),
               names_to = "sample",
               values_to = "norm_count") %>%
  mutate(genotype = case_when(str_detect(sample, "WT") ~ "WT",
                              .default = "stb2d"),
         chrom = str_remove(chrom, "contig_[0]{0,1}"),
         group = str_c(genotype, "-Exp1"),
         exp = "Experiment 1") %>%
  group_by(chrom, id, group, exp, genotype) %>%
  summarize(mean_norm_count = mean(norm_count))-> mean_reads_chr13_exp1

rbind(mean_reads_chr13_exp1,
      mean_reads_chr13_exp2) %>%
  ggplot(aes(x = genotype, y = mean_norm_count)) +
  facet_wrap(~exp, scales = "free_x", nrow = 1) +
  geom_violin() +
  geom_boxplot(outliers = F) +
  geom_point(alpha = 0.2,
             position = position_jitter(width = 0.1)) +
  scale_y_log10() +
  labs(x = "Genotype",
       y = "Norm. reads")-> g
g

ggsave("../figs/norm_counts_chr13_exps12.svg", g, width = 7, height = 5)

rbind(mean_reads_chr13_exp1,
      mean_reads_chr13_exp2) %>%
  filter(mean_norm_count == 0) %>%
  group_by(genotype, exp) %>%
  summarize(num_zeroes = n()) %>%
  ggplot(aes(x = genotype, y = num_zeroes)) +
  facet_wrap(~exp, scales = "free_x", nrow = 1) +
  geom_col() -> g
g

ggsave("../figs/norm_counts_chr13_exps12.svg", g, width = 7, height = 5)
