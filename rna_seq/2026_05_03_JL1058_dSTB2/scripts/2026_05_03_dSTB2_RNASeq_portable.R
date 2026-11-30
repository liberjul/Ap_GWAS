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
dds_data = DESeqDataSetFromMatrix(countData = count_df_deseq,
                                  colData = treat_info,
                                  design = ~ Genotype)
dds_full <- DESeq(dds_data)

run_deseq <- function(count_df_deseq, treat_info, col_prefs, treats, alpha = 0.05, return_dds=F){
  sub_counts <- count_df_deseq %>%
    dplyr::select(starts_with(col_prefs))
  sub_treat <- treat_info %>%
    filter(Treatment %in% treats) %>%
    mutate(Treatment = factor(Treatment, levels = treats))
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
# For volcano plots
resultsNames(dds_full)
res <- results(dds_full, name = resultsNames(dds_full)[2], alpha = 0.05)
summary(res)
res %>%
  data.frame()-> res_df
view(res_df %>%
       rownames_to_column(var = "GeneID"))

res_df %>%
  filter(padj < 0.05,
         log2FoldChange > 1) %>%
  rownames_to_column(var = "GeneID") %>%
  pull(var = "GeneID") -> sig_gene_list_up
# print(sig_gene_list_up)
length(sig_gene_list_up)

res_df %>%
  filter(padj < 0.05,
         log2FoldChange < -1) %>%
  rownames_to_column(var = "GeneID") %>%
  pull(var = "GeneID") -> sig_gene_list_dwn
length(sig_gene_list_dwn)

res_df %>%
  filter(padj < 0.05,
         abs(log2FoldChange) > 1) %>%
  rownames_to_column(var = "GeneID") %>%
  pull(var = "GeneID") -> sig_gene_list

count_df_deseq %>%
  rownames_to_column(var = "GeneID") %>%
  pivot_longer(cols = starts_with("WN"),
               values_to = "count",
               names_to = "sample") %>%
  mutate(treatment = str_extract(sample, "WT|dSTB2")) %>%
  group_by(GeneID, treatment) %>%
  summarize(total = sum(count),
            sd = sd(count)) %>%
  pivot_wider(id_cols = GeneID,
              names_from = treatment, 
              values_from = c(total, sd)) %>%
  mutate(prop_dSTB2 = total_dSTB2/(total_dSTB2+total_WT)) -> table_summary
view(table_summary %>%
       arrange(-prop_dSTB2, -total_dSTB2))

### Loook for individual genes
# Check gene_to_gene
view(gene_to_gene)

#STB2
genes_to_plot <- list("g7195" = "STB2",
                      "g7194" = "RMD5",
                      "g4908" = "AAD14",
                      "g6684" = "AAT2",
                      "g4892" = "CUZ1",
                      "g4876" = "putative_TF",
                      "g6727" = "putative_TF",
                      "g6744" = "putative_TF",
                      "g8195" = "putative_TF",
                      "g6734" = "putative_integrase",
                      "g6731" = "putative_RT",
                      "g6733" = "putative_retroviral_ZF",
                      "g6735" = "putative_gag-polypeptide",
                      "g6740" = "putative_Homing_EN",
                      "g6745" = "",
                      "g6748" = "putative_RT",
                      "g4831" = "putative_RT",
                      "g4829" = "putative_integrase",
                      "g4830" = "putative_retroviral_ZF",
                      "g4832" = "putative_RNaseH",
                      "g8572" = "beta-1,4-xylanase",
                      "g4875" = "S-(hydroxymethyl)glutathione synthase",
                      "g4913" = "putative_BZIP_TF")
for (i in names(genes_to_plot)){
  plotCounts(dds_full, gene=i, intgroup = "Genotype", returnData = T)%>%
    ggplot(aes(x = Genotype, y = count, color = Genotype)) +
    geom_boxplot() +
    geom_point() +
    theme(legend.position = "none") +
    scale_y_log10()+
    labs(y = "Read Count",
         title = paste(i, genes_to_plot[[i]], sep = "/")) -> g
  g
  ggsave(paste("../figs/2026_05_03_dSTB2", i, genes_to_plot[[i]], "boxplot.svg", sep = "_"),
         g, width = 3.333, height = 3.75)
}


make_volcano_interactive <- function(res, gene_to_gene){
  data.frame(res) %>%
    mutate(class = case_when(padj <= 0.05 & abs(log2FoldChange) >= 1 ~ "P-value & Log2FC",
                             padj <= 0.05 ~ "P-value only",
                             abs(log2FoldChange) >= 1 ~ "Log2FC only",
                             .default = "NS"),
           padj = case_when(padj == 0 ~ 10^-310,
                            padj > 0 ~ padj)) %>%
    rownames_to_column(var = "GeneID") -> plot_df
  plot_df %>%
    left_join(gene_to_gene, by = "GeneID") %>%
    mutate(across(c(GeneID, product, NBB_id, Scer_name, Scer_eval), ~ ifelse(is.na(.x), "NA", .x))) %>%
    mutate(GeneInfo = str_c("GeneID: ", GeneID,
                            "\nProduct: ", product,
                            "\nNBB7.2.1 ID: ", NBB_id,
                            "\nScer name: ", Scer_name,
                            "\nScer evalue: ", Scer_eval)) %>%
    plot_ly() %>%
    add_trace(type = "scatter", x = ~log2FoldChange, y = ~-log10(padj),
              hovertext = ~GeneInfo, color = ~class) -> g
  return(g)
}
make_volcano_interactive(res, gene_to_gene) -> g
g
saveWidget(g, file =paste0("../figs/2026_05_31_dSTB2_volcano_int.html"))

data.frame(res) %>%
  mutate(class = case_when(padj <= 0.05 & abs(log2FoldChange) >= 1 ~ "P-value & Log2FC",
                           padj <= 0.05 ~ "P-value only",
                           abs(log2FoldChange) >= 1 ~ "Log2FC only",
                           .default = "NS"),
         padj = case_when(padj == 0 ~ 10^-310,
                          padj > 0 ~ padj)) %>%
  rownames_to_column(var = "GeneID") -> plot_df
plot_df %>%
  left_join(gene_to_gene, by = "GeneID") %>%
  mutate(across(c(GeneID, product, NBB_id, Scer_name, Scer_eval), ~ ifelse(is.na(.x), "NA", .x))) %>%
  mutate(GeneInfo = str_c("GeneID: ", GeneID,
                          "\nProduct: ", product,
                          "\nNBB7.2.1 ID: ", NBB_id,
                          "\nScer name: ", Scer_name,
                          "\nScer evalue: ", Scer_eval),
         name_to_use = case_when(Scer_name == "NA" ~ GeneID,
                                 .default = Scer_name)) %>%
  # view()
  ggplot(aes(x = log2FoldChange, y = -log10(padj), color = class)) +
  geom_point(alpha = 0.4) +
  labs(x = "Log2 fold change (dSTB2 vs WT)",
       y = "-Log10(Padjusted)",
       color = "Significance") +
  # geom_text_repel(aes(label = name_to_use), max.overlaps = 100,
  #                 size = 2, nudge_y = 5) +
  geom_hline(yintercept = -log10(0.05), lty = 2) +
  geom_vline(xintercept = c(-1, 1), lty = 2) -> g
g
ggsave("../figs/volcano_plot_dSTB2_v_WT.svg", g, width = 8, height = 6)
ggsave("../figs/volcano_plot_dSTB2_v_WT.png", g, width = 8, height = 6)

GO_enrich <- function(result, ont, treat_name, n = 20) {
  result %>%
    data.frame() %>%
    filter(padj < 0.05,
           abs(log2FoldChange) > 1) %>%
    rownames_to_column(var = "GeneID") %>%
    pull(var = "GeneID") -> sig_gene_list
  # print(sig_gene_list)
  result %>%
    data.frame() %>%
    filter(padj < 0.05,
           log2FoldChange > 1) %>%
    rownames_to_column(var = "GeneID") %>%
    pull(var = "GeneID") -> sig_gene_list_up
  # print(sig_gene_list_up)
  result %>%
    data.frame() %>%
    filter(padj < 0.05,
           log2FoldChange < -1) %>%
    rownames_to_column(var = "GeneID") %>%
    pull(var = "GeneID") -> sig_gene_list_dwn
  print(sig_gene_list_dwn)
  
  gene_to_gene %>%
    filter(GeneID %in% sig_gene_list) %>%
    pull(var = "NBB_id") %>%
    unique() -> sig_gene_list_NBB
  gene_to_gene %>%
    filter(GeneID %in% sig_gene_list_up) %>%
    pull(var = "NBB_id") %>%
    unique() -> sig_gene_list_NBB_up
  gene_to_gene %>%
    filter(GeneID %in% sig_gene_list_dwn) %>%
    pull(var = "NBB_id") %>%
    unique() -> sig_gene_list_NBB_dwn
  
  geneListAp <- factor(as.integer(unique(gene_to_gene$NBB_id) %in% sig_gene_list_NBB))
  names(geneListAp) <- unique(gene_to_gene$NBB_id)
  
  geneListAp_up <- factor(as.integer(unique(gene_to_gene$NBB_id) %in% sig_gene_list_NBB_up))
  names(geneListAp_up) <- unique(gene_to_gene$NBB_id)
  # print(geneListAp_up)
  
  geneListAp_dwn <- factor(as.integer(unique(gene_to_gene$NBB_id) %in% sig_gene_list_NBB_dwn))
  names(geneListAp_dwn) <- unique(gene_to_gene$NBB_id)
  # print(geneListAp_dwn)
  # summary(geneListAp)
  GOdata <- new("topGOdata", ontology = ont, allGenes = geneListAp,
                annot = annFUN.gene2GO, gene2GO = geneID2GO)
  resultFisher <- runTest(GOdata, algorithm = "classic", statistic = "fisher")
  # n=20
  GenTable(GOdata, classicFisher = resultFisher, topNodes = n, numChar = 100) %>%
    mutate(pval = as.numeric(classicFisher),
           GO.ID_term = paste0(Term, " (", GO.ID, ")")) %>%
    arrange(-pval) %>%
    mutate(GO.ID_term = factor(GO.ID_term, levels = GO.ID_term),
           Direction = "both") -> out_both
  
  GOdata_up <- new("topGOdata", ontology = ont, allGenes = geneListAp_up,
                   annot = annFUN.gene2GO, gene2GO = geneID2GO)
  resultFisher_up <- runTest(GOdata_up, algorithm = "classic", statistic = "fisher")
  # n=20
  GenTable(GOdata_up, classicFisher = resultFisher_up, topNodes = n, numChar = 100) %>%
    mutate(pval = as.numeric(classicFisher),
           GO.ID_term = paste0(Term, " (", GO.ID, ")")) %>%
    arrange(-pval) %>%
    # tibble()
    mutate(GO.ID_term = factor(GO.ID_term, levels = GO.ID_term),
           Direction = paste("up in", treat_name)) -> out_up
  
  
  GOdata_dwn <- new("topGOdata", ontology = ont, allGenes = geneListAp_dwn,
                    annot = annFUN.gene2GO, gene2GO = geneID2GO)
  resultFisher_dwn <- runTest(GOdata_dwn, algorithm = "classic", statistic = "fisher")
  # n=20
  GenTable(GOdata_dwn, classicFisher = resultFisher_dwn, topNodes = n, numChar = 100) %>%
    mutate(pval = as.numeric(classicFisher),
           GO.ID_term = paste0(Term, " (", GO.ID, ")")) %>%
    arrange(-pval) %>%
    mutate(GO.ID_term = factor(GO.ID_term, levels = GO.ID_term),
           Direction = paste("down in", treat_name)) -> out_dwn
  return(rbind(out_both, out_up, out_dwn))
}
GO_enrich_IPS <- function(result, ont, treat_name, n = 20) {
  gene_vec <- rownames(result)
  result %>%
    data.frame() %>%
    filter(padj < 0.05,
           abs(log2FoldChange) > 1) %>%
    rownames_to_column(var = "GeneID") %>%
    pull(var = "GeneID") -> sig_gene_list
  # print(sig_gene_list)
  result %>%
    data.frame() %>%
    filter(padj < 0.05,
           log2FoldChange > 1) %>%
    rownames_to_column(var = "GeneID") %>%
    pull(var = "GeneID") -> sig_gene_list_up
  # print(sig_gene_list_up)
  result %>%
    data.frame() %>%
    filter(padj < 0.05,
           log2FoldChange < -1) %>%
    rownames_to_column(var = "GeneID") %>%
    pull(var = "GeneID") -> sig_gene_list_dwn
  
  geneListAp <- factor(as.integer(gene_vec %in% sig_gene_list))
  names(geneListAp) <- gene_vec
  
  geneListAp_up <- factor(as.integer(gene_vec %in% sig_gene_list_up))
  names(geneListAp_up) <- gene_vec
  # print(geneListAp_up)
  
  geneListAp_dwn <- factor(as.integer(gene_vec %in% sig_gene_list_dwn))
  names(geneListAp_dwn) <- gene_vec
  # print(geneListAp_dwn)
  # summary(geneListAp)
  GOdata <- new("topGOdata", ontology = ont, allGenes = geneListAp,
                annot = annFUN.gene2GO, gene2GO = geneID2GO_IPS)
  resultFisher <- runTest(GOdata, algorithm = "classic", statistic = "fisher")
  # n=20
  GenTable(GOdata, classicFisher = resultFisher, topNodes = n, numChar = 100) %>%
    mutate(pval = as.numeric(classicFisher),
           GO.ID_term = paste0(Term, " (", GO.ID, ")")) %>%
    arrange(-pval) %>%
    # tibble()
    mutate(GO.ID_term = factor(GO.ID_term, levels = GO.ID_term),
           Direction = "both") -> out_both
  
  GOdata_up <- new("topGOdata", ontology = ont, allGenes = geneListAp_up,
                   annot = annFUN.gene2GO, gene2GO = geneID2GO_IPS)
  resultFisher_up <- runTest(GOdata_up, algorithm = "classic", statistic = "fisher")
  # n=20
  GenTable(GOdata_up, classicFisher = resultFisher_up, topNodes = n, numChar = 100) %>%
    mutate(pval = as.numeric(classicFisher),
           GO.ID_term = paste0(Term, " (", GO.ID, ")")) %>%
    arrange(-pval) %>%
    # tibble()
    mutate(GO.ID_term = factor(GO.ID_term, levels = GO.ID_term),
           Direction = paste("up in", treat_name)) -> out_up
  
  
  GOdata_dwn <- new("topGOdata", ontology = ont, allGenes = geneListAp_dwn,
                    annot = annFUN.gene2GO, gene2GO = geneID2GO_IPS)
  resultFisher_dwn <- runTest(GOdata_dwn, algorithm = "classic", statistic = "fisher")
  # n=20
  GenTable(GOdata_dwn, classicFisher = resultFisher_dwn, topNodes = n, numChar = 100) %>%
    mutate(pval = as.numeric(classicFisher),
           GO.ID_term = paste0(Term, " (", GO.ID, ")")) %>%
    arrange(-pval) %>%
    # tibble()
    mutate(GO.ID_term = factor(GO.ID_term, levels = GO.ID_term),
           Direction = paste("down in", treat_name)) -> out_dwn
  return(rbind(out_both, out_up, out_dwn))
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
    scale_y_discrete(labels = label_wrap_gen()) +
    facet_wrap(~Direction, scales = "free_y") +
    labs(x = "Log10 p-value",
         y = "GO Term",
         size = "Number of\ngenes",
         title = ont) %>%
    return()
}

C <- 0.6
res %>%
  GO_enrich_IPS("CC", "delSTB2") -> a
a %>%  
  GO_enrich_plot("Cellular Component") -> g
ggsave("../figs/GO_enrich_CC_IPS_dSTB2_facet.svg", g, width = 10, height = 8)
res %>%
  GO_enrich_IPS("BP", "delSTB2") %>%
  GO_enrich_plot("Biological Process - InterProScan") -> g
ggsave("../figs/GO_enrich_BP_IPS_dSTB2_facet.svg", g, width = 13.33*C, height = 15*C)
res %>%
  GO_enrich_IPS("MF", "delSTB2") %>%
  GO_enrich_plot("Molecular Function") -> g
ggsave("../figs/GO_enrich_MF_IPS_dSTB2_facet.svg", g, width = 10, height = 8)

res %>%
  GO_enrich("CC", "delSTB2") %>%
  GO_enrich_plot("Cellular Component") -> g
ggsave("../figs/GO_enrich_CC_Mycocosm_dSTB2_facet.svg", g, width = 10, height = 8)
res %>%
  GO_enrich("BP", "delSTB2", n=10) %>%
  GO_enrich_plot("Biological Process") -> g
ggsave("../figs/GO_enrich_BP_Mycocosm_dSTB2_facet_n10.svg", g, width = 13.33*C, height = 7.5*C)
res %>%
  GO_enrich_IPS("BP", "delSTB2", n=10) %>%
  GO_enrich_plot("Biological Process") -> g
ggsave("../figs/GO_enrich_BP_IPS_dSTB2_facet_n10.svg", g, width = 16*C, height = 7.5*C)
res %>%
  GO_enrich_IPS("CC", "delSTB2", n=10) %>%
  GO_enrich_plot("Cellular Component") -> g
ggsave("../figs/GO_enrich_CC_IPS_dSTB2_facet_n10.svg", g, width = 16*C, height = 7.5*C)
res %>%
  GO_enrich_IPS("MF", "delSTB2", n=10) %>%
  GO_enrich_plot("Molecular Function") -> g
ggsave("../figs/GO_enrich_MF_IPS_dSTB2_facet_n10.svg", g, width = 16*C, height = 7.5*C)


res %>%
  GO_enrich("BP", "delSTB2", n=20) %>%
  GO_enrich_plot("Biological Process") -> g
ggsave("../figs/GO_enrich_BP_Mycocosm_dSTB2_facet_n20.svg", g, width = 13.33*C, height = 15*C)
res %>%
  GO_enrich("MF", "delSTB2") %>%
  GO_enrich_plot("Molecular Function") -> g
ggsave("../figs/GO_enrich_MF_Mycocosm_dSTB2_facet.svg", g, width = 16*C, height = 15*C)


### KEGG
koala %>%
  filter(geneID %in% sig_gene_list_dwn) %>%
  dplyr::select(geneID, keggID) %>%
  write_delim("../tables/keggID_down_in_dSTB2.txt", delim = "\t", col_names = F)

koala %>%
  filter(geneID %in% sig_gene_list_up) %>%
  dplyr::select(geneID, keggID) %>%
  write_delim("../tables/keggID_up_in_dSTB2.txt", delim = "\t", col_names = F)

koala %>%
  filter(geneID %in% sig_gene_list_dwn,
         keggID %in% c("K14454", "K14455", "K00811", "K00813", "K11358"))
### CATH domains from Alphafold structures
cath_domains <- read_delim("../data/metadata/EXF150_CATH_domains.txt")

cath_domains %>%
  # filter(uniprot_acc %in% uniprot_down) %>%
  left_join(gene_to_gene_E150, by = "uniprot_acc") %>%
  left_join(gene_to_gene, by = "GeneID") %>%
  left_join(res %>%
              data.frame() %>%
              rownames_to_column(var = "GeneID"),
            by = "GeneID") -> cath_w_expression
res %>%
  data.frame() %>%
  rownames_to_column(var = "GeneID") -> res_df

cath_w_expression %>%
  filter(padj < 0.05,
         log2FoldChange > 1) %>%
  write_delim("../tables/CATH_domains_sig_up_in_dSTB2.txt", delim = "\t")

cath_w_expression %>%
  filter(padj < 0.05,
         log2FoldChange < -1) %>%
  write_delim("../tables/CATH_domains_sig_down_in_dSTB2.txt", delim = "\t")

gene_to_gene
### Interproscan
IPS_cols <- c("transcript", "MD5", "length", "source", "accession", "description", "start", "stop", "score", "status", "date", "IP_accession", "IP_description", "GO_terms")
ips_data <- read_delim("../../../Microbial_traits/Aureobasidium/Genome_seqs/JL1058_v3_BRAKER_InterProScan_no_MetaCyc.tsv",
                       col_names = IPS_cols) %>%
  mutate(GeneID = str_split_i(transcript, "\\.t", 1))

unannot_genes <- sig_gene_list[!sig_gene_list %in% gene_to_gene$GeneID]
view(ips_data)

ips_data %>%
  group_by(GeneID) %>%
  summarize(GO_comb = paste0(GO_terms, collapse = "|")) %>%
  mutate(GO_clean = str_remove(str_remove_all(str_replace_all(str_remove_all(GO_comb, "NA|-"), 
                                                   "\\|G", ",G"), 
                                              "\\||"),
                               "^,")) %>%
  dplyr::select(-GO_comb) %>%
  write_delim("../data/metadata/JL1058_v3_from_IPS_geneid2go.map", delim = "\t", col_names = F)

ips_data %>%
  dplyr::group_by(source, accession) %>%
  summarize(count_all = n()) -> term_counts_all
ips_data %>%
  filter(GeneID %in% sig_gene_list_up) %>%
  dplyr::group_by(source, accession) %>%
  summarize(count_up = n()) -> term_counts_up
ips_data %>%
  filter(GeneID %in% sig_gene_list_dwn) %>%
  dplyr::group_by(source, accession) %>%
  summarize(count_down = n()) -> term_counts_down

term_counts_all %>%
  left_join(term_counts_up, by = c("source", "accession")) %>%
  left_join(term_counts_down, by = c("source", "accession")) %>%
  mutate(across(starts_with("count"),  ~ ifelse(is.na(.x), 0, .x)),
         count_not_up = count_all - count_up,
         count_not_down = count_all - count_down)-> ips_count_df
ips_count_df

ips_count_df %>%
  mutate(across(starts_with("count"), ~ .x/sum(.x))) %>%
  dplyr::rename_with(~ str_replace(.x, "count", "prop"), starts_with("count")) %>%
  mutate(log2fold_up = log2(prop_up/prop_not_up),
         log2fold_down = log2(prop_down/prop_not_down))-> ips_prop_df

ips_data %>%
  group_by(source, accession, description) %>%
  summarize(total = n()) -> total_cts

ips_count_df[,3:7] %>%
  as.matrix() %>%
  as.table() -> ips_table
colnames(ips_table)

rownames(ips_table) <- ips_count_df$accession
row_wise_fisher_test(ips_table[,c(2,4)]) -> fisher_res_up
fisher_res_up %>%
  dplyr::rename(accession = group) %>%
  filter(p.adj <= 0.05) %>%
  arrange(p.adj) %>%
  left_join(total_cts, by = "accession") %>%
  left_join(ips_count_df, by = c("source", "accession")) %>%
  write_delim("../tables/IPS_terms_up_in_dSTB2_fisher_sig.txt", delim = "\t")
row_wise_fisher_test(ips_table[,c(3,5)]) -> fisher_res_down
fisher_res_down %>%
  dplyr::rename(accession = group) %>%
  filter(p.adj <= 0.05) %>%
  arrange(p.adj) %>%
  left_join(total_cts, by = "accession") %>%
  left_join(ips_count_df, by = c("source", "accession")) %>%
  write_delim("../tables/IPS_terms_down_in_dSTB2_fisher_sig.txt", delim = "\t")

fisher_res_up %>%
  dplyr::rename(accession = group) %>%
  filter(p <= 0.05) %>%
  left_join(total_cts, by = "accession") %>%
  left_join(ips_count_df, by = c("source", "accession")) %>%
  view()

retro_annots <- c("Retrotransposon gag protein",
                  "Ribonuclease H-like",
                  "Transposon Ty3-G Gag-Pol polyprotein",
                  "RNA polymerase Rpb1 C-terminal repeat",
                  "RNase_HI_RT_Ty1",
                  "Transposon Tf2-6 polyprotein-like Protein",
                  "Retrovirus-related Pol polyprotein from transposon 17.6-like protein",
                  "RNase H-like domain found in reverse transcriptase",
                  "RT_LTR",
                  "Reverse transcriptase (RNA-dependent DNA polymerase)",
                  "Integrase zinc binding domain",
                  "TRANSPOSON TY3-I GAG-POL POLYPROTEIN",
                  "RNase_HI_RT_Ty3",
                  "Retrovirus zinc finger-like domains",
                  "GAG-POL-RELATED RETROTRANSPOSON",
                  "Retrovirus-related Pol polyprotein from transposon gypsy-like Protein",
                  "Integrase catalytic domain profile.",
                  "Retrovirus-related Pol polyprotein from transposon 297-like Protein",
                  "DNA/RNA polymerases",
                  "Reverse transcriptase (RT) catalytic domain profile.",
                  "Integrase core domain",
                  "REVERSE TRANSCRIPTASE",
                  "RT_nLTR_like",
                  "Integrase catalytic domain profile.")

ips_data %>%
  filter(description %in% retro_annots) %>%
  pull(var = "GeneID") -> retro_geneids
retro_geneids
res_df %>%
  filter(GeneID %in% retro_geneids) %>%
  view()

res_df %>%
  mutate(class = case_when(GeneID %in% retro_geneids ~ "LTR-associated",
                           .default = "Other")) %>%
  ggplot(aes(x = class, y = log2FoldChange)) +
  geom_boxplot(outliers = F) +
  geom_point(aes(size = -log10(padj)),
             position = position_jitter(),
             alpha = 0.1) -> g
ggsave("../figs/LTR-associated_genes_l2FC.svg", g, width = 8, height = 6)

#CUZ1
plotCounts(dds_full, gene="g4892", intgroup = "Genotype", returnData = T)%>%
  ggplot(aes(x = Genotype, y = count, color = Genotype)) +
  geom_boxplot() +
  geom_point() +
  theme(legend.position = "none") -> g
g
ggsave("../figs/2026_05_03_dSTB2_g4892_boxplot.svg", g, width = 5, height = 4)
### Kmer bias in promoters
prom_seqs <- read.fasta("../data/sequences/JL1058_ONTpolish_RM_promoters_1kb.fasta", seqtype = "DNA")

names(prom_seqs)
prom_seqs[str_c(sig_gene_list_dwn, "_promoter_1000bp")] -> down_proms
prom_seqs[str_c(sig_gene_list_up, "_promoter_1000bp")] -> up_proms

write.fasta(down_proms,
            names(down_proms),
            nbchar = 1e3,
            file.out = "../data/sequences/down_in_dSTB2_promoters.fasta")
write.fasta(up_proms,
            names(up_proms),
            nbchar = 1e3,
            file.out = "../data/sequences/up_in_dSTB2_promoters.fasta")
#K=5

kmers_all <- read_delim("../data/sequences/JL1058_ONTpolish_RM_promoters_1kb.5.kmers",
                        col_names = c("kmer", "count_all"))
kmers_up <- read_delim("../data/sequences/up_in_dSTB2_promoters.5.kmers",
                        col_names = c("kmer", "count_up")) %>%
  mutate(kmer = toupper(kmer))
kmers_down <- read_delim("../data/sequences/down_in_dSTB2_promoters.5.kmers",
                         col_names = c("kmer", "count_down"))%>%
  mutate(kmer = toupper(kmer))

kmers_all %>%
  left_join(kmers_up, by = "kmer") %>%
  left_join(kmers_down, by = "kmer") %>%
  mutate(count_not_up = count_all - count_up,
         count_not_down = count_all - count_down)-> kmers_df

kmers_df %>%
  mutate(across(starts_with("count"), ~ .x/sum(.x))) %>%
  dplyr::rename_with(~ str_replace(.x, "count", "prop"), starts_with("count")) %>%
  mutate(log2fold_up = log2(prop_up/prop_not_up),
         log2fold_down = log2(prop_down/prop_not_down))-> kmer_df_prop

kmer_df_prop

kmers_df[,2:6] %>%
  as.matrix() %>%
  as.table() -> kmers_table
kmers_table

rownames(kmers_table) <- kmers_df$kmer

kmers_table
row_wise_fisher_test(kmers_table[,c(2,4)]) -> fisher_res_up
fisher_res_up %>%
  dplyr::rename(kmer = group) %>%
  filter(p.adj <= 0.05) %>%
  arrange(p.adj) %>%
  left_join(kmer_df_prop, by = "kmer") %>%
  write_delim("../tables/kmer5_freq_promoter_up_in_dSTB2_fisher_sig.txt", delim = "\t")

row_wise_fisher_test(kmers_table[,c(3,5)]) -> fisher_res_down
fisher_res_down %>%
  dplyr::rename(kmer = group) %>%
  filter(p.adj <= 0.05) %>%
  arrange(p.adj) %>%
  left_join(kmer_df_prop, by = "kmer") %>%
  write_delim("../tables/kmer5_freq_promoter_down_in_dSTB2_fisher_sig.txt", delim = "\t")
# Can we find these motifs in the promoters?
fisher_res_up %>%
  dplyr::rename(kmer = group) %>%
  filter(p.adj <= 0.05) %>%
  pull(var = "kmer") -> sig_up_5mer

hit_counts <- list()
for (i in names(up_proms)){
  temp_res <- list()
  for (kmer in c(sig_up_5mer, "TAGAGTAG")){
    seq <- toupper(paste0(up_proms[[i]], collapse = ""))
    temp_res[[kmer]] <- str_count(seq, kmer, )
  }
  hit_counts[[i]] <- temp_res
}
do.call(rbind.data.frame, hit_counts) -> up_motif_df

up_motif_df
up_motif_df %>%
  pivot_longer(cols = everything(),
               values_to = "counts",
               names_to = "kmer") %>%
  filter(kmer != "TAGAGTAG") %>%
  ggplot(aes(x = counts, fill = kmer)) +
  geom_histogram() +
  facet_wrap(~kmer)

up_motif_df %>%
  pivot_longer(cols = everything(),
               values_to = "counts",
               names_to = "kmer")
view(up_motif_df)
# K = 6
kmers_all <- read_delim("../data/sequences/JL1058_ONTpolish_RM_promoters_1kb.6.kmers",
                        col_names = c("kmer", "count_all"))
kmers_up <- read_delim("../data/sequences/up_in_dSTB2_promoters.6.kmers",
                       col_names = c("kmer", "count_up")) %>%
  mutate(kmer = toupper(kmer))
kmers_down <- read_delim("../data/sequences/down_in_dSTB2_promoters.6.kmers",
                         col_names = c("kmer", "count_down"))%>%
  mutate(kmer = toupper(kmer))

kmers_all %>%
  left_join(kmers_up, by = "kmer") %>%
  left_join(kmers_down, by = "kmer") %>%
  mutate(count_not_up = count_all - count_up,
         count_not_down = count_all - count_down)-> kmers_df

kmers_df %>%
  mutate(across(starts_with("count"), ~ .x/sum(.x))) %>%
  dplyr::rename_with(~ str_replace(.x, "count", "prop"), starts_with("count")) %>%
  mutate(log2fold_up = log2(prop_up/prop_not_up),
         log2fold_down = log2(prop_down/prop_not_down))-> kmer_df_prop

kmer_df_prop

kmers_df[,2:6] %>%
  as.matrix() %>%
  as.table() -> kmers_table
kmers_table

rownames(kmers_table) <- kmers_df$kmer

kmers_table
row_wise_fisher_test(kmers_table[,c(2,4)]) -> fisher_res_up
fisher_res_up %>%
  dplyr::rename(kmer = group) %>%
  filter(p.adj <= 0.05) %>%
  arrange(p.adj) %>%
  left_join(kmer_df_prop, by = "kmer") %>%
  write_delim("../tables/kmer6_freq_promoter_up_in_dSTB2_fisher_sig.txt", delim = "\t")

row_wise_fisher_test(kmers_table[,c(3,5)]) -> fisher_res_down
fisher_res_down %>%
  dplyr::rename(kmer = group) %>%
  filter(p.adj <= 0.05) %>%
  arrange(p.adj) %>%
  left_join(kmer_df_prop, by = "kmer") %>%
  write_delim("../tables/kmer6_freq_promoter_down_in_dSTB2_fisher_sig.txt", delim = "\t")
### Location bias
gtf <- read_delim("../../../Microbial_traits/Aureobasidium/Genome_seqs/JL1058_v3_BRAKER.gtf",
                  col_names = c("chrom", "source", "locus_type", "start", "end", "score", "strand", "frame", "id")) %>%
  filter(locus_type == "gene")
gtf %>%
  filter(id %in% sig_gene_list_up) -> gtf_up
gtf_up %>%
  write.table("../data/sequences/up_in_dSTB2.gtf", sep = "\t", col.names = F, row.names = F, quote = F)
gtf %>%
  filter(id %in% sig_gene_list_dwn) -> gtf_down
gtf_down %>%
  write.table("../data/sequences/dwn_in_dSTB2.gtf", sep = "\t", col.names = F, row.names = F, quote = F)

gtf %>%
  filter(id %in% sig_gene_list_up) %>%
  group_by(chrom) %>%
  summarize(count_up = n()) -> gene_loc_up

gtf %>%
  filter(id %in% sig_gene_list_dwn) %>%
  group_by(chrom) %>%
  summarize(count_dwn = n()) -> gene_loc_dwn

gtf %>%
  group_by(chrom) %>%
  summarize(count_total = n()) %>%
  left_join(gene_loc_up, by = "chrom") %>%
  left_join(gene_loc_dwn, by = "chrom") %>%
  replace_na(list(count_up = 0, count_dwn = 0)) %>%
  mutate(prop_up_by_chrom = count_up/count_total,
         prop_dwn_by_chrom = count_dwn/count_total,
         prop_up_by_up = count_up/sum(count_up),
         prop_down_by_down = count_dwn/sum(count_dwn))-> gene_counts_by_chrom

gene_counts_by_chrom
gene_counts_by_chrom %>%
  write_csv("../tables/DEGs_by_chrom.csv")

sig_gene_list_dwn[sig_gene_list_dwn %in% gtf$id]

gtf %>%
  filter(id %in% retro_geneids) %>%
  write.table("../data/sequences/retrotransposon_elements.gtf", sep = "\t", col.names = F, row.names = F, quote = F)


gtf %>%
  filter(chrom %in% c("contig_13")) %>%
  pull(var = "id") -> cluster_genes

cluster_genes

gene_to_gene %>%
  filter(GeneID %in% cluster_genes) %>%
  pull(var = "NBB_id") %>%
  unique() -> cluster_genes_list_NBB

geneListAp <- factor(as.integer(unique(gene_to_gene$NBB_id) %in% cluster_genes_list_NBB))
names(geneListAp) <- unique(gene_to_gene$NBB_id)
GOdata <- new("topGOdata", ontology = "BP", allGenes = geneListAp,
              annot = annFUN.gene2GO, gene2GO = geneID2GO)
resultFisher <- runTest(GOdata, algorithm = "classic", statistic = "fisher")
# n=20
GenTable(GOdata, classicFisher = resultFisher, topNodes = 20) %>%
  mutate(pval = as.numeric(classicFisher),
         GO.ID_term = paste0(Term, " (", GO.ID, ")")) %>%
  arrange(-pval) %>%
  # tibble()
  mutate(GO.ID_term = factor(GO.ID_term, levels = GO.ID_term)) -> out_clusters

view(out_clusters)
out_clusters %>%
  arrange(-pval) %>%
  mutate(GO.ID_term = factor(GO.ID_term, levels = unique(GO.ID_term))) %>%
  ggplot(aes(x = log10(pval), y = GO.ID_term, size = Significant)) +
  geom_point() +
  theme(axis.text.x = element_text(angle = -30, hjust = 0, vjust = 0.5)) +
  scale_x_reverse() +
  scale_y_discrete(labels = label_wrap_gen()) +
  labs(x = "Log10 p-value",
       y = "GO Term",
       size = "Number of\ngenes",
       title = "Biological Process") -> g
g
ggsave("../figs/GO_enrich_BP_dSTB2_contigs_18-20.svg", g, width = 6, height =10)
### Deeploc2 results
deeploc <- read_csv("../data/metadata/deeploc2_v3_res.csv") %>%
  mutate(GeneID = str_extract(Protein_ID, "^g[0-9]*"))
deeploc

make_volcano_interactive_loc <- function(res, gene_to_gene, deeploc){
  data.frame(res) %>%
    mutate(class = case_when(padj <= 0.05 & abs(log2FoldChange) >= 1 ~ "P-value & Log2FC",
                             padj <= 0.05 ~ "P-value only",
                             abs(log2FoldChange) >= 1 ~ "Log2FC only",
                             .default = "NS"),
           padj = case_when(padj == 0 ~ 10^-310,
                            padj > 0 ~ padj)) %>%
    rownames_to_column(var = "GeneID") -> plot_df
  plot_df %>%
    left_join(gene_to_gene, by = "GeneID") %>%
    left_join(deeploc, by = "GeneID") %>%
    mutate(across(c(GeneID, product, NBB_id, Scer_name, Scer_eval, Localizations), ~ ifelse(is.na(.x), "NA", .x))) %>%
    mutate(GeneInfo = str_c("GeneID: ", GeneID,
                            "\nProduct: ", product,
                            "\nNBB7.2.1 ID: ", NBB_id,
                            "\nScer name: ", Scer_name,
                            "\nScer evalue: ", Scer_eval,
                            "\nLocalization: ", Localizations)) %>%
    plot_ly() %>%
    add_trace(type = "scatter", x = ~log2FoldChange, y = ~-log10(padj),
              hovertext = ~GeneInfo, color = ~class) -> g
  return(g)
}
make_volcano_interactive_loc(res, gene_to_gene, deeploc) -> g
g
saveWidget(g, file =paste0("../figs/2026_05_25_dSTB2_volcano_int_localization.html"))
### Which isolates have an equivalent contig?
blast_res <- read_delim("../../../Microbial_traits/Aureobasidium/Genome_seqs/contig_13_blastn.out",
                        col_names = c("qseqid", "sseqid", "pident", "length", "mismatch", "gapopen",
                                      "qstart", "qend", "sstart", "send", "evalue", "bitscore"))
blast_res %>%
  # filter(pident > 95) %>%
  mutate(strain = str_split_i(sseqid, "_", 1)) %>%
  group_by(strain) %>%
  summarize(total_len_aligned = sum(length)) %>%
  # ggplot(aes(x = total_len_aligned)) +
  # geom_density() +
  # scale_x_log10()
  arrange(-total_len_aligned) %>%
  view()
snp_pheno_data %>%
  left_join(blast_res %>%
  # filter(pident > 95) %>%
    mutate(strain = str_split_i(sseqid, "_", 1)) %>%
    group_by(strain) %>%
    summarize(total_len_aligned = sum(length)) %>%
    dplyr::rename(IID = strain), by = "IID") %>%
  mutate(group = case_when(is.na(total_len_aligned) ~ "None",
                           total_len_aligned > 1e5  ~ "High",
                           .default = "Low")) %>%
  ggplot(aes(x = total_len_aligned, y = norm_growth_Nsource_nitrate)) +
    # geom_boxplot() +
    geom_point()

# Which parts of the chromosome are most conserved?
out_vec <- vector(mode = "numeric", length = max(blast_res$qend))
for (i in 1:dim(blast_res)[1]){
  # i = 1
  coords <- c(blast_res$qstart[i], blast_res$qend[i])
  start <- min(coords)
  stop <- max(coords)
  out_vec[start:stop] + 1
  out_vec[start:stop] <- out_vec[start:stop] + 1
}
data.frame(count=out_vec) %>%
  rowid_to_column(var = "position") -> blast_counts_df
blast_counts_df %>%
  mutate(window = cut_interval(position, length = 1000)) %>%
  group_by(window) %>%
  summarize(mean_count = mean(count))%>%
  rowid_to_column(var = "rowid") %>%
  mutate(position = 1000*rowid) -> blast_counts_windows
blast_counts_windows 

blast_counts_windows %>%
  plot_ly() %>%
  add_trace(type = "scatter", x = ~position, y = ~mean_count,
            hovertext = ~window) -> g
g

blast_counts_df %>%
  filter(position > 520000,
         position < 560000) %>%
  ggplot(aes(x = position, y = count)) +
  geom_line()

res_df %>%
  rownames_to_column(var = "GeneID") -> res_df_w_names
view(res_df_w_names)

### Uneven distribution across chromosomes:
contigs_JL1058 <- read_delim("../../../Microbial_traits/Aureobasidium/Genome_seqs/JL1058_v3_RM.fasta.fai",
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
gtf_up %>%
  mutate(dir = "Up in stb2Δ") %>%
  rbind(gtf_down %>%
          mutate(dir = "Up in WT")) %>%
  # rbind(gtf %>%
  #         mutate(dir = "all genes")) %>%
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
  scale_color_manual(breaks = c("Up in stb2Δ", "Up in WT"),
                       values = c("blue", "red")) +
  labs(y = "Position (bp)",
       x = "Contig",
       color = "Direction") +
  theme_minimal() +
  theme(panel.grid = element_blank())-> g_JL1058_comb
g_JL1058_comb

ggsave("../figs/DEGs_comb_positions_JL1058.svg", g_JL1058_comb, width = 6, height = 4)

contigs_JL1058 %>%
  arrange("length") %>%
  ggplot() +
  geom_linerange(aes(y = chrom, xmin = 0, xmax = length)) +
  geom_point(data = gtf_down %>%
               mutate(center = (start-end)/2 + start),
             aes(x = center, y = chrom),
             alpha = 0.3, color = "blue", shape = 1) +
  geom_point(data = telomeres_JL1058,
             aes(x = position, y = chrom), color = "red", shape = 15) +
  scale_y_discrete(limits = contigs_JL1058$chrom[order(contigs_JL1058$length)]) +
  labs(x = "Position (bp)",
       y = "Contig",
       title = "DEGs up in WT") +
  theme_minimal() -> g_JL1058_down
g_JL1058_down

ggsave("../figs/DEGS_down_stb2d_positions_JL1058.svg", g_JL1058_down, width = 6, height = 4)
contigs_JL1058 %>%
  arrange("length") %>%
  ggplot() +
  geom_linerange(aes(y = chrom, xmin = 0, xmax = length)) +
  geom_point(data = gtf_up %>%
               mutate(center = (start-end)/2 + start),
             aes(x = center, y = chrom),
             alpha = 0.3, color = "blue", shape = 1) +
  geom_point(data = telomeres_JL1058,
             aes(x = position, y = chrom), color = "red", shape = 15) +
  scale_y_discrete(limits = contigs_JL1058$chrom[order(contigs_JL1058$length)]) +
  labs(x = "Position (bp)",
       y = "Contig",
       title = "DEGs up in WT") +
  theme_minimal() -> g_JL1058_up
g_JL1058_up
ggsave("../figs/DEGS_up_stb2d_positions_JL1058.svg", g_JL1058_up, width = 6, height = 4)

contigs_JL1058 %>%
  arrange("length") %>%
  ggplot() +
  geom_linerange(aes(y = chrom, xmin = 0, xmax = length)) +
  geom_point(data = gtf %>%
               mutate(center = (start-end)/2 + start),
             aes(x = center, y = chrom),
             alpha = 0.3, color = "blue", shape = 1) +
  geom_point(data = telomeres_JL1058,
             aes(x = position, y = chrom), color = "red", shape = 15) +
  scale_y_discrete(limits = contigs_JL1058$chrom[order(contigs_JL1058$length)]) +
  labs(x = "Position (bp)",
       y = "Contig",
       title = "All genes") +
  theme_minimal() -> g_JL1058_all
g_JL1058_all

ggsave("../figs/gene_positions_JL1058.svg", g_JL1058_all, width = 6, height = 4)

counts_table <- counts(dds_full, normalized = T)
counts_table %>%
  as.data.frame() %>%
  rownames_to_column(var = "id") %>%
  left_join(gtf %>% dplyr::select(id, chrom),
            by = "id") %>%
  pivot_longer(cols = starts_with("WN6FWX"),
               names_to = "sample",
               values_to = "norm_count") %>%
  mutate(genotype = str_extract(sample, "WT|dSTB2"),
         chrom = str_remove(chrom, "contig_[0]{0,1}")) %>%
  group_by(chrom, id, genotype) %>%
  summarize(mean_norm_count = mean(norm_count))-> mean_reads_per_gene

mean_reads_per_gene %>%
  ggplot(aes(x = factor(chrom, levels = as.character(1:13)), y = mean_norm_count, color = genotype, fill = genotype)) +
  geom_violin(alpha = 0.1) +
  geom_point(position = position_jitterdodge(jitter.width = 0.2),
             alpha = 0.2) +
  scale_y_log10() +
  scale_color_manual(breaks = c("dSTB2", "WT"),
                     labels = c("stb2Δ", "WT"),
                     values = c("blue", "red")) +
  scale_fill_manual(breaks = c("dSTB2", "WT"),
                    labels = c("stb2Δ", "WT"),
                    values = c("blue", "red")) +
  labs(x = "Contig", y = "Mean normalized read count",
       fill = "Genotype", color = "Genotype") -> g
g
ggsave("../figs/norm_read_counts_by_chrom_by_geno.svg", g, width = 6, height = 4)
ggsave("../figs/norm_read_counts_by_chrom_by_geno.png", g, width = 6, height = 4)

c13_genes <- gtf %>% filter(chrom =="contig_13") %>% pull(var = "id")
mean_reads_per_gene %>%
  filter(id %in% c13_genes) %>%
  mutate(non_zero = ifelse(mean_norm_count > 0, T, F)) %>%
  group_by(genotype, non_zero) %>%
  summarize(count = n())
  
###
#Distance of DEGs to telomeres
gtf %>%
  left_join(contigs_JL1058, by = "chrom") %>%
  rowwise() %>%
  mutate(dist_to_telo = min(c(start, length - end)),
         dir = case_when(id %in% sig_gene_list_up ~ "Up in stb2Δ",
                         id %in% sig_gene_list_dwn ~ "Up in WT",
                         .default = "Neither")) -> telo_dist


m0 <- lm(log10(dist_to_telo) ~ dir, data = telo_dist)
summary(m0)
m1 <- lm(log10(dist_to_telo) ~ dir, data = telo_dist %>% filter(chrom != "contig_13"))
summary(m1)



telo_dist %>%
  ggplot(aes(x = dir, y = dist_to_telo, fill = dir, color = dir)) +
  geom_violin(alpha = 0.1) +
  geom_boxplot(outliers = F, fill = NA, width = 0.2) +
  # geom_point(alpha = 0.2,
  #            position = position_jitter(width = 0.4)) +
  scale_y_log10() +
  scale_color_manual(breaks = c("Neither", "Up in stb2Δ", "Up in WT"),
                     values = c("darkgray", "blue", "red")) +
  scale_fill_manual(breaks = c("Neither", "Up in stb2Δ", "Up in WT"),
                     values = c("darkgray", "blue", "red")) +
  geom_text(data = data.frame(y = c(3e6, 4e6),
                              x = c("Up in stb2Δ", "Up in WT"),
                              label = c("***", "*")),
            aes(x=x, y=y, label=label, fill = NA), color = "black") +
  labs(x = "Direction",
       color = "Direction",
       fill = "Direction",
       y = "Distance to end of contig (bp)") +
  theme_minimal() -> g
g
ggsave("../figs/distance_to_telo_by_direction.svg", g, width = 6, height = 4)

res_df_w_names %>%
  filter(GeneID %in% (gene_to_gene %>%
                        filter(str_detect(Scer_name, "^ATG")) %>%
                        pull("GeneID"))) %>%
  view()

