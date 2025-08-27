################################################################################
#                         LOAD REQUIRED LIBRARIES                              #
################################################################################

library(DESeq2)
library(tximport)
library(tibble)
library(dplyr)
library(AnnotationHub)
library(readr)
library(ggplot2)
library(ggrepel)
library(clusterProfiler)
library(org.Hs.eg.db)
library(ggvenn)
library(pheatmap)
library(patchwork)  # Make sure this is installed!

################################################################################
#                    READ SAMPLE INFO AND ANNOTATION DATA                      #
################################################################################

sample_info <- read_csv("sample_info_clean.csv", col_types = "cccc")
txi <- readRDS("results/r_objects/txi.rds")
annot <- read_tsv("Data/Human.GRCh38.p13.annot.tsv.gz", col_types = 'c')

# Factor level ordering
sample_info$Genotype <- factor(sample_info$Genotype, levels = c("ASD", "SIB"))
sample_info$Treatment <- factor(sample_info$Treatment, levels = c("no", "yes"))
sample_info$Puberty <- factor(sample_info$Puberty, levels = c("pre", "post"))

# Summary tables
table(sample_info$Genotype[sample_info$Treatment == "no" & sample_info$Sex == "M"])
table(sample_info$Puberty[sample_info$Treatment == "no" & sample_info$Sex == "M"])

################################################################################
#                         CREATE DESEQ2 OBJECT AND FILTER                      #
################################################################################

dds <- DESeqDataSetFromTximport(
  txi = txi,
  colData = sample_info,
  design = ~ Genotype + Puberty + Genotype:Puberty
)

# Filter low-count genes and subset non-treated male samples
dds <- dds[rowSums(counts(dds)) > 10, ]
dds <- dds[, dds$Treatment == "no" & dds$Sex == "M"]

################################################################################
#                           RUN DESEQ2 ANALYSIS                                #
################################################################################

dds <- DESeq(dds)
resultsNames(dds)

# Extract contrasts
res_asd_vs_sib_prepub <- results(dds, contrast = list(c("Genotype_SIB_vs_ASD")))
res_asd_vs_sub_postpub <- results(dds, contrast = list(c("Genotype_SIB_vs_ASD", "GenotypeSIB.Pubertypost")))
res_pre_vs_post_asd <- results(dds, contrast = list(c("Puberty_post_vs_pre")))
res_pre_vs_post_sib <- results(dds, contrast = list(c("Puberty_post_vs_pre", "GenotypeSIB.Pubertypost")))

################################################################################
#                        SHRINK LOG FOLD CHANGES                               #
################################################################################

res_pre_vs_post_asd <- lfcShrink(dds, contrast = list(c("Puberty_post_vs_pre")), type = "ashr")
res_pre_vs_post_sib <- lfcShrink(dds, contrast = list(c("Puberty_post_vs_pre", "GenotypeSIB.Pubertypost")), type = "ashr")

################################################################################
#                         GENE ANNOTATION FUNCTION                             #
################################################################################

annotate_genes <- function(res_df, annot_tbl) {
  res_annot <- as.data.frame(res_df) %>%
    rownames_to_column("GeneID") %>%
    left_join(annot_tbl %>% dplyr::select(GeneID, EnsemblGeneID, Symbol, Description, GeneType), by = "GeneID") %>%
    mutate(gene_label = ifelse(is.na(Symbol) | Symbol == "", GeneID, Symbol))
  
  gene_symbols <- mapIds(org.Hs.eg.db, keys = res_annot$GeneID, column = "SYMBOL", keytype = "ENTREZID", multiVals = "first")
  res_annot$Symbol <- ifelse(is.na(res_annot$Symbol), gene_symbols, res_annot$Symbol)
  res_annot$gene_label <- ifelse(is.na(res_annot$Symbol) | res_annot$Symbol == "", res_annot$GeneID, res_annot$Symbol)
  
  return(res_annot)
}

################################################################################
#                        ANNOTATE DESEQ2 RESULTS                               #
################################################################################

res_pre_vs_post_asd_annot <- annotate_genes(res_pre_vs_post_asd, annot)
res_pre_vs_post_sib_annot <- annotate_genes(res_pre_vs_post_sib, annot)

################################################################################
#                           VOLCANO PLOT FUNCTION                              #
################################################################################

plot_volcano <- function(df, title = "", top_n_genes = 10, lfc_threshold = 1, padj_threshold = 0.05) {
  df_clean <- df %>%
    dplyr::filter(!is.na(padj), !is.na(log2FoldChange)) %>%
    dplyr::mutate(
      significance = dplyr::case_when(
        padj < padj_threshold & log2FoldChange > lfc_threshold ~ "Upregulated",
        padj < padj_threshold & log2FoldChange < -lfc_threshold ~ "Downregulated",
        TRUE ~ "Not Significant"
      ),
      label = ifelse(!is.na(Symbol) & Symbol != "", Symbol, GeneID)
    )
  
  top_genes <- df_clean %>%
    dplyr::filter(significance != "Not Significant") %>%
    dplyr::arrange(padj) %>%
    dplyr::slice_head(n = top_n_genes)
  
  ggplot(df_clean, aes(x = log2FoldChange, y = -log10(pvalue))) +
    geom_point(aes(color = significance), size = 1.5, alpha = 0.8) +
    scale_color_manual(values = c(
      "Upregulated" = "firebrick",
      "Downregulated" = "royalblue",
      "Not Significant" = "gray80"
    )) +
    ggrepel::geom_text_repel(data = top_genes, aes(label = label), size = 3, max.overlaps = 20, box.padding = 0.5, na.rm = TRUE) +
    geom_hline(yintercept = -log10(padj_threshold), linetype = "dashed", color = "black", linewidth = 0.4) +
    geom_vline(xintercept = c(-lfc_threshold, lfc_threshold), linetype = "dotted", color = "darkgray") +
    labs(title = title, x = "log2(Fold Change)", y = "-log10(p-value)", color = "Expression") +
    theme_minimal(base_size = 13)
}

# Example of plotting results
plot_volcano(res_pre_vs_post_asd_annot, title = "Does puberty change gene expression in ASD children?")
plot_volcano(res_pre_vs_post_sib_annot, title = "Does puberty change gene expression in unaffected siblings?")

################################################################################
#                      GET SIGNIFICANT GENES FUNCTION                          #
################################################################################

get_significant_genes <- function(df, lfc_threshold = 1, padj_threshold = 0.05) {
  df_clean <- df %>%
    dplyr::filter(!is.na(padj), !is.na(log2FoldChange)) %>%
    dplyr::mutate(
      regulation = dplyr::case_when(
        padj < padj_threshold & log2FoldChange > lfc_threshold ~ "Upregulated",
        padj < padj_threshold & log2FoldChange < -lfc_threshold ~ "Downregulated",
        TRUE ~ "Not Significant"
      ),
      label = ifelse(!is.na(Symbol) & Symbol != "", Symbol, GeneID)
    )
  
  sig_genes <- df_clean %>%
    dplyr::filter(regulation != "Not Significant") %>%
    dplyr::select(label, log2FoldChange, padj, regulation) %>%
    dplyr::arrange(padj)
  
  return(sig_genes)
}

# Extract significant genes from annotated results
sig_genes_pre_vs_post_asd   <- get_significant_genes(res_pre_vs_post_asd_annot)
sig_genes_pre_vs_post_sib   <- get_significant_genes(res_pre_vs_post_sib_annot)

# Print gene labels for significant genes
cat("Significant genes: Pre- vs Post-puberty (ASD group)\n")
cat(paste(sig_genes_pre_vs_post_asd$label, collapse = "\n"), "\n\n")
cat("Significant genes: Pre- vs Post-puberty (SIB group)\n")
cat(paste(sig_genes_pre_vs_post_sib$label, collapse = "\n"), "\n\n")

################################################################################
#                      GO ENRICHMENT ANALYSIS (UP AND DOWNREGULATED)          #
################################################################################

# Function to perform GO enrichment analysis
perform_go_enrichment <- function(sig_genes) {
  ego <- enrichGO(
    gene          = sig_genes,
    OrgDb         = org.Hs.eg.db,
    keyType       = "ENTREZID",
    ont           = "BP",
    pAdjustMethod = "BH",
    pvalueCutoff  = 0.05,
    qvalueCutoff  = 0.2,
    readable      = TRUE
  )
  return(ego)
}

# Upregulated genes enrichment
sig_genes_up <- sig_genes_pre_vs_post_asd %>% filter(regulation == "Upregulated") %>% pull(label)
ego_up <- perform_go_enrichment(sig_genes_up)

# Downregulated genes enrichment
sig_genes_down <- sig_genes_pre_vs_post_asd %>% filter(regulation == "Downregulated") %>% pull(label)
ego_down <- perform_go_enrichment(sig_genes_down)

# Plotting GO results
dotplot(ego_up, showCategory = 20) + ggtitle("Upregulated Genes GO Enrichment")
dotplot(ego_down, showCategory = 20) + ggtitle("Downregulated Genes GO Enrichment")

################################################################################
#                      KEGG ENRICHMENT ANALYSIS (UP AND DOWNREGULATED)       #
################################################################################

# Function for KEGG enrichment analysis
perform_kegg_enrichment <- function(sig_genes) {
  kegg_results <- enrichKEGG(gene = sig_genes, organism = 'hsa')
  return(kegg_results)
}

# Upregulated KEGG enrichment
kegg_up <- perform_kegg_enrichment(sig_genes_up)

# Downregulated KEGG enrichment
kegg_down <- perform_kegg_enrichment(sig_genes_down)

# View results
print(as_tibble(kegg_up))
print(as_tibble(kegg_down))

################################################################################
#                             WGCNA ANALYSIS                                  #
################################################################################

library(WGCNA)
options(stringsAsFactors = FALSE)
allowWGCNAThreads()

# Step 1: VST transformation
vsd <- vst(dds, blind = FALSE)
datExpr <- t(assay(vsd))

# Step 2: Remove genes with too many missing values
gsg <- goodSamplesGenes(datExpr, verbose = 3)
if (!gsg$allOK) {
  datExpr <- datExpr[gsg$goodSamples, gsg$goodGenes]
}

# Step 3: Sample clustering to detect outliers
sampleTree <- hclust(dist(datExpr), method = "average")
plot(sampleTree, main = "Sample clustering to detect outliers", sub = "", xlab = "", cex.lab = 1.5)

# Step 4: Prepare trait data
traitData <- colData(dds) %>% as.data.frame() %>% dplyr::select(Puberty, Genotype)
traitData$Puberty <- as.numeric(traitData$Puberty == "post")
traitData$Genotype <- as.numeric(traitData$Genotype == "ASD")
rownames(traitData) <- colnames(vsd_mat)
traitData <- traitData[rownames(datExpr), ]

# Step 5: Choose soft-threshold power
powers <- c(seq(1, 10, by = 1), seq(12, 20, by = 2))
sft <- pickSoftThreshold(datExpr, powerVector = powers, verbose = 5)

# Step 6: Build network and detect modules
adjacency <- adjacency(datExpr, power = 6)
TOM <- TOMsimilarity(adjacency)
dissTOM <- 1 - TOM

geneTree <- hclust(as.dist(dissTOM), method = "average")
dynamicMods <- cutreeDynamic(dendro = geneTree, distM = dissTOM, deepSplit = 2, pamRespectsDendro = FALSE, minClusterSize = 30)
dynamicColors <- labels2colors(dynamicMods)

# Step 7: Calculate module eigengenes and correlate with traits
MEList <- moduleEigengenes(datExpr, colors = dynamicColors)
MEs <- MEList$eigengenes
moduleTraitCor <- cor(MEs, traitData, use = "p")
moduleTraitPvalue <- corPvalueStudent(moduleTraitCor, nrow(datExpr))

# Step 8: Heatmap of module-trait relationships
textMatrix <- paste(signif(moduleTraitCor, 2), "\n(", signif(moduleTraitPvalue, 1), ")", sep = "")
dim(textMatrix) <- dim(moduleTraitCor)

labeledHeatmap(Matrix = moduleTraitCor,
               xLabels = names(traitData),
               yLabels = names(MEs),
               colorLabels = FALSE,
               colors = blueWhiteRed(50),
               textMatrix = textMatrix,
               setStdMargins = FALSE,
               cex.text = 0.9,
               zlim = c(-1, 1),
               main = "Module-trait relationships")

################################################################################
#                        SAVE ALL RESULTS                                     #
################################################################################

save_results <- function(obj, filename) {
  saveRDS(obj, file = file.path("results", filename))
}

# Save DESeq raw results
save_results(res_asd_vs_sib_prepub, "res_asd_vs_sib_prepub.rds")
save_results(res_asd_vs_sub_postpub, "res_asd_vs_sub_postpub.rds")
save_results(res_pre_vs_post_asd, "res_pre_vs_post_asd.rds")
save_results(res_pre_vs_post_sib, "res_pre_vs_post_sib.rds")
# Save annotated results
save_results(res_pre_vs_post_asd_annot, "res_pre_vs_post_asd_annot.rds")
save_results(res_pre_vs_post_sib_annot, "res_pre_vs_post_sib_annot.rds")
