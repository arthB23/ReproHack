library(tximport)
library(DESeq2)
library(dplyr)
library(tibble)
library(ggplot2)
library(ggVennDiagram)
library(ggrepel)

samples <- read.csv("samples.csv", stringsAsFactors = FALSE)
files <- file.path("quant", samples$sample, "quant.sf")
names(files) <- samples$sample
stopifnot(all(file.exists(files)))

samples$group <- factor(paste(samples$day, samples$condition, sep = "_"))
rownames(samples) <- samples$sample

tx2gene <- read.csv("Index/tx2gene.csv", stringsAsFactors = FALSE)

txi <- tximport(files,
                type = "salmon",
                txOut = TRUE,
                dropInfReps = TRUE)

dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ group)
dds <- dds[rowSums(counts(dds)) >= 10, ]
dds <- DESeq(dds)

res_day11 <- results(dds, contrast = c("group", "day11_infected", "day11_control")) %>%
  as.data.frame() %>%
  rownames_to_column("gene_id") %>%
  arrange(padj)

res_day33 <- results(dds, contrast = c("group", "day33_infected", "day33_control")) %>%
  as.data.frame() %>%
  rownames_to_column("gene_id") %>%
  arrange(padj)

dir.create("results", showWarnings = FALSE)
write.csv(res_day11,
          "results/DESeq2_day11_infected_vs_control.csv",
          row.names = FALSE)
write.csv(res_day33,
          "results/DESeq2_day33_infected_vs_control.csv",
          row.names = FALSE)

up_day11 <- res_day11 %>%
  filter(!is.na(padj), padj < 0.05, log2FoldChange > 1.5) %>%
  pull(gene_id)

down_day11 <- res_day11 %>%
  filter(!is.na(padj), padj < 0.05, log2FoldChange < -1.5) %>%
  pull(gene_id)

up_day33 <- res_day33 %>%
  filter(!is.na(padj), padj < 0.05, log2FoldChange > 1.5) %>%
  pull(gene_id)

down_day33 <- res_day33 %>%
  filter(!is.na(padj), padj < 0.05, log2FoldChange < -1.5) %>%
  pull(gene_id)

cat(sprintf("Day 11 -> Up: %d | Down: %d\n", length(up_day11), length(down_day11)))
cat(sprintf("Day 33 -> Up: %d | Down: %d\n", length(up_day33), length(down_day33)))

venn_list <- list(
  "Acute Up" = up_day11,
  "Acute Down" = down_day11,
  "Chronic Up" = up_day33,
  "Chronic Down" = down_day33
)

p <- ggVennDiagram(venn_list, label_alpha = 0, set_size = 3.8) +
  scale_fill_gradient(low = "grey90", high = "red") +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  theme(plot.title = element_text(hjust = 0.5),
        plot.background = element_rect(fill = "white", color = NA),
        panel.background = element_rect(fill = "white", color = NA)
  )

ggsave("results/venn_acute_vs_chronic.pdf", plot = p, width = 8, height = 6)
ggsave("results/venn_acute_vs_chronic.png", plot = p, width = 8, height = 6, dpi = 300)

#Volcano plot
jours <- c("day11", "day33")
res_list  <- list(day11 = res_day11, day33 = res_day33)
up_list   <- list(day11 = up_day11,  day33 = up_day33)
down_list <- list(day11 = down_day11, day33 = down_day33)
titres    <- c(day11 = "Day 11 (acute) : infected vs control",
               day33 = "Day 33 (chronic) : infected vs control")

for (i in seq_along(jours)) {
  j <- jours[i]

  df <- res_list[[j]]
  df <- df[!is.na(df[["padj"]]), ]

  df[["categorie"]] <- "NS"
  df[["categorie"]][df[["gene_id"]] %in% up_list[[j]]]   <- "Up"
  df[["categorie"]][df[["gene_id"]] %in% down_list[[j]]] <- "Down"
  df[["categorie"]] <- factor(df[["categorie"]], levels = c("Down", "NS", "Up"))

  df[["neg_log10_p"]] <- -log10(df[["padj"]])

  p_vol <- ggplot(df, aes(x = log2FoldChange, y = neg_log10_p, color = categorie)) +
    geom_point(alpha = 0.6, size = 1.3) +
    geom_vline(xintercept = c(-1.5, 1.5), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
    scale_color_manual(values = c(Down = "blue", NS = "grey70", Up = "red"),
                       labels = c(Down = paste0("Down (", length(down_list[[j]]), ")"),
                                  NS   = "NS",
                                  Up   = paste0("Up (", length(up_list[[j]]), ")"))) +
    labs(title = titres[[j]], x = "log2 Fold Change", y = "-log10(padj)", color = NULL) +
    theme_bw() +
    theme(plot.title = element_text(hjust = 0.5))

  ggsave(paste0("results/volcano_", j, ".png"), plot = p_vol,
         width = 7, height = 6, dpi = 300)
}

#day 33 vs day 11 inf
res_inf <- as.data.frame(results(dds, contrast = c("group", "day33_infected", "day11_infected")))
res_inf[["gene_id"]] <- rownames(res_inf)
res_inf <- res_inf[!is.na(res_inf[["padj"]]), ]

res_inf[["categorie"]] <- "NS"
res_inf[["categorie"]][res_inf[["pvalue"]] < 0.05 & res_inf[["log2FoldChange"]] > 1.5]  <- "Up day33"
res_inf[["categorie"]][res_inf[["pvalue"]] < 0.05 & res_inf[["log2FoldChange"]] < -1.5] <- "Up day11"
res_inf[["categorie"]] <- factor(res_inf[["categorie"]], levels = c("Up day11", "NS", "Up day33"))

res_inf[["neg_log10_p"]] <- -log10(res_inf[["pvalue"]])

p_vol_inf <- ggplot(res_inf, aes(x = log2FoldChange, y = neg_log10_p, color = categorie)) +
 geom_point(alpha = 0.6, size = 1.3) +
 geom_vline(xintercept = c(-1.5, 1.5), linetype = "dashed", color = "grey40") +
 geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "grey40") +
 scale_color_manual(values = c("Up day11" = "blue", NS = "grey70", "Up day33" = "red")) +
 labs(title = "Infected : day 33 vs day 11",
     x = "log2 Fold Change (day33 / day11)", y = "-log10(p-value)", color = NULL) +
 theme_bw() +
 theme(plot.title = element_text(hjust = 0.5))

ggsave("results/volcano_day33_vs_day11.png", plot = p_vol_inf, width = 7, height = 6, dpi = 300)

# PCA

vsd <- vst(dds, blind = TRUE)
pca_data <- plotPCA(vsd, intgroup =  c("day", "condition"), returnData = TRUE)
percent_var <- round(100 * attr(pca_data, "percentVar"))

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2, color = condition, shape = day)) +
	geom_point(size = 4, alpha = 0.9) +
	geom_text(aes(label = name), vjust = -1, size = 3, show.legend = FALSE) +
	scale_color_manual(values = c("control" = "#377EB8", "infected" = "#E41A1C")) +
	scale_x_continuous(expand = expansion(mult = 0.15)) +
	scale_y_continuous(expand = expansion(mult = 0.15)) +
	labs(
	     title = "PCA of RNA-Seq Samples (VST-transformed counts)",
	     x = paste0("PC1: ", percent_var[1], "% variance"),
	     y = paste0("PC2: ", percent_var[2], "% variance"),
	     color = "Condition",
	     shape = "Timepoint"
	) +
	theme_bw() +
	theme(
	      plot.title = element_text(hjust = 0.5),
	      plot.background = element_rect(fill = "white", color = NA)
	)

ggsave("results/pca_samples.png", plot = p_pca, width = 8, height = 6, dpi = 300, bg = "white")

