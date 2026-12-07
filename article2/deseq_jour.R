library(tximport)
library(DESeq2)
library(ggplot2)
library(ggVennDiagram)

padj_thr <- 0.05
lfc_thr  <- 1.5

samples <- read.csv("samples.csv", stringsAsFactors = FALSE)
rownames(samples) <- samples[["sample"]]
samples[["condition"]] <- factor(samples[["condition"]], levels = c("control", "infected"))
samples[["day"]]       <- factor(samples[["day"]], levels = c("day11", "day33"))

files <- file.path("quant", samples[["sample"]], "quant.sf")
names(files) <- samples[["sample"]]
stopifnot(all(file.exists(files)))
txi <- tximport(files, type = "salmon", txOut = TRUE, dropInfReps = TRUE)
dds_all <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ condition)

#DESeq2 par jour : control vs infected 
jours     <- c("day11", "day33")
up_list   <- list()
down_list <- list()

dir.create("results", showWarnings = FALSE)

for (i in seq_along(jours)) {
  j <- jours[[i]]

  dds_j <- dds_all[, dds_all[["day"]] == j]
  dds_j[["condition"]] <- droplevels(dds_j[["condition"]])
  design(dds_j) <- ~ condition
  dds_j <- dds_j[rowSums(counts(dds_j)) >= 10, ]
  dds_j <- DESeq(dds_j)

  res <- as.data.frame(results(dds_j, contrast = c("condition", "infected", "control")))
  res[["gene_id"]] <- rownames(res)
  res <- res[order(res[["padj"]]), ]
  write.csv(res, sprintf("results/DESeq2_%s_infected_vs_control_par_jour.csv", j),
            row.names = FALSE)

  sig <- !is.na(res[["padj"]]) & res[["padj"]] < padj_thr
  up_list[[j]]   <- res[["gene_id"]][sig & res[["log2FoldChange"]] >  lfc_thr]
  down_list[[j]] <- res[["gene_id"]][sig & res[["log2FoldChange"]] < -lfc_thr]

  cat(sprintf("%s -> Up: %d | Down: %d\n", j, length(up_list[[j]]), length(down_list[[j]])))
}

#Diagramme de Venn
venn_list <- list(
  "Acute Up"     = up_list[["day11"]],
  "Acute Down"   = down_list[["day11"]],
  "Chronic Up"   = up_list[["day33"]],
  "Chronic Down" = down_list[["day33"]]
)

p <- ggVennDiagram(venn_list, label_alpha = 0, set_size = 3.8) +
  scale_fill_gradient(low = "grey90", high = "red") +
  scale_x_continuous(expand = expansion(mult = 0.2)) +
  theme(plot.title = element_text(hjust = 0.5),
        plot.background = element_rect(fill = "white", color = NA),
        panel.background = element_rect(fill = "white", color = NA))

ggsave("results/venn_acute_vs_chronic_par_jour.pdf", plot = p, width = 8, height = 6)
ggsave("results/venn_acute_vs_chronic_par_jour.png", plot = p, width = 8, height = 6, dpi = 300)
