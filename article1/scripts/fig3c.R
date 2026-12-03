args <- commandArgs(trailingOnly = TRUE)
suppressMessages(library(ggplot2))
res <- read.delim(args[1])
links <- read.delim(args[2], header = FALSE, quote = "")
translation_ids <- unique(sub("^sao:", "gene-", links$V2))
genes <- read.delim(args[3], header = FALSE, quote = "")
genes$Geneid <- sub("^sao:", "gene-", genes$V1)
desc <- genes$V4
genes$symbol <- ifelse(grepl(";", desc), sub(";.*", "", desc), sub("^gene-", "", genes$Geneid))
genes$symbol[genes$Geneid == "gene-SAOUHSC_00475"] <- "pth"

facteurs <- c("infA", "infB", "infC", "tsf", "frr", "pth")
translation_ids <- unique(c(translation_ids, genes$Geneid[genes$symbol %in% facteurs]))
synth_ids <- sub("^sao:", "gene-", links$V2[links$V1 == "path:sao00970"])

tr <- res[res$Geneid %in% translation_ids & grepl("^gene-SAOUHSC_[0-9]+$", res$Geneid), ]
tr$symbol <- genes$symbol[match(tr$Geneid, genes$Geneid)]
tr$significatif <- !is.na(tr$padj) & tr$padj < 0.05
tr$synthetase <- tr$Geneid %in% synth_ids
write.table(tr, args[5], sep = "\t", quote = FALSE, row.names = FALSE)

lab <- data.frame(symbol = c("frr", "infA", "tsf", "infC", "infB", "pth"),
                  dx = c(-1.5, -0.8, 1.8, 2.5, 2.2, -1.2),
                  dy = c( 1.8,  1.9, 0.5, -0.4, -0.7, -0.6),
                  hj = c( 0.5,  0.5, 0,    0,    0,    1))
lab <- merge(lab, data.frame(symbol = tr$symbol, x = log2(tr$baseMean), y = tr$log2FoldChange))
lab$lx <- lab$x + lab$dx
lab$ly <- lab$y + lab$dy
p <- ggplot(tr, aes(x = log2(baseMean), y = log2FoldChange)) +
  geom_hline(yintercept = 0, linetype = "dashed") +
  geom_point(aes(colour = significatif), size = 2.5) +
  geom_point(data = tr[tr$synthetase, ], shape = 21, colour = "black", fill = NA, size = 3.5, stroke = 1.2) +
    geom_segment(data = lab, aes(x = lx, y = ly, xend = x, yend = y), inherit.aes = FALSE, linewidth = 0.8) +
  geom_text(data = lab, aes(x = lx, y = ly, label = symbol, hjust = hj), inherit.aes = FALSE, fontface = "italic", size = 5, vjust = -0.3) + 
  scale_colour_manual(values = c("FALSE" = "grey60", "TRUE" = "red"), labels = c("padj >= 0.05", "padj < 0.05")) +
  labs(title = "Genes de la traduction : persisters vs controles", x = "log2(expression moyenne)",
       y = "log2 fold change", colour = "", caption = "Cercles noirs : ARNt-synthetases") +
  theme_bw()
ggsave(args[4], p, width = 8, height = 6)
cat("Genes :", nrow(tr), "| facteurs trouves :", sum(tr$symbol %in% facteurs), "\n")
p_bis <- p +
  scale_x_continuous(limits = c(0, 20), breaks = seq(0, 20, 2)) +
  scale_y_continuous(limits = c(-6, 5), breaks = seq(-6, 5, 1))
ggsave(args[6], p_bis, width = 7, height = 7)
