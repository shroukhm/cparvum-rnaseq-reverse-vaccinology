library(ggplot2)
library(ggrepel)
library(dplyr)
library(readr)

# ---- Settings ----
prefix    <- "cparvum_invitro_ref_3hpi"
in_dir    <- prefix                      # folder containing the DE results
out_dir   <- "DEG_barplots"
padj_cut  <- 0.05
lfc_cut   <- 1
n_label   <- 10                          # number of top significant genes to label

dir.create(out_dir, showWarnings = FALSE)

# ---- Find all comparison files ----
files <- list.files(in_dir,
                    pattern = "_DE_Infected_.*_vs_Infected_3h_all_annotated\\.csv$",
                    full.names = TRUE)

all_sig <- list()   # collects significant genes from every comparison

for (f in files) {
  comp <- sub(paste0("^", prefix, "_DE_"), "", basename(f))
  comp <- sub("_all_annotated\\.csv$", "", comp)   # e.g. Infected_12h_vs_Infected_3h
  
  df <- read_csv(f, show_col_types = FALSE)
  
  # The first column is assumed to be the gene ID
  id_col <- colnames(df)[1]
  df$gene <- df[[id_col]]
  
  # If a gene name/description column exists, use it for labels
  name_col <- intersect(c("gene_name", "Gene_name", "symbol", "Symbol",
                          "product", "Product", "description"), colnames(df))
  df$label <- if (length(name_col) > 0) {
    ifelse(is.na(df[[name_col[1]]]) | df[[name_col[1]]] == "", df$gene, df[[name_col[1]]])
  } else df$gene
  
  # Remove genes with NA values and classify each gene as Up / Down / NS
  df <- df %>%
    filter(!is.na(padj), !is.na(log2FoldChange)) %>%
    mutate(
      neglog10padj = -log10(padj),
      status = case_when(
        padj < padj_cut & log2FoldChange >=  lfc_cut ~ "Up",
        padj < padj_cut & log2FoldChange <= -lfc_cut ~ "Down",
        TRUE ~ "NS"
      )
    )
  
  # Count up- and down-regulated genes for the legend
  n_up   <- sum(df$status == "Up")
  n_down <- sum(df$status == "Down")
  
  # ---- Table of significant genes (Up + Down) for this comparison ----
  sig_tbl <- df %>%
    filter(status != "NS") %>%
    arrange(padj) %>%
    mutate(comparison = comp) %>%
    select(comparison, gene, label, status, everything(), -neglog10padj)
  
  out_base <- file.path(out_dir, paste0(prefix, "_volcano_", comp))
  write_csv(sig_tbl, paste0(out_base, "_significant_genes.csv"))
  all_sig[[comp]] <- sig_tbl
  
  # Select the most significant genes to label on the plot
  top <- df %>% filter(status != "NS") %>% arrange(padj) %>% head(n_label)
  
  # ---- Volcano plot ----
  p <- ggplot(df, aes(log2FoldChange, neglog10padj, color = status)) +
    geom_point(alpha = 0.6, size = 1.5) +
    scale_color_manual(values = c(Up = "red", Down = "#0072B2", NS = "grey70"),
                       labels = c(Up = paste0("Up (", n_up, ")"),
                                  Down = paste0("Down (", n_down, ")"),
                                  NS = "NS")) +
    # Threshold lines (log2FC and adjusted p-value cutoffs)
    geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed", color = "grey40") +
    geom_hline(yintercept = -log10(padj_cut), linetype = "dashed", color = "grey40") +
    # Gene labels (non-overlapping)
    geom_text_repel(data = top, aes(label = label),
                    size = 3, max.overlaps = Inf, show.legend = FALSE,
                    box.padding = 0.4) +
    labs(title = gsub("_", " ", comp),
         subtitle = paste0("padj < ", padj_cut, " & |log2FC| ≥ ", lfc_cut),
         x = "log2 Fold Change", y = "-log10 (adjusted p-value)", color = NULL) +
    theme_bw(base_size = 12) +
    theme(legend.position = "top",
          plot.title = element_text(face = "bold"))
  
  # ---- Save as PDF and JPG ----
  ggsave(paste0(out_base, ".pdf"), p, width = 7, height = 6)
  ggsave(paste0(out_base, ".jpg"), p, width = 7, height = 6, dpi = 300)
  
  message("Done: ", comp, " | Up: ", n_up, " | Down: ", n_down)
}

# ---- Combined table: all comparisons together ----
write_csv(bind_rows(all_sig),
          file.path(out_dir, paste0(prefix, "_volcano_all_comparisons_significant_genes.csv")))

# ---- Summary table: number of Up/Down genes per comparison ----
summary_tbl <- bind_rows(all_sig) %>%
  count(comparison, status) %>%
  tidyr::pivot_wider(names_from = status, values_from = n, values_fill = 0)
write_csv(summary_tbl,
          file.path(out_dir, paste0(prefix, "_volcano_summary_counts.csv")))
