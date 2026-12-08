# =============================================================================
# C. parvum in vivo (mouse ileum vs colon, 12 dpi): QC, volcano, DEG counts, heatmap
# Contrast: ileum vs colon
# Output folder: invivo_ileum_vs_colon_plots (created automatically)
# =============================================================================

library(DESeq2)
library(tidyverse)
library(pheatmap)            # install.packages("pheatmap") if missing


d <- "cparvum_invivo"
p <- "cparvum_invivo_"

out_dir <- "invivo_ileum_vs_colon_plots"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out <- function(filename) file.path(out_dir, filename)

# ---- Settings -------------------------------------------------------------------
padj_cut <- 0.05          # FDR threshold
lfc_cut  <- 1             # |log2FC| >= 1 (2-fold) for the "strict" definition
n_label  <- 10            # genes labelled per direction in the volcano plot
n_heat   <- 30            # top genes per direction in the heatmap
min_gene_reads <- 10      # a gene is "detected" with >= 10 raw reads
label_col <- "gene_id"    # column used for labels; see the note after the script

tissue_cols <- c("Ileum" = "#a50f15", "Colon" = "#2166ac")   # same colours in every plot


# ---- 1. Load data and sample metadata -------------------------------------------

dds <- readRDS(file.path(d, paste0(p, "dds.rds")))
raw <- counts(dds)

cd <- as.data.frame(colData(dds))
print(cd)                                    # check sample names and metadata columns

# Tissue and replicate are parsed from sample names such as "Colon_12dpi_rep1"
meta <- tibble(
  sample_id = colnames(raw),
  run       = if ("run" %in% names(cd)) cd[colnames(raw), "run"] else NA_character_
) |>
  mutate(
    tissue    = str_to_title(str_extract(sample_id, "^[A-Za-z]+")),
    replicate = as.integer(str_extract(sample_id, "(?<=rep)\\d+")),
    tissue    = factor(tissue, levels = c("Ileum", "Colon"))
  )

print(table(meta$tissue))
stopifnot(!any(is.na(meta$tissue)), nlevels(droplevels(meta$tissue)) == 2)
cat("Genes in count matrix:", nrow(raw), "\n")


# ---- 2. Plot 1: parasite QC per replicate and tissue ----------------------------

meta <- meta |>
  mutate(
    parasite_reads = colSums(raw)[sample_id],                       # total raw parasite reads
    genes_detected = colSums(raw >= min_gene_reads)[sample_id]      # genes with >= 10 reads
  )

# Total sequenced reads from MultiQC (values are in millions)
mqc <- read.delim(
  "../07_multiqc/C.parvum-dual-RNA-seq-PRJNA1011005_multiqc_report_data/multiqc_general_stats.txt",
  check.names = FALSE
)

mqc_cp <- mqc |>
  filter(str_detect(Sample, "\\.cp$")) |>                           # parasite mapping rows
  transmute(key = str_remove(Sample, "\\.cp$"),
            total_reads = `star-total_reads` * 1e6)

meta <- meta |> mutate(key = if_else(sample_id %in% mqc_cp$key, sample_id, run))

missing_samples <- setdiff(meta$key, mqc_cp$key)
if (length(missing_samples) > 0) {
  stop("Samples missing from MultiQC: ", paste(missing_samples, collapse = ", "),
       "\nCheck with: unique(mqc_cp$key)")
}

qc <- meta |>
  left_join(mqc_cp, by = "key") |>
  mutate(parasite_pct = 100 * parasite_reads / total_reads)

stopifnot(!any(is.na(qc$total_reads)))
print(qc |> select(sample_id, tissue, parasite_reads, genes_detected,
                   total_reads, parasite_pct), n = Inf)
write.csv(qc, out("invivo_parasite_QC_per_sample.csv"), row.names = FALSE)

qc_summary <- qc |>
  group_by(tissue) |>
  summarise(n = n(),
            reads_mean = round(mean(parasite_reads)), reads_sd = round(sd(parasite_reads)),
            genes_mean = round(mean(genes_detected)), genes_sd = round(sd(genes_detected)),
            total_reads_mean = round(mean(total_reads)),
            pct_mean = round(mean(parasite_pct), 3), pct_sd = round(sd(parasite_pct), 3),
            .groups = "drop")
print(qc_summary, width = Inf)
write.csv(qc_summary, out("invivo_parasite_QC_summary_by_tissue.csv"), row.names = FALSE)

qc_long <- qc |>
  select(sample_id, tissue, parasite_reads, genes_detected, parasite_pct) |>
  pivot_longer(c(parasite_reads, genes_detected, parasite_pct),
               names_to = "metric", values_to = "value") |>
  mutate(metric = factor(metric,
                         levels = c("parasite_reads", "genes_detected", "parasite_pct"),
                         labels = c("Parasite reads (raw counts)",
                                    paste0("Genes detected (>= ", min_gene_reads, " reads)"),
                                    "Parasite reads (% of total sequenced)")))

p_qc <- ggplot(qc_long, aes(tissue, value, colour = tissue)) +
  geom_boxplot(outlier.shape = NA, fill = NA, linewidth = 0.6, width = 0.5) +
  geom_jitter(width = 0.1, size = 3, alpha = 0.9) +        # each dot = one replicate
  facet_wrap(~ metric, scales = "free_y") +
  scale_colour_manual(values = tissue_cols, guide = "none") +
  scale_y_continuous(labels = scales::comma, limits = c(0, NA)) +
  labs(x = NULL, y = NULL,
       title = "C. parvum in vivo: parasite signal per tissue (12 dpi)",
       subtitle = "Each dot is one replicate (n = 4 per tissue)") +
  theme_bw(base_size = 13)

print(p_qc)
ggsave(out("1_invivo_parasite_QC.jpg"), p_qc, width = 10, height = 4.5, dpi = 300)


# ---- 3. Load the DE results (ileum vs colon) ------------------------------------

res <- read.csv(file.path(d, paste0(p, "DE_ileum_vs_colon_all.csv")))
names(res)[1] <- "gene_id"                   # first column = gene identifier
stopifnot(all(c("log2FoldChange", "padj") %in% names(res)))

# Optional annotation, used only to choose label text
ann <- read.csv(file.path(d, paste0(p, "DE_ileum_vs_colon_all_annotated.csv")))
names(ann)[1] <- "gene_id"
print(names(ann))                            # look here for a gene name / product column

if (label_col != "gene_id" && label_col %in% names(ann)) {
  res <- res |> left_join(ann |> select(gene_id, label = all_of(label_col)), by = "gene_id") |>
    mutate(label = if_else(is.na(label) | label == "", gene_id, as.character(label)))
} else {
  res <- res |> mutate(label = gene_id)
}

# Check of the contrast direction: positive log2FC should mean higher in ileum
nc <- counts(dds, normalized = TRUE)
ile <- meta$sample_id[meta$tissue == "Ileum"]
col <- meta$sample_id[meta$tissue == "Colon"]
obs_lfc <- log2((rowMeans(nc[, ile]) + 1) / (rowMeans(nc[, col]) + 1))
chk <- res |> filter(!is.na(padj), padj < padj_cut) |>
  mutate(obs = obs_lfc[gene_id])
agree <- mean(sign(chk$log2FoldChange) == sign(chk$obs), na.rm = TRUE)
cat("Direction check: log2FC sign agrees with ileum/colon ratio for",
    round(100 * agree), "% of significant genes\n")
if (agree < 0.8) warning("Direction looks reversed or inconsistent: check the contrast!")

res <- res |>
  mutate(category = case_when(
    !is.na(padj) & padj < padj_cut & log2FoldChange >=  lfc_cut ~ "Higher in ileum",
    !is.na(padj) & padj < padj_cut & log2FoldChange <= -lfc_cut ~ "Higher in colon",
    TRUE ~ "Not significant"))
print(table(res$category))


# ---- 4. Plot 2: volcano plot ----------------------------------------------------

vol <- res |>
  filter(!is.na(padj)) |>
  mutate(neglog10_padj = -log10(pmax(padj, 1e-300)))

lab_genes <- bind_rows(
  vol |> filter(category == "Higher in ileum") |> slice_min(padj, n = n_label, with_ties = FALSE),
  vol |> filter(category == "Higher in colon") |> slice_min(padj, n = n_label, with_ties = FALSE)
)

p_vol <- ggplot(vol, aes(log2FoldChange, neglog10_padj, colour = category)) +
  geom_point(size = 1.4, alpha = 0.7) +
  geom_vline(xintercept = c(-lfc_cut, lfc_cut), linetype = "dashed") +
  geom_hline(yintercept = -log10(padj_cut), linetype = "dashed") +
  scale_colour_manual(values = c("Higher in ileum" = "#a50f15",
                                 "Higher in colon" = "#2166ac",
                                 "Not significant" = "grey70")) +
  labs(x = "log2 fold change (ileum vs colon)",
       y = "-log10 adjusted p-value",
       colour = NULL,
       title = "C. parvum in vivo: ileum vs colon",
       subtitle = paste0("FDR < ", padj_cut, " and |log2FC| >= ", lfc_cut,
                         "; labelled = top ", n_label, " per direction")) +
  theme_bw(base_size = 13) +
  theme(legend.position = "bottom")

if (requireNamespace("ggrepel", quietly = TRUE)) {
  p_vol <- p_vol + ggrepel::geom_text_repel(data = lab_genes, aes(label = label),
                                            size = 3, colour = "black",
                                            max.overlaps = Inf, box.padding = 0.4)
} else {
  p_vol <- p_vol + geom_text(data = lab_genes, aes(label = label), size = 3,
                             colour = "black", check_overlap = TRUE, vjust = -0.6)
}

# print(p_vol)
ggsave(out("2_invivo_volcano.jpg"), p_vol, width = 8, height = 6.5, dpi = 300)


# ---- 5. Plot 3: number of DEGs (diverging bar) ----------------------------------

deg_counts <- tibble(
  definition = c(paste0("FDR < ", padj_cut),
                 paste0("FDR < ", padj_cut, " & |log2FC| >= ", lfc_cut)),
  genes_tested = sum(!is.na(res$padj)),
  up   = c(sum(res$padj < padj_cut & res$log2FoldChange > 0, na.rm = TRUE),
           sum(res$category == "Higher in ileum")),
  down = c(sum(res$padj < padj_cut & res$log2FoldChange < 0, na.rm = TRUE),
           sum(res$category == "Higher in colon"))
)
print(deg_counts)
write.csv(deg_counts, out("invivo_DEG_counts.csv"), row.names = FALSE)

bar_df <- deg_counts |>
  select(definition, up, down) |>
  pivot_longer(c(up, down), names_to = "direction", values_to = "n") |>
  mutate(n_signed  = if_else(direction == "down", -n, n),
         direction = factor(direction, levels = c("down", "up"),
                            labels = c("Higher in colon", "Higher in ileum")),
         definition = factor(definition, levels = rev(deg_counts$definition)))

x_max <- max(bar_df$n) * 1.2

p_bar <- ggplot(bar_df, aes(n_signed, definition, fill = direction)) +
  geom_col(width = 0.6) +
  geom_vline(xintercept = 0) +
  geom_text(aes(label = scales::comma(n),
                hjust = if_else(direction == "Higher in ileum", -0.15, 1.15)), size = 4) +
  scale_fill_manual(values = c("Higher in colon" = "#2166ac", "Higher in ileum" = "#a50f15")) +
  scale_x_continuous(limits = c(-x_max, x_max), labels = function(x) scales::comma(abs(x))) +
  labs(x = "Number of DE genes", y = NULL, fill = NULL,
       title = "C. parvum in vivo: DE genes, ileum vs colon") +
  theme_bw(base_size = 13) +
  theme(legend.position = "bottom", panel.grid.major.y = element_blank())

print(p_bar)
ggsave(out("3_invivo_DEG_counts_barplot.jpg"), p_bar, width = 8, height = 3.8, dpi = 300)


# ---- 6. Plot 4: heatmap of the top DEGs -----------------------------------------

vst <- read.csv(file.path(d, paste0(p, "vst_matrix.csv")), row.names = 1, check.names = FALSE)
stopifnot(all(meta$sample_id %in% colnames(vst)))

sig <- res |> filter(category != "Not significant")
top_up   <- sig |> filter(category == "Higher in ileum") |> slice_min(padj, n = n_heat, with_ties = FALSE)
top_down <- sig |> filter(category == "Higher in colon") |> slice_min(padj, n = n_heat, with_ties = FALSE)
top <- bind_rows(top_up, top_down) |> filter(gene_id %in% rownames(vst))
cat("Genes in heatmap:", nrow(top), "\n")

samples_ordered <- meta |> arrange(tissue, replicate) |> pull(sample_id)
mat <- as.matrix(vst[top$gene_id, samples_ordered])
mat <- t(scale(t(mat)))                      # z-score per gene across the 8 samples
mat <- mat[complete.cases(mat), , drop = FALSE]

row_names <- make.unique(top$label[match(rownames(mat), top$gene_id)])
rownames(mat) <- row_names

ann_col <- data.frame(Tissue = meta$tissue[match(samples_ordered, meta$sample_id)],
                      row.names = samples_ordered)
ann_row <- data.frame(Direction = top$category[match(names(setNames(rownames(mat), rownames(mat))),
                                                     make.unique(top$label))],
                      row.names = rownames(mat))
ann_colours <- list(Tissue = tissue_cols,
                    Direction = c("Higher in ileum" = "#a50f15", "Higher in colon" = "#2166ac"))

pheatmap(mat,
         color = colorRampPalette(c("#2166ac", "white", "#b2182b"))(100),
         annotation_col = ann_col, annotation_row = ann_row,
         annotation_colors = ann_colours,
         cluster_cols = TRUE, cluster_rows = TRUE,
         fontsize_row = 7, fontsize_col = 10,
         main = paste0("Top DE genes per direction (z-score of VST)"),
         filename = out("4_invivo_top_DEGs_heatmap.jpg"), width = 8, height = 10)

write.csv(top |> select(gene_id, label, log2FoldChange, padj, category),
          out("invivo_heatmap_genes.csv"), row.names = FALSE)

list.files(out_dir)