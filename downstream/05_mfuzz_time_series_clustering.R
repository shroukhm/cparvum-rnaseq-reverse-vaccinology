# =============================================================================
# C. parvum in vitro (ref_3hpi): time-series clustering with Mfuzz
# Genes: LRT time-course significant genes with a minimum expression level
# Values: mean VST per time point (replicates averaged), then standardised
# Output folder: invitro_ref_3hpi_time_series_clustering (created automatically)
# =============================================================================

library(DESeq2)
library(Mfuzz)
library(Biobase)
library(tidyverse)

setwd("D:/shrouk/internships/Horizon/C.parvum/Dual RNA-seq Analysis of Cryptosporidium parvum Infection/cparvum_rnaseq_results/06_differential_expression")

d <- "cparvum_invitro_ref_3hpi"
p <- "cparvum_invitro_ref_3hpi_"

out_dir <- "invitro_ref_3hpi_time_series_clustering"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
out <- function(filename) file.path(out_dir, filename)

set.seed(123)   # fuzzy c-means starts from random centers; fixes reproducibility


# ---- 1. Load data ----------------------------------------------------------------

dds  <- readRDS(file.path(d, paste0(p, "dds.rds")))
meta <- as.data.frame(colData(dds)) |>
  select(sample_id, time_h, replicate)

# VST matrix (rows = genes, columns = samples)
vst <- read.csv(file.path(d, paste0(p, "vst_matrix.csv")),
                row.names = 1, check.names = FALSE)
head(vst[, 1:4])                              # check: rows are genes, columns are samples
stopifnot(all(meta$sample_id %in% colnames(vst)))
vst <- vst[, meta$sample_id]

# LRT results across the whole time course
lrt <- read.csv(file.path(d, paste0(p, "LRT_time_course_significant.csv")))
names(lrt)[1] <- "gene_id"                    # first column = gene identifier
head(lrt)
stopifnot("padj" %in% names(lrt))


# ---- 2. Select genes to cluster ----------------------------------------------------

padj_cut      <- 0.05    # significant change over time (LRT)
min_mean_norm <- 20      # keep genes with mean normalized count >= 20 at >= 1 time point

norm_counts <- counts(dds, normalized = TRUE)

# Mean normalized count per gene at each time point
tp_mean_norm <- sapply(
  split(meta$sample_id, meta$time_h),
  function(s) rowMeans(norm_counts[, s, drop = FALSE])
)
max_tp_mean <- apply(tp_mean_norm, 1, max)

sig_genes <- lrt$gene_id[!is.na(lrt$padj) & lrt$padj < padj_cut]
keep <- Reduce(intersect, list(sig_genes,
                               names(max_tp_mean)[max_tp_mean >= min_mean_norm],
                               rownames(vst)))

cat("LRT significant genes:", length(sig_genes), "\n")
cat("Genes kept for clustering:", length(keep), "\n")


# ---- 3. Average VST per time point and build the ExpressionSet ----------------

times <- sort(unique(meta$time_h))

vst_tp <- sapply(times, function(t) {
  rowMeans(vst[keep, meta$sample_id[meta$time_h == t], drop = FALSE])
})
colnames(vst_tp) <- paste0(times, "h")

eset   <- ExpressionSet(assayData = as.matrix(vst_tp))
eset_s <- standardise(eset)                   # z-score per gene: clusters by SHAPE, not level

m1 <- mestimate(eset_s)                       # estimate the fuzzifier m
cat("Estimated fuzzifier m =", round(m1, 3), "\n")


# ---- 4. Choose the number of clusters ----------------------------------------------

# Minimum centroid distance (Dmin): look for where the curve flattens (elbow)
# before clusters start to collapse onto each other.
c_range <- 2:12
dmin <- Dmin(eset_s, m = m1, crange = c_range, repeats = 3, visu = FALSE)

dmin_df <- tibble(n_clusters = c_range, min_centroid_distance = dmin)
print(dmin_df)
write.csv(dmin_df, out("Dmin_vs_number_of_clusters.csv"), row.names = FALSE)

p_dmin <- ggplot(dmin_df, aes(n_clusters, min_centroid_distance)) +
  geom_line(linewidth = 1) + geom_point(size = 3) +
  scale_x_continuous(breaks = c_range) +
  labs(x = "Number of clusters (c)", y = "Minimum centroid distance",
       title = "Choosing the number of clusters (Mfuzz)") +
  theme_bw(base_size = 13)
print(p_dmin)
ggsave(out("Dmin_plot.jpg"), p_dmin, width = 6.5, height = 4.5, dpi = 300)


# ---- 5. Run Mfuzz -------------------------------------------------------------------

n_clusters <- 6          # <<< set this after checking the Dmin plot (try several values)
cl <- mfuzz(eset_s, c = n_clusters, m = m1)

membership_tbl <- tibble(
  gene_id        = rownames(cl$membership),
  cluster        = as.integer(cl$cluster[rownames(cl$membership)]),
  max_membership = apply(cl$membership, 1, max)
) |>
  arrange(cluster, desc(max_membership))

# Cluster sizes (all genes and "core" genes with membership >= 0.5)
min_mem <- 0.5
print(membership_tbl |>
        group_by(cluster) |>
        summarise(n_genes = n(),
                  n_core_genes = sum(max_membership >= min_mem),
                  .groups = "drop"))

write.csv(membership_tbl, out("cluster_membership.csv"), row.names = FALSE)
saveRDS(cl, out("mfuzz_result.rds"))


# ---- 6. Plot the clusters ------------------------------------------------------------

# Standardised profiles of core genes, coloured by membership; black line = cluster centre
std_long <- exprs(eset_s) |>
  as.data.frame() |>
  rownames_to_column("gene_id") |>
  pivot_longer(-gene_id, names_to = "time", values_to = "z") |>
  mutate(time = factor(time, levels = colnames(vst_tp))) |>
  left_join(membership_tbl, by = "gene_id") |>
  filter(max_membership >= min_mem)

cluster_labels <- membership_tbl |>
  group_by(cluster) |>
  summarise(n_core = sum(max_membership >= min_mem), .groups = "drop") |>
  mutate(label = paste0("Cluster ", cluster, " (n = ", n_core, ")"))

std_long <- std_long |>
  left_join(cluster_labels, by = "cluster")

centers_long <- cl$centers |>
  as.data.frame() |>
  rownames_to_column("cluster") |>
  mutate(cluster = as.integer(cluster)) |>
  pivot_longer(-cluster, names_to = "time", values_to = "z") |>
  mutate(time = factor(time, levels = colnames(vst_tp))) |>
  left_join(cluster_labels, by = "cluster")

p_cl <- ggplot() +
  geom_line(data = std_long,
            aes(time, z, group = gene_id, colour = max_membership),
            alpha = 0.5, linewidth = 0.4) +
  geom_line(data = centers_long,
            aes(time, z, group = cluster), colour = "black", linewidth = 1.2) +
  facet_wrap(~ label) +
  scale_colour_viridis_c(option = "plasma", limits = c(min_mem, 1), name = "Membership") +
  labs(x = "Hours post-infection (hpi)",
       y = "Standardised expression (z-score of mean VST)",
       title = "C. parvum time-series clusters (Mfuzz)",
       subtitle = paste0("Core genes (membership >= ", min_mem,
                         "); black = cluster centre; time points drawn equally spaced")) +
  theme_bw(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))

print(p_cl)
ggsave(out("mfuzz_clusters.jpg"), p_cl, width = 10, height = 6.5, dpi = 300)

list.files(out_dir)
