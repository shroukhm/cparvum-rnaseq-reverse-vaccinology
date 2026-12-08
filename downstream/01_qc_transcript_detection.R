
# =============================================================================
# C. parvum In Vitro Time Course: QC and Transcript Detection
#
# Cell model: HTC-8 infected cells
# Time points: 3, 6, 12, 24, 36, 48, 72 hpi
# Replicates: 4 per time point
#
# Analysis:
# 1. Total parasite reads
# 2. Number of detected parasite genes
# 3. Parasite reads as a percentage of total sequenced reads
# 4. QC summary table (total reads, detected replicates, mean and SD)
#
# Note:
# Raw counts are used for parasite reads and gene detection.
# =============================================================================


# ---- 1. Load required packages -----------------------------------------------

library(DESeq2)
library(tidyverse)


# ---- 2. Load DESeq2 object ----------------------------------------------------

dds <- readRDS(
  "cparvum_invitro_ref_3hpi/cparvum_invitro_ref_3hpi_dds.rds"
)

# Extract raw count matrix
raw <- counts(dds)

# Extract sample metadata
meta <- as.data.frame(colData(dds)) |>
  select(sample_id, run, time_h, replicate)

# Check sample names
stopifnot(all(meta$sample_id %in% colnames(raw)))


# ---- 3. Calculate parasite reads and detected genes per sample ---------------

# A gene is considered detected if it has at least 10 raw reads.
min_gene_reads <- 10

meta <- meta |>
  mutate(
    # Total raw parasite reads per sample
    parasite_reads = colSums(raw)[sample_id],
    
    # Number of parasite genes with >= 10 reads
    genes_detected = colSums(raw >= min_gene_reads)[sample_id]
  )

# Save initial per-sample results
write.csv(
  meta,
  "parasite_per_sample_QC.csv",
  row.names = FALSE
)


# ---- 4. Load MultiQC sequencing statistics ------------------------------------

mqc <- read.delim(
  "../07_multiqc/C.parvum-dual-RNA-seq-PRJNA1011005_multiqc_report_data/multiqc_general_stats.txt",
  check.names = FALSE
)

# Keep parasite (.cp) rows and recover original sample IDs.
# MultiQC read values are in millions, so multiply by 1e6.

mqc_cp <- mqc |>
  filter(str_detect(Sample, "\\.cp$")) |>
  transmute(
    sample_id = str_remove(Sample, "\\.cp$"),
    
    # Total reads given to STAR
    total_reads = `star-total_reads` * 1e6,
    
    # Reads mapped to the C. parvum genome
    parasite_mapped = `star-mapped` * 1e6,
    
    # Reads assigned to C. parvum genes
    parasite_assigned = `featurecounts-Assigned` * 1e6
  )


# ---- 5. Match DESeq2 and MultiQC data -----------------------------------------

# Check for samples missing from MultiQC
missing_samples <- setdiff(meta$sample_id, mqc_cp$sample_id)

if (length(missing_samples) > 0) {
  stop(
    "Samples missing from MultiQC: ",
    paste(missing_samples, collapse = ", ")
  )
}

# Merge sequencing statistics with DESeq2 data
meta2 <- meta |>
  left_join(mqc_cp, by = "sample_id") |>
  mutate(
    # Percentage of parasite-assigned reads relative to total reads
    parasite_pct = 100 * parasite_reads / total_reads
  )

# Check sequencing information
stopifnot(
  !any(is.na(meta2$total_reads)),
  all(meta2$total_reads > 0),
  all(is.finite(meta2$parasite_pct))
)


# ---- 6. Check number of replicates per time point ----------------------------

n_expected_replicates <- 4

replicate_check <- meta2 |>
  group_by(time_h) |>
  summarise(
    n_replicates = n(),
    .groups = "drop"
  )

print(replicate_check)

if (any(replicate_check$n_replicates != n_expected_replicates)) {
  warning("Some time points do not have exactly 4 replicates!")
}


# ---- 7. Calculate summary statistics per time point --------------------------

summary_tbl <- meta2 |>
  group_by(time_h) |>
  summarise(
    
    # Number of replicates
    n_replicates = n(),
    
    # Sum of parasite reads across the 4 replicates
    total_parasite_reads = sum(parasite_reads),
    
    # Number of replicates with detectable parasite reads
    detected_replicates = sum(parasite_reads > 0),
    
    # Sum of total sequenced reads across replicates
    total_sequenced_reads = sum(total_reads),
    
    # Parasite reads: Mean and SD
    reads_mean = mean(parasite_reads),
    reads_sd = sd(parasite_reads),
    
    # Detected genes: Mean and SD
    genes_mean = mean(genes_detected),
    genes_sd = sd(genes_detected),
    
    # Parasite read percentage: Mean and SD
    pct_mean = mean(parasite_pct),
    pct_sd = sd(parasite_pct),
    
    .groups = "drop"
  ) |>
  arrange(time_h)

# Round summary values for reporting
summary_tbl <- summary_tbl |>
  mutate(
    reads_mean = round(reads_mean),
    reads_sd = round(reads_sd),
    
    genes_mean = round(genes_mean),
    genes_sd = round(genes_sd),
    
    pct_mean = round(pct_mean, 3),
    pct_sd = round(pct_sd, 3)
  )

# Display numerical summary
print(summary_tbl, width = Inf)

# Save numerical summary
write.csv(
  summary_tbl,
  "parasite_time_summary.csv",
  row.names = FALSE
)


# ---- 8. Create final QC table -------------------------------------------------

# Each column represents one time point.
#
# Total parasite reads are displayed with the number of detected replicates.
# Example: 150,000 (3/4)
#
# Mean and SD are calculated across the 4 replicates.

table_wide <- summary_tbl |>
  
  mutate(
    time_label = paste0(time_h, " hpi"),
    
    # Total parasite reads + detected replicates
    total_reads_display = paste0(
      scales::comma(total_parasite_reads),
      " (",
      detected_replicates,
      "/",
      n_expected_replicates,
      ")"
    ),
    
    # Total sequenced reads
    sequenced_reads_display = scales::comma(
      round(total_sequenced_reads)
    ),
    
    # Mean and SD of parasite reads
    mean_reads_display = scales::comma(reads_mean),
    sd_reads_display = scales::comma(reads_sd),
    
    # Mean and SD of detected genes
    mean_genes_display = scales::comma(genes_mean),
    sd_genes_display = scales::comma(genes_sd),
    
    # Mean and SD of parasite read percentage
    mean_pct_display = paste0(pct_mean, "%"),
    sd_pct_display = paste0(pct_sd, "%")
  ) |>
  
  select(
    time_label,
    total_reads_display,
    sequenced_reads_display,
    mean_reads_display,
    sd_reads_display,
    mean_genes_display,
    sd_genes_display,
    mean_pct_display,
    sd_pct_display
  ) |>
  
  pivot_longer(
    cols = -time_label,
    names_to = "Metric",
    values_to = "Value"
  ) |>
  
  mutate(
    Metric = recode(
      Metric,
      
      total_reads_display =
        "Total parasite reads (detected replicates)",
      
      sequenced_reads_display =
        "Total sequenced reads",
      
      mean_reads_display =
        "Mean parasite reads",
      
      sd_reads_display =
        "SD parasite reads",
      
      mean_genes_display =
        "Mean genes detected",
      
      sd_genes_display =
        "SD genes detected",
      
      mean_pct_display =
        "Mean parasite reads (%)",
      
      sd_pct_display =
        "SD parasite reads (%)"
    )
  ) |>
  
  pivot_wider(
    names_from = time_label,
    values_from = Value
  )

# Display final QC table
print(table_wide, width = Inf)

# Save formatted QC table
write.csv(
  table_wide,
  "parasite_QC_table_by_timepoint.csv",
  row.names = FALSE
)


# ---- 9. Plot 1: Total parasite reads over time -------------------------------

# Red lines and points = individual replicates (1-4)
# Black line and points = mean across replicates

p1 <- ggplot() +
  
  geom_line(
    data = meta2,
    aes(
      x = time_h,
      y = parasite_reads,
      group = replicate
    ),
    colour = "#c0504d",
    alpha = 0.4,
    linewidth = 0.6
  ) +
  
  geom_point(
    data = meta2,
    aes(time_h, parasite_reads),
    colour = "#c0504d",
    alpha = 0.6,
    size = 1.8
  ) +
  
  geom_line(
    data = summary_tbl,
    aes(time_h, reads_mean),
    colour = "black",
    linewidth = 1.2
  ) +
  
  geom_point(
    data = summary_tbl,
    aes(time_h, reads_mean),
    colour = "black",
    size = 3
  ) +
  
  scale_x_continuous(
    breaks = sort(unique(meta2$time_h))
  ) +
  
  scale_y_log10(
    labels = scales::comma
  ) +
  
  labs(
    x = "Hours post-infection (hpi)",
    y = "Total parasite reads (raw counts, log10)",
    title = "C. parvum transcript depth (in vitro)"
  ) +
  
  theme_bw(base_size = 13)

print(p1)

ggsave(
  "parasite_total_reads_vs_time.jpg",
  p1,
  width = 7,
  height = 5,
  dpi = 300
)


# ---- 10. Plot 2: Number of detected parasite genes ---------------------------

# Red lines and points = individual replicates
# Black line and points = mean across replicates

p2 <- ggplot() +
  
  geom_line(
    data = meta2,
    aes(
      x = time_h,
      y = genes_detected,
      group = replicate
    ),
    colour = "#c0504d",
    alpha = 0.4,
    linewidth = 0.6
  ) +
  
  geom_point(
    data = meta2,
    aes(time_h, genes_detected),
    colour = "#c0504d",
    alpha = 0.6,
    size = 1.8
  ) +
  
  geom_line(
    data = summary_tbl,
    aes(time_h, genes_mean),
    colour = "black",
    linewidth = 1.2
  ) +
  
  geom_point(
    data = summary_tbl,
    aes(time_h, genes_mean),
    colour = "black",
    size = 3
  ) +
  
  scale_x_continuous(
    breaks = sort(unique(meta2$time_h))
  ) +
  
  labs(
    x = "Hours post-infection (hpi)",
    y = paste0(
      "Parasite genes detected (>= ",
      min_gene_reads,
      " reads)"
    ),
    title = "C. parvum gene detection (in vitro)"
  ) +
  
  theme_bw(base_size = 13)

print(p2)

ggsave(
  "parasite_genes_detected_vs_time.jpg",
  p2,
  width = 7,
  height = 5,
  dpi = 300
)


# ---- 11. Plot 3: Parasite read percentage over time ---------------------------

# Red lines and points = individual replicates
# Black line and points = mean percentage across replicates

p3 <- ggplot() +
  
  geom_line(
    data = meta2,
    aes(
      x = time_h,
      y = parasite_pct,
      group = replicate
    ),
    colour = "#c0504d",
    alpha = 0.4,
    linewidth = 0.6
  ) +
  
  geom_point(
    data = meta2,
    aes(time_h, parasite_pct),
    colour = "#c0504d",
    alpha = 0.6,
    size = 1.8
  ) +
  
  geom_line(
    data = summary_tbl,
    aes(time_h, pct_mean),
    colour = "black",
    linewidth = 1.2
  ) +
  
  geom_point(
    data = summary_tbl,
    aes(time_h, pct_mean),
    colour = "black",
    size = 3
  ) +
  
  scale_x_continuous(
    breaks = sort(unique(meta2$time_h))
  ) +
  
  labs(
    x = "Hours post-infection (hpi)",
    y = "Parasite reads (% of total sequenced reads)",
    title = "C. parvum fraction of total reads (in vitro)"
  ) +
  
  theme_bw(base_size = 13)

print(p3)

ggsave(
  "parasite_fraction_vs_time.jpg",
  p3,
  width = 7,
  height = 5,
  dpi = 300
)


# ---- 12. Save complete per-sample QC results ---------------------------------

write.csv(
  meta2,
  "parasite_per_sample_QC_with_MultiQC.csv",
  row.names = FALSE
)


# =============================================================================
# END OF ANALYSIS
# =============================================================================
