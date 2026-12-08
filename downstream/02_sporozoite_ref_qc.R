# =============================================================================
# C. parvum in vitro: transcripts over time and change vs free sporozoites
# Input folder : cparvum_invitro_ref_sporozoite
# Output folder: sporozoite_ref_time_course_QC  (created automatically)
# Contrast direction: Infected_Xh vs Sporozoite
#   log2FC > 0 -> higher in infected parasites than in sporozoites
#   log2FC < 0 -> higher in sporozoites than in infected parasites
# =============================================================================

library(DESeq2)
library(tidyverse)

d <- "cparvum_invitro_ref_sporozoite"        # input folder (pipeline results)

# ---- Output folder -------------------------------------------------------------
# All tables and figures from this script are saved here, so they are kept
# separate from the other analysis outputs.
out_dir <- "sporozoite_ref_time_course_QC"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# Helper: build a path inside the output folder
out <- function(filename) file.path(out_dir, filename)


# ---- 1. Load raw counts and build sample metadata ----------------------------

dds <- readRDS(file.path(d, paste0(p, "dds.rds")))
raw <- counts(dds)                          # RAW counts (not normalized)

# Parse time point and replicate from the sample names
meta <- tibble(sample = colnames(raw)) |>
  mutate(
    is_spz    = str_detect(tolower(sample), "sporozoite"),
    hpi       = as.numeric(str_extract(sample, "\\d+(?=h)")),   # NA for sporozoite
    replicate = str_extract(sample, "(?<=rep)\\d+")
  )

print(meta, n = Inf)                        # check: 1 sporozoite + 28 infected samples
cat("Genes in count matrix:", nrow(raw), "\n")


# ---- 2. Number of transcripts detected per sample (slide-style plot) ---------

# A transcript (gene) counts as detected if it has >= t raw reads.
# Several thresholds are shown, similar to the multiple series in the slide.
thresholds <- c(1, 10, 100)

det_long <- map_dfr(thresholds, function(t) {
  meta |>
    mutate(threshold = t,
           n_genes   = colSums(raw >= t)[sample])
}) |>
  mutate(thr_label = factor(paste0(">= ", threshold, " reads"),
                            levels = paste0(">= ", thresholds, " reads")))

# Time-course samples only (infected)
tc <- det_long |> filter(!is_spz)

# Free sporozoite (single library) is used as a horizontal reference level
spz <- det_long |> filter(is_spz)

# Mean across the 4 replicates per time point and threshold
tc_mean <- tc |>
  group_by(hpi, thr_label) |>
  summarise(n_genes = mean(n_genes), .groups = "drop")

# Table of values (mean per time point; sporozoite shown separately)
det_table <- tc_mean |>
  mutate(n_genes = round(n_genes)) |>
  pivot_wider(names_from = thr_label, values_from = n_genes)
print(det_table)

spz_table <- spz |>
  select(sample, thr_label, n_genes) |>
  pivot_wider(names_from = thr_label, values_from = n_genes)
print(spz_table)

write.csv(det_table, out("transcripts_detected_by_time.csv"), row.names = FALSE)
write.csv(spz_table, out("transcripts_detected_sporozoite.csv"), row.names = FALSE)
write.csv(det_long,  out("transcripts_detected_per_sample.csv"), row.names = FALSE)

# Thin lines = individual replicates (replicate 1-4 joined across time, visual aid only)
# Thick lines = mean; dashed horizontal line = free sporozoite
p_det <- ggplot() +
  geom_line(data = tc,
            aes(hpi, n_genes, group = interaction(replicate, thr_label),
                colour = thr_label),
            alpha = 0.3, linewidth = 0.5) +
  geom_line(data = tc_mean,
            aes(hpi, n_genes, colour = thr_label), linewidth = 1.3) +
  geom_point(data = tc_mean,
             aes(hpi, n_genes, colour = thr_label), size = 3) +
  geom_hline(data = spz,
             aes(yintercept = n_genes, colour = thr_label),
             linetype = "dashed", linewidth = 0.8) +
  scale_x_continuous(breaks = sort(unique(tc$hpi))) +
  scale_y_continuous(labels = scales::comma) +
  labs(x = "Hours post-infection (hpi)",
       y = "Number of parasite transcripts (genes) detected",
       colour = "Threshold",
       title = "C. parvum transcripts detected over time (in vitro)",
       subtitle = "Dashed lines = free sporozoite library (reference level)") +
  theme_bw(base_size = 13) +
  theme(legend.position = "bottom")

print(p_det)
ggsave(out("transcripts_detected_vs_time.jpg"), p_det,
       width = 7.5, height = 5.5, dpi = 300)


