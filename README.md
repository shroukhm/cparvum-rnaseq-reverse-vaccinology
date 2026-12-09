# Antigen Candidate Discovery in *Cryptosporidium parvum*

![Graphical abstract](docs/graphical_abstract.png)

A reproducible transcriptome-guided reverse vaccinology workflow for *Cryptosporidium parvum*, from raw NCBI SRA reads to a prioritised shortlist of antigen candidates. Read processing, alignment, quantification and differential expression run as a **Nextflow DSL2** pipeline on an HPC cluster; time-series clustering and protein feature integration run downstream in R and Python.

The work re-analyses the dual RNA-seq dataset of BioProject [PRJNA1011005](https://www.ncbi.nlm.nih.gov/bioproject/1011005) (Li *et al.*, 2024), focusing on the **parasite arm** of the dual transcriptome.

---

## Research Team

**Horizon Science Communication LLC — Bioinformatics Team**

- Shrouk Hany
- Hesham Abdullah, PhD

---

## Project Background

Cryptosporidiosis is a leading cause of moderate-to-severe diarrhoeal disease in young children and immunocompromised patients. No vaccine is licensed, and the only approved drug, nitazoxanide, performs poorly in the populations that need it most. Classical vaccine development is slowed by the parasite's complex life cycle and by the difficulty of maintaining it continuously in culture.

Reverse vaccinology sidesteps that bottleneck. Instead of starting from the organism, it starts from the genome and transcriptome and asks which proteins are **expressed at the right life-cycle stage**, **exposed to the host immune system**, and **structurally plausible as antigens**. This project applies that logic to a dense *C. parvum* developmental time course.

---

## Project Objectives

1. Rebuild a parasite-only gene expression atlas across the full *in vitro* developmental time course (3–72 hpi).
2. Resolve stage-specific transcriptional programmes using soft (fuzzy) time-series clustering.
3. Compare parasite expression between intestinal niches *in vivo* (ileum vs colon at 12 dpi).
4. Annotate every clustered gene with signal peptide, transmembrane topology, subcellular localisation and protein domains.
5. Integrate expression and protein features into a prioritised shortlist of surface-exposed and secreted antigen candidates.

---

## Study Questions

- Which parasite genes mark the transition from sporozoite to intracellular development, and from asexual replication to sexual commitment?
- Do surface and secreted proteins fall into distinct temporal waves?
- Does the parasite deploy a different transcriptional programme in the ileum than in the colon?
- Which stage-regulated proteins carry the topology expected of an accessible vaccine target?

---

## Study Design

| Group | Time points | Replicates | Runs |
|---|---|---|---|
| *In vitro* infected HCT-8 cells | 3, 6, 12, 24, 36, 48, 72 hpi | 4 | 28 |
| *In vivo* GKO mouse ileum, 12 dpi | — | 4 | 4 |
| *In vivo* GKO mouse colon, 12 dpi | — | 4 | 4 |
| Free sporozoites | — | 1 | 1 |
| **Total processed** | | | **37** |


| Arm | Reference | Libraries |
|---|---|---|
| Host | human **GRCh38** (*in vitro*), mouse **GRCm39** (*in vivo*) | 36 / 37 (free sporozoites carry no host RNA) |
| Parasite | ***C. parvum*** Iowa II (`ASM16534v1`, NCBI RefSeq) | all 37 |

> **Data completeness.** The free-sporozoite condition is represented by a single run (`SRR25855003`); three replicates described in the original submission were not retrievable. Uninfected HCT-8 control runs were not present in the public deposition. Both are carried through to [Limitations](#limitations).

---

## Pipeline Architecture

```
main.nf  (Nextflow DSL2)
│
├── SRA_DOWNLOAD              prefetch + fasterq-dump, cached via storeDir
├── FASTQC_RAW                raw read quality
├── TRIM_FASTP                adapter / quality trimming  (Trim Galore optional)
├── FASTQC_TRIM               post-trim quality
│
├── HOST ARM                              ├── PARASITE ARM
│   ├── STAR_INDEX_HOST                   │   ├── GFF3_TO_GTF
│   ├── STAR_ALIGN_HOST                   │   ├── STAR_INDEX_PARASITE
│   ├── SAMTOOLS_STATS_HOST               │   ├── STAR_ALIGN_PARASITE
│   ├── FEATURECOUNTS_HOST                │   ├── FEATURECOUNTS_PARASITE
│   └── MERGE_COUNTS_HOST                 │   ├── MERGE_COUNTS_PARASITE
│                                         │   └── PARASITE_BURDEN
│
├── DESEQ2                    five isolated analyses (see below)
└── MULTIQC                   aggregated QC report
        │
        ▼  handover to downstream analysis
├── Mfuzz soft time-series clustering   (in vitro, 3 hpi baseline)
├── CDS → protein translation
└── SignalP · DeepTMHMM · DeepLoc · InterProScan  →  feature integration
```

### Design decisions

**Separate alignment, not a concatenated reference.** Host and parasite reads are aligned independently against their own STAR indices rather than against a merged genome. This keeps the two arms fully decoupled, allows arm-specific alignment parameters, and lets either arm be re-run alone.

**Strandedness is inferred, not assumed.** Each library's strandedness is derived from its own STAR `ReadsPerGene.out.tab` columns and passed to featureCounts as `-s 0/1/2`, so a mis-set library protocol cannot silently zero out the counts.

**Parasite burden is tracked explicitly.** `parasite_burden.py` records the percentage of reads mapping to *C. parvum* per sample, giving a direct readout of infection intensity across the time course.


### Reference genomes

| Organism | Source | Release |
|---|---|---|
| *Homo sapiens* (GRCh38) | GENCODE | 47 |
| *Mus musculus* (GRCm39) | GENCODE | M36 |
| *Cryptosporidium parvum* Iowa II | NCBI RefSeq | `GCF_000165345.1_ASM16534v1` |

> **Note on the parasite reference source.** The pipeline was originally written against CryptoDB release 68, but `cryptodb.org` proved unreachable from the cluster — TLS handshake failures over HTTPS, connection resets over HTTP, and User-Agent filtering on the default `curl`/`wget` clients. The equivalent Ensembl Protists path returned 404. The reference was therefore obtained from **NCBI RefSeq**, which hosts the same ASM16534v1 assembly of *C. parvum* Iowa II. Sequence identifiers throughout this project are RefSeq accessions (`NC_006980.1`–`NC_006987.1`); the local filenames retain the `CparvumIOWA-ATCC` prefix for historical reasons, and the GFF-to-GTF helper keeps its original name.

---

## Results Showcase

### 1. Sequencing and alignment quality
 
All 37 libraries (2 × 150 bp, paired-end) passed FastQC, were trimmed with fastp and aggregated with MultiQC into [`results/qc/multiqc_report.html`](results/qc/multiqc_report.html).
 
- **Host alignment is high and consistent.** Uniquely mapped rates run **85.6 – 96.8 %**, with the *in vitro* human libraries clustering near 96.5 % and the *in vivo* mouse libraries at 86 – 90 %.
- **featureCounts assignment** sits around **75 %** for host libraries and **85 %** for parasite libraries.
- Library depth is **18.5 – 27.8 M read pairs** per sample after trimming.
- *In vivo*, uniquely mapped parasite reads are **≤ 0.1 %** in colon and **1.8 – 3.5 %** in ileum at 12 dpi, consistent with the ileum being the primary infection site.
 
### 2. Parasite transcript recovery across the time course
 
![Parasite fraction of total reads](docs/figures/parasite_fraction_vs_time.jpg)
 
Parasite reads climb from ~0.03 % of the library at 3 hpi to a peak near 1.1 % at 48 hpi, then fall back as the culture lyses. Detectable parasite genes follow the same curve (~150 → ~2,800 → ~1,000), so statistical power is strongly unequal across time points.
 
![Transcripts detected vs sporozoite reference](docs/figures/transcripts_detected_vs_time.jpg)
 
At a stringent threshold (≥ 100 reads) the free-sporozoite library detects ~2,300 genes against a maximum of ~520 at any *in vitro* point — a library-composition effect, since sporozoites carry no competing host RNA. This is why the sporozoite contrast is analysed separately and excluded from `cparvum_invitro_ref_3hpi`.
 
### 3. Sample structure — *in vitro* time course
 
![PCA of in vitro samples](docs/figures/invitro_ref_3hpi_PCA.png)

Principal component analysis of VST-transformed parasite counts separates the time course cleanly. **PC1 captures 76 % of the variance and PC2 a further 15 %**, together describing 91 % of the structure in the data. Replicates group tightly and the samples trace a continuous developmental trajectory: 3 h and 6 h sit adjacent, 24 h and 36 h are closely apposed, and 72 h is the most distant point along PC1. One replicate (`Infected_12h_rep2`) is displaced along PC2 relative to the other three 12 h replicates but was retained, as its overall profile remains consistent with its group.

### 3. Differential expression

Five isolated DESeq2 analyses are run, each in its own task directory and published to its own output folder so results cannot mix. Three of them form the parasite arm analysed here.

| Analysis ID | Organism | Setting | Baseline | Contrasts |
|---|---|---|---|---|
| `host_human` | Human | *in vitro* | `Infected_3h` | 6, 12, 24, 36, 48, 72 h vs 3 h + LRT |
| `host_mouse` | Mouse | *in vivo* | `colon` | ileum vs colon |
| **`cparvum_invitro_ref_3hpi`** | *C. parvum* | *in vitro* | `Infected_3h` | 6, 12, 24, 36, 48, 72 h vs 3 h + LRT — balanced time course, sporozoite excluded |
| **`cparvum_invitro_ref_sporozoite`** | *C. parvum* | *in vitro* | `Sporozoite` | each time point vs sporozoite — extracellular vs intracellular stages |
| **`cparvum_invivo`** | *C. parvum* | *in vivo* | `colon` | ileum vs colon at 12 dpi |

Significance thresholds are **FDR < 0.05** and **\|log2FC\| ≥ 1** throughout. Each analysis publishes the DESeqDataSet object, normalised and VST matrices, PCA and sample-distance plots, per-contrast result tables, MA plots and a DE summary.

<!-- FIGURE: DEG barplot (up/down per contrast) for cparvum_invitro_ref_3hpi -->
<!-- FIGURE: volcano plot for a representative in vitro contrast, e.g. 72h vs 3h -->
<!-- FIGURE: parasite_fraction_vs_time -->

#### *In vitro*: developmental time course
 
![DE gene counts per contrast](docs/figures/DEG_diverging_barplot_both.jpg)
 
Against the 3 hpi baseline, the number of differentially expressed genes rises steadily with development — from 73 at 6 hpi to a maximum of **2,172 at 48 hpi** — then falls back at 72 hpi, mirroring the parasite recovery curve above. Against the free sporozoite the counts are far higher at every point, already exceeding 1,000 at 3 hpi, reflecting the wholesale transcriptional reprogramming that accompanies host-cell entry.
 
Both contrast sets are **strongly skewed towards up-regulation** (2,040 up against 132 down at 48 hpi). Part of this is biological — intracellular development activates most of the genome — but part is a detection effect: with only ~150 parasite genes detectable at 3 hpi, many genes have little signal in the baseline and can only move upwards.
 
![Volcano plot, 48 hpi vs 3 hpi](docs/figures/invitro_volcano_48h_vs_3h.jpg)
 
The 48 hpi contrast shows the pattern most clearly: a broad, heavily populated up-regulated arm extending beyond log2FC 8, against a compact down-regulated set. The most significant down-regulated genes (`cgd7_480`, `cgd6_2600`, `cgd1_640`) are candidate early-invasion transcripts that are switched off once intracellular development is established.

#### *In vivo*: ileum vs colon

![In vivo volcano plot](docs/figures/invivo_volcano.png)

The parasite transcriptome is **largely stable between the two intestinal niches**: only a small set of genes clears both thresholds. The strongest single signal is `cgd7_7`, markedly higher in colon.

![In vivo top DEG heatmap](docs/figures/invivo_top_DEGs_heatmap.png)

The top differentially expressed genes nonetheless separate the two tissues by unsupervised clustering, with all four ileum replicates grouping apart from all four colon replicates — a modest but internally consistent niche effect.

### 4. Time-series clustering (Mfuzz)

![Mfuzz clusters](docs/figures/mfuzz_clusters.png)

Soft clustering of the *in vitro* time course resolved **six temporal expression programmes**. Core genes (membership ≥ 0.5, n = 988) are plotted; the full annotated membership table covers **1,150 genes** 
| Cluster | Core genes | Assigned stage | Interpretation |
|---|---|---|---|
| 3 | 116 | Sporozoite | Early-stage transcripts that decline after host-cell invasion |
| 1 | 139 | Invasion / trophozoite | Host-cell attachment, invasion and early intracellular development |
| 4 | 196 | Merogony | Asexual replication, including DNA replication and merozoite production |
| 6 | 158 | Sexual commitment / early gamont | Early sexual differentiation, potentially including the male developmental programme |
| 2 | 212 | Late sexual development | Rising expression of sexual-development and oocyst-related genes |
| 5 | 167 | Female gamont / oocyst wall | Female differentiation and oocyst wall-associated gene expression |

The six profiles reproduce the expected progression of the *C. parvum* life cycle in culture: a monotonic decline in cluster 3, intermediate peaks in clusters 1 and 6, and sharp late induction in clusters 2 and 5. Stage assignment follows published *in vitro* developmental timing (Parasitology Research, 2023).

### 5. Protein feature annotation

Each clustered gene was translated and annotated for the features that govern immune accessibility.

| Feature | Tool | Columns in the membership table |
|---|---|---|
| Signal peptide | SignalP | `Signal_Peptide`, `Signal_Peptide_Cleavage` |
| Transmembrane topology | DeepTMHMM | `TMH_Count`, `TMH_Coordinates` |
| Subcellular localisation | DeepLoc 2.1 | `DeepLoc_Localization`, `DeepLoc_Signals`, `DeepLoc_Membrane_type` |
| Domains, GO and pathways | InterProScan | `GO_terms`, `KEGG_pathways` |

Across the 1,150 annotated genes:

| Feature | Genes |
|---|---|
| Predicted signal peptide | 164 |
| At least one transmembrane helix | 444 |
| DeepLoc: extracellular | 150 |
| DeepLoc: cell membrane | 42 |
| **Satisfying at least one surface or secretion criterion** | **562** |

Those 562 genes form the working pool entering candidate prioritisation.

<!-- FIGURE: stacked bar of localisation categories per cluster, or signal-peptide / TMH counts per cluster -->

---

## Planned Downstream

Antigen candidate prioritisation integrates the expression and protein-feature layers into a ranked shortlist: filtering on surface exposure or secretion, weighting by stage specificity and cluster membership, and excluding host-homologous proteins. Immunoinformatic characterisation of the shortlist — B-cell and T-cell epitope prediction, antigenicity and allergenicity scoring — follows.

---

## Repository Structure

```
.
├── main.nf                          Nextflow DSL2 entry point
├── nextflow.config                  parameters, executor and resource profiles
├── submit_cparvum_rnaseq.sh         SLURM submission script
├── prepare_references.sh            reference download (GENCODE + NCBI RefSeq)
├── assets/
│   └── samplesheet_PRJNA1011005.csv
├── bin/
│   ├── cryptodb_gff3_to_gtf.py      parasite GFF → GTF, ncRNA genes retained
│   ├── merge_featurecounts.py       per-sample counts → counts / TPM / FPKM matrices
│   ├── parasite_burden.py           % reads mapping to C. parvum per sample
│   └── deseq2_analysis.R            isolated DESeq2 analysis per contrast set
├── envs/
│   ├── deseq2_env.yml
│   └── multiqc_env.yml
├── downstream/
│   ├── mfuzz_timeseries.R           soft clustering of the in vitro time course
│   ├── extract_proteins.py          CDS → protein FASTA
│   └── merge_protein_features.py    SignalP + DeepTMHMM + DeepLoc + InterProScan
├── results/
│   ├── qc/                          MultiQC report
│   ├── differential_expression/     figures per analysis
│   ├── clustering/                  Mfuzz figures + annotated membership table
│   └── protein_features/            feature summaries
└── docs/
    ├── graphical_abstract.png
    └── figures/
```

Raw reads, BAM files, reference genomes and STAR indices are **not** tracked here. All inputs are publicly retrievable, and `prepare_references.sh` reconstructs the reference set.

---

## Usage

### Prerequisites

- Nextflow ≥ 22.10
- Conda or Mamba
- SLURM-managed HPC cluster
- Approximately 30 GB for references, plus scratch for FASTQ and BAM

---

## Tools and References

| Tool | Version | Use |
|---|---|---|
| Nextflow | ≥ 22.10.0 (DSL2) | workflow orchestration |
| SRA Toolkit | 3.0.0 | read retrieval from NCBI SRA |
| FastQC | 0.11.5 | read quality assessment |
| fastp | 0.23.2 | adapter and quality trimming |
| STAR | 2.7.11b | splice-aware alignment |
| SAMtools | 1.21 | BAM sorting, indexing, statistics |
| featureCounts (Subread) | 2.0.5 | gene-level quantification |
| MultiQC | 1.35 | QC aggregation |
| R | 4.5.3 | downstream statistical analysis |
| DESeq2 | Bioconductor | differential expression, VST |
| Mfuzz | Bioconductor | soft time-series clustering |
| SignalP | — | signal peptide prediction |
| DeepTMHMM | — | transmembrane topology |
| [DeepLoc](https://services.healthtech.dtu.dk/services/DeepLoc-2.1/) | 2.1 | subcellular localisation |
| InterProScan | — | protein domains, GO and pathway terms |

### Tool choices against the original publication

Li *et al.* (2024) used FastQC → STAR 2.7.9a → RSEM (FPKM) → ggplot2/qqman.

| Step | Publication | Here | Rationale |
|---|---|---|---|
| Trimming | not reported | fastp 0.23.2 | required for 2 × 150 bp data |
| Alignment | STAR 2.7.9a | STAR 2.7.11b | same aligner; organism-specific intron limits |
| Quantification | RSEM FPKM | featureCounts + TPM/FPKM | DESeq2 requires integer counts; TPM/FPKM retained for comparison |
| Differential expression | FPKM comparison | DESeq2 (Wald + LRT) | negative-binomial model with replicates |
| Parasite load | — | `parasite_burden.py` | tracks infection intensity across the time course |

The publication mapped to its own IIdA20G1-HLJ assembly (`SRR15694560`), which has no public annotation. This pipeline uses the annotated **Iowa II `ASM16534v1`** assembly from NCBI RefSeq.

---

## Limitations

- **The sporozoite comparison is unreplicated.** `cparvum_invitro_ref_sporozoite` rests on a single sporozoite run, so within-group dispersion cannot be estimated. Its fold changes are treated as exploratory and are not a sole basis for candidate selection.
- **No uninfected control.** Uninfected HCT-8 runs were unavailable, so host-response baselines cannot be established. This does not affect the parasite-arm analysis presented here.
- **Low parasite read fraction at early time points.** Parasite reads are a small percentage of each library before 24 hpi, limiting power for lowly expressed parasite genes at those points.
- **Reference mismatch with the source publication.** Expression is quantified against the Iowa II `ASM16534v1` assembly rather than the IIdA20G1-HLJ isolate actually sequenced; strain-divergent loci may be under-quantified.
- **Annotation completeness.** A substantial share of the *C. parvum* proteome is hypothetical, so domain-level annotation is sparse. Cluster assignment and predicted topology therefore carry more weight than functional labels in prioritisation.
- **Predicted, not experimental, features.** Signal peptides, topology and localisation are computational predictions requiring experimental confirmation.

---

## Dataset

| Resource | Accession |
|---|---|
| BioProject | [PRJNA1011005](https://www.ncbi.nlm.nih.gov/bioproject/1011005) |
| *C. parvum* reference | [`GCF_000165345.1_ASM16534v1`](https://ftp.ncbi.nlm.nih.gov/genomes/all/GCF/000/165/345/GCF_000165345.1_ASM16534v1/) (NCBI RefSeq, Iowa II) |

---

## References

1. Li M, Yang F, *et al.* (2024). Variant surface protein GP60 contributes to host infectivity of *Cryptosporidium parvum*. *Communications Biology* **7**: 1175. https://www.nature.com/articles/s42003-024-06885-0
2. *Parasitology Research* (2023). *In vitro* developmental stage timing of *Cryptosporidium parvum*. https://doi.org/10.1007/s00436-023-07979-0
3. Li M, *et al.* (2022). GP900 in *Cryptosporidium parvum*. *Parasites & Vectors*. https://doi.org/10.1186/s13071-022-05286-8

---

## Contributors and Affiliation

This project is associated with **Horizon Science Communication LLC**.

### Contributors

**Shrouk Hany**

- Email: `shroukhany219@gmail.com`
- GitHub: [shroukhm](https://github.com/shroukhm)
- LinkedIn: [Shrouk Hany](https://www.linkedin.com/in/shrouk-hany/)

**Dr. Hesham Abdullah**

- Email: `ceo@horizon-sci-comm.us`
- GitHub: [HABIOTECH](https://github.com/HABIOTECH)
- LinkedIn: [Dr. Hesham Abdullah](https://www.linkedin.com/in/hesham-abdullah-40bab1190/)

### Organization

**Horizon Science Communication LLC** — [Website](https://www.horizon-sci-comm.us/)

---

## License

Released under the MIT License. See [LICENSE](LICENSE).
