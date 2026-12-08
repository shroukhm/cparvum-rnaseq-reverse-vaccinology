import pandas as pd
from pathlib import Path

main_file   = "cluster_membership_final_annotated.csv"
deeploc_dir = Path("DeepLoc_Analysis")
out_file    = "cluster_membership_final_annotated_DeepLoc.csv"

main = pd.read_csv(main_file)

# ---------- 1) Read and combine the 6 DeepLoc files ----------
dl_list = []
for f in sorted(deeploc_dir.glob("cluster_*_DeepLoc.csv")):
    df = pd.read_csv(f)
    df["DeepLoc_cluster"] = int(f.stem.split("_")[1])   # cluster number from file name
    dl_list.append(df)

if not dl_list:
    raise SystemExit(f"No DeepLoc files found in {deeploc_dir}")
dl = pd.concat(dl_list, ignore_index=True)
print(f"Loaded {len(dl_list)} DeepLoc files, {len(dl)} proteins total")

# Keep columns up to 'Membrane types' only
dl = dl[["Protein_ID", "Localizations", "Signals", "Membrane types", "DeepLoc_cluster"]]
dl = dl.rename(columns={
    "Localizations":  "DeepLoc_Localization",
    "Signals":        "DeepLoc_Signals",
    "Membrane types": "DeepLoc_Membrane_type",
})
dl["Protein_ID"] = dl["Protein_ID"].astype(str).str.strip()
dl = dl.drop_duplicates("Protein_ID")

# ---------- 2) Auto-detect the matching ID column ----------
ids = set(dl["Protein_ID"])
hits = {c: main[c].astype(str).str.strip().isin(ids).sum()
        for c in ["gene_id", "locus_tag", "gene_name"] if c in main.columns}
print("Matches per column:", hits)

key = max(hits, key=hits.get)
if hits[key] == 0:
    print("No matches found!")
    print("Example DeepLoc IDs:", list(ids)[:5])
    print("Example IDs in main file:", main[["gene_id", "locus_tag"]].head().to_dict("records"))
    raise SystemExit
print(f"Merging on column: {key}")

# ---------- 3) Merge ----------
main["_key"] = main[key].astype(str).str.strip()
merged = (main.merge(dl, left_on="_key", right_on="Protein_ID", how="left")
              .drop(columns=["_key", "Protein_ID"]))

# ---------- 4) Old localization column: rename (or drop) ----------
merged = merged.rename(columns={"Subcellular_Localization": "Subcellular_Localization_prior"})
# To remove it completely instead, use:
# merged = merged.drop(columns=["Subcellular_Localization"])

# Place DeepLoc columns right after TMH_Coordinates
new_cols = ["DeepLoc_Localization", "DeepLoc_Signals", "DeepLoc_Membrane_type"]
cols = [c for c in merged.columns if c not in new_cols + ["DeepLoc_cluster"]]
pos = cols.index("TMH_Coordinates") + 1
merged = merged[cols[:pos] + new_cols + cols[pos:] + ["DeepLoc_cluster"]]

# ---------- 5) Sanity checks ----------
n_missing = merged["DeepLoc_Localization"].isna().sum()
print(f"Genes without a DeepLoc result: {n_missing} of {len(merged)}")
print("Biotypes of genes without DeepLoc result:")
print(merged.loc[merged["DeepLoc_Localization"].isna(), "gene_biotype"].value_counts())

mismatch = merged[merged["DeepLoc_cluster"].notna() &
                  (merged["DeepLoc_cluster"] != merged["cluster"])]
print(f"Genes with different cluster numbers between files: {len(mismatch)}")

# If clusters agree everywhere, the extra column is redundant
if len(mismatch) == 0:
    merged = merged.drop(columns=["DeepLoc_cluster"])
else:
    mismatch.to_csv("cluster_mismatch_check.csv", index=False)
    print("Mismatched rows saved to cluster_mismatch_check.csv")

merged.to_csv(out_file, index=False)
print("Saved to:", out_file)

#Loaded 6 DeepLoc files, 1148 proteins total
#Matches per column: {'gene_id': 0, 'locus_tag': 1148, 'gene_name': 1148}
#Merging on column: locus_tag
#Genes without a DeepLoc result: 2 of 1150
#Biotypes of genes without DeepLoc result:
#gene_biotype
#rRNA        1
#misc_RNA    1
#Name: count, dtype: int64
#Genes with different cluster numbers between files: 0