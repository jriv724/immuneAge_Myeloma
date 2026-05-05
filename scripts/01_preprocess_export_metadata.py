#!/usr/bin/env python3

from pathlib import Path
import pandas as pd
import scanpy as sc


# -----------------------------
# Paths
# -----------------------------
INFILE = Path("/samurlab1/Joshua/DFCI_immune_model/2.7M_bonemarrow_adata_scVI_050126.h5ad")

OUTDIR = Path("/samurlab1/Joshua/marrow_clock_benchmark")
META_DIR = OUTDIR / "metadata"
META_DIR.mkdir(parents=True, exist_ok=True)

OUT_TSV = META_DIR / "bonemarrow_2p7M_cell_metadata.tsv"
OUT_CSV = META_DIR / "bonemarrow_2p7M_cell_metadata.csv"

# -----------------------------
# Load AnnData
# -----------------------------
print(f"Reading: {INFILE}")
a = sc.read_h5ad(INFILE)

print(a)
print(f"obs shape: {a.obs.shape}")

# -----------------------------
# Metadata columns to preserve
# -----------------------------
keep_cols = [
    "sample",
    "sample_id",
    "dataset",
    "stage",
    "collection_event",
    "mm_group",
    "stage3",
    "macro_cell_type",
    "preserved",
    "celltype_collapsed",
    "age_years",
    "sex",
    "disease",
    "cohort",
]

available_cols = [c for c in keep_cols if c in a.obs.columns]
missing_cols = [c for c in keep_cols if c not in a.obs.columns]

print("\nAvailable metadata columns:")
print(available_cols)

print("\nMissing metadata columns:")
print(missing_cols)

# -----------------------------
# Export metadata
# -----------------------------
md = a.obs[available_cols].copy()
md.index = a.obs_names
md.index.name = "cell_barcode"

# Convert categorical/object-ish columns safely for R
for col in md.columns:
    if pd.api.types.is_categorical_dtype(md[col]):
        md[col] = md[col].astype(str)
    elif md[col].dtype == object:
        md[col] = md[col].astype("string")

# Clean missing values
md = md.replace({
    "nan": pd.NA,
    "None": pd.NA,
    "<NA>": pd.NA,
})

# Keep age numeric if present
if "age_years" in md.columns:
    md["age_years"] = pd.to_numeric(md["age_years"], errors="coerce")

md.to_csv(OUT_TSV, sep="\t", index=True)
md.to_csv(OUT_CSV, index=True)

print("\nSaved:")
print(OUT_TSV)
print(OUT_CSV)

print("\nFinal metadata shape:")
print(md.shape)

print("\nPreview:")
print(md.head())