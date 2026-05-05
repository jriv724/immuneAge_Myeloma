suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
})

export_seurat_mtx <- function(obj, outdir, prefix, assay = "RNA") {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  
  DefaultAssay(obj) <- assay
  
  counts <- GetAssayData(obj, assay = assay, layer = "counts")
  
  writeMM(counts, file.path(outdir, paste0(prefix, "_counts.mtx")))
  writeLines(rownames(counts), file.path(outdir, paste0(prefix, "_genes.tsv")))
  writeLines(colnames(counts), file.path(outdir, paste0(prefix, "_barcodes.tsv")))
  
  meta <- obj@meta.data
  meta$barcode <- rownames(meta)
  
  write.csv(
    meta,
    file.path(outdir, paste0(prefix, "_metadata.csv")),
    row.names = TRUE,
    quote = TRUE
  )
  
  message("Saved: ", outdir)
  message("Cells: ", ncol(counts), " Genes: ", nrow(counts))
}

# -------------------------
# IDE-cel CAR-T data
# -------------------------
load("/samurlab1/Analysis/CART/car_annot.RData")

# After loading, inspect object names:
print(ls())

# Replace `car_annot` below with the actual Seurat object name if different.
export_seurat_mtx(
  obj = car_annot,
  outdir = "/samurlab1/Joshua/DFCI_immune_model/combined/appended_data/ide_cell_cart",
  prefix = "ide_cell_cart"
)

# -------------------------
# Extra normal bone marrow
# -------------------------
nbm <- readRDS("/samurlab2/Analysis/scTrain/Datasets/all_nbm_annot.rds")

export_seurat_mtx(
  obj = nbm,
  outdir = "/samurlab1/Joshua/DFCI_immune_model/combined/appended_data/extra_nbm",
  prefix = "extra_nbm"
)