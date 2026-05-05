library(Seurat)
library(Matrix)

indir <- "/samurlab1/Joshua/marrow_clock_benchmark/data/seurat_input"
meta_file <- "/samurlab1/Joshua/marrow_clock_benchmark/metadata/bonemarrow_2p7M_model_obs_metadata.tsv"
rds_out <- "/samurlab1/Joshua/marrow_clock_benchmark/objects/bonemarrow_2p7M_model_Wmeta.rds"

counts <- readMM(file.path(indir, "counts.mtx"))

genes <- read.delim(
  file.path(indir, "genes.tsv"),
  header = FALSE,
  stringsAsFactors = FALSE
)[,1]

barcodes <- read.delim(
  file.path(indir, "barcodes.tsv"),
  header = FALSE,
  stringsAsFactors = FALSE
)[,1]

rownames(counts) <- genes
colnames(counts) <- barcodes

md <- read.delim(
  meta_file,
  header = TRUE,
  row.names = 1,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

md[md == "nan"] <- NA
md[md == "None"] <- NA
md[md == "<NA>"] <- NA
md[md == "NA"] <- NA

md <- md[colnames(counts), , drop = FALSE]
md$age_years <- as.numeric(md$age_years)

seu <- CreateSeuratObject(
  counts = counts,
  meta.data = md,
  assay = "RNA",
  project = "marrow_clock_benchmark"
)

saveRDS(seu, rds_out)

cat("Saved:", rds_out, "\n")
print(seu)



x = readRDS(file = "/samurlab1/Joshua/marrow_clock_benchmark/objects/bonemarrow_2p7M_model_Wmeta.rds")
