#!/usr/bin/env bash
set -euo pipefail

cd "$(dirname "$0")"

echo "[INFO] Renaming scripts..."

mv "scripts/00_export_metadata_from_anndata.py" \
   "scripts/01_preprocess_export_metadata.py"

mv "scripts/01_convert_h5ad_to_seurat_rebuild_metadata.R" \
   "scripts/02_convert_h5ad_to_seurat_rebuild_metadata.R"

mv "scripts/02_run_pbmc_clock.R" \
   "scripts/03_run_pbmc_clock_single.R"

mv "scripts/02_run_pbmc_clock_CD8T.R" \
   "scripts/04_run_pbmc_clock_CD8T.R"

mv "scripts/02_run_pbmc_clock_multicell.R" \
   "scripts/05_run_pbmc_clock_multicell.R"

mv "scripts/03_cox_os_ciim_pbmc_immune_age.R" \
   "scripts/06_survival_os_ciim_pbmc_immune_age.R"

mv "scripts/04_train_bm_clock_cell_split_multi_celltypes.R" \
   "scripts/07_train_bm_clock_cell_split_multi_celltypes.R"

mv "scripts/05_apply_bm_retrained_cell_split_multi_celltypes.R" \
   "scripts/08_apply_bm_retrained_cell_split_multi_celltypes.R"

mv "scripts/06_survival_os_bm_retrained.R" \
   "scripts/09_survival_os_bm_retrained.R"

mv "scripts/07_paired_ndmm_rrmm_bm_retrained_change.R" \
   "scripts/10_paired_ndmm_rrmm_bm_retrained_change.R"

mv "scripts/08_export_idecell_nbm_to_mtx.R" \
   "scripts/11_export_idecell_nbm_to_mtx.R"

mv "scripts/08_IDE-cell_scmatrix.ipynb" \
   "scripts/12_IDE_cell_scmatrix.ipynb"

mv "scripts/10_map_queries_scanvi.py" \
   "scripts/13_map_queries_scanvi.py"

echo "[INFO] Done. Current scripts:"
ls -lh scripts/
