# Changelog

## Unreleased

- Add a PCA-based normalisation (`--norm_method pca`, now the default), adapted from Mukamel et al. 2026: the log copy number is regressed on the top `--norm_pcs` (default 10) principal components of the exome-wide coverage profiles and divided by the predicted bias. Output column `cne_norm_pca`.
- Add `--estimates` to run the normalisation only, on an existing estimates file and mosdepth output (`--mosdepth_dir`), without BAM files.
- The nearest-neighbour normalisation is still available with `--norm_method knn` (column `cne_norm`), or together with PCA with `--norm_method both`.

## v1.0.0 - 2026-11-07

- Rename `--exons_coord` to `--nonrep_bed` and `--vntr_exons_coord` to `--vntr_bed`. The old names are ignored, so update existing commands and configs.
- Fail at startup if the BAM directories or BED files do not exist.
- Remove `--output_file_coverage`. The coverage summary is always named `coverage_summary.tsv`.
