# Single-cell proteomics of ageing mouse hepatocytes

Analysis scripts for the single-cell part of the Master's thesis *Integrative tools for spatial and single-cell proteomics analysis*, carried out in the Laboratory of RNA and Disease Data Science, University of Trento, in collaboration with the Sidoli Laboratory, Albert Einstein College of Medicine. The dataset comprises hepatocytes from 2 young (10 weeks) and 2 old (25 months) mice.

## Scope and attribution

The scripts start from processed objects produced with the single-cell workflow of the Sidoli Laboratory. Preprocessing, modelling, zonation, ploidy estimation and dimensionality reduction are unpublished and not included. The input data are not distributed here. The exact results of the thesis analyses can be inspected in [results/](results/README.md).

- Comparison definitions and AUCell scoring (`define_comparisons.R`, and the `score_*.R` and `compare_mouse_level.R` scripts in `analysis/aucell`): Maxwell Horton
- AUCell visualisations in relation to cell metadata (`visualise_aucell.R`, `aucell_plot_functions.R`): Anastasiia Bertova
- Protein co-abundance network analysis (`analysis/wgcna`): Anastasiia Bertova
- Regulon analysis with CollecTRI/VIPER (`analysis/regulons`): Anastasiia Bertova

The curated gene sets in `analysis/gene_sets/` were provided by the Sidoli Laboratory.

## Running

The input data, run order and requirements are described in [analysis/README.md](analysis/README.md).

## Interpretation

Cells and metacells are nested within 4 mice, so cell-level and metacell-level statistics are descriptive. VIPER scores represent inferred, protein-based regulon activity and not a direct measurement of regulator activity.

## Licence

MIT, see [LICENSE.md](LICENSE.md).
