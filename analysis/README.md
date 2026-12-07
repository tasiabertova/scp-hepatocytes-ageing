# Single-cell analysis scripts

Scripts of the single-cell analyses carried out in the Laboratory of RNA and Disease Data Science, University of Trento.

## Data

The data are not included in this repository. A folder called `data` should be created inside `analysis`:

```
analysis/
  data/
    scp_object.rds
    umap_coordinates.csv            optional
    collectri_network_mouse.csv     optional
```

- `scp_object.rds`: a processed `QFeatures` object, described below.
- `umap_coordinates.csv`: columns `cell_id`, `UMAP1` and `UMAP2`, used for the UMAP plots.
- `collectri_network_mouse.csv`: mouse CollecTRI regulons. If absent, they are retrieved through `decoupleR`/`OmnipathR` and saved here, which needs internet access.

### Input object

The assay `proteins_modeled_LC_TMT_med_clean` (set with `assay_name`) holds log-scale protein abundances, with proteins in rows and cells in columns. A `Gene` column in its row data gives mouse gene symbols. The following columns are expected in the cell metadata (`colData`):

- `condition`: `young` or `old`; needed for all analyses
- `sampleType`: mouse identifier; needed for all analyses
- `diameter`: cell diameter; needed for cell-size comparisons and plots
- `zonation_bin_anchor`: zonation bin, 1 (pericentral) to 8 (periportal); needed for zonation comparisons and plots
- `ploidy_class`: `2N`, `4N` or `8N`; needed for ploidy comparisons and plots
- `zonation_score_anchor_proj`: zonation score; needed for module-trait correlations

The scripts are written for this design: mouse cells in 2 age groups, labelled `young` and `old`, with at least 2 mice per group. Other objects with the same structure can be used, and the number of cells, proteins and mice can differ. `ploidy_class` is optional: without it, the ploidy comparisons and plots are skipped. The other columns are expected.

Results are always calculated from the object in `data` and written to `analysis_outputs/`. The tables in `results/` belong to the thesis and are neither read nor overwritten. Before a different object is analysed, `analysis_outputs/` should be renamed or removed, so that files of different runs are not mixed.

## Settings

Each script lists its input files, output folders and parameters in a `settings` section near the top. A different object file or assay name is set there, in the scripts that read the object.

## Running

All scripts are run from the `analysis` folder:

```bash
# comparisons between cell groups, needed for pathway and regulon activity
Rscript define_comparisons.R

# pathway activity
Rscript aucell/score_curated_and_reactome.R
Rscript aucell/score_pathway_databases.R
Rscript aucell/compare_mouse_level.R
Rscript aucell/visualise_aucell.R curated    # or reactome, KEGG, GO_BP, GO_CC, GO_MF

# protein co-abundance network
Rscript wgcna/build_protein_metacells.R
Rscript wgcna/run_wgcna_modules.R
Rscript wgcna/module_enrichment.R
Rscript wgcna/plot_module_networks.R

# regulon activity
Rscript regulons/collectri_viper_activity.R
```

Results are written to `analysis_outputs/`, in the folders `comparisons`, `aucell`, `wgcna` and `regulons`.

`compare_mouse_level.R` uses the scores of `score_pathway_databases.R`. Metacells are built with the random seed 12345. A CollecTRI network retrieved at a later date may differ from the one used in the thesis.

## Requirements

The analyses were run in R version 4.5.2 (2025-10-31) with the following package versions:

- `AUCell` 1.32.0
- `QFeatures` 1.20.0
- `SummarizedExperiment` 1.40.0
- `S4Vectors` 0.48.1
- `limma` 3.66.0
- `msigdbr` 26.1.0
- `WGCNA` 1.74
- `clusterProfiler` 4.18.4
- `org.Mm.eg.db` 3.22.0
- `decoupleR` 2.16.0
- `viper` 1.44.0
- `OmnipathR` 3.18.4
- `igraph` 2.3.1
- `dplyr` 1.2.1
- `tidyr` 1.3.2
- `readr` 2.2.0
- `tibble` 3.3.1
- `stringr` 1.6.0
- `forcats` 1.0.1
- `matrixStats` 1.5.0
- `ggplot2` 4.0.3
- `ggbeeswarm` 0.7.3
- `ggrepel` 0.9.8
- `pheatmap` 1.0.13
- `scales` 1.4.0
