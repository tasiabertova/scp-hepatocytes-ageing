# Results

Results obtained in the Laboratory of RNA and Disease Data Science, University of Trento.

Results of the single-cell analyses described in the thesis, from 1,080 hepatocytes of 2 young and 2 old mice.

They are provided so that the exact results of the thesis can be inspected without rerunning the analyses. They are not input for the scripts, and analyses of other data give their own results in `analysis/analysis_outputs/`.

- `aucell/curated`: AUCell scores of the curated gene sets and summary tables of comparisons with cell metadata
- `aucell/reactome`: AUCell scores of the Reactome gene sets and summary tables
- `wgcna/metacells`: metacell protein abundances and traits
- `wgcna/modules`: protein modules, hubs, module-trait correlations, enrichment, the full WGCNA result and the topological overlap matrix
- `wgcna/networks`: nodes and edges of the topological-overlap networks
- `regulons`: CollecTRI/VIPER activity scores and comparisons between cell groups

These files were produced during the thesis work. Ploidy labels were added to the Reactome score table afterwards. File names can differ slightly from those written by the current scripts. Figures are not included and can be generated with the scripts.

Cells and metacells are nested within 4 mice, so cell-level and metacell-level statistics are descriptive.
