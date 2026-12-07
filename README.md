# Proteome abundance, turnover, and thermostability in senescent cells

Analysis and plotting code for the revised manuscript *Global Analysis of Proteome Abundance, Turnover Rate and Thermostability Reveals Systematic Alterations in Senescent Cells*.

| Directory | Analysis and figures |
| --- | --- |
| [Temporal abundance](revision/01_temporal_abundance/) | DIA preprocessing, temporal testing and Mfuzz clustering for Fig. 1, Figs. 3–4, and Figs. S2–S5 |
| [pSILAC](revision/02_silac/) | Culture-level kinetic fitting, total-protein correction, Fig. 5, Fig. 6, Fig. S6, and turnover curves |
| [TPP](revision/03_tpp/) | NPARC, apparent melting temperature, Fig. 7, and melting curves |
| [Integration](revision/04_integration/) | Matched-protein effects and overlap, candidate selection, STRING, and Figs. 8–10 |
| [Supplementary figures](revision/supplementary_figures/) | Numbered supplementary figures and candidate-stability panels |
| [Data export code](revision/source_data/) | Plot data for Supplementary File 5 and protein fit tables for Supplementary Files 1 and 2 |

## Software and external inputs

The revision was run with R 4.4.0. The TPP fitting script checks for NPARC 1.14.0. The R scripts use Bioconductor packages Biobase, BiocParallel, ComplexHeatmap, limma, Mfuzz, NPARC, and qvalue. Other dependencies include cairo PDF support, Arial, and the R packages circlize, clue, cowplot, dplyr, e1071, GGally, ggalluvial, ggalt, ggdendro, ggdensity, gghalves, ggplot2, ggrepel, gridExtra, gtable, igraph, matrixStats, openxlsx, pdftools, png, RColorBrewer, readr, readxl, rlang, rsvg, scales, tidyr, WGCNA, writexl, and xml2. The STRING conversion scripts use the Python 3 standard library.

The raw mass-spectrometry study is deposited under [ProteomeXchange PXD055729](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD055729). Exact reruns also use processed inputs, annotation snapshots and original-analysis records from the study archive. Set `SENESCENCE_INPUT_ROOT` to the directory containing that archive layout. The scripts create intermediate results and plotting outputs under their module directories.

```sh
export SENESCENCE_INPUT_ROOT="/path/to/study-inputs"
```

```powershell
$env:SENESCENCE_INPUT_ROOT = 'D:/study-inputs'
```

The external paths below are relative to `SENESCENCE_INPUT_ROOT`. The archive layout keeps the original filenames used by the scripts.

| Module | External inputs |
| --- | --- |
| DIA abundance | `code/CellSenescenceCodeAll/cellSenescence/data/`, including `origin_data_lo2.txt`, `origin_data_293t.txt` and GO/KEGG annotation files. The checks use `res/lo2/` and `res/293t/` from the same archive and the two `cluster_res/gene_dat_cluster_*.csv` files. |
| pSILAC | `code/CellSenescenceCodeAll/CellSenescenceSilacNew/data/`, including `you.txt`, `sene.txt` and GO/KEGG annotations. The 0 and 24 h total-protein calibration is read from the file named `计数-蛋白量-单细胞蛋白量(1).txt` at the input root. The submission comparison also reads the archived `CellSenescenceSilacNew/res/FIG3/v/` call tables. |
| TPP | `code/CellSenescenceCodeAll/CellSenescenceTPP/`, including `data/rep1.txt`, `data/rep2.txt`, the two `ms240733-*.xlsx` Proteome Discoverer exports, the annotation tables, `data_df.RData`, `NPARCFit.RData` and the archived `res/` call tables. |
| Integration | `code/CellSenescenceCodeAll/CellSenescenceAll/data/` and `res/` hold the archived input, effect and candidate tables. `code/CellSenescenceCodeAll/cellSenescence/` supplies `data/sample_info_all.txt`, the saved `TOM-block.*.RData` and `res/WGCNA/` module tables. |
| STRING | Under `revision/04_integration/` in the input archive, `analysis/Fig8F_STRING_nodes.tsv` and `analysis/Fig10D_STRING_nodes.tsv` give the accession mappings. Fig. 8F uses the evidence-network SVG, interaction TSV and Leiden cluster TSV under `fig8_combined/Fig8F_STRING/downloads/`. Fig. 10D uses the STRING v12.5 response `network.tsv` and `version.tsv` under `fig10_combined/STRING_v12.5/`. |

## Reproduce the analyses

Run these commands from the repository root. Each module's preparation script writes its plot-data workbook and panel index. The render scripts write panel PDFs and generate individual panel scripts.

```sh
Rscript --vanilla revision/01_temporal_abundance/01_reanalyse.R
Rscript --vanilla revision/01_temporal_abundance/02_prepare_panels.R
Rscript --vanilla revision/01_temporal_abundance/03_render_panels.R

Rscript --vanilla revision/02_silac/01_inputs.R
Rscript --vanilla revision/02_silac/02_kinetic_analysis.R blocked mass
Rscript --vanilla revision/02_silac/03_prepare_panels.R
Rscript --vanilla revision/02_silac/04_render.R

Rscript --vanilla revision/03_tpp/01_reanalyse.R
Rscript --vanilla revision/03_tpp/02_quality.R
Rscript --vanilla revision/03_tpp/03_prepare_panels.R
Rscript --vanilla revision/03_tpp/04_render.R
```

The revised pSILAC analysis fits each culture trajectory separately and compares conditions using independent cultures. `blocked mass` uses the same culture identifiers across sampled times and corrects light-label decay using the condition-specific change in total protein. The displayed curves in Fig. 9A/E, Fig. 10B and Supplementary File 2 summarize eligible culture fits. Light-label curves are displayed on the observed-intensity scale, and their half-life annotations use the corrected group decay rate. Fig. 5E/H uses BH-adjusted P < 0.20 and a twofold cutoff. Fig. 7C uses NPARC BH-adjusted P < 0.20 and an absolute melting-temperature difference of at least 1 °C.

Use the module results for the joint analysis. The Fig. 8 and Fig. 10 turnover comparisons use the accepted protein half-life estimates.

```sh
Rscript --vanilla revision/02_silac/07_half_life_sensitivity.R
Rscript --vanilla revision/04_integration/01_reconcile_inputs.R
Rscript --vanilla revision/04_integration/02_check_submission.R
Rscript --vanilla revision/04_integration/03_compare_effects.R
Rscript --vanilla revision/04_integration/06_candidate_comparison.R
Rscript --vanilla revision/04_integration/08_reproduce_wgcna.R
python -B revision/04_integration/prepare_fig10d_string.py
Rscript --vanilla revision/04_integration/04_prepare_panels.R
Rscript --vanilla revision/04_integration/05_render.R
```

## Assemble figures and export source data

The `fig*` subdirectories contain the panel assembly scripts. Fig. 9's assembly places the proteomics panels and provides slots for the experimental artwork. Supplementary Fig. S1 is the experimental figure. Other supplementary figures can be assembled using `revision/supplementary_figures/assemble.R`.

```sh
Rscript --vanilla revision/01_temporal_abundance/05_compose_fig4d.R
Rscript --vanilla revision/01_temporal_abundance/06_compose_fig1c.R
Rscript --vanilla revision/01_temporal_abundance/07_compose_fig4.R
Rscript --vanilla revision/01_temporal_abundance/fig3_combined/Fig3_Combined.R
Rscript --vanilla revision/02_silac/fig5_combined/Fig5_B_to_H.R
Rscript --vanilla revision/02_silac/fig6_assemblies/Fig6_Assemblies.R
Rscript --vanilla revision/03_tpp/fig7_combined/Fig7_B_to_G.R
Rscript --vanilla revision/04_integration/fig8_combined/Fig8_Combined.R
Rscript --vanilla revision/04_integration/fig9_combined/Fig9_Combined.R
Rscript --vanilla revision/04_integration/fig10_combined/Fig10_Combined.R
Rscript --vanilla revision/supplementary_figures/assemble.R
```

Run the uncertainty and resampling calculations before exporting the stability panels and combined source-data workbook.

```sh
Rscript --vanilla revision/04_integration/09_effect_uncertainty.R
Rscript --vanilla revision/04_integration/10_candidate_stability.R
Rscript --vanilla revision/04_integration/10_candidate_stability.R --effect-stability
Rscript --vanilla revision/supplementary_figures/top5_resampling/Fig10_Top5_Resampling.R
Rscript --vanilla revision/supplementary_figures/top5_resampling/effect_stability/Fig10_Threshold_and_Effect_Stability.R
Rscript --vanilla revision/supplementary_figures/top5_resampling/overview/Fig10_Stability_Overview.R
Rscript --vanilla revision/supplementary_figures/top5_resampling/threshold_direction/Fig10_Threshold_and_Direction.R
Rscript --vanilla revision/source_data/build_source_data.R
Rscript --vanilla revision/source_data/export_fit_parameters.R
Rscript --vanilla revision/02_silac/08_supplementary_curves.R
```

`export_fit_parameters.R` writes the TPP and pSILAC tables accompanying the curves. The pSILAC tables provide the group analysis results, and the combined residual RMSE is computed by pooling the squared log-scale residuals over all observations of the usable culture fits. The merged figure workbook generated by `build_source_data.R` holds the proteomics plot data. Experimental source data are supplied in the manuscript's Supplementary File 5.

For an individual panel, run its generated script after preparing the corresponding workbook and panel index. For example, run `Rscript --vanilla revision/02_silac/panels/Fig9A_GMNN_SILAC.R`. To read the corresponding panel from Supplementary File 5, source `revision/source_data/read_plot_data.R` and call `read_plot_data(book, "Fig9A_GMNN_SILAC")`, substituting the path to the workbook for `book`.

The verification scripts in each module check the panel workbooks, eligibility and call tables, and rendered PDFs. The underlying study files and numerical results are distributed separately from this code.
