# Proteome abundance, turnover, and thermostability in senescent cells

Analysis and figure code for *Global Analysis of Proteome Abundance, Turnover Rate and Thermostability Reveals Systematic Alterations in Senescent Cells*.

| Code | Scope |
| --- | --- |
| [Temporal proteomics](scripts/01_temporal_abundance/) | DIA processing, time-course analysis and Mfuzz clustering |
| [pSILAC](scripts/02_silac/) | Protein turnover fitting, statistical analysis and curves |
| [Thermal profiling](scripts/03_tpp/) | NPARC analysis, melting temperatures and curves |
| [Integration](scripts/04_integration/) | Joint analysis, candidate stability and STRING networks |
| [Supplementary figures](scripts/supplementary_figures/) | Supplementary panel assembly |
| [Source data exports](scripts/source_data/) | Figure workbooks and protein-level fit tables |

## Running the code

The analysis was run with R 4.4.0 and NPARC 1.14.0. The STRING helpers use Python 3.

Raw proteomics data are available under [ProteomeXchange PXD055729](https://proteomecentral.proteomexchange.org/cgi/GetDataset?ID=PXD055729). Figure data and protein-level fit results accompany the manuscript. Set `SENESCENCE_INPUT_ROOT` to your external input archive. Additional input locations are configured in [input_paths.R](scripts/input_paths.R).

Run from the repository root in this order.

| Module | Script order |
| --- | --- |
| Temporal proteomics | `01_reanalyse.R`, `02_prepare_panels.R`, `03_render_panels.R` |
| pSILAC | `01_inputs.R`, `02_kinetic_analysis.R blocked mass`, `03_prepare_panels.R`, `04_render.R` |
| Thermal profiling | `01_reanalyse.R`, `02_quality.R`, `03_prepare_panels.R`, `04_render.R` |
| Integration | Run `07_half_life_sensitivity.R` in the pSILAC module. Then run integration scripts `01`, `02`, `03`, `06`, and `08`, followed by `prepare_fig10d_string.py` and integration scripts `04` and `05`. |

The render scripts generate individual panel PDFs. Assembly scripts are in the `fig*` subdirectories. For example:

```sh
Rscript --vanilla scripts/02_silac/panels/Fig9A_GMNN_SILAC.R
```

Run integration scripts `09_effect_uncertainty.R` and `10_candidate_stability.R` for the uncertainty and resampling analyses. For the direction-recovery plots, also run `10_candidate_stability.R --effect-stability` and the scripts under `supplementary_figures/top5_resampling` in the order resampling, effect stability, overview, and threshold plus direction.

The [source data scripts](scripts/source_data/) export the figure workbooks and fit tables. Run `08_supplementary_curves.R` in the pSILAC module to export its supplementary curve PDFs.
