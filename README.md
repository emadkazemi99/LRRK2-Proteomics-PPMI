# CSF and Plasma Proteomic Profiling of LRRK2-Associated Parkinson’s Disease

**Emadoddin Kazemi, Wojciech Paslawski and Per Svenningsson**

This repository contains the R and Python code accompanying the revised PPMI Project 314 manuscript. The study investigates cerebrospinal fluid (CSF) and plasma proteomic alterations in LRRK2 variant carriers with and without clinically manifest Parkinson’s disease, including genetic comparators, longitudinal trajectories, clinical and biochemical associations, and internal cross-validation.

## Data access

Participant-level data are available through the [PPMI data portal](https://www.ppmi-info.org/access-data-specimens/download-data), subject to registration, access approval and the PPMI Data Use Agreement. Researchers must obtain their own authorized copies of the input datasets. Place the input files in the local `work/` directory, using the filenames below. All data, derived participant-level tables, predictions and generated results are excluded from this repository.

| Required input | Expected local filename |
| --- | --- |
| Project 314 CSF Olink Explore HT data | `project314.parquet` |
| Project 314 EDTA plasma Olink Explore HT data | `ppmi_proj314_plasma_screened_extended_npx_20260522-2.parquet` |
| Project 314 methods documentation | `PPMI_Project_314_Methods_20260710.pdf` |
| Participant status export | `Participant_Status_15May2026.csv` |
| Genetic testing export | `Genetic_Testing_Results_08Jul2026.csv` |
| Curated longitudinal clinical and imaging data | `PPMI_Curated_Data_Cut_Public_20260511.xlsx` (worksheet `20260511`) |
| Indiana University genetic consensus | `iu_genetic_consensus_20251025_20Sep2026.csv` |
| Biospecimen analysis results (urinary BMP, Project 145) | `Current_Biospecimen_Analysis_Results_26Nov2026.csv` |

The manuscript analyses used the indicated historical releases. The plasma QC and methods PDFs are referenced as documentation in the code. Gene sets are obtained through `msigdbr` (Reactome and GO Biological Process; CSF analysis recorded MSigDB 2026.1.Hs). If the downloaded filenames differ, rename local copies or adjust the input declarations. Use the same data releases and cohort definitions for comparisons with the manuscript.

## Software

Statistical analyses were performed with R 4.4.1. Machine learning was performed with Python 3.9.13 and scikit-learn.

- R package installation instructions are in [install_R_packages.R](install_R_packages.R). [Recorded package versions](docs/SOFTWARE_VERSIONS.md) distinguish archived run metadata from versions observed during preparation.
- Python dependencies are listed in [requirements.txt](requirements.txt). Install them in a dedicated environment with `python -m pip install -r requirements.txt`.
- Some figure scripts use Arial or a sans-serif fallback. The baseline QC scripts use DuckDB and temporary disk storage. Run them on a system with sufficient free disk space.

## Repository layout

| Directory | Contents |
| --- | --- |
| `01_data_preparation` | Historical cohort mapping input |
| `02_quality_control` | CSF QC, final curated/genetic grouping and plasma QC |
| `03_differential_abundance` | Primary and secondary proteome-wide contrasts |
| `04_sensitivity_analyses` | Disease duration, LEDD, SAA, recruitment site and NMC DaT status |
| `05_pathway_enrichment` | CSF GSEA and corrected plasma GSEA |
| `06_longitudinal_analyses` | Longitudinal QC-passed values, final four-year models and year-4 sensitivity |
| `07_clinical_imaging_associations` | Treatment, clinical/imaging and progression analyses |
| `08_BMP_associations` | Corrected urinary BMP models |
| `09_machine_learning` | Fixed-30 repeated internal cross-validation |
| `10_cross_fluid_analyses` | Matched group effects, pathways and participant correlations |
| `11_figures` | Main Figures 1–5 and Supplementary Figures 1–6 |
| `12_supplementary_tables` | Aggregate tables, Table 1 and final workbook export |

## Execution

Run scripts from the repository root. Consult the [script index](docs/SCRIPT_INDEX.md) for each script's purpose and corresponding figure or supplementary table and the [execution commands](docs/EXECUTION_ORDER.md) for dependency order. The numeric directory names describe analytical topics; dependency order places CSF GSEA before the CSF genetic-comparator script, and table generation before figures that read the assembled workbook.

The `work/` directory holds both authorized source data and locally generated intermediate files. Original intermediate filenames and model output schemas are retained where practical. Begin a full execution with a clean local working directory containing the source files. Several scripts reject existing output folders or add version suffixes. When resuming with archived outputs, use the expected filenames and directories stated in the scripts.

The final supplementary workbook is written to `work/outputs/project314_revision/PROJECT314_LRRK2_SUPPLEMENTARY_TABLES_REVISED_FINAL.xlsx`. Figures are written within `work/`. Supplementary Figure 4 is generated as the A–B figure and the C panel for manuscript assembly.

The harmonized [CSF GSEA script](scripts/05_pathway_enrichment/01_csf_gsea.R) writes `PROJECT314_FINAL_CSF_GSEA_ALL_RESULTS.csv` under `work/PROJECT314_FINAL_CSF_GSEA_CURATED_GENETIC_20260920/`. Use the harmonized output at that path. The [base table script](scripts/12_supplementary_tables/02_prepare_base_tables.py) reads all 6,427 results, including 27 with BH-FDR < 0.05, and the [revised table script](scripts/12_supplementary_tables/03_prepare_revised_tables.py) places them in `S10_CSF_GSEA`.

The [supplementary R figure script](scripts/11_figures/05_supplementary_1_2_4AB_6.R) calls the [Matplotlib renderer](scripts/11_figures/05_render_supplementary_figure_2.py) with the harmonized CSF and corrected plasma GSEA results. It writes the vertical four-panel Supplementary Figure 2 as a 300-dpi PNG with colours mapped to NES / 2.5. The R script uses `python3` by default. Set `PROJECT314_PYTHON` to the Python executable in your repository environment if needed.

The final CSF panel comprises ITGB2, TLR3, GPNMB, GPX1, TMEM106A, PRL, CHIT1, OLR1, DDC, IFI30 and MMP12. Longitudinal CSF trajectories are restricted to baseline, year 3 and year 4. The earlier nine-assay longitudinal values are a required preprocessing intermediate and provide availability counts at later visits. Clinical progression uses its separate observation window. BMP models use the corrected urine-type matching and the same original regression and partial Spearman procedures. The fixed-30 machine-learning method uses repeated stratified five-fold cross-validation with ten repeats. Legacy internal group codes such as `LRRK2_Prodromal` refer to the manuscript's NMC-LRRK2 group.

The paired-fluid analysis reports proteome-wide adjusted correlations across the matched cohort and a separate BH family for the 11 prioritized proteins within LRRK2-PD.

## Code preparation and provenance

This code bundle was assembled from the existing final analysis and plotting scripts for the revised manuscript. The [preparation notes](docs/PREPARATION_NOTES.md) document recovered scripts, portability edits and known differences in the archived materials. Numerical reproduction requires the authorized source data and the original software environment. Preparation included syntax and file-scope checks only; the analyses and figure-generation scripts were not executed as part of repository preparation.

## License

The analysis code is available under the [MIT License](LICENSE). The license
applies only to the analysis code. PPMI data are excluded from this license
and remain subject to PPMI data access requirements and the PPMI Data Use
Agreement.
