# Script index and execution order

From the repository root, execute each R file using `Rscript scripts/<path>.R` or each Python file using `python scripts/<path>.py`. The order below resolves the actual dependencies. Existing privately retained intermediate files can be used to resume the workflow.

| Step | Script | Purpose | Manuscript output |
| ---: | --- | --- | --- |
| 1 | [01_initial_cohort_mapping.R](../scripts/01_data_preparation/01_initial_cohort_mapping.R) | Historical Stage 2 input to CSF QC. Recovered from the original analysis record. | Cohort preparation, Table 1, Supplementary Fig. 1 |
| 2 | [01_csf_baseline.R](../scripts/02_quality_control/01_csf_baseline.R) | Baseline QC, median technical replicate collapse and group-blind 5-MAD, from staged mapping. | Cohort preparation, S1–S5 |
| 3 | [02_curated_genetic_mapping.R](../scripts/02_quality_control/02_curated_genetic_mapping.R) | Final curated/genetic cohort definitions, including NMC-LRRK2 and GBA-PD. Run after CSF QC. | Study population, Table 1, S3 |
| 4 | [03_plasma_baseline.R](../scripts/02_quality_control/03_plasma_baseline.R) | Plasma QC and baseline analysis-ready tables using final curated mapping. | Cohort preparation, S1–S4, S6 |
| 5 | [01_csf_core_contrasts.R](../scripts/03_differential_abundance/01_csf_core_contrasts.R) | Five CSF contrasts, including G2019S versus sporadic PD. | Figs. 1–3, S5, S7 |
| 6 | [02_csf_g2019s_vs_controls.R](../scripts/03_differential_abundance/02_csf_g2019s_vs_controls.R) | G2019S-PD versus healthy controls. | S5 |
| 7 | [03_csf_sporadic_vs_controls.R](../scripts/03_differential_abundance/03_csf_sporadic_vs_controls.R) | Final sporadic PD versus controls. | S5, DDC interpretation |
| 8 | [01_csf_gsea.R](../scripts/05_pathway_enrichment/01_csf_gsea.R) | Harmonized CSF GSEA using the final plasma settings. | Supplementary Fig. 2A–B, S10 |
| 9 | [04_csf_gba_contrasts.R](../scripts/03_differential_abundance/04_csf_gba_contrasts.R) | CSF genetic comparator models. Requires CSF GSEA archive for existing validation. | Fig. 3, S5, Supplementary Fig. 3 |
| 10 | [05_plasma_primary.R](../scripts/03_differential_abundance/05_plasma_primary.R) | Primary plasma models. | Figs. 3 and 5, S6 |
| 11 | [06_plasma_remaining.R](../scripts/03_differential_abundance/06_plasma_remaining.R) | Plasma NMC, G2019S, SAA, duration/LEDD, targeted treatment and mapping for corrected GSEA. | Fig. 5, S6, S8, S15, GSEA mapping |
| 12 | [07_complete_gba_matrix.R](../scripts/03_differential_abundance/07_complete_gba_matrix.R) | Six CSF/plasma GBA comparator contrasts. | Fig. 3, Supplementary Fig. 3, S3, S5–S6 |
| 13 | [02_plasma_gsea_corrected.R](../scripts/05_pathway_enrichment/02_plasma_gsea_corrected.R) | Corrected plasma GSEA with nPermSimple=10000, recovered from original analysis record. | Supplementary Fig. 2C–D, S11 |
| 14 | [01_csf_duration_ledd.R](../scripts/04_sensitivity_analyses/01_csf_duration_ledd.R) | Sequential duration and LEDD adjustment. | Fig. 2, S7 |
| 15 | [02_csf_saa_status.R](../scripts/04_sensitivity_analyses/02_csf_saa_status.R) | Binary SAA adjustment and within-LRRK2-PD comparison. | Fig. 2, S7–S8 |
| 16 | [03_csf_recruitment_site.R](../scripts/04_sensitivity_analyses/03_csf_recruitment_site.R) | Site adjustment only. Superseded SAA exclusion branch omitted. | S7 |
| 17 | [04_csf_saa_positive_exclusion.R](../scripts/04_sensitivity_analyses/04_csf_saa_positive_exclusion.R) | Corrected three SAA-positive removal contrasts. Combines with preceding site results. | S8 |
| 18 | [05_nmc_dat_status.R](../scripts/04_sensitivity_analyses/05_nmc_dat_status.R) | DaT-deficit vs normal within NMC-LRRK2. | S9 |
| 19 | [01_longitudinal_values.R](../scripts/06_longitudinal_analyses/01_longitudinal_values.R) | Required longitudinal input for original nine assays and visit counts, with obsolete model fits removed. | Fig. 4, S12–S14 |
| 20 | [02_four_year_trajectories.R](../scripts/06_longitudinal_analyses/02_four_year_trajectories.R) | Final 11-protein mixed models BL/V08/V10, with and without visit-specific LEDD. | Fig. 4, S12–S13 |
| 21 | [03_year4_sensitivity.R](../scripts/06_longitudinal_analyses/03_year4_sensitivity.R) | Independent year-4 limma analysis with age, sex, duration and LEDD. | S14 |
| 22 | [01_csf_treatment_duration.R](../scripts/07_clinical_imaging_associations/01_csf_treatment_duration.R) | Final 11-protein HC3 treatment/duration model extracted from the combined original script. | Supplementary Fig. 4A, S15 |
| 23 | [02_plasma_treatment_duration.R](../scripts/07_clinical_imaging_associations/02_plasma_treatment_duration.R) | Four plasma proteins, same HC3 model and independent four-test families. | S15 |
| 24 | [03_clinical_imaging.R](../scripts/07_clinical_imaging_associations/03_clinical_imaging.R) | Final 11 proteins x four cross-sectional and clinical progression outcomes. | Supplementary Fig. 4B, S16–S18 |
| 25 | [04_datscan_ledd_sensitivity.R](../scripts/07_clinical_imaging_associations/04_datscan_ledd_sensitivity.R) | Final DaT-SPECT LEDD-adjusted correlations and regression, using original clinical data setup and model. | S16–S17 |
| 26 | [01_bmp_associations.R](../scripts/08_BMP_associations/01_bmp_associations.R) | Corrected urine-type matching; 11 proteins, 3 species, 3 populations, primary and LEDD models. Original historical comparison-only checks omitted. | Supplementary Fig. 4C, S19 |
| 27 | [PROJECT314_CSF_PLASMA_FULL_PROTEOME_FIXED30_ML.py](../scripts/09_machine_learning/PROJECT314_CSF_PLASMA_FULL_PROTEOME_FIXED30_ML.py) | Final fixed-30 repeated cross-validation. | Supplementary Fig. 5, S20–S21 |
| 28 | [01_matched_concordance.R](../scripts/10_cross_fluid_analyses/01_matched_concordance.R) | Matched effect, pathway and proteome-wide participant-level correlations. | Supplementary Fig. 6, S22–S24 |
| 29 | [02_prioritized_nine_input.R](../scripts/10_cross_fluid_analyses/02_prioritized_nine_input.R) | Original subgroup correlation calculation for the nine predecessor assays, used only by the next final update. | Intermediate for S24 final 11-protein family |
| 30 | [03_prioritized_eleven_correlations.R](../scripts/10_cross_fluid_analyses/03_prioritized_eleven_correlations.R) | Adds IFI30 and MMP12 and applies BH across the final 11 tests. | S24 |
| 31 | [01_reviewer_aggregate_tables.R](../scripts/12_supplementary_tables/01_reviewer_aggregate_tables.R) | Site counts, genotypes, visit availability, eligibility and reviewer result imports. Superseded BMP branch removed. | S1–S4, S7–S8, S12, S14, S16–S17 |
| 32 | [02_prepare_base_tables.py](../scripts/12_supplementary_tables/02_prepare_base_tables.py) | Standardizes aggregate source tables into the intermediate JSON required by the revised workbook. Reads and validates the harmonized CSF GSEA output for S10. | Intermediate aggregate tables |
| 33 | [03_prepare_revised_tables.py](../scripts/12_supplementary_tables/03_prepare_revised_tables.py) | Final 24-sheet table content, including 4-year, site, SAA, BMP, updated correlations and harmonized CSF GSEA in S10. | S1–S24 |
| 34 | [04_export_revised_workbook.py](../scripts/12_supplementary_tables/04_export_revised_workbook.py) | Final Excel export using XlsxWriter, including streamed assay-level eligibility. | S1–S24 |
| 35 | [05_table1_descriptives.R](../scripts/12_supplementary_tables/05_table1_descriptives.R) | Table 1 baseline descriptive statistics in both fluids, consolidated from original summary commands. | Table 1 |
| 36 | [01_main_volcanoes.py](../scripts/11_figures/01_main_volcanoes.py) | Figures 1 and 5, final PNG plotting code recovered from original revision. | Figs. 1 and 5 |
| 37 | [02_robustness_forest.py](../scripts/11_figures/02_robustness_forest.py) | Figure 2, final table and forest plot. | Fig. 2 |
| 38 | [03_group_patterns.R](../scripts/11_figures/03_group_patterns.R) | Figure 3, ITGB2 and DDC group distributions. | Fig. 3 |
| 39 | [04_longitudinal_trajectories.R](../scripts/11_figures/04_longitudinal_trajectories.R) | Figure 4, explicit four-year model trajectories. | Fig. 4 |
| 40 | [05_supplementary_1_2_4AB_6.R](../scripts/11_figures/05_supplementary_1_2_4AB_6.R) | Supplementary Figures 1, 2, 4A–B and 6. Calls the [Matplotlib renderer](../scripts/11_figures/05_render_supplementary_figure_2.py) for the stacked Figure 2 using harmonized CSF and corrected plasma results, with colour mapped to NES / 2.5. | Supplementary Figs. 1, 2, 4A–B and 6 |
| 41 | [06_supplementary_3_gba.R](../scripts/11_figures/06_supplementary_3_gba.R) | Final supplementary Figure 3 spacing and labels. | Supplementary Fig. 3 |
| 42 | [07_supplementary_4C_bmp.R](../scripts/11_figures/07_supplementary_4C_bmp.R) | Updated BMP heatmap, with corrected BMP output. | Supplementary Fig. 4C |
| 43 | [08_supplementary_5_ml_curves.py](../scripts/11_figures/08_supplementary_5_ml_curves.py) | Mean repeat-specific held-out ROC/PR and ribbons, recovered by original fixed-30 pipeline. | Supplementary Fig. 5 |
