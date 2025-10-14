# R scripts to generate figures in the TMT-Integrator paper

## **Analysis of data from isobaric labeling-based proteomic experiments using TMT-Integrator and FragPipe computational platform**


In the TMT-Integrator paper, we evaluated performance using five datasets: ccRCC whole proteome and phosphoproteome, E. coli spiked-in (PXD005486), Astral TMT and DIA (PXD058918), and TMT35-plex (PXD054559). The analysis scripts used to generate the figures are listed below. Scripts are primary organized by dataset. Input data is available via Zenodo (10.5281/zenodo.14983579).

---

##### ccRCC_proteome_dataset
- `Figure3_and_FigureS2.R`: Generates Figure 3a-3e and Supplementary Figure 2b-2c.
- `FigureS2a_Evaluate_sensitivity_to_low-abundance_protein.R`: Generates Supplementary Figure 2a, comparing protein abundance distributions between FragPipe and MaxQuant.
- `FigureS2f_Runtime_comparison.R`: Generates Supplementary Figure 2f, comparing the runtime performance of FragPipe and MaxQuant.
- `OmicsEV`: Includes various input data tables from FragPipe and MaxQuant, and the script to run OmicsEV.

---

##### Ecoli_spikedin_dataset
- `Table2_spikedin_dataset.R`: Generates Table 2.
- `Figure4_and_FigureS3.R`: Generates Figures 4a–4e and Supplementary Figures 3a–3c.
- `FigureS3d_Evaluate_Best_PSM_option.R`: Generates Supplementary Figure 3d, evaluating the impact of the 'Best PSM' option on quantification accuracy.
- `FigureS3e_Evaluate_outlier_removal_option.R`: Generates Supplementary Figure 3e, evaluating the impact of the 'Outlier removal' option on quantification accuracy.

---

##### FDR_evaluation
- `protein_entrapment.py`: Calculates protein-level FDP for the ccRCC proteome and E. coli spiked-in datasets.
- `peptide_entrapment.py`: Calculates peptide-level FDP for the ccRCC proteome and E. coli spiked-in datasets.

---

##### ccRCC Phospho Dataset
- `Figure5_and_FigureS4.R`: Generates Figures 5a–5f and Supplementary Figures 4a–4d.
- `MaxQuant_PTM_Site_report_generation.R`: Generates single-site reports from MaxQuant Phospho (STY) Sites.txt with the same process as in TMT-Integrator.

---

##### Astral_TMT_DIA_dataset
- `Figure6_Astral_TMTDIA.R`: Generates Figure 6a-6c and Supplementary Figure 5a, 

---

##### TMT35_dataset
- `Figure6_TMT35-plex.R`: Generates Figure 6d-6f.
- `FigureS5_CV_and_unsupervised_clustering.R`: Generates Supplementary Figure 5b-5c.

---



