# R scripts to generate figures in the TMT-Integrator paper

## **Analysis of data from isobaric labeling-based proteomic experiments using TMT-Integrator and FragPipe computational platform**


In the TMT-Integrator paper, we used five datasets for performance evaluations, including Clear cell renal cell carcinoma (ccRCC) whole proteome and phosphoproteome datasets,  the E. coli spike-in dataset (PXD005486), Astral TMT and DIA datasets (PXD058918), and a TMT35-plex dataset (PXD054559). Here we provide the analysis scripts used to generate these figures. The scripts are primarily organized by dataset, while keeping the OmicsEV scripts and the script for generating a single-site report from MaxQuant Phospho (STY) Sites.txt as separate files. The input data can be found in the Zenodo repository with the identifier 10.5281/zenodo.14983580. 

- `ccRCC_proteome_dataset/Figure3_and_FigureS2.R` is used to generate Figure 3 and Supplementary Figure 2.
- `Ecoli_spikedin_dataset/Figure4_and_FigureS3.R` is used to generate Figure 4 and Supplementary Figure 3.
- `Ecoli_spikedin_dataset/Table2_spikedin_dataset.R` is used to generate Table 2.
- `ccRCC_phospho_dataset/Figure5_and_FigureS4.R` is used to generate Figure 5 and Supplementary Figure 4.
- `OmicsEV` include necessary files and script to run OmicsEV and generate the evaluation report.
- `MaxQuant_PTM_Site_report_generation.R` is used to generate a single-site report from MaxQuant Phospho (STY) Sites.txt as separate files with the same process as in TMT-Integrator.
- `Astral_TMT_DIA_dataset/Figure6_Astral_TMTDIA.R` is used to generate Figure 6a-c.
- `TMT35_dataset/Figure6_TMT35-plex.R` is used to generate Figure 6d-f.
