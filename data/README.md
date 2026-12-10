# Input data

Place the following files in this folder before running the scripts. They are not tracked in git.

| File | Used by | Source |
| --- | --- | --- |
| `seed_traits_2022_24_final.xlsx` | `01_Descriptive_Statistics.R` | Seed traits extracted with the SAM pipeline (MungSeedAI), 2022-24 |
| `blups.csv _phenotype.txt`, `blups.csv _genotype.hmp.txt` | `02_GWAS_MultiModel_GAPIT.Rmd` | Phenotype BLUEs (manuscript supplementary files) and genotype data in HapMap format |
| `seed_numerical.txt`, `blues.csv _phenotype.csv` | `03_GWAS_SVEN.R` | Genotype data in numeric format and phenotype BLUEs |
| `GWAS_results_four_models.csv`, `blues.csv _phenotype.csv`, `blues.csv _genotype.txt` | `04_Post_GWAS_calculations.R` | Combined significant SNPs from the four GWAS models, BLUEs and numeric genotypes |
| `seed_numerical.txt`, `blues.csv`, `sig_snps_3.csv` | `05_Genomic_prediction_GBLUP_analysis.R` | Numeric genotypes, BLUEs and significant SNPs used as fixed effects |

Genomic positions refer to the T2T Weilv-9 reference genome.
