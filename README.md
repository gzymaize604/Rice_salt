# Data and analysis scripts for "Population transcriptomes and a cross-condition multi-omics framework prioritize regulators of rice salt tolerance"

## Files and identifiers

### [01.data](01.data/) — expression and phenotypes

All three files are tab-separated and have a header row.

| File | Contents |
| --- | --- |
| `expression_control_CPM.tsv` | Leaf expression after 12 h under control conditions (0 mM NaCl) |
| `expression_salt-stress_CPM.tsv` | Leaf expression after 12 h of salt stress (120 mM NaCl) |
| `phenotypes.tsv` | One row per accession, with 20 columns covering accession ID, subpopulation, ten salt-tolerance traits and eight growth measurements |

The ten traits used for GWAS and correlation analysis are defined below.

| Trait | Definition |
| --- | --- |
| `SDS` | Survival days under salt stress |
| `STS-7` | Salt-toxicity score on day 7. Lower scores indicate less injury. |
| `STR-RDW`, `STR-SDW`, `STR-RL`, `STR-SL` | Salt-tolerance ratio for each growth trait (salt stress divided by control) |
| `STD-RDW`, `STD-SDW`, `STD-RL`, `STD-SL` | Salt-tolerance difference for each growth trait (salt stress minus control) |

RDW and SDW denote root and shoot dry weight. RL and SL denote root and shoot length. These traits were measured after seven days of treatment. The suffixes `_control` and `_salt` identify the two conditions. Use the supplied STR and STD columns for analysis. Recalculating ratios from rounded growth measurements can change their values.

### [02.GWAS](02.GWAS/) — FarmCPU summary statistics

Each of the ten tab-separated files follows the naming pattern `GWAS_FarmCPU_Results_chrall_<trait>.txt`, for example `GWAS_FarmCPU_Results_chrall_STD-RL.txt`. Each file covers the same 1,005,397 SNPs.

| Field | Meaning |
| --- | --- |
| `SNP` | Variant identifier in `chromosome_position` format, for example `1_1151` |
| `Chromosome`, `Position` | Chromosome number and physical position in base pairs |
| `P.value` | Unadjusted association P value |
| `maf` | Minor allele frequency |
| `nobs` | Number of observations |
| `effect` | Estimated SNP effect. Four markers per file have zero minor allele frequency, P = 1 and an unavailable effect (`NA`). |

### [03.code](03.code/) — analysis scripts

The five Python scripts and one R script are described below. BH denotes the Benjamini–Hochberg procedure for multiple testing.

## Analyses using the supplied files

### 01 · Differential expression and salt-response clusters

`01_deg_response.py` pairs accessions by ID, applies a two-sided Wilcoxon signed-rank test to each gene and adjusts P values across all genes using BH. A DEG must have an adjusted P value below 0.05 and a population fold change above 1.2 or below 1/1.2. Population fold change is `(mean salt CPM + 1) / (mean control CPM + 1)`.

| Label | Rule | Genes |
| --- | --- | ---: |
| I | Downregulated DEGs with a median below −log₂(1.5) | 391 |
| II | Upregulated DEGs with a median above log₂(1.5) | 1,401 |
| Excluded | Remaining DEGs with identical paired CPM values in at least 413 accessions | 921 |
| III | All other DEGs | 5,958 |

### 02 · Significant GWAS associations and QTLs

`02_gwas_qtl.py` summarizes existing FarmCPU results. It pools associations with P < 1.77 × 10⁻⁶ across traits and sorts them by chromosome and position. The SNP with the smallest P value is the lead SNP.

- `trait_counts.tsv` reports the total and significant association counts for each trait.
- `significant_hits.tsv` lists the significant SNP–trait associations and a ±150 kb window around each SNP.
- `qtl.tsv` lists QTLs, associated traits, lead SNPs, the span of observed hits and the lead SNP windows. Of the 109 QTLs, 15 are associated with multiple traits.

### 03 · Response cis-eQTLs

`03_response_cis_eqtl_asreml.R` tests whether the association between SNP dosage and expression differs between conditions. 

$E_{ij}=\mu+\beta_gg_i+\beta_dd_j+\beta_{gd}\left(g_i\times d_j\right)+\sum_{k=1}^{20}{\alpha_kZ_{ik}}+\sum_{k=1}^{20}{\gamma_k\left(Z_{ik}\times d_j\right)}+u_i+\varepsilon_{ij}$

For each gene–SNP pair, the script uses a Wald test to assess whether the genotype-by-condition interaction coefficient $\beta_{gd}$ differs from zero. It applies the BH procedure to the resulting P values across all tested pairs.

- `response_cis_eqtl_all.tsv` reports the interaction coefficient, standard error, Wald P value and BH-adjusted P value for each tested pair.
- `response_cis_eqtl_significant.tsv` lists response cis-eQTLs with a BH-adjusted P value below 0.05.
- `response_cis_egenes.tsv` lists each response cis-eGene, the number of significant SNPs and their identifiers.
- `allele_response_by_pair.tsv` reports the mean CPM under each condition and the log₂ fold change for each homozygous genotype group, along with the response category for each significant pair. The script omits this file when `--skip-allele-response` is set.

### 04 · Trans-eQTL hotspots

`04_trans_eqtl_hotspots.py` requires one tab-separated trans-eQTL association file per condition **before linkage disequilibrium (LD) merging**. 

The script counts distinct target genes in 300 kb windows at 50 kb intervals. Overlapping or adjacent windows are merged within each condition. Across conditions, two hotspots must share an interval of positive length to count as overlapping.

Outputs are `window_counts.tsv`, `control_hotspots.tsv`, `salt_hotspots.tsv` and `cross_condition_hotspots.tsv`.

### 05 · Z-tests of GSMR effect differences

`05_gsmr.py` compares existing GSMR effect estimates between conditions. Supply two whitespace-delimited files containing all fitted pairs, including nonsignificant results.

The script adjusts P values separately within each condition and matches directed exposure–outcome pairs with BH-adjusted P < 0.05 in both conditions. It calculates `Z = (beta_salt - beta_control) / sqrt(SE_salt^2 + SE_control^2)`. This calculation assumes zero covariance between the two effect estimates. The script applies BH adjustment to the two-sided Z-test P values across all shared pairs and writes the estimates, test statistics and significance flags to `shared_effects.tsv`.

### 06 · Phenotypic correlations

`06_phenotype_correlations.py` calculates Spearman's rank correlation for each distinct trait pair across 826 accessions. It adjusts the 45 two-sided P values together using BH.

- `trait_correlations.tsv` gives sample sizes, correlation coefficients, raw P values and adjusted P values. The supplied data yield 34 pairs with adjusted P < 0.05.
- `spearman_matrix.tsv` contains the full symmetric correlation matrix.



