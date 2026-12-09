# GWAS analysis of a case–control trait (mock dataset)

A genome-wide association study (GWAS) written from scratch in Python, completed as part of a structured bioinformatics course. The script tests every SNP for association with a binary phenotype ("normal" vs "zombie") and reports SNPs that remain significant after multiple-testing correction.

> **Note:** the genotypes and phenotype are a **mock teaching dataset**, not real biological data. The aim of this project is to implement and understand each step of a GWAS pipeline.

## Workflow

1. **Load genotypes** – SNPs × samples matrix coded as 0/1/2 (number of alternate alleles), plus SNP ID (`chr:position`), reference and alternate allele.
2. **Encode phenotype** – sample names are prefixed with their group (`normal_…` / `zombie_…`), encoded as 0/1.
3. **Quality control** – minor allele frequency (MAF) filter, keeping SNPs with MAF ≥ 0.05.
4. **Association test** – logistic regression for each SNP (`statsmodels` Logit); SNPs whose model does not converge are assigned p = 1.
5. **Multiple-testing correction** – Bonferroni (α = 0.05).
6. **Visualisation** – Manhattan plot with the Bonferroni threshold.

## Results

- `significant_snps.txt` – 27 SNPs significant after Bonferroni correction.
- `manhattan_plot.pdf` – Manhattan plot of −log10(p) across chromosomes.


## Input format

The script reads a genotype table (`example_data.csv`) with one row per SNP: SNP ID (`chr:position`), reference allele, alternate allele, then one column per sample coded 0/1/2. Sample names start with their group (`normal_…` or `zombie_…`).

## Limitations and next steps

- No correction for **population structure** (e.g. principal components or a kinship matrix as covariates), which is essential in real GWAS to avoid false associations.
- Bonferroni correction is conservative; FDR or permutation-based thresholds are common alternatives.
- Next step: apply the same workflow to **real plant data** (e.g. *Arabidopsis thaliana* 1001 Genomes genotypes with flowering-time phenotypes) using standard tools such as PLINK and GEMMA, with PCA covariates and a QQ plot.

## Tools

Python · NumPy · statsmodels · Matplotlib
