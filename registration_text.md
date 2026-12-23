TITLE
Genetically proxied factor XI inhibition and haematuria: a drug-target Mendelian randomization study (registration of analysis plan and completed analyses)

DESCRIPTION
Two-sample drug-target (cis) Mendelian randomization study testing whether genetically proxied lower factor XI (FXI), mimicking pharmacological FXI inhibition (abelacimab, asundexian, milvexian), is associated with haematuria, compared with prothrombin (F2) and factor X (F10). IMPORTANT: this registration was created on 29 November 2026 AFTER the data had been accessed and analysed. It documents the analysis plan written before the analysis (dated 29 November 2026), the analyses actually performed, and all deviations from the plan. It is not a preregistration.

CONTRIBUTORS
Sami Sekkeli (ORCID 0000-0003-3221-1163); Oguzhan Yildiz (ORCID 0009-0000-9455-2073). Department of Urology, Istanbul Kanuni Sultan Süleyman Training and Research Hospital, Istanbul, Turkey.

HYPOTHESES
H1 (primary): Genetically lower FXI is not associated with a clinically relevant increase in haematuria, defined a priori as an odds ratio (OR) >= 1.10 per 1-SD genetically lower FXI. H1 is supported if the upper bound of the 98.3% confidence interval (Bonferroni, 3 targets) is below 1.10.
H2 (comparator / assay sensitivity): Genetically lower prothrombin is associated with higher haematuria risk.
H3 (positive control): Genetically lower FXI is associated with lower venous thromboembolism (VTE) risk.

DESIGN
Two-sample cis-MR using publicly available GWAS summary statistics; reported according to STROBE-MR. No individual-level data; no ethics approval required.

EXISTING DATA
Registration following analysis of the data. All analyses described below were completed on 29 November 2026, before this registration. A go/no-go gate (F11 and F2 on MVP haematuria with replication) was run first, as specified in the plan, followed by the full analysis.

DATA SOURCES (as used)
Exposures: plasma FXI, prothrombin and factor X (Olink Explore), UK Biobank Pharma Proteomics Project, Loya et al. Nat Genet 2025 (PMID 39789286), N = 47,745 European ancestry; GWAS Catalog GCST90469165 (F11), GCST90469169 (F2), GCST90469163 (F10); prekallikrein GCST90469708 (sensitivity).
Primary outcome: haematuria, PheCode 593, Million Veteran Program, European ancestry, 39,920 cases / 385,155 controls (GCST90476140).
Replication: haematuria PheCode 593, UK Biobank (Zhou et al. 2018), 16,409 / 379,936 (GCST90436436); MVP African ancestry 12,245 / 101,311 (GCST90478559).
Positive control: VTE, FinnGen R12 I9_VTE (26,333 / 474,015); MVP PheCode 452 (GCST90476007).
Bleeding benchmark: GI haemorrhage, MVP PheCode 578 (GCST90476109).
Negative control: senile cataract, MVP PheCode 366.2 (GCST90477674).
LD reference: 1000 Genomes high-coverage, 525 unrelated European individuals.

INSTRUMENTS
Cis window +/-200 kb of F11, F2, F10 (GRCh38); P < 5e-8; MAF > 1%; palindromic SNPs with EAF 0.42-0.58 excluded; clumping r2 < 0.1 (primary). Estimates scaled to 1-SD genetically lower protein. F statistic and R2 reported.

STATISTICAL ANALYSIS
Primary: Wald ratio / IVW (multiplicative random effects). Sensitivity: clumping r2 < 0.001; lead variant only; PCA-IVW (r2 < 0.6, 99% variance). MVP and UK Biobank haematuria estimates combined by fixed-effect inverse-variance weighting (I2 reported). Multiple testing: Bonferroni alpha = 0.05/3; 98.3% CIs. Secondary outcomes descriptive.
Colocalization: coloc.abf, priors p1 = p2 = 1e-4, p12 = 1e-5 (sensitivity 1e-6); protein x VTE, haematuria, GI bleeding.
Bias analyses: (1) KLKB1 (adjacent gene): exclusion of prekallikrein pQTLs, F11 gene +/-10 kb window, prekallikrein as exposure, FXI-prekallikrein colocalization. (2) Treatment-mediated pathway (protein -> VTE -> anticoagulant -> haematuria): multivariable MR with genetic VTE liability (FinnGen lead variants, >= 1 Mb apart, excluding +/-500 kb of target genes), conditional F statistics (Sanderson 2021).
Other: Steiger directionality; African-ancestry analysis with European instruments; power (minimal detectable OR at 80% power, alpha 0.017).

DEVIATIONS FROM THE ORIGINAL PLAN (29 Nov 2026)
1. deCODE (SomaScan) pQTL data were planned as the primary instrument source but could not be accessed (site unreachable from the authors' network). UK Biobank Olink pQTLs (Loya 2025) were used as the primary instrument source instead.
2. The planned UK Biobank haematuria file (GCST90080842) proved to be exome-sequencing data lacking the non-coding instruments; the genome-wide UK Biobank PheCode 593 GWAS (GCST90436436) was used instead. Because exposure and this outcome both derive from UK Biobank, partial sample overlap (~12%) exists for this replication analysis.
3. FinnGen R12 has no ICD-10 R31 haematuria endpoint (only N02, 285 cases); FinnGen haematuria replication was therefore not possible.
4. The INTERVAL SomaScan prothrombin GWAS had no genome-wide significant cis-pQTL and could not serve as a non-UKB instrument.
5. 98.3% CIs (Bonferroni) were adopted for the primary test and the go/no-go gate (decided before running the gate).
6. Additional analyses not in the original plan: KLKB1 sensitivity analyses; stricter clumping and lead-variant analyses; MVP PheCode 452 as secondary VTE control.
7. coloc-SuSiE was not performed (small LD reference); the aPTT-score triangulation was not performed.

CODE AND OUTPUTS
Analysis code (Python 3.13) and all result tables are deposited in the associated OSF project.
