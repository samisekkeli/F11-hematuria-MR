# Genetically proxied factor XI inhibition and hematuria

Analysis code and result files for the drug-target (cis) Mendelian randomization study
*"Genetically proxied factor XI inhibition and hematuria: a drug-target Mendelian randomization study."*

The study asks whether genetically proxied inhibition of factor XI (FXI), the target of
abelacimab, asundexian and milvexian, is associated with hematuria, using prothrombin (F2)
and factor X (F10) as comparator targets, venous thromboembolism as a positive control,
gastrointestinal hemorrhage as a bleeding benchmark and senile cataract as a negative control.

The analysis plan, all deviations from it and this code are also deposited in a retrospective
registration on the Open Science Framework: <https://doi.org/10.17605/OSF.IO/AE2UF>
(see `registration_text.md`).

## Data

No individual-level data are used and none are redistributed here. All inputs are publicly
available GWAS summary statistics, obtained from the NHGRI-EBI GWAS Catalog and FinnGen
release 12 under the accessions below. Each file is read as a tabix-indexed remote file;
only the cis regions are downloaded.

| Role | Trait | Source | Accession |
|---|---|---|---|
| Exposure | Plasma FXI, prothrombin, factor X (Olink Explore) | UK Biobank PPP | GCST90469165, GCST90469169, GCST90469163 |
| Exposure (sensitivity) | Plasma prekallikrein | UK Biobank PPP | GCST90469708 |
| Primary outcome | Hematuria (PheCode 593), European | Million Veteran Program | GCST90476140 |
| Replication | Hematuria (PheCode 593) | UK Biobank | GCST90436436 |
| Ancestry replication | Hematuria (PheCode 593), African | Million Veteran Program | GCST90478559 |
| Positive control | Venous thromboembolism (I9_VTE) | FinnGen R12 | finngen_R12_I9_VTE |
| Positive control (secondary) | Venous embolism/thrombosis (PheCode 452) | Million Veteran Program | GCST90476007 |
| Bleeding benchmark | Gastrointestinal hemorrhage (PheCode 578) | Million Veteran Program | GCST90476109 |
| Negative control | Senile cataract (PheCode 366.2) | Million Veteran Program | GCST90477674 |
| LD reference | Phased genotypes, 525 unrelated European individuals | 1000 Genomes high-coverage panel | — |

## Harmonized data shipped with this repository

`data/` holds the harmonized, instrument-level datasets actually used for every
target × outcome pair in the manuscript (21 files, one per pair, named
`<target>__<outcome>.tsv`). Each row is one instrument, with the exposure
estimate (`bx`, `sx`, `px`, `eaf`), the outcome estimate aligned to the same
effect allele (`by`, `sy`, `py`, `eaf_y`) and `bx_inhibition`, the exposure
estimate sign-flipped so that all effects are per 1-SD genetically *lower*
protein level. These are derived values, not redistributed source files.

They let the primary analysis be reproduced with no network access and no
downloads:

```
python3 -I code/reproduce_from_data.py data
```

This recomputes every inverse-variance weighted estimate and the MVP + UK Biobank
meta-analysis (fixed-effect and random-effects) reported in the manuscript.

## Requirements

Python 3.13 with the packages pinned in `requirements.txt`
(NumPy 2.5, SciPy 1.18, pandas 3.0, pysam 0.24, matplotlib, python-docx, openpyxl).

```
pip install -r requirements.txt
```

The scripts are run with `python3 -I` (isolated mode) and take the data or output
directory as a positional argument.

## Running the analysis

Every script takes its directories as command-line arguments and writes nothing outside
them, so the repository can be cloned and run from any location:

```
mkdir -p data out figures
python3 -I code/fetch.py    data          # stream the cis regions of each summary-statistics file
python3 -I code/ldref.py    data          # build the 1000G EUR genotype matrices used for LD
python3 -I code/mr.py       data          # instrument selection, clumping, harmonization, Wald/IVW
python3 -I code/mr_sens.py  data out      # lead-variant, r2<0.001 clumping and PCA-IVW sensitivity
python3 -I code/mr_ukb.py   data out      # UK Biobank replication and fixed-effect combination
python3 -I code/full.py     data out      # all outcomes x targets x methods; coloc.abf; KLKB1; Steiger; power
python3 -I code/mvmr.py     data out      # multivariable MR with FinnGen VTE liability; conditional F
python3 -I code/meta_re.py  out           # fixed-effect vs DerSimonian-Laird random effects (Table S7)
python3 -I code/figs.py     data out figures   # Figures 1-4
python3 -I code/tables.py   figures       # Tables 1-2
python3 -I code/supp.py     out figures   # Supplementary Tables S1-S7
```

Each script takes the directories it reads from first and the directory it writes to last;
they default to `data`, `out` and `figures` under the current working directory. The analysis
scripts were run from an unrelated working directory to check that no path is assumed.

## Methods implemented

Instruments are variants within ±200 kb of the encoding gene with P < 5×10⁻⁸ and MAF > 1%;
palindromic variants with intermediate allele frequency (0.42–0.58) are dropped and the
remainder are clumped at r² < 0.1. Causal estimates use the Wald ratio for a single instrument
and inverse-variance weighting with multiplicative random effects otherwise, scaled to a
1-SD genetically *lower* protein level so that they mimic pharmacological inhibition.
Confidence intervals are 98.3% (Bonferroni correction for three targets). Colocalization uses
`coloc.abf` with priors 1×10⁻⁴ / 1×10⁻⁴ / 1×10⁻⁵ (1×10⁻⁶ as a sensitivity prior). The methods
are purpose-written implementations of the published methods cited in the manuscript, not
wrappers around an existing MR package.

## Outputs

`outputs/` holds the result files behind the manuscript's tables and figures:

- `mr_results.tsv` — every target × outcome × method estimate (Supplementary Table S3)
- `instruments_F11.tsv`, `instruments_F2.tsv`, `instruments_F10.tsv` — the primary instrument sets (Supplementary Table S2)
- `coloc.tsv` — colocalization posterior probabilities (Supplementary Table S4)
- `mvmr.json` — multivariable MR estimates and conditional F statistics (Supplementary Table S5)
- `steiger.tsv`, `power.tsv` — directionality and minimal detectable odds ratios (Supplementary Table S6)
- `meta_re.tsv` — fixed-effect versus random-effects meta-analysis (Supplementary Table S7)
- `klkb1_info.json` — which FXI instruments are also associated with plasma prekallikrein

The harmonized instrument-level data behind these results are in `data/` (see above).

## License

Code is released under the MIT License (`LICENSE`). The summary statistics themselves remain
under the terms of their respective sources.
