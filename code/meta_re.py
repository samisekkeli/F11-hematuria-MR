"""Fixed-effect and DerSimonian-Laird random-effects meta-analysis of the
MVP and UK Biobank hematuria estimates (Supplementary Table S7).

Usage: python3 -I meta_re.py <outdir>
Reads <outdir>/mr_results.tsv, writes <outdir>/meta_re.tsv.
All estimates are per 1-SD genetically lower protein level.
"""
import sys
import numpy as np, pandas as pd
from scipy.stats import norm, chi2

O = sys.argv[1]
Z = norm.ppf(1 - 0.05 / 3 / 2)        # Bonferroni, 3 targets, two-sided -> 98.3% CI
COH = ["Haematuria_MVP_EUR", "Haematuria_UKB_593"]
LAB = {"F11": "FXI", "F2": "Prothrombin", "F10": "Factor X"}


def ci(b, se):
    return "%.3f (%.3f\u2013%.3f)" % (np.exp(b), np.exp(b - Z * se), np.exp(b + Z * se))


d = pd.read_csv(f"{O}/mr_results.tsv", sep="\t")
d = d[d.method.str.contains("primary") & d.outcome.isin(COH)]

rows = []
for t in ["F11", "F2", "F10"]:
    s = d[d.target == t].set_index("outcome")
    y, se = s.log_or, s.se
    w = 1 / se ** 2
    fe = (w * y).sum() / w.sum()
    se_fe = np.sqrt(1 / w.sum())
    Q = (w * (y - fe) ** 2).sum()
    df = len(s) - 1
    pQ = chi2.sf(Q, df)
    I2 = max(0.0, (Q - df) / Q) * 100
    C = w.sum() - (w ** 2).sum() / w.sum()
    tau2 = max(0.0, (Q - df) / C)      # DerSimonian-Laird
    wr = 1 / (se ** 2 + tau2)
    re = (wr * y).sum() / wr.sum()
    se_re = np.sqrt(1 / wr.sum())
    rows.append([LAB[t], ci(y[COH[0]], se[COH[0]]), ci(y[COH[1]], se[COH[1]]),
                 ci(fe, se_fe), "%.2g" % (2 * norm.sf(abs(fe / se_fe))),
                 "%.2f" % Q, "%.2f" % pQ, "%.0f" % I2, "%.4f" % tau2,
                 ci(re, se_re), "%.2g" % (2 * norm.sf(abs(re / se_re)))])

out = pd.DataFrame(rows, columns=[
    "Target", "MVP OR (98.3% CI)", "UK Biobank OR (98.3% CI)",
    "Fixed-effect OR (98.3% CI)", "P", "Cochran Q", "P (Q)", "I\u00b2 (%)",
    "\u03c4\u00b2", "Random-effects OR (98.3% CI)", "P "])
out.to_csv(f"{O}/meta_re.tsv", sep="\t", index=False)
print(out.to_string(index=False))
