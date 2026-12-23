"""Reproduce the primary MR estimates from the harmonized datasets in data/.

Usage: python3 -I reproduce_from_data.py <data_dir>

This script needs no network access and no external summary-statistics files:
it reads only the harmonized instrument-level files shipped with this
repository, and recomputes the inverse-variance weighted estimates and the
MVP + UK Biobank meta-analysis reported in the manuscript.
All estimates are per 1-SD genetically LOWER protein level.
"""
import sys, glob, os
import numpy as np, pandas as pd
from scipy.stats import norm, chi2

D = sys.argv[1]
Z = norm.ppf(1 - 0.05 / 3 / 2)          # Bonferroni, 3 targets -> 98.3% CI


def ivw(bx, by, sy):
    """IVW with multiplicative random effects (as in the primary analysis)."""
    w = 1 / sy ** 2
    b = (w * bx * by).sum() / (w * bx ** 2).sum()
    se = np.sqrt(1 / (w * bx ** 2).sum())
    if len(bx) > 1:
        res = by - b * bx
        phi = (w * res ** 2).sum() / (len(bx) - 1)
        se *= max(1.0, np.sqrt(phi))
    return b, se


def fmt(b, se):
    return "%.3f (%.3f-%.3f)" % (np.exp(b), np.exp(b - Z * se), np.exp(b + Z * se))


est = {}
for f in sorted(glob.glob(os.path.join(D, "*__*.tsv"))):
    target, outcome = os.path.basename(f)[:-4].split("__")
    d = pd.read_csv(f, sep="\t")
    b, se = ivw(d.bx_inhibition.values, d.by.values, d.sy.values)
    est[(target, outcome)] = (b, se, len(d))
    print("%-4s %-20s n=%-3d %s" % (target, outcome, len(d), fmt(b, se)))

print("\nMVP + UK Biobank meta-analysis of hematuria")
for t in ["F11", "F2", "F10"]:
    e = [est[(t, o)] for o in ("Haematuria_MVP_EUR", "Haematuria_UKB_593")]
    y = np.array([x[0] for x in e]); se = np.array([x[1] for x in e]); w = 1 / se ** 2
    fe = (w * y).sum() / w.sum(); se_fe = np.sqrt(1 / w.sum())
    Q = (w * (y - fe) ** 2).sum(); I2 = max(0.0, (Q - 1) / Q) * 100
    C = w.sum() - (w ** 2).sum() / w.sum(); tau2 = max(0.0, (Q - 1) / C)
    wr = 1 / (se ** 2 + tau2); re = (wr * y).sum() / wr.sum(); se_re = np.sqrt(1 / wr.sum())
    print("%-4s fixed %s  I2=%.0f%% (Q P=%.2f)  random %s"
          % (t, fmt(fe, se_fe), I2, chi2.sf(Q, 1), fmt(re, se_re)))
