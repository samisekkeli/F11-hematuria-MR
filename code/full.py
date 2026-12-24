"""Full analysis: all outcomes x targets x methods; colocalization; KLKB1; Steiger; power."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)  # so sibling modules import under python3 -I
D = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else "data"
O = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else "out"
os.makedirs(O, exist_ok=True)
sys.argv = [sys.argv[0], D]  # mr.py reads its data directory from argv[1]
import mr, numpy as np, pandas as pd, json
from scipy import stats
Z = mr.Z983

# ---------- outcome loaders (return pos-keyed or rsid-keyed frames with ea_y, oa_y, by, sy, eaf_y, py) ----------
def load_mvpfmt(prefix, g):
    d = pd.read_csv(f"{D}/{prefix}_{g}.tsv", sep="\t")
    d = d[(d.effect_allele.str.len() == 1) & (d.other_allele.str.len() == 1)].dropna(subset=["odds_ratio", "ci_upper", "ci_lower"])
    d["by"] = np.log(d.odds_ratio); d["sy"] = (np.log(d.ci_upper) - np.log(d.ci_lower)) / (2 * mr.Z95)
    d = d[d.sy > 0]
    return d.rename(columns={"base_pair_location": "pos", "effect_allele": "ea_y", "other_allele": "oa_y",
                             "effect_allele_frequency": "eaf_y", "p_value": "py"})[["pos", "rsid", "ea_y", "oa_y", "by", "sy", "eaf_y", "py", "num_cases", "num_controls"]]

def load_fg(g):
    d = pd.read_csv(f"{D}/fgvte_{g}.tsv", sep="\t"); d.columns = [c.strip("#") for c in d.columns]
    d = d[(d.ref.str.len() == 1) & (d.alt.str.len() == 1)]
    d = d.rename(columns={"alt": "ea_y", "ref": "oa_y", "beta": "by", "sebeta": "sy", "af_alt": "eaf_y", "pval": "py"})
    d["rsid"] = d.rsids; d["num_cases"] = 26333; d["num_controls"] = 474015
    return d[["pos", "rsid", "ea_y", "oa_y", "by", "sy", "eaf_y", "py", "num_cases", "num_controls"]]

_ukb = None
def load_ukb(g):
    global _ukb
    if _ukb is None:
        u = pd.read_csv(f"{D}/ukb593_regions.tsv", sep="\t"); u.columns = [c.strip("#") for c in u.columns]
        u = u[(u.REF.str.len() == 1) & (u.ALT.str.len() == 1)]
        _ukb = u.rename(columns={"ID": "rsid", "ALT": "ea_y", "REF": "oa_y", "beta": "by", "sebeta": "sy", "pval": "py", "af": "eaf_y"})
        _ukb["num_cases"] = 16409; _ukb["num_controls"] = 379936
    return _ukb[["rsid", "ea_y", "oa_y", "by", "sy", "eaf_y", "py", "num_cases", "num_controls"]]

OUT = {  # name: (loader, key)
    "Haematuria_MVP_EUR": (lambda g: load_mvpfmt("mvp", g), "pos"),
    "Haematuria_UKB_593": (load_ukb, "rsid"),
    "Haematuria_MVP_AFR": (lambda g: load_mvpfmt("afr", g), "pos"),
    "VTE_FinnGen": (load_fg, "pos"),
    "VTE_MVP_452": (lambda g: load_mvpfmt("vte", g), "pos"),
    "GIbleed_MVP_578": (lambda g: load_mvpfmt("gib", g), "pos"),
    "Cataract_MVP_366.2": (lambda g: load_mvpfmt("cat", g), "pos"),
}

def harm(ins, out, key):
    m = ins.merge(out, on=key, how="inner", suffixes=("", "_o"))
    same = (m.ea == m.ea_y) & (m.oa == m.oa_y); flip = (m.ea == m.oa_y) & (m.oa == m.ea_y)
    m = m[same | flip].copy(); m.loc[flip[same | flip].values, "by"] *= -1
    return m.drop_duplicates("rsid")

def pca_ivw(bx, by, sy, R, thr=0.99):
    Phi = np.outer(bx / sy, bx / sy) * R
    w, v = np.linalg.eigh(Phi); idx = np.argsort(w)[::-1]; w, v = w[idx], v[:, idx]
    k = int(np.searchsorted(np.cumsum(w) / w.sum(), thr) + 1); U = v[:, :k]
    bxs = U.T @ (bx / sy ** 2); bys = U.T @ (by / sy ** 2)
    Om = U.T @ (np.outer(1 / sy, 1 / sy) * R) @ U; Wi = np.linalg.pinv(Om)
    est = (bxs @ Wi @ bys) / (bxs @ Wi @ bxs); se = np.sqrt(1 / (bxs @ Wi @ bxs))
    res = bys - est * bxs; Q = res @ Wi @ res; df = max(k - 1, 1)
    return dict(est=est, se_re=se * max(1, np.sqrt(Q / df)), Q=Q, df=k - 1, k=k)

def row(target, outcome, method, h, r):
    e, s = r["est"], r["se_re"]
    return dict(target=target, outcome=outcome, method=method, nsnp=len(h), OR=np.exp(e),
                lo983=np.exp(e - Z * s), hi983=np.exp(e + Z * s), lo95=np.exp(e - mr.Z95 * s), hi95=np.exp(e + mr.Z95 * s),
                p=2 * stats.norm.sf(abs(e / s)), Q=r.get("Q"), df=r.get("df"), log_or=e, se=s)

def instruments(g, x=None, ref=None, G=None, window=None):
    x = mr.load_pqtl(g) if x is None else x
    if window: x = x[(x.pos >= window[0]) & (x.pos <= window[1])]
    if ref is None: ref, G = mr.load_ld(g)
    sets = {}
    for lbl, r2 in [("IVW_r2<0.1 (primary)", 0.1), ("IVW_r2<0.001", 0.001), ("corr_r2<0.6", 0.6)]:
        sets[lbl] = mr.select(x, ref, G, r2)[0]
    sets["Lead SNP Wald"] = x[(x.eaf > 0.01) & (x.eaf < 0.99)].sort_values("px").iloc[[0]].merge(ref, on="pos", how="left")
    return sets, ref, G

def mr_all(g, sets, G, label=None, outcomes=OUT):
    rows = []
    for oname, (loader, key) in outcomes.items():
        out = loader('F11' if g == 'KLKB1' else g)
        for lbl, ins in sets.items():
            h = harm(ins, out, key)
            if len(h) == 0: continue
            bx = -h.bx.values
            if lbl.startswith("corr"):
                if len(h) < 2: continue
                hh = h.dropna(subset=["row"])
                Rm = mr.corr(G, hh.row.astype(int).values, hh.ldsign.values)
                r = pca_ivw(-hh.bx.values, hh.by.values, hh.sy.values, Rm); rows.append(row(label or g, oname, "PCA-IVW_r2<0.6", hh, r))
            else:
                r = mr.ivw(bx, h.by.values, h.sy.values); rows.append(row(label or g, oname, lbl, h, r))
    return rows

# ---------- coloc.abf ----------
def labf(b, se, W):
    V = se ** 2; r = W / (W + V); z = b / se
    return 0.5 * (np.log(1 - r) + r * z ** 2)

def coloc(b1, s1, b2, s2, p1=1e-4, p2=1e-4, p12=1e-5, W1=0.15 ** 2, W2=0.2 ** 2):
    """Giambartolomei 2014 coloc.abf; returns PP.H0..H4."""
    l1, l2 = labf(b1, s1, W1), labf(b2, s2, W2)
    lse = lambda a: a.max() + np.log(np.exp(a - a.max()).sum())
    L1, L2, L12 = lse(l1), lse(l2), lse(l1 + l2)
    S = L1 + L2
    lH3 = np.log(p1) + np.log(p2) + S + np.log1p(-np.exp(L12 - S)) if L12 < S else -np.inf
    lH = np.array([0.0, np.log(p1) + L1, np.log(p2) + L2, lH3, np.log(p12) + L12])
    f = np.isfinite(lH)
    pp = np.zeros(5); pp[f] = np.exp(lH[f] - lse(lH[f]))
    return pp

def coloc_pair(g, oname, x, priors=(1e-4, 1e-4, 1e-5)):
    loader, key = OUT[oname]; out = loader(g)
    m = harm(x.rename(columns={}), out, key)
    m = m[(m.eaf > 0.001) & (m.eaf < 0.999)]
    pp = coloc(m.bx.values, m.sx.values, m.by.values, m.sy.values, *priors)
    return dict(target=g, outcome=oname, nsnp=len(m), p12=priors[2], **{f"PP.H{i}": float(pp[i]) for i in range(5)})

if __name__ == "__main__":
    import os; os.makedirs(O, exist_ok=True)
    rows, colocs, steiger, power = [], [], [], []
    for g in ["F11", "F2", "F10"]:
        x = mr.load_pqtl(g)
        sets, ref, G = instruments(g, x)
        rows += mr_all(g, sets, G)
        # instrument table
        prim = sets["IVW_r2<0.1 (primary)"].copy(); prim["F"] = (prim.bx / prim.sx) ** 2
        prim.assign(target=g)[["target", "rsid", "pos", "ea", "oa", "eaf", "bx", "sx", "px", "F"]].to_csv(f"{O}/instruments_{g}.tsv", sep="\t", index=False)
        # coloc
        for o in ["VTE_FinnGen", "VTE_MVP_452", "Haematuria_MVP_EUR", "Haematuria_UKB_593", "GIbleed_MVP_578"]:
            for p12 in [1e-5, 1e-6]:
                colocs.append(coloc_pair(g, o, x, (1e-4, 1e-4, p12)))
        # power: min detectable OR at 80% power, alpha 0.05/3, MVP haematuria
        R2 = float((2 * prim.eaf * (1 - prim.eaf) * prim.bx ** 2).sum())
        R2lead = float((2 * sets["Lead SNP Wald"].eaf * (1 - sets["Lead SNP Wald"].eaf) * sets["Lead SNP Wald"].bx ** 2).sum())
        N, K = 39920 + 385155, 39920 / (39920 + 385155)
        za, zb = stats.norm.ppf(1 - 0.05 / 3 / 2), stats.norm.ppf(0.8)
        for lbl, r2v in [("primary set", R2), ("lead SNP", R2lead)]:
            b = (za + zb) / np.sqrt(N * r2v * K * (1 - K))
            power.append(dict(target=g, instrument=lbl, R2=r2v, min_OR_increase=float(np.exp(b)), min_OR_decrease=float(np.exp(-b))))
        # Steiger (lead + primary): R2 exposure vs R2 outcome on liability scale (approx via observed-scale z^2/N)
        h = harm(prim, load_mvpfmt("mvp", g), "pos")
        r2x = ((h.bx / h.sx) ** 2 / (47745 + (h.bx / h.sx) ** 2)).sum()
        r2y = ((h.by / h.sy) ** 2 / (N + (h.by / h.sy) ** 2)).sum()
        steiger.append(dict(target=g, R2_protein=float(r2x), R2_haematuria=float(r2y), correct_direction=bool(r2x > r2y)))

    # KLKB1 sensitivity for F11
    xk = mr.load_pqtl("KLKB1"); x11 = mr.load_pqtl("F11")
    sets11, ref, G = instruments("F11", x11)
    prim = sets11["IVW_r2<0.1 (primary)"]
    kk = prim[["pos"]].merge(xk[["pos", "bx", "sx", "px", "ea"]].rename(columns={"bx": "bk", "sx": "sk", "px": "pk", "ea": "eak"}), on="pos")
    prim2 = prim.merge(kk, on="pos", how="left")
    # exclude instruments associated with KLKB1 protein at p<5e-8 OR with |z_KLKB1| > |z_F11|
    excl = (prim2.pk < 5e-8)
    s_noK = {"IVW_r2<0.1 excl. KLKB1-pQTLs": prim2[~excl].drop(columns=["bk", "sk", "pk", "eak"])}
    rows += mr_all("F11", s_noK, G, label="F11 (KLKB1-pQTLs excluded)",
                   outcomes={k: OUT[k] for k in ["Haematuria_MVP_EUR", "Haematuria_UKB_593", "VTE_FinnGen"]})
    # F11 gene-only window (F11 gene ~186.265-186.290 Mb GRCh38; +/-10kb)
    sG, _, _ = instruments("F11", x11, ref, G, window=(186255000, 186300000))
    rows += mr_all("F11", {k: v for k, v in sG.items() if not k.startswith("corr")}, G, label="F11 (gene +/-10kb)",
                   outcomes={k: OUT[k] for k in ["Haematuria_MVP_EUR", "Haematuria_UKB_593", "VTE_FinnGen"]})
    # KLKB1 as its own exposure (same region LD panel)
    sK, _, _ = instruments("KLKB1", xk, ref, G)
    rows += mr_all("KLKB1", {k: v for k, v in sK.items() if not k.startswith("corr")}, G, label="KLKB1 (prekallikrein)",
                   outcomes={k: OUT[k] for k in ["Haematuria_MVP_EUR", "Haematuria_UKB_593", "VTE_FinnGen"]})
    for o in ["Haematuria_MVP_EUR", "VTE_FinnGen"]:
        colocs.append(coloc_pair("F11", o, xk) | {"target": "KLKB1"})
    # F11 vs KLKB1 protein coloc
    m = x11.merge(xk, on="pos", suffixes=("", "_k"))
    m = m[(m.ea == m.ea_k) & (m.oa == m.oa_k)]
    pp = coloc(m.bx.values, m.sx.values, m.bx_k.values, m.sx_k.values, W2=0.15 ** 2)
    colocs.append(dict(target="F11", outcome="KLKB1 protein", nsnp=len(m), p12=1e-5, **{f"PP.H{i}": float(pp[i]) for i in range(5)}))
    klkb1_info = dict(n_primary=len(prim), n_excluded=int(excl.sum()))

    pd.DataFrame(rows).to_csv(f"{O}/mr_results.tsv", sep="\t", index=False)
    pd.DataFrame(colocs).to_csv(f"{O}/coloc.tsv", sep="\t", index=False)
    pd.DataFrame(steiger).to_csv(f"{O}/steiger.tsv", sep="\t", index=False)
    pd.DataFrame(power).to_csv(f"{O}/power.tsv", sep="\t", index=False)
    json.dump(klkb1_info, open(f"{O}/klkb1_info.json", "w"))
    print("done", klkb1_info)
