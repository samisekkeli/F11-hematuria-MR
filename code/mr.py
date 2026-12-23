"""Drug-target cis-MR gate analysis (F11, F2, F10 -> haematuria).
Usage: python3 -I mr.py <datadir>
All estimates scaled to 1-SD genetically LOWER protein (inhibition-mimicking).
"""
import sys, pickle, json
import numpy as np, pandas as pd
from scipy import stats

D = sys.argv[1]
Z983 = stats.norm.ppf(1 - 0.05 / 3 / 2)   # Bonferroni 3 targets, two-sided -> 98.33% CI
Z95 = 1.959964
PAL = {("A", "T"), ("T", "A"), ("C", "G"), ("G", "C")}
COMP = {"A": "T", "T": "A", "C": "G", "G": "C"}


def load_pqtl(gene):
    d = pd.read_csv(f"{D}/pqtl_{gene}.tsv", sep="\t", dtype={"chromosome": str})
    d = d.dropna(subset=["beta", "standard_error"])
    d = d[(d.effect_allele.str.len() == 1) & (d.other_allele.str.len() == 1)]
    d = d.rename(columns={"base_pair_location": "pos", "effect_allele": "ea", "other_allele": "oa",
                          "beta": "bx", "standard_error": "sx", "effect_allele_frequency": "eaf", "p_value": "px"})
    return d[["pos", "rsid", "ea", "oa", "bx", "sx", "eaf", "px"]]


def load_mvp(gene):
    d = pd.read_csv(f"{D}/mvp_{gene}.tsv", sep="\t", dtype={"chromosome": str})
    d = d[(d.effect_allele.str.len() == 1) & (d.other_allele.str.len() == 1)]
    d = d.dropna(subset=["odds_ratio", "ci_upper", "ci_lower", "p_value"])
    d["by"] = np.log(d.odds_ratio)
    d["sy"] = (np.log(d.ci_upper) - np.log(d.ci_lower)) / (2 * Z95)
    # cross-check: SE from p-value
    z = stats.norm.isf(d.p_value.clip(lower=1e-300) / 2)
    d["sy_p"] = np.abs(d.by) / z
    d = d.rename(columns={"base_pair_location": "pos", "effect_allele": "ea_y", "other_allele": "oa_y",
                          "effect_allele_frequency": "eaf_y", "p_value": "py"})
    return d[["pos", "ea_y", "oa_y", "by", "sy", "sy_p", "eaf_y", "py"]]


def load_ld(gene):
    ids, G = pickle.load(open(f"{D}/ld_{gene}.pkl", "rb"))
    ref = pd.DataFrame(ids, columns=["pos", "ref", "alt", "af_ref"])
    ref["row"] = np.arange(len(ref))
    return ref, G.astype(float)


def attach_ld(x, ref):
    """Match exposure SNPs to LD panel; sign = +1 if exposure ea == panel alt."""
    m = x.merge(ref, on="pos", how="inner")
    same = (m.ea == m.alt) & (m.oa == m.ref)
    flip = (m.ea == m.ref) & (m.oa == m.alt)
    m = m[same | flip].copy()
    m["ldsign"] = np.where((m.ea == m.alt) & (m.oa == m.ref), 1.0, -1.0)
    return m.drop_duplicates("pos")


def corr(G, rows, signs):
    X = G[rows].T
    X = (X - X.mean(0)) / X.std(0)
    R = (X.T @ X) / X.shape[0]
    return R * np.outer(signs, signs)


def select(x, ref, G, r2max, p=5e-8, maf=0.01):
    s = x[(x.px < p) & (x.eaf > maf) & (x.eaf < 1 - maf)].copy()
    pal = s.apply(lambda r: (r.ea, r.oa) in PAL and 0.42 <= r.eaf <= 0.58, axis=1)
    s = s[~pal]
    s = attach_ld(s, ref).sort_values("px")
    keep = []
    for i, r in s.iterrows():
        if not keep:
            keep.append(i); continue
        rows = [s.loc[k, "row"] for k in keep] + [r.row]
        R = corr(G, rows, np.ones(len(rows)))
        if np.all(R[-1, :-1] ** 2 < r2max):
            keep.append(i)
    return s.loc[keep], len(s)


def harmonise(ins, out):
    m = ins.merge(out, on="pos", how="inner")
    same = (m.ea == m.ea_y) & (m.oa == m.oa_y)
    flip = (m.ea == m.oa_y) & (m.oa == m.ea_y)
    m = m[same | flip].copy()
    m.loc[flip[same | flip].values, "by"] *= -1
    return m


def ivw(bx, by, sy, R=None):
    """bx oriented per 1-SD LOWER protein. Returns est, se (fixed), se (mult. random), Q, df."""
    bx, by, sy = map(np.asarray, (bx, by, sy))
    if len(bx) == 1:
        est = by[0] / bx[0]; se = sy[0] / abs(bx[0])
        return dict(est=est, se=se, se_re=se, Q=np.nan, df=0)
    if R is None:
        W = np.diag(1 / sy ** 2)
    else:
        W = np.linalg.inv(np.outer(sy, sy) * R)
    est = (bx @ W @ by) / (bx @ W @ bx)
    se = np.sqrt(1 / (bx @ W @ bx))
    res = by - est * bx
    Q = res @ W @ res; df = len(bx) - 1
    se_re = se * max(1, np.sqrt(Q / df))
    return dict(est=est, se=se, se_re=se_re, Q=Q, df=df)


def fmt(r, z):
    e, s = r["est"], r["se_re"]
    return dict(OR=np.exp(e), lo=np.exp(e - z * s), hi=np.exp(e + z * s),
                p=2 * stats.norm.sf(abs(e / s)))


def run(gene, out_df, label, x=None, ref=None, G=None):
    x = load_pqtl(gene) if x is None else x
    if ref is None:
        ref, G = load_ld(gene)
    res = {}
    for tag, r2 in [("clump_r2_0.1", 0.1), ("corr_r2_0.6", 0.6)]:
        ins, nsig = select(x, ref, G, r2)
        h = harmonise(ins, out_df)
        bx = -h.bx.values  # 1-SD LOWER protein
        R = corr(G, h.row.values, h.ldsign.values) if (tag.startswith("corr") and len(h) > 1) else None
        if tag.startswith("clump") and len(h) > 1:
            Rchk = corr(G, h.row.values, h.ldsign.values)
        r = ivw(bx, h.by.values, h.sy.values, R)
        F = (h.bx / h.sx) ** 2
        R2 = (2 * h.eaf * (1 - h.eaf) * h.bx ** 2).sum()
        res[tag] = dict(n_sig=int(nsig), n_ins=len(ins), n_harm=len(h), snps=list(h.rsid),
                        Fmean=float(F.mean()), Fmin=float(F.min()) if len(h) else np.nan, R2=float(R2),
                        Q=float(r["Q"]) if r["df"] else None, df=r["df"],
                        est=float(r["est"]), se=float(r["se_re"]),
                        ci983=fmt(r, Z983), ci95=fmt(r, Z95))
        h.assign(bx_lower=bx).to_csv(f"{D}/../out/harm_{gene}_{label}_{tag}.tsv", sep="\t", index=False)
    return res


if __name__ == "__main__":
    import os
    os.makedirs(f"{D}/../out", exist_ok=True)
    allres = {}
    for g in ["F11", "F2", "F10"]:
        mvp = load_mvp(g)
        allres[f"{g}_MVP_EUR"] = run(g, mvp, "MVP")
        # SE derivation check
        c = mvp[mvp.py < 0.05]
        allres[f"{g}_MVP_EUR"]["se_check_median_ratio_ci_vs_p"] = float((c.sy / c.sy_p).median())
    json.dump(allres, open(f"{D}/../out/gate_mvp.json", "w"), indent=1, default=float)
    for k, v in allres.items():
        print("==", k, "SE ratio(CI/p) =", round(v["se_check_median_ratio_ci_vs_p"], 4))
        for t in ["clump_r2_0.1", "corr_r2_0.6"]:
            r = v[t]; c = r["ci983"]
            print(f"  {t}: sig={r['n_sig']} ins={r['n_ins']} harm={r['n_harm']} Fmean={r['Fmean']:.0f} Fmin={r['Fmin']:.0f} R2={r['R2']:.4f} "
                  f"Q={r['Q']} df={r['df']} | OR={c['OR']:.3f} 98.3%CI {c['lo']:.3f}-{c['hi']:.3f} p={c['p']:.3g} | 95%CI {r['ci95']['lo']:.3f}-{r['ci95']['hi']:.3f}")
            print("    SNPs:", ",".join(map(str, r["snps"][:12])))
