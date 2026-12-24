"""MVMR: protein (cis) + VTE liability (genome-wide FinnGen) -> haematuria (MVP EUR)."""
import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)  # so sibling modules import under python3 -I
D = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else "data"
O = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else "out"
os.makedirs(O, exist_ok=True)
sys.argv = [sys.argv[0], D]  # mr.py reads its data directory from argv[1]
import mr, full, numpy as np, pandas as pd, pysam, json
from scipy import stats
EBI = "https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/"
PQ = {"F11": "GCST90469001-GCST90470000/GCST90469165/harmonised/GCST90469165.h.tsv.gz",
      "F2": "GCST90469001-GCST90470000/GCST90469169/harmonised/GCST90469169.h.tsv.gz",
      "F10": "GCST90469001-GCST90470000/GCST90469163/harmonised/GCST90469163.h.tsv.gz"}
MVP = "GCST90476001-GCST90477000/GCST90476140/harmonised/GCST90476140.h.tsv.gz"
CIS = {"F11": (4, 186065000, 186490000), "F2": (11, 46519000, 46940000), "F10": (13, 112922000, 113349000)}

# --- VTE genome-wide leads: distance clumping (+/-1 Mb), SNVs, MAF>1% ---
v = pd.read_csv(f"{D}/fgvte_gwsig.tsv", sep="\t"); v.columns = [c.strip("#") for c in v.columns]
v = v[(v.ref.str.len() == 1) & (v.alt.str.len() == 1) & (v.af_alt.between(0.01, 0.99))]
v["chrom"] = v.chrom.astype(str).str.replace("chr", "").replace({"23": "X"})
v = v[v.chrom != "X"].sort_values("pval")
leads = []
for _, r in v.iterrows():
    if any((r.chrom == l.chrom) and abs(r.pos - l.pos) < 1_000_000 for l in leads): continue
    leads.append(r)
leads = pd.DataFrame(leads)
incis = leads.apply(lambda r: any(int(r.chrom) == c and s - 500000 < r.pos < e + 500000 for c, s, e in CIS.values()), axis=1)
print("VTE leads:", len(leads), "excluding near F11/F2/F10:", int(incis.sum()))
leads = leads[~incis]

def lookup(url, rows, cols):
    t = pysam.TabixFile(url); out = {}
    for _, r in rows.iterrows():
        for rec in t.fetch(str(r.chrom), int(r.pos) - 1, int(r.pos)):
            f = rec.split("\t")
            if int(f[cols["pos"]]) == int(r.pos): out.setdefault((str(r.chrom), int(r.pos)), []).append(f)
    return out

def match(recs, ea, oa, ci, val):
    """return effect for allele `ea` vs `oa` from harmonised records."""
    for f in recs:
        e, o = f[ci["ea"]], f[ci["oa"]]
        if (e, o) == (ea, oa): return val(f), 1
        if (e, o) == (oa, ea): return val(f), -1
    return None, 0

PQC = dict(pos=1, ea=2, oa=3); MVC = dict(pos=1, ea=2, oa=3)
mv_recs = lookup(EBI + MVP, leads, MVC)
Z95 = 1.959964
def mvp_val(f):
    orr, cu, cl = float(f[4]), float(f[9]), float(f[10]); return np.log(orr), (np.log(cu) - np.log(cl)) / (2 * Z95)

results = {}
for g in ["F11", "F2", "F10"]:
    pq_recs = lookup(EBI + PQ[g], leads, PQC)
    rows = []
    for _, r in leads.iterrows():
        k = (str(r.chrom), int(r.pos))
        if k not in pq_recs or k not in mv_recs: continue
        (bp, sp), s1 = match(pq_recs[k], r.alt, r.ref, PQC, lambda f: (float(f[4]), float(f[5])))if True else None
        (by, sy), s2 = match(mv_recs[k], r.alt, r.ref, MVC, mvp_val)
        if s1 == 0 or s2 == 0: continue
        rows.append(dict(snp=r.rsids, src="VTE", b_prot=s1 * bp, s_prot=sp, b_vte=r.beta, s_vte=r.sebeta, by=s2 * by, sy=sy))
    # cis protein instruments (strict r2<0.001 to limit correlation) with FinnGen VTE + MVP haematuria
    x = mr.load_pqtl(g); ref, G = mr.load_ld(g)
    for lbl, r2 in [("r2<0.001", 0.001), ("r2<0.1", 0.1)]:
        ins = mr.select(x, ref, G, r2)[0]
        hv = full.harm(ins, full.load_fg(g), "pos").rename(columns={"by": "b_vte", "sy": "s_vte"})[["pos", "rsid", "bx", "sx", "b_vte", "s_vte"]]
        hy = full.harm(ins, full.load_mvpfmt("mvp", g), "pos")[["pos", "by", "sy"]]
        cis = hv.merge(hy, on="pos")
        cis = pd.DataFrame(dict(snp=cis.rsid, src="cis", b_prot=cis.bx, s_prot=cis.sx, b_vte=cis.b_vte, s_vte=cis.s_vte, by=cis.by, sy=cis.sy))
        dat = pd.concat([pd.DataFrame(rows), cis], ignore_index=True)
        X = np.c_[-dat.b_prot.values, dat.b_vte.values]  # protein per 1-SD LOWER
        w = 1 / dat.sy.values ** 2
        XtW = X.T * w; B = np.linalg.solve(XtW @ X, XtW @ dat.by.values)
        res = dat.by.values - X @ B; phi = max(1, (w * res ** 2).sum() / (len(dat) - 2))
        cov = np.linalg.inv(XtW @ X) * phi; se = np.sqrt(np.diag(cov))
        # conditional F (Sanderson 2021, cov between exposures assumed 0 - two-sample)
        def condF(a, sa, b, sb):
            wa = 1 / sa ** 2; d = (wa * a * b).sum() / (wa * b * b).sum()
            Q = ((a - d * b) ** 2 / (sa ** 2 + d ** 2 * sb ** 2)).sum(); return Q / (len(a) - 1)
        Fp = condF(dat.b_prot.values, dat.s_prot.values, dat.b_vte.values, dat.s_vte.values)
        Fv = condF(dat.b_vte.values, dat.s_vte.values, dat.b_prot.values, dat.s_prot.values)
        z = mr.Z983
        results[f"{g}_{lbl}"] = dict(n_vte=len(rows), n_cis=len(cis),
            protein=dict(OR=float(np.exp(B[0])), lo=float(np.exp(B[0] - z * se[0])), hi=float(np.exp(B[0] + z * se[0])), p=float(2 * stats.norm.sf(abs(B[0] / se[0])))),
            vte_per_logOR=dict(OR=float(np.exp(B[1])), lo=float(np.exp(B[1] - z * se[1])), hi=float(np.exp(B[1] + z * se[1])), p=float(2 * stats.norm.sf(abs(B[1] / se[1])))),
            condF_protein=float(Fp), condF_vte=float(Fv), phi=float(phi))
        dat.to_csv(f"{O}/mvmr_data_{g}_{lbl}.tsv", sep="\t", index=False)
json.dump(results, open(f"{O}/mvmr.json", "w"), indent=1)
for k, r in results.items():
    p, vt = r["protein"], r["vte_per_logOR"]
    print(f"{k}: nVTE={r['n_vte']} ncis={r['n_cis']} | protein OR={p['OR']:.3f} ({p['lo']:.3f}-{p['hi']:.3f}) p={p['p']:.3g} | VTE OR={vt['OR']:.3f} ({vt['lo']:.3f}-{vt['hi']:.3f}) p={vt['p']:.3g} | condF prot={r['condF_protein']:.1f} vte={r['condF_vte']:.1f}")
