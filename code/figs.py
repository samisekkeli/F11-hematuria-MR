import os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)  # so sibling modules import under python3 -I
D = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else "data"
O = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else "out"
FIG = os.path.abspath(sys.argv[3]) if len(sys.argv) > 3 else "figures"
os.makedirs(FIG, exist_ok=True)
sys.argv = [sys.argv[0], D]  # mr.py reads its data directory from argv[1]
import json, numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
import mr, full

plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.linewidth": 0.6,
                     "axes.edgecolor": "#666666", "xtick.color": "#444444", "ytick.color": "#444444",
                     "axes.labelcolor": "#191919", "text.color": "#191919"})
COL = {"F11": "#257de0", "F2": "#f47230", "F10": "#00b894"}
MK = {"F11": "o", "F2": "s", "F10": "D"}
NAME = {"F11": "Factor XI (F11)", "F2": "Prothrombin (F2)", "F10": "Factor X (F10)"}
R = pd.read_csv(f"{O}/mr_results.tsv", sep="\t")
C = json.load(open(f"{O}/gate_ukb_combined.json"))
M = json.load(open(f"{O}/mvmr.json"))
Z = mr.Z983

def get(t, o, m="IVW_r2<0.1 (primary)"):
    r = R[(R.target == t) & (R.outcome == o) & (R.method == m)].iloc[0]
    return r.OR, r.lo983, r.hi983, r.p

def save(fig, name):
    fig.savefig(f"{FIG}/{name}.png", dpi=400, bbox_inches="tight", facecolor="white")
    fig.savefig(f"{FIG}/{name}.tiff", dpi=400, bbox_inches="tight", facecolor="white", pil_kwargs={"compression": "tiff_lzw"})
    fig.savefig(f"{FIG}/{name}.pdf", bbox_inches="tight", facecolor="white")
    plt.close(fig)

def forest(ax, rows, xlim, xticks, title, null=1.0, show_text=True):
    """rows: list of (label, target or None(header), OR, lo, hi, p)"""
    n = len(rows); y = np.arange(n)[::-1]
    ax.axvline(null, color="#999999", lw=0.8, zorder=0)
    for yi, r in zip(y, rows):
        lab, t, est, lo, hi, p = r
        if t == "NA":
            ax.text(1.0, yi, "not estimated", ha="center", va="center", fontsize=6.5, color="#666666")
            continue
        if t is None:
            ax.text(xlim[0], yi, lab, ha="left", va="center", fontweight="bold", fontsize=7.5, transform=ax.transData)
            continue
        ax.plot([max(lo, xlim[0]), min(hi, xlim[1])], [yi, yi], color=COL[t], lw=1.6, solid_capstyle="round", zorder=2)
        ax.plot(est, yi, MK[t], ms=5.5, color=COL[t], mec="white", mew=0.8, zorder=3)
        if show_text:
            ax.text(1.02, yi, f"{est:.2f} ({lo:.2f}–{hi:.2f})", transform=ax.get_yaxis_transform(), va="center", fontsize=7)
    ax.set_xscale("log"); ax.set_xlim(*xlim); ax.set_xticks(xticks); ax.set_xticklabels([f"{x:g}" for x in xticks])
    ax.minorticks_off(); ax.set_yticks(y)
    ax.set_yticklabels([("   " + r[0]) if r[1] else "" for r in rows], fontsize=7.5)
    ax.set_ylim(-1, n - 0.4)
    for s in ["top", "right", "left"]: ax.spines[s].set_visible(False)
    ax.tick_params(axis="y", length=0)
    ax.set_title(title, loc="left", fontsize=8.5, fontweight="bold")

# ---------------- Figure 2: main forest ----------------
def fig2():
    tg = ["F11", "F2", "F10"]
    vte = []
    for t in tg: vte.append((NAME[t], t, *get(t, "VTE_FinnGen")))
    blocks = [("Hematuria – MVP (European; 39,920 cases)", "Haematuria_MVP_EUR"),
              ("Hematuria – UK Biobank (16,409 cases)", "Haematuria_UKB_593"),
              ("Hematuria – combined (fixed effect)", "comb"),
              ("GI bleeding – MVP (47,936 cases)", "GIbleed_MVP_578"),
              ("Negative control: cataract – MVP (197,600 cases)", "Cataract_MVP_366.2")]
    rows = []
    for h, o in blocks:
        rows.append((h, None, 0, 0, 0, 0))
        for t in tg:
            if o == "comb":
                e, s, _ = C[f"{t}_r2<0.1"]["comb"]
                from scipy import stats
                rows.append((NAME[t], t, np.exp(e), np.exp(e - Z * s), np.exp(e + Z * s), 2 * stats.norm.sf(abs(e / s))))
            else:
                rows.append((NAME[t], t, *get(t, o)))
    fig = plt.figure(figsize=(7.2, 6.4))
    ax1 = fig.add_axes([0.30, 0.83, 0.42, 0.12]); ax2 = fig.add_axes([0.30, 0.08, 0.42, 0.66])
    forest(ax1, vte, (0.25, 1.2), [0.25, 0.5, 1], "A  Positive control: VTE (FinnGen)")
    forest(ax2, rows, (0.75, 1.5), [0.8, 0.9, 1, 1.2, 1.4], "B  Bleeding outcomes and negative control")
    for ax in (ax1, ax2): ax.text(1.02, 1.0, "OR (98.3% CI)", transform=ax.transAxes, fontsize=7, fontweight="bold", va="bottom")
    ax2.set_xlabel("Odds ratio per 1-SD genetically lower protein (log scale)", labelpad=20)
    ax2.text(0.97, -0.085, "Higher risk →", transform=ax2.transAxes, ha="right", fontsize=7, color="#666666")
    ax2.text(0.03, -0.085, "← Lower risk", transform=ax2.transAxes, ha="left", fontsize=7, color="#666666")
    save(fig, "Figure2_forest_main")

# ---------------- Figure 4: F11 sensitivity ----------------
def fig4():
    spec = [("Primary: IVW, r² < 0.1", "F11", "IVW_r2<0.1 (primary)"),
            ("IVW, r² < 0.001", "F11", "IVW_r2<0.001"),
            ("Lead variant (Wald ratio)", "F11", "Lead SNP Wald"),
            ("PCA-IVW, r² < 0.6", "F11", "PCA-IVW_r2<0.6"),
            ("KLKB1 pQTLs excluded", "F11 (KLKB1-pQTLs excluded)", "IVW_r2<0.1 excl. KLKB1-pQTLs"),
            ("F11 gene ±10 kb only", "F11 (gene +/-10kb)", "IVW_r2<0.1 (primary)")]
    fig, axs = plt.subplots(1, 2, figsize=(7.4, 3.1))
    for ax, (o, ttl) in zip(axs, [("Haematuria_MVP_EUR", "A  Hematuria – MVP"), ("Haematuria_UKB_593", "B  Hematuria – UK Biobank")]):
        rows = []
        for lab, t, m in spec:
            r = R[(R.target == t) & (R.outcome == o) & (R.method == m)].iloc[0]
            rows.append((lab, "F11", r.OR, r.lo983, r.hi983, r.p))
        if o == "Haematuria_MVP_EUR":
            mm = M["F11_r2<0.1"]["protein"]; rows.append(("MVMR, adjusted for VTE liability", "F11", mm["OR"], mm["lo"], mm["hi"], mm["p"]))
        else:
            rows.append(("MVMR", "NA", 0, 0, 0, 0))
        forest(ax, rows, (0.75, 1.15), [0.8, 0.9, 1, 1.1], ttl)
        ax.axvline(1.10, color="#999999", lw=0.8, ls=(0, (3, 2)), zorder=0)
        ax.text(1.10, -0.75, "1.10 threshold", fontsize=6, color="#666666", ha="center")
        ax.set_xlabel("OR per 1-SD lower FXI (98.3% CI)", labelpad=10)
    axs[1].set_yticklabels([])
    fig.subplots_adjust(wspace=0.75, left=0.27, right=0.86)
    save(fig, "Figure4_F11_sensitivity")

# ---------------- Figure 3: regional plots ----------------
def fig3():
    fig, axs = plt.subplots(3, 2, figsize=(7.4, 6.2), sharex="col")
    cc = json.load(open("/dev/null")) if False else None
    co = pd.read_csv(f"{O}/coloc.tsv", sep="\t")
    for j, g in enumerate(["F11", "F2"]):
        x = mr.load_pqtl(g); ref, G = mr.load_ld(g)
        lead = x[(x.eaf > 0.01) & (x.eaf < 0.99)].sort_values("px").iloc[0]
        li = ref.index[ref.pos == lead.pos]
        Xs = G - G.mean(1, keepdims=True); Xs /= (Xs.std(1, keepdims=True) + 1e-12)
        r2 = ((Xs @ Xs[li[0]]) / Xs.shape[1]) ** 2 if len(li) else np.zeros(len(ref))
        r2m = pd.Series(r2, index=ref.pos)
        tracks = [("Protein (UKB Olink)", x.rename(columns={"px": "p"})[["pos", "p"]]),
                  ("VTE (FinnGen)", full.load_fg(g)[["pos", "py"]].rename(columns={"py": "p"})),
                  ("Hematuria (MVP)", full.load_mvpfmt("mvp", g)[["pos", "py"]].rename(columns={"py": "p"}))]
        for i, (lab, d) in enumerate(tracks):
            ax = axs[i, j]; d = d.dropna(); d = d[d.p > 0]
            rr = d.pos.map(r2m.to_dict())
            lp = -np.log10(d.p.clip(lower=1e-300))
            bins = [(-1, 0.2, "#c9c9c9"), (0.2, 0.5, "#9ec5f0"), (0.5, 0.8, "#4d97e6"), (0.8, 1.01, "#1a4f8f")]
            unk = rr.isna()
            ax.scatter(d.pos[unk] / 1e6, lp[unk], s=4, color="#e3e3e3", lw=0)
            for lo, hi, c in bins:
                k = (~unk) & (rr > lo) & (rr <= hi)
                ax.scatter(d.pos[k] / 1e6, lp[k], s=5, color=c, lw=0)
            ax.scatter([lead.pos / 1e6], [lp[d.pos == lead.pos].max() if (d.pos == lead.pos).any() else 0], marker="D", s=22, color="#6a4ce2", ec="white", lw=0.6, zorder=5)
            if lab.startswith("Protein"):
                ax.set_title(f"{NAME[g]} locus (chr{ {'F11':4,'F2':11}[g]}, GRCh38)", fontsize=8.5, fontweight="bold", loc="left")
            ax.set_ylabel(f"{lab}\n−log10 P", fontsize=7)
            ax.axhline(-np.log10(5e-8), color="#999999", lw=0.6, ls=(0, (3, 2)))
            for s in ["top", "right"]: ax.spines[s].set_visible(False)
            if i > 0:
                oname = {"VTE (FinnGen)": "VTE_FinnGen", "Hematuria (MVP)": "Haematuria_MVP_EUR"}[lab]
                h4 = co[(co.target == g) & (co.outcome == oname) & (co.p12 == 1e-5)]["PP.H4"].iloc[0]
                ax.text(0.98, 0.9, f"coloc PP.H4 = {h4:.2f}", transform=ax.transAxes, ha="right", fontsize=7)
        axs[2, j].set_xlabel("Position (Mb)")
    from matplotlib.lines import Line2D
    hand = [Line2D([], [], marker="o", ls="", color=c, ms=4, label=l) for c, l in
            [("#1a4f8f", "r² > 0.8"), ("#4d97e6", "0.5–0.8"), ("#9ec5f0", "0.2–0.5"), ("#c9c9c9", "< 0.2"), ("#e3e3e3", "not in LD panel")]] + \
           [Line2D([], [], marker="D", ls="", color="#6a4ce2", ms=5, label="lead pQTL")]
    fig.legend(handles=hand, loc="lower center", ncol=6, fontsize=7, frameon=False, bbox_to_anchor=(0.5, -0.01))
    fig.subplots_adjust(hspace=0.25, wspace=0.3, bottom=0.11)
    save(fig, "Figure3_regional_coloc")

# ---------------- Figure 1: design ----------------
def fig1():
    fig, ax = plt.subplots(figsize=(7.4, 4.6)); ax.set_xlim(0, 100); ax.set_ylim(0, 62); ax.axis("off")
    def box(x, y, w, h, txt, fc="#f4f6f9", ec="#8a94a6", bold=False, fs=7):
        ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.4,rounding_size=1.2", fc=fc, ec=ec, lw=0.8))
        ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else "normal", linespacing=1.3)
    def arr(x1, y1, x2, y2, c="#666666", ls="-"):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-|>", color=c, lw=0.9, ls=ls, shrinkA=2, shrinkB=2))
    ax.text(0, 60, "A  Study design", fontsize=8.5, fontweight="bold")
    y0 = 40
    for i, g in enumerate(["F11", "F2", "F10"]):
        box(1, y0 + 12 - i * 7, 15, 5, NAME[g].replace(" (", "\n("), fc="white", ec=COL[g], fs=6.8)
    ax.text(8.5, y0 - 4, "Drug targets\nFXI: abelacimab, asundexian, milvexian\nF2: warfarin, dabigatran   F10: FXa inhibitors", ha="center", fontsize=5.8, color="#555555", va="top")
    box(20, y0 + 2, 27, 18, "Cis-pQTL instruments\nUKB Olink (Loya 2025; n = 47,745)\n±200 kb, P < 5×10⁻⁸, MAF > 1%\nclumped r² < 0.1 (1000G EUR)\nscaled to 1-SD lower protein", fs=6.0)
    for i in range(3): arr(16.5, y0 + 14.5 - i * 7, 19.5, y0 + 11)
    outs = [("Positive control: VTE\nFinnGen R12 (26,333) · MVP (26,284)", 54),
            ("Primary: hematuria\nMVP EUR PheCode 593 (39,920)", 47),
            ("Replication: hematuria\nUKB PheCode 593 (16,409) · MVP AFR (12,245)", 40),
            ("Benchmark: GI bleeding\nMVP PheCode 578 (47,936)", 33),
            ("Negative control: cataract\nMVP PheCode 366.2 (197,600)", 26)]
    for t, y in outs:
        box(50.5, y - 1, 33, 5.2, t, fs=5.9); arr(47.5, y0 + 11, 50.5, y + 1.6)
    box(86.5, 33, 13, 22, "Analyses\nWald / IVW\nPCA-IVW\nColocalization\nMVMR (VTE)\nKLKB1 exclusion\nSteiger · power", fc="white", fs=6.3)
    ax.text(0, 22.5, "B  Treatment-mediated pathway (potential bias)", fontsize=8.5, fontweight="bold")
    nodes = [("Genetically\nhigher FXI / F2", 2), ("Venous\nthromboembolism", 27), ("Anticoagulant\nprescription", 52), ("Hematuria\n(diagnosis)", 77)]
    for t, x in nodes: box(x, 5, 18, 8, t, fc="white", fs=6.8)
    for (t, x), (t2, x2) in zip(nodes[:-1], nodes[1:]): arr(x + 18.5, 9, x2 - 0.5, 9)
    ax.annotate("", xy=(86, 13.6), xytext=(11, 13.6), arrowprops=dict(arrowstyle="-|>", color="#257de0", lw=0.9, ls=(0, (3, 2)), connectionstyle="arc3,rad=-0.08"))
    ax.text(48.5, 19.2, "Direct hemostatic effect (target of inference): lower protein → more bleeding", ha="center", fontsize=6.3, color="#1a4f8f")
    ax.text(48.5, 1.2, "Indirect path biases inhibition-mimicking estimates toward the null / protection; addressed by MVMR with VTE liability", ha="center", fontsize=6.0, color="#555555")
    save(fig, "Figure1_design")

for f in (fig1, fig2, fig3, fig4): f()
print("ok")
