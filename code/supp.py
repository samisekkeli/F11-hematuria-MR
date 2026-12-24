import os, sys
import json, pandas as pd, numpy as np
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.section import WD_ORIENT
from docx.oxml.ns import qn
O = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else "out"
OUT = os.path.abspath(sys.argv[2]) if len(sys.argv) > 2 else O
os.makedirs(OUT, exist_ok=True)
d=Document(); st=d.styles["Normal"]; st.font.name="Times New Roman"; st.font.size=Pt(9); st.element.rPr.rFonts.set(qn("w:eastAsia"),"Times New Roman")
s=d.sections[0]; s.orientation=WD_ORIENT.LANDSCAPE; s.page_width,s.page_height=Cm(29.7),Cm(21.0)
for m in ("left_margin","right_margin","top_margin","bottom_margin"): setattr(s,m,Cm(1.5))
def H(t): p=d.add_paragraph(); r=p.add_run(t); r.bold=True; r.font.size=Pt(12)
def N(t): p=d.add_paragraph(); r=p.add_run(t); r.font.size=Pt(8.5)
def T(df):
    t=d.add_table(rows=1,cols=len(df.columns)); t.style="Table Grid"
    for i,c in enumerate(df.columns): t.rows[0].cells[i].text=""; rr=t.rows[0].cells[i].paragraphs[0].add_run(str(c)); rr.bold=True; rr.font.size=Pt(8)
    for _,row in df.iterrows():
        cells=t.add_row().cells
        for i,v in enumerate(row): cells[i].text=""; rr=cells[i].paragraphs[0].add_run(str(v)); rr.font.size=Pt(8)
p=d.add_paragraph(); r=p.add_run("Supplementary material — Genetically proxied factor XI inhibition and hematuria: a drug-target Mendelian randomization study"); r.bold=True; r.font.size=Pt(13)
N("Contents: Table S1 STROBE-MR checklist; Table S2 Instruments; Table S3 All MR estimates; Table S4 Colocalization; Table S5 Multivariable MR; Table S6 Steiger directionality and power; Table S7 Fixed- versus random-effects meta-analysis of the hematuria estimates. All odds ratios are per 1-SD genetically lower protein; CI, 98.3% confidence interval unless stated.")
# S1
H("Table S1. STROBE-MR checklist")
rows=[("1","Title and abstract","Indicate MR as the study design","Title; Abstract"),
("2","Background","Explain scientific background and rationale","Introduction ¶1–3"),
("3","Objectives","State specific objectives, including prespecified causal hypotheses","Introduction ¶4; Methods, Statistical analysis"),
("4a","Study design","Present key elements of study design","Methods, Study design and reporting; Figure 1"),
("4b","Data sources","Describe data sources, settings, participants, exposure and outcome definitions","Methods, Data sources; Table 1"),
("4c","Data sources","Describe exposure and outcome measurement, units, harmonization","Methods, Data sources; Harmonization"),
("4d","Data sources","Describe genetic variants and their selection","Methods, Instrument selection; Table 2; Table S2"),
("4e","Data sources","Describe sample overlap","Methods, Data sources; Table 1 footnote"),
("5","Assumptions","Explicitly state assumptions for the main analysis (relevance, independence, exclusion restriction)","Methods, Statistical analysis; Bias analyses"),
("6a","Statistical methods","Describe how genetic variants were combined and the main analysis","Methods, Statistical analysis"),
("6b","Statistical methods","Describe methods for missing data and harmonization","Methods, Harmonization; OSF registration"),
("6c","Statistical methods","Describe any sensitivity analyses","Methods, Statistical analysis; Colocalization; Bias analyses"),
("6d","Statistical methods","Describe multiple testing correction","Methods, Statistical analysis (Bonferroni α = 0.017)"),
("6e","Statistical methods","Describe power or minimal detectable effect","Methods, Other analyses; Results; Table S6"),
("7","Assessment of assumptions","Describe methods to assess assumptions (strength, pleiotropy, colocalization)","Methods, Instrument selection; Colocalization; Bias analyses"),
("8","Sensitivity analyses","Describe additional analyses","Methods; Figure 4"),
("9","Software and pre-registration","Name software; state registration","Methods, Software and data availability; OSF doi:10.17605/OSF.IO/AE2UF (retrospective)"),
("10","Descriptive data","Report instrument strength and sample characteristics","Results ¶1; Table 2; Table S2"),
("11","Main results","Report MR estimates with precision and units","Results; Figure 2; Table S3"),
("12","Assessment of assumptions","Report assessment of assumptions","Results; Figure 3; Tables S4, S6"),
("13","Sensitivity and additional analyses","Report sensitivity analyses","Results; Figure 4; Tables S3, S5"),
("14","Key results","Summarize key results","Discussion ¶1"),
("15","Limitations","Discuss limitations including assumption violations","Discussion, limitations"),
("16","Interpretation","Interpret results in context, including clinical relevance","Discussion ¶2–5"),
("17","Generalizability","Discuss generalizability","Discussion, limitations (ancestry, sex)"),
("18","Funding","Describe funding","Declarations"),
("19","Data and data sharing","Provide data and code availability","Declarations; Table 1; OSF"),
("20","Conflicts of interest","Declare conflicts of interest","Declarations")]
T(pd.DataFrame(rows,columns=["Item","Section","Recommendation (abridged)","Where reported"]))
N("Abridged from Skrivankova et al., JAMA 2021 (STROBE-MR).")
# S2
H("Table S2. Instruments (primary set, clumping r² < 0.1)")
ins=pd.concat([pd.read_csv(f"{O}/instruments_{g}.tsv",sep="\t") for g in ["F11","F2","F10"]])
ins=ins.assign(eaf=ins.eaf.round(3),bx=ins.bx.round(4),sx=ins.sx.round(4),px=ins.px.map(lambda v:f"{v:.2e}"),F=ins.F.round(0).astype(int))
ins.columns=["Target","rsID","Position (GRCh38)","Effect allele","Other allele","EAF","Beta (SD)","SE","P","F"]
T(ins)
# S3
H("Table S3. All Mendelian randomization estimates")
r=pd.read_csv(f"{O}/mr_results.tsv",sep="\t")
r["outcome"]=r.outcome.str.replace("Haematuria","Hematuria").str.replace("GIbleed","GI hemorrhage")
r=r.assign(OR=r.OR.round(3),CI=r.lo983.round(3).astype(str)+"–"+r.hi983.round(3).astype(str),CI95=r.lo95.round(3).astype(str)+"–"+r.hi95.round(3).astype(str),P=r.p.map(lambda v:f"{v:.2g}"),Q=r.Q.round(1))
T(r[["target","outcome","method","nsnp","OR","CI","CI95","P","Q","df"]].rename(columns={"target":"Exposure","outcome":"Outcome","method":"Method","nsnp":"SNPs","CI":"98.3% CI","CI95":"95% CI","df":"Q df"}).fillna(""))
N("Combined hematuria estimates (fixed-effect, MVP + UK Biobank), primary set: FXI 0.94 (0.91–0.97), I² 74%; prothrombin 1.13 (1.00–1.28), I² 25%; factor X 0.97 (0.90–1.04), I² 0%.")
# S4
H("Table S4. Colocalization (coloc.abf)")
c=pd.read_csv(f"{O}/coloc.tsv",sep="\t"); c["outcome"]=c.outcome.str.replace("Haematuria","Hematuria").str.replace("GIbleed","GI hemorrhage")
for k in ["PP.H0","PP.H1","PP.H2","PP.H3","PP.H4"]: c[k]=c[k].round(3)
c["p12"]=c.p12.map(lambda v:f"{v:.0e}")
T(c.rename(columns={"target":"Protein","outcome":"Trait","nsnp":"SNPs"}))
N("Priors p1 = p2 = 1×10⁻⁴. H3, distinct causal variants; H4, shared causal variant. Low PP.H4 for hematuria is expected when the MR estimate is near the null.")
# S5
H("Table S5. Multivariable MR with genetic liability to VTE (outcome: MVP hematuria)")
m=json.load(open(f"{O}/mvmr.json")); rows=[]
for k,v in m.items():
    g,s_=k.split("_",1)
    rows.append([g,s_,v["n_cis"],v["n_vte"],f"{v['protein']['OR']:.3f} ({v['protein']['lo']:.3f}–{v['protein']['hi']:.3f})",f"{v['protein']['p']:.2g}",f"{v['vte_per_logOR']['OR']:.3f} ({v['vte_per_logOR']['lo']:.3f}–{v['vte_per_logOR']['hi']:.3f})",f"{v['vte_per_logOR']['p']:.2g}",round(v['condF_protein'],1),round(v['condF_vte'],1)])
T(pd.DataFrame(rows,columns=["Protein","Cis clumping","Cis SNPs","VTE SNPs","Protein OR (98.3% CI)","P","VTE OR per log-odds (98.3% CI)","P","Conditional F (protein)","Conditional F (VTE)"]))
N("VTE instruments: FinnGen R12 lead variants (P < 5×10⁻⁸, MAF > 1%, ≥1 Mb apart, excluding ±500 kb of F11, F2 and F10).")
# S6
H("Table S6. Steiger directionality and statistical power (MVP hematuria)")
stg=pd.read_csv(f"{O}/steiger.tsv",sep="\t"); pw=pd.read_csv(f"{O}/power.tsv",sep="\t")
T(stg.round(4).rename(columns={"target":"Target","R2_protein":"R² protein","R2_haematuria":"R² hematuria","correct_direction":"Expected direction"}))
d.add_paragraph()
T(pw.round(4).rename(columns={"target":"Target","instrument":"Instrument set","min_OR_increase":"Minimal detectable OR (increase)","min_OR_decrease":"Minimal detectable OR (decrease)"}))
N("Power: 80%, two-sided \u03b1 = 0.017, 39,920 cases and 385,155 controls. The two R\u00b2 columns are not computed in the same way: the Steiger R\u00b2 is the variance explained on the liability scale used by the directionality test, whereas the power calculation and Table 2 use \u03a32\u00b7EAF\u00b7(1\u2212EAF)\u00b7\u03b2\u00b2 summed across the clumped instruments. The two therefore differ in magnitude and are not interchangeable.")
# S7
H("Table S7. Fixed- versus random-effects meta-analysis of the hematuria estimates")
me=pd.read_csv(f"{O}/meta_re.tsv",sep="\t")
T(me)
N("Estimates are per 1-SD genetically lower protein level from the primary inverse-variance weighted analysis (clumping r\u00b2 < 0.1). Random-effects weighting uses the DerSimonian\u2013Laird estimator of \u03c4\u00b2. The fixed-effect estimate is the one reported in the main text.")
d.save(os.path.join(OUT, "Supplementary_Tables.docx")); print("ok")
