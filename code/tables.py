import os, sys
OUT = os.path.abspath(sys.argv[1]) if len(sys.argv) > 1 else "out"
os.makedirs(OUT, exist_ok=True)
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.enum.section import WD_ORIENT
from docx.oxml.ns import qn
d = Document()
st = d.styles["Normal"]; st.font.name = "Times New Roman"; st.font.size = Pt(11)
st.element.rPr.rFonts.set(qn("w:eastAsia"), "Times New Roman")
sec = d.sections[0]; sec.orientation = WD_ORIENT.LANDSCAPE; sec.page_width, sec.page_height = sec.page_height, sec.page_width
for m in ("left_margin", "right_margin", "top_margin", "bottom_margin"): setattr(sec, m, Cm(2))
def title(t):
    p = d.add_paragraph(); r = p.add_run(t); r.bold = True; r.font.size = Pt(12)
def table(hdr, rows, widths=None):
    t = d.add_table(rows=1, cols=len(hdr)); t.style = "Table Grid"
    for i, h in enumerate(hdr):
        c = t.rows[0].cells[i]; c.text = ""; r = c.paragraphs[0].add_run(h); r.bold = True; r.font.size = Pt(9)
    for row in rows:
        cells = t.add_row().cells
        for i, v in enumerate(row):
            cells[i].text = ""; r = cells[i].paragraphs[0].add_run(str(v)); r.font.size = Pt(9)
    if widths:
        for row in t.rows:
            for i, w in enumerate(widths): row.cells[i].width = Cm(w)
def note(t):
    p = d.add_paragraph(); r = p.add_run(t); r.font.size = Pt(9)

title("Table 1. Data sources")
table(["Role", "Trait / definition", "Study (PMID)", "Ancestry", "Cases / controls (or N)", "Build", "Accession"],
 [["Exposure", "Plasma FXI, prothrombin, FX (Olink Explore; NPX)", "Loya et al., Nat Genet 2025 (39789286); UK Biobank Pharma Proteomics Project", "European", "N = 47,745", "GRCh38", "GCST90469165 (F11), GCST90469169 (F2), GCST90469163 (F10)"],
  ["Exposure (sensitivity)", "Plasma prekallikrein (KLKB1)", "Loya et al. 2025 (39789286)", "European", "N = 47,745", "GRCh38", "GCST90469708"],
  ["Primary outcome", "Haematuria, PheCode 593", "Million Veteran Program; Verma et al., Science 2024 (39024449)", "European", "39,920 / 385,155", "GRCh38", "GCST90476140"],
  ["Replication", "Haematuria, PheCode 593", "UK Biobank; Zhou et al., Nat Genet 2018 (30104761)", "British", "16,409 / 379,936", "GRCh37*", "GCST90436436"],
  ["Ancestry replication", "Haematuria, PheCode 593", "Million Veteran Program (39024449)", "African", "12,245 / 101,311", "GRCh38", "GCST90478559"],
  ["Positive control", "Venous thromboembolism (I9_VTE)", "FinnGen release 12", "Finnish", "26,333 / 474,015", "GRCh38", "finngen_R12_I9_VTE"],
  ["Positive control (secondary)", "Other venous embolism and thrombosis, PheCode 452", "Million Veteran Program (39024449)", "European", "26,284 / 412,348", "GRCh38", "GCST90476007"],
  ["Bleeding benchmark", "Gastrointestinal haemorrhage, PheCode 578", "Million Veteran Program (39024449)", "European", "47,936 / 366,187", "GRCh38", "GCST90476109"],
  ["Negative control", "Senile cataract, PheCode 366.2", "Million Veteran Program (39024449)", "European", "197,600 / 206,486", "GRCh38", "GCST90477674"],
  ["LD reference", "Phased genotypes", "1000 Genomes high-coverage (30x)", "European, unrelated", "N = 525", "GRCh38", "—"]],
 [3.2, 4.6, 5.6, 2.2, 3.2, 1.6, 4.4])
note("*Matched to GRCh38 instruments by rsID and alleles. Accession numbers refer to the NHGRI-EBI GWAS Catalog unless stated otherwise. Sample overlap: exposure (UK Biobank) and the UK Biobank haematuria outcome partially overlap (~12% of the outcome sample); all other exposure–outcome pairs are non-overlapping.")
d.add_page_break()
title("Table 2. Cis-pQTL instruments (UK Biobank Olink; ±200 kb of the encoding gene; P < 5×10⁻⁸; MAF > 1%)")
table(["Target (gene)", "Drug class mimicked", "Cis variants P < 5×10⁻⁸", "Instruments after clumping (r² < 0.1)", "Mean F (range)", "Variance explained (R²)", "Lead variant (effect allele; β per allele, SD)", "Colocalization with VTE, PP.H4"],
 [["Factor XI (F11)", "Abelacimab, asundexian, milvexian", "902", "58", "164 (25–2099)", "0.140", "rs4444878 (A; +0.30)", "0.997"],
  ["Prothrombin (F2)", "Warfarin (vitamin K antagonists), dabigatran", "190", "7", "131 (29–501)", "0.019", "rs1799963 (A; +0.68)", "1.000"],
  ["Factor X (F10)", "Apixaban, rivaroxaban, edoxaban", "284", "21", "109 (27–605)", "0.042", "rs547138 (A; +0.15)", "0.242"]],
 [3.0, 4.2, 2.6, 3.0, 2.6, 2.4, 4.2, 2.8])
note("Clumping used 1000 Genomes European LD; R² is approximated as Σ2·EAF·(1−EAF)·β² across clumped instruments. Colocalization: coloc.abf, priors p1 = p2 = 1×10⁻⁴, p12 = 1×10⁻⁵, FinnGen VTE. Full instrument lists are given in Supplementary Table S2.")
d.save(os.path.join(OUT, "Tables_1-2.docx"))
