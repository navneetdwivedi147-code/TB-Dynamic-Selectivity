from reportlab.platypus import Paragraph, Spacer, Table, TableStyle
from reportlab.lib import colors

def build_table2(styles):
    cell = styles["Normal"]
    hdr = ["Compound", "PDB / HetID", "Structure check (RCSB / RDKit)",
           "Reported potency and citation", "Audit status"]
    rows = [
        ["PT70", "2X23 / TCU", "Verified (SMILES, formula, InChIKey)",
         "K<sub>1</sub> = 22 pM; t<sub>R</sub> = 24 min; IC<sub>50</sub> = 5.3 nM (10 nM InhA) and 50.3 nM (100 nM InhA); K<sub>i</sub><sup>app</sup> = 7.8 nM [1]",
         "K<sub>1</sub>, t<sub>R</sub> and K<sub>i</sub><sup>app</sup> verified from Table 1 and abstract [1]; IC<sub>50</sub> values verified from Results text [1]"],
        ["NITD-916", "4R9S / 3KY", "Verified (SMILES, formula, InChIKey)",
         "Whole-cell MIC<sub>50</sub> = 50 nM; enzyme IC<sub>50</sub> = 570 &#177; 40 nM (0.57 &#177; 0.04 &#181;M; 100 nM His<sub>6</sub>-InhA, 25 &#181;M DD-CoA) [2]",
         "IC<sub>50</sub> verified from Table 3 of [2]; K<sub>i</sub> and t<sub>R</sub> are not in that table; &#177; as reported (footnote does not define SE or SD)"],
        ["GSK625 (hit; 5JFO ligand 6KA)", "5JFO / 6KA", "Verified (6KA SMILES, formula, InChIKey)",
         "InhA IC<sub>50</sub> = 2 nM (Table 1 of [3]; LO assay of Section 2.5, 5 nM InhA)",
         "Structure verified from RCSB; potency from Table 1 of [3]; no error reported"],
        ["GSK693", "none (5JFO contains GSK625, not GSK693)", "Not verified (no SMILES or InChIKey in this work)",
         "InhA IC<sub>50</sub> = 7 nM (Table 3 of [3]; LO assay, 5 nM InhA); Mtb MIC 0.2 &#181;M is whole-cell, not InhA potency",
         "Potency from Table 3 of [3]; no error reported; ClogP 0.71 and solubility 413 &#181;M (method not stated)"],
        ["GEQ (Genz-10850)", "1P44 / GEQ", "Verified (SMILES, formula, InChIKey)",
         "Nominal IC<sub>50</sub> proxy = 160 nM* [4]",
         "Structure verified; IC<sub>50</sub> pending Table 1 check in [4]"],
        ["Pyrrolidine-1", "4TZK / 641", "Verified (SMILES, formula, InChIKey)",
         "Nominal IC<sub>50</sub> proxy = 390 nM* [5]",
         "Structure verified; IC<sub>50</sub> pending Table 1 check in [5]"],
        ["Triclosan", "1P45 / TCL", "Verified (SMILES, formula, InChIKey)",
         "Uncompetitive K<sub>i</sub>' = 0.22 ± 0.02 µM (vs NADH) and 0.21 ± 0.01 µM (vs trans-2-dodecenoyl-CoA) [6]; nominal IC<sub>50</sub> proxy* (value pending Table 1 check in [4])",
         "K<sub>i</sub>' reported in abstract [6]; IC<sub>50</sub> pending Table 1 check in [4]"],
    ]
    data = [[Paragraph(h, cell) for h in hdr]] + [[Paragraph(c, cell) for c in r] for r in rows]
    t = Table(data, colWidths=[72, 66, 110, 150, 120], repeatRows=1)
    t.setStyle(TableStyle([
        ("GRID", (0,0), (-1,-1), 0.5, colors.HexColor("#94A3B8")),
        ("BACKGROUND", (0,0), (-1,0), colors.HexColor("#E2E8F0")),
        ("VALIGN", (0,0), (-1,-1), "TOP"),
        ("PADDING", (0,0), (-1,-1), 4),
    ]))
    note = Paragraph("Nominal IC<sub>50</sub> proxy values for GEQ, Pyrrolidine-1 and Triclosan were used solely as ordering proxies in the benchmark and have not been verified against full-text assay tables in [4&#8211;6]. PT70 values are taken from Table 1 and Results text of [1]. NITD-916 from Table 3 of [2]. GSK693 and GSK625 from Table 3 and Table 1 of [3]. Other K<sub>i</sub>, residence time and K<sub>i</sub>&#8242; values are taken from abstracts as cited.", cell)
    return [Paragraph("<b>Table 2. Reference M. tuberculosis InhA inhibitors: structure check and literature potency provenance</b>", styles["Heading3"]),
            t, Spacer(1, 4), note, Spacer(1, 8)]

def build_refs(styles):
    import os
    out = [Paragraph("<b>References</b>", styles["Heading3"])]
    if os.path.exists("references_final.txt"):
        for line in open("references_final.txt", encoding="utf-8"):
            line = line.strip()
            if line:
                out.append(Paragraph(line, styles["Normal"]))
                out.append(Spacer(1, 3))
    return out
