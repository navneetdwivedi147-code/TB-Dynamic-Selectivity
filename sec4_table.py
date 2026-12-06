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
         "InhA IC<sub>50</sub> = 0.16 &#181;M (Results text of [4]) and 0.15 &#181;M (Methods text of [4]); no &#177; reported",
         "Both values from running text of [4]; Table II (structure graphic) not checked"],
        ["Pyrrolidine-1 (641 = (3S)-enantiomer)", "4TZK / 641", "(3S) InChIKey matches RCSB 641 (RDKit check); scripts SMILES has no stereo",
         "InhA IC<sub>50</sub> = 0.20 &#181;M for the (3S)-enantiomer (Table 6 of [5]); racemate d11 = 0.39 &#177; 0.01 &#181;M (Table 1 of [5]); other enantiomer d11a = 8.16 &#181;M (Table 6 of [5])",
         "From paper text of [5]; no &#177; reported for the enantiomer values; assay: 20 nM InhA, 500 &#181;M OCoA, 250 &#181;M NADH, 30 mM PIPES pH 6.8 with 0.1% BSA, 1% DMSO, about 23 &#176;C, A340 over 10 min, 4-parameter fit; not the same assay as [2] or [3]"],
        ["Triclosan", "1P45 / TCL", "Verified (SMILES, formula, InChIKey)",
         "K<sub>i</sub> = 8.5 &#181;M (Kuo 2003, main text; Dixon plot, uncompetitive assumed) [4]; K<sub>i</sub>&#8242; = 0.22 &#177; 0.02 &#181;M vs NADH and 0.21 &#177; 0.01 &#181;M vs DD-CoA (abstract) [6]; InhA IC<sub>50</sub> not given in text of [4]",
         "The two K values differ about 40-fold for InhA. Assay or kinetic-model difference suspected, not independently verified; to be checked against Methods of [4] and [6]"],
    ]
    data = [[Paragraph(h, cell) for h in hdr]] + [[Paragraph(c, cell) for c in r] for r in rows]
    t = Table(data, colWidths=[72, 66, 110, 150, 120], repeatRows=1)
    t.setStyle(TableStyle([
        ("GRID", (0,0), (-1,-1), 0.5, colors.HexColor("#94A3B8")),
        ("BACKGROUND", (0,0), (-1,0), colors.HexColor("#E2E8F0")),
        ("VALIGN", (0,0), (-1,-1), "TOP"),
        ("PADDING", (0,0), (-1,-1), 4),
    ]))
    note = Paragraph("No nominal IC<sub>50</sub> proxy values remain in Table 2. GEQ values are from the running text of [4] (Results and Methods), not its Table II. Pyrrolidine-1 values are from Table 1 and Table 6 text of [5]; 641 is the (3S) enantiomer by RCSB name and by InChIKey (RDKit check); the (3S) IC50 of 0.20 &#181;M is from the paper text. PT70 values are from Table 1 and Results text of [1]. NITD-916 from Table 3 of [2]. GSK693 and GSK625 from Table 3 and Table 1 of [3]. Triclosan K<sub>i</sub> values are from [4] and [6] as stated in its row. IC<sub>50</sub> values from different papers use different enzyme concentrations and substrates, so they are not directly comparable, and they are not used in the co-crystal benchmark of this report.", cell)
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
