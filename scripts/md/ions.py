import sys, parmed as pmd
p = pmd.load_file(sys.argv[1])
nw = sum(1 for r in p.residues if r.name in ("WAT", "HOH"))
q = round(sum(a.charge for a in p.atoms))
s = round(0.15 * nw / 55.5)
print(s + max(0, -q), s + max(0, q))
