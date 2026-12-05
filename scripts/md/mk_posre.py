import sys, parmed as pmd
tag = sys.argv[1]
p = pmd.load_file(tag + ".prmtop", tag + ".inpcrd")
SOLV = ("WAT", "HOH", "Na+", "Cl-")
groups = {"prot": [], "NAD": [], "LIG": []}
first = {}
for r in p.residues:
    if r.name in SOLV: continue
    g = r.name if r.name in ("NAD", "LIG") else "prot"
    first.setdefault(g, r.atoms[0].idx)
    groups[g] += [a.idx for a in r.atoms if a.atomic_number > 1]
names = []
for g in ("prot", "NAD", "LIG"):
    fn = f"posre_{g}_{tag}.itp"; names.append(fn)
    with open(fn, "w") as f:
        f.write("[ position_restraints ]\n")
        for i in groups[g]:
            f.write(f"{i - first[g] + 1:6d} 1 1000 1000 1000\n")
    print(g, len(groups[g]), "heavy atoms restrained")
lines = open(tag + ".top").read().split("\n")
out, k = [], 0
for ln in lines:
    if ln.strip() == "[ moleculetype ]":
        if 1 <= k <= 3:
            out += ["#ifdef POSRES", f'#include "{names[k-1]}"', "#endif", ""]
        k += 1
    out.append(ln)
open(tag + "_pr.top", "w").write("\n".join(out))
