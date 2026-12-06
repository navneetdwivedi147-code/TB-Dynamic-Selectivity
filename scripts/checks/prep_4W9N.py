# Own-receptor control for triclosan (TCL), human FASN enoyl reductase, PDB 4W9N.
# The TCL on chain B sits at the A/B chain interface, so the receptor uses chains A and B.
# Run from the repository root:  python scripts/checks/prep_4W9N.py AB B
#   argv[1] = receptor chains, argv[2] = chain of the TCL to dock
# No cofactor is present in this entry: this is an apo-pocket control.
import sys
import numpy as np

PDB = '4W9N.pdb'
RCH = sys.argv[1] if len(sys.argv) > 1 else 'AB'
LCH = sys.argv[2] if len(sys.argv) > 2 else 'B'
LIG = 'TCL'
PAD = 8.0   # box = ligand extent + PAD per axis (same rule as the InhA own-receptor controls)
CUT = 6.0   # residues with a heavy atom within CUT of the ligand are listed

# standard heavy-atom counts per amino acid, without terminal OXT
STD = {'GLY': 4, 'ALA': 5, 'SER': 6, 'CYS': 6, 'VAL': 7, 'THR': 7, 'PRO': 7,
       'ILE': 8, 'LEU': 8, 'MET': 8, 'ASP': 8, 'ASN': 8, 'GLU': 9, 'GLN': 9,
       'LYS': 9, 'HIS': 10, 'PHE': 11, 'ARG': 11, 'TYR': 12, 'TRP': 14}

def xyz(l):
    return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])

prot, lig = [], []
for l in open(PDB):
    if l.startswith('ATOM') and l[21] in RCH and l[16] in (' ', 'A'):
        prot.append(l)
    elif l.startswith('HETATM') and l[17:20] == LIG and l[21] == LCH:
        lig.append(l)

if not lig:
    sys.exit('no %s on chain %s' % (LIG, LCH))

L = np.array([xyz(l) for l in lig])
c = L.mean(0)
ext = L.max(0) - L.min(0)
size = np.round(ext + PAD, 1)
print('ligand %s chain %s: %d atoms, altLoc %s' % (LIG, LCH, len(lig), sorted(set(l[16] for l in lig))))
print('receptor chains %s: %d ATOM lines' % (RCH, len(prot)))
print('centroid %.2f %.2f %.2f | extent %.1f %.1f %.1f | box size %.1f %.1f %.1f' % (*c, *ext, *size))
print('vina box: --center_x %.2f --center_y %.2f --center_z %.2f --size_x %.1f --size_y %.1f --size_z %.1f' % (*c, *size))

open('rec_4W9N_%s.pdb' % RCH, 'w').writelines(prot + ['END\n'])
open('lig_4W9N_%s.pdb' % LCH, 'w').writelines(lig + ['END\n'])

# heavy-atom contacts, per receptor chain (altLoc A or blank only)
res = {}
for l in prot:
    if l[12:16].strip().startswith('H'):
        continue
    key = (l[21], l[17:20], l[22:27].strip())
    res.setdefault(key, []).append(xyz(l))
near = []
for (ch, name, num), pts in res.items():
    d = np.linalg.norm(np.array(pts)[:, None, :] - L[None, :, :], axis=2).min()
    if d <= CUT:
        near.append((ch, name, num, len(pts), d))
near.sort(key=lambda e: (e[0], e[4]))
for ch in sorted(set(e[0] for e in near)):
    print('chain %s: %d residues within %.0f A of %s' % (ch, sum(1 for e in near if e[0] == ch), CUT, LIG))
for ch, name, num, n, d in near:
    print('  %s %s%s  heavy %d  closest %.2f A' % (ch, name, num, n, d))
flag = [e for e in near if e[1] in STD and e[3] < STD[e[1]]]
print('residues with fewer heavy atoms than standard: %d' % len(flag))
for ch, name, num, n, d in flag:
    print('  FLAG chain %s %s%s heavy %d expected %d closest %.2f A' % (ch, name, num, n, STD[name], d))
