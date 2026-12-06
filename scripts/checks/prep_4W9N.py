# Own-receptor control for triclosan (TCL) in human FASN enoyl reductase, PDB 4W9N.
# Run from the repository root:  python scripts/checks/prep_4W9N.py B
# No cofactor is present in this entry, so this is an apo-pocket control.
import sys
import numpy as np

PDB = '4W9N.pdb'
CH = sys.argv[1] if len(sys.argv) > 1 else 'B'
LIG = 'TCL'
PAD = 8.0   # box = ligand extent + PAD per axis (same rule as the InhA own-receptor controls)
CUT = 6.0   # residues with any heavy atom within CUT of the ligand are listed

# standard heavy-atom counts per amino acid, without terminal OXT
STD = {'GLY': 4, 'ALA': 5, 'SER': 6, 'CYS': 6, 'VAL': 7, 'THR': 7, 'PRO': 7,
       'ILE': 8, 'LEU': 8, 'MET': 8, 'ASP': 8, 'ASN': 8, 'GLU': 9, 'GLN': 9,
       'LYS': 9, 'HIS': 10, 'PHE': 11, 'ARG': 11, 'TYR': 12, 'TRP': 14}

def xyz(l):
    return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])

prot, lig = [], []
for l in open(PDB):
    if l.startswith('ATOM') and l[21] == CH and l[16] in (' ', 'A'):
        prot.append(l)
    elif l.startswith('HETATM') and l[17:20] == LIG and l[21] == CH:
        lig.append(l)

if not lig:
    sys.exit('no %s on chain %s' % (LIG, CH))

L = np.array([xyz(l) for l in lig])
c = L.mean(0)
ext = L.max(0) - L.min(0)
size = np.round(ext + PAD, 1)
print('chain %s %s: %d atoms, altLoc %s' % (CH, LIG, len(lig), sorted(set(l[16] for l in lig))))
print('centroid %.2f %.2f %.2f | extent %.1f %.1f %.1f | box size %.1f %.1f %.1f' % (*c, *ext, *size))
print('vina box: --center_x %.2f --center_y %.2f --center_z %.2f --size_x %.1f --size_y %.1f --size_z %.1f' % (*c, *size))

open('rec_4W9N_%s.pdb' % CH, 'w').writelines(prot + ['END\n'])
open('lig_4W9N_%s.pdb' % CH, 'w').writelines(lig + ['END\n'])

# residues near the ligand, with heavy-atom counts (altLoc A or blank only)
res = {}
for l in prot:
    if l[12:16].strip().startswith('H'):
        continue
    key = (l[17:20], l[22:27].strip())
    res.setdefault(key, []).append(xyz(l))
near = []
for (name, num), pts in res.items():
    d = np.linalg.norm(np.array(pts)[:, None, :] - L[None, :, :], axis=2).min()
    if d <= CUT:
        near.append((d, name, num, len(pts)))
near.sort()
flag = [e for e in near if e[1] in STD and e[3] < STD[e[1]]]
print('residues within %.0f A of %s: %d | fewer heavy atoms than standard: %d' % (CUT, LIG, len(near), len(flag)))
for d, name, num, n in flag:
    print('  FLAG %s %s heavy %d expected %d closest %.2f A' % (name, num, n, STD[name], d))
