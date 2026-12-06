# Holo-receptor test for triclosan in InhA (PDB 1P45).
# Same ligand (TCL, chain A, residue 400), same box and settings as the NAD-free control (5.13 A).
# Only change: the NAD closest to that triclosan is kept in the receptor.
# Run from the repository root with: ~/miniforge3/envs/tb-core/bin/python scripts/checks/holo_1P45.py
import subprocess, sys
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign, rdDetermineBonds
from rdkit.Geometry import Point3D

PDB = '1P45.pdb'
LIG = 'lig_1P45_A.pdb'          # TCL residue 400, chain A (control ligand, HETATM lines)
LIGQ = 'lig_1P45_A.pdbqt'
REC = 'rec_1P45_A_NAD.pdb'
RECQ = 'rec_1P45_A_NAD.pdbqt'
LOG = 'redock_1P45_holo.log'
OUT = 'redock_1P45_holo.pdbqt'
CENTER = (7.18, 8.21, 36.02)    # identical to the NAD-free control
SIZE = (16.4, 15.1, 12.0)
CUT = 8.0                       # if the nearest NAD is farther than this, the test does not apply
TMPL = Chem.MolFromSmiles('Oc1cc(Cl)ccc1Oc1ccc(Cl)cc1Cl')

def xyz(l):
    return np.array([float(l[30:38]), float(l[38:46]), float(l[46:54])])

T = np.array([xyz(l) for l in open(LIG) if l.startswith('HETATM')])
prot, nad = [], {}
for l in open(PDB):
    if l.startswith('ATOM') and l[21] == 'A' and l[16] in (' ', 'A'):
        prot.append(l)
    elif l.startswith('HETATM') and l[17:20] == 'NAD' and l[16] in (' ', 'A'):
        nad.setdefault((l[21], l[22:26].strip()), []).append(l)

best = None
for key, lines in nad.items():
    P = np.array([xyz(l) for l in lines])
    d = np.linalg.norm(T[:, None] - P[None], axis=2).min()
    print('NAD chain %s residue %s: %d atoms, closest to triclosan 400 = %.2f A' % (key[0], key[1], len(lines), d))
    if best is None or d < best[0]:
        best = (d, key, lines)
d, key, nlines = best
if d > CUT:
    sys.exit('nearest NAD is %.2f A from triclosan 400 (> %.1f A): not in the site, test stopped' % (d, CUT))
print('keeping NAD chain %s residue %s (%.2f A)' % (key[0], key[1], d))

open(REC, 'w').writelines(prot + nlines + ['END\n'])
subprocess.run(['obabel', REC, '-h', '-xr', '-O', RECQ], capture_output=True)

with open(LOG, 'w') as f:
    r = subprocess.run(['vina', '--receptor', RECQ, '--ligand', LIGQ,
                        '--center_x', str(CENTER[0]), '--center_y', str(CENTER[1]), '--center_z', str(CENTER[2]),
                        '--size_x', str(SIZE[0]), '--size_y', str(SIZE[1]), '--size_z', str(SIZE[2]),
                        '--exhaustiveness', '32', '--num_modes', '9', '--out', OUT],
                       stdout=f, stderr=subprocess.STDOUT)
print('vina exit', r.returncode)

scores = {}
for l in open(LOG, errors='ignore'):
    p = l.split()
    if l.startswith('   ') and len(p) >= 2 and p[0].isdigit():
        scores.setdefault(int(p[0]), float(p[1]))

def mol_from(el, pts):
    m = Chem.RWMol()
    for e in el: m.AddAtom(Chem.Atom(e))
    conf = Chem.Conformer(len(el))
    for i, p in enumerate(pts): conf.SetAtomPosition(i, Point3D(*p))
    m.AddConformer(conf, assignId=True)
    mm = m.GetMol()
    rdDetermineBonds.DetermineConnectivity(mm)
    return AllChem.AssignBondOrdersFromTemplate(TMPL, mm)

def crystal_xyz(fn):
    el, pts = [], []
    for l in open(fn):
        if not l.startswith('HETATM'): continue
        e = (l[76:78].strip() or l[12:14].strip())
        if e == 'H': continue
        el.append(e.capitalize() if e.upper() == 'CL' else e[0].upper())
        pts.append(xyz(l))
    return el, pts

def docked_xyz(fn, model):
    el, pts, mdl = [], [], None
    for l in open(fn):
        if l.startswith('MODEL'): mdl = int(l.split()[1])
        if mdl != model or not l.startswith(('ATOM', 'HETATM')): continue
        t = l[77:79].strip()
        if t == 'HD': continue
        el.append({'A': 'C', 'OA': 'O', 'NA': 'N', 'Cl': 'Cl', 'C': 'C', 'N': 'N', 'O': 'O', 'S': 'S'}.get(t, t[0]))
        pts.append(xyz(l))
    return el, pts

cm = mol_from(*crystal_xyz(LIG))
print('NAD-free control (same ligand, box, settings): mode 1 = 5.13 A')
print('mode   vina (kcal/mol)   CalcRMS (A)')
for k in range(1, 10):
    v = scores.get(k, float('nan'))
    try:
        dm = mol_from(*docked_xyz(OUT, k))
        print('%4d   %10.3f     %.2f' % (k, v, rdMolAlign.CalcRMS(dm, cm)))
    except Exception as e:
        print('%4d   %10.3f     not computed (%s)' % (k, v, str(e)[:50]))
