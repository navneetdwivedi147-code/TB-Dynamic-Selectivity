# All-mode heavy-atom CalcRMS for a Vina output against a crystal ligand.
# Bond-aware (bond orders from a SMILES template), symmetry-aware, no alignment.
# usage: python scripts/checks/allmode_rmsd.py <crystal_ligand.pdb> <vina_out.pdbqt> '<SMILES>' [-v]
#   -v prints every mode; default prints one summary line.
import sys
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign, rdDetermineBonds
from rdkit.Geometry import Point3D

VERBOSE = '-v' in sys.argv
LIG, OUT, SMI = [a for a in sys.argv[1:] if a != '-v'][:3]
TMPL = Chem.MolFromSmiles(SMI)
PDBQT_EL = {'A': 'C', 'OA': 'O', 'NA': 'N', 'SA': 'S', 'C': 'C', 'N': 'N', 'O': 'O',
            'S': 'S', 'F': 'F', 'Cl': 'Cl', 'Br': 'Br', 'I': 'I', 'P': 'P'}

def read_crystal(fn):
    el, pts = [], []
    for l in open(fn):
        if not l.startswith('HETATM'):
            continue
        e = l[76:78].strip() or l[12:14].strip()
        if e == 'H':
            continue
        el.append(e.capitalize() if e.upper() == 'CL' else e[0].upper())
        pts.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return el, pts

def read_modes(fn):
    modes, cur = {}, None
    for l in open(fn, errors='ignore'):
        if l.startswith('MODEL'):
            cur = int(l.split()[1])
            modes[cur] = {'el': [], 'pts': [], 'score': None}
        elif cur is None:
            continue
        elif l.startswith('REMARK VINA RESULT'):
            modes[cur]['score'] = float(l.split()[3])
        elif l.startswith(('ATOM', 'HETATM')):
            t = l[77:79].strip()
            if t == 'HD':
                continue
            modes[cur]['el'].append(PDBQT_EL.get(t, t[0]))
            modes[cur]['pts'].append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    if not modes:
        sys.exit('no MODEL records in ' + fn)
    return modes

def mol_from(el, pts):
    m = Chem.RWMol()
    for e in el:
        m.AddAtom(Chem.Atom(e))
    conf = Chem.Conformer(len(el))
    for i, p in enumerate(pts):
        conf.SetAtomPosition(i, Point3D(*p))
    m.AddConformer(conf, assignId=True)
    mm = m.GetMol()
    rdDetermineBonds.DetermineConnectivity(mm)
    return AllChem.AssignBondOrdersFromTemplate(TMPL, mm)

cm = mol_from(*read_crystal(LIG))
rows = []
for k, d in sorted(read_modes(OUT).items()):
    try:
        r = rdMolAlign.CalcRMS(mol_from(d['el'], d['pts']), cm)
    except Exception:
        r = None
    rows.append((k, d['score'], r))

done = [x for x in rows if x[2] is not None]
close = [k for k, s, r in done if r <= 2.0]
best = min(done, key=lambda x: x[2]) if done else None
r1 = rows[0][2]
print('%s | rank1 vina %.3f CalcRMS %s | modes <=2 A: %s | best %s' % (
    OUT, rows[0][1],
    ('%.2f A' % r1) if r1 is not None else 'not computed',
    close if close else 'none',
    ('%.2f A at mode %d' % (best[2], best[0])) if best else 'not computed'))
if VERBOSE:
    for k, s, r in rows:
        print('   mode %d  vina %.3f  CalcRMS %s' % (k, s, ('%.2f' % r) if r is not None else 'not computed'))
