import sys
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign, rdDetermineBonds
from rdkit.Geometry import Point3D
TMPL = Chem.MolFromSmiles('Oc1cc(Cl)ccc1Oc1ccc(Cl)cc1Cl')  # triclosan (RCSB TCL)

def mol_from(el, xyz):
    m = Chem.RWMol()
    for e in el: m.AddAtom(Chem.Atom(e))
    conf = Chem.Conformer(len(el))
    for i, p in enumerate(xyz): conf.SetAtomPosition(i, Point3D(*p))
    m.AddConformer(conf, assignId=True)
    mm = m.GetMol()
    rdDetermineBonds.DetermineConnectivity(mm)
    return AllChem.AssignBondOrdersFromTemplate(TMPL, mm)

def crystal(fn):
    el, xyz = [], []
    for l in open(fn):
        if not l.startswith('HETATM'): continue
        e = l[76:78].strip() or l[12:14].strip()
        if e == 'H': continue
        el.append(e.capitalize() if e.upper() == 'CL' else e[0].upper())
        xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return el, xyz

def docked(fn, model=1):
    el, xyz, mdl = [], [], None
    for l in open(fn):
        if l.startswith('MODEL'): mdl = int(l.split()[1])
        if mdl != model or not l.startswith(('ATOM', 'HETATM')): continue
        t = l[77:79].strip()
        if t == 'HD': continue
        el.append({'A': 'C', 'OA': 'O', 'NA': 'N', 'Cl': 'Cl', 'C': 'C', 'N': 'N', 'O': 'O', 'S': 'S'}.get(t, t[0]))
        xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return el, xyz

cm = mol_from(*crystal(sys.argv[1]))
dm = mol_from(*docked(sys.argv[2]))
print('heavy crystal', cm.GetNumAtoms(), '| docked', dm.GetNumAtoms())
print('CalcRMS (bond-aware, heavy, no alignment) = %.2f A' % rdMolAlign.CalcRMS(dm, cm))
