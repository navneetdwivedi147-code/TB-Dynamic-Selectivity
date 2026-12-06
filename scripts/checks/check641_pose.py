import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdCIPLabeler, rdDetermineBonds
from rdkit.Geometry import Point3D

# 641 heavy-atom template (23 atoms). Indices of the C3 stereocentre and its neighbours:
#   11 = C3 (stereocentre), 9 = exocyclic amide C, 12 = ring CH2 next to lactam C=O, 16 = ring CH2 next to N
TMPL = 'c1c(cc(cc1Cl)Cl)NC(=O)C2CC(=O)N(C2)C3CCCCC3'
TIDX = (11, 9, 12, 16)

def graph_only(m):
    g = Chem.RWMol(m)
    for b in g.GetBonds():
        b.SetBondType(Chem.BondType.SINGLE); b.SetIsAromatic(False)
    for a in g.GetAtoms():
        a.SetIsAromatic(False); a.SetNoImplicit(True)
    return g.GetMol()

TREF = graph_only(Chem.MolFromSmiles(TMPL))

def chirality_value(m):
    """m: 23 heavy atoms with one 3D conformer. Returns the signed triple product at C3."""
    mt = TREF.GetSubstructMatch(graph_only(m))
    if len(mt) != m.GetNumAtoms():
        raise RuntimeError('graph mapping to 641 template failed: %d of %d atoms' % (len(mt), m.GetNumAtoms()))
    pos = m.GetConformer().GetPositions()
    P = {mt[i]: pos[i] for i in range(len(mt))}
    c, a, b, d = (P[k] for k in TIDX)
    return float(np.dot(a - c, np.cross(b - c, d - c)))

def mol_from_xyz(el, xyz):
    m = Chem.RWMol()
    for e in el:
        m.AddAtom(Chem.Atom(e))
    conf = Chem.Conformer(len(el))
    for i, p in enumerate(xyz):
        conf.SetAtomPosition(i, Point3D(*p))
    m.AddConformer(conf, assignId=True)
    mm = m.GetMol()
    rdDetermineBonds.DetermineConnectivity(mm)
    return mm

def crystal_xyz():
    el, xyz = [], []
    for l in open('4TZK.pdb'):
        if not l.startswith('HETATM') or l[17:20] != '641': continue
        if l[16:17].strip() not in ('', 'A'): continue
        if l[12:16].strip() == 'O' and int(l[6:11]) == 4184: continue
        e = l[76:78].strip() or l[12:14].strip()
        if e == 'H': continue
        el.append(e.capitalize() if e.upper() == 'CL' else e[0].upper())
        xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return el, xyz

def docked_xyz():
    el, xyz, mdl = [], [], None
    for l in open('lig_641_docked.pdbqt'):
        if l.startswith('MODEL'): mdl = int(l.split()[1])
        if mdl != 1 or not l.startswith(('ATOM', 'HETATM')): continue
        t = l[77:79].strip()
        if t == 'HD': continue
        el.append({'A': 'C', 'OA': 'O', 'NA': 'N', 'Cl': 'Cl'}.get(t, t[0]))
        xyz.append([float(l[30:38]), float(l[38:46]), float(l[46:54])])
    return el, xyz

def reference(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    AllChem.EmbedMolecule(m, randomSeed=7)
    AllChem.MMFFOptimizeMolecule(m)
    h = Chem.RemoveHs(m)
    rdCIPLabeler.AssignCIPLabels(h)
    labs = [a.GetProp('_CIPCode') for a in h.GetAtoms() if a.HasProp('_CIPCode')]
    return h, labs

S_mol, S_lab = reference('O=C1C[C@@H](CN1C2CCCCC2)C(=O)Nc3cc(Cl)cc(Cl)c3')
R_mol, R_lab = reference('O=C1C[C@H](CN1C2CCCCC2)C(=O)Nc3cc(Cl)cc(Cl)c3')
vS = chirality_value(S_mol)
vR = chirality_value(R_mol)
vC = chirality_value(mol_from_xyz(*crystal_xyz()))
vD = chirality_value(mol_from_xyz(*docked_xyz()))
print('reference (3S) CIP', S_lab, '| value %+.2f' % vS)
print('reference (3R) CIP', R_lab, '| value %+.2f' % vR)
print('crystal 4TZK 641   | value %+.2f' % vC)
print('docked MODEL 1     | value %+.2f' % vD)
print('crystal is (3S):', np.sign(vC) == np.sign(vS))
print('docked has crystal configuration:', np.sign(vD) == np.sign(vC))
