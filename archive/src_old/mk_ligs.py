from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
T = {"nl4": "O=C(Nc1ccc(cc1)C(F)(F)F)c1cc(O)ccc1-c1ccccn1",
     "x641": "O=C1CC(CN1C2CCCCC2)C(=O)Nc3cc(Cl)cc(Cl)c3"}
def block(path, model):
    out, g = [], model is None
    for l in open(path):
        if model is not None:
            if l.startswith(f"MODEL {model}"): g = True; continue
            if l.startswith("ENDMDL") and g: break
        if g and l.startswith(("ATOM", "HETATM")): out.append((l[:66] if path.endswith(".pdbqt") else l.rstrip()) + "\n")
    return "".join(out)
def build(tag, path, model, name):
    pb = Chem.MolFromPDBBlock(block(path, model), removeHs=True)
    m = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(T[tag]), pb)
    m = Chem.AddHs(m, addCoords=True)
    Chem.MolToMolFile(m, name + ".sdf")
    print(name, rdMolDescriptors.CalcMolFormula(m), m.GetNumAtoms())
for i in (1, 2, 3):
    build("nl4", "mtb_nl4_many.pdbqt", i, f"nl4_m{i}")
build("x641", "lig_641_crystal.pdb", None, "x641")
