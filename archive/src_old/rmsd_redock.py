from rdkit import Chem
from rdkit.Chem import rdMolAlign
import re

# Crystal ligand (PDB), heavy atoms only
crystal = Chem.MolFromPDBFile("lig_641_crystal.pdb", removeHs=True)

# Docked pose: take MODEL 1 from the pdbqt
lines, grab = [], False
for l in open("lig_641_docked.pdbqt"):
    if l.startswith("MODEL 1"): grab = True; continue
    if l.startswith("ENDMDL") and grab: break
    if grab and l.startswith(("ATOM", "HETATM")):
        lines.append(l[:66] + "\n")
open("pose1.pdb", "w").writelines(lines)
pose = Chem.MolFromPDBFile("pose1.pdb", removeHs=True)

# Template bond orders from SMILES so that atom matching works
smi = "O=C1CC(CN1C2CCCCC2)C(=O)Nc3cc(Cl)cc(Cl)c3"
tmpl = Chem.MolFromSmiles(smi)
from rdkit.Chem import AllChem
crystal = AllChem.AssignBondOrdersFromTemplate(tmpl, crystal)
pose = AllChem.AssignBondOrdersFromTemplate(tmpl, pose)

rmsd = rdMolAlign.CalcRMS(pose, crystal)
print(f"Redock RMSD (best pose vs crystal): {rmsd:.2f} A")
