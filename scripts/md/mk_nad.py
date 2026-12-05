from rdkit import Chem
from rdkit.Chem import AllChem, rdMolDescriptors
smi = "NC(=O)c1ccc[n+](c1)C2OC(COP([O-])(=O)OP([O-])(=O)OCC3OC(C(O)C3O)n4cnc5c(N)ncnc45)C(O)C2O"
pb = Chem.MolFromPDBFile("nad_crystal.pdb", removeHs=True)
m = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(smi), pb)
m = Chem.AddHs(m, addCoords=True)
Chem.MolToMolFile(m, "nad.sdf")
print(rdMolDescriptors.CalcMolFormula(m), m.GetNumAtoms(), "charge", Chem.GetFormalCharge(m))
