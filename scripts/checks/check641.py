from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
RCSB_KEY = 'YUFADRZDHJKVOT-NSHDSACASA-N'
for s in ['O=C1C[C@H](CN1C2CCCCC2)C(=O)Nc3cc(Cl)cc(Cl)c3',
          'O=C1C[C@@H](CN1C2CCCCC2)C(=O)Nc3cc(Cl)cc(Cl)c3']:
    m = Chem.MolFromSmiles(s)
    rdCIPLabeler.AssignCIPLabels(m)
    labs = [a.GetProp('_CIPCode') for a in m.GetAtoms() if a.HasProp('_CIPCode')]
    print(s[:24], 'CIP', labs, 'matches RCSB 641 key:', Chem.MolToInchiKey(m) == RCSB_KEY)
