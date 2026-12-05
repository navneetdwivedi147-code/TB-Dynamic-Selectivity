import sys, parmed as pmd
from parmed.tools import HMassRepartition
tag = sys.argv[1]
p = pmd.load_file(tag + ".prmtop", tag + ".inpcrd")
HMassRepartition(p).execute()
p.save(tag + ".top", format="gromacs", overwrite=True)
p.save(tag + ".gro", overwrite=True)
print(tag, len(p.atoms), "atoms, box", p.box)
