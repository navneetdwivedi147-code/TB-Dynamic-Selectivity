import numpy as np, freesasa
VDW = {'C':1.70,'N':1.55,'O':1.52,'S':1.80,'F':1.47,'CL':1.75,'H':1.10}
def read_models(fn):
    models, cur, m = {}, [], None
    for l in open(fn):
        if l.startswith("MODEL"): m=int(l.split()[1]); cur=[]
        elif l.startswith("ENDMDL"): models[m]=cur
        elif l.startswith(("ATOM","HETATM")) and m is not None and l[77:79].strip()!="H":
            cur.append((l[30:38], l[38:46], l[46:54], (l[77:79].strip() or l[12:14].strip()[0])))
    return models
def read_rec(fn):
    out=[]
    for l in open(fn):
        if l.startswith(("ATOM","HETATM")) and l[77:79].strip()!="H":
            out.append((l[30:38], l[38:46], l[46:54], (l[77:79].strip() or l[12:14].strip()[0])))
    return out
def mk_struct(atoms):
    xs, rs = [], []
    for x,y,z,el in atoms:
        xs.append((float(x),float(y),float(z))); rs.append(VDW.get(el,1.7))
    return xs, rs
def sasa_of(atoms_xyz, radii):
    p = freesasa.Parameters({"probe-radius": 1.4})
    s = freesasa.Structure()
    for i, ((x,y,z), r) in enumerate(zip(atoms_xyz, radii)):
        s.addAtom("X", "L", str(i+1), "A", x, y, z)
    for i, r in enumerate(radii):
        s.setRadius(i, r)
    return freesasa.calc(s, p).totalArea()
rec = read_rec("inha_receptor.pdbqt")
poses = read_models("mtb_nl4_out.pdbqt")
print("receptor atoms:", len(rec))
for m in sorted(poses):
    lig = poses[m]
    lx, lr = mk_struct(lig)
    free = sasa_of(lx, lr)
    lc = np.array(lx)
    near = [a for a in rec if np.min(np.linalg.norm(lc - np.array([float(a[0]),float(a[1]),float(a[2])]), axis=1)) < 10.0]
    rx, rr = mk_struct(near)
    bound = sasa_of(lx + rx, lr + rr)
    # SASA of ligand atoms only in the complex: total complex SASA minus receptor-only SASA
    rec_only = sasa_of(rx, rr)
    bound_lig = bound - rec_only
    print("mode %d: free=%.1f bound_lig=%.1f buried=%.1f A^2" % (m, free, bound_lig, free-bound_lig))
