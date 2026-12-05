import numpy as np
R_PROBE = 1.4
VDW = {'C':1.70,'N':1.55,'O':1.52,'S':1.80,'F':1.47,'CL':1.75,'H':1.10}
PTS = None
def sphere_points(n=200):
    i = np.arange(n) + 0.5
    phi = np.arccos(1 - 2*i/n); th = np.pi*(1+5**0.5)*i
    return np.c_[np.cos(th)*np.sin(phi), np.sin(th)*np.sin(phi), np.cos(phi)]
PTS = sphere_points(200)
def atom_sasa(coords, radii, idx):
    # SASA of atom idx, occluded by all other atoms in coords
    c, r = coords[idx], radii[idx]
    R = r + R_PROBE
    pts = c + R*PTS
    mask = np.ones(len(pts), bool)
    for j in range(len(coords)):
        if j == idx: continue
        d = np.linalg.norm(pts - coords[j], axis=1)
        mask &= d > (radii[j] + R_PROBE)
    return 4*np.pi*R*R * mask.mean()
def total_sasa(coords, radii, subset):
    return sum(atom_sasa(coords, radii, i) for i in subset)
def read_models(fn):
    models, cur, m = {}, [], None
    for l in open(fn):
        if l.startswith("MODEL"): m=int(l.split()[1]); cur=[]
        elif l.startswith("ENDMDL"): models[m]=cur
        elif l.startswith(("ATOM","HETATM")) and m is not None and l[77:79].strip()!="H":
            el = l[77:79].strip() or l[12:14].strip()[0]
            cur.append(([float(l[30:38]),float(l[38:46]),float(l[46:54])], VDW.get(el,1.7)))
    return models
rec = []
for l in open("inha_receptor.pdbqt"):
    if l.startswith(("ATOM","HETATM")) and l[77:79].strip()!="H":
        el = l[77:79].strip() or l[12:14].strip()[0]
        rec.append(([float(l[30:38]),float(l[38:46]),float(l[46:54])], VDW.get(el,1.7)))
poses = read_models("mtb_nl4_out.pdbqt")
for m in sorted(poses):
    lig = poses[m]
    nl = len(lig)
    lc = np.array([a[0] for a in lig]); lr = np.array([a[1] for a in lig])
    # only receptor atoms within 10 A of ligand
    near = [a for a in rec if np.min(np.linalg.norm(lc - a[0], axis=1)) < 10.0]
    rc = np.array([a[0] for a in near]); rr = np.array([a[1] for a in near])
    allc = np.vstack([lc, rc]); allr = np.concatenate([lr, rr])
    free = total_sasa(lc, lr, range(nl))
    bound = total_sasa(allc, allr, range(nl))
    buried = free - bound
    print("mode %d: free=%.1f bound=%.1f buried=%.1f A^2" % (m, free, bound, buried))
