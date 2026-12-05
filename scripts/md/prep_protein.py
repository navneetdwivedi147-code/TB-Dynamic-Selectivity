rows = [l for l in open("holo_4TZK_NAD.pdb") if l.startswith("ATOM")]
his = {}
for l in rows:
    if l[17:20] == "HIS":
        his.setdefault(int(l[22:26]), set()).add(l[12:16].strip())
def st(n):
    a = his[n]; d = "HD1" in a; e = "HE2" in a
    return "HIP" if d and e else "HID" if d else "HIE"
out, prev, gaps, nheavy = [], None, [], 0
for l in rows:
    name = l[12:16].strip(); el = l[76:78].strip() or name.lstrip("0123456789")[:1]
    if el in ("H", "D"): continue
    n = int(l[22:26])
    if prev is not None and n - prev > 1:
        out.append("TER\n"); gaps.append((prev, n))
    prev = n
    if l[17:20] == "HIS": l = l[:17] + st(n) + l[20:]
    out.append(l); nheavy += 1
out += ["TER\n", "END\n"]
open("protein_amber.pdb", "w").writelines(out)
print("heavy atoms:", nheavy)
print("HIS states:", {n: st(n) for n in sorted(his)})
print("gaps (before,after):", gaps)
