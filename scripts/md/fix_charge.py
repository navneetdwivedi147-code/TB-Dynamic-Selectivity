import sys
fn, target = sys.argv[1], int(sys.argv[2])
L = open(fn).read().split("\n")
a = [i for i, l in enumerate(L) if l.startswith("@<TRIPOS>ATOM")][0] + 1
b = [i for i, l in enumerate(L) if l.startswith("@<TRIPOS>BOND")][0]
rows = [L[i].split() for i in range(a, b)]
q = [float(r[8]) for r in rows]
d = (target - sum(q)) / len(q)
q = [round(x + d, 6) for x in q]
q[0] = round(q[0] + target - sum(q), 6)
for i, r in zip(range(a, b), rows):
    r[8] = f"{q.pop(0):.6f}"
    L[i] = f"{r[0]:>7} {r[1]:<8} {r[2]:>10} {r[3]:>10} {r[4]:>10} {r[5]:<6} {r[6]:>4} {r[7]:<8} {r[8]:>10}"
open(fn, "w").write("\n".join(L))
print(fn, "total charge now", round(sum(float(l.split()[8]) for l in L[a:b]), 6))
