"""Consistency checks and tables.  python3 -I verify.py [--rebuild]   (standard library; --rebuild needs g++ with OpenMP, about a minute)"""
import csv, gzip, os, subprocess, sys, tempfile
from collections import defaultdict
from pathlib import Path
here = Path(__file__).resolve().parent
root = here.parent
def table(name):
    op = gzip.open if name.endswith(".gz") else open
    return list(csv.DictReader(op(here / "data" / name, "rt")))
S, U, mult = {}, {}, {}
for x in table("sectors.csv"):
    k = tuple(int(x[c]) for c in ("N", "n_plus", "n_minus", "Theta", "c")); mult[k] = int(x["multiplicity"])
    S.setdefault(k, {})
    if int(x["Y"]) >= 0: S[k][int(x["Y"])] = int(x["cohomology"])
for x in table("universal.csv"):
    k = tuple(int(x[c]) for c in ("N", "n_plus", "n_minus", "Theta", "c")); mult[k] = int(x["multiplicity"])
    U.setdefault(k, {})[int(x["Y"])] = (int(x["cohomology"]), int(x["monotone"]), int(x["cartan_image"]))
# 1. two programs agree
n = 0
for k in S.keys() & U.keys():
    assert S[k] == {y: v[0] for y, v in U[k].items() if v[0]}, k
    n += 1
print("sector.cpp and universal.cpp agree in", n, "sectors")
for k, v in U.items():
    S.setdefault(k, {y: a[0] for y, a in v.items() if a[0]})
    assert all(0 <= a[1] <= a[0] for a in v.values()), k
# 2. direct matrix calculation
D = defaultdict(dict)
for x in table("direct.csv"): D[tuple(int(x[c]) for c in ("n_plus", "n_minus", "Theta", "c"))][int(x["Y"])] = int(x["cohomology"])
for k, v in D.items(): assert all(S[(3,) + k].get(y, 0) == d for y, d in v.items()), (k, v, S[(3,) + k])
print("direct 3x3 matrix ranks agree in", len(D), "sectors")
# 3. exact index and undeformed tables
K = defaultdict(lambda: defaultdict(int))
for x in table("cartan_kernel.csv"): K[tuple(int(x[c]) for c in ("N", "n_plus", "n_minus", "Theta"))][int(x["Y"])] = int(x["classes"])
full = defaultdict(lambda: defaultdict(int))
for k, v in S.items():
    if k[3] % 3 == 0 and (k[:4] + (1,) not in S or k[:4] + (0,) not in S): continue
    w = mult[k] // (1 if k[1] == k[2] else 2)
    for y, d in v.items(): full[k[:4]][y] += w * d
    full[k[:4]]
W = {(3, int(x["n_plus"]), int(x["n_minus"]), int(x["Theta"])): int(x["index"]) for x in table("index-su3-72.csv.gz")}
chi = lambda d: sum((-1) ** y * v for y, v in d.items())
n = 0
for k, v in full.items():
    if k[0] == 3: assert chi(v) + chi(K[k]) == W[k], (k, v, K[k], W[k]); n += 1
print("exact index agrees in", n, "SU(3) sectors")
cl = defaultdict(int)
for x in csv.DictReader(gzip.open(root / "su4_window_20261221/level31/data/su4-31.csv.gz", "rt")):
    cl[4, int(x["n_plus"]), int(x["n_minus"]), sum(int(x["theta_%d" % i]) for i in (1, 2, 3))] += (-1) ** int(x["length"]) * int(x["classical"])
n = 0
for k, v in full.items():
    if k[0] == 4: assert chi(v) + chi(K[k]) == cl[k], (k, v, K[k], cl[k]); n += 1
print("Euler number of the undeformed table agrees in", n, "SU(4) sectors")
# 4. divide by the two translations
def sect(N, a, b, T): return full.get((N, max(a, b), min(a, b), T)) if min(a, b) >= 0 else {}
prim = {}
for (N, a, b, T) in full:
    v = [(sect(N, a, b, T), 1), (sect(N, a - 1, b, T), -1), (sect(N, a, b - 1, T), -1), (sect(N, a - 1, b - 1, T), 1)]
    if any(d is None for d, _ in v): continue
    r = defaultdict(int)
    for d, s in v:
        for y, c in d.items(): r[y] += s * c
    assert min(r.values(), default=0) >= 0, (N, a, b, T, dict(r))
    prim[N, a, b, T] = {y: c for y, c in sorted(r.items()) if c}
print("translations act freely in the numerical counts of", len(prim), "sectors")
# 5. table by (N, n, Theta)
if __name__ == "__main__":
    A = defaultdict(lambda: [defaultdict(int), defaultdict(int), set(), 0])
    for k, v in U.items():
        N, a, b, T, c = k; q = A[N, a + b, T]; q[2].add((a, b, c))
        for y, (h, m, _) in v.items(): q[0][y] += mult[k] * m; q[1][y] += mult[k] * (h - m)
    print("\nN n Theta  monotone fortuitous ratio | fortuitous by length | monotone by length")
    for (N, n, T), (m, f, s, _) in sorted(A.items()):
        want = {(n - b, b, c) for b in range(n // 2 + 1) for c in ((0,) if T % 3 else (0, 1))}
        ms, fs = sum(m.values()), sum(f.values())
        if fs and 2 * fs > .1 * ms: print(N, n, "%2d" % T, "%6d %6d  %-6s |" % (ms, fs, "%.2f" % (fs / ms) if ms else "inf"), {y: c for y, c in sorted(f.items()) if c}, "|", {y: c for y, c in sorted(m.items()) if c}, "" if s == want else "(only J_R rows %s)" % sorted({x[:2] for x in s}))
    print("\nprimaries of both translations, SU(3): (n+,n-) Theta : counts by length, share of the largest, |index|/total")
    for k, r in sorted(prim.items()):
        t = sum(r.values())
        if k[0] == 3 and k[3] >= 8 and t: print(k[1:3], "%2d" % k[3], r, "%.2f %.2f" % (max(r.values()) / t, abs(chi(r)) / t))
    if "--rebuild" in sys.argv:
        with tempfile.TemporaryDirectory() as tmp:
            subprocess.run(["g++", "-O3", "-march=native", "-fopenmp", "-o", tmp + "/s", str(here / "sector.cpp")], check=True)
            for N, f in ((3, "su3_window_20261221/level36/data/su3-36.csv.gz"), (4, "su4_window_20261221/level31/data/su4-31.csv.gz")):
                d = defaultdict(int)
                for x in csv.DictReader(gzip.open(root / f, "rt")): d[tuple(int(x[c]) for c in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3", "length"))] += int(x["stable"])
                with open(tmp + "/dims", "w") as g: g.writelines(" ".join(map(str, k + (v,))) + "\n" for k, v in d.items())
                for a, b, T in ((0, 0, 10), (1, 0, 8), (1, 1, 6)):
                    out = subprocess.run([tmp + "/s", str(a), str(b), "4", str(T), tmp + "/dims"], check=True, capture_output=True, text=True, env=dict(os.environ, SUN=str(N), OMP_NUM_THREADS="4", OMP_WAIT_POLICY="passive")).stdout
                    for l in out.splitlines():
                        if l[0] == "#" or "stuck" in l: continue
                        w = l.split(); k = (N, int(w[1]), int(w[2]), int(w[3]), int(w[4][1:])); got = {int(x[1:].split(":")[0]): int(x.split(":")[1]) for x in w if x[0] == "Y"}
                        assert got == S[k], (k, got, S[k])
                    print("rebuilt N=%d n=(%d,%d) through Theta=%d" % (N, a, b, T))
