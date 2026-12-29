"""Collect the run logs into data/*.csv.  python3 -I collect.py LOGDIR3 LOGDIR4 INDEXCSV   (only needed to regenerate the data)"""
import csv, glob, gzip, re, sys
from collections import defaultdict
from itertools import permutations
from pathlib import Path
here = Path(__file__).resolve().parent
root = here.parent
d3, d4, idx = sys.argv[1:4]
sector, universal, direct = {}, {}, {}
stuck = {3: {}, 4: {}}
def rows(N, files):
    for f in files:
        for l in open(f):
            m = re.match(r"(\d+) (\d+) (\d+) (\d+) c(\d) mult(\d+) chi=(-?\d+) H:(.*?)  t=", l)
            if m:
                j, n, k, T, c, mu, chi = map(int, m.groups()[:7])
                for y, v in re.findall(r"Y(\d+):(-?\d+)", m[8]):
                    old = sector.setdefault((N, n, k, T, c, int(y)), (mu, int(v)))
                    assert old == (mu, int(v)), (f, l)
                sector.setdefault((N, n, k, T, c, -1), (mu, 0))
            m = re.match(r"rank stuck (\d+)/(\d+) at (.*)", l)
            if m:
                v = list(map(int, m[3].split())); key = (max(v[:2]), min(v[:2])) + tuple(v[2:])
                stuck[N][key] = int(m[2]) - int(m[1])
rows(3, sorted(glob.glob(d3 + "/h??*.txt"))); rows(4, sorted(glob.glob(d3 + "/g??*.txt")))
def urows(N, files):
    for f in files:
        for l in open(f):
            if re.match(r"\d+ \d+ \d+ \d+ \d+ \d+ \d+ \|", l):
                a = list(map(int, l.replace("|", "").split()))
                k = (N,) + tuple(a[1:5]) + (a[6],); v = (a[5], a[7], a[8], a[-3], a[-2], a[-1])
                assert universal.setdefault(k, v) == v, (f, l)
urows(3, sorted(glob.glob(d3 + "/ls_*.txt") + glob.glob(d3 + "/l[tu]_*.txt"))); urows(4, sorted(glob.glob(d4 + "/l*_*.txt")))
for f in sorted(glob.glob(d3 + "/dir/*.txt")):
    for l in open(f):
        m = re.match(r"n=\((\d),(\d)\) Theta=(\d+) c=(\d) H:(.*?)  t=", l)
        if m:
            for y, v in re.findall(r"Y(\d+):(-?\d+)", m[5]): direct[tuple(map(int, m.groups()[:4])) + (int(y),)] = int(v)
def dump(name, head, it):
    with open(here / "data" / name, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n"); w.writerow(head); w.writerows(it)
dump("sectors.csv", "N n_plus n_minus Theta c Y multiplicity cohomology".split(), [k + v for k, v in sorted(sector.items())])
dump("universal.csv", "N n_plus n_minus Theta c Y multiplicity words cartan_image gas cohomology monotone".split(), [k + v for k, v in sorted(universal.items())])
dump("direct.csv", "n_plus n_minus Theta c Y cohomology".split(), [k + (v,) for k, v in sorted(direct.items())])
# classes of the undeformed cohomology that vanish on the Cartan subalgebra: fortuitous ones and the missing image
K = defaultdict(int)
for x in csv.DictReader(gzip.open(root / "su3_window_20261221/level36/data/su3-36.csv.gz", "rt")):
    if int(x["outside_stable"]): K[3, int(x["n_plus"]), int(x["n_minus"]), sum(int(x["theta_%d" % i]) for i in (1, 2, 3)), int(x["length"])] += int(x["outside_stable"])
for N in (3, 4):
    for (n, m, a, b, c, Y), d in stuck[N].items():
        for nn in {(n, m), (m, n)}: K[(N,) + nn + (a + b + c, Y)] += d * len(set(permutations((a, b, c))))
have = {k[:4] for k in sector}
dump("cartan_kernel.csv", "N n_plus n_minus Theta Y classes".split(), [k + (v,) for k, v in sorted(K.items()) if k[:4] in have])
with gzip.GzipFile(here / "data/index-su3-72.csv.gz", "wb", mtime=0) as g:
    g.write(b"n_plus,n_minus,Theta,index\n")
    for x in csv.DictReader(open(idx)):
        w = float(x["W"]); assert abs(w - round(w)) < .1, x
        g.write(("%s,%s,%s,%d\n" % (x["n"], x["m"], x["Theta"], round(w))).encode())
print(len(sector), "sector rows", len(universal), "universal rows", len(direct), "direct rows")
