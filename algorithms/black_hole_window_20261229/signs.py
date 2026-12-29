"""Exact SU(3) index along the T-charge p (n_+- -> n_+- + 1, theta_i -> theta_i - 1) at fixed index charges, with the sign (-1)^F of the vacuum convention.
python3 -I signs.py [data/index-su3-72.csv.gz]"""
import csv, gzip, sys
from pathlib import Path
f = sys.argv[1] if len(sys.argv) > 1 else Path(__file__).resolve().parent / "data/index-su3-72.csv.gz"
W = {(int(x["n_plus"]), int(x["n_minus"]), int(x["Theta"])): int(x["index"]) for x in csv.DictReader(gzip.open(f, "rt"))}
for J in (0, 1, 2):
    for tot in range(24, 37, 3):
        s = [(p, (-1) ** (tot - 3 * p) * W[max(p + J, p), p, tot - 3 * p]) for p in range(tot // 3 + 1) if (p + J, p, tot - 3 * p) in W]
        if len(s) < 3: continue
        a = [v for _, v in s]; cum = 0; cuts = []
        for v in a: cum += v; cuts.append(cum)
        print("2J_R=%d Theta+3p=%d" % (J, tot), "".join("+" if v > 0 else "-" if v < 0 else "0" for v in a), "max at p=%d" % max(s, key=lambda t: abs(t[1]))[0],
              "sum|a|=%.3g |sum a|=%.3g" % (sum(map(abs, a)), abs(sum(a))), "minimal mean lifting order %.2f" % (2 * sum(map(abs, cuts[:-1])) / max(1, sum(map(abs, a)) - abs(sum(a)))))
