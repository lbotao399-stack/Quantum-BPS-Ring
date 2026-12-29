"""Lower bound on SU(3) Leigh-Strassler classes which vanish on diagonal fields:  |index| - dim H(diagonal fields).
python3 -I coulomb.py   (numpy; input data/jets.csv from jets.cpp and data/index-su3-72.csv.gz)"""
import csv, gzip, sys
from pathlib import Path
import numpy as np
here = Path(__file__).resolve().parent
h, have = {}, set()
for x in csv.DictReader(open(here / "data/jets.csv")):
    n, m, a, b, d = (int(x[c]) for c in ("n_plus", "n_minus", "phi", "psi", "cohomology"))
    for k in ((n, m), (m, n)): have.add(k); h[k + (a, b)] = d
N = max(n for n, _ in have); T = 36
ok = lambda n, m: all((i, j) in have for i in range(n + 1) for j in range(m + 1))
mask = np.array([[ok(i, j) for j in range(N + 1)] for i in range(N + 1)])
def mul(A, B):
    C = np.zeros((N + 1, N + 1, T + 1), dtype=np.result_type(A, B))
    for i, j, k in np.argwhere(A != 0):
        if mask[i, j]: C[i:, j:, k:] += A[i, j, k] * B[: N + 1 - i, : N + 1 - j, : T + 1 - k]
    return C
def jets(z, s):
    A = np.zeros((N + 1, N + 1, T + 1), dtype=complex)
    for (n, m, a, b), d in h.items():
        if a + 2 * b <= T: A[n, m, a + 2 * b] += d * z ** (b - a) * s ** b
    return A
def photon(z, s):   # derivatives of c (fermion, Theta=0) and of f (boson, Theta=3)
    A = np.zeros((N + 1, N + 1, T + 1), dtype=complex); A[0, 0, 0] = 1
    for i in range(N + 1):
        for j in range(N + 1):
            if i + j: B = A.copy(); B[i:, j:] += s * z * A[: N + 1 - i, : N + 1 - j]; A = B
            for p in range(i, N + 1):
                for q in range(j, N + 1):
                    for t in range(3, T + 1): A[p, q, t] += z * A[p - i, q - j, t - 3]
    return A
def packet(z, s): J = jets(z, s); return mul(mul(mul(J, J), J), photon(z, s))
w = np.exp(2j * np.pi / 3)
P = {(z, s): packet(w ** z, s) for z in (0, 1) for s in (1, -1)}
swap = np.zeros((N + 1, N + 1, T + 1), dtype=complex)   # exchange of the two eigencoordinates: sum over a of (-1)^F(a) x^{2a}
swap[:N // 2 * 2 + 1:2, :N // 2 * 2 + 1:2, ::2] = P[0, -1][: N // 2 + 1, : N // 2 + 1, : T // 2 + 1]
inv = lambda s: (mul(P[0, s], P[0, s]) + 2 * mul(P[1, s], np.conj(P[1, s])) + 3 * swap).real / 6
total, signed = inv(1), inv(-1)
even, odd = (total + signed) / 2, (total - signed) / 2
W = {tuple(int(x[c]) for c in ("n_plus", "n_minus", "Theta")): int(x["index"]) for x in csv.DictReader(gzip.open(here / "data/index-su3-72.csv.gz", "rt"))}
rows = []
for (n, m, t), v in W.items():
    if n > N or m > N or not mask[n, m]: continue
    e, o = even[n, m, t], odd[n, m, t]
    assert max(abs(e - round(e)), abs(o - round(o))) < 1e-9 * max(1e6, abs(e)), (n, m, t, e, o)
    s = v * (-1) ** t
    rows.append((3 * (n + m) + 2 * t, n, m, t, v, round(e), round(o), s - round(e) if s > 0 else -s - round(o)))
rows.sort()
if __name__ == "__main__":
    pos = [r for r in rows if r[-1] > 0]
    print(len(rows), "sectors with j<=72;", len(pos), "with a positive bound; sum of bounds over", len(pos), "sectors", sum(r[-1] * (1 if r[1] == r[2] else 2) for r in pos))
    print("  j n+ n- Theta        index  even-diag   odd-diag  classes vanishing on diagonal fields at least")
    for j in range(20, 73):
        R = [r for r in pos if r[0] == j]
        if R: r = max(R, key=lambda r: r[-1]); print("%3d %2d %2d %5d %12d %10d %10d %12d  ratio %.1f" % (r + (r[-1] / max(1, r[5] + r[6]),)))
    with open(here / "data/coulomb-bound.csv", "w") as f:
        f.write("j,n_plus,n_minus,Theta,index,diagonal_even,diagonal_odd,bound\n"); f.writelines(",".join(map(str, r)) + "\n" for r in rows)
