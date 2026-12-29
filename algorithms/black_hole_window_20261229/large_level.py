"""N=4 point, SU(3): exact coefficient a_j of the superconformal index at p=q=x^3, t=x^2 against the number of all Weyl-invariant words in diagonal fields.
python3 -I large_level.py [levels...]   (numpy; floating point, both numbers are given as logarithms)"""
import sys
from multiprocessing import Pool
import numpy as np
F = 12  # points on the half circle: many widths (about 1.4 j^(2/3)) of the level distribution
def index(j, G=512):
    w = 1.7 * j ** (-1 / 3); k = np.arange(1, int(36 / (2 * w)) + 10)
    th = 2 * np.pi * np.arange(G) / G; C = np.cos(np.outer(th, k)); d = 2 * (1 - np.cos(th))
    def value(t):      # log of the colour integral at x = exp(-w+it); the integrand depends on the three differences of eigenvalues
        x = np.exp((-w + 1j * t) * k); g = (1 - (1 - x ** 2) ** 3 / (1 - x ** 3) ** 2) / k
        L = 2 * (C @ g); m = L.real.max(); e = np.fft.fft(np.exp(L - m) * d)
        return np.log((e ** 3).sum() + 0j) + 3 * m + 2 * g.sum() - 3 * np.log(G) - np.log(6)
    n = int(F * j ** (2 / 3)) + 300; ts = np.linspace(0, np.pi, n + 1)
    v = np.array([value(t) - 1j * j * t for t in ts]); m = v.real.max(); c = np.ones(n + 1); c[[0, -1]] = .5
    s = (np.exp(v - m) * c).sum().real / n
    return m + np.log(abs(s)) + w * j, int(np.sign(s)), ts[v.real.argmax()] / np.pi
def diagonal(J, rate=.12):   # (T1^2+2|Tw|^2)/6 + swap term /2 ; coefficients scaled by exp(-rate*j)
    nb, nf = np.zeros(J + 1), np.zeros(J + 1)
    for n in range(J // 3 + 1):
        for c, s, A in ((3, 2, nb), (1, 6, nb), (1, 0, nf), (3, 4, nf)):
            if 3 * n + s <= J: A[3 * n + s] += c * (n + 1)
    nf[0] = 0; r = np.exp(-rate)
    def series(z, sq=0):
        s = np.zeros(J + 1, complex)
        for e in np.flatnonzero(nb + nf):
            m = np.arange(1, J // e + 1); s[e * m] += e * (nb[e] - nf[e] * (1 if sq else (-1.) ** m)) * z ** m * r ** (e * m)
        a = np.zeros(J + 1, complex); a[0] = 1
        for j in range(1, J + 1): a[j] = s[1:j + 1] @ a[j - 1::-1][:j] / j
        return a
    a, b, c = series(1.), series(np.exp(2j * np.pi / 3)), series(1., 1)
    v = (np.convolve(a, a)[:J + 1] + 2 * np.convolve(b, b.conj())[:J + 1]).real / 6
    with np.errstate(divide="ignore"): v[::2] += .5 * c[:J // 2 + 1].real * np.exp(rate * (np.arange(J // 2 + 1) - np.arange(0, J + 1, 2)))
    return np.log(np.maximum(v, 1e-300)) + rate * np.arange(J + 1)
if __name__ == "__main__":
    js = [int(x) for x in sys.argv[1:]] or [24, 36, 72, 300, 1000, 2000, 3000, 4000, 4300, 4400, 4500, 4600, 4700, 4800, 5000, 6000, 8000, 10000]
    with Pool(min(len(js), 16)) as p: I = p.map(index, js[::-1], 1)[::-1]
    D = diagonal(max(js))
    print("    j    ln|a_j| sign  ln(diagonal)  difference")
    for j, (l, s, _) in zip(js, I): print("%5d %10.4f  %+d  %11.4f  %9.3f" % (j, l, s, D[j], l - D[j]), "  a_j=%d diagonal=%d" % (round(s * np.exp(l)), round(np.exp(D[j]))) if j < 80 else "")
