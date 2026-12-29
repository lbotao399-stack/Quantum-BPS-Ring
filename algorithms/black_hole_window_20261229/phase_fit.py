"""Preferred letter number from the exact index alone.  Fit chi(Theta)=exp(a+b ln T+cT) cos(pi(d T+e+f/T)) to translation primaries at fixed n+-, then compare with classical classes.
python3 -I phase_fit.py   (numpy, scipy)"""
import contextlib, io, sys
from pathlib import Path
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, str(Path(__file__).resolve().parent))
with contextlib.redirect_stdout(io.StringIO()): import verify
g = lambda a, b, t: verify.W.get((3, max(a, b), min(a, b), t), 0) if min(a, b) >= 0 else 0
w = lambda a, b, t: g(a, b, t) - g(a - 1, b, t) - g(a, b - 1, t) + g(a - 1, b - 1, t)
print("n+ n- Theta  fitted Y*  mean Y  classes by Y")
for a, b in ((1, 0), (1, 1), (2, 0)):
    T = np.arange(9, 31); T = T[3 * (a + b) + 2 * T <= 72]; v = np.array([w(a, b, t) for t in T], float); s = np.abs(v) + .2 * np.median(np.abs(v)); u = T / 15
    ph = lambda x: x[3] * T + x[4] + x[5] / u
    f = lambda x: (np.exp(x[0] + x[1] * np.log(u) + x[2] * (u - 1)) * np.cos(np.pi * ph(x)) - v) / s
    x = min((least_squares(f, [np.log(np.abs(v).max() / 2 + 1), 1, 0, d, e, 0]) for d in np.linspace(.5, .72, 9) for e in np.linspace(0, 2, 5, endpoint=False)), key=lambda r: r.cost).x
    for t, p in zip(T, ph(x)):
        h = verify.prim.get((3, a, b, int(t)))
        if h: m = sum(y * c for y, c in h.items()) / sum(h.values()); print("%2d %2d %5d  %8.2f  %6.2f " % (a, b, t, p + 2 * round((m - p) / 2), m), h)
