"""Direct unsigned diagonal counts and comparison with full cochain computations."""

import csv
import gzip
import hashlib
from collections import Counter, defaultdict
from itertools import product
from math import comb
from pathlib import Path

BASE = Path(__file__).resolve().parents[2]


def table(path):
    p = BASE / path
    print(hashlib.sha256(p.read_bytes()).hexdigest(), path)
    with gzip.open(p, "rt") as stream:
        yield from csv.DictReader(stream)


def letters(limit, sign):
    # n+, n-, theta1, theta2, theta3, level.
    for plus, m in product(range(2), repeat=2):
        for t in range((limit - 3 * (plus + m)) // 2 + 1):
            if sign and (-1) ** (plus + m + t) != sign:
                continue
            if plus + m + t == 0:
                continue
            for a in range(t + 1):
                for b in range(t - a + 1):
                    yield (plus, m, a, b, t - a - b, 3 * (plus + m) + 2 * t)


def diagonal(n, limit, sign):
    # Sorted multisets. Repeated odd labels are forbidden.
    assert limit < 62
    masks = [1 << (6 * i) for i in range(6)]
    layers = [defaultdict(int) for _ in range(n + 1)]
    layers[0][0] = 1
    for t in sorted(letters(limit, sign), key=lambda t: -t[5]):
        packet = sum(x * m for x, m in zip(t, masks))
        bound = (limit + 1 - t[5]) * masks[-1]
        order = range(n, 0, -1) if (t[0] + t[1]) % 2 else range(1, n + 1)
        for k in order:
            dst = layers[k]
            for code, count in layers[k - 1].items():
                if code < bound:
                    dst[code + packet] += count
    out = Counter(layers[n])
    if sign != -1:
        for layer in layers[:n]:
            out.update(layer)
    if sign == 0:
        # Divide out two exterior and three polynomial centre coordinates.
        for i in range(5):
            j = 3 if i < 2 else 2
            packet = masks[i] + j * masks[5]
            if i < 2:
                for code in sorted(out):
                    # Shifted keys not already present need not have a quotient,
                    # but iterating them explicitly checks the inversion.
                    if code // masks[-1] + j <= limit:
                        key = code + packet
                        assert key in out or out[code] == 0
                        out[key] -= out[code]
            else:
                old = out.copy()
                for code, val in old.items():
                    if code // masks[-1] + j <= limit:
                        out[code + packet] -= val
            assert min(out.values()) >= 0
            out = +out
    return {tuple(code // m % 64 for m in masks[:5]): x for code, x in out.items() if x}


def weight(t):
    plus, m, a, b, c = t
    return (2 * a + plus + m, 2 * b + plus + m, 2 * c + plus + m, plus - m)


def level(t):
    return sum(weight(t)[:3])


def fold(d):
    f = Counter()
    for t, x in d.items():
        f[weight(t)] += x
    return +f


def native(row):
    t = tuple(
        int(row[name])
        for name in ("n_plus", "n_minus", "theta_1", "theta_2", "theta_3")
    )
    assert level(t) == int(row["j"])
    if sum(t) == int(row.get("length", row.get("Y"))):
        return t
    return None


def equal(d, e):
    if d != e:
        raise AssertionError(
            (
                list((Counter(d) - Counter(e)).items())[:3],
                list((Counter(e) - Counter(d)).items())[:3],
            )
        )


def report(name, full, loss=Counter()):
    print(
        name,
        "native,magnetic,states,hit_native,hit_magnetic,hits",
        len(full),
        len(fold(full)),
        sum(full.values()),
        len(+loss),
        len(fold(loss)),
        sum(loss.values()),
    )
    print(
        "newest levels",
        [
            (
                j,
                sum(x for t, x in full.items() if level(t) == j),
                sum(x for t, x in loss.items() if level(t) == j),
            )
            for j in range(max(map(level, full)) - 3, max(map(level, full)) + 1)
        ],
    )


def signed(rank, path, limit):
    diag = diagonal(rank, limit, 1)
    so, sp = f"SO{2 * rank + 1}", f"Sp{rank}"
    data, loss, loss34 = Counter(), Counter(), Counter()
    for row in table(path):
        t = native(row)
        if t is None:
            continue
        x = int(row[f"{sp}_classical"])
        y = int(row[f"{so}_d1_in"])
        assert int(row[f"{so}_classical"]) == x + y
        assert int(row[f"{so}_after"]) == x == int(row[f"{sp}_after"])
        assert not int(row[f"{so}_d1_out"])
        data[t] += x
        loss[t] += y
    equal(
        +data,
        {t: x for t, x in diag.items() if level(t) <= (33 if rank == 4 else limit)},
    )
    if rank == 4:
        data34 = Counter()
        for row in table("duality_20261225/level34/data/physical.csv.gz"):
            if int(row["2JL"]):
                continue
            q = tuple(int(row[name]) for name in ("2R1", "2R2", "2R3", "2JR"))
            x, y = int(row["survivors"]), int(row["first_in"])
            assert x == int(row["Sp4_classical"]) == int(row["marked"])
            assert int(row["SO9_classical"]) == x + y
            assert x == int(row["SO9_leading"]) == int(row["Sp4_leading"])
            data34[q] += x
            loss34[q] += y
        equal(+data34, fold({t: x for t, x in diag.items() if level(t) == 34}))
        print(
            "SO9 level34 physical, states, hit_positions, hits",
            len(+data34),
            sum(data34.values()),
            len(+loss34),
            sum(loss34.values()),
        )
    report(so + "/" + sp + (" through 33" if rank == 4 else " through 30"), +data, loss)
    if rank == 4:
        print(
            "SO9/Sp4 through34 magnetic, states, hit_positions, hits",
            len(fold(diag)),
            sum(diag.values()),
            len(fold(loss)) + len(+loss34),
            sum(loss.values()) + sum(loss34.values()),
        )


def unitary(n, limit, path):
    diag = diagonal(n, limit, 0)
    data = Counter()
    for row in table(path):
        t = native(row)
        if t is None:
            continue
        x = int(row["classical"])
        if x:
            assert (-1) ** sum(t) == int(row["conjugation"])
        if "surviving" in row:
            assert int(row["surviving"]) == x
        if "survivors" in row:
            assert int(row["survivors"]) == x
        data[t] += x
    equal(+data, diag)
    report(f"SU{n} through {limit}", diag)


def triality():
    data = {s: Counter() for s in (1, -1)}
    loss, primitive = Counter(), Counter()
    for row in table("so8_window_20261222/data/native.csv.gz"):
        t = native(row)
        if t is None:
            continue
        s = int(row["sign"])
        x, y = int(row["survivors"]), int(row["d1_in"])
        assert int(row["H"]) == x + y
        assert not y or s == 1
        data[s][t] += x
        loss[t] += y
        if s == -1 and sum(t) == 6:
            primitive[t] += int(row["outside_proper"])
    for s in (1, -1):
        equal(+data[s], diagonal(4, 24, s))
        report(f"SO8 sign {s} through 24", +data[s], loss if s == 1 else Counter())

    # Character of the complete 3,3 primitive in three even and two odd slots.
    def sym(d):
        return [t[:5] for t in letters(3 * d, 0) if sum(t[:5]) == d]

    pred = Counter()
    for a, b, sign in [(3, 3, 1), (4, 2, -1)]:
        for u in sym(a):
            for v in sym(b):
                pred[tuple(x + y for x, y in zip(u, v))] += sign
    equal(+primitive, +pred)
    print(
        "SO8 primitive CC_6 total, scalar",
        sum(primitive.values()),
        sum(n for t, n in primitive.items() if not t[0] + t[1]),
    )


def molien(n, limit, sign):
    # Independent cycle average. Exterior letters contribute ordinary dimensions.
    layers = [[0] * (limit + 1) for _ in range(n + 1)]
    layers[0][0] = 1
    for k in range(1, n + 1):
        for length in range(1, k + 1):
            for b in range(3):
                for a in range((limit // length - 3 * b) // 2 + 1):
                    if sign and (-1) ** (a + b) != sign:
                        continue
                    coeff = comb(a + 2, 2) * comb(2, b) * (-1) ** ((length - 1) * b)
                    shift = length * (2 * a + 3 * b)
                    for j in range(shift, limit + 1):
                        layers[k][j] += coeff * layers[k - length][j - shift]
        assert not any(x % k for x in layers[k])
        layers[k] = [x // k for x in layers[k]]
    a = layers[n]
    if not sign:
        for _ in range(3):
            a = [x - (a[j - 2] if j >= 2 else 0) for j, x in enumerate(a)]
        for _ in range(2):
            for j in range(3, limit + 1):
                a[j] -= a[j - 3]
    return a


if __name__ == "__main__":
    signed(3, "so7_window_20261221/level30/data/native.csv.gz", 30)
    signed(4, "so9_sp4_33_20261221/data/native.csv.gz", 34)
    unitary(3, 36, "su3_window_20261221/level36/data/fates.csv.gz")
    unitary(4, 31, "su4_window_20261221/level31/data/su4-31.csv.gz")
    unitary(5, 27, "su5_window_20261222/data/native.csv.gz")
    triality()
    for n, sign in [(3, 1), (4, 1), (4, -1), (5, -1), (7, 1), (3, 0), (4, 0), (5, 0)]:
        values = diagonal(n, 36, sign)
        levels = Counter()
        for t, x in values.items():
            levels[level(t)] += x
        assert [levels[i] for i in range(37)] == molien(n, 36, sign)
    print("separate cycle sums through 36: 8/8")
    for n in (3, 4, 5, 6, 8, 12, 20):
        a = molien(n, 120, 1)
        print("signed", n, "j=60,90,120", a[60], a[90], a[120])
