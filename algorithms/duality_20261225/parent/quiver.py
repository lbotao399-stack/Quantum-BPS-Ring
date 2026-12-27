"""Weyl projection of Schur, N=2 and mass-deformed orientifold characters."""

from collections import Counter, defaultdict
from functools import lru_cache, cache

from hashlib import sha256


@cache
def vacuum(group):
    kind, m = group
    return tuple(2 * (m - i) - (kind == "B") for i in range(m))


@cache
def distance(group, x):
    h = tuple((u - v) // 2 for u, v in zip(x, vacuum(group)))
    if group[0] == "A":
        return sum(abs(z - h[len(h) // 2]) for z in h)
    return sum(h)


@cache
def weights(group, letter):
    kind, m = group
    fun = []
    for i in range(m):
        u = [0] * m
        u[i] = 2
        fun.append(tuple(u))
        if kind != "A":
            u[i] = -2
            fun.append(tuple(u))
    if kind == "B":
        fun.append((0,) * m)
    if letter == "X":
        return Counter(fun)
    if letter == "V" and kind == "A":
        outt = Counter(tuple(i - j for i, j in zip(x, y)) for x in fun for y in fun)
        outt[(0,) * m] -= 1
        return outt
    sym = letter == "S" or (letter == "V" and kind == "C")
    return Counter(
        tuple(i + j for i, j in zip(x, y))
        for n, x in enumerate(fun)
        for y in fun[n + int(not sym) :]
    )


@lru_cache(maxsize=30000)
def move(group, s, letter, k):
    kind, m = group
    cs = Counter()
    for weight, mult in weights(group, letter).items():
        u = tuple(z + k * q for z, q in zip(s, weight))
        if kind != "A":
            if 0 in u:
                continue
            if sum(z < 0 for z in u) % 2:
                mult = -mult
            u = tuple(map(abs, u))
        if len(set(u)) < m:
            continue
        if sum(z < y for j, z in enumerate(u) for y in u[j + 1 :]) % 2:
            mult = -mult
        v = tuple(sorted(u, reverse=True))
        if kind == "A":
            v = tuple(z - v[-1] + 2 for z in v)
        cs[v] += mult
    return tuple((z, m) for z, m in cs.items() if m)


def letters(mode, n, letter):
    # (degree, derivative imbalance or Macdonald q degree, vector scalar degree, flavour)
    if mode in ("schur", "mac", "chains"):
        for i in range(n // 2 + 1):
            j = i if mode != "schur" else 0
            if letter == "V":
                yield (2 * i + 2, j, -int(mode == "chains"), 0), -1
                yield (
                    (2 * i + 2, j + int(mode != "schur"), int(mode == "chains"), 0),
                    -1,
                )
            else:
                for s in (-1, 1):
                    yield (2 * i + 1, j, 0, s), 1
        return
    assert mode in ("full", "mass")
    cost = 3 if mode == "full" else 2
    for i in range(n // cost + 1):
        for j in range(n // cost + 1 - i):
            d = cost * (i + j)
            w = i - j
            if letter == "V":
                if mode == "full":
                    yield (d + 2, w, 1, 0), 1
                    yield (d + 4, w, -1, 0), -1
                yield (d + cost, w + 1, 0, 0), -1
                yield (d + cost, w - 1, 0, 0), -1
                yield (d + 2 * cost, w, 0, 0), 2
            elif mode == "full":
                yield (d + 2, w, 0, 1), 1
                yield (d + 4, w, 1, 1), -1
                yield (d + 2, w, -1, -1), 1
                yield (d + 4, w, 0, -1), -1
            else:
                for s in (-1, 1):
                    yield (d + 1, w, 0, s), 1
                    yield (d + 3, w, 0, s), -1


def block(seed, mode, cap, old, new, fields, final=False):
    # Add a whole collection of oscillators. k counts the number added.
    # The weight tuple has previously created flavour coordinates at its end.
    terms = Counter()
    for index, letter in enumerate(fields):
        for (d, w, t, s), mult in letters(mode, cap, letter):
            if d > cap:
                continue
            shifted = tuple(
                s * int(n == index) for n, L in enumerate(fields) if L != "V"
            )
            terms[letter, s, (d, w, t) + shifted] += mult
    nf = sum(L != "V" for L in fields)
    y = vacuum(new) if new else ()
    first = {(x, y, g + (0,) * nf): v for (x, g), v in seed.items()}
    grade = min(d[0] for kind, s, d in terms if terms[kind, s, d])
    layers = [first]
    result = Counter()

    def collect(table):
        for (x, y, g), v in table.items():
            if new is not None or final:
                if x != vacuum(old):
                    continue
                result[y, g] += v
            else:
                result[x, g] += v

    collect(first)
    cap1 = 1 + (mode == "full")
    for k in range(1, cap // grade + 1):
        buf = defaultdict(int)
        for n in range(1, k + 1):
            for (letter, s, d), mult in terms.items():
                if not mult or n * d[0] > cap:
                    continue
                step = n * (s or 1)
                add = tuple(n * z for z in d)
                for (x, y, g), u in layers[k - n].items():
                    left = cap - g[0] - add[0]
                    if left < 0:
                        continue
                    h = (
                        (g[0] + add[0], g[1] + add[1], g[2] + add[2])
                        + g[3 : len(g) - nf]
                        + tuple(i + j for i, j in zip(g[len(g) - nf :], add[3:]))
                    )
                    if new:
                        aa = move(old, x, letter, -step)
                        bb = move(new, y, letter, step)
                        for x1, c in aa:
                            cost = distance(old, x1)
                            if cap1 * cost > left:
                                continue
                            for y1, v in bb:
                                if (
                                    cap1 * (cost + max(cost, distance(new, y1)))
                                    > 2 * left
                                ):
                                    continue
                                buf[x1, y1, h] += mult * c * v * u
                    else:
                        for x1, c in move(old, x, letter, step):
                            if cap1 * distance(old, x1) > 2 * left:
                                continue
                            buf[x1, (), h] += mult * c * u
        assert all(v % k == 0 for v in buf.values())
        layers.append({z: v // k for z, v in buf.items() if v})
        collect(layers[-1])
    return {z: v for z, v in result.items() if v}


def index(mode, cap, r, L, side):
    if side == "P":
        seq = [("A", 2 * r + 1)]
        end = ["V", "A", "S"]
    elif side == "O":
        seq = [("B", r)] + [("A", 2 * (r - i) + 1) for i in range(1, L + 1)]
        end = ["V", "A"]
    elif side == "C":
        seq = [("C", r - L)] + [("A", 2 * (r - i)) for i in reversed(range(L))]
        end = ["V", "S"]
    seed = {(vacuum(seq[0]), (0, 0, 0)): 1}
    for old, new in zip(seq, seq[1:]):
        seed = block(seed, mode, cap, old, None, ["V"])
        seed = block(seed, mode, cap, old, new, ["X"])
    last = block(seed, mode, cap, seq[-1], None, end, True)
    return {g: v for (x, g), v in last.items() if v}


def charges(r, L, side, row):
    mapped = {}
    for (d, w, t, *ex), v in row.items():
        if side == "P":
            a, b = ex
            k, rem = divmod(a + b, 2 * r + 1)
            assert rem == 0
            tag = (d, w, t, 2 * r * k - a, k + a)
        else:
            x = ex[:-1]
            if side == "C":
                x = x[::-1]
            out = [d, w, t, sum(ex)]
            for i in range(1, L + 1):
                left = x[i - 1]
                if i < L:
                    left -= x[i]
                c = (2 * (r - i) + (side == "C")) * left
                if side == "O" and i == L:
                    c -= 2 * ex[-1]
                out.append(c)
            tag = tuple(out)
        assert tag not in mapped
        mapped[tag] = v
    return mapped


def run(mode, n, r, L, emit=True):
    if L:
        a = index(mode, n, r, L, "O")
        b = index(mode, n, r, L, "C")
        t1 = charges(r, L, "O", a)
        t2 = charges(r, L, "C", b)

    else:
        a = index(mode, n, r, L, "P")
        t1 = a
        t2 = charges(r, L, "P", a)

    assert t1 == t2, (
        len(t1),
        len(t2),
        list((t1.items() - t2.items()))[:5],
        list((t2.items() - t1.items()))[:5],
    )
    vals = [0] * (n + 1)
    absval = [0] * (n + 1)
    for z, c in a.items():
        v = (-1) ** ((sum(z[3:]) if L else z[3]) % 2) * c
        if mode in ("mac", "schur"):
            assert v >= 0, (z, c)
        vals[z[0]] += c
        absval[z[0]] += v
    if emit:
        print(
            mode,
            n,
            r,
            L,
            len(t1),
            len([1 for k in t1 if any(k[3:])]),
            sha256(str(sorted(t1.items())).encode()).hexdigest(),
            vals,
            absval if mode in ("mac", "schur") else "-",
            flush=True,
        )
    return a


def cochains(n, r, L, side):
    bycharge = defaultdict(dict)
    for (d, j, g, *z), c in index("chains", n, r, L, side).items():
        count = c * (-1) ** (g % 2)
        assert count > 0
        bycharge[(d, j, 0, *z)][g] = count
    return bycharge


def reduced(row):
    return {
        tag: e
        for tag, counts in row.items()
        if (e := sum((-1) ** (g % 2) * x for g, x in counts.items()))
    }


def rates(row):
    out = {}
    for tag, counts in row.items():
        total = sum(counts.values())
        dim = abs(sum((-1) ** (g % 2) * x for g, x in counts.items()))
        assert (total - dim) % 2 == 0
        out[tag] = (total, (total - dim) // 2, dim)
    return out


def compare(n, r, L):
    a = cochains(n, r, L, "O" if L else "P")
    b = cochains(n, r, L, "C") if L else a
    theoretical = run("mac", n, r, L)
    assert theoretical == reduced(a)
    if L:
        assert reduced(b) == index("mac", n, r, L, "C")
    if L:
        a = charges(r, L, "O", a)
        b = charges(r, L, "C", b)
    else:
        b = charges(r, L, "P", b)
    u = rates(a)
    v = rates(b)
    keys = sorted(u.keys() | v.keys())
    zero = (0, 0, 0)
    entries = []
    table = defaultdict(Counter)
    for tag in keys:
        h, f, z = u.get(tag, zero)
        k, g, w = v.get(tag, zero)
        assert z == w
        table[tag[0]].update(
            dict(old=h, new=k, old_rank=f, new_rank=g, survivors=z, unequal=int(f != g))
        )
        if f != g:
            entries.append(
                (
                    tag,
                    sorted(a.get(tag, {}).items()),
                    sorted(b.get(tag, {}).items()),
                    f,
                    g,
                    z,
                )
            )
    print(
        "cochains",
        n,
        r,
        L,
        len(keys),
        len(entries),
        sha256(
            str(
                [
                    (
                        tag,
                        sorted(a.get(tag, {}).items()),
                        sorted(b.get(tag, {}).items()),
                    )
                    for tag in keys
                ]
            ).encode()
        ).hexdigest(),
        flush=True,
    )
    print("first", entries[0] if entries else "-")
    for d, row in sorted(table.items()):
        print(d, *row.values())
    return theoretical


def unrefined(entries, cut):
    row = Counter()
    for (d, w, t, *z), v in entries.items():
        if d <= cut:
            row[(d, *z)] += v
    return {k: v for k, v in row.items() if v}


if __name__ == "__main__":
    print("mode cutoff r length nonzero charged sha256 ordinary signed_insertion")
    print("cochain rows give degree two_dimensions two_ranks survivors unequal_blocks")
    for r, L, n in [
        (2, 0, 12),
        (3, 0, 10),
        (3, 1, 12),
        (4, 1, 10),
        (4, 2, 12),
        (5, 3, 12),
    ]:
        mac = compare(n, r, L)
        mass = run("mass", n, r, L)
        assert unrefined(mac, n) == unrefined(mass, n)
        sch = run("schur", n + 2, r, L)
        assert unrefined(mac, n) == unrefined(sch, n)
        run("full", n + 8, r, L)
        move.cache_clear()
        distance.cache_clear()
