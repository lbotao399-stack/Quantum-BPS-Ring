"""Build the proposed coefficients. All identities are then checked over Z."""

from functools import cache
from hashlib import sha256
from itertools import product
from os import environ
from pathlib import Path
from random import Random
from subprocess import run, PIPE
from tempfile import TemporaryDirectory

import numpy as np
from flint import fmpz_mpoly_ctx, nmod_mat


def scale(q, t, u):
    return (
        q**7
        * t**12
        * (q + 1)
        * (q + t)
        * (1 + t)
        * (t - 1) ** 6
        * (1 + t * t)
        * (u - 1) ** 2
    )


C0 = fmpz_mpoly_ctx.get(("q", "t", "u"))


@cache
def numdata():
    """Return the integer polynomial in q,t,u on each monomial orbit."""
    if not __debug__:
        raise RuntimeError("Enable assertions")
    p = 67108859
    rng = Random(2)
    nodes = [rng.sample(range(200, p), d) for d in (22, 28, 6)]
    grid = list(product(*nodes))
    with TemporaryDirectory() as tmp:
        exe = Path(tmp) / "sample"
        run(
            [
                environ.get("CXX", "c++"),
                "-std=c++17",
                "-O3",
                Path(__file__).with_name("sample.cpp"),
                "-o",
                exe,
            ],
            check=True,
        )
        out = run(
            [exe],
            input="".join("%s %s %s\n" % v for v in grid),
            stdout=PIPE,
            encoding="ascii",
            check=True,
        ).stdout.splitlines()
    keys = [tuple(map(int, row.split())) for row in out[:416]]
    assert len(set(keys)) == 416
    for i, j, x, y, z in keys:
        assert (
            0 <= i <= 3
            and 0 <= j <= 5
            and 0 <= x <= y <= z <= 10
            and i + j + x + y + z == 19
        )
    data = np.fromstring("\n".join(out[416:]), dtype="int64", sep=" ").reshape(
        len(grid), 416
    )
    data = data * np.array([scale(*v) % p for v in grid], dtype="int64")[:, None] % p
    data = data.reshape(*map(len, nodes), 416)
    for i, values in enumerate(nodes):
        invert = nmod_mat(
            [[pow(x, j, p) for j in range(len(values))] for x in values], p
        ).inv()
        left = np.array(
            [[int(x) for x in row] for row in invert.tolist()], dtype="int64"
        )
        data = np.moveaxis(data, i, 0)
        # Each dot product is bounded by 28 p^2.
        data = (left @ data.reshape(len(values), -1) % p).reshape(data.shape)
        data = np.moveaxis(data, 0, i)
    data[data * 2 > p] -= p
    digest = sha256(str(keys).encode())
    digest.update(data.astype("<i8").tobytes())
    ans = {
        k: C0.from_dict(
            {tuple(map(int, e)): int(row[tuple(e)]) for e in np.argwhere(row)}
        )
        for k, row in zip(keys, np.moveaxis(data, -1, 0))
        if row.any()
    }
    print(
        "candidate",
        len(ans),
        sum(len(v) for v in ans.values()),
        int(abs(data).max()),
        digest.hexdigest(),
        flush=True,
    )
    return ans
