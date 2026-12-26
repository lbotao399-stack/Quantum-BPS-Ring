"""Rebuild all arithmetic in this unitary comparison from a clean checkout."""

import os
import sys
import subprocess
from pathlib import Path
from hashlib import sha256

HERE = Path(__file__).resolve().parent


def run(name):
    path = (HERE / name).resolve()
    env = os.environ.copy()
    for k in (
        "PYTHONPATH",
        "PYTHONOPTIMIZE",
        "CHECK",
        "TIMINGS",
        "PROFILE",
        "DETAIL",
        "LAST_Y",
        "LEVEL",
        "POS",
        "NEG",
    ):
        env.pop(k, None)
    for k in ("VECLIB_MAXIMUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS"):
        env[k] = "1"
    cmd = [sys.executable, "-Bu", path.name]
    r = subprocess.run(cmd, cwd=path.parent, stdout=subprocess.PIPE, env=env, text=True)
    if r.returncode:
        print(r.stdout[-2400:], file=sys.stderr, flush=True)
        r.check_returncode()
    t = (
        "\n".join(
            line for line in r.stdout.splitlines() if "cumulative CPU" not in line
        )
        + "\n"
    )
    print(name, sha256(t.encode()).hexdigest(), flush=True)
    return t


def last(name, expected):
    t = run(name)
    assert t.count("verified 251") == t.count("verified 239") == 1
    witness = []
    report = []
    for line in t.splitlines():
        if line.startswith(("nodes,", "scope ", "35 all", "extra ", "possible ")):
            if line not in report:
                report.append(line)
        if line.startswith("end "):
            _, s, y, *_, col, rel, dim, slack = line.split()
            assert int(col) == int(rel) + int(dim) and int(slack) == 0
            witness.append((s, int(y), int(col), int(rel), int(dim)))
    assert len(witness) == 2 * expected and witness[:expected] == witness[expected:]
    assert len(set(witness[:expected])) == expected
    print(*report, sep="\n")
    print("input, length, last columns, relations, image in both tests")
    for v in witness[:expected]:
        print(*v)
    print("passed", name, expected, flush=True)


def main():
    for n in ("compact.py", "products.py", "projected.py"):
        print(run(n), end="", flush=True)
    t = run("../diagonal/check.py")
    receipt = (HERE.parent / "diagonal/checks.txt").read_text()
    assert receipt.startswith("check.py\n" + t) and " -5120 -5120 -10240\n" in t
    print(*t.splitlines()[:5], sep="\n", flush=True)
    last("four.py", 25)
    last("three.py", 46)
    print("all unitary checks passed")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("enable assertions")
    main()
