"""Evaluate only the requested columns of the recipe tree, over Q."""

from collections import defaultdict
from contextlib import chdir
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("enable assertions")
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "mixed/line"))
import chart  # noqa: E402


def requests(d, inputs):
    # Work backwards. For each predecessor keep either the requests
    # themselves or the active coordinate columns, whichever is shorter.
    plans = defaultdict(list)
    for tag, path in inputs.items():
        for i, row in enumerate(path.read_text().splitlines()):
            vec = [int(x) for x in row.split()]
            assert len(vec) == len((d / "pick" / tag).read_text().split())
            plans[tag].append(("test", i, {j: v for j, v in enumerate(vec) if v}))
    files = defaultdict(list)
    output = {}
    for row in reversed((d / "l9").read_text().splitlines()):
        t, y, _, _, n, *_ = row.split()
        tag = t + "-" + y
        if tag not in plans:
            continue
        piv = list(map(int, (d / "pick" / tag).read_text().split()))
        assert int(n) == len(piv) and len(set(piv)) == len(piv)
        wanted = plans.pop(tag)
        used = sorted(set().union(*(x.keys() for _, _, x in wanted)))
        if len(used) < len(wanted):
            basis = [{j: 1} for j in used]
            idx = {j: i for i, j in enumerate(used)}
            back = [{idx[j]: v for j, v in a.items()} for _, _, a in wanted]
        else:
            basis = [a for _, _, a in wanted]
            back = [{i: 1} for i in range(len(basis))]
        output[tag] = len(basis)
        callers = defaultdict(list)
        for (target, j, _), a in zip(wanted, back):
            if target == "test":
                # At HECB the requests for HEEB may share this input.
                assert a == {j: 1}
                files[tag].append(f"test {j}")
            else:
                callers[target].extend((i, j, v) for i, v in a.items())
        for target, links in callers.items():
            files[target].append(f"{t} {y} {len(basis)} {len(links)}")
            files[target].extend(f"{i} {j} {v}" for i, j, v in links)
        pos = 0
        for leg in (d / "source" / tag).read_text().splitlines():
            s, k, h = leg.split()
            if int(h) < 0 or h == "3":
                break
            parent = s + "-" + k
            width = len((d / "pick" / parent).read_text().split())
            for j, a in enumerate(basis):
                block = {
                    piv[i] - pos: v for i, v in a.items() if pos <= piv[i] < pos + width
                }
                if block:
                    plans[parent].append((tag, j, block))
            pos += width
        if len(t) == 1 and ord(t) - 64 == int(y):
            for j, a in enumerate(basis):
                for i, v in a.items():
                    if piv[i] == pos:
                        files[tag].append(f"power {j} {v}")
            pos += 1
        assert max(piv) < pos
    assert not plans
    return output, files


class Prepared(Exception):
    pass


def stop():
    raise Prepared


def run(d, inputs):
    dims, files = requests(d, inputs)
    try:
        chart.construct(stop)
    except Prepared:
        pass
    src = Path("planes.cpp")
    s = src.read_text()
    s = (
        s[: s.index("void compute(")]
        + (HERE / "evaluate.inc").read_text()
        + s[s.index("int main(") :]
    )
    src.write_text(
        s.replace('decode("FECB")', 'decode("HEEB")').replace("y <= 14;", "y <= 18;")
    )
    f = Path("assembly.py")
    s = f.read_text().replace("(4, 7)", "(4, 5)").replace("min(14,", "min(18,")
    f.write_text(
        s[: s.index("tags =")]
        + 'tags = ["HEEB"]'
        + s[s.index("\nseq = {p for t in tags") :]
    )
    chart.rational.compile("planes")
    Path("r5").mkdir()
    for t, dim in dims.items():
        Path("r5", t).write_text("\n".join([str(dim)] + files[t]) + "\n")
    with open("w5", "w") as out:
        chart.rational.run(
            sys.executable, "-B", "assembly.py", "5", 0, chart.rational.ALG, stdout=out
        )
    chart.rational.run("../planes", "../w5", cwd="r5")
    for tag, path in inputs.items():
        assert Path("r5", tag + ".count").read_text().split() == [
            str(len(path.read_text().splitlines())),
            str({"HECB-16": 3063, "HEEB-18": 2359}[tag]),
        ]
    print("requested", len(dims), sum(dims.values()), flush=True)


if __name__ == "__main__":
    from tempfile import TemporaryDirectory

    with TemporaryDirectory(suffix=".nosync") as root, chdir(root):
        run(Path(sys.argv[1]), {t: HERE / (t + ".txt") for t in ("HECB-16", "HEEB-18")})
