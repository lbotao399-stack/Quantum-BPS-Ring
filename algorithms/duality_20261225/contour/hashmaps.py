"""Independent comparisons of rational and finite-field tableau deletions."""

from hashlib import sha256

EXPECTED = {
    251: "46f4877179f4533a6c9f6749d7c74159233c913b8130adf9d55705cba58ea8af",
    239: "462b433905596e19bf6269eadac5e85f2ad3ac3caa2c19391d12bab062607397",
}
PAIRS = [("FCC-10", "DCC-8")] + [
    ("FECB-14", s) for s in ("EDCB-12", "FCCB-12", "FDCA-12")
]


def compare(p, find, entries):
    out = sha256()
    for a, b in PAIRS:
        for t in (a, b):
            out.update(str(find(t)).encode())
        v = entries(a, b)
        assert len(v) == len(find(a)) * len(find(b))
        out.update(bytes(v))
    print("quadratic", p, out.hexdigest(), flush=True)
    assert out.hexdigest() == EXPECTED[p]
