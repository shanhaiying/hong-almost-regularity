"""Compare exact C1 triples. Pass an optional path to the primary program."""
from pathlib import Path
import runpy
import sys

if not __debug__:
    raise RuntimeError("Run without -O. Assertions are part of this verifier.")

ROOT = Path(__file__).resolve().parent


def expected():
    """Use the stated endpoint table directly, independently of the buckets."""
    for d in range(3, 8):
        for sign in (-1, 1):
            a, b = d + (sign > 0), d + (sign < 0)
            if b < 4:
                continue
            yield (d, a, b, a, 0, 0)
            if d >= 4:
                yield (d, a, b, a, 1, 1)
                yield (d, a, b, a, 2, b-1)
            if d >= 5:
                edges = {5: (1, 2, 4, b), 6: (1, 4, b), 7: (1, b)}[d]
                for u, end in zip(edges, edges[1:]):
                    yield (d, a, b, b, u, end-1)


def compare(check, rows):
    groups = list(expected())
    assert len(groups) == len(set(groups)) == 37
    assert set(rows) == set(groups)
    covered = set()
    for d, a, b, D, u, v in groups:
        tag = d, a, b, D, u, v
        args = d, a-b, u, 1+int(D == b), v
        for k in range(u, v+1):
            old = d, a-b, k, 1+int(D == b)
            assert old not in covered, old
            covered.add(old)
        out = check(*args)
        assert rows[tag][:3] == out, (args, rows[tag][:3], out)
        assert min(out[1:]) > 0
    assert len(covered) == 82
    print("All 111 independent values coincide across 37 groups covering 82 rows.")


def main():
    if len(sys.argv) > 1:
        src = Path(sys.argv[1])
    else:
        src = ROOT / "selection_i89.py"
        if not src.is_file():
            src = ROOT.parent / "checks" / "c1.py"
    rows = runpy.run_path(str(ROOT / "ordinary_independent_i89.py"))["run"]()
    primary = runpy.run_path(str(src))
    compare(primary["check"], rows)


if __name__ == "__main__":
    main()
