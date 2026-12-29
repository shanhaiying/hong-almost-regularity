"""Exact checks for Almost regularity of graphs with minimum adjacency spectral radius."""
from hashlib import sha256
from pathlib import Path
import subprocess
import sys

HERE = Path(__file__).resolve().parent
SCRIPTS = ("rounding.py", "c1.py", "c2_aux.py", "c2.py", "c3_aux.py",
           "c3.py", "c4_aux.py", "c4.py")


def main():
    if not __debug__:
        raise RuntimeError("Enable assertions. Do not use -O, -OO or PYTHONOPTIMIZE.")
    checks = (HERE / "SHA256SUMS.txt").read_text(encoding="utf-8").splitlines()
    expected = {row.split()[1]: row.split()[0] for row in checks}
    if set(expected) != set(SCRIPTS):
        raise RuntimeError("The list of check files does not match the manifest.")
    for name in SCRIPTS:
        path = HERE / name
        # Allow a platform to translate line endings in the source files.
        data = path.read_text(encoding="utf-8").encode("utf-8")
        if sha256(data).hexdigest() != expected[name]:
            raise RuntimeError(f"Unexpected check file contents in {name}")
        print("Running", name, flush=True)
        subprocess.run([sys.executable, "-B", str(path)], cwd=HERE, check=True)
    print("All exact checks passed.")


if __name__ == "__main__":
    main()
