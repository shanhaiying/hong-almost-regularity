"""Run the independent audit from the directory containing checks/ and independent/."""
from pathlib import Path
import subprocess
import sys

root = Path(__file__).resolve().parent
steps = {
    "global_early_i87": "",
    "global_middle_i89": "",
    "ind_seven_i86": "",
    "compare_ordinary_i89": "c1.py",
    "cross_i89": "c2.py",
    "cubic_audit_i89": "",
    "merge_faces_i89": "",
    "root_independent_i82": "",
    "bridges_i82": "",
    "diag_cross_i74": "c3.py",
    "coverage_i74": "c3.py",
    "global_late_i87": "",
    "check_direct_basis_and_schur": "",
    "check_shift_identity": "",
    "check_full_counts": ""
}

if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Please enable Python assertions.")
    for name, reference in steps.items():
        print("Reviewing", name, flush=True)
        args = [sys.executable, "-B", str(root / "independent" / (name + ".py"))]
        if reference:
            args.append(str(root / "checks" / reference))
        subprocess.run(args, cwd=root, check=True)
    print("Independent checks passed.")
