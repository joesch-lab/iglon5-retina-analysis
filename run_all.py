"""Regenerate every figure panel, statistic and source-data table, then check the output against figures/FIGURE_MAP.csv.

    python run_all.py              # all figure scripts, then the check
    python run_all.py fig4 ed13    # only scripts whose path contains one of the words

The datasets must be in data/ (see data/README.md); output goes to output/<figure>/ (IGLON5_DATA_DIR and
IGLON5_OUTPUT_DIR change the locations).
"""
import os
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def main(words):
    scripts = sorted((ROOT / "experiments").glob("*/figures/*.py"))
    if words:
        scripts = [s for s in scripts if any(w in str(s) for w in words)]
    env = {**os.environ, "MPLBACKEND": "Agg"}
    failed = []
    for s in scripts:
        t0 = time.time()
        r = subprocess.run([sys.executable, str(s)], cwd=ROOT, env=env, capture_output=True, text=True)
        status = "ok" if r.returncode == 0 else "FAILED"
        print(f"{status:7s} {s.relative_to(ROOT)}  ({time.time() - t0:.0f} s)", flush=True)
        if r.returncode:
            failed.append(s)
            print(r.stderr[-1500:])
    if not words:
        check = subprocess.run([sys.executable, str(ROOT / "figures" / "check_map.py")], cwd=ROOT, env=env)
        if check.returncode:
            failed.append(ROOT / "figures" / "check_map.py")
    print(f"{len(scripts)} scripts, {len(failed)} failed")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
