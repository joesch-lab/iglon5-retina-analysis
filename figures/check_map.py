"""Check FIGURE_MAP.csv against the generated output.

1. Every panel letter of each manuscript figure appears in the map.
2. Every panel marked `generated` has all its output files in output/<figure>/.
3. Every file in output/ is listed in the map (no orphans).

Run after the figure scripts:  python figures/check_map.py
"""
import csv
import string
import sys
from pathlib import Path

from common.export import figure_folder
from common.paths import OUTPUT_ROOT

MAP = Path(__file__).with_name("FIGURE_MAP.csv")
# (first, last) panel of each figure that this repository is responsible for
PANELS = {"fig4": ("a", "r"), "fig5": ("a", "k"), "fig6": ("a", "j"),
          "ed10": ("a", "f"), "ed11": ("a", "o"), "ed12": ("a", "j"), "ed13": ("a", "g"),
          "ed14": ("a", "e"), "ed15": ("b", "i")}


def main():
    rows = list(csv.DictReader(MAP.open()))
    problems = []

    covered = {}
    for r in rows:
        covered.setdefault(r["figure"], set()).update(r["panel"].split("+"))
    for fig, (first, last) in PANELS.items():
        expected = set(string.ascii_lowercase[string.ascii_lowercase.index(first): string.ascii_lowercase.index(last) + 1])
        for p in sorted(expected - covered.get(fig, set())):
            problems.append(f"{fig} panel {p}: not in FIGURE_MAP.csv")

    listed = set()
    for r in rows:
        for name in filter(None, r["output_files"].split(";")):
            listed.add(name)
            if r["status"] == "generated" and not (OUTPUT_ROOT / figure_folder(name) / name).is_file():
                problems.append(f"{r['figure']} {r['panel']}: missing output/{figure_folder(name)}/{name}")

    for f in sorted(OUTPUT_ROOT.rglob("*")):
        if f.is_file() and f.name != ".DS_Store" and f.name not in listed:
            problems.append(f"orphan output file: {f.relative_to(OUTPUT_ROOT)}")

    by_status = {}
    for r in rows:
        by_status[r["status"]] = by_status.get(r["status"], 0) + 1
    print("panels by status:", dict(sorted(by_status.items())))
    for p in problems:
        print("PROBLEM:", p)
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
