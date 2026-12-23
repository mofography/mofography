"""Print a Markdown table comparing bench_backend.py outputs; the first file is the reference."""
import json
import sys

runs = []
for path in sys.argv[1:]:
    with open(path) as handle:
        runs.append(json.load(handle))

ref = runs[0]["seconds"]
print("| kernel | " + " | ".join(r["label"] for r in runs) + " |")
print("|---" * (len(runs) + 1) + "|")
for key, base in ref.items():
    cells = [f"{r['seconds'][key]:.3f} s ({base / r['seconds'][key]:.2f}x)" for r in runs]
    print(f"| {key} | " + " | ".join(cells) + " |")
