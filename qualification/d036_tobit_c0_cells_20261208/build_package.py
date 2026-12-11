"""Assemble the D036 censored-regression (Tobit) C0 cell package. Usage (repo root, Mac): python build_package.py NEW_DIR"""
import ast, hashlib, shutil, sys
from pathlib import Path
root = Path(__file__).resolve().parents[2]
here = Path(__file__).resolve().parent
dst = Path(sys.argv[1])
if dst.exists():
    raise SystemExit(f"STOP: refusing to reuse {dst}")
scripts = root / "cyp/scripts"
execsrc = root / "t121_d029_build_20261126/t121_d029_package_20261126/executor_source"
local = {p.stem for d in (scripts, execsrc) for p in d.glob("*.py")}
need, todo = {}, ["c0_qhts_cell", "c0_qhts_plan_cells", "qhts_pretrain", "cyp007_cell_fit", "cyp007_production_helpers"]
while todo:
    m = todo.pop()
    if m in need:
        continue
    src = (execsrc / f"{m}.py") if m.startswith("cyp007_") and (execsrc / f"{m}.py").exists() else (scripts / f"{m}.py")
    need[m] = src
    for n in ast.walk(ast.parse(src.read_text())):
        mods = [a.name for a in n.names] if isinstance(n, ast.Import) else ([n.module] if isinstance(n, ast.ImportFrom) and n.module and n.level == 0 else [])
        todo += [x.split(".")[0] for x in mods if x.split(".")[0] in local]
files = {(f"executor_source/{m}.py" if src.parent == execsrc else f"cyp/scripts/{m}.py"): src for m, src in sorted(need.items())}
for rel in ("references/__init__.py", "references/cyp_upstream/__init__.py", "references/cyp_upstream/custom_scoring_functions.py"):
    files[rel] = root / rel
files["inputs/c0_trial_001_proposal.json"] = root / "cyp/artifacts/d036_qhts/baseline_pull_20261207/tripwire-d006/d006_bundle/cyp/artifacts/cyp_007/c0_full_matrix_v1/trials/trial_001/proposal.json"
files["inputs/c0_frozen_cell_keys.csv"] = here / "c0_frozen_cell_keys.csv"
files["encoders.json"] = here / "encoders.json"
files["c0_tobit_cells.slurm"] = here / "c0_tobit_cells.slurm"
lines = []
for rel, src in files.items():
    out = dst / rel
    out.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, out)
    lines.append(f"{hashlib.sha256(out.read_bytes()).hexdigest()}  {rel}")
(dst / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n")
print("modules:", sorted(need)); print("files:", len(files))
