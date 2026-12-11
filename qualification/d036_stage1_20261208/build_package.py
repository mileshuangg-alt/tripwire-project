"""Assemble the D036 stage-1 production package. Usage (repo root, Mac): python build_package.py NEW_DIR"""
import ast, hashlib, shutil, sys
from pathlib import Path
root = Path(__file__).resolve().parents[2]
dst = Path(sys.argv[1])
if dst.exists():
    raise SystemExit(f"STOP: refusing to reuse {dst}")
scripts = root / "cyp/scripts"
local = {p.stem for p in scripts.glob("*.py")}
need, todo = set(), ["qhts_pretrain"]
while todo:
    m = todo.pop()
    if m in need:
        continue
    need.add(m)
    for n in ast.walk(ast.parse((scripts / f"{m}.py").read_text())):
        mods = [a.name for a in n.names] if isinstance(n, ast.Import) else ([n.module] if isinstance(n, ast.ImportFrom) and n.module and n.level == 0 else [])
        todo += [x.split(".")[0] for x in mods if x.split(".")[0] in local]
files = {f"cyp/scripts/{m}.py": scripts / f"{m}.py" for m in sorted(need)}
for rel in ("references/__init__.py", "references/cyp_upstream/__init__.py", "references/cyp_upstream/custom_scoring_functions.py",
            "cyp/artifacts/d036_qhts/qhts_pretrain_config.json", "cyp/data/qhts_pretrain/prepared_v1/qhts_pretrain_v1.csv"):
    files[rel] = root / rel
files["inputs/trial_121_proposal.json"] = root / "t121_d029_build_20261126/t121_d029_package_20261126/inputs/trial_121_proposal.json"
files["inputs/c0_trial_001_proposal.json"] = root / "cyp/artifacts/d036_qhts/baseline_pull_20261207/tripwire-d006/d006_bundle/cyp/artifacts/cyp_007/c0_full_matrix_v1/trials/trial_001/proposal.json"
files["stage1_production.py"] = Path(__file__).with_name("stage1_production.py")
lines = []
for rel, src in files.items():
    out = dst / rel
    out.parent.mkdir(parents=True, exist_ok=True)
    shutil.copyfile(src, out)
    lines.append(f"{hashlib.sha256(out.read_bytes()).hexdigest()}  {rel}")
(dst / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n")
print("modules:", sorted(need)); print("files:", len(files))
