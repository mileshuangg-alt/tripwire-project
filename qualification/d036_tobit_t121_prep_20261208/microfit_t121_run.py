import sys, time, json, shutil
sys.path.insert(0, "/Users/mileshuang/Desktop/tripwire-project/cyp/scripts")
from pathlib import Path
import numpy as np
import qhts_pretrain as q, qhts_tobit as t
R = Path("/Users/mileshuang/Desktop/tripwire-project/cyp/data/qhts_pretrain")
OUT = Path("/private/tmp/claude-501/s/875968446354/scratchpad/microfit_t121/out"); shutil.rmtree(OUT, ignore_errors=True); OUT.mkdir()
v2 = R / "prepared_v2/qhts_pretrain_v2.csv"; v1 = R / "prepared_v1/qhts_pretrain_v1.csv"
ids, smiles, y, cen = t.load_tobit_table(v2, expected_sha256=q.sha256_file(v2))
print("compounds", len(ids), "observed", int((np.isfinite(y)&~cen).sum()), "censored", int(cen.sum()), "masked", int((~np.isfinite(y)).sum()), flush=True)
t0 = time.time(); assign = q.validation_split(ids, smiles)
print("split seconds", round(time.time()-t0,1), {p: sum(1 for a in assign.values() if a["partition"]==p) for p in ("train","validation")}, flush=True)
cfg = q.arm_config("t121", 20261101, proposal_path="/Users/mileshuang/Desktop/tripwire-project/t121_d029_build_20261126/t121_d029_package_20261126/inputs/trial_121_proposal.json")
EPOCHS = int(sys.argv[1])
res = {}
# BCE reference
tb = q.load_qhts_table(v1, expected_sha256=q.sha256_file(v1))
pb = q.prepare_qhts_stage(table=tb, config=cfg, seed=20261101, output_dir=OUT/"bce", validation_assignments=assign)
t0 = time.time(); rb = q.fit_qhts_stage(pb, epochs=EPOCHS, dataset_sha256="x", arm="t121", authorize_training=True, accelerator="cpu")
res["bce_seconds"] = time.time()-t0; res["bce_val_bce"] = [h["macro_val_bce"] for h in rb["history"]]
# Tobit
pt = t.prepare_tobit_stage(table=(ids, smiles, y, cen), config=cfg, seed=20261101, output_dir=OUT/"tobit", validation_assignments=assign)
print("standardization", json.dumps(pt["standardization"]), flush=True)
print("cells per task", json.dumps(pt["cells_per_task"]), flush=True)
t0 = time.time(); rt = t.fit_tobit_stage(pt, epochs=EPOCHS, dataset_sha256="x", arm="t121", authorize_training=True, accelerator="cpu")
res["tobit_seconds"] = time.time()-t0
res["tobit_nll"] = [round(h["macro_val_tobit_nll"],4) for h in rt["history"]]
res["tobit_sigma"] = [[round(s,3) for s in h["sigma_standardized"]] for h in rt["history"]]
res["tobit_per_task_nll_last"] = [round(v,4) for v in rt["history"][-1]["per_task_val_tobit_nll"]]
res["selected_epoch"] = rt["selected_epoch"]
res["ratio_tobit_over_bce"] = res["tobit_seconds"]/res["bce_seconds"]
print(json.dumps(res, indent=1), flush=True)
