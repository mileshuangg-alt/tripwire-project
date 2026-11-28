"""Model worker: loads one model group once, then answers prediction requests on stdin/stdout.

    python -I gui_backend/worker.py cyp_potency | pxr_potency | screen

Each group runs in its own process because the CYP potency and screen paths load different versions of
modules with the same names (for example t121_weighted_training); they cannot share one interpreter.

Protocol (one JSON object per line):
  worker -> parent  {"event": "ready", "meta": {...}} | {"event": "load_failed", "error": "..."}
                    {"event": "progress", "message": "..."}
  parent -> worker  {"id": N, "smiles": ["...", ...]}
  worker -> parent  {"id": N, "ok": true, "result": {...}} | {"id": N, "ok": false, "error": "..."}

This file reuses the existing, frozen model-building and prediction functions. It contains no model
code of its own. Any gate or hash failure at load stops the worker: nothing is served from a model that
did not pass its recorded check.
"""
import json
import sys
import time
import traceback
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
if str(REPO) not in sys.path:
    sys.path.insert(0, str(REPO))

from gui_backend import config  # noqa: E402

_OUT = sys.stdout          # protocol channel
sys.stdout = sys.stderr    # anything libraries print goes to the log, not the protocol


def emit(obj) -> None:
    _OUT.write(json.dumps(obj, allow_nan=False) + "\n")
    _OUT.flush()


def progress(message: str) -> None:
    emit({"event": "progress", "message": message})


# ------------------------------------------------------------------------------ CYP potency
class CypPotency:
    """150-member updated-T121 pool, equal-weight arithmetic mean on the native pIC50 scale (D028)."""

    def __init__(self):
        import numpy as np
        from types import SimpleNamespace

        cfg = config.CYP_POTENCY
        source = Path(cfg["executor_source_dir"]) / "cyp007_cell_fit.py"
        # same sys.path setup as the script's own main()
        for directory in (str(cfg["executor_source_dir"]), str(cfg["package_root"] / "cyp/scripts"),
                          str(cfg["package_root"])):
            if directory not in sys.path:
                sys.path.insert(0, directory)
        import t121_potency_predict as tp

        self.tp, self.np = tp, np
        if tp.vi.sha256_file(source) != cfg["executor_source_sha256"]:
            raise RuntimeError("Executor source hash mismatch.")
        for key in ("dataset", "original_split"):
            if tp.vi.sha256_file(cfg[key]) != cfg[key + "_sha256"]:
                raise RuntimeError(f"{key} hash mismatch.")
        if tp.vi.sha256_file(cfg["script"]) != cfg["script_sha256"]:
            raise RuntimeError("t121_potency_predict.py differs from the recorded hash.")
        ops = tp.load_ops()
        members = tp.verify_members(cfg["run_root"], cfg["trial_index"], cfg["cells"])
        args = SimpleNamespace(
            run_root=str(cfg["run_root"]), trial_index=cfg["trial_index"], dataset=str(cfg["dataset"]),
            original_split=str(cfg["original_split"]), split_manifest_root=str(cfg["split_manifest_root"]),
            reference_dir=str(cfg["reference_dir"]), batch_size=config.BATCH_SIZE,
            reference_tolerance=cfg["reference_tolerance"],
        )
        self.models, max_diff = [], 0.0
        for n, member in enumerate(members):
            model, scaler, validation_df = tp.build_member_model(ops, member, args, args.split_manifest_root)
            native = tp.predict_native(model, scaler, validation_df["SMILES"].tolist(), args.batch_size)
            gate = tp.compare_to_reference(
                validation_df["Molecule_Name"].tolist(), native,
                tp.load_reference(args.reference_dir, member["cell_index"]), args.reference_tolerance,
            )
            if not gate["within_tolerance"]:
                raise RuntimeError(f"Reference gate failed for CYP member {member['cell_index']}: {gate}")
            max_diff = max(max_diff, float(gate["max_abs_diff"]))
            self.models.append((model, scaler))
            if (n + 1) % 15 == 0:
                progress(f"cyp_potency: {n + 1}/{len(members)} members loaded and gated")
        self.meta = {
            "group": "cyp_potency", "members": len(self.models), "max_gate_abs_diff": max_diff,
            "ensemble_rule": "equal-weight arithmetic mean over exactly 150 members, native pIC50",
            "script_sha256": cfg["script_sha256"], "tasks": list(tp.TASKS),
        }

    def predict(self, smiles: list) -> dict:
        tp, np = self.tp, self.np
        member_matrix = np.stack([
            tp.predict_native(model, scaler, smiles, config.BATCH_SIZE) for model, scaler in self.models
        ])
        mean, _sd = tp.ensemble_mean_sd(member_matrix)  # the SD is descriptive only and is not returned
        return {"values": mean.tolist(), "tasks": list(tp.TASKS)}


# ------------------------------------------------------------------------------ PXR potency
class PxrPotency:
    """Five-seed multitask mean (primary) and aux-off mean (secondary), D018 Amendment 6."""

    def __init__(self):
        import numpy as np

        cfg = config.PXR_POTENCY
        from pxr.scripts import pxr002_dataset as ds
        from pxr.scripts import pxr002_final_predict as fp
        from pxr.scripts import pxr002_predict_frame as pf
        from pxr.scripts.pxr002_grid import build_grid

        self.np, self.ds, self.fp, self.pf = np, ds, fp, pf
        if ds.sha256(cfg["script"]) != cfg["script_sha256"]:
            raise RuntimeError("pxr002_predict_frame.py differs from the recorded hash.")
        plan_path = Path(cfg["final_root"]) / "final_plan.json"
        if ds.sha256(plan_path) != cfg["final_plan_sha256"]:
            raise RuntimeError("final_plan.json hash differs from the recorded hash.")
        plan = json.loads(plan_path.read_text())
        pf.check_plan(plan)
        recorded = json.loads(Path(cfg["recorded_manifest"]).read_text())["checkpoint_sha256"]
        art = ds.load_artifact(cfg["artifact_dir"])
        validation, val_x = art["validation"], art["val_x"]
        config_obj = {c.name: c for c in build_grid()}[plan["configuration"]]
        self.models, max_diff = {}, 0.0
        for variant in pf.VARIANTS:
            for seed in pf.SEEDS:
                run = Path(cfg["final_root"]) / f"{variant}_seed{seed}"
                ckpt = run / "best.ckpt"
                if fp.sha256_file(ckpt) != recorded[f"{variant}_seed{seed}"]:
                    raise RuntimeError(f"Checkpoint hash mismatch: {variant} seed {seed}")
                best = json.loads((run / "metrics.json").read_text())["best_primary_validation_mae"]
                model = fp.load_final_model(ckpt, config_obj, val_x.shape[1])
                val_pred = fp.predict_primary(model, validation["SMILES"].tolist(), val_x, cfg["accelerator"])
                replicated = float(np.mean(np.abs(val_pred - validation["pEC50"].to_numpy(dtype=float))))
                if abs(replicated - best) > fp.GATE_TOLERANCE:
                    raise RuntimeError(f"Validation gate failed for PXR {variant} seed {seed}.")
                max_diff = max(max_diff, abs(replicated - best))
                self.models[(variant, seed)] = model
        progress("pxr_potency: 10/10 models loaded and gated")
        self.meta = {
            "group": "pxr_potency", "models": len(self.models), "max_gate_abs_diff": max_diff,
            "primary": pf.PRIMARY_COLUMN, "secondary": pf.SECONDARY_COLUMN,
            "script_sha256": cfg["script_sha256"],
        }

    def predict(self, smiles: list) -> dict:
        np, ds, fp, pf = self.np, self.ds, self.fp, self.pf
        descriptors = np.asarray(ds.compute_descriptors(smiles, allow_nonfinite=True), dtype=np.float64)
        bad = np.flatnonzero(~np.isfinite(descriptors).all(axis=1))
        if bad.size:
            raise RuntimeError(f"Non-finite descriptors for input rows {bad.tolist()}; no imputation.")
        out = {}
        for variant in pf.VARIANTS:
            per_seed = [
                fp.predict_primary(self.models[(variant, seed)], smiles, descriptors, "cpu")
                for seed in pf.SEEDS
            ]
            out[variant] = [pf.five_seed_mean([per_seed[s][i] for s in range(len(pf.SEEDS))])
                            for i in range(len(smiles))]
        return {"primary": out["multitask"], "secondary": out["aux_off"]}


# ------------------------------------------------------------------------------ screen predictions
class Screen:
    """CYP r1 epoch_016 screen head (four enzymes) and PXR 8.25 uM stage-1 head (three seeds), D025."""

    def __init__(self):
        import importlib

        cfg = config.SCREEN
        scripts = str(REPO / "cyp/scripts")
        if scripts not in sys.path:
            sys.path.insert(0, scripts)
        import screen_predict as sp

        self.sp = sp
        if sp.sha256_file(cfg["script"]) != cfg["script_sha256"]:
            raise RuntimeError("screen_predict.py differs from the recorded hash.")
        for key in ("cyp_pins", "pxr_pins"):
            if sp.sha256_file(cfg[key]) != cfg[key + "_sha256"]:
                raise RuntimeError(f"{key} hash differs from the recorded hash.")
        sp._PATH_ROOT = str(cfg["path_root"])  # remap /scratch/user/mhuang8 to the local mirror
        cyp_pins, pxr_pins = sp.read_json(cfg["cyp_pins"]), sp.read_json(cfg["pxr_pins"])
        verified_cyp = sp.verify_hashed_files(cyp_pins["pinned_files"])
        stage_root = sp.resolve_pinned(pxr_pins["stage_root"])
        sp.verify_stage_files(stage_root, pxr_pins["stage_files"])
        checkpoints = sp.collect_checkpoint_records(cyp_pins, pxr_pins)
        if str(stage_root) not in sys.path:
            sys.path.insert(0, str(stage_root))
        import torch

        torch.set_num_threads(cfg["threads"])
        from pxr.scripts import pxr004_data as d
        from pxr.scripts import pxr004_train as t

        for module in (d, t):
            if stage_root.resolve() not in Path(module.__file__).resolve().parents:
                raise RuntimeError(f"Imported {module.__name__} is not from the staged package.")
        self.pxr_featurizer = d.make_featurizer()
        self.pxr_models = sp.load_pxr_models(pxr_pins, stage_root, (d, t),
                                             pxr_pins["smoke"]["scaler_tolerance_float32"])
        progress("screen: PXR stage-1 heads loaded")
        directory = str(Path(verified_cyp["screen_stage"]["path"]).parent)
        if directory != str(Path(verified_cyp["weighted_training"]["path"]).parent):
            raise RuntimeError("t121_screen_stage and t121_weighted_training must share a directory.")
        for entry in (directory,) + tuple(
            str(Path(verified_cyp[role]["path"]).parent) for role in verified_cyp if role.startswith("executor_")
        ):
            if entry not in sys.path:
                sys.path.insert(0, entry)
        weighted = importlib.import_module(Path(verified_cyp["weighted_training"]["path"]).stem)
        if Path(weighted.__file__).resolve() != Path(verified_cyp["weighted_training"]["path"]).resolve():
            raise RuntimeError("Imported t121_weighted_training is not the verified file.")
        self.cyp_model, self.task_names, _head = sp.load_cyp_model(cyp_pins, weighted)
        self.seeds = list(sp.PXR_SEEDS)
        self.meta = {
            "group": "screen", "cyp_enzymes": list(sp.CYP_ENZYMES), "pxr_seeds": self.seeds,
            "checkpoints": {k: v["sha256"] for k, v in checkpoints.items()},
            "script_sha256": cfg["script_sha256"],
            "units": "native log2fc",
        }

    def predict(self, smiles: list) -> dict:
        sp = self.sp
        pxr = {seed: sp.predict_in_batches(self.pxr_models[seed], smiles, self.pxr_featurizer,
                                           config.BATCH_SIZE, 3)[:, 0] for seed in self.seeds}
        cyp = sp.predict_in_batches(self.cyp_model, smiles, None, config.BATCH_SIZE, len(sp.CYP_ENZYMES))
        seeds = [[float(pxr[s][i]) for s in self.seeds] for i in range(len(smiles))]
        return {
            "cyp": cyp.tolist(), "cyp_enzymes": list(sp.CYP_ENZYMES),
            "pxr_seeds": seeds, "pxr_seed_ids": self.seeds,
            "pxr_mean": [sp.mean3(row) for row in seeds],
        }


ROLES = {"cyp_potency": CypPotency, "pxr_potency": PxrPotency, "screen": Screen}


def main(argv) -> int:
    if len(argv) != 2 or argv[1] not in ROLES:
        raise SystemExit(f"usage: worker.py {' | '.join(ROLES)}")
    started = time.time()
    try:
        engine = ROLES[argv[1]]()
    except Exception as exc:  # fail closed: report and exit, never serve an unchecked model
        emit({"event": "load_failed", "error": f"{type(exc).__name__}: {exc}"})
        traceback.print_exc()
        return 1
    engine.meta["load_seconds"] = round(time.time() - started, 1)
    emit({"event": "ready", "meta": engine.meta})
    for line in sys.stdin:
        line = line.strip()
        if not line:
            continue
        request = json.loads(line)
        try:
            t0 = time.time()
            result = engine.predict(request["smiles"])
            emit({"id": request["id"], "ok": True, "result": result, "seconds": round(time.time() - t0, 3)})
        except Exception as exc:
            traceback.print_exc()
            emit({"id": request["id"], "ok": False, "error": f"{type(exc).__name__}: {exc}"})
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv))
