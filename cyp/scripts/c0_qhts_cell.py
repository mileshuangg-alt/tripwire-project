"""One C0 + qHTS pIC50 cell (D036 arm 4): the frozen D007 C0 cell fit with the stage-1 qHTS
encoder loaded before the fit. C0 has no screening stage.

Mirrors cyp007_cell_fit.run_production_cell (same STARTED / COMPLETED / INCOMPLETE protocol,
same result.json and provenance.json fields, same routing, prefit build and fit) so the existing
O150 collection reads these cells unchanged. The only difference is one step: after the frozen
prefit state is built, the qHTS encoder for this cell's seed is loaded into its message passing
(all weights stay trainable; the head is the freshly initialized C0 head; the optimizer and
schedule are the frozen C0 ones, built fresh by the executor's fit).

Nothing here has a default path or value. Training must be authorized explicitly. The scientific
helpers are injected through `ops` so the protocol is testable without Chemprop; load_ops() binds
the real ones.
"""
from pathlib import Path
from types import SimpleNamespace
import argparse
import json
import socket
import sys
import time

if str(Path(__file__).resolve().parent) not in sys.path:
    sys.path.insert(0, str(Path(__file__).resolve().parent))  # `python -I` omits the script dir


def load_ops():
    import pandas as pd
    import cyp007_cell_fit as fit
    from qhts_pretrain import apply_qhts_encoder
    import cyp007_infrastructure as infra

    return SimpleNamespace(
        read_csv=pd.read_csv,
        read_json=fit._read_json,
        write_json_atomic=fit._write_json_atomic,
        write_json_exclusive=fit._write_json_exclusive,
        sha256_file=fit._sha256_file,
        cell_paths=fit._cell_paths,
        route_fold=fit.route_d007_fold,
        build_prefit=fit.build_d007_prefit_state,
        fit_cell=fit.fit_d007_cell,
        apply_encoder=apply_qhts_encoder,
        config_from_trial=infra.config_from_trial,
    )


def run_c0_qhts_cell(
    *,
    run_root,
    trial_index,
    cell_index,
    dataset_path,
    original_split_path,
    split_manifest_root,
    qhts_encoders_by_seed,
    authorize_training=False,
    ops=None,
):
    """`qhts_encoders_by_seed`: {cell seed: loaded QhtsEncoder}. The cell uses the encoder of its own seed."""
    if authorize_training is not True:
        raise RuntimeError("C0+qHTS cell training is not authorized.")
    ops = load_ops() if ops is None else ops

    run_root = Path(run_root)
    trial_dir, cell_dir = ops.cell_paths(run_root, trial_index, cell_index)
    plan_path = cell_dir / "cell_plan.json"
    proposal_path = trial_dir / "proposal.json"
    result_path = cell_dir / "result.json"
    complete_path = cell_dir / "COMPLETED.json"
    started_path = cell_dir / "STARTED.json"
    incomplete_path = cell_dir / "INCOMPLETE.json"

    if complete_path.exists() and result_path.exists():
        return ops.read_json(result_path)
    if started_path.exists() and not complete_path.exists():
        raise RuntimeError("C0+qHTS cell has STARTED without COMPLETED; human adjudication required.")
    if result_path.exists() or complete_path.exists():
        raise RuntimeError("C0+qHTS cell has partial result evidence; refusing overwrite.")

    plan = ops.read_json(plan_path)
    proposal = ops.read_json(proposal_path)
    if plan["trial_index"] != trial_index or plan["cell_index"] != cell_index:
        raise RuntimeError("C0+qHTS cell identity does not match its frozen plan.")
    sampled_config = proposal.get("sampled_config")
    if not isinstance(sampled_config, dict):
        raise RuntimeError("C0 proposal is missing frozen sampled_config.")
    config_name = proposal.get("config_name")
    if config_name != "C0":
        raise RuntimeError(f"Expected the C0 proposal, found config_name={config_name!r}.")
    encoder = qhts_encoders_by_seed.get(plan["seed"])
    if encoder is None:
        raise RuntimeError(f"No qHTS encoder for cell seed {plan['seed']}.")
    if encoder.provenance["seed"] != plan["seed"] or encoder.provenance["arm"] != "c0":
        raise RuntimeError("qHTS encoder seed or arm does not match this cell.")

    split_manifest_path = Path(split_manifest_root) / f"rep_{plan['repetition']:02d}_fold_{plan['fold']:02d}.json"
    split_manifest = ops.read_json(split_manifest_path)
    if plan["seed"] not in tuple(split_manifest["training_seeds"]):
        raise RuntimeError("C0+qHTS cell seed is not in the frozen split manifest.")
    if split_manifest["repetition"] != plan["repetition"] or split_manifest["fold"] != plan["fold"]:
        raise RuntimeError("C0+qHTS split manifest does not match cell plan.")

    ops.write_json_exclusive(started_path, {
        "status": "started", "trial_index": trial_index, "cell_index": cell_index,
        "repetition": plan["repetition"], "fold": plan["fold"], "seed": plan["seed"],
        "hostname": socket.gethostname(), "started_time": time.time(),
        "split_manifest_path": str(split_manifest_path), "proposal_path": str(proposal_path),
        "arm": "c0_qhts_pretrain", "qhts_encoder_sha256": encoder.sha256,
    })
    try:
        routed = ops.route_fold(
            dataframe=ops.read_csv(dataset_path),
            original_split_dataframe=ops.read_csv(original_split_path),
            split_manifest=split_manifest,
            training_seed=plan["seed"],
        )
        prefit = ops.build_prefit(
            training_dataframe=routed["training_dataframe"],
            validation_dataframe=routed["validation_dataframe"],
            sampled_config=sampled_config,
            config_name=config_name,
            training_seed=plan["seed"],
        )
        config = prefit["config"]
        report = ops.apply_encoder(prefit["model"], encoder, config)
        fit = ops.fit_cell(prefit_state=prefit, checkpoint_dir=cell_dir / "fit")
        checkpoint_path = Path(fit["checkpoint_path"])
        best_validation = fit["best_validation"]
        result = {
            "trial_index": trial_index, "cell_index": cell_index, "repetition": plan["repetition"],
            "fold": plan["fold"], "seed": plan["seed"], "status": "completed",
            "macro_st_rae": best_validation["macro_st_rae"], "best_validation": best_validation,
            "checkpoint_path": str(checkpoint_path), "checkpoint_sha256": ops.sha256_file(checkpoint_path),
            "split_manifest_path": str(split_manifest_path),
            "split_manifest_sha256": ops.sha256_file(split_manifest_path),
            "proposal_path": str(proposal_path), "config_name": config_name,
        }
        provenance = {
            "result": result, "sampled_config": sampled_config,
            "epochs_completed": fit["epochs_completed"], "validation_history": fit["validation_history"],
            "dataset_path": str(dataset_path), "dataset_sha256": ops.sha256_file(dataset_path),
            "original_split_path": str(original_split_path),
            "original_split_sha256": ops.sha256_file(original_split_path),
            "qhts_encoder": report, "arm": "c0_qhts_pretrain",
        }
        ops.write_json_atomic(cell_dir / "provenance.json", provenance)
        ops.write_json_exclusive(result_path, result)
        ops.write_json_exclusive(complete_path, {
            "status": "completed", "result_sha256": ops.sha256_file(result_path),
            "provenance_sha256": ops.sha256_file(cell_dir / "provenance.json"),
        })
        return result
    except BaseException as exc:
        if not incomplete_path.exists():
            ops.write_json_atomic(incomplete_path, {
                "status": "incomplete", "exception_type": type(exc).__name__, "exception": str(exc),
                "requires_human_adjudication": True,
            })
        raise


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--run-root", required=True)
    parser.add_argument("--trial-index", required=True, type=int)
    parser.add_argument("--cell-index", required=True, type=int)
    parser.add_argument("--dataset", required=True)
    parser.add_argument("--original-split", required=True)
    parser.add_argument("--split-manifest-root", required=True)
    parser.add_argument("--executor-source-dir", required=True)
    parser.add_argument("--encoders", required=True,
                        help="JSON file: {cell_seed: {path, sha256}}")
    parser.add_argument("--authorize-training", action="store_true")
    args = parser.parse_args(argv)
    sys.path.insert(0, str(Path(args.executor_source_dir)))
    from qhts_pretrain import QhtsEncoder

    spec = json.loads(Path(args.encoders).read_text())
    encoders = {int(seed): QhtsEncoder.load(v["path"], expected_sha256=v["sha256"]) for seed, v in spec.items()}
    result = run_c0_qhts_cell(
        run_root=args.run_root, trial_index=args.trial_index, cell_index=args.cell_index,
        dataset_path=args.dataset, original_split_path=args.original_split,
        split_manifest_root=args.split_manifest_root, qhts_encoders_by_seed=encoders,
        authorize_training=args.authorize_training,
    )
    print(json.dumps({"status": result["status"], "macro_st_rae": result["macro_st_rae"]}))


if __name__ == "__main__":
    main()
