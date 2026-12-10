"""D036 launch layout, arm 2 (updated T121 + qHTS stage-1 encoder): three screening runs and three
150-cell arrays. Controller side only; runs no model code. Nothing has a default: every output
directory must be new. Same method as the D022 layout, with the qHTS encoder in place of CheMeleon.

The arm-1 comparators r_s1..r_s3 already exist (D021) and are read, never regenerated. Stage-1
encoders were produced by the D036 stage-1 jobs 3477817 (updated-T121 architecture).

Run roots (CoreHPC): t121_d036_q_s{N}_{screen,cells}_run, N = 1..3.

Variants (--variant, default bce, which is the layout above and unchanged): "tobit" is the deferred
censored-regression (Tobit) arm on the same package. Its run roots are
t121_d036_tobit_s{N}_{screen,cells}_run and its stage-1 encoders are read from
d036_tobit_t121_stage1_20261208/out/t121_s{seed}/ (D036 design choices of 2026-12-08).

Subcommands:
    pins       build d036_pins.json from a local package tree (run by the builder)
    manifests  write the three screening manifests and cell-array environments; evidence is the
               qHTS smoke result's SHA-256; the three encoder hashes are explicit arguments.
"""
from pathlib import Path
import argparse
import json
import re
import shlex
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t121_d021_layout as base  # noqa: E402

STAGING = base.STAGING
R_PACKAGE = base.R_PACKAGE
Q_PACKAGE = f"{STAGING}/t121_d036_package_20261208"
SEEDS = base.SEEDS
STAGE1_OUT = f"{STAGING}/d036_stage1_20261208/out"
VARIANTS = {
    "bce": {"run_prefix": "t121_d036_q_s", "stage1_out": STAGE1_OUT},
    "tobit": {"run_prefix": "t121_d036_tobit_s", "stage1_out": f"{STAGING}/d036_tobit_t121_stage1_20261208/out"},
}

Q_EDITED_ROLES = {
    "screen_stage": "cyp/scripts/t121_screen_stage.py",
    "weighted_training": "cyp/scripts/t121_weighted_training.py",
    "cyp002_config": "cyp/scripts/cyp002_config.py",
    "cyp002_model": "cyp/scripts/cyp002_model.py",
    "cyp002_train": "cyp/scripts/cyp002_train.py",
    "production_cell": "cyp/scripts/t121_production_cell.py",
    "screen_chain_run": "cyp/scripts/t121_screen_chain_run.py",
    "descriptor_cache_module": "cyp/scripts/t121_descriptor_cache.py",
    "chemeleon_module": "cyp/scripts/t121_chemeleon.py",
    "qhts_module": "cyp/scripts/qhts_pretrain.py",
    "qhts_config": "cyp/artifacts/d036_qhts/qhts_pretrain_config.json",
}
SMOKE_CHECK_REL = "qualification/t121/d036_qhts_smoke_20261208/check.py"
sha256_file = base.sha256_file
write_new_json = base.write_new_json
reference_manifest_checked = base.reference_manifest_checked
HEX64 = re.compile(r"[0-9a-f]{64}")


def seed_for(replicate):
    return SEEDS[replicate - 1]


def variant_spec(variant):
    if variant not in VARIANTS:
        raise ValueError(f"Unknown layout variant: {variant!r}")
    return VARIANTS[variant]


def run_name(replicate, variant="bce"):
    return f"{variant_spec(variant)['run_prefix']}{replicate}"


def screen_run_dir(replicate, variant="bce"):
    return f"{STAGING}/{run_name(replicate, variant)}_screen_run"


def cells_run_dir(replicate, variant="bce"):
    return f"{STAGING}/{run_name(replicate, variant)}_cells_run"


def encoder_path(replicate, variant="bce"):
    return f"{variant_spec(variant)['stage1_out']}/t121_s{seed_for(replicate)}/qhts_encoder.pt"


def build_pins(package_dir, reference_manifest):
    """d036_pins.json: the reference manifest's pins with this package's paths and hashes, plus the
    qHTS module and frozen config. Paths in the output are CoreHPC paths."""
    package_dir = Path(package_dir)
    pinned = {}
    for role, entry in reference_manifest["pinned_files"].items():
        path = entry["path"]
        if path.startswith(R_PACKAGE + "/"):
            relative = path[len(R_PACKAGE) + 1:]
            local = package_dir / relative
            if not local.is_file():
                raise FileNotFoundError(f"Reference-pinned file missing from the package: {relative}")
            pinned[role] = {"path": f"{Q_PACKAGE}/{relative}", "sha256": sha256_file(local)}
        else:
            pinned[role] = dict(entry)  # external input (screening data), same file
    for role, relative in Q_EDITED_ROLES.items():
        local = package_dir / relative
        if not local.is_file():
            raise FileNotFoundError(f"Package file missing: {relative}")
        pinned[role] = {"path": f"{Q_PACKAGE}/{relative}", "sha256": sha256_file(local)}
    config = json.loads((package_dir / Q_EDITED_ROLES["qhts_config"]).read_text())
    if config["status"] != "frozen_at_GO_20261208":
        raise ValueError("The qHTS config in the package is not the frozen file.")
    return {
        "package_root": Q_PACKAGE,
        "pinned_files": dict(sorted(pinned.items())),
        "screen_inputs": dict(reference_manifest["screen_inputs"]),
        "proposal_path": pinned["proposal"]["path"],
        "executor_source_sha256": pinned["executor_cell_fit"]["sha256"],
        "smoke_check": {
            "result_path": f"{Q_PACKAGE}/results/d036_qhts_smoke/result.json",
            "check_py_sha256": sha256_file(package_dir / SMOKE_CHECK_REL),
        },
    }


def smoke_evidence(pins, result_sha256):
    """Qualification evidence: the qHTS smoke result, bound to the check script, the frozen config and
    the exact deployed modules it names."""
    if not (isinstance(result_sha256, str) and HEX64.fullmatch(result_sha256)):
        raise ValueError("result_sha256 must be a lowercase SHA-256 hex digest.")
    files = pins["pinned_files"]
    return [{
        "path": pins["smoke_check"]["result_path"],
        "sha256": result_sha256,
        "bound_fields": {
            "check_py_sha256": pins["smoke_check"]["check_py_sha256"],
            "qhts_config_sha256": files["qhts_config"]["sha256"],
            "qhts_module_sha256": files["qhts_module"]["sha256"],
            "screen_stage_sha256": files["screen_stage"]["sha256"],
            "weighted_training_sha256": files["weighted_training"]["sha256"],
        },
    }]


def screen_manifest(pins, evidence, replicate, encoder_sha256, variant="bce"):
    if replicate not in (1, 2, 3):
        raise ValueError("qHTS arm 2 has screening replicates 1 to 3.")
    if not (isinstance(encoder_sha256, str) and HEX64.fullmatch(encoder_sha256)):
        raise ValueError("encoder_sha256 must be a lowercase SHA-256 hex digest.")
    if not isinstance(evidence, list) or not evidence:
        raise ValueError("Evidence must be a non-empty list of PASS checks.")
    pinned = json.loads(json.dumps(pins["pinned_files"]))
    pinned["qhts_encoder"] = {"path": encoder_path(replicate, variant), "sha256": encoder_sha256}
    return {
        "output_dir": screen_run_dir(replicate, variant),
        "training_seed": seed_for(replicate),
        "proposal_path": pins["proposal_path"],
        "pinned_files": pinned,
        "screen_inputs": dict(pins["screen_inputs"]),
        "qhts_encoder": {"path": encoder_path(replicate, variant), "sha256": encoder_sha256},
        "evidence": evidence,
    }


def cell_environment(replicate, pins, variant="bce"):
    """Variables for t121_cells.slurm, except SCREEN_SELECTION_SHA256 (known only after the screening
    run). The arm-2 cells take the screening checkpoint only; no qHTS argument is passed to them."""
    return {
        "PACKAGE_ROOT": Q_PACKAGE,
        "T121_ENV": base.T121_ENV,
        "CELL_RUN_ROOT": cells_run_dir(replicate, variant),
        "SCREEN_SELECTION": f"{screen_run_dir(replicate, variant)}/selected_screen_record.json",
        "EXECUTOR_SOURCE_SHA256": base.EXECUTOR_CELL_FIT_SHA256,
        "DATASET": f"{base.PROJECT_ROOT}/cyp/data/cyp-challenge-TRAIN_inhibition.csv",
        "ORIGINAL_SPLIT": f"{base.PROJECT_ROOT}/cyp/artifacts/cyp_baseline/molecule_split_assignments.csv",
        "SPLIT_MANIFEST_ROOT": f"{base.PROJECT_ROOT}/cyp/artifacts/cyp_007/split_manifests",
        "SCREEN_PROPOSAL": f"{Q_PACKAGE}/inputs/trial_121_proposal.json",
        "SCREEN_CSV": pins["screen_inputs"]["screen_path"],
        "SCREEN_IDENTITY": pins["screen_inputs"]["identity_path"],
        "SCREEN_SIMILARITY": pins["screen_inputs"]["similarity_path"],
        "SCREEN_CONTRACT": pins["screen_inputs"]["contract_path"],
    }


def shell_exports(environment):
    return "".join(f"export {key}={shlex.quote(value)}\n" for key, value in sorted(environment.items()))


def cell_environment_with_selection(replicate, pins, screen_selection_sha256, helpers_sha256, variant="bce"):
    """cell_environment plus the hashes known after the screening run and the two the cell planner
    needs (the proposal and the pinned production helpers)."""
    for name, value in (("screen_selection_sha256", screen_selection_sha256), ("helpers_sha256", helpers_sha256)):
        if not (isinstance(value, str) and HEX64.fullmatch(value)):
            raise ValueError(f"{name} must be a lowercase SHA-256 hex digest.")
    environment = cell_environment(replicate, pins, variant)
    environment["SCREEN_SELECTION_SHA256"] = screen_selection_sha256
    environment["PROPOSAL_SHA256"] = pins["pinned_files"]["proposal"]["sha256"]
    environment["HELPERS_SHA256"] = helpers_sha256
    return environment


def main(argv=None):
    parser = argparse.ArgumentParser()
    sub = parser.add_subparsers(dest="command", required=True)
    pins = sub.add_parser("pins")
    pins.add_argument("--package-dir", required=True, type=Path)
    pins.add_argument("--reference-manifest", required=True, type=Path)
    pins.add_argument("--output", required=True, type=Path)
    manifests = sub.add_parser("manifests")
    manifests.add_argument("--pins", required=True, type=Path)
    manifests.add_argument("--smoke-result-sha256", required=True)
    manifests.add_argument("--encoder-sha256", required=True, nargs=3, metavar=("S1", "S2", "S3"))
    manifests.add_argument("--output-dir", required=True, type=Path)
    manifests.add_argument("--variant", choices=sorted(VARIANTS), default="bce")
    cells = sub.add_parser("cells")
    cells.add_argument("--pins", required=True, type=Path)
    cells.add_argument("--package-dir", required=True, type=Path)
    cells.add_argument("--screen-selection-sha256", required=True, nargs=3, metavar=("S1", "S2", "S3"))
    cells.add_argument("--output-dir", required=True, type=Path)
    cells.add_argument("--variant", choices=sorted(VARIANTS), default="bce")
    args = parser.parse_args(argv)

    if args.command == "cells":
        pins_data = json.loads(args.pins.read_text())
        helpers = sha256_file(args.package_dir / "executor_source/cyp007_production_helpers.py")
        args.output_dir.mkdir(parents=True)
        for replicate, selection_sha in zip((1, 2, 3), args.screen_selection_sha256):
            environment = cell_environment_with_selection(replicate, pins_data, selection_sha, helpers, args.variant)
            name = run_name(replicate, args.variant)
            write_new_json(args.output_dir / f"cells_env_{name}.json", environment)
            with (args.output_dir / f"cells_env_{name}.sh").open("x") as handle:
                handle.write(shell_exports(environment))
            print("wrote", name)
        return 0
    if args.command == "pins":
        reference = reference_manifest_checked(args.reference_manifest)
        write_new_json(args.output, build_pins(args.package_dir, reference))
        return 0
    pins_data = json.loads(args.pins.read_text())
    evidence = smoke_evidence(pins_data, args.smoke_result_sha256)
    args.output_dir.mkdir(parents=True)
    for replicate, encoder_sha in zip((1, 2, 3), args.encoder_sha256):
        name = run_name(replicate, args.variant)
        write_new_json(args.output_dir / f"screen_manifest_{name}.json",
                       screen_manifest(pins_data, evidence, replicate, encoder_sha, args.variant))
        write_new_json(args.output_dir / f"cells_env_{name}.json", cell_environment(replicate, pins_data, args.variant))
        print("wrote", name)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
