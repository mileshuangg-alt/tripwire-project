"""Build the D036 qHTS package locally (controller side; runs no model code).

Same method as the D021 builder: start from the unchanged reference package
(t121_production_chain_20261117, SHA-256 pinned in t121_d021_build_package),
overlay exactly the files listed here from this checkout, keep every other
file's reference bytes.

Usage:
    python t121_d036_build_package.py --reference-tar T --repo R --output-dir OUT
OUT must not exist. Writes OUT/t121_d036_package_20261208/ and a .tar.gz beside it.
"""
from pathlib import Path
import argparse
import json
import shutil
import sys
import tarfile
import tempfile

sys.path.insert(0, str(Path(__file__).resolve().parent))
import t121_d021_build_package as d21  # noqa: E402
import t121_d036_layout as layout  # noqa: E402

PACKAGE_NAME = "t121_d036_package_20261208"
sha256_file = d21.sha256_file

# (repo-relative source, package-relative destination)
OVERLAY = [
    ("cyp/scripts/t121_screen_stage.py", "cyp/scripts/t121_screen_stage.py"),
    ("cyp/scripts/t121_weighted_training.py", "cyp/scripts/t121_weighted_training.py"),
    ("cyp/scripts/cyp002_config.py", "cyp/scripts/cyp002_config.py"),
    ("cyp/scripts/cyp002_model.py", "cyp/scripts/cyp002_model.py"),
    ("cyp/scripts/cyp002_train.py", "cyp/scripts/cyp002_train.py"),
    ("cyp/scripts/t121_production_cell.py", "cyp/scripts/t121_production_cell.py"),
    ("cyp/scripts/t121_screen_chain_run.py", "cyp/scripts/t121_screen_chain_run.py"),
    ("cyp/scripts/t121_descriptor_cache.py", "cyp/scripts/t121_descriptor_cache.py"),
    ("cyp/scripts/t121_chemeleon.py", "cyp/scripts/t121_chemeleon.py"),
    ("cyp/scripts/t121_screening_penalty.py", "cyp/scripts/t121_screening_penalty.py"),
    ("cyp/scripts/t121_plan_cells.py", "cyp/scripts/t121_plan_cells.py"),
    ("cyp/scripts/t121_cells.slurm", "cyp/scripts/t121_cells.slurm"),
    ("cyp/scripts/qhts_pretrain.py", "cyp/scripts/qhts_pretrain.py"),
    ("cyp/scripts/c0_qhts_cell.py", "cyp/scripts/c0_qhts_cell.py"),
    ("cyp/scripts/t121_d021_layout.py", "cyp/scripts/t121_d021_layout.py"),
    ("cyp/scripts/t121_d021_build_package.py", "cyp/scripts/t121_d021_build_package.py"),
    ("cyp/scripts/t121_d036_layout.py", "cyp/scripts/t121_d036_layout.py"),
    ("cyp/scripts/t121_d036_build_package.py", "cyp/scripts/t121_d036_build_package.py"),
    ("cyp/artifacts/d036_qhts/qhts_pretrain_config.json", "cyp/artifacts/d036_qhts/qhts_pretrain_config.json"),
    ("cyp/tests/test_t121_screen_chain_run.py", "cyp/tests/test_t121_screen_chain_run.py"),
    ("cyp/tests/test_qhts_pretrain.py", "cyp/tests/test_qhts_pretrain.py"),
    ("qualification/t121/d036_qhts_smoke_20261208/check.py", "qualification/t121/d036_qhts_smoke_20261208/check.py"),
    ("qualification/t121/d036_qhts_smoke_20261208/check.sbatch", "qualification/t121/d036_qhts_smoke_20261208/check.sbatch"),
]
SCOPE = (
    "D036 qHTS package (updated T121 and C0 with a qHTS stage-1 encoder).\n"
    "Built from the unchanged reference package t121_production_chain_20261117 plus the files\n"
    "listed in SHA256SUMS.txt; files not overlaid are the reference package's bytes. Datasets,\n"
    "split manifests, screening data, stage-1 encoders and environments are referenced by pinned\n"
    "path and SHA-256. No run or submission is authorized by this package; screening manifests\n"
    "are generated separately after the qualification check passes (t121_d036_layout.py manifests).\n"
)


def build(reference_tar, repo, output_dir):
    reference_tar, repo, output_dir = Path(reference_tar), Path(repo), Path(output_dir)
    if sha256_file(reference_tar) != d21.REFERENCE_TAR_SHA256:
        raise ValueError("Reference package archive does not match its pinned SHA-256.")
    if output_dir.exists():
        raise FileExistsError(f"Refusing to reuse {output_dir}")
    output_dir.mkdir(parents=True)
    with tempfile.TemporaryDirectory() as scratch:
        with tarfile.open(reference_tar) as archive:
            archive.extractall(scratch, filter="data")
        package = output_dir / PACKAGE_NAME
        shutil.copytree(Path(scratch) / d21.REFERENCE_NAME, package)
    for name in d21.DROP:
        target = package / name
        if target.is_dir():
            shutil.rmtree(target)
        elif target.exists():
            target.unlink()
    for source, destination in OVERLAY:
        src = repo / source
        if not src.is_file():
            raise FileNotFoundError(f"Overlay source missing: {source}")
        dst = package / destination
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst)
    (package / "smoke").mkdir()
    (package / "smoke" / "README.txt").write_text("Slurm output of the D036 qualification check goes here.\n")
    (package / "PACKAGE_SCOPE.txt").write_text(SCOPE)
    reference = layout.reference_manifest_checked(repo / "screen_manifest_v2.json")
    pins = layout.build_pins(package, reference)
    layout.write_new_json(package / "d036_pins.json", pins)
    lines = []
    for path in sorted(p for p in package.rglob("*") if p.is_file() and p.name != "SHA256SUMS.txt"):
        lines.append(f"{sha256_file(path)}  {path.relative_to(package).as_posix()}")
    (package / "SHA256SUMS.txt").write_text("\n".join(lines) + "\n")
    archive_path = output_dir / f"{PACKAGE_NAME}.tar.gz"
    with tarfile.open(archive_path, "w:gz") as archive:
        archive.add(package, arcname=PACKAGE_NAME)
    return package, archive_path, len(lines)


def main(argv=None):
    parser = argparse.ArgumentParser()
    parser.add_argument("--reference-tar", required=True)
    parser.add_argument("--repo", required=True)
    parser.add_argument("--output-dir", required=True)
    args = parser.parse_args(argv)
    package, archive, count = build(args.reference_tar, args.repo, args.output_dir)
    print(json.dumps({
        "package": str(package), "archive": str(archive),
        "archive_sha256": sha256_file(archive), "files_in_sums": count,
    }, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
