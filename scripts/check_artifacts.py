"""Read-only check that the files listed in configs/model_artifacts.json are present and unchanged.

    python scripts/check_artifacts.py [--models DIR] [--group NAME ...] [--skip-hashes]
    python scripts/check_artifacts.py --list models|repo [--group NAME ...]

Groups: cyp_potency, pxr_potency, screen (the three GUI model groups) and tests (extra test inputs).
The default is the three GUI groups. --list prints relative paths for packaging with tar -T.
Exit status 0 means every selected file and link passed. Nothing is created, changed or regenerated.
"""
import argparse
import hashlib
import json
import os
import sys
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
MANIFEST = REPO / "configs/model_artifacts.json"
GUI_GROUPS = ("cyp_potency", "pxr_potency", "screen")
GROUPS = GUI_GROUPS + ("tests",)


def default_models() -> Path:
    return Path(os.environ.get("TRIPWIRE_MODELS") or Path.home() / "tripwire_models").expanduser().resolve()


def sha256_file(path: Path) -> str:
    digest = hashlib.sha256()
    with open(path, "rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_manifest(path: Path = MANIFEST) -> dict:
    return json.loads(path.read_text())


def check(manifest: dict, models: Path, repo: Path, groups, hashes: bool = True) -> list:
    """Return one message per problem (empty list: everything selected passed)."""
    roots = {"models": models, "repo": repo}
    expected = {(entry["root"], entry["path"]): entry for entry in manifest["files"]}
    problems = []
    for entry in manifest["files"]:
        if entry["group"] not in groups:
            continue
        path = roots[entry["root"]] / entry["path"]
        if not path.is_file():
            problems.append(f"MISSING  {path}")
        elif path.stat().st_size != entry["bytes"]:
            problems.append(f"SIZE     {path}")
        elif hashes and sha256_file(path) != entry["sha256"]:
            problems.append(f"HASH     {path}")
    for link in manifest["links"]:
        if link["group"] not in groups:
            continue
        path = models / link["link"]
        target = roots[link["root"]] / link["target"]
        if not path.exists():
            problems.append(f"NO LINK  {path} (run scripts/link_model_mirror.py)")
        elif not target.exists():
            problems.append(f"MISSING  {target}")
        elif path.resolve() != target.resolve():
            # A link to another copy is accepted only if its content is the recorded content.
            entry = expected.get((link["root"], link["target"]))
            if entry is None or not path.is_file() or sha256_file(path) != entry["sha256"]:
                problems.append(f"LINK     {path} does not resolve to {target}")
    return problems


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--models", type=Path, default=None, help="model folder (default: $TRIPWIRE_MODELS or ~/tripwire_models)")
    parser.add_argument("--group", action="append", choices=GROUPS, help="repeatable; default: the GUI groups")
    parser.add_argument("--skip-hashes", action="store_true", help="check presence and size only")
    parser.add_argument("--list", choices=("models", "repo"), help="print the selected relative paths and exit")
    args = parser.parse_args(argv)
    groups = tuple(args.group or GUI_GROUPS)
    manifest = load_manifest()
    if args.list:
        paths = sorted({e["path"] for e in manifest["files"] if e["root"] == args.list and e["group"] in groups})
        print("\n".join(paths))
        return 0
    models = args.models.expanduser().resolve() if args.models else default_models()
    problems = check(manifest, models, REPO, groups, hashes=not args.skip_hashes)
    for line in problems:
        print(line)
    n_files = sum(e["group"] in groups for e in manifest["files"])
    n_links = sum(e["group"] in groups for e in manifest["links"])
    mode = "presence and size" if args.skip_hashes else "presence, size and SHA-256"
    print(f"models folder: {models}")
    print(f"{n_files} files ({mode}) and {n_links} links checked; {len(problems)} problem(s).")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
