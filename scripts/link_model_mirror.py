"""Create the symlinks the model folder needs, as listed in configs/model_artifacts.json.

    python scripts/link_model_mirror.py [--models DIR] [--dry-run]

Run after unpacking the model files. Links that point inside the model folder are relative; links into
this repository are absolute, so run it again if the repository moves (remove the old links first).
Only symlinks and their parent folders are created. An existing path that already resolves to the right
content is left alone; anything else stops the script before any link is made. No model content is
created or copied.
"""
import argparse
import os
import sys
from pathlib import Path

from check_artifacts import REPO, default_models, load_manifest, sha256_file


def plan_links(manifest: dict, models: Path, repo: Path):
    """Return (links to create as (path, link text), problems)."""
    roots = {"models": models, "repo": repo}
    hashes = {(e["root"], e["path"]): e["sha256"] for e in manifest["files"]}
    create, problems = [], []
    for link in manifest["links"]:
        path = models / link["link"]
        target = roots[link["root"]] / link["target"]
        if not target.exists():
            problems.append(f"missing link target: {target}")
        elif os.path.lexists(path):
            same = path.exists() and path.resolve() == target.resolve()
            recorded = hashes.get((link["root"], link["target"]))
            if not same and not (recorded and path.is_file() and sha256_file(path) == recorded):
                problems.append(f"already exists and differs, not overwriting: {path}")
        else:
            text = os.path.relpath(target, path.parent) if link["root"] == "models" else str(target)
            create.append((path, text))
    return create, problems


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--models", type=Path, default=None, help="model folder (default: $TRIPWIRE_MODELS or ~/tripwire_models)")
    parser.add_argument("--dry-run", action="store_true", help="show what would be created")
    args = parser.parse_args(argv)
    models = args.models.expanduser().resolve() if args.models else default_models()
    if not models.is_dir():
        print(f"model folder not found: {models}")
        return 1
    create, problems = plan_links(load_manifest(), models, REPO)
    if problems:
        print("\n".join(problems))
        print(f"{len(problems)} problem(s); no links were created.")
        return 1
    for path, text in create:
        if args.dry_run:
            print(f"{path} -> {text}")
            continue
        path.parent.mkdir(parents=True, exist_ok=True)
        os.symlink(text, path)
    print(f"{'would create' if args.dry_run else 'created'} {len(create)} link(s) in {models}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
