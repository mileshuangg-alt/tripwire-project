"""Offline smoke test of pkasolver-lite (the 25-model no-Epik ensemble shipped in mayrf/pkasolver) for the optional
pKa column of the PPB head (Tripwire-CYP-016). No PPB model is fitted; no sealed file is read; no structure from the
frozen sets is used here, only public reference molecules.

What the test decides:
  1. The pinned source tree and its bundled weights are byte-identical to the recorded tree digest.
  2. A known acid yields acidic sites only, a known base yields a basic site in the right range, toluene yields a
     genuine "no ionizable site" result, and an unparseable SMILES yields a failure that is a different outcome from
     "no site". Probe molecules (glycine, tetramethylammonium, sodium chloride, pyridine) are reported, not scored.
  3. No network is used (the run is meant to sit under a sandbox that denies it; the script also records whether an
     outbound connection is possible).

Pin: github.com/mayrf/pkasolver tag v0.3 (2022-03-25), commit 3ce0304fcedba64eccaafc35e7df49b8bc9d3ece, MIT.
The pinned commit predates `main`'s API: QueryModel() takes no arguments and always loads 25 models, and the
protonation reference state is Dimorphite pH 7.0, so a 7.4 quantity is derived here from per-site pKas
(Henderson-Hasselbalch, independent sites).

Site direction is not labelled by pkasolver. It is derived from the formal charge of the reaction-center atom in the
protonated species: positive means the site is a basic centre (pKa of its conjugate acid), otherwise an acidic centre.

Compatibility layer (decision: "Approve B"). The shipped weights were saved with torch-geometric 2.0.1, whose GIN
network is Sequential(Linear, BatchNorm1d, ReLU, Linear) in each convolution and a final Linear; PyG 2.8.1 builds a
different layout, so the pinned code cannot load them. The harness replaces `pkasolver.ml_architecture.GINpKa` with an
equivalent network (the pinned source is not edited) and then must reproduce the package's own regression values to
np.isclose tolerance (rtol 1e-5, atol 1e-8) before any molecule counts. Two forward variants of the 2.0.1 base class
are declared in advance: "break_last" (no activation after the last convolution) and "act_all" (activation after every
convolution). The variant that reproduces ALL anchors is used; a variant that reproduces only some is rejected; if
neither reproduces all, the run stops with no molecule scored. Dropout is inactive in evaluation mode.

Numpy compatibility (decision: "Approve fix"). The pinned QueryModel.predict_pka_value applies float() to a 1-element
1-D array, which numpy 2.5 no longer allows (deprecated since 1.25). The harness installs `predict_pka_value_compat`
over that method; it averages and takes the standard deviation of the same 25 per-model values and extracts the
scalars with .item(), so the numbers are identical to what the pinned line computes.

Outcome classes per molecule: "sites" (>=1 site), "no_site" (empty result, the library's own message), "failure"
(parse failure, exception, or a non-list result). A failure is never counted as "no_site".
"""
from __future__ import annotations

import argparse
import contextlib
import hashlib
import io
import json
import os
import socket
import sys
import tempfile
import time
import types
from pathlib import Path

PIN = {"repo": "https://github.com/mayrf/pkasolver", "tag": "v0.3",
       "commit": "3ce0304fcedba64eccaafc35e7df49b8bc9d3ece",
       "archive_sha256": "0450ad0679ee267801a7e552baaa833606ef1a547cadfe0e16d7b48b2997bafe",
       "archive_bytes": 99449232,
       "package_tree_sha256": "a193ac6c57797f24b29e22e740eb69a1ea49b40cf2423e303bc60f2bdc1c28b0"}
REF_PH = 7.4
PH_RANGE_NOTE = "pkasolver enumerates sites between pH 0.5 and 13.5; sites outside are not reported"

# (name, smiles, role). Roles drive pass/fail only for acid, base, no_site and bad.
MOLECULES = [("benzoic acid", "OC(=O)c1ccccc1", "acid"),
             ("propranolol", "CC(C)NCC(O)COc1cccc2ccccc12", "base"),
             ("toluene", "Cc1ccccc1", "no_site"),
             ("unparseable", "this is not a smiles", "bad"),
             ("glycine", "NCC(=O)O", "probe"),
             ("tetramethylammonium", "C[N+](C)(C)C", "probe"),
             ("sodium chloride", "[Na+].[Cl-]", "probe"),
             ("pyridine", "c1ccncc1", "probe")]
ACID_RANGE = (3.0, 5.5)      # benzoic acid, literature about 4.2
BASE_RANGE = (8.0, 10.5)     # propranolol amine, literature about 9.5


GIN_VARIANTS = ("break_last", "act_all")
NATIVE_VARIANT = "native"   # --native-stack: the pinned code and its own GINpKa, no compatibility layer, no patch
RTOL, ATOL = 1e-5, 1e-8

# Anchors copied from the package's own tests (pkasolver/tests/test_query.py at the pinned commit).
# (name, protonated, deprotonated, reaction-centre index or "auto", expected pKa)
RAW_ANCHORS = [
    ("bis-quinolinium amine", "Nc1cc[n+](Cc2cccc(-c3cccc(C[n+]4ccc([NH3+])c5ccccc54)c3)c2)c2ccccc12",
     "Nc1cc[n+](Cc2cccc(-c3cccc(C[n+]4ccc(N)c5ccccc54)c3)c2)c2ccccc12", 21, 1.7956476402282715),
    ("bis-quinolinium amide", "Nc1cc[n+](Cc2cccc(-c3cccc(C[n+]4ccc(N)c5ccccc54)c3)c2)c2ccccc12",
     "[NH-]c1cc[n+](Cc2cccc(-c3cccc(C[n+]4ccc(N)c5ccccc54)c3)c2)c2ccccc12", 0, 11.906086196899414),
    ("acetic acid", "CC(=O)O", "CC(=O)[O-]", "auto", 4.618539295196533),
    ("pyridine", "c1cc[nH+]cc1", "c1ccncc1", "auto", 5.217108573913574),
    ("piperidine", "C1CC[NH2+]CC1", "C1CCNCC1", "auto", 11.142233619689941)]
# Full-pipeline anchors (default path): (name, input smiles, [(protonated, deprotonated, pka, pka_stddev, centres)])
PIPE_ANCHORS = [
    ("piperidine", "C1CCNCC1", [("C1CC[NH2+]CC1", "C1CCNCC1", 11.142233428955079, None, (3,))]),
    ("acetic acid anion", "CC(=O)[O-]", [("CC(=O)O", "CC(=O)[O-]", 4.618539333343506, 0.19455726845025095, (3,))]),
    ("fumaric acid", "O=C(O)/C=C/C(=O)O",
     [("O=C(O)/C=C/C(=O)O", "O=C([O-])/C=C/C(=O)O", 3.4965454959869384, 0.2759701082882589, (2, 7)),
      ("O=C([O-])/C=C/C(=O)O", "O=C([O-])/C=C/C(=O)[O-]", 4.7557164001464844, 0.1737669293869924, (2, 7))])]


def close(a, b, rtol=RTOL, atol=ATOL) -> bool:
    return abs(a - b) <= atol + rtol * abs(b)


def ensemble_stats(consensus_r) -> tuple:
    """(mean, population standard deviation) over models for a batch of exactly one structure, as plain floats.
    Same arithmetic as the pinned np.average / np.std over axis 0; the size-1 requirement is made explicit."""
    import numpy as np

    arr = np.asarray(consensus_r, dtype=np.float64)
    if arr.ndim != 2 or arr.shape[1] != 1 or arr.shape[0] < 1:
        raise SmokeStop(f"expected one value per model for one structure, got shape {arr.shape}")
    return float(np.average(arr, axis=0).item()), float(np.std(arr, axis=0).item())


def predict_pka_value_compat(self, loader, device=None) -> list:
    """Replacement for QueryModel.predict_pka_value: the pinned method with scalar extraction made numpy-2.5 safe."""
    if device is None:
        from pkasolver.constants import DEVICE as device
    results = []
    assert len(loader) == 1
    for data in loader:
        data.to(device=device)
        consensus_r = []
        for model in self.models:
            y_pred = model(x_p=data.x_p, x_d=data.x_d, edge_attr_p=data.edge_attr_p, edge_attr_d=data.edge_attr_d,
                           data=data).reshape(-1).detach()
            consensus_r.append(y_pred.tolist())
        results.extend(ensemble_stats(consensus_r))
    return results


def make_compat_gin(variant: str):
    """A drop-in for pkasolver.ml_architecture.GINpKa with the torch-geometric 2.0.1 layer layout."""
    if variant not in GIN_VARIANTS:
        raise SmokeStop(f"unknown GIN variant {variant!r}")
    import torch
    import torch.nn.functional as F
    from torch.nn import BatchNorm1d, Linear, ModuleList, ReLU, Sequential
    from torch_geometric.nn import GINConv

    class CompatGIN(torch.nn.Module):
        def __init__(self, in_channels, hidden_channels, num_layers, out_channels, dropout):
            super().__init__()
            self.dropout = dropout
            self.variant = variant
            self.convs = ModuleList()
            for i in range(num_layers):
                inc = in_channels if i == 0 else hidden_channels
                mlp = Sequential(Linear(inc, hidden_channels), BatchNorm1d(hidden_channels), ReLU(),
                                 Linear(hidden_channels, hidden_channels))
                self.convs.append(GINConv(mlp))
            self.lin = Linear(hidden_channels, out_channels)

        def forward(self, x, edge_index):
            n = len(self.convs)
            for i, conv in enumerate(self.convs):
                x = conv(x, edge_index)
                if i == n - 1 and self.variant == "break_last":
                    break
                x = F.relu(x)
                x = F.dropout(x, p=self.dropout, training=self.training)
            return self.lin(x)

        @staticmethod
        def _return_lin(input_dim, nr_of_lin_layers, embeding_size):
            lins = [Linear(input_dim, embeding_size)]
            for _ in range(2, nr_of_lin_layers):
                lins.append(Linear(embeding_size, embeding_size))
            lins.append(Linear(embeding_size, embeding_size))
            return ModuleList(lins)

    return CompatGIN


def raw_anchor_rows(model) -> list:
    """Recompute the package's five raw predictions with the given QueryModel."""
    from pkasolver.constants import EDGE_FEATURES, NODE_FEATURES
    from pkasolver.data import make_features_dicts, mol_to_paired_mol_data
    from pkasolver.ml import dataset_to_dataloader
    from pkasolver.query import _get_ionization_indices
    from rdkit import Chem

    nf = ["element", "formal_charge", "hybridization", "total_num_Hs", "aromatic_tag", "total_valence",
          "total_degree", "is_in_ring", "reaction_center", "smarts"]
    ef = ["bond_type", "is_conjugated", "rotatable"]
    sel_n, sel_e = make_features_dicts(NODE_FEATURES, nf), make_features_dicts(EDGE_FEATURES, ef)
    rows = []
    for name, prot_s, deprot_s, idx, expected in RAW_ANCHORS:
        prot, deprot = Chem.MolFromSmiles(prot_s), Chem.MolFromSmiles(deprot_s)
        if idx == "auto":
            idx = _get_ionization_indices([deprot, prot], prot)[0]
        m = mol_to_paired_mol_data(prot, deprot, idx, sel_n, sel_e)
        got = float(model.predict_pka_value(dataset_to_dataloader([m], 1, shuffle=False))[0])
        rows.append({"anchor": name, "expected": expected, "got": got, "abs_diff": abs(got - expected),
                     "pass": close(got, expected)})
    return rows


def pipeline_anchor_rows(model, calc) -> list:
    """The package's full-pipeline regression values (default path), each molecule in its own empty directory."""
    from rdkit import Chem

    rows = []
    for name, smi, states in PIPE_ANCHORS:
        cwd, buf = os.getcwd(), io.StringIO()
        with tempfile.TemporaryDirectory() as tmp:
            os.chdir(tmp)
            try:
                with contextlib.redirect_stdout(buf):
                    got = calc(Chem.MolFromSmiles(smi), query_model=model)
            finally:
                os.chdir(cwd)
        ok = isinstance(got, list) and len(got) == len(states)
        detail = []
        if ok:
            for g, (prot, deprot, pka, sd, centres) in zip(got, states):
                this = (Chem.MolToSmiles(g.protonated_mol) == prot and Chem.MolToSmiles(g.deprotonated_mol) == deprot
                        and close(float(g.pka), pka) and (sd is None or close(float(g.pka_stddev), sd))
                        and int(g.reaction_center_idx) in centres)
                detail.append({"pka": float(g.pka), "expected_pka": pka, "pka_stddev": float(g.pka_stddev),
                               "expected_stddev": sd, "pass": bool(this)})
                ok = ok and this
        rows.append({"anchor": name, "n_states": len(got) if isinstance(got, list) else None,
                     "expected_n_states": len(states), "states": detail, "pass": bool(ok)})
    return rows


def variants_for(native: bool) -> tuple:
    """The declared variants for a run: the single unmodified 'native' variant, or the two compatibility variants."""
    return (NATIVE_VARIANT,) if native else GIN_VARIANTS


def pick_variant(build_model, calc, variants=GIN_VARIANTS) -> dict:
    """Try the declared variants in order; return the first that reproduces every anchor, with all evidence."""
    evidence = []
    for variant in variants:
        model = build_model(variant)
        raw = raw_anchor_rows(model)
        entry = {"variant": variant, "raw": raw, "raw_pass": all(r["pass"] for r in raw), "pipeline": None,
                 "pipeline_pass": None}
        if entry["raw_pass"]:
            entry["pipeline"] = pipeline_anchor_rows(model, calc)
            entry["pipeline_pass"] = all(r["pass"] for r in entry["pipeline"])
        evidence.append(entry)
        if entry["raw_pass"] and entry["pipeline_pass"]:
            return {"variant": variant, "model": model, "evidence": evidence}
    return {"variant": None, "model": None, "evidence": evidence}


class SmokeStop(RuntimeError):
    pass


def package_tree_digest(package_dir) -> str:
    """SHA-256 over 'sha256  relative/path' lines for every file under the package directory (sorted by path)."""
    root = Path(package_dir)
    lines = []
    for p in sorted(q for q in root.rglob("*") if q.is_file() and "__pycache__" not in q.parts):
        h = hashlib.sha256(p.read_bytes()).hexdigest()
        lines.append(f"{h}  {p.relative_to(root).as_posix()}\n")
    return hashlib.sha256("".join(lines).encode()).hexdigest()


def classify_site(protonated_mol, reaction_center_idx: int) -> str:
    """'base' when the reaction centre carries a positive formal charge in the protonated species, else 'acid'."""
    return "base" if protonated_mol.GetAtomWithIdx(int(reaction_center_idx)).GetFormalCharge() > 0 else "acid"


def site_record(state) -> dict:
    return {"kind": classify_site(state.protonated_mol, state.reaction_center_idx), "pka": float(state.pka),
            "pka_stddev": float(state.pka_stddev), "center": int(state.reaction_center_idx)}


def expected_charge(sites, ph: float = REF_PH) -> float:
    """Henderson-Hasselbalch sum over independent sites: +fraction protonated for base centres, -fraction
    deprotonated for acid centres. A genuine no-site result is exactly 0.0; callers must not pass failures."""
    total = 0.0
    for s in sites:
        if s["kind"] == "base":
            total += 1.0 / (1.0 + 10.0 ** (ph - s["pka"]))
        else:
            total -= 1.0 / (1.0 + 10.0 ** (s["pka"] - ph))
    return total


def outcome_from_result(result) -> dict:
    """Map a library return value to an outcome. Anything that is not a list is a failure."""
    if not isinstance(result, list):
        return {"outcome": "failure", "reason": f"non-list result {type(result).__name__}", "sites": []}
    if not result:
        return {"outcome": "no_site", "reason": "", "sites": []}
    return {"outcome": "sites", "reason": "", "sites": [site_record(s) for s in result]}


def check_scores(by_name: dict) -> list:
    """Pass/fail rows from the per-molecule outcomes (pure; testable without the model)."""
    rows = []

    def add(name, ok, detail):
        rows.append({"check": name, "pass": bool(ok), "detail": detail})

    a = by_name["benzoic acid"]
    a_sites = a["sites"]
    add("acid: has sites, all acidic", a["outcome"] == "sites" and all(s["kind"] == "acid" for s in a_sites),
        [(s["kind"], round(s["pka"], 2)) for s in a_sites])
    add("acid: an acidic pKa within %s-%s" % ACID_RANGE,
        any(s["kind"] == "acid" and ACID_RANGE[0] <= s["pka"] <= ACID_RANGE[1] for s in a_sites), "literature about 4.2")
    b = by_name["propranolol"]
    b_sites = b["sites"]
    add("base: a basic site within %s-%s" % BASE_RANGE,
        any(s["kind"] == "base" and BASE_RANGE[0] <= s["pka"] <= BASE_RANGE[1] for s in b_sites),
        [(s["kind"], round(s["pka"], 2)) for s in b_sites])
    add("acid and base are labelled differently",
        {s["kind"] for s in a_sites} != {s["kind"] for s in b_sites} or
        any(s["kind"] == "base" for s in b_sites) and all(s["kind"] == "acid" for s in a_sites), "direction from charge")
    t = by_name["toluene"]
    add("toluene: genuine no-site (empty result, no failure)", t["outcome"] == "no_site", t["outcome"])
    u = by_name["unparseable"]
    add("unparseable SMILES is a failure", u["outcome"] == "failure", u["reason"])
    add("failure is a different outcome from no-site", u["outcome"] != t["outcome"], f"{u['outcome']} vs {t['outcome']}")
    return rows


def network_probe() -> str:
    try:
        s = socket.create_connection(("1.1.1.1", 53), timeout=3)
        s.close()
        return "outbound connection POSSIBLE (not offline)"
    except OSError as exc:
        return f"outbound connection blocked ({type(exc).__name__})"


def stub_cairosvg():
    """cairosvg needs the native libcairo (not installed) and is used only to draw pictures, never for pKa values.
    A stub that raises on use keeps the pinned code unmodified and makes any drawing attempt fail loudly."""
    mod = types.ModuleType("cairosvg")

    def _no(*a, **k):
        raise RuntimeError("cairosvg is stubbed; drawing is not used in the pKa pipeline")

    mod.svg2png = _no
    sys.modules["cairosvg"] = mod


def prepare_environment(source_dir) -> None:
    src = str(Path(source_dir).resolve())
    os.environ["PYTHONPATH"] = src + (os.pathsep + os.environ["PYTHONPATH"] if os.environ.get("PYTHONPATH") else "")
    os.environ["PATH"] = str(Path(sys.executable).parent) + os.pathsep + os.environ.get("PATH", "")
    if src not in sys.path:
        sys.path.insert(0, src)
    stub_cairosvg()


def run_one(name, smiles, model, calc) -> dict:
    """One molecule in its own empty working directory (the library hands data between processes through ./test.pkl)."""
    from rdkit import Chem

    t0 = time.time()
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return {"name": name, "smiles": smiles, "outcome": "failure", "reason": "RDKit cannot parse the SMILES",
                "sites": [], "seconds": time.time() - t0}
    cwd = os.getcwd()
    buf = io.StringIO()
    try:
        with tempfile.TemporaryDirectory() as tmp:
            os.chdir(tmp)
            try:
                with contextlib.redirect_stdout(buf):
                    result = calc(mol, query_model=model)
            finally:
                os.chdir(cwd)
        out = outcome_from_result(result)
    except Exception as exc:  # a failure, never a no-site
        out = {"outcome": "failure", "reason": f"{type(exc).__name__}: {str(exc)[:300]}", "sites": []}
    out.update({"name": name, "smiles": smiles, "seconds": time.time() - t0})
    if out["outcome"] == "sites":
        out["expected_charge_ph7_4"] = expected_charge(out["sites"])
    elif out["outcome"] == "no_site":
        out["expected_charge_ph7_4"] = 0.0
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--source-dir", required=True, help="extracted pkasolver checkout (contains the pkasolver package)")
    ap.add_argument("--archive", required=True, help="the downloaded archive, hashed against the pin")
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--native-stack", action="store_true",
                    help="old-stack run: use the pinned code and its own GINpKa unmodified (no compatibility layer, no "
                         "numpy scalar patch); the same nine-anchor gate applies")
    ap.add_argument("--allow-pickle-checkpoints", action="store_true",
                    help="set TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD=1 (needed only if torch refuses the pinned checkpoints)")
    args = ap.parse_args(argv)
    pkg = Path(args.source_dir) / "pkasolver"
    archive_sha = hashlib.sha256(Path(args.archive).read_bytes()).hexdigest()
    if archive_sha != PIN["archive_sha256"]:
        raise SmokeStop(f"archive hash {archive_sha} != pinned {PIN['archive_sha256']}")
    tree = package_tree_digest(pkg)
    if tree != PIN["package_tree_sha256"]:
        raise SmokeStop(f"package tree digest {tree} != pinned {PIN['package_tree_sha256']}")
    if args.allow_pickle_checkpoints:
        os.environ["TORCH_FORCE_NO_WEIGHTS_ONLY_LOAD"] = "1"
    prepare_environment(args.source_dir)
    net = network_probe()
    from pkasolver import ml_architecture  # noqa: E402
    from pkasolver.query import QueryModel, calculate_microstate_pka_values  # noqa: E402
    import torch

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=False)  # created only after the pinned code has imported

    def build_model(variant):
        if variant != NATIVE_VARIANT:
            ml_architecture.GINpKa = make_compat_gin(variant)
            QueryModel.predict_pka_value = predict_pka_value_compat
        return QueryModel()

    report = {"network": net, "pin": PIN, "archive_sha256": archive_sha, "package_tree_sha256": tree,
              "torch": torch.__version__, "python": sys.version.split()[0],
              "allow_pickle_checkpoints": bool(args.allow_pickle_checkpoints), "ref_ph_note": PH_RANGE_NOTE,
              "stack": "native" if args.native_stack else "compat",
              "numpy_scalar_patch": None if args.native_stack else "predict_pka_value_compat", "numpy": __import__("numpy").__version__,
              "script_sha256": hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}
    try:
        t0 = time.time()
        picked = pick_variant(build_model, calculate_microstate_pka_values, variants_for(args.native_stack))
        report["gate_seconds"] = time.time() - t0
        report["gin_variants_tried"] = picked["evidence"]
        for e in picked["evidence"]:
            print(f"variant {e['variant']}: raw anchors {'PASS' if e['raw_pass'] else 'FAIL'}; pipeline anchors "
                  f"{e['pipeline_pass'] if e['pipeline_pass'] is not None else 'not run'}")
            for r in e["raw"]:
                print(f"   {r['anchor']:24s} expected {r['expected']:.6f} got {r['got']:.6f} diff {r['abs_diff']:.2e}")
        if picked["variant"] is None:
            report["verdict"] = "FAIL"
            report["failure"] = "no variant reproduces every package regression value; no molecule scored"
            (out / "pka_smoke_report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
            print("REGRESSION GATE: FAIL; no molecule scored")
            print("PKA_SMOKE_VERDICT: FAIL")
            return 1
        report["gin_variant_used"] = picked["variant"]
        print(f"REGRESSION GATE: PASS with variant {picked['variant']}")
        model = picked["model"]
        results = [dict(run_one(n, s, model, calculate_microstate_pka_values), role=r) for n, s, r in MOLECULES]
        by_name = {r["name"]: r for r in results}
        checks = check_scores(by_name)
        verdict = "PASS" if all(c["pass"] for c in checks) else "FAIL"
        report.update({"verdict": verdict, "checks": checks, "n_models": len(model.models), "results": results})
    except Exception as exc:
        report["verdict"] = "ERROR"
        report["error"] = f"{type(exc).__name__}: {str(exc)[:500]}"
        (out / "pka_smoke_report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
        raise
    (out / "pka_smoke_report.json").write_text(json.dumps(report, indent=2, sort_keys=True) + "\n")
    print(f"network: {net}")
    for r in results:
        sites = ", ".join(f"{s['kind']} {s['pka']:.2f}±{s['pka_stddev']:.2f}" for s in r["sites"]) or "-"
        print(f"{r['name']:22s} {r['outcome']:9s} {r['seconds']:6.1f}s  {sites}  {r['reason']}")
    for c in checks:
        print(("PASS " if c["pass"] else "FAIL ") + c["check"], "|", c["detail"])
    print("PKA_SMOKE_VERDICT:", verdict)
    return 0 if verdict == "PASS" else 1


if __name__ == "__main__":
    raise SystemExit(main())
