"""Tests for the pkasolver smoke harness: pure logic only (no model, no network)."""
from __future__ import annotations

import sys
import types
from pathlib import Path

import pytest

SCRIPTS = Path(__file__).resolve().parents[1] / "scripts"
if str(SCRIPTS) not in sys.path:
    sys.path.insert(0, str(SCRIPTS))

import pka_smoke as ps  # noqa: E402

Chem = pytest.importorskip("rdkit.Chem")


def state(prot_smiles, idx, pka, sd=0.1):
    return types.SimpleNamespace(protonated_mol=Chem.MolFromSmiles(prot_smiles), reaction_center_idx=idx, pka=pka,
                                 pka_stddev=sd)


def test_site_direction_comes_from_the_charge_of_the_protonated_centre():
    amm = state("C[NH3+]", 1, 10.6)       # protonated amine: positive centre, basic site
    acid = state("CC(=O)O", 3, 4.7)       # neutral carboxylic acid oxygen: acidic site
    assert ps.site_record(amm)["kind"] == "base"
    assert ps.site_record(acid)["kind"] == "acid"


def test_expected_charge_henderson_hasselbalch():
    base = {"kind": "base", "pka": 7.4}
    acid = {"kind": "acid", "pka": 7.4}
    assert ps.expected_charge([base]) == pytest.approx(0.5)
    assert ps.expected_charge([acid]) == pytest.approx(-0.5)
    assert ps.expected_charge([{"kind": "base", "pka": 11.4}]) == pytest.approx(1 / (1 + 1e-4))
    assert ps.expected_charge([{"kind": "acid", "pka": 3.4}]) == pytest.approx(-1 / (1 + 1e-4))
    assert ps.expected_charge([{"kind": "base", "pka": 9.5}, {"kind": "acid", "pka": 4.2}]) == pytest.approx(
        1 / (1 + 10 ** -2.1) - 1 / (1 + 10 ** -3.2))
    assert ps.expected_charge([]) == 0.0


def test_outcome_classes_keep_failure_apart_from_no_site():
    assert ps.outcome_from_result([])["outcome"] == "no_site"
    assert ps.outcome_from_result(None)["outcome"] == "failure"
    assert ps.outcome_from_result("x")["outcome"] == "failure"
    got = ps.outcome_from_result([state("CC(=O)O", 3, 4.7)])
    assert got["outcome"] == "sites" and got["sites"][0]["kind"] == "acid"


def test_run_one_reports_unparseable_as_failure_and_exceptions_as_failure_not_no_site():
    def boom(mol, query_model=None):
        raise AssertionError("two states at pH 7")

    bad = ps.run_one("bad", "not a smiles", None, boom)
    err = ps.run_one("err", "CCO", None, boom)
    none = ps.run_one("none", "CCO", None, lambda mol, query_model=None: [])
    assert bad["outcome"] == "failure" and err["outcome"] == "failure" and "AssertionError" in err["reason"]
    assert none["outcome"] == "no_site" and none["expected_charge_ph7_4"] == 0.0
    assert "expected_charge_ph7_4" not in err


def test_run_one_uses_a_fresh_empty_working_directory_each_time_and_restores_cwd():
    import os

    seen = []

    def spy(mol, query_model=None):
        seen.append((os.getcwd(), os.listdir(".")))
        open("test.pkl", "w").write("x")
        return []

    before = os.getcwd()
    ps.run_one("a", "CCO", None, spy)
    ps.run_one("b", "CCN", None, spy)
    assert os.getcwd() == before
    assert seen[0][0] != seen[1][0] and seen[0][1] == [] and seen[1][1] == []


def mk(outcome, sites=(), reason=""):
    return {"outcome": outcome, "reason": reason, "sites": [dict(kind=k, pka=p, pka_stddev=0.1, center=0) for k, p in sites]}


def good():
    return {"benzoic acid": mk("sites", [("acid", 4.1)]), "propranolol": mk("sites", [("base", 9.4)]),
            "toluene": mk("no_site"), "unparseable": mk("failure", reason="RDKit cannot parse the SMILES")}


def test_check_scores_pass_and_each_way_to_fail():
    assert all(c["pass"] for c in ps.check_scores(good()))
    r = good(); r["benzoic acid"] = mk("sites", [("base", 4.1)])
    assert not all(c["pass"] for c in ps.check_scores(r))
    r = good(); r["propranolol"] = mk("sites", [("base", 5.0)])
    assert not all(c["pass"] for c in ps.check_scores(r))
    r = good(); r["toluene"] = mk("failure", reason="x")
    assert not all(c["pass"] for c in ps.check_scores(r))
    r = good(); r["unparseable"] = mk("no_site")
    assert not all(c["pass"] for c in ps.check_scores(r))


def test_tree_digest_depends_on_content_and_names_and_ignores_pycache(tmp_path):
    (tmp_path / "a.py").write_text("x")
    d1 = ps.package_tree_digest(tmp_path)
    (tmp_path / "__pycache__").mkdir()
    (tmp_path / "__pycache__" / "a.pyc").write_bytes(b"1")
    assert ps.package_tree_digest(tmp_path) == d1
    (tmp_path / "a.py").write_text("y")
    assert ps.package_tree_digest(tmp_path) != d1


def test_stub_cairosvg_raises_on_use():
    saved = sys.modules.get("cairosvg")
    try:
        ps.stub_cairosvg()
        with pytest.raises(RuntimeError):
            sys.modules["cairosvg"].svg2png(bytestring=b"")
    finally:
        if saved is None:
            sys.modules.pop("cairosvg", None)
        else:
            sys.modules["cairosvg"] = saved


def test_pin_and_no_sealed_references():
    assert len(ps.PIN["package_tree_sha256"]) == 64 and ps.PIN["commit"].startswith("3ce0304f")
    src = (SCRIPTS / "pka_smoke.py").read_text()
    for banned in ("structures_test", "compounds.csv", "dev_input", "structures_dev"):
        assert banned not in src


# ---------------------------------------------------------------- compatibility layer and regression gate
def test_close_matches_numpy_isclose_semantics():
    import numpy as np

    for a, b in ((11.142233, 11.142233619689941), (11.14, 11.142233619689941), (5.2171086, 5.217108573913574),
                 (0.0, 1e-9), (0.0, 1e-7), (4.6185, 4.618539295196533)):
        assert ps.close(a, b) == bool(np.isclose(a, b))


def test_anchor_tables_are_complete_and_well_formed():
    assert len(ps.RAW_ANCHORS) == 5
    assert {r[0] for r in ps.RAW_ANCHORS} >= {"acetic acid", "pyridine", "piperidine"}
    assert all(isinstance(r[4], float) for r in ps.RAW_ANCHORS)
    assert [p[0] for p in ps.PIPE_ANCHORS] == ["piperidine", "acetic acid anion", "fumaric acid"]
    assert len(ps.PIPE_ANCHORS[2][2]) == 2
    assert ps.GIN_VARIANTS == ("break_last", "act_all")


def test_pick_variant_uses_first_variant_that_passes_everything_and_rejects_partial_passes(monkeypatch):
    rows = lambda ok: [{"anchor": "a", "expected": 1.0, "got": 1.0, "abs_diff": 0.0, "pass": ok}]
    plan = {"break_last": (True, False), "act_all": (True, True)}   # first variant: raw ok but pipeline fails

    monkeypatch.setattr(ps, "raw_anchor_rows", lambda model: rows(plan[model][0]))
    monkeypatch.setattr(ps, "pipeline_anchor_rows", lambda model, calc: rows(plan[model][1]))
    got = ps.pick_variant(lambda v: v, None)
    assert got["variant"] == "act_all" and [e["variant"] for e in got["evidence"]] == ["break_last", "act_all"]
    assert got["evidence"][0]["pipeline_pass"] is False

    plan2 = {"break_last": (False, False), "act_all": (False, False)}
    monkeypatch.setattr(ps, "raw_anchor_rows", lambda model: rows(plan2[model][0]))
    got = ps.pick_variant(lambda v: v, None)
    assert got["variant"] is None and got["model"] is None
    assert all(e["pipeline"] is None for e in got["evidence"])      # pipeline anchors not run after a raw miss

    plan3 = {"break_last": (True, True), "act_all": (True, True)}
    monkeypatch.setattr(ps, "raw_anchor_rows", lambda model: rows(plan3[model][0]))
    monkeypatch.setattr(ps, "pipeline_anchor_rows", lambda model, calc: rows(plan3[model][1]))
    assert ps.pick_variant(lambda v: v, None)["variant"] == "break_last"      # first declared wins, no tuning


def test_compat_gin_layer_layout_matches_the_shipped_checkpoint_layout():
    torch = pytest.importorskip("torch")
    pytest.importorskip("torch_geometric")
    cls = ps.make_compat_gin("break_last")
    net = cls(in_channels=71, hidden_channels=96, num_layers=4, out_channels=32, dropout=0.5)
    keys = set(net.state_dict())
    expected = {"lin.weight", "lin.bias"}
    for i in range(4):
        expected |= {f"convs.{i}.eps", f"convs.{i}.nn.0.weight", f"convs.{i}.nn.0.bias", f"convs.{i}.nn.1.weight",
                     f"convs.{i}.nn.1.bias", f"convs.{i}.nn.1.running_mean", f"convs.{i}.nn.1.running_var",
                     f"convs.{i}.nn.1.num_batches_tracked", f"convs.{i}.nn.3.weight", f"convs.{i}.nn.3.bias"}
    assert keys == expected
    sd = net.state_dict()
    assert tuple(sd["convs.0.nn.0.weight"].shape) == (96, 71) and tuple(sd["lin.weight"].shape) == (32, 96)
    lins = cls._return_lin(64, 3, 96)
    assert [tuple(l.weight.shape) for l in lins] == [(96, 64), (96, 96), (96, 96)]


def test_compat_gin_variants_differ_only_by_last_activation_and_are_deterministic_in_eval():
    torch = pytest.importorskip("torch")
    pytest.importorskip("torch_geometric")
    a, b = ps.make_compat_gin("break_last"), ps.make_compat_gin("act_all")
    n1 = a(5, 8, 3, 4, 0.5)
    n2 = b(5, 8, 3, 4, 0.5)
    n2.load_state_dict(n1.state_dict())
    n1.eval(); n2.eval()
    x = torch.randn(6, 5)
    ei = torch.tensor([[0, 1, 2, 3, 4], [1, 2, 3, 4, 5]])
    o1, o2 = n1(x, ei), n1(x, ei)
    assert torch.equal(o1, o2) and o1.shape == (6, 4)
    assert not torch.allclose(n1(x, ei), n2(x, ei))
    with pytest.raises(ps.SmokeStop):
        ps.make_compat_gin("nope")


# ---------------------------------------------------------------- numpy scalar regression (pinned query.py lines 121-122)
def test_ensemble_stats_returns_plain_floats_equal_to_the_pinned_arithmetic():
    import numpy as np

    consensus = [[4.5], [4.7], [4.6], [4.9]]
    mean, sd = ps.ensemble_stats(consensus)
    assert type(mean) is float and type(sd) is float
    assert mean == pytest.approx(float(np.average(consensus, axis=0)[0]), abs=0)
    assert sd == pytest.approx(float(np.std(consensus, axis=0)[0]), abs=0)
    assert sd == pytest.approx(np.std([4.5, 4.7, 4.6, 4.9]))        # population SD, ddof=0, as pinned


def test_the_pinned_float_of_a_size_one_array_fails_on_current_numpy_and_the_replacement_does_not():
    import numpy as np

    avg = np.average([[4.6]] * 25, axis=0)
    assert avg.shape == (1,)
    try:
        float(avg)
        old_fails = False
    except TypeError:
        old_fails = True
    major_minor = tuple(int(x) for x in np.__version__.split(".")[:2])
    if major_minor >= (2, 5):
        assert old_fails                      # the failure that stopped the first gate attempt (numpy 2.5.5)
    assert ps.ensemble_stats([[4.6]] * 25) == (pytest.approx(4.6), pytest.approx(0.0))


def test_ensemble_stats_refuses_anything_that_is_not_one_value_per_model():
    for bad in ([[1.0, 2.0], [1.0, 2.0]], [1.0, 2.0], [], [[1.0]] * 0):
        with pytest.raises(ps.SmokeStop):
            ps.ensemble_stats(bad)


def test_predict_pka_value_compat_runs_all_models_and_returns_mean_and_sd():
    torch = pytest.importorskip("torch")

    class FakeData:
        x_p = x_d = edge_attr_p = edge_attr_d = None
        moved_to = None

        def to(self, device=None):
            self.moved_to = device

    class FakeModel:
        def __init__(self, v):
            self.v = v

        def __call__(self, **kw):
            return torch.tensor([[self.v]], dtype=torch.float32)

    owner = types.SimpleNamespace(models=[FakeModel(v) for v in (4.0, 5.0, 6.0)])
    data = FakeData()
    got = ps.predict_pka_value_compat(owner, [data], device="cpu")
    assert data.moved_to == "cpu"
    assert got == [pytest.approx(5.0), pytest.approx((2 / 3) ** 0.5)] and all(type(x) is float for x in got)
    with pytest.raises(AssertionError):
        ps.predict_pka_value_compat(owner, [data, data], device="cpu")      # pinned single-batch assertion kept


def test_native_stack_declares_one_unmodified_variant_and_default_variants_are_unchanged():
    assert ps.variants_for(True) == ("native",)
    assert ps.variants_for(False) == ps.GIN_VARIANTS == ("break_last", "act_all")


def test_pick_variant_native_stops_at_the_first_miss_and_scores_nothing_on_failure(monkeypatch):
    built = []

    def build(v):
        built.append(v)
        return v

    monkeypatch.setattr(ps, "raw_anchor_rows", lambda m: [{"pass": False}])
    monkeypatch.setattr(ps, "pipeline_anchor_rows", lambda m, c: pytest.fail("pipeline anchors must not run after a raw miss"))
    got = ps.pick_variant(build, None, ps.variants_for(True))
    assert got["variant"] is None and built == ["native"] and len(got["evidence"]) == 1
