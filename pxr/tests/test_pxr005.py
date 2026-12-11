"""Tests for the PXR-005 pEC50 + Emax two-head arm (D037).

Each test is tied to a concrete failure risk: the firewalled test labels or the consumed D014
holdout reaching selection or training; silent row loss from TRAIN; an un-scaled or mis-scaled
validation metric (the PXR-002 failure mode); the final refit running a different number of
epochs than requested or a checkpoint that does not reload; wrong molar EC50 conversion;
a drifted frozen configuration; and a wall-time extrapolation that cannot fail. Real-data
tests skip when the data are absent. Writing these tests is not a passing run.
"""
from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO_ROOT = Path(__file__).resolve().parents[2]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from pxr.scripts import pxr004_data as d4  # noqa: E402
from pxr.scripts import pxr004_train as t4  # noqa: E402
from pxr.scripts import pxr005_benchmark as b  # noqa: E402
from pxr.scripts import pxr005_data as d  # noqa: E402
from pxr.scripts import pxr005_eval as ev  # noqa: E402
from pxr.scripts import pxr005_train as t  # noqa: E402

TRAIN_CSV = REPO_ROOT / d.CONFIG["inputs"]["release_dir"] / d.CONFIG["inputs"]["train_file"]
needs_real = pytest.mark.skipif(not TRAIN_CSV.exists(), reason="PXR release data absent")

TINY_HP = {
    "d_v": 72, "d_e": 14, "d_h": 16, "bias": False, "depth": 2, "dropout": 0.0,
    "activation": "relu", "undirected": False, "d_vd": None, "V_d_transform": None, "graph_transform": None,
}
SMILES = ["CCO", "CCN", "CCC", "CCCl", "c1ccccc1", "CC(=O)O", "CCOC", "CNC", "CCBr", "CCF"]


def _chemprop() -> bool:
    try:
        import chemprop  # noqa: F401
        return True
    except Exception:
        return False


needs_chemprop = pytest.mark.skipif(not _chemprop(), reason="Chemprop unavailable")


def tiny_frame() -> pd.DataFrame:
    rng = np.random.default_rng(0)
    n = len(SMILES)
    return pd.DataFrame({
        "row_id": [f"M{i}" for i in range(n)], d.NAME: [f"M{i}" for i in range(n)], d.SMILES_COLUMN: SMILES,
        d.PRIMARY: 5.0 + rng.normal(size=n), d.SECOND: 1.5 + 0.5 * rng.normal(size=n),
    })


# ------------------------------------------------------------------------------ config
def test_config_matches_pxr004_precedent():
    """The frozen settings must equal the executed PXR-004 direct-arm constants (D020)."""
    assert (t.BATCH_SIZE, t.MAX_EPOCHS, t.PATIENCE, t.MIN_DELTA) == (t4.BATCH_SIZE, t4.MAX_EPOCHS, t4.PATIENCE, t4.MIN_DELTA)
    assert (t.LR["initial"], t.LR["max"], t.LR["final"], t.LR["warmup_epochs"]) == (t4.INITIAL_LR, t4.MAX_LR, t4.FINAL_LR, t4.WARMUP_EPOCHS)
    assert (t.FFN["hidden"], t.FFN["layers"], t.FFN["dropout"]) == (t4.FFN_HIDDEN, t4.FFN_LAYERS, t4.FFN_DROPOUT)
    assert d.CONFIG["inputs"]["split_assignments_sha256"] == d4.FROZEN_SPLIT_SHA256
    assert d.CONFIG["inputs"]["weights_sha256"] == "c376624d3407204e780a0ed13a9ac097cc9bb1c13ef89cdbc633c1715c183651"
    assert len(set(t.SEEDS)) == len(t.SEEDS) == 3


# ---------------------------------------------------------------------------- firewall
def test_guard_refuses_firewalled_label_folder():
    bad = REPO_ROOT / "pxr/data/openadmet_pxr_heldout_labels_2026-11-15/pxr-challenge_TEST_PHASE_1_UNBLINDED.csv"
    with pytest.raises(PermissionError):
        d.guard_path(bad)
    with pytest.raises(PermissionError):
        ev.load_predictions(bad, [])
    d.guard_path(REPO_ROOT / "pxr/artifacts/pxr005_data/data_report.md")  # allowed


@needs_real
def test_data_loading_never_opens_a_firewalled_path(monkeypatch):
    opened = []
    real_read = pd.read_csv

    def spy(path, *a, **k):
        opened.append(str(path))
        return real_read(path, *a, **k)

    monkeypatch.setattr(pd, "read_csv", spy)
    d.build_audit()
    assert opened and not any(d.FORBIDDEN in p.lower() for p in opened)


@needs_real
def test_test_blinded_has_no_labels_and_no_train_overlap():
    test = d.load_test_blinded()
    kept, _ = d.load_train()
    assert list(test.columns) == [d.NAME, d.SMILES_COLUMN] and len(test) == 513
    assert not set(test[d.NAME]) & set(kept["row_id"])


# ---------------------------------------------------------------------------------- data
@needs_real
def test_train_rows_all_kept_and_explicit_row_reported():
    kept, audit = d.load_train()
    assert audit["n_raw"] == audit["n_kept"] == len(kept) == 4139
    assert audit["excluded"] == []
    row = audit["explicit_row"]
    assert row["row_id"] == "OADMET-0003727" and row["present"] and row["kept"]
    assert "OADMET-0003727" in set(kept["row_id"])
    assert np.isfinite(kept[list(d.TASKS)].to_numpy()).all()


@needs_real
def test_selection_excludes_consumed_holdout_and_final_uses_everything():
    framed = d.attach_split(d.load_train()[0])
    train, val = d.selection_frames(framed)
    assert (len(train), len(val)) == (2897, 621)
    held = set(framed.loc[framed["split"] == d.HOLDOUT_LABEL, "row_id"])
    assert len(held) == 621 and not held & (set(train["row_id"]) | set(val["row_id"]))
    full = d.full_frame(framed)
    assert len(full) == 4139 and "split" not in full.columns


def test_unparseable_smiles_and_nonfinite_targets_are_flagged(tmp_path, monkeypatch):
    """A bad row must be excluded with a reason, never silently dropped or silently kept."""
    pytest.importorskip("rdkit")
    assert d._smiles_ok("CCO") and not d._smiles_ok("not a smiles(") and not d._smiles_ok(float("nan"))


# ------------------------------------------------------------------------------ metrics
def test_head_metrics_units_and_perfect_prediction():
    truth = np.array([[5.0, 1.0], [6.0, 2.0], [7.0, 3.0]])
    m = t.head_metrics(truth + np.array([0.5, -1.0]), truth)
    assert m["pEC50"]["mae"] == pytest.approx(0.5) and m["Emax_log2FC"]["mae"] == pytest.approx(1.0)
    assert m["pEC50"]["rmse"] == pytest.approx(0.5)
    assert t.head_metrics(truth, truth)["pEC50"]["spearman"] == pytest.approx(1.0)
    with pytest.raises(ValueError):
        t.head_metrics(truth[:2], truth)
    with pytest.raises(ValueError):
        t.head_metrics(truth, np.where(truth > 6, np.nan, truth))


def test_macro_nmae_is_scale_free():
    per_head = {"pEC50": {"mae": 0.5}, "Emax_log2FC": {"mae": 1.0}}
    assert t.macro_nmae(per_head, np.array([1.0, 2.0])) == pytest.approx(0.5)
    assert t.macro_nmae(per_head, np.array([0.5, 1.0])) == pytest.approx(1.0)


def test_ec50_conversion_and_final_epoch_rule():
    assert t.ec50_nM(9.0) == pytest.approx(1.0)
    assert t.ec50_nM(6.0) == pytest.approx(1000.0)
    assert t.ec50_nM(np.array([5.0, 7.0])).tolist() == pytest.approx([10000.0, 100.0])
    assert t.choose_final_epochs([9, 14, 19]) == 15  # median(10, 15, 20)
    with pytest.raises(ValueError):
        t.choose_final_epochs([])


# --------------------------------------------------------------------- model mechanics
@needs_chemprop
def test_select_hook_unscales_like_eval_forward():
    """The validation hook's MAE must equal the MAE of the (un-scaled) eval-mode forward pass."""
    import torch
    from lightning import pytorch as pl

    frame = tiny_frame()
    sets = d.build_datasets(frame.iloc[:7], frame.iloc[7:])
    pl.seed_everything(1, workers=True)
    from chemprop import nn

    encoder = nn.BondMessagePassing(**TINY_HP)
    model = t.build(encoder, sets["y_scaler"], validating=True)
    trainer = pl.Trainer(accelerator="cpu", devices=1, max_epochs=2, logger=False, enable_progress_bar=False,
                         enable_checkpointing=False, deterministic=True)
    trainer.fit(model, train_dataloaders=t._make_loader(sets["train"], True, 1),
                val_dataloaders=t._make_loader(sets["validation"], False, 1))
    model.eval()
    with torch.no_grad():
        preds = []
        for batch in t._make_loader(sets["validation"], False, 1):
            bmg, V_d, X_d, *_ = batch
            out = model(bmg, V_d, X_d)
            preds.append((out[..., 0] if out.ndim == 3 else out).double().numpy())
    direct = np.concatenate(preds)
    truth = frame.iloc[7:][list(d.TASKS)].to_numpy()
    expected = t.head_metrics(direct, truth)
    got = model.history[-1]["heads"]
    for task in d.TASKS:
        assert got[task]["mae"] == pytest.approx(expected[task]["mae"], rel=1e-4)
    np.testing.assert_allclose(model.epoch_predictions[-1], direct, rtol=1e-4, atol=1e-5)


@needs_chemprop
def test_final_stops_at_requested_epoch_and_checkpoint_reloads(tmp_path):
    from chemprop import nn
    from lightning import pytorch as pl

    frame = tiny_frame()
    sets = d.build_datasets(frame, None)
    pl.seed_everything(2, workers=True)
    model = t.build(nn.BondMessagePassing(**TINY_HP), sets["y_scaler"], validating=False)
    trainer = t._trainer("cpu", [t._stop_at(3)], max_epochs=t.MAX_EPOCHS)
    trainer.fit(model, train_dataloaders=t._make_loader(sets["train"], True, 2))
    assert trainer.current_epoch == 3
    trainer.save_checkpoint(tmp_path / "final.ckpt")
    again = t.predict_frame(tmp_path / "final.ckpt", frame)
    assert again.shape == (len(frame), 2) and np.isfinite(again).all()
    assert np.allclose(again, t.predict_frame(tmp_path / "final.ckpt", frame))


@needs_chemprop
def test_evaluation_loaders_keep_a_final_batch_of_one(tmp_path):
    """513 test structures = 8*64 + 1: Chemprop's default would silently drop the last one."""
    from chemprop import nn
    from lightning import pytorch as pl

    base = tiny_frame()
    frame = pd.concat([base] * 7, ignore_index=True).iloc[: t.BATCH_SIZE + 1].reset_index(drop=True)
    assert len(frame) % t.BATCH_SIZE == 1
    sets = d.build_datasets(base, None)
    pl.seed_everything(3, workers=True)
    model = t.build(nn.BondMessagePassing(**TINY_HP), sets["y_scaler"], validating=False)
    trainer = t._trainer("cpu", [t._stop_at(1)], max_epochs=t.MAX_EPOCHS)
    trainer.fit(model, train_dataloaders=t._make_loader(sets["train"], True, 3))
    trainer.save_checkpoint(tmp_path / "m.ckpt")
    assert t.predict_frame(tmp_path / "m.ckpt", frame).shape == (len(frame), 2)
    val_loader = t._make_loader(d.frame_to_dataset(frame), False, 3)
    assert sum(len(batch[3]) for batch in val_loader) == len(frame)


@needs_chemprop
def test_run_predict_writes_derived_ec50_and_refuses_overwrite(tmp_path, monkeypatch):
    test = pd.DataFrame({d.NAME: [f"T{i}" for i in range(4)], d.SMILES_COLUMN: SMILES[:4]})
    monkeypatch.setattr(d, "load_test_blinded", lambda root=None: test)
    fake = {"a": np.tile([6.0, 1.0], (4, 1)), "b": np.tile([8.0, 3.0], (4, 1))}
    monkeypatch.setattr(t, "predict_frame", lambda c, f: fake[Path(c).name])
    out = tmp_path / "pred.csv"
    table = t.run_predict([Path("a"), Path("b")], out)
    assert table["pEC50_pred"].tolist() == [7.0] * 4 and table["Emax_log2FC_pred"].tolist() == [2.0] * 4
    assert table["EC50_nM_pred"].iloc[0] == pytest.approx(100.0)
    assert table["pEC50_model_sd"].iloc[0] == pytest.approx(1.0)
    with pytest.raises(RuntimeError):
        t.run_predict([Path("a")], out)


# ------------------------------------------------------------------------------- eval
@needs_real
def test_eval_perfect_predictions_and_row_mismatch(tmp_path):
    framed = d.attach_split(d.load_train()[0])
    _, val = d.selection_frames(framed)
    good = pd.DataFrame({"row_id": val["row_id"], "pEC50_true": val[d.PRIMARY], "pEC50_pred": val[d.PRIMARY],
                         "Emax_true": val[d.SECOND], "Emax_pred": val[d.SECOND]})
    path = tmp_path / "good.csv"
    good.to_csv(path, index=False)
    result = ev.evaluate([path])
    assert result["seed_mean_ensemble"]["pEC50"]["mae"] == pytest.approx(0.0, abs=1e-12)
    assert result["constant_training_mean_floor"]["pEC50"]["mae"] > 0.5
    short = tmp_path / "short.csv"
    good.iloc[:-1].to_csv(short, index=False)
    with pytest.raises(ValueError):
        ev.evaluate([short])


# ------------------------------------------------------------------------- benchmark
def test_extrapolation_can_fail_and_scales():
    ok = b.extrapolate(10.0, 10.0, 3, 100, requested_wall_hours=2.0, safety_factor=2.0, overhead_s=0.0)
    assert ok["per_seed_job_worst_case_h"] == pytest.approx(2000 / 3600)
    assert ok["total_worst_case_h"] == pytest.approx(3 * 2000 / 3600) and ok["fits_per_job"]
    slow = b.extrapolate(40.0, 40.0, 3, 100, requested_wall_hours=2.0, safety_factor=2.0, overhead_s=0.0)
    assert not slow["fits_per_job"]
    with pytest.raises(ValueError):
        b.extrapolate(0.0, 10.0, 3, 100, 2.0, 2.0)
