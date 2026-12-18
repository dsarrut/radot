"""--engine / --time-model: the pairs of a preset give the preset, the new pairs, the errors (docs 6a)."""

import json

import numpy as np
import pytest
import SimpleITK as sitk
from click.testing import CliRunner

from radot.cli import main
from radot.db import get_physical_half_life_h
from radot.dose import compute_roi_dose, compute_roi_dose_file
from radot.dose.config import merge_dose_config
from radot.dose.presets import COMBINATIONS, ENGINE_TIME_MODEL_PAIRS, resolve_method

from test_dose_golden import LABELS_MAP, T_H, TEFF_ALL, ct, kinetics_table, labels, rate_map, spect

ORGANS = ["Liver", "Left kidney", "Spleen"]  # with an OpenDose organ (Lesion_1 has none)


def _run(*, image=None, map_=False, **kw):
    kw.setdefault("isotope", "Lu177")
    return compute_roi_dose(
        image=image if image is not None else spect("bq"),
        labels=labels(),
        labels_map=dict(LABELS_MAP),
        ct_image=ct(),
        dose_rate_map=rate_map() if map_ else None,
        **kw,
    )


def _table(res):
    return res[0] if isinstance(res, tuple) else res


def _pair_inputs(engine, time_model):
    kw = {"map_": engine == "map"}
    if time_model == "tia":
        kw["image"] = spect("bqs")
    if time_model in ("teff", "hanscheid2018"):
        kw["teff_params"] = dict(TEFF_ALL)
    if time_model == "kinetics":
        kw["kinetics"] = kinetics_table()
    if engine == "svalue" or (engine == "map" and time_model != "kinetics"):
        kw["rois"] = ORGANS if engine == "svalue" else None
    return kw


PRESET_PAIRS = [p for p, (name, _) in ENGINE_TIME_MODEL_PAIRS.items() if name not in COMBINATIONS]


@pytest.mark.parametrize("engine,time_model", PRESET_PAIRS)
def test_preset_pair_gives_the_preset(engine, time_model):
    """--engine E --time-model T of a preset: the same results as -m (and --dose-rate)."""
    name, rate = ENGINE_TIME_MODEL_PAIRS[(engine, time_model)]
    kw = _pair_inputs(engine, time_model)
    if name == "hanscheid2017":
        kw["teff_params"] = dict(TEFF_ALL)
    by_pair = _run(engine=engine, time_model=time_model, method=None, **kw)
    by_method = _run(method=name, dose_rate=rate, **kw)
    assert type(by_pair) is type(by_method)
    assert _table(by_pair) == _table(by_method)
    for roi in _table(by_pair).values():
        assert roi["dose_engine"] == engine
        assert roi["time_model"] == time_model


def test_svalue_rate_and_physical():
    h18 = _run(method="hanscheid2018", rois=ORGANS)
    rate = _run(method=None, engine="svalue", time_model="rate", rois=ORGANS)
    phys = _run(method=None, engine="svalue", time_model="physical", rois=ORGANS)
    t_half = get_physical_half_life_h("Lu177")
    madsen_phys = _run(method="madsen2018", rois=ORGANS, teff_params={r: t_half for r in ORGANS})
    for r in ORGANS:
        gys = h18[r]["mean_dose_rate_gys"]
        assert rate[r]["mean_dose_rate_gyh"] == pytest.approx(gys * 3600.0, rel=1e-12)
        assert "mean_dose_gy" not in rate[r] and "roi_teff_h" not in rate[r]
        k = np.log(2) / (t_half * 3600.0)
        assert phys[r]["mean_dose_gy"] == pytest.approx(gys * np.exp(k * T_H * 3600.0) / k, rel=1e-12)
        assert phys[r]["mean_dose_gy"] == pytest.approx(madsen_phys[r]["mean_dose_gy"], rel=1e-12)
        assert phys[r]["roi_teff_h"] == pytest.approx(t_half)
        assert (rate[r]["dose_engine"], rate[r]["time_model"]) == ("svalue", "rate")


def test_ldm_teff_and_hanscheid2018(caplog):
    rate = _table(_run(method="ldm", dose_rate=True))
    teff = _run(method=None, engine="ldm", time_model="teff", teff_params=dict(TEFF_ALL))
    with caplog.at_level("INFO", logger="radot"):
        h18 = _run(method=None, engine="ldm", time_model="hanscheid2018")
    assert isinstance(teff, dict) and isinstance(h18, dict)  # per-ROI factor: no dose image
    assert "Teff default for 4 ROI(s), 2 x time from injection" in caplog.text
    for r in LABELS_MAP.values():
        gys = rate[r]["mean_dose_rate_gyh"] / 3600.0
        k = np.log(2) / (TEFF_ALL[r] * 3600.0)
        assert teff[r]["mean_dose_gy"] == pytest.approx(gys * np.exp(k * T_H * 3600.0) / k, rel=1e-6)
        assert h18[r]["mean_dose_gy"] == pytest.approx(gys * 2 * T_H * 3600.0 / np.log(2), rel=1e-6)
        assert h18[r]["roi_teff_h"] == pytest.approx(2 * T_H)
        assert (teff[r]["dose_engine"], teff[r]["time_model"]) == ("ldm", "teff")


def test_ldm_teff_needs_teff():
    with pytest.raises(ValueError, match="teff.*must be provided for ROI 'Liver'.*ldm\\+teff"):
        _run(method=None, engine="ldm", time_model="teff")


def test_ldm_pair_keeps_ldm_options():
    res = _run(method=None, engine="ldm", time_model="teff", teff_params=dict(TEFF_ALL), hu_threshold=-500.0)
    assert res["Liver"]["mean_dose_gy"] > 0
    with pytest.raises(ValueError, match="hu_threshold"):
        _run(method=None, engine="svalue", time_model="rate", rois=ORGANS, hu_threshold=-500.0)
    with pytest.raises(ValueError, match="teff for Liver"):
        _run(method=None, engine="svalue", time_model="physical", rois=ORGANS, teff_params={"Liver": 50.0})


@pytest.mark.parametrize(
    "kw,match",
    [
        (dict(method="madsen2018", engine="svalue", time_model="teff"), "either a method"),
        (dict(method=None, engine="svalue"), "go together"),
        (dict(method=None, engine="foo", time_model="tia"), "Unknown engine 'foo'"),
        (dict(method=None, engine="svalue", time_model="foo"), "Unknown time model 'foo'"),
        (dict(method=None, engine="hanscheid2017", time_model="physical"), "Time models with 'hanscheid2017': teff"),
        (dict(method=None, engine="ldm", time_model="rate", dose_rate=True), "use --time-model rate"),
        (dict(method=None, engine="map", time_model="teff"), "needs a dose-rate map"),
        (dict(method=None, engine="ldm", time_model="teff", map_=True), "use --engine map"),
        (dict(method="ldm+teff"), "not a method: give --engine ldm --time-model teff"),
        (dict(method=None, engine="ldm", time_model="physical", image=spect("bqs")), "time model 'physical' needs an activity"),
        (dict(method=None, engine="ldm", time_model="tia"), "time model 'tia' needs a time-integrated"),
        (dict(method=None, engine="svalue", time_model="rate", image=spect("bqs")), "time model 'rate' needs an activity"),
    ],
)
def test_errors(kw, match):
    with pytest.raises(ValueError, match=match):
        _run(**kw)


def test_multiple_time_points_error():
    img = spect("bq")
    with pytest.raises(ValueError, match="jackson2013 only"):
        compute_roi_dose([img, img, img], None, "Lu177", labels=labels(), engine="svalue", time_model="tia")


def test_resolve_method_preset_passthrough():
    assert resolve_method("madsen2018", None, None) == ("madsen2018", False, None)
    assert resolve_method(None, "ldm", "rate") == ("ldm", True, False)
    assert resolve_method(None, "map", "tia", has_map=True) == ("ldm", False, True)


def test_config_choice_is_one_value():
    cfg = {"method": "madsen2018", "isotope": "Lu177"}
    merged, src = merge_dose_config({"engine": "ldm", "time_model": "teff"}, cfg, given_source="option")
    assert (merged["method"], merged["engine"], merged["time_model"]) == (None, "ldm", "teff")
    merged, _ = merge_dose_config({"method": "hanscheid2018"}, {"engine": "ldm", "time_model": "teff"})
    assert (merged["method"], merged["engine"], merged["time_model"]) == ("hanscheid2018", None, None)
    merged, _ = merge_dose_config({}, {"engine": "ldm", "time_model": "teff"})
    assert (merged["engine"], merged["time_model"]) == ("ldm", "teff")


def _files(tmp_path):
    img = spect("bq")
    sitk.WriteImage(img, str(tmp_path / "spect.nii.gz"))
    (tmp_path / "spect.json").write_text(json.dumps({k: img.GetMetaData(k) for k in img.GetMetaDataKeys()}))
    sitk.WriteImage(labels(), str(tmp_path / "labels.nii.gz"))
    (tmp_path / "labels.json").write_text(json.dumps({str(k): v for k, v in LABELS_MAP.items()}))
    sitk.WriteImage(ct(), str(tmp_path / "ct.nii.gz"))
    return [str(tmp_path / "spect.nii.gz"), "-l", str(tmp_path / "labels.nii.gz"), "--ct", str(tmp_path / "ct.nii.gz")]


def test_cli_engine_time_model(tmp_path):
    args = _files(tmp_path)
    out = tmp_path / "res.json"
    teff = [f"--teff={r}:{v}" for r, v in TEFF_ALL.items()]
    result = CliRunner().invoke(main, ["dose", *args, "--engine", "ldm", "--time-model", "teff", *teff, "-o", str(out)])
    assert result.exit_code == 0, result.output
    rois = json.loads(out.read_text())["rois"]
    assert rois["Liver"]["time_model"] == "teff" and rois["Liver"]["dose_engine"] == "ldm"
    assert not (tmp_path / "res_dose.nii.gz").exists()  # per-ROI factor: no dose image
    # the same as the API
    api = compute_roi_dose_file(image_path=args[0], labels_path=args[2], ct_path=args[4], engine="ldm",
                                time_model="teff", method_params={r: {"teff": v} for r, v in TEFF_ALL.items()})
    assert api["Liver"]["mean_dose_gy"] == pytest.approx(rois["Liver"]["mean_dose_gy"], rel=1e-12)


def test_cli_engine_preset_pair_writes_dose_image(tmp_path):
    args = _files(tmp_path)
    out = tmp_path / "rate.nii.gz"
    result = CliRunner().invoke(main, ["dose", *args, "--engine", "ldm", "--time-model", "rate", "-o", str(out)])
    assert result.exit_code == 0, result.output
    assert json.loads((tmp_path / "rate.json").read_text())["unit"] == "gy/h"


@pytest.mark.parametrize(
    "extra,match",
    [
        (["-m", "madsen2018", "--engine", "svalue", "--time-model", "teff"], "either a method"),
        (["--engine", "svalue"], "go together"),
        (["--engine", "ldm", "--time-model", "rate", "--dose-rate"], "use --time-model rate"),
    ],
)
def test_cli_errors(tmp_path, extra, match):
    result = CliRunner().invoke(main, ["dose", *_files(tmp_path), *extra])
    assert result.exit_code != 0
    assert match in result.output


def test_dose_list_pairs():
    result = CliRunner().invoke(main, ["dose-list"])
    assert result.exit_code == 0
    assert "madsen2018      svalue         x teff" in result.output
    assert "Engine x time model pairs" in result.output
    assert "ldm             physical (= ldm), tia (= ldm), rate (= ldm --dose-rate), hanscheid2018, teff" in result.output
