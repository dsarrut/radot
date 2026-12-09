"""
Golden results of every dose path (note: the dose refactor must change no number).

Each case runs one dose computation on small deterministic synthetic inputs and compares the whole result
(ROI table, dose image summary, INFO/WARNING log lines) with tests/data/golden_dose.json.
A deliberate change of a result: regenerate with
    RADOT_GOLDEN_WRITE=1 pytest tests/test_dose_golden.py
and review the diff of the JSON file.
"""

import json
import logging
import os
from pathlib import Path

import numpy as np
import pytest
import SimpleITK as sitk

from radot.dose import compute_roi_dose, compute_roi_dose_mtp, compute_roi_dose_tia_table

GOLDEN = Path(__file__).parent / "data" / "golden_dose.json"
WRITE = os.environ.get("RADOT_GOLDEN_WRITE") == "1"
RTOL = 1e-9

SIZE = (12, 10, 8)  # x, y, z
SPACING = (4.0, 4.0, 5.0)
LABELS_MAP = {1: "Liver", 2: "Left kidney", 3: "Spleen", 4: "Lesion_1"}
ROIS = list(LABELS_MAP.values())
T_H = 24.0
TIMES_H = [4.0, 24.0, 96.0]
TEFF_ALL = {"Liver": 70.0, "Left kidney": 50.0, "Spleen": 60.0, "Lesion_1": 80.0}
# per ROI clearance for the multi-time-point images (h)
CLEARANCE_H = {1: 60.0, 2: 40.0, 3: 55.0, 4: 90.0}


def _shape():
    return SIZE[::-1]  # numpy z, y, x


def _image(arr, meta=None, pixel=np.float32):
    img = sitk.GetImageFromArray(arr.astype(pixel))
    img.SetSpacing(SPACING)
    img.SetOrigin((-20.0, 10.0, 3.5))
    for k, v in (meta or {}).items():
        img.SetMetaData(k, str(v))
    return img


def labels_arr():
    a = np.zeros(_shape(), np.uint16)
    a[1:7, 1:8, 1:7] = 1  # liver
    a[1:5, 2:6, 8:11] = 2  # left kidney
    a[5:7, 6:9, 8:11] = 3  # spleen
    a[3:5, 2:4, 3:5] = 4  # lesion inside the liver box
    return a


def labels():
    return _image(labels_arr(), pixel=np.uint16)


def ct():
    rng = np.random.default_rng(7)
    hu = rng.normal(40.0, 30.0, _shape())
    hu[0, :, :] = -1000.0  # air slab, outside the ROIs
    hu[2, 3, 4] = -850.0  # one low-density voxel in the liver (HU threshold)
    hu[4, 5, 5] = -600.0  # kept by the default threshold (-800), removed by -500
    return _image(hu, pixel=np.int16)


def activity_bq(scale=1.0):
    """Bq per voxel at the acquisition time, ROI-dependent, with a small background."""
    rng = np.random.default_rng(11)
    lab = labels_arr()
    level = {0: 2e3, 1: 4e5, 2: 9e5, 3: 6e5, 4: 3e6}
    a = np.vectorize(level.get)(lab).astype(np.float64)
    return a * rng.uniform(0.7, 1.3, a.shape) * scale


def meta(unit, time_h=T_H, decay="start", sex="male", iso="Lu177"):
    m = {"unit": unit, "sex": sex, "radionuclide": iso}
    if unit in ("bq", "bqml"):
        m["decay_correction"] = decay
        m["time_from_injection"] = time_h
    return m


def spect(unit="bq", **kw):
    a = activity_bq()
    vox_ml = SPACING[0] * SPACING[1] * SPACING[2] / 1000.0
    if unit == "bqml":
        a = a / vox_ml
    if unit in ("bqs", "bqsml"):
        a = a * 3600.0 * 80.0  # TIA, Bq.s
        if unit == "bqsml":
            a = a / vox_ml
    return _image(a, meta(unit, **kw))


def rate_map(activity_mbq=10.0, unit="gy/s"):
    """A smooth synthetic dose-rate map for activity_mbq distributed like the image."""
    a = activity_bq()
    k = np.ones((3, 3, 3)) / 27.0
    from scipy.ndimage import convolve

    m = convolve(a, k, mode="nearest") / a.sum() * activity_mbq * 1e6 * 3e-9
    img = _image(m, {"unit": unit, "source_activity_mbq": activity_mbq})
    return img


def map_uncertainty():
    rng = np.random.default_rng(3)
    return _image(rng.uniform(0.01, 0.2, _shape()))


def kinetics_table():
    """radot integrate table consistent with spect() at T_H (start decay correction)."""
    a = activity_bq()
    lab = labels_arr()
    rois = {}
    for lid, name in LABELS_MAP.items():
        a_mbq = float(a[lab == lid].sum() / 1e6)
        k = np.log(2) / TEFF_ALL[name]
        acts = [a_mbq * np.exp(-k * (t - T_H)) for t in TIMES_H]
        tia_mbq_h = a_mbq * np.exp(k * T_H) / k
        rois[name] = {"activities_mbq": acts, "tia_mbq_h": tia_mbq_h, "tia_mbq_s": tia_mbq_h * 3600.0,
                      "tia_se_mbq_h": 0.05 * tia_mbq_h, "model": "f2"}
    return {"radot_integrate": 1, "quantity": "activity", "radionuclide": "Lu177", "sex": "male",
            "times_h": TIMES_H, "rois": rois}


def mtp_images():
    a0 = activity_bq()
    lab = labels_arr()
    lam = np.log(2) / 159.5  # Lu177 physical, h
    out = []
    for t in TIMES_H:
        f = np.ones_like(a0)
        for lid, teff in CLEARANCE_H.items():
            # uptake then clearance, decay included (activity at the acquisition time)
            f[lab == lid] = (1 - np.exp(-t / 2.0)) * np.exp(-np.log(2) / teff * t) * np.exp(-lam * t) * 3.0
        out.append(_image(a0 * f, meta("bq", time_h=t)))
    return out


def common(**kw):
    d = dict(labels=labels(), labels_map=dict(LABELS_MAP), isotope="Lu177", ct_image=ct())
    d.update(kw)
    return d


def teff_params(rois=TEFF_ALL):
    return {r: {"teff": v} for r, v in rois.items()}


# name -> callable returning the result (dict, (dict, image), or image)
CASES = {
    # S-value methods, one time point
    "hanscheid2017": lambda: compute_roi_dose(image=spect(), method="hanscheid2017", **common()),
    "hanscheid2017_teff": lambda: compute_roi_dose(
        image=spect(), method="hanscheid2017", method_params=teff_params({"Liver": 70.0}), **common()),
    "hanscheid2018": lambda: compute_roi_dose(image=spect(), method="hanscheid2018", **common()),
    "hanscheid2018_bqml_admin_female": lambda: compute_roi_dose(
        image=spect("bqml", decay="admin", sex="female"), method="hanscheid2018", **common()),
    "hanscheid2018_teff_rois": lambda: compute_roi_dose(
        image=spect(), method="hanscheid2018", method_params=teff_params({"Liver": 70.0}),
        rois=["Liver", "Left kidney"], **common()),
    "hanscheid2018_no_ct": lambda: compute_roi_dose(image=spect(), method="hanscheid2018", **common(ct_image=None)),
    "hanscheid2018_total_activity": lambda: compute_roi_dose(
        image=spect(), method="hanscheid2018", total_activity_mbq=7000.0, **common()),
    "madsen2018": lambda: compute_roi_dose(
        image=spect(), method="madsen2018", method_params=teff_params(), **common()),
    "svalue_bqs": lambda: compute_roi_dose(image=spect("bqs"), method="svalue", **common()),
    "svalue_bqsml": lambda: compute_roi_dose(image=spect("bqsml"), method="svalue", **common()),
    # LDM
    "ldm": lambda: compute_roi_dose(image=spect(), method="ldm", **common()),
    "ldm_no_ct": lambda: compute_roi_dose(image=spect(), method="ldm", **common(ct_image=None)),
    "ldm_hu_threshold": lambda: compute_roi_dose(image=spect(), method="ldm", hu_threshold=-500.0, **common()),
    "ldm_dose_rate": lambda: compute_roi_dose(image=spect(), method="ldm", dose_rate=True, **common()),
    "ldm_tia": lambda: compute_roi_dose(image=spect("bqs"), method="ldm", **common()),
    "ldm_admin": lambda: compute_roi_dose(image=spect(decay="admin"), method="ldm", **common()),
    "ldm_cascade_ac225": lambda: compute_roi_dose(
        image=spect(iso="Ac225"), method="ldm", cascade=True, **common(isotope="Ac225")),
    "ldm_no_labels": lambda: compute_roi_dose(image=spect(), method="ldm", isotope="Lu177", ct_image=ct()),
    # dose-rate map
    "map_hanscheid2018": lambda: compute_roi_dose(
        image=spect(), method="hanscheid2018", dose_rate_map=rate_map(), **common()),
    "map_madsen2018": lambda: compute_roi_dose(
        image=spect(), method="madsen2018", method_params=teff_params(), dose_rate_map=rate_map(), **common()),
    "map_ldm": lambda: compute_roi_dose(image=spect(), method="ldm", dose_rate_map=rate_map(), **common()),
    "map_ldm_dose_rate": lambda: compute_roi_dose(
        image=spect(), method="ldm", dose_rate=True, dose_rate_map=rate_map(unit="gy/h"), **common()),
    "map_svalue_tia": lambda: compute_roi_dose(image=spect("bqs"), method="svalue", dose_rate_map=rate_map(), **common()),
    "map_ldm_tia": lambda: compute_roi_dose(image=spect("bqsml"), method="ldm", dose_rate_map=rate_map(), **common()),
    "map_absolute": lambda: compute_roi_dose(
        image=spect(), method="hanscheid2018", dose_rate_map=_image(sitk.GetArrayFromImage(rate_map())), **common()),
    "map_uncertainty": lambda: compute_roi_dose(
        image=spect(), method="hanscheid2018", dose_rate_map=rate_map(),
        dose_rate_map_uncertainty=map_uncertainty(), **common()),
    "map_kinetics": lambda: compute_roi_dose(
        image=spect(), method="kinetics", dose_rate_map=rate_map(), kinetics=kinetics_table(), **common()),
    # ROI TIA table, multi-time-point
    "tia_table": lambda: compute_roi_dose_tia_table(
        kinetics_table(), labels=labels(), labels_map=dict(LABELS_MAP), ct_image=ct()),
    "jackson2013": lambda: compute_roi_dose_mtp(
        images=mtp_images(), labels=labels(), labels_map=dict(LABELS_MAP), isotope="Lu177", ct_image=ct(),
        method_params={"phantom": "male"}),
}


def image_summary(img):
    a = sitk.GetArrayFromImage(img).astype(np.float64)
    w = np.arange(a.size, dtype=np.float64).reshape(a.shape) / a.size
    return {
        "sum": float(a.sum()), "max": float(a.max()), "min": float(a.min()), "weighted": float((a * w).sum()),
        "unit": img.GetMetaData("unit") if img.HasMetaDataKey("unit") else None,
        "size": list(img.GetSize()), "spacing": list(img.GetSpacing()), "origin": list(img.GetOrigin()),
    }


def to_json(out):
    if isinstance(out, sitk.Image):
        return {"image": image_summary(out)}
    if isinstance(out, tuple):
        res, img = out
        return {"results": res, "image": image_summary(img)}
    return {"results": out}


def run_case(name, caplog):
    caplog.clear()
    with caplog.at_level(logging.INFO, logger="radot"):
        out = CASES[name]()
    doc = json.loads(json.dumps(to_json(out), default=float))
    doc["logs"] = sorted(f"{r.levelname}: {r.getMessage()}" for r in caplog.records if r.levelno >= logging.INFO)
    return doc


def assert_same(got, ref, where=""):
    if isinstance(ref, dict):
        assert isinstance(got, dict) and set(got) == set(ref), f"{where}: keys {sorted(got)} != {sorted(ref)}"
        for k in ref:
            assert_same(got[k], ref[k], f"{where}.{k}")
    elif isinstance(ref, list):
        assert isinstance(got, list) and len(got) == len(ref), f"{where}: {got} != {ref}"
        for i, (g, r) in enumerate(zip(got, ref)):
            assert_same(g, r, f"{where}[{i}]")
    elif isinstance(ref, float) and not isinstance(ref, bool):
        assert got == pytest.approx(ref, rel=RTOL, abs=1e-300), f"{where}: {got} != {ref}"
    else:
        assert got == ref, f"{where}: {got!r} != {ref!r}"


@pytest.fixture(scope="module")
def golden():
    if WRITE:
        doc = {}
        yield doc
        GOLDEN.parent.mkdir(exist_ok=True)
        GOLDEN.write_text(json.dumps(doc, indent=1, sort_keys=True) + "\n")
    else:
        yield json.loads(GOLDEN.read_text())


@pytest.mark.parametrize("name", list(CASES))
def test_dose_golden(name, golden, caplog):
    got = run_case(name, caplog)
    if WRITE:
        golden[name] = got
        return
    assert name in golden, f"no golden result for '{name}': regenerate (RADOT_GOLDEN_WRITE=1)"
    assert_same(got, golden[name], name)


def test_golden_covers_every_case(golden):
    if not WRITE:
        assert set(golden) == set(CASES)
