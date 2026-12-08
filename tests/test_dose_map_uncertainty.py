"""ROI statistical uncertainty from the uncertainty image of a dose-rate map (--dose-rate-map-uncertainty)."""

import json
import logging

import numpy as np
import pytest
import SimpleITK as sitk
from click.testing import CliRunner

from radot.cli import main
from radot.dose import compute_roi_dose, read_results

ROI = "Liver"
SIZE, SPACING, SIDE = 10, 2.0, 6  # 10^3 voxels of 2 mm, a 6^3 voxel cube ROI (12 mm side)
N = SIDE**3
EPS = 0.05  # voxel relative uncertainty
# Mean chord of the cube: 4 V / S, with S the voxel-face area times 2/3 (uncertainty.roi_mean_chord_mm)
CHORD_MM = 4 * (SIDE * SPACING) ** 3 / (6 * (SIDE * SPACING) ** 2 * 2 / 3)
NU_PHOTONS = 1 + CHORD_MM / SPACING  # 7
NU_Y90 = (1 + 4.0 / SPACING) ** 3  # mean beta range 4 mm: 27, larger than the photon cluster


def grid(image, pixel=sitk.sitkFloat32):
    img = sitk.Image([SIZE] * 3, pixel)
    img.SetSpacing((SPACING,) * 3)
    return img


def make_activity(isotope="Lu177"):
    image = grid(None)
    image.SetMetaData("unit", "bq")
    image.SetMetaData("decay_correction", "start")
    image.SetMetaData("time_from_injection", "24")
    image.SetMetaData("radionuclide", isotope)
    image.SetMetaData("sex", "male")
    arr = np.zeros((SIZE,) * 3, np.float32)
    arr[2 : 2 + SIDE, 2 : 2 + SIDE, 2 : 2 + SIDE] = 1e6
    out = sitk.GetImageFromArray(arr)
    out.CopyInformation(image)
    for k in image.GetMetaDataKeys():
        out.SetMetaData(k, image.GetMetaData(k))
    return out


def make_labels():
    arr = np.zeros((SIZE,) * 3, np.uint16)
    arr[2 : 2 + SIDE, 2 : 2 + SIDE, 2 : 2 + SIDE] = 1
    out = sitk.GetImageFromArray(arr)
    out.SetSpacing((SPACING,) * 3)
    return out


def make_map(value=1e-6, eps=EPS):
    rate = sitk.GetImageFromArray(np.full((SIZE,) * 3, value, np.float32))
    rate.SetSpacing((SPACING,) * 3)
    rate.SetMetaData("unit", "gy/s")
    unc = sitk.GetImageFromArray(np.full((SIZE,) * 3, eps, np.float32))
    unc.SetSpacing((SPACING,) * 3)
    return rate, unc


def dose(isotope="Lu177", **kw):
    rate, unc = make_map()
    args = dict(
        image=make_activity(isotope), labels=make_labels(), labels_map={1: ROI}, method="hanscheid2018",
        isotope=isotope, dose_rate_map=rate, dose_rate_map_activity_mbq=float(N), dose_rate_map_uncertainty=unc,
    )
    args.update(kw)
    return compute_roi_dose(**args)


def test_map_uncertainty_photon_model():
    # Lu177: the photon cluster (mean chord) is larger than the beta one: eps * sqrt(nu / N)
    r = dose()[ROI]
    assert r["map_unc_rel"] == pytest.approx(EPS * np.sqrt(NU_PHOTONS / N), rel=1e-6)
    assert r["mean_dose_map_se_gy"] == pytest.approx(r["map_unc_rel"] * r["mean_dose_gy"])
    # the time integration does not change the relative uncertainty
    r2 = dose(method="madsen2018", teff_params={ROI: 60.0})[ROI]
    assert r2["map_unc_rel"] == pytest.approx(r["map_unc_rel"])


def test_map_uncertainty_electron_model_when_larger():
    # Y90 (mean beta range 4 mm, 2 mm voxels): the electron cluster is the larger one
    r = dose("Y90")[ROI]
    assert r["map_unc_rel"] == pytest.approx(EPS * np.sqrt(NU_Y90 / N), rel=1e-6)


def test_map_uncertainty_no_beta_range(caplog):
    # No mean beta range (Ac225): photon model only, with a WARNING
    with caplog.at_level(logging.WARNING, logger="radot"):
        r = dose("Ac225")[ROI]
    assert r["map_unc_rel"] == pytest.approx(EPS * np.sqrt(NU_PHOTONS / N), rel=1e-6)
    assert "photon correlation model only" in caplog.text


def test_map_uncertainty_dose_rate_and_zero_map():
    r = dose(dose_rate=True)[ROI]
    assert r["mean_dose_rate_map_se_gyh"] == pytest.approx(r["map_unc_rel"] * r["mean_dose_rate_gyh"])
    assert "mean_dose_map_se_gy" not in r
    zero, unc = make_map(value=0.0)
    r = dose(dose_rate_map=zero, dose_rate_map_uncertainty=unc)[ROI]
    assert r["map_unc_rel"] is None and r["mean_dose_map_se_gy"] is None


def test_map_uncertainty_mass_weighted():
    # The ROI mean is mass-weighted: a voxel uncertainty on a heavier voxel counts more
    rate, unc = make_map()
    arr = np.full((SIZE,) * 3, 0.01, np.float32)
    arr[2, 2, 2] = 0.5  # one noisy voxel in the ROI
    unc = sitk.GetImageFromArray(arr)
    unc.SetSpacing((SPACING,) * 3)
    ct_arr = np.zeros((SIZE,) * 3, np.int16)
    light = dose(dose_rate_map_uncertainty=unc)[ROI]["map_unc_rel"]
    ct_arr[2, 2, 2] = 1000  # density 2 in the noisy voxel
    ct = sitk.GetImageFromArray(ct_arr)
    ct.SetSpacing((SPACING,) * 3)
    heavy = dose(dose_rate_map_uncertainty=unc, ct_image=ct)[ROI]["map_unc_rel"]
    assert heavy > light


def test_map_uncertainty_errors():
    rate, unc = make_map()
    with pytest.raises(ValueError, match="only with a dose-rate map"):
        dose(dose_rate_map=None, dose_rate_map_activity_mbq=None)
    percent = sitk.GetImageFromArray(np.full((SIZE,) * 3, 5.0, np.float32))
    percent.SetSpacing((SPACING,) * 3)
    with pytest.raises(ValueError, match=r"fraction in \[0, 1\]"):
        dose(dose_rate_map_uncertainty=percent)
    other = sitk.Image(unc)
    other.SetOrigin((1.0, 0.0, 0.0))
    with pytest.raises(ValueError, match="uncertainty grid"):
        dose(dose_rate_map_uncertainty=other)
    with pytest.raises(ValueError, match="needs labels"):
        compute_roi_dose(
            image=make_activity(), method="ldm", isotope="Lu177", dose_rate_map=rate, dose_rate_map_uncertainty=unc
        )


def test_map_uncertainty_cli(tmp_path):
    rate, unc = make_map()
    paths = {k: tmp_path / f"{k}.nii.gz" for k in ("spect", "labels", "map", "unc")}
    sitk.WriteImage(make_activity(), str(paths["spect"]))
    sitk.WriteImage(make_labels(), str(paths["labels"]))
    sitk.WriteImage(rate, str(paths["map"]))
    sitk.WriteImage(unc, str(paths["unc"]))
    (tmp_path / "spect.json").write_text(json.dumps({
        "modality": "spect", "unit": "bq", "radionuclide": "Lu177", "decay_correction": "start",
        "time_from_injection": 24.0, "sex": "male",
    }))
    (tmp_path / "labels.json").write_text(json.dumps({"1": ROI}))
    (tmp_path / "map.json").write_text(json.dumps({"unit": "gy/s", "source_activity_mbq": float(N)}))
    base = ["dose", str(paths["spect"]), "-l", str(paths["labels"]), "-m", "hanscheid2018"]
    out = tmp_path / "dose.json"
    result = CliRunner().invoke(
        main, base + ["--dose-rate-map", str(paths["map"]), "--dose-rate-map-uncertainty", str(paths["unc"]),
                      "-o", str(out)],
    )
    assert result.exit_code == 0, result.output
    assert read_results(out)[ROI]["map_unc_rel"] == pytest.approx(EPS * np.sqrt(NU_PHOTONS / N), rel=1e-6)
    result = CliRunner().invoke(
        main, base + ["--dose-rate-map", str(paths["map"]), "--dose-rate-map-uncertainty", str(paths["unc"])]
    )
    assert result.exit_code == 0, result.output
    assert "Map unc. (%)" in result.output
    # without a map: an error, not ignored
    result = CliRunner().invoke(main, base + ["--dose-rate-map-uncertainty", str(paths["unc"])])
    assert result.exit_code != 0
    assert "only with a dose-rate map" in result.output
    # from a dose config
    cfg = tmp_path / "cfg.json"
    cfg.write_text(json.dumps({"dose_rate_map": "map.nii.gz", "dose_rate_map_uncertainty": "unc.nii.gz"}))
    result = CliRunner().invoke(main, base + ["-c", str(cfg), "-o", str(out)])
    assert result.exit_code == 0, result.output
    assert read_results(out)[ROI]["map_unc_rel"] is not None
