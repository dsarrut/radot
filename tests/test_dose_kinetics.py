"""radot dose --dose-rate-map --kinetics (hybrid): one dose-rate map at a time point of a radot integrate
table, the ROI kinetics from the table, D = Ḋ(t) · TIA / A(t). Equivalence with the fit first under a
fixed geometry (whatever the time point of the map), the results, and the errors."""

import json
import logging

import pytest
from click.testing import CliRunner

from radot.cli import main
from radot.dose import compute_roi_dose_file
from radot.integrate import read_integrate

from test_integrate_fit_after import TIMES, _dose_rates, _gy_per_mbq_h, _study, _write  # noqa: F401


def _table(tmp_path, images, labels, name="tia.json", extra=()):
    out = tmp_path / name
    r = CliRunner().invoke(main, ["integrate", *map(str, images), "-l", str(labels), "--model", "f2",
                                  "--error-model", "proportional", "-o", str(out), *extra])
    assert r.exit_code == 0, r.output
    return out


def _dose(image, labels, ct, rate_map, table, extra=()):
    return CliRunner().invoke(main, ["dose", str(image), "-l", str(labels), "--ct", str(ct), "--dose-rate-map",
                                     str(rate_map), "--kinetics", str(table), *extra])


@pytest.mark.parametrize("dc", ["start", "admin"])
@pytest.mark.parametrize("k", [0, 2, 3])
def test_hybrid_equals_fit_first_with_a_fixed_geometry(tmp_path, dc, k):
    """Map = LDM dose rate at time point k (absolute, gy/h): D = Gy/MBq.h x TIA for every k."""
    images, labels, cts = _study(tmp_path, decay_correction=dc)
    table = _table(tmp_path, images, labels)
    rate_map = _dose_rates(tmp_path, images[k:k + 1], cts[k:k + 1])[0]
    out = tmp_path / "dose.json"
    r = _dose(images[k], labels, cts[k], rate_map, table, ["-o", str(out)])
    assert r.exit_code == 0, r.output
    res = json.loads(out.read_text())["rois"]["Liver"]
    tia = read_integrate(table)["rois"]["Liver"]
    assert res["mean_dose_gy"] == pytest.approx(tia["tia_mbq_h"] * _gy_per_mbq_h(50.0), rel=1e-5)
    assert res["tia_mbq_h"] == pytest.approx(tia["tia_mbq_h"])
    assert res["activity_mbq"] == pytest.approx(tia["activities_mbq"][k], rel=1e-5)
    assert res["kinetics_time_h"] == pytest.approx(TIMES[k])
    assert res["tia_model"] == tia["model"]
    assert res["mean_dose_fit_se_gy"] == pytest.approx(res["mean_dose_gy"] * tia["tia_se_mbq_h"] / tia["tia_mbq_h"])
    assert res["dose_engine"] == "map"


def test_hybrid_python_api_and_method(tmp_path):
    images, labels, cts = _study(tmp_path)
    table = _table(tmp_path, images, labels)
    rate_map = _dose_rates(tmp_path, images[2:3], cts[2:3])[0]
    res = compute_roi_dose_file(image_path=images[2], labels_path=labels, ct_path=cts[2], method="kinetics",
                                dose_rate_map_path=rate_map, kinetics_path=table)
    tia = read_integrate(table)["rois"]["Liver"]["tia_mbq_h"]
    assert res["Liver"]["mean_dose_gy"] == pytest.approx(tia * _gy_per_mbq_h(50.0), rel=1e-5)
    # -m kinetics on the command line is accepted (the same)
    assert _dose(images[2], labels, cts[2], rate_map, table, ["-m", "kinetics"]).exit_code == 0


def test_hybrid_errors(tmp_path):
    images, labels, cts = _study(tmp_path)
    table = _table(tmp_path, images, labels)
    rate_map = _dose_rates(tmp_path, images[2:3], cts[2:3])[0]

    def err(r, text):
        assert r.exit_code != 0 and text in r.output, r.output

    # another time integration with --kinetics
    err(_dose(images[2], labels, cts[2], rate_map, table, ["-m", "hanscheid2018"]), "remove -m hanscheid2018")
    # a dose rate
    err(_dose(images[2], labels, cts[2], rate_map, table, ["--dose-rate"]), "remove --dose-rate")
    # no map
    r = CliRunner().invoke(main, ["dose", str(images[2]), "-l", str(labels), "--kinetics", str(table)])
    err(r, "needs a dose-rate map")
    # the image is not a time point of the table
    table_234 = _table(tmp_path, images[1:], labels, name="tia_234.json")
    rate_map_1 = _dose_rates(tmp_path, images[:1], cts[:1])[0]
    err(_dose(images[0], labels, cts[0], rate_map_1, table_234), "not a time point of the table")
    # other labels at this time point than in the table
    import SimpleITK as sitk

    lab = sitk.GetArrayFromImage(sitk.ReadImage(str(labels)))
    lab[2, 2, 2] = 0
    other = _write(tmp_path / "labels_other.nii.gz", lab, {"1": "Liver"})
    err(_dose(images[2], other, cts[2], rate_map, table), "other images or labels")
    # a dose-rate table (fit after) is not a kinetics table
    rates = _dose_rates(tmp_path, images, cts)
    dr_table = tmp_path / "dr.json"
    args = ["integrate", *map(str, rates), "-l", str(labels), "--model", "f2", "--error-model", "proportional",
            "-o", str(dr_table)]
    for c in cts:
        args += ["--ct", str(c)]
    r = CliRunner().invoke(main, args)
    assert r.exit_code == 0, r.output
    err(_dose(images[2], labels, cts[2], rate_map, dr_table), "table of activity images")
    # another radionuclide
    doc = json.loads(table.read_text())
    doc["radionuclide"] = "Y90"
    y90 = tmp_path / "tia_y90.json"
    y90.write_text(json.dumps(doc))
    err(_dose(images[2], labels, cts[2], rate_map, y90), "radionuclide")
    # Teff is not used by the hybrid
    err(_dose(images[2], labels, cts[2], rate_map, table, ["--teff", "Liver:50"]), "teff")

def test_hybrid_roi_not_in_table(tmp_path, caplog):
    """A ROI of the labels missing from the table: error when requested, else skipped with a WARNING."""
    import numpy as np
    import SimpleITK as sitk

    images, labels, cts = _study(tmp_path)
    lab = sitk.GetArrayFromImage(sitk.ReadImage(str(labels)))
    lab[6, 6, 6] = 2
    two = _write(tmp_path / "labels2.nii.gz", lab.astype(np.uint8), {"1": "Liver", "2": "Spleen"})
    # activity in the spleen voxel too
    for img in images:
        arr = sitk.GetArrayFromImage(sitk.ReadImage(str(img)))
        arr[6, 6, 6] = 1e5
        out = sitk.GetImageFromArray(arr)
        out.CopyInformation(sitk.ReadImage(str(img)))
        sitk.WriteImage(out, str(img))
    table = _table(tmp_path, images, two, extra=["--rois", "Liver"])
    rate_map = _dose_rates(tmp_path, images[2:3], cts[2:3])[0]
    out = tmp_path / "dose.json"
    with caplog.at_level(logging.WARNING, logger="radot"):
        r = _dose(images[2], two, cts[2], rate_map, table, ["-o", str(out)])
    assert r.exit_code == 0, r.output
    assert set(json.loads(out.read_text())["rois"]) == {"Liver"}
    assert "Spleen" in caplog.text and "not in the kinetics table" in caplog.text
    r = _dose(images[2], two, cts[2], rate_map, table, ["--rois", "Spleen"])
    assert r.exit_code != 0 and "not in the kinetics table" in r.output
