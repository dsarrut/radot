#!/usr/bin/env python3
"""
SNMMI challenge task 4: absorbed doses from the 4 SPECT/CT and the VOIs of each time point (time
integration + dose).

For each patient, VOI and time-integration method (METHODS), the radot chain fit first at ROI level:
- `radot integrate`: the VOI activity at each time point (mask of that scan, activity at the
  acquisition time: patient A is decay-corrected to the injection), then the TIA;
- organs: `radot dose -m svalue` on the TIA table (OpenDose self S-value, mass from the CT of time
  point 1, as T5);
- every VOI (lesions have no S-value): `ldm_scaled` = the T5 radot LDM dose of the VOI × TIA(T4) /
  TIA(T5 map), i.e. the radot LDM dose per unit TIA of the same VOI and CT (results/t5_radot.json);
- every VOI, fit after: `ldm_fit_after` = `radot dose -m ldm --dose-rate` at each time point with the CT
  of that time point, then `radot integrate` of the VOI mean dose rate (mass-weighted, CT of each time
  point) with the same method. The dose-rate images are written next to the converted data (never
  committed).
- every VOI, fit after with Monte Carlo (when run_gate.py --scan k has run for the 4 time points):
  `gate_fit_after` = as `ldm_fit_after`, with the GATE map of each time point
  (`radot dose -m ldm --dose-rate --dose-rate-map`).
- every VOI, hybrid (same maps): `gate_hybrid` = one GATE map at time point k and the VOI kinetics of the
  `radot integrate` table, `radot dose spect_k --dose-rate-map map_k --kinetics table` (D = Ḋ(t_k) · TIA /
  A(t_k)), one value per k: one simulation instead of four.

Compared with the participants' T4 doses (challenge_stats.json), and the TIA with the TIA of the
challenge map (T5, made by the organisers). Writes results/t4_radot.json and prints a table. Run
prepare_data.py and t5.py first.
"""

import json
import sys
from pathlib import Path

import numpy as np
import SimpleITK as sitk

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cases import (  # noqa: E402
    CHALLENGE_VOI,
    ORGAN_NAMES,
    PATIENTS,
    RESULTS_DIR,
    SCANS,
    challenge_stats,
    ct_path,
    dose_rate_path,
    gate_dose_rate_path,
    has_t4_nifti,
    mask_path,
    nifti_dir,
    spect_path,
)

from radot.dose import compute_roi_dose, compute_roi_dose_file, compute_roi_dose_tia_table  # noqa: E402
from radot.integrate import integrate_rois  # noqa: E402
from radot.log import configure_logging  # noqa: E402
from radot.resampling import resample_image  # noqa: E402
from run_gate import gate_map_on_source_grid, has_gate  # noqa: E402

# label -> radot integrate options (4 time points: f2 with the noise estimated; f4a without SE)
METHODS = {
    "f2": {"model": "f2", "error_model": "proportional"},
    "f4a": {"model": "f4a", "error_model": "proportional"},
    "trapezoid ramp/phys": {"model": "trapezoid", "head": "ramp", "tail": "phys"},
    "trapezoid extrap/fit2": {"model": "trapezoid", "head": "extrap", "tail": "fit", "tail_points": 2},
}
T5_RESULTS = RESULTS_DIR / "t5_radot.json"
DOSES = ("svalue", "ldm_scaled", "ldm_fit_after", "gate_fit_after")
ISOTOPE = "Lu177"


def read_mask(path: Path) -> np.ndarray:
    return sitk.GetArrayFromImage(sitk.ReadImage(str(path))) > 0


def label_image(mask: np.ndarray, like: sitk.Image) -> sitk.Image:
    img = sitk.GetImageFromArray(mask.astype(np.uint8))
    img.CopyInformation(like)
    return img


def dose_rate_images(name: str):
    """LDM dose rate (Gy/h) at each time point, with the CT of that time point (resampled to the SPECT
    grid); computed once, then read. Returns (images, paths)."""
    paths = []
    for k in SCANS:
        out = dose_rate_path(name, k)
        if not out.exists():
            compute_roi_dose_file(image_path=spect_path(name, k), method="ldm", ct_path=ct_path(name, k),
                                  resample_target="like_activity", dose_rate=True, output_path=out)
        paths.append(out)
    return [sitk.ReadImage(str(x)) for x in paths], paths


def gate_dose_rate_images(name: str):
    """GATE dose rate (Gy/h) at each time point: the map of run_gate.py --scan k (SPECT k as source, CT of
    time point k) scaled to the SPECT total. None when a map is missing. Returns (images, paths)."""
    if not all(has_gate(name, k) for k in SCANS):
        return None
    paths = []
    for k in SCANS:
        out = gate_dose_rate_path(name, k)
        if not out.exists():
            compute_roi_dose_file(image_path=spect_path(name, k), method="ldm", ct_path=ct_path(name, k),
                                  resample_target="like_activity", dose_rate=True,
                                  dose_rate_map_path=gate_map_on_source_grid(name, k), output_path=out)
        paths.append(out)
    return [sitk.ReadImage(str(x)) for x in paths], paths


def gate_maps(name: str):
    """The GATE map of each time point on its SPECT grid (run_gate.py --scan k): list of (image, path), or
    None when a map is missing."""
    if not all(has_gate(name, k) for k in SCANS):
        return None
    paths = [gate_map_on_source_grid(name, k) for k in SCANS]
    return [(sitk.ReadImage(str(x)), x) for x in paths]


def hybrid(doc, spects, spect_paths, labels, roi, cts, maps) -> list:
    """Hybrid dose of one VOI with the map of each time point k and the kinetics of the table (doc)."""
    out = []
    for spect, path, lbl, ct, (rate_map, map_path) in zip(spects, spect_paths, labels, cts, maps):
        r = compute_roi_dose(image=spect, image_path=path, labels=lbl, labels_map={1: roi}, rois=[roi], ct_image=ct,
                             method="kinetics", isotope=ISOTOPE, dose_rate_map=rate_map,
                             dose_rate_map_path=map_path, kinetics=doc)
        out.append(r[roi]["mean_dose_gy"])
    return out


def fit_after(rates, rate_paths, labels, roi, cts, opts) -> dict:
    """radot integrate of the VOI mean dose rate (mass-weighted with the CT of each time point)."""
    try:
        return integrate_rois(rates, labels, image_paths=rate_paths, labels_map={1: roi}, rois=[roi], ct=cts,
                              **opts)["rois"][roi]
    except ValueError as e:
        return {"failed": str(e)}


def voi_t4(spects, spect_paths, masks, ct, roi, is_organ, sex, t5_voi, rates, rate_paths, cts, gate_rates, maps):
    """TIA and doses of one VOI for every method. masks: one boolean array per scan; rates: the LDM dose-rate
    images, cts: the CT of each time point on its SPECT grid (fit after); gate_rates: (images, paths) of the
    GATE dose rates, or None; maps: the GATE map of each time point (hybrid), or None."""
    labels = [label_image(m, s) for m, s in zip(masks, spects)]
    out = {}
    for label, opts in METHODS.items():
        try:
            doc = integrate_rois(spects, labels, image_paths=spect_paths, labels_map={1: roi}, rois=[roi], **opts)
        except ValueError as e:
            out[label] = {"failed": str(e)}
            continue
        after = fit_after(rates, rate_paths, labels, roi, cts, opts)
        r = doc["rois"][roi]
        res = {
            "tia_mbq_h": r["tia_mbq_h"],
            "tia_se_mbq_h": r["tia_se_mbq_h"],
            "activities_mbq": r["activities_mbq"],
            "times_h": r["times_h"],
            "tia_vs_t5_map_pct": 100.0 * (r["tia_mbq_h"] / t5_voi["tia_mbq_h"] - 1.0),
            "ldm_scaled": t5_voi["ldm"] * r["tia_mbq_h"] / t5_voi["tia_mbq_h"],
            "svalue": None,
            "ldm_fit_after": after.get("mean_dose_gy"),
            "ldm_fit_after_se": after.get("mean_dose_se_gy"),
            "masses_g": after.get("masses_g"),
        }
        if "failed" in after:
            res["ldm_fit_after_failed"] = after["failed"]
        if gate_rates is not None:
            g = fit_after(*gate_rates, labels, roi, cts, opts)
            res["gate_fit_after"] = g.get("mean_dose_gy")
            res["gate_fit_after_se"] = g.get("mean_dose_se_gy")
            if "failed" in g:
                res["gate_fit_after_failed"] = g["failed"]
        if maps is not None:
            res["gate_hybrid"] = hybrid(doc, spects, spect_paths, labels, roi, cts, maps)
        if is_organ:
            d = compute_roi_dose_tia_table(doc, labels[0], labels_map={1: roi}, ct_image=ct,
                                           method_params={"phantom": sex}, rois=[roi])[roi]
            res["svalue"] = d["mean_dose_gy"]
            res["svalue_fit_se"] = d["mean_dose_fit_se_gy"]
            res["mass_g"] = d["roi_mass_g"]  # (CT of time point 1)
        out[label] = res
    return out


def run_patient(name: str, t5: dict) -> dict:
    p = PATIENTS[name]
    paths = [spect_path(name, k) for k in SCANS]
    spects = [sitk.ReadImage(str(x)) for x in paths]
    ct = resample_image(sitk.ReadImage(str(nifti_dir(name) / "ct_scan1.nii.gz")), image_type="ct",
                        reference_image=spects[0])
    masks = {v: [read_mask(mask_path(name, k, v)) for k in SCANS] for v in p.organs + p.lesions}
    rates, rate_paths = dose_rate_images(name)
    cts = [resample_image(sitk.ReadImage(str(ct_path(name, k))), image_type="ct", reference_image=s)
           for k, s in zip(SCANS, spects)]
    extra = (rates, rate_paths, cts, gate_dose_rate_images(name), gate_maps(name))
    results = {}
    for v in p.organs:
        roi = ORGAN_NAMES[v]
        results[roi] = voi_t4(spects, paths, masks[v], ct, roi, True, p.sex, t5[roi], *extra)
    no_lesion = []
    for i in range(len(SCANS)):
        m = masks["liver"][i].copy()
        for v in p.lesions:
            m &= ~masks[v][i]
        no_lesion.append(m)
    results["Liver (no lesions)"] = voi_t4(spects, paths, no_lesion, ct, "Liver", True, p.sex,
                                           t5["Liver (no lesions)"], *extra)
    for v in p.lesions:
        results[v.capitalize()] = voi_t4(spects, paths, masks[v], ct, v.capitalize(), False, p.sex,
                                         t5[v.capitalize()], *extra)
    # total kidney: mass-weighted mean of the two kidneys (masses of T5, CT of time point 1)
    kl, kr = results["Kidney_L"], results["Kidney_R"]
    ml, mr = t5["Kidney_L"]["mass_g"], t5["Kidney_R"]["mass_g"]
    total = {}
    for label in METHODS:
        a, b = kl[label], kr[label]
        if "failed" in a or "failed" in b:
            total[label] = {"failed": a.get("failed") or b.get("failed")}
            continue
        total[label] = {
            "tia_mbq_h": a["tia_mbq_h"] + b["tia_mbq_h"],
            "tia_vs_t5_map_pct": 100.0 * ((a["tia_mbq_h"] + b["tia_mbq_h"]) / t5["Kidneys (total)"]["tia_mbq_h"] - 1),
            "svalue": (a["svalue"] * ml + b["svalue"] * mr) / (ml + mr),
            "ldm_scaled": (a["ldm_scaled"] * ml + b["ldm_scaled"] * mr) / (ml + mr),
            "ldm_fit_after": None,
            "gate_fit_after": None,
        }
        for dose in ("ldm_fit_after", "gate_fit_after"):
            if a.get(dose) is not None and b.get(dose) is not None:
                # mass-weighted with the masses of each time point: mean over the time points of the masses
                wl, wr = float(np.mean(a["masses_g"])), float(np.mean(b["masses_g"]))
                total[label][dose] = (a[dose] * wl + b[dose] * wr) / (wl + wr)
        if a.get("gate_hybrid") is not None and b.get("gate_hybrid") is not None:
            # time point k: the masses of that time point
            total[label]["gate_hybrid"] = [(x * wl + y * wr) / (wl + wr) for x, y, wl, wr in
                                           zip(a["gate_hybrid"], b["gate_hybrid"], a["masses_g"], b["masses_g"])]
    results["Kidneys (total)"] = total
    return results


def compare(all_results: dict) -> dict:
    """Add the participants' T4 statistics and the radot difference with their median."""
    for name, results in all_results.items():
        stats = challenge_stats("T4", name)
        for voi, per_method in results.items():
            s = stats[CHALLENGE_VOI[voi]]
            per_method["challenge"] = {k: s[k] for k in ("q1", "median", "q3", "qcd_pct")}
            for label in METHODS:
                r = per_method[label]
                for dose in DOSES:
                    if r.get(dose) is not None:
                        r[f"{dose}_diff_pct"] = 100.0 * (r[dose] / s["median"] - 1.0)
                        r[f"{dose}_in_iqr"] = bool(s["q1"] <= r[dose] <= s["q3"])
                if r.get("gate_hybrid") is not None and r.get("gate_fit_after") is not None:
                    r["gate_hybrid_vs_fit_after_pct"] = [100.0 * (x / r["gate_fit_after"] - 1.0)
                                                         for x in r["gate_hybrid"]]
    return all_results


def print_table(all_results: dict) -> None:
    print(f"\n{'Pat.':4} {'VOI':19} {'method':22} {'TIA vs map':>10} {'svalue (Gy)':>15} {'ldm* (Gy)':>15} "
          f"{'ldm after (Gy)':>15} {'gate after (Gy)':>15} {'T4 median [IQR] (Gy)':>22}")
    for name, results in all_results.items():
        pid = PATIENTS[name].challenge_id
        for voi, per_method in results.items():
            c = per_method["challenge"]
            iqr = f"{c['median']:.2f} [{c['q1']:.2f}-{c['q3']:.2f}]"
            for label in METHODS:
                r = per_method[label]
                if "failed" in r:
                    print(f"{pid:4} {voi:19} {label:22} failed: {r['failed'][:70]}")
                    continue

                def cell(k):
                    if r.get(k) is None:
                        return "-"
                    return f"{r[k]:.2f} ({r[k + '_diff_pct']:+.0f}%){'' if r[k + '_in_iqr'] else ' *'}"

                print(f"{pid:4} {voi:19} {label:22} {r['tia_vs_t5_map_pct']:+9.1f}% {cell('svalue'):>15} "
                      f"{cell('ldm_scaled'):>15} {cell('ldm_fit_after'):>15} {cell('gate_fit_after'):>15} {iqr:>22}")
    print("(TIA vs map: radot T4 TIA vs the TIA of the challenge map in the VOI; ldm*: T5 radot LDM dose x "
          "TIA ratio; ldm after: LDM dose rate per time point with its CT, then integrated; gate after: the same "
          "with the GATE map of each time point; * outside the participants' interquartile range)")


def main() -> None:
    configure_logging(quiet=True)
    if not T5_RESULTS.exists():
        sys.exit(f"No {T5_RESULTS}: run t5.py first.")
    t5 = json.loads(T5_RESULTS.read_text())
    all_results = {}
    for name in PATIENTS:
        if not has_t4_nifti(name):
            sys.exit(f"No converted T4 data for {name}: run prepare_data.py first.")
        all_results[name] = run_patient(name, t5[name])
    compare(all_results)
    print_table(all_results)
    RESULTS_DIR.mkdir(exist_ok=True)
    out = RESULTS_DIR / "t4_radot.json"
    out.write_text(json.dumps(all_results, indent=2))
    print(f"\nSaved {out}")


if __name__ == "__main__":
    main()
