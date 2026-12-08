#!/usr/bin/env python3
"""
SNMMI challenge: single time point (STP) doses at each of the 4 time points, compared with task 4.

For each patient, time point k and VOI (masks and CT of time point k), `radot dose -m hanscheid2018`
(D = Ḋ(t) × 2t / ln 2, Hänscheid 2018: meant for a late time point, t near 1.5 to 2 Teff) with two
dose-rate engines:
- svalue: the VOI activity at the acquisition time × OpenDose self S-value, mass-scaled (organs only);
- gate: the OpenGATE map with SPECT k as source (run_gate.py --scan k), `--dose-rate-map`: the
  mass-weighted mean of the map in the VOI, scaled to the SPECT total (every VOI, cross-doses included),
  with its statistical uncertainty.
The same time model with two engines: the difference between them is the engine (S-value vs Monte
Carlo); the difference with T4 is the time model (one point vs four).

Compared with the participants' T4 doses (challenge_stats.json) and the radot T4 doses (results/
t4_radot.json, f2: `svalue` for the organs, `gate_fit_after` for every VOI). Writes results/stp_radot.json
and prints a table. Run prepare_data.py, run_gate.py --scan k (k = 1..4) and t4.py first.
"""

import json
import sys
from pathlib import Path

import numpy as np
import SimpleITK as sitk

sys.path.insert(0, str(Path(__file__).resolve().parent))
sys.path.insert(1, str(Path(__file__).resolve().parents[1] / "opengate"))
from cases import (  # noqa: E402
    CHALLENGE_VOI,
    ORGAN_NAMES,
    PATIENTS,
    RESULTS_DIR,
    SCANS,
    challenge_stats,
    ct_path,
    has_t4_nifti,
    mask_path,
    spect_path,
)

from radot.dose import compute_roi_dose  # noqa: E402
from radot.log import configure_logging  # noqa: E402
from radot.meta import get_time_from_injection_h  # noqa: E402
from radot.resampling import resample_image  # noqa: E402
from run_gate import gate_dose_rate_map, gate_map_on_source_grid, has_gate  # noqa: E402

ISOTOPE = "Lu177"
METHOD = "hanscheid2018"
ENGINES = ("svalue", "gate")
T4_RESULTS = RESULTS_DIR / "t4_radot.json"
T4_LABEL = "f2"  # radot T4 reference: f2 (bi-exponential, noise estimated)


def read_mask(path: Path) -> np.ndarray:
    return sitk.GetArrayFromImage(sitk.ReadImage(str(path))) > 0


def voi_stp(spect, spect_path_k, ct, mask, roi, is_organ, sex, gate) -> dict:
    """STP dose of one VOI at one time point with each engine. gate: (map, map path, GATE output folder) or
    None."""
    from benchmarks import gate_roi_uncertainty

    labels = sitk.GetImageFromArray(mask.astype(np.uint8))
    labels.CopyInformation(spect)
    common = dict(image=spect, image_path=spect_path_k, labels=labels, labels_map={1: roi}, ct_image=ct,
                  method=METHOD, isotope=ISOTOPE, rois=[roi])
    out = {"svalue": None, "gate": None}
    if is_organ:
        r = compute_roi_dose(**common, method_params={"phantom": sex})[roi]
        out["svalue"] = r["mean_dose_gy"]
        out["mass_g"] = r["roi_mass_g"]
    if gate is not None:
        rate_map, map_path, gate_out = gate
        r = compute_roi_dose(**common, dose_rate_map=rate_map, dose_rate_map_path=map_path)[roi]
        out["gate"] = r["mean_dose_gy"]
        out["gate_unc_pct"] = 100.0 * gate_roi_uncertainty(gate_out, mask, ISOTOPE)
        out["mass_g"] = r["roi_mass_g"]
    return out


def run_scan(name: str, k: int) -> dict:
    p = PATIENTS[name]
    spect = sitk.ReadImage(str(spect_path(name, k)))
    ct = resample_image(sitk.ReadImage(str(ct_path(name, k))), image_type="ct", reference_image=spect)
    gate = None
    if has_gate(name, k):
        map_path = gate_map_on_source_grid(name, k)
        gate = (sitk.ReadImage(str(map_path)), map_path, gate_dose_rate_map(name, k).parent)
    masks = {v: read_mask(mask_path(name, k, v)) for v in p.organs + p.lesions}
    any_lesion = np.zeros_like(masks[p.organs[0]])
    for v in p.lesions:
        any_lesion |= masks[v]
    args = (spect, spect_path(name, k), ct)
    results = {}
    for v in p.organs:
        results[ORGAN_NAMES[v]] = voi_stp(*args, masks[v], ORGAN_NAMES[v], True, p.sex, gate)
    results["Liver (no lesions)"] = voi_stp(*args, masks["liver"] & ~any_lesion, "Liver", True, p.sex, gate)
    for v in p.lesions:
        results[v.capitalize()] = voi_stp(*args, masks[v], v.capitalize(), False, p.sex, gate)
    t_h = get_time_from_injection_h(spect, spect_path(name, k))
    for r in results.values():
        r["time_h"] = t_h
    # total kidney: mass-weighted mean of the two kidneys (masses of this time point)
    kl, kr = results["Kidney_L"], results["Kidney_R"]
    ml, mr = kl["mass_g"], kr["mass_g"]
    results["Kidneys (total)"] = {
        e: None if kl[e] is None else (kl[e] * ml + kr[e] * mr) / (ml + mr) for e in ENGINES
    } | {"mass_g": ml + mr, "time_h": t_h}
    return results


def compare(all_results: dict, t4: dict) -> dict:
    """Add the participants' T4 statistics, the radot T4 doses and the differences with both."""
    for name, per_scan in all_results.items():
        stats = challenge_stats("T4", name)
        for scan_results in per_scan.values():
            for voi, r in scan_results.items():
                s = stats[CHALLENGE_VOI[voi]]
                ref = t4[name][voi][T4_LABEL]
                r["t4_median"] = s["median"]
                r["t4_radot"] = {"svalue": ref.get("svalue"), "gate": ref.get("gate_fit_after")}
                for e in ENGINES:
                    if r[e] is None:
                        continue
                    r[f"{e}_diff_pct"] = 100.0 * (r[e] / s["median"] - 1.0)
                    r[f"{e}_in_iqr"] = bool(s["q1"] <= r[e] <= s["q3"])
                    if r["t4_radot"][e] is not None:
                        r[f"{e}_vs_t4_radot_pct"] = 100.0 * (r[e] / r["t4_radot"][e] - 1.0)
    return all_results


def print_table(all_results: dict) -> None:
    def cell(r, e):
        if r[e] is None:
            return "-"
        return f"{r[e]:.2f} ({r[f'{e}_diff_pct']:+.0f}%){'' if r[f'{e}_in_iqr'] else ' *'}"

    print(f"\n{'Pat.':4} {'VOI':19} {'scan':>4} {'t (h)':>6} {'svalue (Gy)':>15} {'gate (Gy)':>15} {'unc.':>5} "
          f"{'gate/svalue':>11} {'T4 median':>9}")
    for name, per_scan in all_results.items():
        pid = PATIENTS[name].challenge_id
        vois = list(next(iter(per_scan.values())))
        for voi in vois:
            for k, scan_results in per_scan.items():
                r = scan_results[voi]
                ratio = f"{100 * (r['gate'] / r['svalue'] - 1):+.1f}%" if r["svalue"] and r["gate"] else "-"
                unc = f"{r['gate_unc_pct']:.1f}%" if r.get("gate_unc_pct") is not None else "-"
                print(f"{pid:4} {voi:19} {k:>4} {r['time_h']:6.1f} {cell(r, 'svalue'):>15} {cell(r, 'gate'):>15} "
                      f"{unc:>5} {ratio:>11} {r['t4_median']:9.2f}")
    print(f"({METHOD} at each time point; difference with the participants' T4 median; * outside the "
          "participants' interquartile range)")


def main() -> None:
    configure_logging(quiet=True)
    if not T4_RESULTS.exists():
        sys.exit(f"No {T4_RESULTS}: run t4.py first.")
    t4 = json.loads(T4_RESULTS.read_text())
    all_results = {}
    for name in PATIENTS:
        if not has_t4_nifti(name):
            sys.exit(f"No converted T4 data for {name}: run prepare_data.py first.")
        all_results[name] = {f"scan{k}": run_scan(name, k) for k in SCANS}
    compare(all_results, t4)
    print_table(all_results)
    RESULTS_DIR.mkdir(exist_ok=True)
    out = RESULTS_DIR / "stp_radot.json"
    out.write_text(json.dumps(all_results, indent=2))
    print(f"\nSaved {out}")


if __name__ == "__main__":
    main()
