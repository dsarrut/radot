"""The one dose run: an engine × a time model over the ROIs of a label image (docs 6c).

D_ROI = Ḋ_ROI(t) · f_ROI. Masses from the CT density (else water, one WARNING), ROI value of a voxel
engine = mass-weighted mean, result keys, verbose log and Teff sources are written here only.
"""

import logging
from typing import Any, Dict, List, Optional
import numpy as np
import SimpleITK as sitk

from radot.db import OrganNotFoundError
from radot.dose.engines import hanscheid2017_rate, ldm_rate, svalue_rate
from radot.dose.models import log_teff_sources
from radot.dose.presets import ROI_ENGINES, VOXEL_ENGINES
from radot.dose.time_models import (
    TEFF_TIME_MODELS,
    VOXEL_TIME_MODELS,
    kinetics_factor_s,
    teff_method,
    time_factor_s,
)

logger = logging.getLogger("radot")

# Verbose log: method names, and the formula of each engine and time model
METHOD_DISPLAY = {
    "hanscheid2017": "Hanscheid 2017",
    "hanscheid2018": "Hanscheid 2018",
    "madsen2018": "Madsen 2018",
    "svalue": "S-value (TIA input)",
    "ldm": "LDM",
    "kinetics": "kinetics (hybrid)",
}
ENGINE_FORMULA = {
    "svalue": "A * S / mass_scaling / 1000",
    "hanscheid2017": "0.125 * ln2 * C / 3600",
    "ldm": "mass-weighted mean of A * Delta_local / m",
    "map": "mass-weighted mean of map * A_image / A_map",
}
TIME_FORMULA = {
    "tia": "1",
    "physical": "exp(lambda * t) / lambda",
    "hanscheid2018": "Teff * 3600 / ln2",
    "teff": "exp(k * t) / k, k = ln2 / Teff",
    "kinetics": "TIA / A(t_k)",
    "rate": "3600 (Gy/h)",
}


def _organ_not_found(e: OrganNotFoundError, roi_name: str, requested: bool) -> None:
    """Generic loop: skipped with a WARNING; an explicitly requested ROI is an error."""
    if not requested:
        logger.warning(f"Skipping dosimetry for ROI '{roi_name}': {e}")
        return
    raise ValueError(
        f"Dosimetry Halt: {e}\n"
        "Note: OpenDose lacks a single 'Skeleton' compartment and instead requires specific cortical/spongiosa targets.\n"
        "To proceed: rename the ROI in the labels sidecar to an OpenDose organ (radot roi match), remove it "
        "from --rois, or use a method without S-values (hanscheid2017 for Lu177, ldm, or --dose-rate-map)."
    ) from e


def _roi_candidates(engine: str, labels_arr: np.ndarray, labels_map: Dict[int, str], rois):
    """(label, name) of the ROIs to compute. ROI engines: every label of the image, in label order (a label
    without a name is 'unknown_<id>', skipped as an organ not found); voxel engines: the named labels."""
    if engine in ROI_ENGINES:
        pairs = [(int(v), labels_map.get(v, f"unknown_{v}")) for v in sorted(np.unique(labels_arr)) if v != 0]
    else:
        pairs = list(labels_map.items())
    return [(v, n) for v, n in pairs if not rois or n in rois]


def run_dose(
    *,
    method: str,
    engine: str,
    time_model: str,
    image: sitk.Image,
    image_arr: np.ndarray,
    isotope: str,
    time_from_injection_h: Optional[float],
    labels: Optional[sitk.Image] = None,
    labels_map: Optional[Dict[int, str]] = None,
    rois: Optional[List[str]] = None,
    ct_arr: Optional[np.ndarray] = None,
    method_params: Optional[Dict[str, Any]] = None,
    rate_arr: Optional[np.ndarray] = None,
    hu_threshold: Optional[float] = None,
    cascade: bool = False,
    kinetics: Optional[dict] = None,
    kinetics_index: Optional[int] = None,
    unc_arr: Optional[np.ndarray] = None,
    beta_range_mm: Optional[float] = None,
    engine_notes: Optional[Dict[str, Any]] = None,
    verbose: bool = False,
) -> Any:
    """
    Dose of the method (preset name, also used for the Teff defaults and the dose image) with an engine and
    a time model (presets.engine_and_time_model).
    - image_arr: activity in Bq per voxel at the acquisition time, or TIA in Bq.s per voxel (time model tia)
    - rate_arr: the voxel rate of the map engine (Gy/s, or Gy per s of time factor for a TIA), already scaled
    - method 'ldm' returns (results, dose image), or the dose image without labels; others the results
    """
    from radot.stats import density_map_g_ml

    spacing = image.GetSpacing()
    voxel_volume_ml = (spacing[0] * spacing[1] * spacing[2]) / 1000.0
    voxel_mass_g = voxel_volume_ml * density_map_g_ml(ct_arr, image_arr.shape)  # CT, else water + WARNING

    if engine == "ldm":
        rate_arr = ldm_rate(
            image_arr, voxel_mass_g, isotope, ct_arr, -800.0 if hu_threshold is None else hu_threshold, cascade
        )

    dose_image = None
    if method.lower() == "ldm":
        # one factor for every voxel (physical, tia, rate)
        assert engine in VOXEL_ENGINES and time_model in VOXEL_TIME_MODELS, (engine, time_model)
        factor, _ = time_factor_s(time_model, method, None, method_params, time_from_injection_h, isotope)
        dose_image = sitk.GetImageFromArray((rate_arr * factor).astype(np.float32))
        dose_image.CopyInformation(image)
        dose_image.SetMetaData("unit", "gy/h" if time_model == "rate" else "gy")
        dose_image.SetMetaData("modality", "dose")
        if labels is None:
            return dose_image

    labels_arr = sitk.GetArrayFromImage(labels)
    phantom = (method_params or {}).get("phantom")
    results = {}
    for label_val, roi_name in _roi_candidates(engine, labels_arr, labels_map or {}, rois):
        mask = labels_arr == label_val
        if not np.any(mask):
            continue
        if kinetics is not None and roi_name not in kinetics["rois"]:
            if rois:
                raise ValueError(f"--kinetics: ROI '{roi_name}' is requested but not in the kinetics table.")
            logger.warning(f"--kinetics: ROI '{roi_name}' not in the kinetics table: skipped.")
            continue
        roi_mass_g = float(np.sum(voxel_mass_g[mask]))
        roi_volume_ml = float(np.sum(mask) * voxel_volume_ml)
        a_mbq = float(np.sum(image_arr[mask]) / 1e6)  # MBq at the acquisition time, or MBq.s (TIA)

        # time factor first: a missing Teff is an error even for a ROI the engine would skip
        extra: Dict[str, Any] = {}
        if time_model == "kinetics":
            factor, extra = kinetics_factor_s(kinetics, kinetics_index, roi_name, a_mbq, time_from_injection_h)
            teff = None
        else:
            factor, teff = time_factor_s(time_model, method, roi_name, method_params, time_from_injection_h, isotope)

        notes = dict(engine_notes or {})
        if engine == "svalue":
            try:
                rate, n = svalue_rate(a_mbq, roi_name, roi_mass_g, phantom, isotope)
            except OrganNotFoundError as e:
                _organ_not_found(e, roi_name, requested=bool(rois))
                continue
            notes.update(n)
        elif engine == "hanscheid2017":
            rate, n = hanscheid2017_rate(image_arr, mask, voxel_volume_ml)
            notes.update(n)
        else:
            rate = float(np.sum(rate_arr[mask] * voxel_mass_g[mask]) / roi_mass_g) if roi_mass_g > 0 else 0.0

        res: Dict[str, Any] = {}
        if time_model == "rate":
            res["mean_dose_rate_gyh"] = rate * factor
        else:
            res["mean_dose_gy"] = rate * factor
        res["roi_mass_g"] = roi_mass_g
        res["roi_volume_ml"] = roi_volume_ml
        if time_model == "tia":
            res["tia_mbq_s"] = a_mbq
            res["tia_mbq_h"] = a_mbq / 3600.0
        else:
            res["mean_dose_rate_gys"] = rate  # engine value: the dose rate at the acquisition time
        if time_model == "kinetics":
            res.update(extra)
            se, tia = extra["tia_se_mbq_h"], extra["tia_mbq_h"]
            # part of the dose uncertainty from the TIA fit only (map and mass not included)
            res["mean_dose_fit_se_gy"] = None if se is None else res["mean_dose_gy"] * se / tia
        elif time_model not in ("tia", "rate"):
            res["roi_teff_h"] = teff
        if unc_arr is not None:
            from radot.dose.rate_map import map_roi_uncertainty

            rel = map_roi_uncertainty(rate_arr, unc_arr, voxel_mass_g, mask, spacing, beta_range_mm)
            res["map_unc_rel"] = rel
            if time_model == "rate":
                res["mean_dose_rate_map_se_gyh"] = None if rel is None else rel * res["mean_dose_rate_gyh"]
            else:
                res["mean_dose_map_se_gy"] = None if rel is None else rel * res["mean_dose_gy"]
        res["dose_engine"] = engine
        res["time_model"] = time_model
        results[roi_name] = res

        if verbose or logger.isEnabledFor(logging.DEBUG):
            name = METHOD_DISPLAY.get(method.lower(), method)
            lines = [
                f"\nDosimetry calculation log for ROI '{roi_name}' using {name}"
                + (" with a dose-rate map:" if engine == "map" else ":"),
                f"  - Engine: {engine}, time model: {time_model}",
                f"  - Radionuclide: {isotope}",
                f"  - ROI Volume: {roi_volume_ml:.3f} mL ({int(np.sum(mask))} voxels)",
                f"  - ROI Mass: {roi_mass_g:.3f} g ({'CT density' if ct_arr is not None else 'water density'})",
                f"  - ROI {'TIA' if time_model == 'tia' else 'activity'}: {a_mbq:.4e} "
                f"{'MBq.s' if time_model == 'tia' else 'MBq'}",
            ]
            lines += [f"  - {k}: {v}" for k, v in notes.items()]
            lines.append(f"  - Engine value: {rate:.4e} Gy/s" + (" (per s of time factor)" if time_model == "tia" else ""))
            if teff is not None:
                lines.append(f"  - Effective half-life (Teff): {teff:.3f} h")
            lines.append(f"  - Time factor: {factor:.6e} s")
            lines.append(f"  - Formula: {ENGINE_FORMULA[engine]} * {TIME_FORMULA[time_model]}")
            lines += [f"  - {k}: {v}" for k, v in res.items() if k.startswith(("mean_dose", "map_unc"))]
            (logger.info if verbose else logger.debug)("\n".join(lines))

    if time_model in TEFF_TIME_MODELS:
        log_teff_sources(teff_method(method.lower(), time_model), results.keys(), method_params, time_from_injection_h, isotope)
    if dose_image is not None:
        return results, dose_image
    return results
