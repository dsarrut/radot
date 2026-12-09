"""Dose from an external dose-rate map (e.g. OpenGATE Monte Carlo)."""

import logging
from typing import List, Optional, Dict, Any, Tuple
import numpy as np
import SimpleITK as sitk
from pathlib import Path

from radot.db import get_physical_half_life_h
from radot.dose.models import log_teff_sources, resolve_teff_h

logger = logging.getLogger("radot")


# Methods accepting an external dose-rate map (e.g. OpenGATE): the map replaces the S-value
# or the local deposition, the method only selects the time integration
DOSE_RATE_MAP_METHODS = ("hanscheid2018", "madsen2018", "ldm", "svalue", "kinetics")
# Hybrid: the map at one time point, the ROI kinetics from a radot integrate table (docs 6c)
KINETICS_METHOD = "kinetics"
# Relative tolerance between the ROI activity of the table at the map time point and the one of the image
KINETICS_ACTIVITY_RTOL = 1e-3
# Tolerance (h) to match the image time with a time point of the table
KINETICS_TIME_ATOL_H = 1e-3


def kinetics_time_index(table: dict, time_h: float, isotope: str) -> int:
    """Index of the image time point in a radot integrate table (activity, same radionuclide). Errors:
    a dose-rate table, another radionuclide, an image time that is not a time point of the table."""
    from radot.db import nuclide_key

    if table.get("quantity", "activity") != "activity":
        raise ValueError(
            "--kinetics needs a radot integrate table of activity images (fit first); this one integrates "
            f"{table.get('quantity')!r}."
        )
    t_iso = table.get("radionuclide")
    if t_iso is None or nuclide_key(t_iso) != nuclide_key(isotope):
        raise ValueError(f"--kinetics: the table radionuclide ({t_iso}) differs from the image ({isotope}).")
    times = [float(t) for t in table.get("times_h") or []]
    for i, t in enumerate(times):
        if abs(t - time_h) <= KINETICS_TIME_ATOL_H:
            return i
    raise ValueError(
        f"--kinetics: the image time ({time_h:.3f} h after injection) is not a time point of the table "
        f"({', '.join(f'{t:.3f}' for t in times)} h): the map and its image must be one of the integrated "
        "time points."
    )
# Dose-rate map units, factor to Gy/s
DOSE_RATE_MAP_UNITS = {"gy/s": 1.0, "gy/h": 1.0 / 3600.0}


def check_map_uncertainty(uncertainty: sitk.Image, image: sitk.Image) -> np.ndarray:
    """Relative uncertainty image of the map (fraction per voxel, as OpenGATE writes it), as an array.
    Errors: another grid than the map (and the image), values outside [0, 1] (a percent image)."""
    from radot.stats import has_same_grid

    if not has_same_grid(uncertainty, image):
        raise ValueError(
            "Dose-rate map uncertainty grid does not match the map and activity image grid "
            "(give the uncertainty image of the same simulation)."
        )
    arr = sitk.GetArrayFromImage(uncertainty).astype(np.float64)
    if not np.all(np.isfinite(arr)) or arr.min() < 0 or arr.max() > 1:
        raise ValueError(
            "Dose-rate map uncertainty must be the relative uncertainty of each voxel, a fraction in [0, 1] "
            f"(as the OpenGATE output_dose_uncertainty); found values in [{np.nanmin(arr):.3g}, {np.nanmax(arr):.3g}]."
        )
    return arr


def map_roi_uncertainty(
    rate_arr: np.ndarray,
    unc_arr: np.ndarray,
    voxel_mass_g: np.ndarray,
    mask: np.ndarray,
    spacing_mm: Tuple[float, float, float],
    beta_range_mm: Optional[float],
) -> Optional[float]:
    """
    Relative statistical uncertainty of the mass-weighted ROI mean of the map (docs 6c).
    One history deposits in several voxels, so the voxels are correlated (uncertainty.py): the larger
    of the photon estimate (correlation along the ROI mean chord) and, when the mean beta range is
    known, the electron estimate. None when the map is zero in the ROI.
    """
    from radot.dose.uncertainty import roi_dose_uncertainty_estimate

    weighted = rate_arr[mask] * voxel_mass_g[mask]  # the ROI mean is mass-weighted
    if float(np.sum(weighted)) <= 0:
        return None
    dose = np.zeros(rate_arr.shape)
    dose[mask] = weighted
    unc = np.where(mask, unc_arr, 0.0)
    est = roi_dose_uncertainty_estimate(dose, unc, mask, spacing_mm=spacing_mm, photons=True)
    if beta_range_mm is not None:
        est = max(
            est,
            roi_dose_uncertainty_estimate(dose, unc, mask, spacing_mm=spacing_mm, correlation_length_mm=beta_range_mm),
        )
    return float(est)


def dose_from_rate_map(
    image: sitk.Image,
    dose_rate_map: sitk.Image,
    method: str,
    isotope: str,
    is_tia: bool,
    time_from_injection_h: Optional[float],
    labels: Optional[sitk.Image] = None,
    labels_map: Optional[Dict[int, str]] = None,
    rois: Optional[List[str]] = None,
    ct_image: Optional[sitk.Image] = None,
    method_params: Optional[Dict[str, Any]] = None,
    dose_rate_map_path: Optional[Path] = None,
    dose_rate_map_activity_mbq: Optional[float] = None,
    dose_rate: bool = False,
    verbose: bool = False,
    kinetics: Optional[dict] = None,
    dose_rate_map_uncertainty: Optional[sitk.Image] = None,
) -> Any:
    """
    Absorbed dose from an external dose-rate map (e.g. OpenGATE opengate_dose_rate output).
    - image: activity in Bq per voxel, or TIA in Bq.s per voxel if is_tia
    - dose_rate_map: dose rate (Gy/s or Gy/h, sidecar 'unit', default Gy/s) produced by
      dose_rate_map_activity_mbq distributed like the image. It is scaled to the image total:
      the result is the dose rate at the acquisition time (activity image), or the absorbed
      dose (TIA image). Without the map activity (argument or sidecar 'source_activity_mbq'),
      the map is taken as the absolute dose rate at the acquisition time.
    - method: time integration, hanscheid2018 (Teff / ln2, Teff = 2t by default),
      madsen2018 (exp(kt) / k), ldm (physical decay), none for a TIA image (svalue, ldm), or
      kinetics (hybrid): the ROI kinetics of a radot integrate table (`kinetics`), D = Ḋ(t) · TIA / A(t),
      with A(t) the ROI activity of the image (it must match the table at that time point)
    - ROI value: mass-weighted mean of the map in the ROI
    - dose_rate_map_uncertainty: relative uncertainty image of the map (fraction per voxel); adds the
      relative statistical uncertainty of each ROI value (map_unc_rel, see map_roi_uncertainty) and the
      matching standard error (mean_dose_map_se_gy, or mean_dose_rate_map_se_gyh with dose_rate)
    Returns the results dict, (results, dose image) for ldm, or the dose image for ldm
    without labels.
    """
    from radot.meta import get_metadata_case_insensitive
    from radot.stats import has_same_grid

    method_key = method.lower()
    if (method_key == KINETICS_METHOD) != (kinetics is not None):
        raise ValueError("The method 'kinetics' and a kinetics table (--kinetics) go together.")
    t_index = None
    if kinetics is not None:
        if is_tia:
            raise ValueError("--kinetics needs an activity image at one time point, not a TIA image.")
        if dose_rate:
            raise ValueError("--kinetics gives a dose, not a dose rate: remove --dose-rate.")
        t_index = kinetics_time_index(kinetics, time_from_injection_h, isotope)
    if not has_same_grid(dose_rate_map, image):
        raise ValueError(
            "Dose-rate map grid does not match the activity image grid "
            "(the map must be computed with the activity image as source)."
        )
    unc_arr = None
    beta_range_mm = None
    if dose_rate_map_uncertainty is not None:
        if labels is None:
            raise ValueError("The dose-rate map uncertainty gives ROI uncertainties: it needs labels.")
        unc_arr = check_map_uncertainty(dose_rate_map_uncertainty, image)
        from radot.db import nuclide_key
        from radot.dose.uncertainty import ISOTOPE_MEAN_BETA_RANGE_MM

        beta_range_mm = ISOTOPE_MEAN_BETA_RANGE_MM.get(nuclide_key(isotope).lower())
        if beta_range_mm is None:
            logger.warning(
                f"Map uncertainty: no mean beta range for {isotope}, the ROI uncertainty uses the photon "
                "correlation model only (docs 6c)."
            )

    # Map unit
    unit = get_metadata_case_insensitive(dose_rate_map, "unit", dose_rate_map_path)
    if unit is None:
        unit = "gy/s"
        logger.info("Dose-rate map unit not specified: assuming gy/s (OpenGATE output).")
    if unit.lower() not in DOSE_RATE_MAP_UNITS:
        raise ValueError(
            f"Dose-rate map unit must be one of {', '.join(DOSE_RATE_MAP_UNITS)}, got '{unit}'."
        )

    # Normalisation to the image total (Bq, or Bq.s for a TIA image)
    if dose_rate_map_activity_mbq is None:
        a = get_metadata_case_insensitive(dose_rate_map, "source_activity_mbq", dose_rate_map_path)
        dose_rate_map_activity_mbq = float(a) if a is not None else None
    image_arr = sitk.GetArrayFromImage(image).astype(np.float64)  # float64 sums and products
    image_total = float(np.sum(image_arr))
    if dose_rate_map_activity_mbq is not None:
        if dose_rate_map_activity_mbq <= 0:
            raise ValueError("Dose-rate map activity must be positive.")
        scale = image_total / (dose_rate_map_activity_mbq * 1e6)
    elif is_tia:
        raise ValueError(
            "With a time-integrated activity image, the activity of the dose-rate map is "
            "required (--dose-rate-map-activity or sidecar key 'source_activity_mbq')."
        )
    else:
        scale = 1.0
        logger.info("No dose-rate map activity: the map is used as the absolute dose rate.")
    # Gy/s at the acquisition time (activity image), or Gy (TIA image)
    rate_arr = (
        sitk.GetArrayFromImage(dose_rate_map).astype(np.float64)
        * DOSE_RATE_MAP_UNITS[unit.lower()]
        * scale
    )

    ln2 = np.log(2)
    t_s = None if is_tia else time_from_injection_h * 3600.0

    def time_factor_s(roi_name: Optional[str]) -> Tuple[float, Optional[float]]:
        """Time-integration factor (s) and Teff (h) for one ROI."""
        if is_tia:
            return 1.0, None
        if method_key == "ldm":
            teff = get_physical_half_life_h(isotope)
            k = ln2 / (teff * 3600.0)
            return float(np.exp(k * t_s) / k), teff
        teff, _ = resolve_teff_h(method_key, roi_name, method_params, time_from_injection_h, isotope)
        if method_key == "hanscheid2018":
            return teff * 3600.0 / ln2, teff
        k = ln2 / (teff * 3600.0)
        return float(np.exp(k * t_s) / k), teff

    spacing = image.GetSpacing()
    voxel_volume_ml = (spacing[0] * spacing[1] * spacing[2]) / 1000.0
    from radot.stats import density_map_g_ml

    density_arr = density_map_g_ml(  # CT, else water with a WARNING
        sitk.GetArrayFromImage(ct_image) if ct_image is not None else None, rate_arr.shape
    )
    voxel_mass_g = voxel_volume_ml * density_arr

    dose_image = None
    if method_key == "ldm":
        if dose_rate:
            dose_arr = rate_arr * 3600.0
        else:
            dose_arr = rate_arr * time_factor_s(None)[0]
        dose_image = sitk.GetImageFromArray(dose_arr.astype(np.float32))
        dose_image.CopyInformation(image)
        dose_image.SetMetaData("unit", "gy/h" if dose_rate else "gy")
        dose_image.SetMetaData("modality", "dose")
        if labels is None:
            return dose_image

    labels_arr = sitk.GetArrayFromImage(labels)
    results = {}
    for label_val, roi_name in (labels_map or {}).items():
        if rois and roi_name not in rois:
            continue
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
        mean_rate = float(np.sum(rate_arr[mask] * voxel_mass_g[mask]) / roi_mass_g)
        res = {"roi_mass_g": roi_mass_g, "roi_volume_ml": roi_volume_ml}
        if dose_rate:
            res["mean_dose_rate_gyh"] = mean_rate * 3600.0
        elif kinetics is not None:
            entry = kinetics["rois"][roi_name]
            a_mbq = float(np.sum(image_arr[mask]) / 1e6)  # activity at the acquisition time
            a_table = float(entry["activities_mbq"][t_index])
            if a_mbq <= 0 or abs(a_mbq / a_table - 1.0) > KINETICS_ACTIVITY_RTOL:
                raise ValueError(
                    f"--kinetics: ROI '{roi_name}' activity at {time_from_injection_h:.2f} h is {a_mbq:.4g} MBq "
                    f"in the image and {a_table:.4g} MBq in the table: the table was made with other images or "
                    "labels at this time point."
                )
            tia_mbq_s = float(entry["tia_mbq_h"]) * 3600.0
            dose = mean_rate * tia_mbq_s / a_mbq
            res["mean_dose_gy"] = dose
            res["mean_dose_rate_gys"] = mean_rate
            res["activity_mbq"] = a_mbq
            res["tia_mbq_h"] = float(entry["tia_mbq_h"])
            se = entry.get("tia_se_mbq_h")
            res["tia_se_mbq_h"] = None if se is None else float(se)
            # part of the dose uncertainty from the TIA fit only (map and mass not included)
            res["mean_dose_fit_se_gy"] = None if se is None else dose * float(se) / float(entry["tia_mbq_h"])
            res["tia_model"] = entry.get("model")
            res["kinetics_time_h"] = float(time_from_injection_h)
        else:
            factor, teff = time_factor_s(roi_name)
            res["mean_dose_gy"] = mean_rate * factor
            if is_tia:
                tia_mbq_s = float(np.sum(image_arr[mask]) / 1e6)
                res["tia_mbq_s"] = tia_mbq_s
                res["tia_mbq_h"] = tia_mbq_s / 3600.0
            else:
                res["mean_dose_rate_gys"] = mean_rate
                res["roi_teff_h"] = float(teff)
        if unc_arr is not None:
            rel = map_roi_uncertainty(rate_arr, unc_arr, voxel_mass_g, mask, spacing, beta_range_mm)
            res["map_unc_rel"] = rel
            if dose_rate:
                res["mean_dose_rate_map_se_gyh"] = None if rel is None else rel * res["mean_dose_rate_gyh"]
            else:
                res["mean_dose_map_se_gy"] = None if rel is None else rel * res["mean_dose_gy"]
        res["dose_engine"] = "map"
        results[roi_name] = res

        if verbose or logger.isEnabledFor(logging.DEBUG):
            log_msg = (
                f"\nDosimetry calculation log for ROI '{roi_name}' using {method} with a dose-rate map:\n"
                f"  - Radionuclide: {isotope}\n"
                f"  - Map unit: {unit}, map activity: "
                f"{'absolute' if dose_rate_map_activity_mbq is None else f'{dose_rate_map_activity_mbq:.3e} MBq'}\n"
                f"  - Image total: {image_total:.3e} {'Bq.s' if is_tia else 'Bq'} (map scale factor {scale:.4e})\n"
                f"  - ROI Volume: {roi_volume_ml:.3f} mL ({int(np.sum(mask))} voxels)\n"
                f"  - ROI Mass: {roi_mass_g:.3f} g\n"
                + (
                    f"  - Dose: mass-weighted mean of the scaled map\n"
                    if is_tia
                    else f"  - Mean dose rate at {time_from_injection_h:.3f} h: {mean_rate:.4e} Gy/s\n"
                )
                + "\n".join(f"  - {k}: {v}" for k, v in res.items() if k.startswith(("mean_dose", "roi_teff")))
            )
            if verbose:
                logger.info(log_msg)
            else:
                logger.debug(log_msg)

    if not is_tia and not dose_rate and kinetics is None:
        log_teff_sources(method_key, results.keys(), method_params, time_from_injection_h, isotope)
    if method_key == "ldm":
        return results, dose_image
    return results
