"""Dose from an external dose-rate map (e.g. OpenGATE Monte Carlo): the map engine (docs 6c)."""

import logging
from typing import List, Optional, Dict, Any, Tuple
import numpy as np
import SimpleITK as sitk
from pathlib import Path

from radot.dose.time_models import KINETICS_METHOD, kinetics_time_index

logger = logging.getLogger("radot")


# Methods accepting an external dose-rate map (e.g. OpenGATE): the map replaces the S-value
# or the local deposition, the method only selects the time integration
DOSE_RATE_MAP_METHODS = ("hanscheid2018", "madsen2018", "ldm", "svalue", "kinetics")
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

    from radot.dose.presets import engine_and_time_model
    from radot.dose.roi import run_dose

    _, time_model = engine_and_time_model(method_key, is_tia, dose_rate, has_map=True)
    return run_dose(
        method=method,
        engine="map",
        time_model=time_model,
        image=image,
        image_arr=image_arr,
        isotope=isotope,
        time_from_injection_h=time_from_injection_h,
        labels=labels,
        labels_map=labels_map,
        rois=rois,
        ct_arr=sitk.GetArrayFromImage(ct_image) if ct_image is not None else None,
        method_params=method_params,
        rate_arr=rate_arr,
        kinetics=kinetics,
        kinetics_index=t_index,
        unc_arr=unc_arr,
        beta_range_mm=beta_range_mm,
        engine_notes={
            "map unit": unit,
            "map activity": "absolute" if dose_rate_map_activity_mbq is None else f"{dose_rate_map_activity_mbq:.3e} MBq",
            "map scale factor": f"{scale:.4e}",
        },
        verbose=verbose,
    )
