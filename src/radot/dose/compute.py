"""Input checks and compute_roi_dose, the entry point on SimpleITK images."""

import json
import re
import logging
from typing import List, Optional, Dict, Any
import numpy as np
import SimpleITK as sitk
from pathlib import Path

from radot.meta import activity_at_acquisition_factor, get_decay_correction, get_time_from_injection_h
from radot.dose.models import dose_ldm
from radot.dose.mtp import compute_roi_dose_mtp
from radot.dose.rate_map import DOSE_RATE_MAP_METHODS, KINETICS_METHOD, dose_from_rate_map
from radot.dose.strategies import (
    DOSIMETRY_STRATEGIES,
    S_VALUE_METHODS,
    resolve_phantom,
    TIA_METHODS,
    TIA_UNITS,
    compute_dose_generic,
)

logger = logging.getLogger("radot")


def load_labels_map(labels_path) -> Dict[int, str]:
    """ROI names of a label image, from its sidecar {"1": "Liver", ...}: the integer keys are the label
    ids, the other keys are metadata (e.g. "modality") and are not ROIs. A missing or unreadable sidecar,
    or one without any label id, is an error: without names the ROIs cannot be checked, matched or
    reported."""
    from radot.meta import get_sidecar_path

    labels_path = Path(labels_path)
    json_path = get_sidecar_path(labels_path)
    if not json_path.exists():
        raise ValueError(
            f"Label image '{labels_path.name}' has no sidecar '{json_path.name}': the ROI names are "
            f"unknown. radot segment writes it; else write it as {{\"1\": \"Liver\", \"2\": \"Kidney_L\"}}."
        )
    try:
        raw_map = json.loads(json_path.read_text())
        labels_map = {int(k): str(v) for k, v in raw_map.items() if re.fullmatch(r"\s*\d+\s*", str(k))}
    except Exception as e:
        raise ValueError(
            f"Label sidecar '{json_path}' cannot be read as {{\"<label id>\": \"<ROI name>\"}}: {e}"
        ) from e
    if not labels_map:
        raise ValueError(
            f"Label sidecar '{json_path}' has no ROI (no label id key: {{\"<label id>\": \"<ROI name>\"}})."
        )
    return labels_map


def check_dosimetry_inputs(
    method: str,
    isotope: str,
    labels_path: Optional[Path] = None,
    rois: Optional[List[str]] = None,
    method_params: Optional[Dict[str, Any]] = None,
) -> Dict[int, str]:
    """
    Perform fast-fail boundary checks (method, isotope, ROI typos) before loading heavy images.
    Returns the loaded labels map.
    """
    method_key = method.lower()
    if (
        method_key not in DOSIMETRY_STRATEGIES
        and method_key != "ldm"
        and method_key != "jackson2013"
        and method_key != KINETICS_METHOD
    ):
        raise ValueError(
            f"Dosimetry method '{method}' is not implemented yet. Available: {list(DOSIMETRY_STRATEGIES.keys()) + ['ldm', 'jackson2013']}"
        )

    if not isotope:
        raise ValueError("Isotope is required.")

    if method_key == "hanscheid2017" and isotope.lower() != "lu177":
        raise ValueError(
            "The Hanscheid 2017 method (0.125 scaling factor) is specific to Lu177 isotope."
        )

    # Load label mapping
    labels_map = {}
    if labels_path is not None:
        labels_map = load_labels_map(labels_path)

    if labels_map:
        norm_to_std = {v.lower(): v for v in labels_map.values()}
        known_rois = sorted(list(labels_map.values()))

        # 1. Validate & Normalize rois in-place
        if rois:
            normalized_rois = []
            for r in rois:
                r_lower = r.lower()
                if r_lower in norm_to_std:
                    normalized_rois.append(norm_to_std[r_lower])
                else:
                    import difflib

                    close_matches = difflib.get_close_matches(
                        r, known_rois, n=5, cutoff=0.4
                    )
                    if close_matches:
                        suggestions = " or ".join(f"'{m}'" for m in close_matches)
                        raise ValueError(
                            f"Requested ROI '{r}' not found. Did you mean {suggestions}?"
                        )
                    else:
                        raise ValueError(
                            f"Requested ROI '{r}' not found. Available ROIs: {known_rois}"
                        )
            rois.clear()
            rois.extend(normalized_rois)

        # 2. Validate & Normalize method_params in-place
        if method_params:
            normalized_params = {}
            for r, val in method_params.items():
                if r.lower() == "phantom":
                    normalized_params[r] = val
                    continue
                r_lower = r.lower()
                if r_lower in norm_to_std:
                    normalized_params[norm_to_std[r_lower]] = val
                else:
                    import difflib

                    close_matches = difflib.get_close_matches(
                        r, known_rois, n=5, cutoff=0.4
                    )
                    if close_matches:
                        suggestions = " or ".join(f"'{m}'" for m in close_matches)
                        raise ValueError(
                            f"Teff ROI '{r}' not found. Did you mean {suggestions}?"
                        )
                    else:
                        raise ValueError(
                            f"Teff ROI '{r}' not found. Available ROIs: {known_rois}"
                        )
            method_params.clear()
            method_params.update(normalized_params)

    return labels_map


# Methods that use a per-ROI effective half-life (single time point, also with a dose-rate map)
TEFF_METHODS = ("hanscheid2017", "hanscheid2018", "madsen2018")


def check_unused_options(
    method: str,
    multi_tp: bool = False,
    dose_rate_map: bool = False,
    cascade: Optional[bool] = None,
    hu_threshold: Optional[float] = None,
    dose_rate: Optional[bool] = None,
    total_activity_mbq: Optional[float] = None,
    resample: Optional[str] = None,
    method_params: Optional[Dict[str, Any]] = None,
    dose_rate_map_uncertainty: bool = False,
) -> None:
    """An option that the chosen computation does not use is an error (it would be ignored silently)."""
    m = method.lower()
    ldm_voxel = m == "ldm" and not dose_rate_map and not multi_tp
    unused = []
    if cascade and not ldm_voxel:
        unused.append("cascade (only ldm without a dose-rate map)")
    if hu_threshold is not None and not ldm_voxel:
        unused.append("hu_threshold (only ldm without a dose-rate map)")
    if dose_rate and not (dose_rate_map or (m == "ldm" and not multi_tp)):
        unused.append("dose_rate (only ldm, or a dose-rate map)")
    if dose_rate_map_uncertainty and (not dose_rate_map or multi_tp):
        unused.append("dose_rate_map_uncertainty (only with a dose-rate map)")
    if multi_tp and total_activity_mbq is not None:
        unused.append("total_activity_mbq (single time point only)")
    if multi_tp and resample not in (None, "like_labels"):
        unused.append(f"resample '{resample}' (multiple time points: like_labels only)")
    teff_rois = [r for r, v in (method_params or {}).items() if isinstance(v, dict) and "teff" in v]
    if teff_rois and (multi_tp or m not in TEFF_METHODS):
        unused.append(
            f"teff for {', '.join(teff_rois)} (only {', '.join(TEFF_METHODS)}, single time point)"
        )
    if unused:
        where = "multiple time points" if multi_tp else f"method '{m}'"
        if dose_rate_map and not multi_tp:
            where += " with a dose-rate map"
        raise ValueError(f"Not used with {where}: " + "; ".join(unused) + ". Remove it.")


def compute_roi_dose(
    image: Any,
    method: str,
    isotope: str,
    labels: Optional[Any] = None,
    rois: Optional[List[str]] = None,
    ct_image: Optional[Any] = None,
    total_activity_mbq: Optional[float] = None,
    method_params: Optional[Dict[str, Any]] = None,
    image_path: Optional[Path] = None,
    labels_path: Optional[Path] = None,
    labels_map: Optional[Dict[int, str]] = None,
    verbose: bool = False,
    ct_path: Optional[Any] = None,
    teff_params: Optional[Dict[str, float]] = None,
    hu_threshold: Optional[float] = None,
    dose_rate: bool = False,
    cascade: bool = False,
    dose_rate_map: Optional[Any] = None,
    dose_rate_map_path: Optional[Path] = None,
    dose_rate_map_activity_mbq: Optional[float] = None,
    kinetics: Optional[Any] = None,
    dose_rate_map_uncertainty: Optional[Any] = None,
) -> Any:
    """
    Computes average/voxel absorbed doses for specified regions of interest.
    With dose_rate_map (an external Monte Carlo dose-rate image), the map replaces the S-value
    or the local deposition and the method selects the time integration (see dose_from_rate_map).
    With kinetics (a radot integrate table, path or dict; method 'kinetics', needs the map): hybrid,
    the map at the image time point and the ROI kinetics of the table, D = Ḋ(t) · TIA / A(t).
    With dose_rate_map_uncertainty (the relative uncertainty image of the map, image or path), each ROI
    gets the statistical uncertainty of the map (map_unc_rel, see dose_from_rate_map).
    """
    rois = list(rois) if rois else None  # an empty ROI list is no filter: all the ROIs
    has_map = dose_rate_map is not None or dose_rate_map_path is not None
    if kinetics is not None and method.lower() != KINETICS_METHOD:
        raise ValueError(f"--kinetics sets the time integration: method '{method}' cannot be used with it.")
    if method.lower() == KINETICS_METHOD:
        if kinetics is None:
            raise ValueError("Method 'kinetics' needs a kinetics table (--kinetics, radot integrate output).")
        if not has_map:
            raise ValueError("--kinetics needs a dose-rate map (--dose-rate-map) at one of the time points.")
        if isinstance(kinetics, (str, Path)):
            from radot.integrate import read_integrate

            kinetics = read_integrate(kinetics)

    # Options the chosen computation would ignore are errors
    all_params = dict(method_params or {})
    for roi, teff in (teff_params or {}).items():
        all_params[roi] = {**(all_params.get(roi) or {}), "teff": teff}
    check_unused_options(
        method,
        multi_tp=isinstance(image, (list, tuple)),
        dose_rate_map=dose_rate_map is not None or dose_rate_map_path is not None,
        cascade=cascade,
        hu_threshold=hu_threshold,
        dose_rate=dose_rate,
        total_activity_mbq=total_activity_mbq,
        method_params=all_params,
        dose_rate_map_uncertainty=dose_rate_map_uncertainty is not None,
    )

    # Check if multiple images (MTP) were passed
    if isinstance(image, (list, tuple)):
        if dose_rate_map is not None or dose_rate_map_path is not None:
            raise ValueError("A dose-rate map cannot be used with multiple time points.")
        return compute_roi_dose_mtp(
            images=list(image),
            labels=labels,
            method=method,
            isotope=isotope,
            times_h=method_params.get("times_h") if method_params else None,
            ct_image=ct_image,
            rois=rois,
            labels_map=labels_map,
            labels_path=labels_path,
            ct_path=ct_path,
            method_params=method_params,
            verbose=verbose,
        )

    from radot.stats import has_same_grid
    from radot.convert import convert_image_units
    from radot.meta import get_metadata_case_insensitive

    # Convert paths/strings to SimpleITK images on-the-fly
    if isinstance(image, (str, Path)):
        if image_path is None:
            image_path = Path(image)
        image = sitk.ReadImage(str(image))

    # Radionuclide: option, else the image sidecar
    isotope = resolve_isotope(isotope, [image], [image_path])

    if labels is not None and isinstance(labels, (str, Path)):
        if labels_path is None:
            labels_path = Path(labels)
        labels = sitk.ReadImage(str(labels))

    if ct_image is None and ct_path is not None:
        ct_image = ct_path

    if isinstance(ct_image, (str, Path)):
        ct_image = sitk.ReadImage(str(ct_image))

    # Convert/merge teff_params into method_params structure
    if method_params is None:
        method_params = {}
    if teff_params:
        for roi, teff in teff_params.items():
            if roi not in method_params:
                method_params[roi] = {}
            method_params[roi]["teff"] = teff

    if dose_rate_map is None and dose_rate_map_path is not None:
        dose_rate_map = dose_rate_map_path
    if isinstance(dose_rate_map, (str, Path)):
        if dose_rate_map_path is None:
            dose_rate_map_path = Path(dose_rate_map)
        dose_rate_map = sitk.ReadImage(str(dose_rate_map))
    if isinstance(dose_rate_map_uncertainty, (str, Path)):
        dose_rate_map_uncertainty = sitk.ReadImage(str(dose_rate_map_uncertainty))

    # 1. Fast-Fail Boundary Checks
    method_key = method.lower()
    if dose_rate_map is not None and method_key not in DOSE_RATE_MAP_METHODS:
        raise ValueError(
            f"Method '{method}' cannot be used with a dose-rate map. "
            f"Methods with a dose-rate map: {', '.join(DOSE_RATE_MAP_METHODS)}."
        )
    if labels_map is None:
        if method_key == "ldm":
            if labels_path is not None:
                labels_map = check_dosimetry_inputs(
                    method=method,
                    isotope=isotope,
                    labels_path=labels_path,
                    rois=rois,
                    method_params=method_params,
                )
            else:
                labels_map = {}
        else:
            labels_map = check_dosimetry_inputs(
                method=method,
                isotope=isotope,
                labels_path=labels_path,
                rois=rois,
                method_params=method_params,
            )

    # 2. Strict Grid Validation (skip labels validation for ldm)
    if method_key != "ldm":
        if not has_same_grid(image, labels):
            raise ValueError(
                "Activity image grid does not match labels grid, resample image first (option --resample)."
            )
        if ct_image is not None:
            if not has_same_grid(ct_image, labels):
                raise ValueError("CT image grid does not match labels grid.")
    else:
        if ct_image is not None:
            if not has_same_grid(image, ct_image):
                raise ValueError(
                    "CT image grid does not match activity image grid. Please resample CT first."
                )

    # Requested ROIs must be in the label image
    if rois and labels is None:
        raise ValueError("rois needs a label image (labels).")
    if labels is not None:
        check_requested_rois_present(rois, labels_map, labels)

    # OpenDose phantom (S-value methods; a dose-rate map uses none): option/config, else the
    # patient sex in the sidecar, else an error. Resolved here, before a unit conversion of the image.
    if method_key in S_VALUE_METHODS and dose_rate_map is None:
        method_params = dict(method_params or {})
        method_params["phantom"] = resolve_phantom(method_params, image, image_path)

    # 3. Unit and timing extraction
    unit = get_metadata_case_insensitive(image, "unit", image_path)
    if unit is None:
        raise ValueError("Image unit is not specified and was not found in metadata.")

    is_tia = unit.lower() in TIA_UNITS
    if is_tia and method_key not in TIA_METHODS:
        raise ValueError(
            f"Method '{method}' cannot be used with a time-integrated activity image "
            f"(unit '{unit}'). Methods for TIA images: {', '.join(TIA_METHODS)}."
        )
    if not is_tia and method_key == "svalue":
        raise ValueError(
            f"Method 'svalue' requires a time-integrated activity image "
            f"(unit {' or '.join(TIA_UNITS)}), got unit '{unit}'."
        )

    if is_tia:
        if total_activity_mbq is not None:
            raise ValueError(
                "--total-activity cannot be used with a time-integrated activity image."
            )
        if dose_rate:
            raise ValueError(
                "Dose rate cannot be computed from a time-integrated activity image."
            )
        # No time point: the image is already integrated over time
        time_from_injection_h = None
    else:
        time_from_injection_h = get_time_from_injection_h(image, image_path)
        # Time reference of the activity values (read before a unit conversion, which drops the image
        # metadata): an image decay-corrected to the injection is brought back to the acquisition time
        decay_correction = get_decay_correction(image, image_path)

    # 4. Calibrated Activity Scaling
    if unit.lower() == "bqsml":
        # Bq.s/mL -> Bq.s per voxel
        sp = image.GetSpacing()
        image = image * ((sp[0] * sp[1] * sp[2]) / 1000.0)
    elif is_tia:
        pass
    elif unit.lower() != "bq":
        logger.info(
            f"Converting image units on-the-fly from {unit} to bq for dose computation..."
        )
        image = convert_image_units(
            image, to_unit="bq", from_unit=unit, image_path=image_path
        )

    if not is_tia:
        factor = activity_at_acquisition_factor(decay_correction, isotope, time_from_injection_h)
        if factor != 1.0:
            image = image * factor

    # Apply total activity override normalization if requested
    if total_activity_mbq is not None:
        stat_filter = sitk.StatisticsImageFilter()
        stat_filter.Execute(image)
        current_total_bq = stat_filter.GetSum()
        if current_total_bq > 0:
            scale_factor = (total_activity_mbq * 1e6) / current_total_bq
            logger.info(
                f"Normalizing total image activity to {total_activity_mbq} MBq (scale factor: {scale_factor:.6f})"
            )
            image = image * scale_factor

    if dose_rate_map is not None:
        return dose_from_rate_map(
            image=image,
            dose_rate_map=dose_rate_map,
            method=method,
            isotope=isotope,
            is_tia=is_tia,
            time_from_injection_h=time_from_injection_h,
            labels=labels,
            labels_map=labels_map,
            rois=rois,
            ct_image=ct_image,
            method_params=method_params,
            dose_rate_map_path=dose_rate_map_path,
            dose_rate_map_activity_mbq=dose_rate_map_activity_mbq,
            dose_rate=dose_rate,
            verbose=verbose,
            kinetics=kinetics,
            dose_rate_map_uncertainty=dose_rate_map_uncertainty,
        )

    # 5. Extract 3D data and volumes
    spacing = image.GetSpacing()
    voxel_volume_ml = (spacing[0] * spacing[1] * spacing[2]) / 1000.0

    image_arr = sitk.GetArrayFromImage(image).astype(np.float64)  # float64 sums and products

    if method_key == "ldm":
        from radot.db import get_physical_half_life_h

        t_p_h = get_physical_half_life_h(isotope)
        ct_arr = sitk.GetArrayFromImage(ct_image) if ct_image is not None else None

        # Call the dedicated ldm dosimetry function
        dose_arr = dose_ldm(
            image_arr=image_arr,
            voxel_volume_ml=voxel_volume_ml,
            time_from_injection_h=time_from_injection_h,
            isotope=isotope,
            ct_arr=ct_arr,
            hu_threshold=-800.0 if hu_threshold is None else hu_threshold,
            dose_rate=dose_rate,
            cascade=cascade,
            tia=is_tia,
        )

        # Create SimpleITK image matching activity image space
        dose_image = sitk.GetImageFromArray(dose_arr.astype(np.float32))
        dose_image.CopyInformation(image)
        dose_image.SetMetaData("unit", "gy/h" if dose_rate else "gy")
        dose_image.SetMetaData("modality", "dose")

        if labels is None:
            return dose_image

        labels_arr = sitk.GetArrayFromImage(labels)

        # Compute voxel mass array for region-absorbed dose aggregation
        from radot.stats import density_map_g_ml

        # the same density as dose_ldm (which logged the water fallback)
        density_arr = density_map_g_ml(ct_arr if ct_image is not None else None, image_arr.shape, log=False)
        voxel_mass_g = voxel_volume_ml * density_arr

        results = {}
        for label_val, roi_name in labels_map.items():
            if rois and roi_name not in rois:
                continue
            mask = labels_arr == label_val
            if not np.any(mask):
                continue

            roi_mass_g = np.sum(voxel_mass_g[mask])
            mean_dose_gy = (
                np.sum(dose_arr[mask] * voxel_mass_g[mask]) / roi_mass_g
                if roi_mass_g > 0
                else 0.0
            )
            roi_volume_ml = np.sum(mask) * voxel_volume_ml

            if dose_rate:
                results[roi_name] = {
                    "mean_dose_rate_gyh": float(mean_dose_gy),
                    "roi_mass_g": float(roi_mass_g),
                    "roi_volume_ml": float(roi_volume_ml),
                }
            elif is_tia:
                tia_mbq_s = float(np.sum(image_arr[mask]) / 1e6)
                results[roi_name] = {
                    "mean_dose_gy": float(mean_dose_gy),
                    "roi_mass_g": float(roi_mass_g),
                    "roi_volume_ml": float(roi_volume_ml),
                    "tia_mbq_s": tia_mbq_s,
                    "tia_mbq_h": tia_mbq_s / 3600.0,
                }
            else:
                results[roi_name] = {
                    "mean_dose_gy": float(mean_dose_gy),
                    "roi_mass_g": float(roi_mass_g),
                    "roi_volume_ml": float(roi_volume_ml),
                    "roi_teff_h": float(t_p_h),
                }
        return results, dose_image

    labels_arr = sitk.GetArrayFromImage(labels)
    ct_arr = sitk.GetArrayFromImage(ct_image) if ct_image is not None else None

    # Call the generic dosimetry pipeline
    return compute_dose_generic(
        image_arr=image_arr,
        labels_arr=labels_arr,
        isotope=isotope,
        voxel_volume_ml=voxel_volume_ml,
        time_from_injection_h=time_from_injection_h,
        labels_map=labels_map,
        ct_arr=ct_arr,
        rois=rois,
        method_params=method_params,
        verbose=verbose,
        method=method,
    )


def check_requested_rois_present(rois, labels_map: Dict[int, str], labels) -> None:
    """A ROI requested explicitly must have voxels in the label image: it is never silently
    absent from the results (the loop over the labels would not see it)."""
    if not rois:
        return
    present = {int(v) for v in np.unique(sitk.GetArrayViewFromImage(labels))}
    missing = [
        r for r in rois if not any(lid in present for lid, name in labels_map.items() if name == r)
    ]
    if missing:
        raise ValueError(
            f"Requested ROI(s) with no voxel in the label image: {', '.join(missing)}. "
            f"Check the segmentation, or remove them from rois."
        )


def resolve_isotope(isotope: Optional[str], images, paths) -> str:
    """Radionuclide: the option/config, else the activity image sidecar(s) `radionuclide`, else an
    error. An option that contradicts a sidecar, or time points that disagree, is an error."""
    from radot.db import normalize_isotope
    from radot.meta import get_metadata_case_insensitive

    found = []
    for img, p in zip(images, paths):
        p = Path(p) if p is not None else None
        v = get_metadata_case_insensitive(img, "radionuclide", p) or get_metadata_case_insensitive(
            img, "isotope", p
        )
        if v:
            found.append((p.name if p is not None else "image", v.strip()))
    if isotope:
        bad = [(n, v) for n, v in found if normalize_isotope(v) != normalize_isotope(isotope)]
        if bad:
            raise ValueError(
                f"Radionuclide mismatch: the option says '{isotope}', the sidecar of {bad[0][0]} says "
                f"'{bad[0][1]}'. Fix the sidecar (radot meta IMAGE --radionuclide) or drop the option."
            )
        return isotope
    if not found:
        raise ValueError(
            "Radionuclide not given (--isotope) and not in the image sidecar (radionuclide): set it "
            "with radot meta IMAGE --radionuclide Lu177, or give --isotope."
        )
    if len({normalize_isotope(v) for _, v in found}) > 1:
        raise ValueError(
            "The time points have different radionuclides in their sidecars: "
            + ", ".join(f"{n}: {v}" for n, v in found)
        )
    return found[0][1]
