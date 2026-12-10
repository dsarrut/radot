"""compute_roi_dose_file: dosimetry from image files (config, resampling, output)."""

import json
import logging
from typing import List, Optional, Dict, Any, Union
import SimpleITK as sitk
from pathlib import Path

from radot.dose.compute import (
    check_dosimetry_inputs,
    check_unused_options,
    compute_roi_dose,
    resolve_isotope,
)
from radot.dose.config import load_dose_config, merge_dose_config
from radot.dose.mtp import compute_roi_dose_mtp
from radot.dose.presets import resolve_method

logger = logging.getLogger("radot")


def compute_roi_dose_file(
    image_path: Optional[Union[str, Path, List[Any]]] = None,
    labels_path: Optional[Union[str, Path]] = None,
    method: Optional[str] = None,
    isotope: Optional[str] = None,
    ct_path: Optional[Union[str, Path]] = None,
    total_activity_mbq: Optional[float] = None,
    rois: Optional[List[str]] = None,
    method_params: Optional[Dict[str, Any]] = None,
    output_path: Optional[Union[str, Path]] = None,
    resample_target: Optional[str] = None,
    verbose: Optional[bool] = None,
    hu_threshold: Optional[float] = None,
    dose_rate: Optional[bool] = None,
    cascade: Optional[bool] = None,
    config: Optional[Union[str, Path, Dict[str, Any]]] = None,
    timepoints: Optional[List[Any]] = None,
    dose_rate_map_path: Optional[Union[str, Path]] = None,
    dose_rate_map_activity_mbq: Optional[float] = None,
    kinetics_path: Optional[Union[str, Path]] = None,
    dose_rate_map_uncertainty_path: Optional[Union[str, Path]] = None,
    engine: Optional[str] = None,
    time_model: Optional[str] = None,
) -> Any:
    """Dose from files: a method (preset) or an engine and a time model (presets.resolve_method), a dose
    config (an explicit value wins), a ROI TIA table, multiple time points or one image (compute_roi_dose);
    writes the ROI table and, for a dose image, the image."""
    # 0. Check if image_path is actually a JSON config file
    from radot.integrate import is_integrate_file

    if (
        image_path is not None
        and isinstance(image_path, (str, Path))
        and str(image_path).lower().endswith(".json")
        and not is_integrate_file(image_path)
        and config is None
        and method is None
        and engine is None
        and time_model is None
        and isotope is None
    ):
        config = image_path
        image_path = None

    # Merge config file if provided: an explicit argument (not None) always wins over the config
    if config is not None:
        given = dict(
            timepoints=timepoints, image_path=image_path, labels_path=labels_path, ct_path=ct_path,
            method=method, engine=engine, time_model=time_model, isotope=isotope, total_activity_mbq=total_activity_mbq, rois=rois,
            output_path=output_path, resample_target=resample_target, verbose=verbose,
            hu_threshold=hu_threshold, dose_rate=dose_rate, cascade=cascade,
            dose_rate_map_path=dose_rate_map_path, dose_rate_map_activity_mbq=dose_rate_map_activity_mbq,
            kinetics_path=kinetics_path, dose_rate_map_uncertainty_path=dose_rate_map_uncertainty_path,
            method_params=method_params,
        )
        merged, _ = merge_dose_config(given, load_dose_config(config), given_source="argument")
        timepoints, image_path, labels_path = merged["timepoints"], merged["image_path"], merged["labels_path"]
        ct_path, method, isotope = merged["ct_path"], merged["method"], merged["isotope"]
        engine, time_model = merged["engine"], merged["time_model"]
        total_activity_mbq, rois, output_path = merged["total_activity_mbq"], merged["rois"], merged["output_path"]
        resample_target, verbose, hu_threshold = merged["resample_target"], merged["verbose"], merged["hu_threshold"]
        dose_rate, cascade = merged["dose_rate"], merged["cascade"]
        dose_rate_map_path = merged["dose_rate_map_path"]
        dose_rate_map_activity_mbq = merged["dose_rate_map_activity_mbq"]
        kinetics_path = merged["kinetics_path"]
        dose_rate_map_uncertainty_path = merged["dose_rate_map_uncertainty_path"]
        method_params = merged["method_params"]

    # defaults, after the config
    verbose = bool(verbose) if verbose is not None else False
    hu_threshold = float(hu_threshold) if hu_threshold is not None else None  # ldm: -800
    dose_rate = bool(dose_rate) if dose_rate is not None else False
    cascade = bool(cascade) if cascade is not None else False
    rois = list(rois) if rois else None  # an empty ROI list is no filter: all the ROIs
    # Method name of the computation (a preset, or an engine x time model pair): used for the checks
    # here; compute_roi_dose gets the choice as given and resolves it the same way
    choice = dict(method=method, engine=engine, time_model=time_model)
    if (engine is not None or time_model is not None) and (
        timepoints is not None or isinstance(image_path, (list, tuple))
    ):
        raise ValueError("Multiple time points: method jackson2013 only, not an engine and a time model.")
    method, run_dose_rate, _ = resolve_method(
        method, engine, time_model, has_map=dose_rate_map_path is not None, dose_rate=dose_rate
    )

    # ROI TIA table (radot integrate, fit first at ROI level) dispatch
    from radot.integrate import is_integrate_file

    if isinstance(image_path, (str, Path)) and is_integrate_file(image_path):
        from radot.dose.tia_table import check_tia_table_options, compute_roi_dose_tia_table

        if kinetics_path is not None:
            raise ValueError("--kinetics goes with the activity image of one time point, not a ROI TIA table.")

        if timepoints is not None:
            raise ValueError("A ROI TIA table already integrates the time points: no 'timepoints'.")
        check_tia_table_options(
            method, cascade=cascade, hu_threshold=hu_threshold, dose_rate=dose_rate,
            total_activity_mbq=total_activity_mbq,
            dose_rate_map=dose_rate_map_path is not None or dose_rate_map_uncertainty_path is not None,
            resample=resample_target, method_params=method_params,
        )
        if not labels_path:
            raise ValueError("Labels path is required with a ROI TIA table (the ROI masses).")
        results = compute_roi_dose_tia_table(
            image_path, labels=Path(labels_path), method=method, ct_image=Path(ct_path) if ct_path else None,
            isotope=isotope, rois=rois, method_params=method_params, resample=resample_target, verbose=verbose,
        )
        if output_path:
            write_results(results, output_path)
        else:
            pretty_print_dose(results)
        return results

    # Multi-timepoint (MTP) dispatch
    if timepoints is not None or isinstance(image_path, (list, tuple)):
        if kinetics_path is not None:
            raise ValueError("--kinetics goes with the activity image of one time point (the map's).")
        if dose_rate_map_path is not None or dose_rate_map_uncertainty_path is not None:
            raise ValueError("A dose-rate map (or its uncertainty) cannot be used with multiple time points.")
        check_unused_options(
            method or "jackson2013",
            multi_tp=True,
            cascade=cascade,
            hu_threshold=hu_threshold,
            dose_rate=dose_rate,
            total_activity_mbq=total_activity_mbq,
            resample=resample_target,
            method_params=method_params,
        )
        tp_list = timepoints if timepoints is not None else image_path
        extracted_paths = []
        extracted_labels = []
        extracted_cts = []
        extracted_times = []
        has_times = False
        for tp in tp_list:
            if isinstance(tp, (str, Path)):
                extracted_paths.append(Path(tp))
                extracted_labels.append(None)
                extracted_cts.append(None)
                extracted_times.append(None)
            elif isinstance(tp, dict):
                p = tp.get("image_path") or tp.get("image") or tp.get("path")
                if not p:
                    raise ValueError(f"Time point {len(extracted_paths) + 1}: no image ('image' key).")
                extracted_paths.append(Path(p))
                lbl_tp = tp.get("labels_path") or tp.get("labels")
                extracted_labels.append(Path(lbl_tp) if lbl_tp else None)
                ct_tp = tp.get("ct_path") or tp.get("ct")
                extracted_cts.append(Path(ct_tp) if ct_tp else None)
                t = tp.get("time_h") if "time_h" in tp else tp.get("time")
                if t is not None:
                    has_times = True
                    extracted_times.append(float(t))
                else:
                    extracted_times.append(None)
            else:
                extracted_paths.append(tp)
                extracted_labels.append(None)
                extracted_cts.append(None)
                extracted_times.append(None)

        # per time point: the config time_h, else the sidecar (see compute_roi_dose_mtp)
        times_h = extracted_times if has_times else None

        # Merge per-timepoint and global labels / CT:
        # If both are provided (global labels and one per tp, the one per tp is used)
        resolved_labels = [
            (lbl if lbl is not None else (Path(labels_path) if labels_path else None))
            for lbl in extracted_labels
        ]
        resolved_cts = [
            (c if c is not None else (Path(ct_path) if ct_path else None))
            for c in extracted_cts
        ]

        if not method:
            raise ValueError("Dosimetry method ('method') must be provided.")
        isotope = resolve_isotope(isotope, [None] * len(extracted_paths), extracted_paths)

        for idx, lbl in enumerate(resolved_labels):
            if lbl is None:
                raise ValueError(
                    f"Labels segmentation missing for timepoint {idx + 1}. "
                    "Provide a global 'labels' or specify 'labels' per timepoint."
                )

        ref_labels_path = resolved_labels[0]

        if output_path is not None:
            output_path = Path(output_path)

        if method_params is None:
            method_params = {}

        labels_map = check_dosimetry_inputs(
            method=method,
            isotope=isotope,
            labels_path=ref_labels_path,
            rois=rois,
            method_params=method_params,
        )

        for p in extracted_paths:
            if isinstance(p, Path) and not p.exists():
                raise FileNotFoundError(f"Activity image not found: {p}")
        for lbl in resolved_labels:
            if isinstance(lbl, Path) and not lbl.exists():
                raise FileNotFoundError(f"Labels image not found: {lbl}")
        for c in resolved_cts:
            if isinstance(c, Path) and not c.exists():
                raise FileNotFoundError(f"CT image not found: {c}")

        results = compute_roi_dose_mtp(
            images=extracted_paths,
            labels=resolved_labels,
            method=method,
            isotope=isotope,
            times_h=times_h,
            ct_image=resolved_cts if any(c is not None for c in resolved_cts) else None,
            rois=rois,
            labels_map=labels_map,
            labels_path=resolved_labels,
            ct_path=resolved_cts if any(c is not None for c in resolved_cts) else None,
            method_params=method_params,
            verbose=verbose,
            resample=resample_target,
        )

        if output_path:
            write_results(results, output_path)
        else:
            pretty_print_dose(results)

        return results

    if not image_path:
        raise ValueError("Activity image path ('image') must be provided.")
    if not method:
        raise ValueError("Dosimetry method ('method') must be provided.")
    isotope = resolve_isotope(isotope, [None], [image_path] if image_path else [None])

    image_path = Path(image_path)
    if labels_path is not None:
        labels_path = Path(labels_path)
    if ct_path is not None:
        ct_path = Path(ct_path)
    if output_path is not None:
        output_path = Path(output_path)

    # 1. Fast boundary/input checks before reading heavy images
    if method_params is None:
        method_params = {}

    method_key = method.lower()
    labels_map = {}
    if method_key != "ldm":
        if not labels_path:
            raise ValueError("Labels path is required for S-value dosimetry methods.")
        labels_map = check_dosimetry_inputs(
            method=method,
            isotope=isotope,
            labels_path=labels_path,
            rois=rois,
            method_params=method_params,
        )
    else:
        if labels_path is not None:
            labels_map = check_dosimetry_inputs(
                method=method,
                isotope=isotope,
                labels_path=labels_path,
                rois=rois,
                method_params=method_params,
            )
        else:
            check_dosimetry_inputs(
                method=method,
                isotope=isotope,
                labels_path=None,
                rois=None,
                method_params=None,
            )

    if resample_target == "like_ct" and not ct_path:
        raise ValueError(
            "Cannot resample like CT image because companion CT path was not provided."
        )

    if not image_path.exists():
        raise FileNotFoundError(f"Activity image not found: {image_path}")
    if dose_rate_map_path is not None:
        dose_rate_map_path = Path(dose_rate_map_path)
        if not dose_rate_map_path.exists():
            raise FileNotFoundError(f"Dose-rate map not found: {dose_rate_map_path}")
    if dose_rate_map_uncertainty_path is not None:
        dose_rate_map_uncertainty_path = Path(dose_rate_map_uncertainty_path)
        if not dose_rate_map_uncertainty_path.exists():
            raise FileNotFoundError(f"Dose-rate map uncertainty not found: {dose_rate_map_uncertainty_path}")
    if labels_path is not None and not labels_path.exists():
        raise FileNotFoundError(f"Labels image not found: {labels_path}")

    logger.info(f"Reading activity image: {image_path}")
    image = sitk.ReadImage(str(image_path))

    labels = None
    if labels_path is not None:
        logger.info(f"Reading labels image: {labels_path}")
        labels = sitk.ReadImage(str(labels_path))

    ct_image = None
    if ct_path:
        if not ct_path.exists():
            raise FileNotFoundError(f"CT image not found: {ct_path}")
        logger.info(f"Reading companion CT image: {ct_path}")
        ct_image = sitk.ReadImage(str(ct_path))

    # Perform resampling if target is specified
    if resample_target:
        logger.info(f"Resampling images to align grids: target is {resample_target}")
        from radot.resampling import PER_VOXEL_UNITS, resample_image
        from radot.meta import get_metadata_case_insensitive

        modality = (
            get_metadata_case_insensitive(image, "modality", image_path) or "spect"
        )
        unit = get_metadata_case_insensitive(image, "unit", image_path)
        preserve_total = unit is not None and unit.lower() in PER_VOXEL_UNITS

        if resample_target == "like_activity":
            if labels is not None:
                labels = resample_image(
                    labels, image_type="labels", reference_image=image
                )
            if ct_image is not None:
                ct_image = resample_image(
                    ct_image,
                    image_type="ct",
                    preserve_total=False,
                    gaussian=True,
                    reference_image=image,
                )
        elif resample_target == "like_labels":
            if labels is None:
                raise ValueError(
                    "Cannot resample like labels because labels image is not provided."
                )
            image = resample_image(
                image,
                image_type=modality.lower(),
                preserve_total=preserve_total,
                gaussian=True,
                reference_image=labels,
            )
            if ct_image is not None:
                ct_image = resample_image(
                    ct_image,
                    image_type="ct",
                    preserve_total=False,
                    gaussian=True,
                    reference_image=labels,
                )
        elif resample_target == "like_ct":
            if ct_image is None:
                raise ValueError(
                    "Cannot resample like CT because CT image is not provided."
                )
            image = resample_image(
                image,
                image_type=modality.lower(),
                preserve_total=preserve_total,
                gaussian=True,
                reference_image=ct_image,
            )
            if labels is not None:
                labels = resample_image(
                    labels, image_type="labels", reference_image=ct_image
                )
        else:
            raise ValueError(f"Unknown resample target: {resample_target}")

    results = compute_roi_dose(
        image=image,
        labels=labels,
        **choice,
        isotope=isotope,
        rois=rois,
        ct_image=ct_image,
        total_activity_mbq=total_activity_mbq,
        image_path=image_path,
        labels_path=labels_path,
        verbose=verbose,
        method_params=method_params,
        hu_threshold=hu_threshold,
        dose_rate=dose_rate,
        cascade=cascade,
        dose_rate_map_path=dose_rate_map_path,
        dose_rate_map_activity_mbq=dose_rate_map_activity_mbq,
        kinetics=Path(kinetics_path) if kinetics_path is not None else None,
        dose_rate_map_uncertainty=dose_rate_map_uncertainty_path,
    )

    if method_key == "ldm":
        if labels_path is not None:
            # voxel method with ROIs: write both the dose image and the ROI table
            results_dict, dose_image = results
            if output_path:
                if _is_image_path(output_path):
                    image_out, table_out = output_path, _with_suffix(output_path, "_rois.json")
                else:
                    table_out, image_out = output_path, _with_suffix(output_path, "_dose.nii.gz")
                _write_dose_image(dose_image, image_out, image_path, run_dose_rate, isotope)
                write_results(results_dict, table_out)
            pretty_print_dose(results_dict)
            return results
        if not output_path:
            output_path = Path("dose.nii.gz")
        _write_dose_image(results, output_path, image_path, run_dose_rate, isotope)
        return results

    # Print results to stdout
    if output_path:
        write_results(results, output_path)
    else:
        # Pretty print results as a table
        pretty_print_dose(results)

    return results


IMAGE_SUFFIXES = (".nii", ".nii.gz", ".nrrd", ".mhd", ".mha")


def _is_image_path(path: Path) -> bool:
    return path.name.lower().endswith(IMAGE_SUFFIXES)


def _with_suffix(path: Path, suffix: str) -> Path:
    """dose.nii.gz + '_rois.json' -> dose_rois.json (the image sidecar is dose.json)."""
    name = path.name
    for ext in IMAGE_SUFFIXES + (".json",):
        if name.lower().endswith(ext):
            name = name[: -len(ext)]
            break
    return path.with_name(name + suffix)


def _write_dose_image(dose_image: sitk.Image, path: Path, image_path: Path, dose_rate: bool,
                      isotope: Optional[str] = None) -> None:
    """Dose (or dose rate) image and its sidecar: unit, radionuclide, the patient data and the time of the
    activity image (sidecar, else header). A dose-rate image is at the acquisition time
    (`decay_correction: none`), so that `radot integrate` can fit it (fit after). An unreadable sidecar
    of the activity image is an error (meta._read_sidecar)."""
    import json

    from radot.dose.compute import resolve_isotope
    from radot.meta import get_metadata_case_insensitive, get_sidecar_path, get_time_from_injection_h, metadata_number

    logger.info(f"Saving dose image to: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    sitk.WriteImage(dose_image, str(path))
    meta = {"modality": "dose", "unit": "gy/h" if dose_rate else "gy"}
    for key in ("weight", "activity", "height", "sex", "injection_date", "acquisition_date"):
        v = get_metadata_case_insensitive(None, key, image_path)
        if v is not None:
            meta[key] = metadata_number(v, key) if key in ("weight", "activity", "height") else v
    t = get_metadata_case_insensitive(None, "time_from_injection", image_path)
    if t is not None:
        meta["time_from_injection"] = float(get_time_from_injection_h(None, image_path))
    meta["radionuclide"] = resolve_isotope(isotope, [None], [image_path])
    if dose_rate:
        meta["decay_correction"] = "none"  # computed from the activity at the acquisition time
    sidecar = get_sidecar_path(path)
    logger.info(f"Saving metadata to sidecar: {sidecar}")
    sidecar.write_text(json.dumps(meta, indent=4))


# Format of the dose results file. Version 1: {"radot_results": 1, "radot_version": ..., "rois": {...}}.
# The ROI table is under "rois"; other top-level keys (e.g. the provenance) may be added without a new
# version; a change of the "rois" entries gets a new version.
RESULTS_FORMAT = 1


def results_document(results: dict) -> dict:
    """The JSON document of a ROI results table (the dict returned by compute_roi_dose)."""
    from radot import __version__

    return {"radot_results": RESULTS_FORMAT, "radot_version": __version__, "rois": results}


def write_results(results: dict, path: Union[str, Path]) -> None:
    """Write a ROI results table as a radot results file (results_document)."""
    path = Path(path)
    logger.info(f"Saving dose results to: {path}")
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        json.dump(results_document(results), f, indent=4)


def read_results(path: Union[str, Path]) -> dict:
    """The ROI table ({roi: {...}}) of a radot results file. A file that is not a radot results file, or
    of an unknown format version, is an error."""
    path = Path(path)
    with open(path, "r") as f:
        doc = json.load(f)
    if not isinstance(doc, dict) or "radot_results" not in doc or not isinstance(doc.get("rois"), dict):
        raise ValueError(
            f"{path.name} is not a radot results file (no 'radot_results' and 'rois' keys). Files written "
            f"before radot {RESULTS_FORMAT} format hold the ROI table at the top level: recompute them."
        )
    if doc["radot_results"] != RESULTS_FORMAT:
        raise ValueError(
            f"{path.name}: results format {doc['radot_results']!r}, this radot reads format {RESULTS_FORMAT}."
        )
    return doc["rois"]


def pretty_print_dose(results: dict) -> None:
    """Pretty print dosimetry results as a table."""
    import sys

    is_rate = any("mean_dose_rate_gyh" in data for data in results.values())
    has_tia = any("tia_mbq_h" in data for data in results.values())
    if is_rate:
        headers = ["ROI", "Mean Dose Rate (Gy/h)", "Mass (g)", "Volume (mL)"]
    elif has_tia:
        headers = [
            "ROI",
            "Mean Dose (Gy)",
            "Mass (g)",
            "Volume (mL)",
            "Teff (h)",
            "TIA (MBq.h)",
        ]
    else:
        headers = ["ROI", "Mean Dose (Gy)", "Mass (g)", "Volume (mL)", "Teff (h)"]

    has_map_unc = any("map_unc_rel" in data for data in results.values())
    rows = []
    for roi, data in results.items():
        if is_rate:
            mean_val = data.get("mean_dose_rate_gyh", 0.0)
            rows.append(
                [
                    roi,
                    f"{mean_val:.3f}",
                    f"{data['roi_mass_g']:.3f}",
                    f"{data['roi_volume_ml']:.3f}",
                ]
            )
        elif has_tia:
            rows.append(
                [
                    roi,
                    f"{data['mean_dose_gy']:.3f}",
                    f"{data['roi_mass_g']:.3f}",
                    f"{data['roi_volume_ml']:.3f}",
                    f"{data['roi_teff_h']:.1f}" if "roi_teff_h" in data else "-",
                    f"{data.get('tia_mbq_h', 0.0):.2f}",
                ]
            )
        else:
            rows.append(
                [
                    roi,
                    f"{data['mean_dose_gy']:.3f}",
                    f"{data['roi_mass_g']:.3f}",
                    f"{data['roi_volume_ml']:.3f}",
                    f"{data['roi_teff_h']:.1f}",
                ]
            )

    if not rows:
        sys.stdout.write("No dose computed.\n")
        return

    if has_map_unc:  # statistical uncertainty of the dose-rate map (--dose-rate-map-uncertainty)
        headers = headers + ["Map unc. (%)"]
        for row, data in zip(rows, results.values()):
            rel = data.get("map_unc_rel")
            row.append("-" if rel is None else f"{100.0 * rel:.2f}")

    # Compute column widths
    col_widths = [len(h) for h in headers]
    for row in rows:
        for i, val in enumerate(row):
            col_widths[i] = max(col_widths[i], len(val))

    def format_row(row_data):
        parts = []
        for i, val in enumerate(row_data):
            width = col_widths[i]
            if i == 0:  # left aligned
                parts.append(val.ljust(width))
            else:  # right aligned
                parts.append(val.rjust(width))
        return " | ".join(parts)

    header_line = format_row(headers)
    separator = "-+-".join("-" * w for w in col_widths)

    sys.stdout.write("\n" + header_line + "\n")
    sys.stdout.write(separator + "\n")
    for row in rows:
        sys.stdout.write(format_row(row) + "\n")
    sys.stdout.write("\n")
