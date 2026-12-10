import click
from pathlib import Path

CONTEXT_SETTINGS = dict(help_option_names=["-h", "--help"])


@click.group(context_settings=CONTEXT_SETTINGS)
@click.option(
    "-v",
    "--verbose",
    is_flag=True,
    help="Show verbose debugging logs and Python stack trace on errors.",
)
@click.option(
    "-q",
    "--quiet",
    is_flag=True,
    help="Silence progress/status output, showing only errors.",
)
@click.version_option(version="0.1.0")
@click.pass_context
def main(ctx, verbose, quiet):
    """radot: Radiopharmaceutical Open Toolbox command-line tools."""
    if verbose and quiet:
        raise click.UsageError("Options --verbose and --quiet are mutually exclusive.")
    ctx.ensure_object(dict)
    ctx.obj["verbose"] = verbose
    ctx.obj["quiet"] = quiet
    from radot.log import configure_logging

    configure_logging(verbose=verbose, quiet=quiet)


def handle_cli_exception(e: Exception) -> None:
    """Helper to handle exceptions in CLI commands, showing tracebacks in verbose mode."""
    ctx = click.get_current_context(silent=True)
    verbose = False
    if ctx and ctx.obj:
        verbose = ctx.obj.get("verbose", False)
    if ctx and ctx.params and ctx.params.get("verbose"):
        verbose = True
    if verbose:
        raise e
    else:
        raise click.ClickException(str(e))


#### SEGMENTATION ####
@main.command()
@click.argument("ct_path", type=click.Path(exists=True, path_type=Path))
@click.option(
    "-o",
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Output label image path. Defaults to labels_all.nii.gz or labels_head.nii.gz depending on mode.",
)
@click.option(
    "--mode",
    default="total",
    help="TotalSegmentator mode (e.g. total, head_glands_cavities, body, etc.).",
)
@click.option(
    "--fast", is_flag=True, help="Run TotalSegmentator in fast mode (lower resolution)."
)
def segment(ct_path, output_path, mode, fast):
    """Segment CT and group/name labels according to AAPM TG-263."""
    from radot.segmentation import segment_ct

    if output_path is None:
        if mode == "total":
            output_path = Path("labels_all.nii.gz")
        elif mode == "head_glands_cavities":
            output_path = Path("labels_head.nii.gz")
        else:
            output_path = Path(f"labels_{mode}.nii.gz")

    try:
        segment_ct(ct_path, output_path, mode, fast)
        import os
        import sys

        if "pytest" not in sys.modules and "_pytest" not in sys.modules:
            os._exit(0)
    except Exception as e:
        handle_cli_exception(e)


#### ROIS STATISTICS ####
@main.command()
@click.argument(
    "labels_path", required=False, type=click.Path(exists=True, path_type=Path)
)
@click.option(
    "-i",
    "--image",
    "image_path",
    required=True,
    type=click.Path(exists=True, path_type=Path),
    help="Input image (CT/PET/SPECT) to compute stats on.",
)
@click.option(
    "-t",
    "--type",
    "image_type",
    type=click.Choice(["ct", "pet", "spect", "dose"], case_sensitive=False),
    help="Image modality type.",
)
@click.option(
    "-o",
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Optional path to output stats as JSON. Defaults to printing to console.",
)
@click.option(
    "--labels", help="Comma-separated list of label IDs to filter (e.g. 5,12)."
)
@click.option(
    "--rois",
    multiple=True,
    help="Comma-separated list of ROI names to filter (e.g. Kidney_L,Spleen). Can be specified multiple times.",
)
@click.option(
    "--resample-to",
    default="labels",
    type=click.Choice(["labels", "image"], case_sensitive=False),
    help="Grid alignment target (labels or image).",
)
@click.option(
    "--sigma",
    type=float,
    help="Optional standard deviation (in mm) of the Gaussian smoothing kernel used for peak computation.",
)
@click.option(
    "--unit",
    type=click.Choice(["hu", "suv", "bqml", "bq", "gy"], case_sensitive=False),
    help="Current unit of the image. Required to determine if activity should be preserved (e.g. bq) during resampling.",
)
def stats(
    labels_path,
    image_path,
    image_type,
    output_path,
    labels,
    rois,
    resample_to,
    sigma,
    unit,
):
    """Compute volume and intensity statistics for labels."""
    from radot.stats import compute_stats_file

    # Parse labels list
    labels_list = None
    if labels:
        try:
            labels_list = [int(x.strip()) for x in labels.split(",") if x.strip()]
        except ValueError:
            raise click.BadParameter(
                "Labels must be a comma-separated list of integers."
            )

    # Parse rois list
    rois_list = []
    if rois:
        for r in rois:
            for item in r.split(","):
                item_stripped = item.strip()
                if item_stripped:
                    rois_list.append(item_stripped)
    if not rois_list:
        rois_list = None

    try:
        compute_stats_file(
            labels_path=labels_path,
            image_path=image_path,
            image_type=image_type.lower() if image_type else None,
            output_path=output_path,
            labels=labels_list,
            rois=rois_list,
            resample_to=resample_to.lower(),
            sigma=sigma,
            unit=unit,
        )
    except Exception as e:
        handle_cli_exception(e)


#### RESAMPlING  ####
@main.command()
@click.argument("image_path", type=click.Path(exists=True, path_type=Path))
@click.option(
    "-s",
    "--spacing",
    type=float,
    nargs=3,
    help="Target spacing in mm (e.g. -s 4 4 4).",
)
@click.option(
    "-l",
    "--like",
    "like_path",
    type=click.Path(exists=True, path_type=Path),
    help="Reference image path to match grid layout (spacing, size, origin, direction).",
)
@click.option(
    "-t",
    "--type",
    "image_type",
    type=click.Choice(["ct", "labels", "pet", "spect", "dose"], case_sensitive=False),
    help="Image type to resample (ct, labels, pet, spect, dose).",
)
@click.option(
    "-o",
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Optional path to output the resampled image. Defaults to <name>_<spacing>mm.<ext> or <name>_like_<ref>.<ext>.",
)
@click.option(
    "--unit",
    type=click.Choice(["hu", "suv", "sul", "bqml", "bq", "bqs", "bqsml", "gy"], case_sensitive=False),
    help="Unit of the image. Default: the unit in the image sidecar (hu for a CT without one). "
    "Per-voxel units (bq, bqs) keep their total.",
)
@click.option(
    "--preserve-total",
    is_flag=True,
    help="Preserve total activity/value instead of concentration (scales by voxel volume ratio).",
)
@click.option(
    "--gaussian/--no-gaussian",
    default=True,
    help="Apply a Gaussian anti-aliasing filter when downsampling (continuous images only). Enabled by default.",
)
def resample(
    image_path,
    spacing,
    like_path,
    image_type,
    output_path,
    unit,
    preserve_total,
    gaussian,
):
    """Resample an image to a target spacing or to match another image grid."""

    if not spacing and not like_path:
        raise click.UsageError(
            "Either --spacing (-s) or --like (-l) must be specified."
        )
    if spacing and like_path:
        raise click.UsageError("Cannot specify both --spacing (-s) and --like (-l).")

    image_type_lower = image_type.lower() if image_type else None

    if output_path is None:
        suffix = "".join(image_path.suffixes)
        base = image_path.name[: -len(suffix)] if suffix else image_path.name

        if like_path:
            like_suffix = "".join(like_path.suffixes)
            like_base = (
                like_path.name[: -len(like_suffix)] if like_suffix else like_path.name
            )
            output_path = Path(f"{base}_like_{like_base}{suffix}")
        else:
            # Format spacing to remove trailing decimals if integers (e.g. 4.0 -> 4)
            if len(set(spacing)) == 1:
                sp_str = f"{spacing[0]:g}"
            else:
                sp_str = "x".join(f"{s:g}" for s in spacing)

            output_path = Path(f"{base}_{sp_str}mm{suffix}")

    try:
        if like_path:
            from radot.resampling import resample_image_file_like

            resample_image_file_like(
                image_path=image_path,
                like_image_path=like_path,
                output_path=output_path,
                type=image_type_lower,
                unit=unit,
                preserve_total=preserve_total,
                gaussian=gaussian,
            )
        else:
            from radot.resampling import resample_image_file

            resample_image_file(
                image_path=image_path,
                spacing=spacing,
                image_type=image_type_lower,
                output_path=output_path,
                unit=unit,
                preserve_total=preserve_total,
                gaussian=gaussian,
            )
    except Exception as e:
        handle_cli_exception(e)


#### CONVERT UNITS ####
@main.command(name="convert-units")
@click.argument("image_path", type=click.Path(exists=True, path_type=Path))
@click.option(
    "-f",
    "--from-unit",
    type=click.Choice(["bq", "bqml", "suv", "sul"], case_sensitive=False),
    help="Current unit of the image.",
)
@click.option(
    "-t",
    "--to-unit",
    required=True,
    type=click.Choice(["bq", "bqml", "suv", "sul"], case_sensitive=False),
    help="Target unit of the image.",
)
@click.option(
    "-o",
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Output path. Defaults to a modified filename like <base>_<to-unit>.<ext>.",
)
@click.option(
    "--weight",
    type=float,
    help="Patient weight in kg (required for SUV/SUL conversions).",
)
@click.option(
    "--activity",
    type=float,
    help="Injected activity in MBq (required for SUV/SUL conversions).",
)
@click.option(
    "--height",
    type=float,
    help="Patient height in cm (required for SUL conversions).",
)
@click.option(
    "--sex",
    type=click.Choice(["male", "female"], case_sensitive=False),
    help="Patient sex (required for SUL conversions).",
)
@click.option(
    "--lbm-method",
    type=click.Choice(["james", "janmahasatian", "segmentation"], case_sensitive=False),
    default="james",
    show_default=True,
    help="Method to compute Lean Body Mass (LBM) for SUL.",
)
@click.option(
    "-l",
    "--labels",
    "labels_path",
    type=click.Path(exists=True, path_type=Path),
    help="Optional labels image path (required for segmentation-based LBM).",
)
@click.option(
    "--radionuclide",
    "--isotope",
    type=str,
    help="Radionuclide (e.g. F18, Ga68, Lu177; not a tracer name) for the decay correction of SUV/SUL.",
)
@click.option(
    "--injection-date",
    type=str,
    help="Radiopharmaceutical injection date (YYYY-MM-DD HH:MM:SS).",
)
@click.option(
    "--acquisition-date",
    type=str,
    help="Acquisition date (YYYY-MM-DD HH:MM:SS).",
)
@click.option(
    "--decay-factor",
    type=float,
    help="Explicit decay factor of the injected activity (1 = no decay correction), instead of the dates.",
)
def convert_units(
    image_path,
    from_unit,
    to_unit,
    output_path,
    weight,
    activity,
    height,
    sex,
    lbm_method,
    labels_path,
    radionuclide,
    injection_date,
    acquisition_date,
    decay_factor,
):
    """Convert units of a radioactive image (PET/SPECT)."""
    from radot.convert import convert_image_units_file

    try:
        convert_image_units_file(
            image_path=image_path,
            from_unit=from_unit,
            to_unit=to_unit,
            output_path=output_path,
            weight=weight,
            activity=activity,
            height=height,
            sex=sex,
            lbm_method=lbm_method,
            labels_path=labels_path,
            radionuclide=radionuclide,
            injection_date=injection_date,
            acquisition_date=acquisition_date,
            decay_factor=decay_factor,
        )
    except Exception as e:
        handle_cli_exception(e)


#### IMAGE METADATA ####
def common_meta_options(f):
    import click

    f = click.argument("image_path", type=click.Path(exists=True, path_type=Path))(f)
    f = click.option(
        "--modality",
        type=click.Choice(["ct", "pet", "spect", "dose"], case_sensitive=False),
        help="Modality type to store (ct, pet, spect, dose).",
    )(f)
    f = click.option(
        "--unit",
        type=click.Choice(
            ["hu", "suv", "bqml", "bq", "gy", "gy/h", "gy/s", "sul", "bqs", "bqsml"], case_sensitive=False
        ),
        help="Physical unit of voxel values (hu, suv, bqml, bq, gy, gy/h, gy/s, sul, bqs, bqsml).",
    )(f)
    f = click.option(
        "--weight",
        type=float,
        help="Patient weight in kg.",
    )(f)
    f = click.option(
        "--activity",
        type=float,
        help="Injected activity in MBq.",
    )(f)
    f = click.option(
        "--injection-date",
        "--injection-time",
        "injection_date",
        help="Injection date and time (YYYY-MM-DD HH:MM:SS).",
    )(f)
    f = click.option(
        "--acquisition-date",
        "--acquisition-time",
        "acquisition_date",
        help="Acquisition date and time (YYYY-MM-DD HH:MM:SS).",
    )(f)
    f = click.option(
        "--time-from-injection",
        "time_from_injection",
        help="Time elapsed from injection to acquisition (day:hours:min).",
    )(f)
    f = click.option(
        "--height",
        type=float,
        help="Patient height in cm.",
    )(f)
    f = click.option(
        "--sex",
        type=click.Choice(["male", "female"], case_sensitive=False),
        help="Patient sex.",
    )(f)
    f = click.option(
        "--radionuclide",
        "--rad",
        "radionuclide",
        help="Radionuclide (e.g. Lu177).",
    )(f)
    f = click.option(
        "--decay-correction",
        "decay_correction",
        type=click.Choice(["start", "none", "admin"], case_sensitive=False),
        help="Decay correction of the activity values (DICOM 0054,1102): start (acquisition start), "
        "none (not corrected), admin (corrected to the injection time).",
    )(f)
    return f


@main.command(name="meta-list")
def meta_list():
    """List all possible metadata keys, valid choices, formats, and descriptions."""
    import sys

    sys.stdout.write("Supported image metadata keys:\n")
    sys.stdout.write("  - modality: Image modality type.\n")
    sys.stdout.write("              Valid choices: ct, pet, spect, dose\n")
    sys.stdout.write("  - unit: Physical unit of voxel values.\n")
    sys.stdout.write("          Valid choices: hu, suv, bqml, bq, gy, gy/h, gy/s, sul, bqs, bqsml\n")
    sys.stdout.write("  - weight: Patient weight (in kg).\n")
    sys.stdout.write("            Format: floating point number\n")
    sys.stdout.write("  - activity: Injected activity (in MBq).\n")
    sys.stdout.write("              Format: floating point number\n")
    sys.stdout.write("  - injection_date: Injection date and time.\n")
    sys.stdout.write("                    Format: YYYY-MM-DD HH:MM:SS\n")
    sys.stdout.write("  - acquisition_date: Acquisition date and time.\n")
    sys.stdout.write("                      Format: YYYY-MM-DD HH:MM:SS\n")
    sys.stdout.write(
        "  - time_from_injection: Time elapsed from injection to acquisition (computed helper option, not stored directly).\n"
    )
    sys.stdout.write("                         Format: day:hours:min (e.g. 1:12:30)\n")
    sys.stdout.write("  - height: Patient height (in cm).\n")
    sys.stdout.write("            Format: floating point number\n")
    sys.stdout.write("  - sex: Patient sex.\n")
    sys.stdout.write("         Valid choices: male, female\n")
    sys.stdout.write("  - radionuclide: Radionuclide (option --radionuclide or --rad).\n")
    sys.stdout.write("                  Format: name known to ICRP 107 (e.g. Lu177, Y90, Tc99m)\n")
    sys.stdout.write("  - decay_correction: Time reference of the activity values (DICOM 0054,1102).\n")
    sys.stdout.write("                      Valid choices: start, none, admin (decay-corrected to the injection)\n")
    sys.stdout.write("                      Required for activity images (bq, bqml, suv, sul) used at a time point.\n")


@main.command(name="meta")
@common_meta_options
def meta(
    image_path,
    modality,
    unit,
    weight,
    activity,
    injection_date,
    acquisition_date,
    time_from_injection,
    height,
    sex,
    radionuclide,
    decay_correction,
):
    """Read or write image metadata fields."""
    _run_meta_command(
        image_path,
        modality,
        unit,
        weight,
        activity,
        injection_date,
        acquisition_date,
        time_from_injection,
        height,
        sex,
        radionuclide,
        decay_correction,
    )


@main.command(name="info")
@common_meta_options
def info(
    image_path,
    modality,
    unit,
    weight,
    activity,
    injection_date,
    acquisition_date,
    time_from_injection,
    height,
    sex,
    radionuclide,
    decay_correction,
):
    """Alias for 'meta' command to read or write image metadata fields."""
    _run_meta_command(
        image_path,
        modality,
        unit,
        weight,
        activity,
        injection_date,
        acquisition_date,
        time_from_injection,
        height,
        sex,
        radionuclide,
        decay_correction,
    )


def _run_meta_command(
    image_path,
    modality,
    unit,
    weight,
    activity,
    injection_date,
    acquisition_date,
    time_from_injection,
    height,
    sex,
    radionuclide,
    decay_correction,
):
    from radot.meta import manage_metadata

    try:
        manage_metadata(
            image_path=image_path,
            modality=modality,
            unit=unit,
            weight=weight,
            activity=activity,
            injection_date=injection_date,
            acquisition_date=acquisition_date,
            time_from_injection=time_from_injection,
            height=height,
            sex=sex,
            radionuclide=radionuclide,
            decay_correction=decay_correction,
        )
    except Exception as e:
        handle_cli_exception(e)


#### DICOM CONVERSION ####
@main.command()
@click.argument("dicom_path", type=click.Path(exists=True, path_type=Path))
@click.option(
    "-o",
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Output image path (e.g. ct.nii.gz).",
)
@click.option(
    "--all-tags",
    "all_tags",
    is_flag=True,
    help="Print all DICOM tags present in the image header.",
)
@click.option(
    "--series",
    default=None,
    help="Series to convert when the folder holds several: a unique part of its Series Instance UID "
    "(listed in the error, or by radot dicom-list).",
)
def dicom(dicom_path, output_path, all_tags, series):
    """Convert DICOM directory or single file to another format (NIfTI, NRRD)."""
    from radot.dicom import convert_dicom

    try:
        convert_dicom(dicom_path, output_path, all_tags, series=series)
    except Exception as e:
        handle_cli_exception(e)


@main.command(name="dicom-list")
@click.argument("folder_path", type=click.Path(exists=True, path_type=Path))
def dicom_list(folder_path):
    """List all DICOM series in a folder and subfolders recursively, sorted by date."""
    from radot.dicom import list_dicom_series, print_dicom_series

    click.echo(f"Scanning folder recursively for DICOM series: {folder_path}\n")
    try:
        series_list = list_dicom_series(folder_path)
        print_dicom_series(series_list)
    except Exception as e:
        handle_cli_exception(e)


@main.command(name="dose-list")
def dose_list():
    """List the dose methods: each is a dose-rate engine x a time model."""
    import sys
    from radot.dose.presets import COMBINATIONS, ENGINE_TIME_MODEL_PAIRS, ENGINES, METHOD_PRESETS
    from radot.dose.roi import ENGINE_FORMULA, TIME_FORMULA
    from radot.dose.time_models import TIME_MODELS

    engine_notes = {
        "svalue": "organ level, OpenDose self S-value, mass scaled (phantom: --phantom or sidecar sex)",
        "hanscheid2017": "organ level, empirical constant 0.125, Lu177 only; C = mean concentration (MBq/mL)",
        "ldm": "voxel level, local deposition of the non-penetrating emissions (--cascade, --hu-threshold)",
        "map": "voxel level, external Monte Carlo dose-rate map (--dose-rate-map)",
    }
    time_notes = {
        "tia": "time-integrated activity image (unit bqs, bqsml)",
        "physical": "physical decay only, Teff = T1/2 physical",
        "hanscheid2018": "one time point, Teff given (--teff), else 2t",
        "teff": "one time point, mono-exponential, Teff given (--teff); hanscheid2017: T1/2 physical by default",
        "kinetics": "ROI TIA of a radot integrate table at a time point of the map (--kinetics)",
        "rate": "dose rate at the acquisition time, in Gy/h (as --dose-rate)",
    }
    w = sys.stdout.write
    w("Dose per ROI: D = Ddot(t) * f, a dose-rate engine (Ddot, Gy/s) x a time model (f, s).\n\n")
    w("Methods (-m), presets of an engine and a time model:\n")
    for m, (e, t) in METHOD_PRESETS.items():
        note = " (set by --kinetics, with --dose-rate-map)" if m == "kinetics" else ""
        w(f"  {m:<15} {e:<14} x {t}{note}\n")
    w(f"  {'jackson2013':<15} {'svalue':<14} x its own tri-exponential fit of 3 time points\n")
    w("  With --dose-rate-map, the engine is map; with a TIA image, the time model is tia (svalue, ldm);\n"
      "  with --dose-rate (ldm, or a map), it is rate.\n\n")
    w("Engines (--engine):\n")
    for e in ENGINES:
        w(f"  {e:<15} Ddot = {ENGINE_FORMULA[e]}\n  {'':<15} {engine_notes[e]}\n")
    w("\nTime models (--time-model):\n")
    for t in TIME_MODELS:
        w(f"  {t:<15} f = {TIME_FORMULA[t]}\n  {'':<15} {time_notes[t]}\n")
    w("\nEngine x time model pairs (--engine E --time-model T, instead of -m):\n")
    for e in ENGINES:
        items = []
        for (pe, t), (name, rate) in ENGINE_TIME_MODEL_PAIRS.items():
            if pe == e:
                items.append(t if name in COMBINATIONS else f"{t} (= {name}{' --dose-rate' if rate else ''})")
        w(f"  {e:<15} {', '.join(items)}\n")


@main.command(name="dose")
@click.argument(
    "image_path", required=False, type=click.Path(exists=True, path_type=Path)
)
@click.option(
    "-c",
    "--config",
    "config_path",
    type=click.Path(exists=True, path_type=Path),
    help="Path to JSON configuration file.",
)
@click.option(
    "-l",
    "--labels",
    "labels_path",
    required=False,
    type=click.Path(exists=True, path_type=Path),
    help="Labels segmentation image path.",
)
@click.option(
    "--ct",
    "ct_path",
    type=click.Path(exists=True, path_type=Path),
    help="Companion CT image path.",
)
@click.option(
    "-m",
    "--method",
    required=False,
    help="Dosimetry method, a preset engine x time model (e.g. madsen2018). See radot dose-list.",
)
@click.option(
    "--engine",
    required=False,
    help="Instead of -m, with --time-model: the dose-rate engine (svalue, hanscheid2017, ldm, map). "
    "See radot dose-list.",
)
@click.option(
    "--time-model",
    "time_model",
    required=False,
    help="Instead of -m, with --engine: the time model (tia, physical, hanscheid2018, teff, kinetics, "
    "rate). See radot dose-list.",
)
@click.option(
    "--isotope",
    required=False,
    help="Radionuclide (e.g. Lu177).",
)
@click.option(
    "--total-activity",
    "total_activity",
    type=float,
    help="Global calibration activity override (in MBq).",
)
@click.option(
    "--rois",
    multiple=True,
    help="Target ROI names. Can be specified multiple times or comma-separated.",
)
@click.option(
    "--teff",
    multiple=True,
    help="Effective half-life params per ROI (e.g. --teff Liver:45.2 --teff Kidney_L:32.1). Can be specified multiple times or comma-separated.",
)
@click.option(
    "--resample",
    type=click.Choice(["like_activity", "like_labels", "like_ct"]),
    help="Optionally resample mismatched images to a specific target grid layout.",
)
@click.option(
    "--hu-threshold",
    type=float,
    default=None,
    help="LDM: voxels with CT HU below this value get no dose (only with a CT). Default: -800.",
)
@click.option(
    "--dose-rate",
    is_flag=True,
    help="Compute instantaneous dose rate (in Gy/h) instead of absorbed dose (in Gy). Only for ldm, or with --dose-rate-map.",
)
@click.option(
    "--dose-rate-map",
    "dose_rate_map_path",
    type=click.Path(exists=True, path_type=Path),
    help="External dose-rate image (e.g. OpenGATE output, Gy/s) computed with the activity image as "
    "source. Replaces the S-value / local deposition; the method selects the time integration.",
)
@click.option(
    "--dose-rate-map-activity",
    "dose_rate_map_activity",
    type=float,
    help="Activity (MBq) that produced the dose-rate map (e.g. the simulated activity). "
    "Default: sidecar 'source_activity_mbq', else the map is an absolute dose rate.",
)
@click.option(
    "--dose-rate-map-uncertainty",
    "dose_rate_map_uncertainty_path",
    type=click.Path(exists=True, path_type=Path),
    help="Relative uncertainty image of the dose-rate map (fraction per voxel, e.g. OpenGATE "
    "output_dose_uncertainty). Adds the statistical uncertainty of each ROI value.",
)
@click.option(
    "--kinetics",
    "kinetics_path",
    type=click.Path(exists=True, path_type=Path),
    help="Hybrid with --dose-rate-map: ROI TIA table (radot integrate) giving the ROI kinetics; the map and "
    "the image are one of its time points. D = Ddot(t) * TIA / A(t) per ROI. Sets the method (kinetics).",
)
@click.option(
    "-o",
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Optional path to output dose JSON file.",
)
@click.option(
    "-v",
    "--verbose",
    is_flag=True,
    help="Print detailed calculation log including all parameters and units.",
)
@click.option(
    "-q",
    "--quiet",
    is_flag=True,
    help="Silence progress/status output, showing only errors.",
)
@click.option(
    "--phantom",
    default=None,
    help="OpenDose phantom (male, female) for the S-value methods. Default: the patient sex in the image sidecar.",
)
@click.option(
    "--cascade/--no-cascade",
    default=False,
    help="Include radioactive decay chain cascade in secular equilibrium (e.g. for Ac225, Ra223).",
)
def dose(
    image_path,
    config_path,
    labels_path,
    ct_path,
    method,
    isotope,
    total_activity,
    rois,
    teff,
    output_path,
    resample,
    verbose,
    phantom,
    quiet,
    hu_threshold,
    dose_rate,
    cascade,
    dose_rate_map_path,
    dose_rate_map_activity,
    kinetics_path,
    dose_rate_map_uncertainty_path,
    engine,
    time_model,
):
    """Compute absorbed doses for specified regions of interest (ROI)."""
    from radot.dose import compute_roi_dose_file, load_dose_config
    from radot.dose.config import merge_dose_config
    from radot.log import configure_logging

    ctx = click.get_current_context(silent=True)

    # Detect if image_path is actually a JSON config file (a radot integrate ROI TIA table is an input)
    from radot.integrate import is_integrate_file

    if (image_path is not None and image_path.name.lower().endswith(".json")
            and not is_integrate_file(image_path)):
        if config_path is None:
            config_path = image_path
            image_path = None

    if image_path is None and config_path is None:
        raise click.UsageError(
            "Missing argument 'IMAGE_PATH' or option '-c' / '--config'."
        )

    # Load configuration if provided
    config_dict = {}
    if config_path is not None:
        try:
            config_dict = load_dose_config(config_path)
        except Exception as e:
            handle_cli_exception(e)

    def param_from_cli(param_name: str) -> bool:
        if ctx:
            return (
                ctx.get_parameter_source(param_name)
                == click.core.ParameterSource.COMMANDLINE
            )
        return False

    cli_quiet = quiet
    cli_verbose = verbose
    if ctx and ctx.obj:
        if not cli_quiet and ctx.obj.get("quiet"):
            cli_quiet = True
        if not cli_verbose and ctx.obj.get("verbose"):
            cli_verbose = True
    if not param_from_cli("quiet") and config_dict.get("quiet"):
        cli_quiet = True
    if not param_from_cli("verbose") and config_dict.get("verbose"):
        cli_verbose = True

    if cli_verbose and cli_quiet:
        raise click.UsageError("Options --verbose and --quiet are mutually exclusive.")
    configure_logging(verbose=cli_verbose, quiet=cli_quiet)

    # Values typed on the command line (ROI list, Teff, phantom parsed first), then the one merge with
    # the config (merge_dose_config): an option always wins over the config
    rois_list = [item.strip() for r in (rois or ()) for item in r.split(",") if item.strip()] or None
    cli_method_params = {}
    if param_from_cli("phantom"):
        cli_method_params["phantom"] = phantom
    for t in teff or ():
        for item in t.split(","):
            item_stripped = item.strip()
            if not item_stripped:
                continue
            parts = item_stripped.split(":")
            if len(parts) != 2:
                raise click.BadParameter(
                    f"Teff parameter '{item_stripped}' must be in ROI:value format (e.g. Liver:45.2)."
                )
            roi_name = parts[0].strip()
            try:
                cli_method_params[roi_name] = {"teff": float(parts[1].strip())}
            except ValueError:
                raise click.BadParameter(f"Invalid teff value: {parts[1]} for ROI: {roi_name}")

    cli_values = {
        "image_path": image_path,
        "labels_path": labels_path,
        "ct_path": ct_path,
        "method": method,
        "engine": engine,
        "time_model": time_model,
        "isotope": isotope,
        "total_activity_mbq": total_activity,
        "rois": rois_list,
        "output_path": output_path,
        "resample_target": resample,
        "hu_threshold": hu_threshold if param_from_cli("hu_threshold") else None,
        "dose_rate": dose_rate if param_from_cli("dose_rate") else None,
        "cascade": cascade if param_from_cli("cascade") else None,
        "dose_rate_map_path": dose_rate_map_path,
        "dose_rate_map_activity_mbq": dose_rate_map_activity,
        "kinetics_path": kinetics_path,
        "dose_rate_map_uncertainty_path": dose_rate_map_uncertainty_path,
        "method_params": cli_method_params,
    }
    merged, _ = merge_dose_config(cli_values, config_dict, given_source="option")

    timepoints = merged["timepoints"]
    image_path, labels_path, ct_path = merged["image_path"], merged["labels_path"], merged["ct_path"]
    method, isotope, output_path = merged["method"], merged["isotope"], merged["output_path"]
    method_params = merged["method_params"]
    engine, time_model = merged["engine"], merged["time_model"]
    if merged["kinetics_path"] is not None and engine is None and time_model is None:
        # --kinetics is the time integration: the method is 'kinetics' (given or not), no other
        if method is not None and method.lower() != "kinetics":
            raise click.UsageError(f"--kinetics sets the time integration: remove -m {method}.")
        method = "kinetics"
    if not image_path and not timepoints:
        raise click.UsageError(
            "Missing required activity image path (provide via argument or config file)."
        )
    if not method and engine is None and time_model is None:
        raise click.UsageError("Missing option '-m' / '--method' (or --engine and --time-model).")
    try:
        from radot.dose.presets import resolve_method

        method_key = resolve_method(
            method, engine, time_model, has_map=merged["dose_rate_map_path"] is not None,
            dose_rate=merged["dose_rate"],
        )[0].lower()
    except ValueError as e:
        raise click.UsageError(str(e))
    has_tp_labels = False
    if timepoints and isinstance(timepoints, (list, tuple)):
        has_tp_labels = any(
            isinstance(tp, dict) and ("labels" in tp or "labels_path" in tp)
            for tp in timepoints
        )
    if method_key != "ldm" and not labels_path and not has_tp_labels:
        raise click.UsageError("Missing option '-l' / '--labels'.")
    if method_key == "ldm" and not labels_path and not output_path:
        raise click.UsageError(
            "Option '-o' / '--output' is required when using the LDM method without labels."
        )

    try:
        compute_roi_dose_file(
            image_path=image_path,
            labels_path=labels_path,
            method=method,
            engine=engine,
            time_model=time_model,
            isotope=isotope,
            ct_path=ct_path,
            total_activity_mbq=merged["total_activity_mbq"],
            rois=merged["rois"],
            method_params=method_params,
            output_path=output_path,
            resample_target=merged["resample_target"],
            verbose=cli_verbose,
            hu_threshold=merged["hu_threshold"],
            dose_rate=merged["dose_rate"],
            cascade=merged["cascade"],
            # the config is already merged above (command line first): not merged a second time
            config=None,
            timepoints=timepoints,
            dose_rate_map_path=merged["dose_rate_map_path"],
            dose_rate_map_activity_mbq=merged["dose_rate_map_activity_mbq"],
            kinetics_path=merged["kinetics_path"],
            dose_rate_map_uncertainty_path=merged["dose_rate_map_uncertainty_path"],
        )
    except Exception as e:
        handle_cli_exception(e)


#### QUALITY CONTROL ####
@main.command(name="integrate")
@click.argument("image_paths", nargs=-1, type=click.Path(exists=True, path_type=Path))
@click.option(
    "-l",
    "--labels",
    "labels_paths",
    multiple=True,
    type=click.Path(exists=True, path_type=Path),
    help="Label image: once (registered time points), or once per image (same order). Required (ROI level).",
)
@click.option(
    "--model",
    help="Time-activity model: f1 ... f6a (fitted, Kletting 2013), auto (with --candidates and --select), "
    "trapezoid (with --head and --tail), or for one image physical, hanscheid2018, madsen2018. See "
    "--list-models.",
)
@click.option(
    "--candidates",
    help="With --model auto: candidate models, comma-separated (e.g. f2,f3,f4a).",
)
@click.option(
    "--select",
    type=click.Choice(["best", "average"]),
    help="With --model auto: best (lowest AICc) or average (Akaike weights > 1 %, as NUKFIT).",
)
@click.option(
    "--error-model",
    "error_model",
    help="Fitted models: variance of the points, constant or proportional (scale estimated from the data), "
    "fsd:X (known fractional SD, e.g. fsd:0.1) or sd:X (known SD, in MBq, or Gy/h for dose rates). No "
    "default.",
)
@click.option(
    "--head",
    type=click.Choice(["zero", "ramp", "const", "extrap"]),
    help="trapezoid, 0 -> t1: zero, ramp (linear from 0), const (first value), extrap (mono-exponential "
    "through the first two points). No default.",
)
@click.option(
    "--tail",
    type=click.Choice(["phys", "fit"]),
    help="trapezoid, after the last point: phys (physical decay) or fit (mono-exponential on the last "
    "--tail-points points). No default.",
)
@click.option("--tail-points", "tail_points", type=int, help="trapezoid --tail fit: number of last points (>= 2).")
@click.option(
    "--teff",
    multiple=True,
    help="hanscheid2018 / madsen2018: effective half-life per ROI in h (e.g. --teff Liver:45). Required for "
    "madsen2018; hanscheid2018 uses 2t when not given.",
)
@click.option("--isotope", help="Radionuclide (default: the image sidecars).")
@click.option(
    "--ct",
    "ct_paths",
    multiple=True,
    type=click.Path(exists=True, path_type=Path),
    help="Dose-rate images only: CT once, or once per image (same order), for the mass-weighted ROI mean dose "
    "rate (without: water density, with a WARNING).",
)
@click.option(
    "--rois",
    multiple=True,
    help="ROI names (repeat or comma-separated). Default: all the ROIs of the labels.",
)
@click.option(
    "--resample",
    type=click.Choice(["like_labels"]),
    help="Resample each image (and CT) to the grid of its labels (else a grid mismatch is an error).",
)
@click.option(
    "-o",
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Output JSON file (radot integrate format).",
)
@click.option("--list-models", is_flag=True, help="List the models and exit.")
def integrate(image_paths, labels_paths, model, candidates, select, error_model, head, tail, tail_points,
              teff, isotope, ct_paths, rois, resample, output_path, list_models):
    """Time integration per ROI. Activity images (bq, bqml): TIA per ROI (fit first; then radot dose on
    the table). Dose-rate images (gy/h, gy/s, e.g. radot dose -m ldm --dose-rate at each time point, with
    its CT): mean absorbed dose per ROI (fit after). Times and decay correction from the sidecars; fitted
    on the values at the acquisition times, physical decay in the model."""
    from radot.integrate import TAC_MODELS, integrate_rois, write_integrate

    if list_models:
        for m in TAC_MODELS.values():
            click.echo(f"{m.name:<13} K={m.n_params}  {m.description}  [--error-model]")
        click.echo(f"{'auto':<13} fit the --candidates, compare with the AICc, --select best|average")
        click.echo(f"{'trapezoid':<13} through the points, --head zero|ramp|const|extrap, --tail phys|fit")
        click.echo(f"{'physical':<13} one image: A(t) e^(λp t) / λp")
        click.echo(f"{'hanscheid2018':<13} one image: A(t) Teff / ln2 (Teff = 2t unless --teff)")
        click.echo(f"{'madsen2018':<13} one image: A(t) e^(λeff t) / λeff (--teff per ROI)")
        return
    if not image_paths:
        raise click.UsageError("Give the activity or dose-rate images (time points).")
    if not labels_paths:
        raise click.UsageError(
            "Missing option '-l' / '--labels': only the ROI level is available (voxel level: later)."
        )
    if not model:
        raise click.UsageError("Missing option '--model' (see --list-models).")
    teff_map = {}
    for item in (x.strip() for t in teff or () for x in t.split(",")):
        if not item:
            continue
        name, sep, value = item.rpartition(":")
        try:
            teff_map[name.strip()] = float(value)
        except ValueError:
            name = ""
        if not sep or not name.strip():
            raise click.BadParameter(f"--teff '{item}': ROI:hours (e.g. Liver:45).")
    cand_list = [c.strip() for c in candidates.split(",") if c.strip()] if candidates else None
    rois_list = [item.strip() for r in (rois or ()) for item in r.split(",") if item.strip()] or None
    try:
        doc = integrate_rois(
            list(image_paths),
            list(labels_paths),
            model=model,
            error_model=error_model,
            candidates=cand_list,
            select=select,
            isotope=isotope,
            rois=rois_list,
            resample=resample,
            head=head,
            tail=tail,
            tail_points=tail_points,
            teff=teff_map or None,
            ct=list(ct_paths) or None,
        )
        if output_path:
            write_integrate(doc, output_path)
    except Exception as e:
        handle_cli_exception(e)

    value_key, se_key, title = (
        ("mean_dose_gy", "mean_dose_se_gy", "Dose (Gy)") if doc["quantity"] == "dose_rate"
        else ("tia_mbq_h", "tia_se_mbq_h", "TIA (MBq.h)")
    )
    click.echo(f"{'ROI':<28} {'model':<8} {title:>12} {'SE':>10} {'Teff term. (h)':>15}  issues")
    for roi, r in doc["rois"].items():
        f = r["fits"].get(r["model"], {})
        se = f"{r[se_key]:.4g}" if r[se_key] is not None else "-"
        teff = f"{f['teff_terminal_h']:.4g}" if f.get("teff_terminal_h") else "-"
        issues = "; ".join(f.get("issues", []))
        click.echo(f"{roi:<28} {r['model']:<8} {r[value_key]:>12.5g} {se:>10} {teff:>15}  {issues}")


@main.command(name="check")
@click.argument(
    "activity_paths", nargs=-1, type=click.Path(exists=True, path_type=Path)
)
@click.option(
    "--ct", "ct_path", type=click.Path(exists=True, path_type=Path), help="CT image."
)
@click.option(
    "-l",
    "--labels",
    "labels_path",
    type=click.Path(exists=True, path_type=Path),
    help="Labels image.",
)
@click.option(
    "--dose",
    "dose_path",
    type=click.Path(exists=True, path_type=Path),
    help="Dose image.",
)
@click.option(
    "-m",
    "--method",
    help="Planned dosimetry method (sets the required sidecar fields).",
)
@click.option(
    "--only",
    multiple=True,
    help="Run only these checks or categories (e.g. meta, meta.patient). Comma-separated or repeated.",
)
@click.option(
    "--skip",
    multiple=True,
    help="Skip these checks or categories. Comma-separated or repeated.",
)
@click.option(
    "--thresholds",
    "thresholds_path",
    type=click.Path(exists=True, path_type=Path),
    help="JSON file of thresholds, merged with the default ones.",
)
@click.option(
    "-o",
    "--output",
    "output_path",
    type=click.Path(path_type=Path),
    help="Write all findings to a JSON report.",
)
@click.option(
    "-a",
    "--all",
    "show_all",
    is_flag=True,
    help="Show all findings (OK and INFO too), not only WARN and FAIL.",
)
@click.option(
    "--strict", is_flag=True, help="Exit code 1 on WARN too (default: on FAIL only)."
)
@click.option("--list", "list_checks", is_flag=True, help="List the checks and exit.")
def check(
    activity_paths,
    ct_path,
    labels_path,
    dose_path,
    method,
    only,
    skip,
    thresholds_path,
    output_path,
    show_all,
    strict,
    list_checks,
):
    """Check the inputs of a dosimetry: metadata, units, geometry, ROIs.

    ACTIVITY_PATHS: activity images (several = multi time points). The files
    are only read, never modified; fix the sidecars with 'radot meta'.
    """
    import json
    from radot.check import CHECKS, Level, run_checks, worst_level

    if list_checks:
        for code, c in CHECKS.items():
            click.echo(f"{code:28s} [{', '.join(c.inputs) or 'any'}] {c.description}")
        return
    if not (activity_paths or ct_path or labels_path or dose_path):
        raise click.UsageError("Give at least one image to check.")

    def split(values):
        return [v.strip() for s in values for v in s.split(",") if v.strip()]

    try:
        findings = run_checks(
            activity=list(activity_paths),
            ct=ct_path,
            labels=labels_path,
            dose=dose_path,
            method=method,
            thresholds=thresholds_path,
            only=split(only),
            skip=split(skip),
        )
    except Exception as e:
        handle_cli_exception(e)

    colors = {Level.OK: "green", Level.INFO: "blue", Level.WARN: "yellow", Level.FAIL: "red"}
    min_level = Level.OK if show_all else Level.WARN
    for f in findings:
        if f.level < min_level:
            continue
        level = click.style(f"{f.level.name:5s}", fg=colors[f.level], bold=True)
        subject = f"{f.subject}: " if f.subject else ""
        click.echo(f"  {f.category:9s} {level} {f.code:26s} {subject}{f.message}")
    n_warn = sum(f.level == Level.WARN for f in findings)
    n_fail = sum(f.level == Level.FAIL for f in findings)
    click.echo(f"\n  {len(findings)} findings: {n_warn} warnings, {n_fail} failures")

    if output_path:
        with open(output_path, "w", encoding="utf-8") as fh:
            json.dump([f.to_dict() for f in findings], fh, indent=2)
        click.echo(f"  Report written to {output_path}")

    worst = worst_level(findings)
    if worst == Level.FAIL or (strict and worst == Level.WARN):
        raise SystemExit(1)


#### OPENDOSE DATA MAINTENANCE ####
@main.group(name="opendose", invoke_without_command=True)
@click.option(
    "-m",
    "--model",
    help="Phantom model shortcut (AM, AF, male, female, icrp_110_male, icrp_110_female).",
)
@click.option(
    "-r",
    "--radionuclide",
    help="Radionuclide name (e.g. Lu177, y-90).",
)
@click.option(
    "--force",
    is_flag=True,
    help="Force overwrite existing local S-value and mass JSON files.",
)
@click.pass_context
def opendose(ctx, model, radionuclide, force):
    """OpenDose reference masses and S-values (CC BY-SA 4.0, research use only).

    With -m and -r: download one radionuclide from the OpenDose website into the cache
    (for a radionuclide not in the radot archive; see 'radot opendose download').
    """
    if ctx.invoked_subcommand is not None:
        return

    # Normal downloading validation
    if not model:
        raise click.UsageError("Missing option '-m' / '--model'.")
    if not radionuclide:
        raise click.UsageError("Missing option '-r' / '--radionuclide'.")

    from radot.db import download_opendose_data

    try:
        download_opendose_data(
            phantom=model,
            isotope=radionuclide,
            force=force,
        )
    except Exception as e:
        handle_cli_exception(e)


@opendose.command(name="download")
@click.option("--force", is_flag=True, help="Overwrite the files already in the cache.")
def opendose_download(force):
    """Download the OpenDose data archive (Zenodo, all phantoms and radionuclides) into the cache."""
    from radot.db import download_opendose_archive

    try:
        dest = download_opendose_archive(force=force)
    except Exception as e:
        handle_cli_exception(e)
    click.echo(f"OpenDose data in {dest}")


@opendose.command(name="status")
@click.option(
    "-m",
    "--model",
    help="Phantom model shortcut (AM, AF, male, female, icrp_110_male, icrp_110_female).",
)
@click.option(
    "-r",
    "--radionuclide",
    help="Radionuclide name (e.g. Lu177, y-90).",
)
def opendose_status(model, radionuclide):
    """List local OpenDose database inventory or print downloaded values."""
    import json
    import gzip
    from radot.db import (
        normalize_phantom,
        normalize_isotope,
        opendose_package_dir,
        opendose_cache_dir,
    )

    db_paths = [opendose_package_dir(), opendose_cache_dir()]

    # If model is provided, check if we just want to print details of that model/radionuclide
    if model:
        try:
            norm_phantom = normalize_phantom(model)
        except ValueError as e:
            handle_cli_exception(e)

        from radot.db import _find_opendose_file

        if radionuclide:
            norm_iso = normalize_isotope(radionuclide)
            target_file = _find_opendose_file(norm_phantom, f"{norm_iso}.json.gz")

            if not target_file:
                click.echo(
                    f"S-value matrix for isotope '{norm_iso}' under phantom '{norm_phantom}' is not downloaded/present locally."
                )
                return

            try:
                if target_file.suffix == ".gz":
                    with gzip.open(target_file, "rt", encoding="utf-8") as f:
                        s_matrix = json.load(f)
                else:
                    with open(target_file, "r", encoding="utf-8") as f:
                        s_matrix = json.load(f)
            except Exception as e:
                raise click.ClickException(f"Failed to read S-value matrix: {e}")

            click.echo(
                f"S-values for Phantom: {norm_phantom}, Radionuclide: {norm_iso} (Path: {target_file})"
            )
            click.echo(
                f"{'Source Organ':<25} {'Target Organ':<25} {'S-value (mGy/MBq.s)':<20}"
            )
            click.echo("-" * 72)
            for src, targets in sorted(s_matrix.items()):
                for tgt, val in sorted(targets.items()):
                    click.echo(f"{src:<25} {tgt:<25} {val:<20.4e}")
            return
        else:
            masses_file = _find_opendose_file(norm_phantom, "masses.json")
            if not masses_file:
                click.echo(
                    f"Reference masses for phantom '{norm_phantom}' are not downloaded/present locally."
                )
                return

            try:
                with open(masses_file, "r", encoding="utf-8") as f:
                    masses = json.load(f)
            except Exception as e:
                raise click.ClickException(f"Failed to read masses: {e}")

            click.echo(
                f"Reference Masses for Phantom: {norm_phantom} (Path: {masses_file})"
            )
            click.echo(f"{'Organ':<30} {'Mass (g)':<15}")
            click.echo("-" * 45)
            for organ, mass in sorted(masses.items()):
                click.echo(f"{organ:<30} {mass:<15.3f}")
            return

    if radionuclide and not model:
        raise click.UsageError(
            "Missing option '-m' / '--model' when using '-r' / '--radionuclide'."
        )

    # Print header
    click.echo("Local OpenDose Database Inventory (shipped with radot, then downloaded cache):")

    total_bytes = 0
    phantom_count = 0
    radionuclide_count = 0

    for db_path in db_paths:
        click.echo(f"\nPath: {db_path}")
        if not db_path.exists():
            click.echo("(empty)")
            continue

        # Find phantoms (subdirectories)
        phantoms = sorted(
            [p for p in db_path.iterdir() if p.is_dir() and not p.name.startswith(".")]
        )

        for i, phantom in enumerate(phantoms):
            is_last_phantom = i == len(phantoms) - 1
            phantom_prefix = "└── " if is_last_phantom else "├── "
            click.echo(f"{phantom_prefix}{phantom.name}/")

            # Find files in phantom
            files = sorted(
                [f for f in phantom.iterdir() if f.is_file() and not f.name.startswith(".")]
            )
            # Filter to only masses.json and S-value matrices
            files = [
                f
                for f in files
                if f.name == "masses.json"
                or f.name.endswith(".json.gz")
                or f.name.endswith(".json")
            ]

            file_indent = "    " if is_last_phantom else "│   "

            phantom_has_files = False
            for j, file in enumerate(files):
                is_last_file = j == len(files) - 1
                file_prefix = "└── " if is_last_file else "├── "

                # Read details of the file
                details = ""
                try:
                    if file.name == "masses.json":
                        import json

                        with open(file, "r", encoding="utf-8") as f:
                            data = json.load(f)
                        details = f" ({len(data)} organs)"
                    elif file.name.endswith(".json.gz"):
                        import gzip
                        import json

                        with gzip.open(file, "rt", encoding="utf-8") as f:
                            data = json.load(f)
                        num_sources = len(data)
                        num_svalues = sum(len(v) for v in data.values())
                        details = f" ({num_sources} source organs, {num_svalues} S-values)"
                    elif file.name.endswith(".json"):
                        import json

                        with open(file, "r", encoding="utf-8") as f:
                            data = json.load(f)
                        num_sources = len(data)
                        num_svalues = sum(len(v) for v in data.values())
                        details = f" ({num_sources} source organs, {num_svalues} S-values)"
                except Exception as e:
                    details = f" (error: {e})"

                click.echo(f"{file_indent}{file_prefix}[OK] {file.name}{details}")

                # Track statistics
                total_bytes += file.stat().st_size
                if file.name != "masses.json":
                    radionuclide_count += 1
                phantom_has_files = True

            if phantom_has_files:
                phantom_count += 1

    # Format space used
    if total_bytes >= 1024 * 1024:
        space_str = f"{total_bytes / (1024 * 1024):.1f} MB"
    elif total_bytes >= 1024:
        space_str = f"{total_bytes / 1024:.1f} KB"
    else:
        space_str = f"{total_bytes} B"

    click.echo(
        f"\nTotal space used: {space_str} ({radionuclide_count} Radionuclides, {phantom_count} Phantoms)"
    )


@opendose.command(name="list")
@click.option(
    "-m",
    "--model",
    help="Phantom model shortcut (AM, AF, male, female, icrp_110_male, icrp_110_female).",
)
@click.option(
    "-r",
    "--radionuclide",
    help="Radionuclide name (e.g. Lu177, y-90).",
)
@click.pass_context
def opendose_list(ctx, model, radionuclide):
    """List local OpenDose database inventory or print downloaded values."""
    ctx.forward(opendose_status)


@main.group(name="roi")
def roi():
    """Nomenclature mapping and ROI verification tools."""
    pass


@roi.command(name="list")
@click.option(
    "--source",
    type=click.Choice(["all", "ts", "od", "tg"]),
    default="all",
    help="Filter mappings by origin ('all' for TG-263 Hub, 'ts' for TotalSegmentator checklist, 'od' for OpenDose phantom capability, 'tg' for AAPM compliance).",
)
def roi_list(source):
    """List all explicit anatomical correspondences in the nomenclature mapping."""
    import re
    from radot.nomenclature import (
        TS_TO_TG263,
        OD_TO_TG263,
        TG263_TO_OD,
        OPENDOSE_PASSIVE_TARGETS,
    )

    if source == "all":
        click.echo("\nRegistered ROI Nomenclature Maps (TG-263 Hub)\n")
        click.echo(
            f"{'TotalSegmentator Name':<30} {'TG-263 Label':<20} {'OpenDose Target':<25}"
        )
        click.echo("─" * 78)

        for ts_name, val in sorted(TS_TO_TG263.items()):
            tg263_label = val[1]
            od_target = TG263_TO_OD.get(tg263_label, "")
            click.echo(f"{ts_name:<30} {tg263_label:<20} {od_target:<25}")
        click.echo()

    elif source == "ts":
        click.echo("\nTotalSegmentator Mapping Inventory\n")
        click.echo(
            f"{'TotalSegmentator Name':<30} {'TG-263 Label':<20} {'Mapping Route':<20} {'OpenDose Target':<25}"
        )
        click.echo("─" * 98)

        for ts_name, val in sorted(TS_TO_TG263.items()):
            tg263_label = val[1]
            od_target = TG263_TO_OD.get(tg263_label, "")

            if od_target:
                route = "[STAGE 1] TG-263"
                resolves_to = od_target
            else:
                route = "[STAGE 2] Kept"
                resolves_to = "(no OpenDose organ)"

            click.echo(f"{ts_name:<30} {tg263_label:<20} {route:<20} {resolves_to:<25}")
        click.echo()

    elif source == "od":
        # Build mapping from OpenDose target -> list of TS Names
        od_to_ts_names = {}
        for ts_name, val in TS_TO_TG263.items():
            tg263_label = val[1]
            od_target = TG263_TO_OD.get(tg263_label, "")
            if od_target:
                od_to_ts_names.setdefault(od_target, []).append(ts_name)

        from radot.db import _find_matching_key, _load_masses

        try:
            masses_male = _load_masses("icrp_110_male")
            masses_female = _load_masses("icrp_110_female")
            standard_od_organs = set(masses_male.keys()) | set(masses_female.keys())
        except Exception:
            standard_od_organs = (
                set(OD_TO_TG263.keys())
                | set(OPENDOSE_PASSIVE_TARGETS)
            )

        full_od_to_ts_names = {}
        for od_organ in standard_od_organs:
            matched_base = _find_matching_key(od_to_ts_names, od_organ)
            if matched_base:
                full_od_to_ts_names[od_organ] = od_to_ts_names[matched_base]
            else:
                for base_target, ts_list in od_to_ts_names.items():
                    if od_organ.lower().startswith(
                        base_target.lower()
                    ) or base_target.lower().startswith(od_organ.lower()):
                        full_od_to_ts_names[od_organ] = ts_list
                        break

        click.echo("\nOpenDose Reference Phantom Targets\n")
        click.echo(
            f"{'OpenDose Organ Name':<50} {'Status':<20} {'Mapped From (TS)':<25}"
        )
        click.echo("─" * 98)

        for od_name in sorted(standard_od_organs):
            ts_list = full_od_to_ts_names.get(od_name, [])
            if ts_list:
                status = "[ACTIVE]"
                mapped_from = ", ".join(ts_list)
                if len(mapped_from) > 40:
                    mapped_from = mapped_from[:37] + "..."
            elif od_name in OPENDOSE_PASSIVE_TARGETS:
                status = "[PASSIVE TARGET]"
                mapped_from = "-- (Cross-fire only)"
            else:
                is_passive = False
                for p_target in OPENDOSE_PASSIVE_TARGETS:
                    if od_name.lower().startswith(
                        p_target.lower()
                    ) or p_target.lower().startswith(od_name.lower()):
                        is_passive = True
                        break
                if is_passive:
                    status = "[PASSIVE TARGET]"
                    mapped_from = "-- (Cross-fire only)"
                else:
                    status = "[INACTIVE]"
                    mapped_from = "--"

            click.echo(f"{od_name:<50} {status:<20} {mapped_from:<25}")
        click.echo()

    elif source == "tg":
        tg263_labels = set(TG263_TO_OD.keys()) | {
            val[1] for val in TS_TO_TG263.values()
        }

        click.echo("\nSupported AAPM TG-263 Standard Labels\n")
        click.echo(f"{'TG-263 Label':<25} {'Description':<35} {'Status':<15}")
        click.echo("─" * 78)

        for label in sorted(tg263_labels):
            desc = label.replace("_", " ")
            od_name = TG263_TO_OD.get(label, "")
            if od_name:
                desc = f"TG-263 standard for {od_name.lower()}"
            else:
                desc = f"TG-263 standard for {desc.lower()}"

            click.echo(f"{label:<25} {desc:<35} {'Registered':<15}")
        click.echo()


@roi.command(name="match")
@click.argument("name")
def roi_match(name):
    """Query an ROI name to find exact matches or closest nomenclature suggestions."""
    from radot.nomenclature import (
        MAPPING_STAGES,
        resolve_roi_name_with_stage,
        find_closest_matches,
        TS_TO_TG263,
        TG263_TO_OD,
    )

    lower_name = name.lower()
    is_registered = False

    if lower_name in [k.lower() for k in TS_TO_TG263.keys()]:
        is_registered = True
    elif lower_name in [k.lower() for k in TG263_TO_OD.keys()]:
        is_registered = True
    elif lower_name in [k.lower() for k in TG263_TO_OD.values()]:
        is_registered = True

    if is_registered:
        resolved, stage = resolve_roi_name_with_stage(name)
        click.echo(f'\n✅ "{name}" is registered. Resolves to OpenDose: "{resolved}" ({MAPPING_STAGES[stage]})\n')
    else:
        click.echo(f'\n❌ "{name}" is not explicitly registered.')
        closest = find_closest_matches(name)
        if closest:
            click.echo("💡 Did you mean one of these?")
            for match_name, source in closest:
                click.echo(f"   - {match_name}  ({source})")
        click.echo()


@roi.command(name="verify")
@click.argument("path", type=click.Path(exists=True, file_okay=True, dir_okay=False))
def roi_verify(path):
    """Scan a patient sidecar JSON mapping file before execution to report unmapped structures."""
    from radot.nomenclature import verify_sidecar_mappings
    import json

    try:
        with open(path, "r", encoding="utf-8") as f:
            raw_map = json.load(f)
            labels_map = {int(k): v for k, v in raw_map.items()}
    except Exception as e:
        raise click.ClickException(f"Failed to parse label mapping JSON file: {e}")

    report = verify_sidecar_mappings(labels_map)

    click.echo(f"\nScanning sidecar mappings from: {path}\n")

    if report["mapped"]:
        click.echo("Mapped structures:")
        for lid, (name, resolved) in sorted(report["mapped"].items()):
            click.echo(f'   - Label {lid}: "{name}" -> "{resolved}" (OpenDose)')

    if report["unmapped"]:
        click.echo(
            "\n❌ Unmapped structures (requires override or manual S-value definition):"
        )
        for lid, name in sorted(report["unmapped"].items()):
            click.echo(f'   - Label {lid}: "{name}"')
        click.echo()
        raise click.ClickException(
            "Verification failed: sidecar contains unmapped structures."
        )
    else:
        click.echo("\n✅ Verification successful: all structures successfully mapped!")
        click.echo()


@main.group(name="radionuclide")
def radionuclide():
    """Radionuclide information tools."""
    pass


@radionuclide.command(name="list")
def radionuclide_list():
    """List all available radionuclides in the ICRP-107 database."""
    import importlib.resources
    import sys

    try:
        icrp_dir = importlib.resources.files("icrp107_database").joinpath("icrp107")
        available = []
        for p in icrp_dir.iterdir():
            if p.name.endswith(".json"):
                available.append(p.name[:-5])

        if not available:
            sys.stdout.write("No radionuclides found in the icrp107-database.\n")
            return

        available.sort()
        sys.stdout.write("\nAvailable Radionuclides:\n")
        # Format as 6 columns
        col_width = 12
        num_cols = 6
        for i in range(0, len(available), num_cols):
            chunk = available[i : i + num_cols]
            line = "".join(f"{name:<{col_width}}" for name in chunk) + "\n"
            sys.stdout.write(line)
        sys.stdout.write("\n")
    except Exception as e:
        handle_cli_exception(e)


@radionuclide.command(name="info")
@click.argument("isotope")
def radionuclide_info(isotope):
    """Print physical half-life and emissions summary for a radionuclide."""
    import importlib.resources
    import json
    import re
    import sys

    try:
        from radot.db import _icrp107_file

        matched_path = _icrp107_file(isotope)

        if not matched_path:
            raise ValueError(
                f"Isotope '{isotope}' is not available in the icrp107-database package."
            )

        with matched_path.open("r", encoding="utf-8") as f:
            data = json.load(f)
            if isinstance(data, str):
                data = json.loads(data)

        name = data.get("name", matched_path.name[:-5])
        half_life = data.get("half_life")
        time_unit = data.get("time_unit", "s")

        # Display physical half-life with original units and converted units
        from radot.db import get_physical_half_life_h

        try:
            hl_hours = get_physical_half_life_h(name)
            hl_days = hl_hours / 24.0
            if hl_days >= 1.0:
                hl_str = f"{half_life} {time_unit} ({hl_days:.3f} days / {hl_hours:.2f} hours)"
            else:
                hl_str = f"{half_life} {time_unit} ({hl_hours:.4f} hours)"
        except Exception:
            hl_str = f"{half_life} {time_unit}"

        sys.stdout.write(f"\nRadionuclide: {name}\n")
        sys.stdout.write(f"Physical Half-life: {hl_str}\n\n")

        emissions = data.get("emissions", {})
        if not emissions:
            sys.stdout.write("No emissions data available for this radionuclide.\n")
            return

        sys.stdout.write("Emissions Summary:\n")
        sys.stdout.write(
            f"{'Type':<12} | {'Num':<5} | {'Total Yield':<11} | {'Total Energy (MeV)':<18} | {'Avg Energy (MeV)':<16}\n"
        )
        sys.stdout.write("─" * 73 + "\n")

        # We order standard emission types
        emission_types = [
            "alpha",
            "beta-",
            "beta+",
            "gamma",
            "X",
            "auger",
            "IE",
            "neutron",
            "alpha recoil",
            "annihilation",
            "fission",
            "betaD",
        ]
        for etype in emission_types:
            val = emissions.get(etype, [])
            if not val:
                continue

            num = len(val)
            total_yield = 0.0
            total_energy = 0.0
            for item in val:
                if len(item) >= 2:
                    energy, yield_val = item[0], item[1]
                    total_yield += yield_val
                    total_energy += energy * yield_val

            avg_energy = total_energy / total_yield if total_yield > 0 else 0.0
            sys.stdout.write(
                f"{etype:<12} | {num:<5} | {total_yield:<11.4f} | {total_energy:<18.4f} | {avg_energy:<16.4f}\n"
            )
        sys.stdout.write("\n")

        # Check if decay chain cascade is available in radot
        from radot.db import (
            get_decay_chain,
            get_cascade_energy_constant_mev,
            get_non_penetrating_energy_constant_mev,
        )

        chain = get_decay_chain(isotope)
        if chain and "daughters" in chain:
            daughters = [d for d in chain["daughters"] if not d.get("is_stable", False)]
            if len(daughters) > 1:
                try:
                    total_cascade_mev, _ = get_cascade_energy_constant_mev(
                        isotope, cascade=True
                    )
                    cascade_error = None
                except ValueError as e:
                    total_cascade_mev, cascade_error = None, str(e)
                parent_mev = get_non_penetrating_energy_constant_mev(isotope)
                from radot.db import EQUILIBRIUM_HALF_LIFE_RATIO, cascade_members

                excluded = {d["nuclide"] for d in cascade_members(chain)[1]}

                sys.stdout.write(
                    "Decay Chain Cascade (Secular Equilibrium - Source: IAEA LiveChart):\n"
                )
                sys.stdout.write(
                    f"{'Progeny':<10} | {'T1/2':<12} | {'Yield (Y_i)':<12} | {'Delta_local (MeV)':<18} | {'Contrib (MeV)':<14}\n"
                )
                sys.stdout.write("─" * 74 + "\n")
                for d in chain["daughters"]:
                    nuc = d["nuclide"]
                    hl = d.get("half_life_str", "stable")
                    y = float(d.get("yield", 1.0))
                    if d.get("is_stable", False):
                        sys.stdout.write(
                            f"{nuc:<10} | {hl:<12} | {y:<12.4f} | {'stable':<18} | {0.0:<14.4f}\n"
                        )
                    else:
                        try:
                            delta_i = get_non_penetrating_energy_constant_mev(nuc)
                            contrib = f"{y * delta_i:<14.4f}" if nuc not in excluded else f"{'excluded':<14}"
                            sys.stdout.write(
                                f"{nuc:<10} | {hl:<12} | {y:<12.4f} | {delta_i:<18.4f} | {contrib}\n"
                            )
                        except Exception:
                            sys.stdout.write(
                                f"{nuc:<10} | {hl:<12} | {y:<12.4f} | {'N/A':<18} | {'N/A':<14}\n"
                            )
                sys.stdout.write("─" * 74 + "\n")
                if excluded:
                    sys.stdout.write(
                        f"Excluded (not in secular equilibrium: half-life not below 1/{EQUILIBRIUM_HALF_LIFE_RATIO:g} "
                        f"of the parent, or a daughter of such a nuclide): {', '.join(sorted(excluded))}\n"
                    )
                if cascade_error is not None:
                    sys.stdout.write(f"Total Cascade Non-Penetrating Energy: not available ({cascade_error})\n\n")
                else:
                    factor = total_cascade_mev / parent_mev if parent_mev > 0 else 1.0
                    sys.stdout.write(
                        f"Total Cascade Non-Penetrating Energy: {total_cascade_mev:.4f} MeV "
                        f"(Parent: {parent_mev:.4f} MeV, Cascade Factor: {factor:.2f}x)\n\n"
                    )

    except Exception as e:
        handle_cli_exception(e)


if __name__ == "__main__":
    main()
