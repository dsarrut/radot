"""Dose methods as presets: a dose-rate engine × a time model (docs 6a, 6c).

A dose is D_ROI = Ḋ_ROI(t) · f_ROI: the engine gives the dose rate at the acquisition time (or the dose
per unit time factor for a time-integrated activity), the time model gives the factor f (s) of each ROI.
"""

from typing import Optional, Tuple

# method -> (engine, time model) for an activity image at one time point, without a dose-rate map
METHOD_PRESETS = {
    "hanscheid2017": ("hanscheid2017", "teff"),  # empirical engine, Teff default: T½ physical
    "hanscheid2018": ("svalue", "hanscheid2018"),
    "madsen2018": ("svalue", "teff"),
    "svalue": ("svalue", "tia"),
    "ldm": ("ldm", "physical"),
    "kinetics": ("map", "kinetics"),  # hybrid: needs --dose-rate-map and --kinetics
}
# Multi-time-point method, outside the presets (mtp.py)
MTP_METHODS = ("jackson2013",)
# Methods listed in the messages (kinetics is set by --kinetics, not chosen with -m)
LISTED_METHODS = [m for m in METHOD_PRESETS if m != "kinetics"] + list(MTP_METHODS)

# Methods that use OpenDose S-values (and so a phantom)
S_VALUE_METHODS = {"hanscheid2018", "madsen2018", "svalue", "jackson2013", "svalue+physical", "svalue+rate"}
# Units of time-integrated activity (TIA) images: Bq.s per voxel, Bq.s per mL
TIA_UNITS = ("bqs", "bqsml")
# Methods accepting a TIA image as input (they need no time point nor Teff)
TIA_METHODS = ("svalue", "ldm")

ROI_ENGINES = ("svalue", "hanscheid2017")
VOXEL_ENGINES = ("ldm", "map")


def engine_and_time_model(method: str, is_tia: bool, dose_rate: bool, has_map: bool) -> Tuple[str, str]:
    """The engine and time model of a method. A dose-rate map replaces the engine; a TIA image needs no
    time model (tia); --dose-rate gives the dose rate at the acquisition time (rate, Gy/h)."""
    if method.lower() in COMBINATIONS:
        return COMBINATIONS[method.lower()]  # no preset: the pair as given (checked by resolve_method)
    engine, time_model = METHOD_PRESETS[method.lower()]
    if has_map:
        engine = "map"
    if is_tia:
        time_model = "tia"
    elif dose_rate:
        time_model = "rate"
    return engine, time_model


ENGINES = ROI_ENGINES + VOXEL_ENGINES
# Engine x time model pairs without a method name: chosen with --engine / --time-model only (docs 6a).
# Their method name, used in the messages and the results, is "<engine>+<time model>".
COMBINATIONS = {
    "svalue+physical": ("svalue", "physical"),
    "svalue+rate": ("svalue", "rate"),
    "ldm+hanscheid2018": ("ldm", "hanscheid2018"),
    "ldm+teff": ("ldm", "teff"),
}
# --engine / --time-model -> (method, dose_rate): every allowed pair. A pair of a preset runs as the preset
# (same code, same results); the map engine needs --dose-rate-map, and the map pairs run as the presets
# with a dose-rate map (map x physical, tia and rate as ldm: dose image and ROI table).
ENGINE_TIME_MODEL_PAIRS = {
    ("svalue", "hanscheid2018"): ("hanscheid2018", False),
    ("svalue", "teff"): ("madsen2018", False),
    ("svalue", "tia"): ("svalue", False),
    ("hanscheid2017", "teff"): ("hanscheid2017", False),
    ("ldm", "physical"): ("ldm", False),
    ("ldm", "tia"): ("ldm", False),
    ("ldm", "rate"): ("ldm", True),
    ("map", "hanscheid2018"): ("hanscheid2018", False),
    ("map", "teff"): ("madsen2018", False),
    ("map", "physical"): ("ldm", False),
    ("map", "tia"): ("ldm", False),
    ("map", "rate"): ("ldm", True),
    ("map", "kinetics"): ("kinetics", False),
    **{pair: (name, False) for name, pair in COMBINATIONS.items()},
}


def resolve_method(
    method: Optional[str],
    engine: Optional[str],
    time_model: Optional[str],
    has_map: bool = False,
    dose_rate: Optional[bool] = False,
) -> Tuple[Optional[str], bool, Optional[bool]]:
    """
    The method name of a computation given either as a preset (method) or as an engine and a time model
    (both). Returns (method, dose_rate, tia): tia is None for a preset (the image unit decides, as before),
    else whether the image must be a time-integrated activity (time model tia) or must not.
    Errors: a method with --engine / --time-model, one of the two alone, an unknown or not allowed pair,
    --dose-rate with them (the time model rate), the map engine without a dose-rate map and the reverse.
    """
    from radot.dose.time_models import TIME_MODELS

    if engine is None and time_model is None:
        if method is not None and method.lower() in COMBINATIONS:
            e, t = COMBINATIONS[method.lower()]
            raise ValueError(f"'{method}' is not a method: give --engine {e} --time-model {t}.")
        return method, bool(dose_rate), None
    if method is not None:
        raise ValueError(
            f"Give either a method (-m {method}) or an engine and a time model (--engine, --time-model), not both."
        )
    if engine is None or time_model is None:
        raise ValueError("--engine and --time-model go together (or give a method with -m).")
    engine, time_model = engine.lower(), time_model.lower()
    if engine not in ENGINES:
        raise ValueError(f"Unknown engine '{engine}'. Engines: {', '.join(ENGINES)}.")
    if time_model not in TIME_MODELS:
        raise ValueError(f"Unknown time model '{time_model}'. Time models: {', '.join(TIME_MODELS)}.")
    if dose_rate:
        raise ValueError("--dose-rate is the time model 'rate': use --time-model rate, not --dose-rate.")
    if engine == "map" and not has_map:
        raise ValueError("The engine 'map' needs a dose-rate map (--dose-rate-map).")
    if has_map and engine != "map":
        raise ValueError(f"A dose-rate map is the engine 'map': use --engine map, not '{engine}'.")
    pair = (engine, time_model)
    if pair not in ENGINE_TIME_MODEL_PAIRS:
        allowed = ", ".join(t for e, t in ENGINE_TIME_MODEL_PAIRS if e == engine)
        raise ValueError(
            f"The engine '{engine}' cannot be used with the time model '{time_model}'. "
            f"Time models with '{engine}': {allowed} (radot dose-list)."
        )
    name, rate = ENGINE_TIME_MODEL_PAIRS[pair]
    return name, rate, time_model == "tia"
