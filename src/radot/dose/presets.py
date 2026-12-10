"""Dose methods as presets: a dose-rate engine × a time model (docs 6a, 6c).

A dose is D_ROI = Ḋ_ROI(t) · f_ROI: the engine gives the dose rate at the acquisition time (or the dose
per unit time factor for a time-integrated activity), the time model gives the factor f (s) of each ROI.
"""

from typing import Tuple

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
S_VALUE_METHODS = {"hanscheid2018", "madsen2018", "svalue", "jackson2013"}
# Units of time-integrated activity (TIA) images: Bq.s per voxel, Bq.s per mL
TIA_UNITS = ("bqs", "bqsml")
# Methods accepting a TIA image as input (they need no time point nor Teff)
TIA_METHODS = ("svalue", "ldm")

ROI_ENGINES = ("svalue", "hanscheid2017")
VOXEL_ENGINES = ("ldm", "map")


def engine_and_time_model(method: str, is_tia: bool, dose_rate: bool, has_map: bool) -> Tuple[str, str]:
    """The engine and time model of a method. A dose-rate map replaces the engine; a TIA image needs no
    time model (tia); --dose-rate gives the dose rate at the acquisition time (rate, Gy/h)."""
    engine, time_model = METHOD_PRESETS[method.lower()]
    if has_map:
        engine = "map"
    if is_tia:
        time_model = "tia"
    elif dose_rate:
        time_model = "rate"
    return engine, time_model
