"""Time models: the factor f (s) of each ROI in D = Ḋ(t) · f (docs 6c)."""

from typing import Any, Dict, Optional, Tuple
import numpy as np

from radot.db import get_physical_half_life_h
from radot.dose.models import resolve_teff_h

# tia: the image is already integrated; physical: e^{λt}/λ; hanscheid2018: Teff/ln2 (Teff = 2t by default);
# teff: e^{kt}/k (madsen2018; hanscheid2017 with T½ physical by default); kinetics: TIA_ROI / A_ROI(t_k) from a
# radot integrate table; rate: the dose rate at the acquisition time, in Gy/h
TIME_MODELS = ("tia", "physical", "hanscheid2018", "teff", "kinetics", "rate")
# Time models with a Teff per ROI (resolved by resolve_teff_h with the method name)
TEFF_TIME_MODELS = ("hanscheid2018", "teff")
# Time models with the same factor in every voxel: a voxel engine then gives a dose image
VOXEL_TIME_MODELS = ("tia", "physical", "rate")

# Hybrid: the map at one time point, the ROI kinetics from a radot integrate table (docs 6c)
KINETICS_METHOD = "kinetics"
# Relative tolerance between the ROI activity of the table at the map time point and the one of the image
KINETICS_ACTIVITY_RTOL = 1e-3
# Tolerance (h) to match the image time with a time point of the table
KINETICS_TIME_ATOL_H = 1e-3


def teff_method(method: str, time_model: str) -> str:
    """Name under which the Teff of a ROI is resolved (resolve_teff_h: its default, its messages): the time
    model hanscheid2018 has its default (2t) with any engine; teff keeps the method (hanscheid2017: T½
    physical by default; madsen2018 and the engine × time model pairs: no default)."""
    return "hanscheid2018" if time_model == "hanscheid2018" else method


def time_factor_s(
    time_model: str,
    method: str,
    roi_name: Optional[str],
    method_params: Optional[Dict[str, Any]],
    time_from_injection_h: Optional[float],
    isotope: str,
) -> Tuple[float, Optional[float]]:
    """Factor (s) and Teff (h, None without one) of one ROI. Not for kinetics (kinetics_factor_s)."""
    ln2 = np.log(2)
    if time_model == "tia":
        return 1.0, None
    if time_model == "rate":
        return 3600.0, None  # Gy/s -> Gy/h
    if time_model == "physical":
        teff = get_physical_half_life_h(isotope)
    elif time_model in TEFF_TIME_MODELS:
        teff, _ = resolve_teff_h(teff_method(method, time_model), roi_name, method_params, time_from_injection_h, isotope)
        if time_model == "hanscheid2018":
            return teff * 3600.0 / ln2, float(teff)
    else:
        raise ValueError(f"Unknown time model '{time_model}' (time models: {', '.join(TIME_MODELS)}).")
    k = ln2 / (teff * 3600.0)
    return float(np.exp(k * time_from_injection_h * 3600.0) / k), float(teff)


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


def kinetics_factor_s(
    table: dict, t_index: int, roi_name: str, a_mbq: float, time_h: float
) -> Tuple[float, Dict[str, Any]]:
    """Factor TIA_ROI / A_ROI(t_k) (s) and the kinetics result keys of one ROI. The ROI activity of the
    image must match the table at that time point (else the table was made with other images or labels)."""
    entry = table["rois"][roi_name]
    a_table = float(entry["activities_mbq"][t_index])
    if a_mbq <= 0 or abs(a_mbq / a_table - 1.0) > KINETICS_ACTIVITY_RTOL:
        raise ValueError(
            f"--kinetics: ROI '{roi_name}' activity at {time_h:.2f} h is {a_mbq:.4g} MBq "
            f"in the image and {a_table:.4g} MBq in the table: the table was made with other images or "
            "labels at this time point."
        )
    tia_mbq_h = float(entry["tia_mbq_h"])
    se = entry.get("tia_se_mbq_h")
    keys = {
        "activity_mbq": a_mbq,
        "tia_mbq_h": tia_mbq_h,
        "tia_se_mbq_h": None if se is None else float(se),
        "tia_model": entry.get("model"),
        "kinetics_time_h": float(time_h),
    }
    return tia_mbq_h * 3600.0 / a_mbq, keys
