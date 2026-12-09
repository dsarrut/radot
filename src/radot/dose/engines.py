"""Dose-rate engines: Ḋ at the acquisition time (Gy/s), or the dose per unit time factor for a
time-integrated activity (docs 6c). ROI engines (svalue, hanscheid2017) give one value per ROI; voxel
engines (ldm, map) give an image, averaged over each ROI with the voxel masses."""

import logging
from typing import Any, Dict, Optional, Tuple
import numpy as np

logger = logging.getLogger("radot")

# MeV per gram -> Gy: 1 MeV = 1.60218e-13 J, J/g x 1000 = Gy
MEV_PER_G_TO_GY = 1.60218e-10
# Hanscheid 2017 (Lu177): D = 0.125 · C · 2^{t/Teff} · Teff (Gy, C in MBq/mL, Teff in h)
HANSCHEID2017_FACTOR = 0.125


def resolve_phantom(method_params: Optional[Dict[str, Any]], image=None, image_path=None) -> str:
    """The OpenDose phantom: method_params['phantom'] (option or config), else the patient sex of the
    image sidecar; else an explicit error (no default phantom)."""
    from radot.db import normalize_phantom
    from radot.meta import get_metadata_case_insensitive

    phantom = (method_params or {}).get("phantom")
    if phantom is not None:
        normalize_phantom(phantom)  # validates the name
        return phantom
    sex = get_metadata_case_insensitive(image, "sex", image_path) if (image is not None or image_path) else None
    if sex is not None and str(sex).strip().lower() in ("male", "female"):
        phantom = str(sex).strip().lower()
        logger.info(f"OpenDose phantom: {phantom} (patient sex from the sidecar)")
        return phantom
    raise ValueError(
        "OpenDose phantom not provided: give --phantom male|female, or set the patient sex in the image "
        "sidecar (radot meta IMAGE --sex male|female)."
    )


def svalue_rate(
    a_mbq: float, roi_name: str, roi_mass_g: float, phantom: str, isotope: str
) -> Tuple[float, Dict[str, Any]]:
    """ROI self-dose rate A · S_self / mass scaling (Gy/s; Gy per s of time factor for a TIA in MBq.s),
    mass scaling = ROI mass / OpenDose reference mass. A ROI without an OpenDose organ raises
    db.OrganNotFoundError."""
    from radot.db import get_reference_mass, get_s_value, resolve_organ_name

    organ = resolve_organ_name(roi_name, phantom)
    s_value = get_s_value(phantom, isotope, organ, organ)  # mGy/MBq.s
    s_mass = get_reference_mass(phantom, organ)
    mass_scaling = roi_mass_g / s_mass
    notes = {
        "phantom": phantom,
        "OpenDose organ": organ,
        "reference mass": f"{s_mass:.3f} g",
        "mass scaling": f"{mass_scaling:.4f}",
        "S-value (self)": f"{s_value:.3e} mGy/MBq.s",
    }
    return a_mbq * s_value / mass_scaling / 1000.0, notes


def hanscheid2017_rate(image_arr: np.ndarray, mask: np.ndarray, voxel_volume_ml: float) -> Tuple[float, Dict[str, Any]]:
    """Empirical Lu177 dose rate of Hanscheid 2017, 0.125 · ln2 · C (Gy/s, C the mean activity
    concentration in MBq/mL): with the teff time model (e^{kt}/k) it gives 0.125 · C · 2^{t/Teff} · Teff."""
    concentration = float(np.mean(image_arr[mask] / voxel_volume_ml) / 1e6)
    notes = {"mean concentration": f"{concentration:.3e} MBq/mL", "scaling factor": HANSCHEID2017_FACTOR}
    return HANSCHEID2017_FACTOR * np.log(2) * concentration / 3600.0, notes


def ldm_rate(
    image_arr: np.ndarray,
    voxel_mass_g: np.ndarray,
    isotope: str,
    ct_arr: Optional[np.ndarray] = None,
    hu_threshold: Optional[float] = -800.0,
    cascade: bool = False,
) -> np.ndarray:
    """Local deposition dose rate per voxel, A · Δ_local / m (Gy/s; Gy per s of time factor for a TIA in
    Bq.s), with the progeny in secular equilibrium (cascade) and 0 below the HU threshold."""
    from radot.db import get_cascade_energy_constant_mev

    delta_local_mev, _ = get_cascade_energy_constant_mev(isotope, cascade=cascade)
    rate = image_arr * delta_local_mev * MEV_PER_G_TO_GY / voxel_mass_g
    if ct_arr is not None and hu_threshold is not None:
        rate[ct_arr < hu_threshold] = 0.0
    return rate
