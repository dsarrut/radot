"""
Dosimetry: models, ROI dose computation, dose-rate maps, multi-time-point and uncertainty.

The public API is re-exported here: import from radot.dose, not from the sub-modules.
"""

from radot.dose.models import (
    dose_ldm,
    dose_hanscheid2017,
    dose_hanscheid2018,
    dose_madsen2018,
    dose_svalue,
    TEFF_DEFAULTS,
    default_teff_h,
    resolve_teff_h,
)
from radot.dose.uncertainty import (
    ISOTOPE_MEAN_BETA_RANGE_MM,
    roi_dose_uncertainty_bounds,
    roi_mean_chord_mm,
    roi_dose_uncertainty_estimate,
)
from radot.dose.mtp import (
    fit_exp_linear,
    decay_corrected_tac,
    triexpo_fit_jackson2013,
    triexpo_integrate_jackson2013,
    dose_jackson2013,
    compute_roi_dose_mtp,
)
from radot.dose.presets import (
    COMBINATIONS,
    ENGINE_TIME_MODEL_PAIRS,
    ENGINES,
    METHOD_PRESETS,
    S_VALUE_METHODS,
    TIA_UNITS,
    TIA_METHODS,
    engine_and_time_model,
    resolve_method,
)
from radot.dose.time_models import TIME_MODELS, time_factor_s
from radot.dose.engines import resolve_phantom
from radot.dose.roi import run_dose
from radot.dose.rate_map import (
    DOSE_RATE_MAP_METHODS,
    DOSE_RATE_MAP_UNITS,
    dose_from_rate_map,
)
from radot.dose.compute import check_dosimetry_inputs, compute_roi_dose
from radot.dose.config import load_dose_config, merge_dose_config
from radot.dose.files import (
    RESULTS_FORMAT,
    compute_roi_dose_file,
    pretty_print_dose,
    read_results,
    write_results,
)
from radot.dose.tia_table import (
    TIA_TABLE_METHODS,
    check_tia_table_options,
    compute_roi_dose_tia_table,
)
