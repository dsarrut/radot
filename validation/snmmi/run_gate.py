#!/usr/bin/env python3
"""
OpenGATE Monte Carlo dose rate for the SNMMI challenge, with the TIA map as source.

For each patient: the CT of time point 1 resampled to the TIA grid (the dose grid of
opengate_dose_rate is the source grid, and the CT is aligned by image centre: identical grids
avoid any shift), the TIA map as relative source, and an opengate_dose_rate configuration
(Lu177, VRT mode). The output dose-rate map (Gy/s for activity_bq distributed like the TIA)
is then used by t5.py with radot --dose-rate-map: D = map x TIA / activity.

Same settings as the p142 references (validation/opengate/): ICRP 107 decay data as radot, lines from
1 keV, radot's densities (max(1 + HU/1000, 1e-3), so GATE and radot use the same voxel mass) with the
opengate default materials table. Needs opengate with the decay data fix (OpenGATE PRs #1298, #1299,
#1305). The settings and the opengate version are written in the sidecar of the map.

Outputs in DATA_DIR/gate/<patient>/ (derived from the challenge data: never committed).
Needs opengate (not a radot dependency). Run prepare_data.py first.

Usage:
    python validation/snmmi/run_gate.py                    # both patients
    python validation/snmmi/run_gate.py patient_6 --activity 1e7 --threads 16
"""

import argparse
import importlib.metadata
import json
import subprocess
import sys
from pathlib import Path

import SimpleITK as sitk

sys.path.insert(0, str(Path(__file__).resolve().parent))
from cases import DATA_DIR, PATIENTS, has_nifti, nifti_dir  # noqa: E402

from radot.resampling import resample_image  # noqa: E402
from radot.stats import DENSITY_FLOOR_G_ML  # noqa: E402

GATE_DIR = DATA_DIR / "gate"
OUTPUT_FOLDER = "output_tia_vrt"
DEFAULT_ACTIVITY_BQ = 1e7
DENSITY_TABLE = "radot_density_table.txt"
# Same settings as validation/opengate/p142/p142_dose_rate_lu177.json
DECAY_DATA = {"database": "icrp107", "min_line_energy_keV": 1.0}
DENSITY_TOLERANCE_GCM3 = 0.005


def write_density_table(path: Path) -> None:
    """radot's density rule (stats.ct_density_g_ml) as an opengate HU to density table (linear between the
    points; same as validation/opengate/p142/radot_density_table.txt)."""
    floor = DENSITY_FLOOR_G_ML
    hu_floor = (floor - 1.0) * 1000.0
    path.write_text(
        "# HU to density (g/cm3) of radot: max(1 + HU/1000, 1e-3), linear between the points\n"
        f"-1000\t{floor}\n{hu_floor:g}\t{floor}\n3000\t4.0\n"
    )


def check_opengate() -> None:
    from opengate.contrib.dose import doserate

    if not hasattr(doserate, "has_beta_spectrum"):
        sys.exit("opengate_dose_rate without the decay data fix (OpenGATE PRs #1298, #1299, #1305): update opengate")


def gate_dir(patient: str) -> Path:
    return GATE_DIR / patient


def gate_dose_rate_map(patient: str) -> Path:
    return gate_dir(patient) / OUTPUT_FOLDER / "output_dose.mhd"


def gate_config(patient: str) -> dict:
    return json.loads((gate_dir(patient) / "dose_rate_tia.json").read_text())


def has_gate(patient: str) -> bool:
    return gate_dose_rate_map(patient).exists()


def prepare_inputs(patient: str, activity_bq: float, threads: int) -> Path:
    """CT on the TIA grid, TIA source, density table and the opengate_dose_rate configuration."""
    check_opengate()
    d = gate_dir(patient)
    d.mkdir(parents=True, exist_ok=True)
    tia = sitk.ReadImage(str(nifti_dir(patient) / "tia.nii.gz"))
    ct = sitk.ReadImage(str(nifti_dir(patient) / "ct_scan1.nii.gz"))
    ct = resample_image(ct, image_type="ct", reference_image=tia)
    sitk.WriteImage(sitk.Cast(ct, sitk.sitkInt16), str(d / "ct_tia_grid.nii.gz"))
    sitk.WriteImage(sitk.Cast(tia, sitk.sitkFloat32), str(d / "tia_source.nii.gz"))
    for name in ("Schneider2000MaterialsTable.txt", "Schneider2000DensitiesTable.txt"):
        (d / name).unlink(missing_ok=True)  # from older runs: the default materials table is used
    write_density_table(d / DENSITY_TABLE)
    config = {
        "ct_image": "ct_tia_grid.nii.gz",
        "table_density": DENSITY_TABLE,
        "density_tolerance_gcm3": DENSITY_TOLERANCE_GCM3,
        "activity_image": "tia_source.nii.gz",
        "radionuclide": "Lu177",
        **DECAY_DATA,
        "activity_bq": activity_bq,
        "number_of_threads": threads,
        "visu": False,
        "verbose": False,
        "mode": "vrt",
        "e_factor": 1,
        "output_folder": OUTPUT_FOLDER,
    }
    path = d / "dose_rate_tia.json"
    path.write_text(json.dumps(config, indent=2))
    return path


def run(patient: str, activity_bq: float, threads: int) -> Path:
    config = prepare_inputs(patient, activity_bq, threads)
    print(f"{patient}: opengate_dose_rate {config} ({activity_bq:.1e} Bq, {threads} threads)")
    subprocess.run(["opengate_dose_rate", config.name], cwd=config.parent, check=True)
    # The output grid is the source grid; keep the TIA geometry exactly (origin, direction)
    out = gate_dose_rate_map(patient)
    rate = sitk.ReadImage(str(out))
    tia = sitk.ReadImage(str(gate_dir(patient) / "tia_source.nii.gz"))
    if rate.GetSize() != tia.GetSize():
        raise RuntimeError(f"{out}: size {rate.GetSize()} differs from the TIA {tia.GetSize()}")
    # Sidecar read by radot --dose-rate-map: unit and simulated activity; how the map was made
    sidecar = {"modality": "dose", "unit": "gy/s", "source_activity_mbq": activity_bq / 1e6}
    sidecar["opengate"] = {
        **DECAY_DATA,
        "table_density": DENSITY_TABLE,
        "density_tolerance_gcm3": DENSITY_TOLERANCE_GCM3,
        "table_mat": "opengate default",
        "version": importlib.metadata.version("opengate"),
        "radionuclide_data": importlib.metadata.version("radionuclide-data"),
    }
    out.with_suffix(".json").write_text(json.dumps(sidecar, indent=2))
    return out


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.strip().splitlines()[0])
    parser.add_argument("patients", nargs="*", default=list(PATIENTS))
    parser.add_argument("--activity", type=float, default=DEFAULT_ACTIVITY_BQ, help="Simulated activity (Bq)")
    parser.add_argument("--threads", type=int, default=8)
    args = parser.parse_args()
    for name in args.patients:
        if not has_nifti(name):
            sys.exit(f"No converted data for {name}: run prepare_data.py first.")
        print(f"Wrote {run(name, args.activity, args.threads)}")


if __name__ == "__main__":
    main()
