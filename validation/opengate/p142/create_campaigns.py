#!/usr/bin/env python3
"""
Build, and optionally run, the opengate_jobs campaigns of a p142 dose-rate simulation (VRT: electron
and photon runs; analog, Ac225: one run of the ion and its decay chain). Run in p142/data/ (inputs
downloaded with download_data.py).

Build only, e.g. to run the jobs on a cluster; writes campaigns/<radionuclide>/<part>/simulation.json,
with the input paths relative to it:

    python ../create_campaigns.py --radionuclide Y90 --activity 30e6
    opengate_jobs split campaigns/y90/e -j 100
    opengate_jobs run campaigns/y90/e --backend slurm --backend-options options.json
    opengate_jobs merge campaigns/y90/e
    (same for campaigns/y90/gamma_tle)
    python ../create_campaigns.py --radionuclide Y90 --assemble -o new/output_y90_vrt

Build and run locally in parallel jobs, then assemble the output folder (merged images, e/ and
gamma_tle/ parts, opengate_version.json, reference.json):

    python ../create_campaigns.py --radionuclide Y90 --activity 30e6 --run -j 12 -o new/output_y90_vrt

run_references.zsh does it for all the VRT references. The configuration is
p142_dose_rate_<radionuclide>.json, except the activity (--activity, in Bq: more activity = more
statistics). reference.json records the simulated activity: create_benchmark_json.py gives every
result per MBq of it.

Electron run: bremsstrahlung included (opengate_dose_rate option "bremsstrahlung", OpenGATE PR #1223):
2 mm photon cut (electrons and positrons still 1 m) and a TLEDoseActor, electrons scored as with the
DoseActor, the bremsstrahlung photons with the track-length estimator. An older opengate ignores the
option (no bremsstrahlung photon, Y90 cross-doses 10 to 140 times too low): refused here.

Materials: the opengate default materials table (Schneider 2000) with radot's density rule
(p142/radot_density_table.txt, max(1 + HU/1000, 1e-3), "density_tolerance_gcm3": 0.005): GATE and radot
then use the same voxel mass. Both are required here and recorded in reference.json.

Decay data: the configuration gives the database ("database": "icrp107", as radot) and the line cut
("min_line_energy_keV"); both are required here, not left to the opengate defaults. An opengate older
than the decay data fix (OpenGATE PRs #1298, #1299, #1305: beta spectra 5 % too hard and 5 % too many,
no conversion and Auger electrons, no X-rays) is refused. reference.json records the database, the line
cut, the voxel navigation and the opengate, Geant4 and radionuclide-data versions.

Analog (Ac225, "mode": "analog"): the ion decays with the Geant4 radioactive decay data (the "database"
setting is not used), one campaign campaigns/ac225/analog; the dose depends on the Geant4 version
(recorded). Same materials and density rule as VRT.

    python ../create_campaigns.py --radionuclide Ac225 --activity 1e7
    (opengate_jobs split, run, merge campaigns/ac225/analog)
    python ../create_campaigns.py --radionuclide Ac225 --assemble -o new/output_ac225_vrt
"""

import argparse
import hashlib
import importlib.metadata
import json
import shutil
import subprocess
import sys
from pathlib import Path

from box import Box
from opengate.contrib.dose import doserate
from opengate.contrib.dose.doserate import create_simulation, merge_vrt_dose_rate

P142_DIR = Path(__file__).resolve().parent
sys.path.insert(0, str(P142_DIR.parent))
from benchmarks import opengate_version
PARTS = {"e": "e-", "gamma_tle": "gamma_tle"}
ANALOG_PARTS = {"analog": ""}  # opengate_dose_rate mode "" = the ion and its decay


def geant4_version() -> str:
    """Geant4 version of the installed opengate_core, e.g. 'geant4-11-04-patch-03'."""
    import opengate_core

    return opengate_core.GateInfo.get_G4Version().replace("$Name: ", "").replace("$", "").strip()


def check_decay_data(config: dict, radionuclide: str) -> None:
    """The configuration gives the decay data, and opengate has the decay data fix."""
    missing = [k for k in ("database", "min_line_energy_keV") if config.get(k) in (None, "")]
    if missing:
        raise SystemExit(f"{radionuclide}: {', '.join(missing)} missing in p142_dose_rate_{radionuclide.lower()}.json")
    if not hasattr(doserate, "has_beta_spectrum"):
        raise SystemExit(
            "opengate_dose_rate without the decay data fix (beta spectra, conversion and Auger electrons, "
            "X-rays; OpenGATE PRs #1298, #1299, #1305): update opengate"
        )


DENSITY_TABLE = "radot_density_table.txt"


def check_materials(config: dict, radionuclide: str) -> Path:
    """The configuration uses radot's density rule (p142/radot_density_table.txt, the same mass as radot)
    and the opengate default materials table; returns the density table path."""
    name = f"p142_dose_rate_{radionuclide.lower()}.json"
    if config.get("table_density") != DENSITY_TABLE:
        raise SystemExit(f"{name}: table_density must be {DENSITY_TABLE} (radot's density rule)")
    if config.get("table_mat"):
        raise SystemExit(f"{name}: no table_mat, the opengate default materials table is used")
    if config.get("density_tolerance_gcm3") is None:
        raise SystemExit(f"{name}: density_tolerance_gcm3 missing")
    return P142_DIR / DENSITY_TABLE


def sha256(path: Path) -> str:
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_config(radionuclide: str) -> dict:
    with open(P142_DIR / f"p142_dose_rate_{radionuclide.lower()}.json") as f:
        config = json.load(f)
    if config.get("mode", "vrt") not in ("vrt", "analog"):
        raise SystemExit(f"{radionuclide}: mode {config['mode']}, only vrt or analog")
    return config


def parts_of(config: dict) -> dict:
    return ANALOG_PARTS if config.get("mode") == "analog" else PARTS


def create_campaigns(radionuclide: str, activity_bq: float, campaigns_dir: Path, threads: int = 1) -> dict:
    """Write the campaigns (VRT: electron and photon; analog: one); returns {part: campaign folder} and
    the e-factor (1 in analog)."""
    config = load_config(radionuclide)
    analog = config.get("mode") == "analog"
    if not analog:
        check_decay_data(config, radionuclide)
    density_table = check_materials(config, radionuclide)
    e_factor = 1.0 if analog else float(config.get("e_factor", 10.0))

    campaigns = {}
    for part, mode in parts_of(config).items():
        campaign = Path(campaigns_dir) / radionuclide.lower() / part
        if campaign.exists():
            shutil.rmtree(campaign)
        campaign.mkdir(parents=True)
        param = Box(config)
        param.table_density = str(density_table)
        param.mode = mode
        param.number_of_threads = threads
        param.visu = False
        param.activity_bq = int(activity_bq / e_factor if part == "e" else activity_bq)
        param.output_folder = str(campaign / "output")
        param.bremsstrahlung = True
        sim = create_simulation(param)
        if part == "e" and sim.actor_manager.get_actor("dose").type_name != "TLEDoseActor":
            raise SystemExit("opengate_dose_rate without the bremsstrahlung option: update opengate (PR #1223)")
        sim.to_json_file(campaign)
        print(f"{campaign}/simulation.json  ({mode or 'analog'}, {param.activity_bq:.3g} Bq)")
        campaigns[part] = campaign

    reference = {
        "radionuclide": radionuclide,
        "activity_bq": float(activity_bq),
        "mode": "analog" if analog else "vrt",
        "e_factor": e_factor,
        "bremsstrahlung": True,
    }
    if analog:
        reference["database"] = "Geant4 radioactive decay"
    else:
        reference["database"] = config["database"]
        reference["min_line_energy_keV"] = float(config["min_line_energy_keV"])
    reference |= {
        "voxel_navigation": config.get("voxel_navigation", "auto"),
        "table_density": DENSITY_TABLE,
        "table_density_sha256": sha256(density_table),
        "density_tolerance_gcm3": float(config["density_tolerance_gcm3"]),
        "table_mat": "opengate default",
        "opengate": opengate_version(),
        "geant4": geant4_version(),
        "radionuclide_data": importlib.metadata.version("radionuclide-data"),
    }
    folder = Path(campaigns_dir) / radionuclide.lower()
    (folder / "reference.json").write_text(json.dumps(reference, indent=2))
    (folder / "opengate_version.json").write_text(json.dumps(reference["opengate"], indent=2))
    print(f"{folder}/reference.json: {reference}")
    return campaigns, e_factor


def run_campaigns(campaigns: dict, jobs: int, output: Path) -> Path:
    """Run each campaign in parallel jobs on this machine, then assemble the output folder."""
    for campaign in campaigns.values():
        # the opengate_jobs command, without relying on the installed entry points
        subprocess.run(
            [sys.executable, "-c", "from opengate.bin.opengate_jobs import go; go()",
             "run", str(campaign), "-l", "-j", str(jobs)],
            check=True,
        )
    return assemble_output(campaigns, output)


def assemble_output(campaigns: dict, output: Path) -> Path:
    """Merge both parts into output (as opengate_dose_rate does), with the e/ and gamma_tle/ parts and
    reference.json. The campaigns must be run and merged (output/ in each campaign folder)."""
    folder = next(iter(campaigns.values())).parent
    e_factor = json.loads((folder / "reference.json").read_text())["e_factor"]
    for campaign in campaigns.values():
        if not (campaign / "output" / "output_dose.mhd").exists():
            raise SystemExit(f"{campaign}: no merged output (opengate_jobs merge {campaign})")
    output = Path(output)
    names = ("output_dose.mhd", "output_dose.raw", "output_dose_uncertainty.mhd",
             "output_dose_uncertainty.raw", "stats.txt")
    if "analog" in campaigns:
        output.mkdir(parents=True, exist_ok=True)
        for name in names:
            shutil.copy2(campaigns["analog"] / "output" / name, output / name)
    else:
        merge_vrt_dose_rate(campaigns["e"] / "output", campaigns["gamma_tle"] / "output", output,
                            e_factor=e_factor)
    for part, campaign in campaigns.items():
        if part == "analog":
            continue
        (output / part).mkdir(parents=True, exist_ok=True)
        for name in names:
            shutil.copy2(campaign / "output" / name, output / part / name)
    for name in ("reference.json", "opengate_version.json"):
        shutil.copy2(folder / name, output / name)
    print(f"Output: {output}")
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--radionuclide", required=True, help="e.g. Y90, Lu177, I131, Ac225")
    parser.add_argument("--activity", type=float, help="total simulated activity (Bq), to build the campaigns")
    parser.add_argument("--threads", type=int, default=1, help="threads per job (default 1)")
    parser.add_argument("--campaigns", default="campaigns", help="campaigns folder (default campaigns/)")
    parser.add_argument("--run", action="store_true", help="run the campaigns locally, then merge")
    parser.add_argument("-j", "--jobs", type=int, default=12, help="parallel jobs with --run (default 12)")
    parser.add_argument("--assemble", action="store_true",
                        help="only assemble the output folder of campaigns run and merged elsewhere (cluster)")
    parser.add_argument("-o", "--output", help="output folder with --run or --assemble "
                        "(default new/output_<radionuclide>_vrt)")
    args = parser.parse_args()

    output = Path(args.output or f"new/output_{args.radionuclide.lower()}_vrt")
    if args.assemble:
        if args.run or args.activity is not None:
            raise SystemExit("--assemble uses the existing campaigns: no --run, no --activity")
        folder = Path(args.campaigns) / args.radionuclide.lower()
        assemble_output({part: folder / part for part in parts_of(load_config(args.radionuclide))}, output)
        return
    if args.activity is None:
        raise SystemExit("--activity is required to build the campaigns")
    campaigns, _ = create_campaigns(args.radionuclide, args.activity, Path(args.campaigns), args.threads)
    if args.run:
        run_campaigns(campaigns, args.jobs, output)


if __name__ == "__main__":
    main()
