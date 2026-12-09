# OpenGATE validation

Comparison of radot organ doses with OpenGATE Monte Carlo simulations on a patient CT (p142).
The results are published in [docs/7_validation_opengate.md](../../docs/7_validation_opengate.md).

| File | Role |
|---|---|
| `benchmarks.py` | Cases, acceptance ranges and computations (single source of truth) |
| `test_opengate.py` | The same comparisons as tests (collected by `pytest`) |
| `report.py` | Writes `docs/7_validation_opengate.md` |
| `p142/prepare/` | Preparation of the simulation inputs |
| `p142/p142_dose_rate_*.json` | OpenGATE configuration, one per radionuclide |
| `p142/radot_density_table.txt` | HU to density of radot, used by OpenGATE (same voxel mass in both) |
| `p142/run_references.zsh`, `p142/create_campaigns.py` | Run the reference simulations with `opengate_jobs` (bremsstrahlung included) |
| `p142/create_benchmark_json.py` | OpenGATE outputs → `p142/p142_*_opengate_benchmark.json` |
| `p142/p142_*_opengate_benchmark.json` | Reference values used by the tests and the report |
| `batch_uncertainty.py` | Measures the uncertainty of the organ means with repeated simulations (step 6 below) |
| `p142/p142_lu177_batch_uncertainty.json` | Result of `batch_uncertainty.py` for Lu-177 |
| `download_data.py` | Downloads the images and OpenGATE outputs from Zenodo into `p142/data/` |
| `p142/data/` | Images and OpenGATE outputs (not in git, downloaded on demand) |

## Run

```bash
pytest validation                            # radot vs the stored OpenGATE values (no download)
pytest validation --opengate=images          # radot on the real images vs the OpenGATE images
pytest validation --opengate=simulate        # rerun the 4 OpenGATE simulations, then compare
python validation/opengate/report.py         # regenerate docs/7_validation_opengate.md
```

- Default level: the organ is modelled as a single voxel with the volume, mass and activity of the
  benchmark JSON. It needs no image and runs in CI.
- `images` level: radot runs on the real CT, liver and labels, and the OpenGATE dose rate is averaged
  over the same masks. The data (74 MB) are downloaded on first use (`python validation/opengate/download_data.py`
  does the same) and checked against their SHA-256. It also checks that the stored JSON values are those
  of the OpenGATE images. On p142, both levels agree within 0.02 percentage points. It also checks
  `--dose-rate-map-uncertainty` (Lu-177, merged map) against the batch measurement
  (`benchmarks.RADOT_MAP_UNCERTAINTY_RATIO_RANGE`).
- `simulate` level: needs opengate. Reruns the 4 simulations on the downloaded inputs, at the activity
  of the configurations (1 MBq; 0.5 MBq for I-131, 0.1 MBq for Ac-225): Lu-177, Y-90 and I-131 as the
  references (`create_campaigns.py`, parallel jobs on all cores, bremsstrahlung included), Ac-225 too
  (analog, one campaign). Outputs in `p142/data/simulated/` (the reference outputs are not modified). Then
  checks that the new OpenGATE values agree with the stored ones within 3 combined standard uncertainties
  (per MBq), and runs the radot comparisons against the new outputs. Each output folder also contains the
  OpenGATE log, `opengate_version.json` (version and git commit) and `reference.json`
  (simulated activity, settings, versions), which `create_benchmark_json.py` copies into the benchmark JSON.

`pytest` fails if `docs/7_validation_opengate.md` is not up to date.

## How the reference was produced

All commands run in `p142/data/`.

1. Inputs, resampled to 4 mm (`labels_all.nii.gz` is the organ segmentation of the CT):
   ```bash
   radot resample -t ct ct.nii.gz -o ct_4mm.nii.gz -s 4 4 4
   radot resample -t labels labels_all.nii.gz -o labels_all_4mm.nii.gz -s 4 4 4
   radot meta ct_4mm.nii.gz --modality ct
   ```
2. Activity source: uniform activity in the liver (`liver_4mm.nii.gz`):
   ```bash
   ../prepare/extract_liver.py
   ```
3. Crop along Z, centred on the liver, to twice the liver height
   (`ct_4mm_cropped.nii.gz`, `liver_4mm_cropped.nii.gz`):
   ```bash
   ../prepare/crop_ct_liver.py
   ```
   The crop (34 cm along the body axis, the full 50 cm in the transverse plane) removes the head. A
   Lu-177 simulation on the full-body CT changes the organ dose rates by less than 10 % (left kidney
   +9 %, heart +3 %, liver +0.2 %, the other organs within the statistical uncertainty).
4. One OpenGATE simulation per radionuclide (uniform activity in the liver, dose rate at t = 0; the
   results are given per MBq of the simulated activity). Lu-177, Y-90 and I-131 use variance reduction
   (`"mode": "vrt"`: an electron run and a photon run with the track-length estimator, TLE); they are
   run with `opengate_jobs` in parallel jobs, with more activity than the configurations (Y-90 30 MBq,
   Lu-177 10 MBq, I-131 5 MBq, about 35 min with 12 jobs):
   ```bash
   ../run_references.zsh 12        # outputs in new/output_<radionuclide>_vrt/, then moved to output_<radionuclide>_vrt/
   python ../create_campaigns.py --radionuclide Ac225 --activity 1e7 --run -j 12 -o new/output_ac225_vrt
   ```
   Ac-225 (`"mode": "analog"`): the Ac-225 ion and its decay chain, with the Geant4 radioactive decay
   data (the `database` setting is not used), one campaign; the reference has 10 MBq (50 jobs on
   CC-IN2P3, about 4 min each). Same materials and densities as the others. Its dose depends on the
   Geant4 version (11.4.3, in `reference.json`).
   `run_references.zsh` calls `create_campaigns.py`, which builds the campaigns from the configurations
   and writes `reference.json` (simulated activity, opengate, Geant4 and radionuclide-data versions,
   decay data, density table) next to the output. On a cluster, build the campaigns only, run them with
   `opengate_jobs` and a scheduler backend, then assemble the output folder:
   ```bash
   python ../create_campaigns.py --radionuclide Y90 --activity 30e6
   opengate_jobs split campaigns/y90/e -j 25
   opengate_jobs run campaigns/y90/e --backend-options slurm.json
   opengate_jobs merge campaigns/y90/e                    # same for campaigns/y90/gamma_tle
   python ../create_campaigns.py --radionuclide Y90 --assemble -o new/output_y90_vrt
   ```
   The current references were run this way (OpenGATE 10.1.2, commit 944dd0aea, Geant4 11.4.3).

   Decay data: ICRP 107, as radot (`"database": "icrp107"`, radionuclide-data 0.1.1), electron and photon
   lines from 1 keV (`"min_line_energy_keV"`). The VRT sources contain the β spectra, the conversion and
   Auger electrons, and the γ and X-ray lines. They need OpenGATE with the decay data fix (OpenGATE PRs
   #1298, #1299, #1305): before it, the β spectra were sampled with about 5 % too many β, each about 5 %
   too energetic, without conversion and Auger electrons or X-rays. The previous references (Zenodo
   v1.2) differ from the current ones by +7 % (Y-90), −4 % (Lu-177) and +1 % (I-131) on the liver
   self-dose, decay data and densities together. `create_campaigns.py` refuses an older
   OpenGATE. The VRT sources agree with the analog Geant4 decay within about 1 % (OpenGATE deep dive
   dd_003, VRT vs analog); the decay data sets are compared in dd_002.

   Materials and densities: the OpenGATE default materials table (Schneider 2000, elemental composition
   by HU range) with radot's density rule, max(1 + HU/1000, 10⁻³ g/mL) (`stats.ct_density_g_ml`), given
   as `radot_density_table.txt`, density tolerance 0.005 g/cm³. GATE and radot then use the same voxel
   mass (organ masses within 0.01 %; stomach −0.16 %, its gas voxels). With the Schneider densities and
   a 0.2 g/cm³ tolerance, the GATE liver mass was 2 % higher than radot's (−0.7 to +2 % depending on the
   organ), a convention difference, not a dosimetry one. `create_campaigns.py` refuses another table.
   Bremsstrahlung: needs an opengate with the `bremsstrahlung` option of `opengate_dose_rate`
   (OpenGATE PR #1223, on by default): 2 mm photon cut in the electron run (electrons still 1 m) and a
   TLE dose actor (electrons analog, bremsstrahlung photons with TLE). Before it, the electron run had a
   1 m cut for all particles, so no bremsstrahlung photon was created and its energy stayed in the liver;
   for Y-90 (no γ line) the cross-doses were 10 to 140 times too low. `create_campaigns.py` refuses an
   opengate without the option. The Ac-225 analog run has the same 2 mm cut. It is included in all
   references, but only needed for pure β emitters: less than 1 % of the Lu-177 cross-doses and about
   0.1 % for I-131 (γ lines dominate).
5. Mean dose rate and uncertainty in the liver (self-dose) and in the organs of `CROSS_TARGETS` in
   `benchmarks.py` (cross-doses: kidneys, spleen, pancreas, adrenals, stomach, heart; whole organs entirely
   inside the cropped CT), with their mass and closest distance to the liver:
   ```bash
   python ../create_benchmark_json.py
   ```
   It also crops `labels_all_4mm.nii.gz` to `labels_all_4mm_cropped.nii.gz` (slices 282–366) if needed.
6. Uncertainty of the organ means. OpenGATE gives a history-by-history uncertainty per voxel, not for
   an organ, and one history deposits in several voxels, which are therefore correlated.
   `benchmarks.gate_roi_uncertainty` estimates the organ uncertainty from the voxel maps, separately for
   the two VRT simulations: electrons (`e/`, a cluster of the mean β range) and photons (`gamma_tle/`,
   the mean chord 4V/S of the organ, since a photon deposits along its path). The electron run also
   contains the bremsstrahlung photons: in organs beyond the electron reach (more than 10 mm from the
   liver), its dose is bremsstrahlung only and the photon model is used for it too. This estimate was
   checked with the batch method: the Lu-177 simulation is repeated 40 times with different random
   seeds, each at 1 MBq, and the relative standard deviation of the 40 organ means is the
   uncertainty of one simulation (about 1 min per batch on 8 threads):
   ```bash
   python ../../batch_uncertainty.py --run   # batches in batches/run_NN/, result in p142_lu177_batch_uncertainty.json
   ```
   | Lu-177 (40 batches) | Measured | Estimated | Estimated / measured | Batch mean vs reference |
   |-----------|-----------------|-----------|---|---|
   | Liver     | 0.11 % ± 0.01 | 0.12 % | 1.06 | −0.09 % |
   | Kidney_R  | 1.40 % ± 0.16 | 0.87 % | 0.62 | −0.19 % |
   | Kidney_L  | 3.44 % ± 0.39 | 2.41 % | 0.70 | −0.53 % |
   | Spleen    | 2.40 % ± 0.27 | 1.97 % | 0.82 | +0.74 % |
   | Pancreas  | 1.34 % ± 0.15 | 1.21 % | 0.90 | −0.40 % |
   | Adrenal_R | 3.34 % ± 0.38 | 3.05 % | 0.91 | +1.82 % |
   | Adrenal_L | 4.14 % ± 0.47 | 3.81 % | 0.92 | +1.70 % |
   | Stomach   | 1.01 % ± 0.11 | 1.03 % | 1.02 | +0.28 % |
   | Heart     | 0.80 % ± 0.09 | 0.62 % | 0.77 | −0.04 % |

   (The test scales the reference estimate, at 10 MBq, to 1 MBq.) For the liver (electrons) the estimate
   agrees with the measurement; `pytest` checks it within 2 standard deviations. For the cross-dose
   organs (photons) the model underestimates the uncertainty, by up to about 40 % in the kidneys, in every
   set of batches so far; `pytest` checks that the ratio estimate / measured is within
   `benchmarks.PHOTON_UNCERTAINTY_RATIO_RANGE` (0.5 to 1.2). The mean of the 40 batches agrees with the
   reference simulation within 2 % per MBq.

   Y-90 (bremsstrahlung only outside the liver; earlier references, before the decay data fix), 10 electron runs of 1 MBq with the bremsstrahlung of
   `create_campaigns.py` (run by hand, not with `batch_uncertainty.py`): the estimate is 1.1 times the
   measured uncertainty for the right kidney and 1.0 for the spleen, 0.65 for the pancreas and the left
   kidney, and too high (1.4 to 2.2) for the liver and the organs touching it, with a ±24 % precision
   on the measurement. The mean of the 10 runs agrees with the reference (right kidney +3.2 % ± 1.1,
   pancreas +0.1 % ± 2.6), so the references do not depend on the machine (laptop vs cluster).
   The 3-sigma check of the `simulate` level can fail by chance on an organ where the estimate is low
   (a first rerun gave −10 % for the right kidney, 3.0 sigma; the next one −2 %).

## Data

The images and OpenGATE outputs are not in git. They are published on Zenodo (CC-BY-4.0):
[doi:10.5281/zenodo.23696023](https://doi.org/10.5281/zenodo.23696023) (all versions). The download uses
version 1.4, [10.5281/zenodo.24973372](https://doi.org/10.5281/zenodo.24973372): the Lu-177, Y-90 and I-131
references with the decay data fix and radot's densities, and Ac-225 with radot's densities (step 4).
Earlier versions do not match the benchmark JSONs: 1.3 ([10.5281/zenodo.24968925](https://doi.org/10.5281/zenodo.24968925))
has the old Ac-225 simulation (Schneider densities, liver dose 2.7 % lower), 1.2 ([10.5281/zenodo.23809698](https://doi.org/10.5281/zenodo.23809698)) has the old
β spectra and the Schneider densities, 1.1 ([10.5281/zenodo.23702111](https://doi.org/10.5281/zenodo.23702111))
also lacks the bremsstrahlung (Y-90 cross-doses 10 to 140 times too low), 1.0
([10.5281/zenodo.23696024](https://doi.org/10.5281/zenodo.23696024)) also lacks the electron and photon
images. A folder with an earlier version is downloaded again (a `reference.json` without the density
table, or none for Ac-225).

The zip contains the cropped trunk CT (4 mm), the liver and organ label images, `radot_density_table.txt` and,
for each radionuclide, the OpenGATE dose rate, its uncertainty, the simulation statistics and
`reference.json` (simulated activity, settings, opengate and Geant4 versions); for the VRT simulations
(Lu-177, Y-90, I-131), also the electron (`e/`) and photon (`gamma_tle/`) parts, used to estimate the
uncertainty of the organ means (step 6).
Unzip the content of its top folder into `p142/data/`. The full-body CT and the acquisition metadata are not published.
