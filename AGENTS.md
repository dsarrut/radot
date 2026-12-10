# AGENTS.md

Instructions for AI coding agents working on `radot`: setup, architecture, module responsibilities, and the design rules to follow.

## 0. Quick Start

```bash
pip install -e ".[dev]"          # core + pytest; ".[seg]" adds TotalSegmentator
pytest -q                         # unit tests + validation levels that need no data (CI: Python 3.11–3.14)
```

*   Never commit patient data or anything under `data/`. The SNMMI challenge data (CC BY-NC) are never committed or redistributed: no image, mask or voxel-level output derived from them. Only the per-VOI results `validation/snmmi/results/*.json` are committed (section 4).
*   Commits use conventional prefixes (`feat:`, `fix:`, `docs:`, `test:`, ...).
*   If present, read `docs_dev/` first (direction notes), then `docs_wip/dev_readme_000_status.md` (work in progress). Doc rules: see the global rules (`~/.claude/CLAUDE.md`); the layout here differs (section 1, "Repository Layout").

---

## 1. Project Principles & Architecture

`radot` (Radiopharmaceutical Open Toolbox) provides tools to manage dosimetry calculations, image resampling, unit normalization, and metadata workflows in radionuclide therapy. The codebase adheres to the standard Python Packaging Authority (PyPA) **src-layout** (`src/radot/`).

### Directory Structure & Module Responsibilities
*   **`src/radot/meta.py`**: Reads/writes metadata from/to companion JSON sidecars. Ensures standard unit defaults and provides time-from-injection calculation helper methods.
*   **`src/radot/dicom.py`**: Scans and converts patient DICOM series (CT, SPECT, PET) to continuous formats (NIfTI, NRRD) and generates initial companion JSON sidecars.
*   **`src/radot/segmentation.py`**: Runs TotalSegmentator on CT scans and maps label IDs/naming conventions to standard AAPM TG-263 nomenclature.
*   **`src/radot/resampling.py`**: Performs isotropic resampling or grid-alignment resampling. Handles continuous values vs. discrete labels, and isotope activity preservation.
*   **`src/radot/stats.py`**: Computes volumes, masses (density-calibrated from CT HU), and intensity/peak metrics (e.g. SUVpeak via Gaussian smoothing).
*   **`src/radot/db.py`**: Coordinates radionuclide physical data (using `icrp107-database`), decay chain network trees and cumulative secular equilibrium yields from curated IAEA LiveChart data (`decay_chains.json`), and OpenDose reference masses and S-values (CC BY-SA 4.0): masses and Lu177 shipped, the rest downloaded once from Zenodo (checksum) into the user cache (`$RADOT_DATA_DIR` or `~/.cache/radot`), OpenDose website as fallback. Never write into the installed package.
*   **`src/radot/nomenclature.py`**: Encapsulates the 2-stage cascading mapping dictionary logic between segmentations (TotalSegmentator), clinical naming standards (AAPM TG-263), and reference phantoms (OpenDose).
*   **`src/radot/convert.py`**: Handles conversion of image voxel values and files between radioactivity units (`bq`, `bqml`, `suv`, `sul`), using patient weight, injected activity, height, sex, and Lean Body Mass (LBM) calculation methods.
*   **`src/radot/check.py`**: `radot check`, quality control of the dosimetry inputs. Registry of checks (`register_check`, code `category.name`, declared inputs), `Finding` with a `Level` (OK, INFO, WARN, FAIL), thresholds in `data/check_thresholds.json` (sections, merged with a user file). Only reads the files and reports; never raises on a suspicious value. Plan and history: `docs_wip/old/dev_readme_075_check_qc.md`.
*   **`src/radot/log.py`**: Configures package-level logging levels (`QUIET`, `INFO`, `DEBUG`) and formats standard outputs.
*   **`src/radot/dose/`**: Dosimetry sub-package. The public API is re-exported by `radot/dose/__init__.py`: always import from `radot.dose`, and add any new public name there.
    *   `models.py`: dose formulas, voxel-level Local Deposition Model (LDM, with optional secular-equilibrium daughter cascade) and organ-level Hänscheid 2017/2018, Madsen 2018, S-value (TIA).
    *   Every dose is D_ROI = Ḋ_ROI(t) · f_ROI, a **dose-rate engine** × a **time model**. `presets.py`: `METHOD_PRESETS` (method name → engine, time model), `COMBINATIONS` (the pairs without a preset, named `<engine>+<time model>`), `ENGINE_TIME_MODEL_PAIRS` (every allowed `--engine` / `--time-model` pair → method), `resolve_method` (`-m`, or both `--engine` and `--time-model`), `engine_and_time_model`, `TIA_UNITS` / `TIA_METHODS` / `S_VALUE_METHODS`. `engines.py`: `svalue` and `hanscheid2017` (ROI), `ldm` (voxel), `resolve_phantom`. `time_models.py`: `tia`, `physical`, `hanscheid2018`, `teff`, `kinetics`, `rate` (`time_factor_s`, `kinetics_factor_s`). `roi.py`: `run_dose`, the one loop over the ROIs (masses, mass-weighted mean of a voxel engine, result keys, verbose log, Teff sources, dose image of `ldm`).
    *   `rate_map.py`: `dose_from_rate_map`, the `map` engine (external Monte Carlo dose-rate map: unit, activity, grid, uncertainty checks), then `run_dose`.
    *   `mtp.py`: multi-time-point Jackson 2013 (exactly 3 time points), fit and `compute_roi_dose_mtp`.
    *   `uncertainty.py`: ROI dose uncertainty (`roi_dose_uncertainty_estimate`, also used by the validation).
    *   `compute.py`: input checks and `compute_roi_dose` (SimpleITK images, dispatch to the above).
    *   `config.py`: JSON dose configs (`load_dose_config`); `files.py`: `compute_roi_dose_file` (files, resampling, output) and the results table.
    *   `tia_table.py`: `compute_roi_dose_tia_table`, `svalue` on a ROI TIA table from `radot integrate` (`radot dose tia_rois.json -m svalue -l labels`): mass from labels (+ CT, else water with a WARNING), phantom from the option or the sex recorded in the table, `mean_dose_fit_se_gy`. `compute_roi_dose_file` and the CLI tell an integrate file (`radot.integrate.is_integrate_file`) from a dose config.
*   **`src/radot/integrate/`**: `radot integrate`, time integration of a series of images (`docs/6e_time_integration.md`). Import from `radot.integrate`.
    *   `models.py`: Kletting 2013 models `f1`–`f6a` (`TAC_MODELS`), error models (`parse_error_model`: `constant`, `proportional`, `fsd:X`, `sd:X`, no default), fit (grid starts, then `scipy.optimize.least_squares` with the bound λ ≥ 0), AICc, `integrate_tac` (`--model auto` with `--candidates` and `--select best|average`).
    *   `simple.py`: `trapezoid` (`--head zero|ramp|const|extrap`, `--tail phys|fit`, `--tail-points`; no default) and the single time point models `physical`, `hanscheid2018`, `madsen2018` (one image, Teff by `dose.models.resolve_teff_h`); `check_integration_options` (each option only with the models that use it, checked once for all ROIs) and `integrate_curve` (dispatch).
    *   `roi.py`: ROI curves (`roi_time_activity_curves`) from activity images (`bq`, `bqml`: ROI total, fit first → TIA) or dose-rate images (`gy/h`, `gy/s`: mass-weighted ROI mean with the CT of each time point, `--ct`, fit after → `mean_dose_gy`; the quantity comes from the units, `quantity_of_unit`, mixing is an error), `integrate_rois`, the integrate file (`{"radot_integrate": 1, "quantity": "activity"|"dose_rate", ...}` with the patient `sex` of the sidecars, `write_integrate` / `read_integrate` / `is_integrate_file`). A dose-rate table is a result: `radot dose` on it is an error.
*   **`src/radot/data/`**: Packaged JSON data (mapping dictionaries, decay chains) and the shipped OpenDose files `data/opendose/icrp_110_{male,female}/{masses.json,lu177.json.gz}` + `README.txt` (licence). The package-data patterns in `pyproject.toml` list these files exactly: a local cache in that folder must not end up in a build.

### Repository Layout (outside the package)
*   **`tests/`**: Unit tests. They must run without patient data and without TotalSegmentator (tests needing it are skipped when it is not installed). `tests/conftest.py` mocks the OpenDose S-values with a module-scoped fixture (it must not leak into `validation/`). `tests/test_dose_golden.py`: golden results of every dose path (ROI table, dose image summary, INFO/WARNING lines) in `tests/data/golden_dose.json`; a deliberate change of a result: `RADOT_GOLDEN_WRITE=1 pytest tests/test_dose_golden.py`, and review the JSON diff.
*   **`validation/opengate/`**: Comparison of radot organ doses with OpenGATE Monte Carlo on one patient CT (p142). Not part of the `radot` package. See section 3.
*   **`validation/integrate/`**: `radot integrate` on synthetic ¹⁷⁷Lu curves with a known integral (`tac_benchmarks.py`: cases, Monte Carlo, acceptance; `report.py --run` then `report.py` writes `docs/9_validation_time_integration.md`). Runs in CI, no data. Module name `tac_benchmarks` (not `benchmarks`: the OpenGATE one is imported by that name).
*   **`docs/`**: mkdocs user documentation (`mkdocs.yml`). `docs/7_validation_opengate.md`, `docs/8_validation_snmmi.md` and `docs/9_validation_time_integration.md` are generated, never edit them by hand.
*   **`docs_dev/`**: Direction notes (gitignored, local only), never closed. Change them only when the direction changes, and keep them consistent with section 2 below (the binding rules).
*   **`docs_wip/`**: Work notes `dev_readme_NNN_<topic>.md` (gitignored, local only): status `000`, postponed items `999`, closed notes in `docs_wip/old/`.
*   **Warning: the doc layout does not match the global rule yet** (wip notes in `docs_dev/readme_wip_NNN_*`, status `readme_wip_000_status.md`, later `readme_wip_999_later.md`, closed in `docs_dev/old/`). Use the current folders. Do not rename anything: ask the user, who will do it (where the direction notes go is to be decided then).
*   **`scripts/`**: Maintenance scripts (`update_decay_chains.py`, `compare_dosimetry.py`).
*   **`.github/workflows/tests.yml`**: CI, `pip install -e ".[dev]"` then `pytest -q` on Python 3.11–3.14.

### Packaging
*   License: LGPL-3.0-or-later (`LICENSE.md`, same as opengate).
*   Core dependencies are light: SimpleITK, pydicom, click, numpy, scipy (curve fits, `radot integrate`), tqdm, icrp107-database. Do not add heavy runtime dependencies.
*   Extras: `[seg]` = TotalSegmentator (imported lazily in `segmentation.py`, with a clear error if missing), `[dev]` = pytest, `[docs]` = mkdocs-material.
*   `opengate` is **not** a dependency of radot; only the `--opengate=simulate` validation level needs it.

---

## 2. Critical Development Rules

### Metadata & Unit Safety
1.  **Read from Header/Sidecar First**: Tools and functions requiring modality, units, patient weight, injected activity, height, or sex must first look up these parameters from the image's companion JSON sidecar.
2.  **No Static Defaults in CLI**: Do not hardcode static defaults (e.g., `--type` or `--unit` defaulting to `ct`/`hu`) in click/argparse options, as this disables dynamic metadata resolution. Let them default to `None` and resolve dynamically. Do not mark these options `required=True` either.
3.  **Explicit Fallbacks**: If required parameters are missing from both options and sidecar/metadata, raise a clear `ValueError` specifying the missing attribute.
4.  **Metadata Inheritance**: Any tool that creates or resamples an image (e.g., `resample`, `convert-units`) must copy, update, or generate a matching sidecar JSON file to accompany the new image.
5.  **Tests**: For each such parameter, test both cases: the command works when the value is only in the sidecar, and fails with an explicit error when it is in neither the options nor the sidecar.

### No Silent Decisions
The code never makes a choice that can change a result without saying so. Inputs that are missing, malformed or contradictory raise a clear `ValueError`; a legitimate default is logged (INFO, or WARNING when it is a fallback). Established rules (PR #16–#32; tests next to each rule):
*   **Option vs sidecar**: an option that contradicts the sidecar is an error (`--type`/`--unit` in `resample` and `stats`, `--isotope` vs `radionuclide`); the tools never relabel a unit without converting it.
*   **Unused options**: an option the chosen computation does not use is an error (`dose.compute.check_unused_options`: `--cascade`, `--hu-threshold`, `--dose-rate`, Teff, `--total-activity`, `--resample` per method / path). A new option is added to it.
*   **Explicit requests never fall back**: `--rois` (a requested ROI with no voxel, or unmapped, is an error; without `--rois`, skipped with a WARNING; an organ without OpenDose data raises `db.OrganNotFoundError`, caught by class, never by message), `--series` (a DICOM folder with several series is an error listing them), a given `time_h` (used, WARNING if it differs from the sidecar).
*   **Config precedence**: an explicit option always wins over the dose config (one merge, `dose.config.merge_dose_config`, used by `cli.py` and `dose.files`; it returns the source of each value: `option`, `argument` or `config`); option and config are both "given" values, checked against the sidecar as above.
*   **One rule per quantity**, in one function: dates `meta.parse_date` (`YYYY-MM-DD HH:MM:SS`, optional fraction of second; no other format); CT density `stats.ct_density_g_ml` (1 + HU/1000, floored at 1e-3 g/mL, voxel-wise; an ROI mass is the sum of its voxel masses), and on the dose paths `stats.density_map_g_ml` (without a CT, water density 1 g/mL, one WARNING per run); radionuclide names `db.nuclide_key` (`Lu177`, `Lu-177`, `177Lu`, `99mTc`); time from injection `meta.get_time_from_injection_h` (dates, else a `time_from_injection` key, both and different is an error), also in `radot check`; activity at the acquisition time `meta.get_decay_correction` + `meta.activity_at_acquisition_factor` (sidecar `decay_correction` `start`/`none`/`admin`, an `admin` image × e^{−λt}); Teff of a ROI `dose.models.resolve_teff_h` (given, or the method default: hanscheid2018 2t, hanscheid2017 T½ physical; logged once per run); ROI name → OpenDose organ `nomenclature.resolve_roi_name_with_stage` (organ and stage); metadata value and its source `meta.get_metadata_with_source` (sidecar, header, image).
*   **Unreadable files are errors**: a sidecar that is not a JSON object (`meta._read_sidecar`), a labels sidecar missing or without names (`dose.compute.load_labels_map`), decay data. Never rewrite a sidecar from `{}`. `radot check` reports an unreadable sidecar (FAIL `meta.sidecar`) instead of raising: check only reports.
*   **No physics default**: no default radionuclide, phantom (sidecar `sex`, else error), unit for PET/SPECT, image type, or decay correction (`decay_correction` missing is an error wherever an activity at a time point is used: dose on an activity image, multiple time points, SUV/SUL; not for TIA, dose, CT, labels); `resample_image` needs `image_type`.
*   **Empty ROI list** means all the ROIs on every path.
*   A new default or fallback is logged now, and recorded in the provenance once it exists (`docs_wip/dev_readme_110_provenance.md`).

### Resampling & Unit Conversions
*   **Preserve Total Activity**: When resampling images in per-voxel units (`resampling.PER_VOXEL_UNITS`: `bq`, and `bqs` for a TIA image), you must scale voxel values by the volume change ratio (new voxel volume / old voxel volume) to keep the total constant. `--spacing` keeps the physical extent of the image.
*   **Interpolation Strategy**: Use Linear interpolation for continuous modalities (CT, PET, SPECT, Dose) and Nearest Neighbor interpolation for discrete labels. The image type is one of `resampling.IMAGE_TYPES` (case-insensitive); an unknown type (`mask`, `seg`) is an error, a mask is `labels`.
*   **Anti-Aliasing**: Apply a Gaussian anti-aliasing filter during downsampling for continuous images (enabled by default); disable it for discrete label maps.
*   **Unit Conversions**: Convert image values between `bq`, `bqml`, `suv`, and `sul` in `convert.py`.
    *   `suv`: Requires patient weight ($W$ in kg) and activity ($A_{\text{inj}}$ in MBq).
    *   `sul`: Normalizes by Lean Body Mass (LBM). Supports analytical methods (`james`, `janmahasatian` requiring height and sex) and patient CT fat segmentation subtraction (`segmentation`).

### Radionuclide Decay Chains & Dosimetry
*   **Data Prioritization**: ICRP 107 is authoritative for single-nuclide emission spectra and non-penetrating energy constants ($\Delta_{\text{local}}$); IAEA LiveChart is authoritative for decay tree topology and cumulative branch yields ($Y_i$).
*   **Cascade Dosimetry**: LDM calculations support multi-generation cascades under secular equilibrium (`cascade=True` / `--cascade`). Total non-penetrating energy is summed over the progeny in secular equilibrium with the parent (`db.cascade_members`: half-life below 1/10 of the parent's, and every nuclide in between counted too), weighted by cumulative yield $Y_i$; the excluded daughters are named in a WARNING. A daughter without ICRP 107 data is an error.
*   **Dose methods are presets**: a method name (`hanscheid2017`, `hanscheid2018`, `madsen2018`, `svalue`, `ldm`, `kinetics`) is an engine × a time model in `dose/presets.py` (`jackson2013`, multi-time-point, is apart in `mtp.py`). A new method is a new engine or time model plus a preset row, never a new loop over the ROIs. `--engine` / `--time-model` (both, instead of `-m`; the config choice is replaced as a whole) choose a pair of `ENGINE_TIME_MODEL_PAIRS`: a preset pair runs as the preset, the others (`COMBINATIONS`: `svalue` × `rate` / `physical`, `ldm` × `hanscheid2018` / `teff`) are the only new ones, each with a test and a row in docs 6a; any other pair is an error. An explicit time model is never replaced by the image unit (`tia` iff a TIA image). Every ROI result has `dose_engine` and `time_model`. `tests/test_dose_golden.py` must stay unchanged by a refactor.
*   **TIA Images**: Units `bqs` (Bq·s per voxel) and `bqsml` (Bq·s/mL) mark a time-integrated activity image. Only the methods in `TIA_METHODS` (`svalue`, `ldm`) accept it; no time point, Teff, dose rate or total-activity override is used. Results then report `tia_mbq_s` / `tia_mbq_h` instead of `roi_teff_h`.
*   **Dose-rate Map**: `--dose-rate-map` (`dose_from_rate_map` in `dose/rate_map.py`) takes an external dose-rate image (e.g. OpenGATE, Gy/s) computed with the activity image as source, scaled to the image total with the map activity (`--dose-rate-map-activity` or sidecar `source_activity_mbq`). It replaces the S-value / local deposition; the method only selects the time integration (`DOSE_RATE_MAP_METHODS`). radot never runs GATE. Hybrid `--kinetics` (method `kinetics`, `rate_map.py`): the map at one time point of a `radot integrate` activity table, D = Ḋ_ROI(t_k) · TIA / A_ROI(t_k); the image time and the ROI activity must match the table (else an error). `--dose-rate-map-uncertainty` (relative uncertainty image of the map, fraction in [0, 1], same grid): ROI `map_unc_rel`, the larger of the photon (mean chord) and electron (mean β range, when known) estimates of `dose/uncertainty.py`, mass-weighted. Engine × time model refactor and next steps: `docs_wip/dev_readme_140_dose_refactor.md`.
*   **Time integration** (`radot.integrate`): fitted on the activities (or dose rates) at the acquisition times (an `admin` image brought back with `meta.activity_at_acquisition_factor`), λ_phys inside the models, never decay-corrected before the fit (`jackson2013` keeps its own convention). Number of points per Kletting 2013 Table I (J = K, or K+1 when ν is estimated): fit J ≤ N, SE J+1 ≤ N, AICc J+2 ≤ N (a candidate that fails it is an error, no AIC fallback). In `auto`, only fits with every parameter CV < 50 % are compared; the others are listed in `excluded`. A ROI whose fit fails or which is absent at a time point: error when requested (`--rois`), else skipped with a WARNING. Fit after: the dose-rate image of `radot dose --dose-rate` keeps the time, radionuclide and patient data of the activity image and gets `decay_correction: none` (`dose.files._write_dose_image`).
*   **Validation**: Any change to a dosimetry model, S-values, masses or decay data must keep `pytest validation` passing, then regenerate `docs/7_validation_opengate.md` and `docs/8_validation_snmmi.md` (see sections 3 and 4). Any change to `radot.integrate` (models, fit, trapezoid): rerun `python validation/integrate/report.py --run` and, with the SNMMI data, `validation/snmmi/t4.py`, then the pages.

### ROI Nomenclature & OpenDose Mapping
*   **Master Anchor**: AAPM TG-263 is the primary hub standard.
*   **2-Stage Resolution Cascade** (after the explicit aliases `od_aliases.json` and the exact OpenDose names):
    1.  *Stage 1*: Segmented Name $\rightarrow$ TG-263 standard code $\rightarrow$ OpenDose organ name.
    2.  *Stage 2*: Raw retain fallback for custom structures.
    No direct TotalSegmentator → OpenDose table: a structure without a TG-263 name gets a TG-263-like entry in `ts_to_tg263.json` + `tg263_to_od.json`, or a short name in `od_aliases.json`.
*   **Skeletal Aggregation Prohibition**: Do NOT automatically group individual bones (`rib_*`, `vertebra_*`) into a single `"Skeleton"` compartment. OpenDose defines detailed sub-components and lacks a unified `"Skeleton"` S-value. If an unmapped bone is requested, halt with an exception.
*   **Failsafe Rule**:
    *   *Generic Loop*: If looping over all labels in a volume, log warnings and skip unmapped targets.
    *   *Explicit Request*: If the user explicitly requests an unmapped ROI via `--rois`, raise a `click.ClickException` immediately and ask for custom S-value overrides.
*   **Exact OpenDose names**: an OpenDose organ is found by its exact name, ignoring case and separators only (`db._find_matching_key`). No prefix or suffix matching: a lesion `Liver_met1` must not get the liver S-value. Every OpenDose name in the nomenclature tables is an exact key (tested by `tests/test_organ_matching.py` on the shipped data); usual short names go in `data/od_aliases.json`.
*   **Data Decoupling**: Store mapping translation dictionaries in flat JSON files within the `src/radot/data/` folder and load them dynamically. Avoid hardcoded structures.

### Logging & Console Outputs
*   Use Python's built-in `logging` module. Avoid raw `print()` statements in programmatic libraries to prevent standard output pollution.

---

## 3. OpenGATE Validation (`validation/opengate/`)

*   **Single source of truth**: `benchmarks.py` holds the cases, acceptance ranges and computations. `test_opengate.py` and `report.py` both import it. Do not duplicate benchmark values or tolerances in `tests/`.
*   **Case**: patient p142, CT cropped and resampled to 4 mm, uniform activity in the liver (1 MBq at t = 0; I131 0.5 MBq, Ac225 0.1 MBq in the configs; the references were run with more activity, `reference.json`, and all results are per MBq). Radionuclides Lu177, Y90, I131, Ac225. Self-dose liver ← liver, and cross-doses to 8 organs (`CROSS_TARGETS`; only Kidney_R is asserted). Male OpenDose phantom, S-values scaled to the patient organ mass (mass scaling of cross-doses kept on purpose).
*   **Reference values**: `p142/p142_*_opengate_benchmark.json`, produced from the OpenGATE outputs by `p142/create_benchmark_json.py` (with the opengate version/commit). OpenGATE configs: `p142/p142_dose_rate_*.json`; input preparation: `p142/prepare/`.
*   **Test levels** (option defined in `validation/conftest.py`; `testpaths = ["tests", "validation"]`):
    *   `pytest` (default, CI): single-voxel proxy of each organ (benchmark volume, mass, activity) vs the stored GATE values. Needs no images.
    *   `pytest --opengate=images`: radot on the real images vs the GATE dose images. Data downloaded from Zenodo (record 24973372, v1.4) into `p142/data/` (gitignored) by `download_data.py`, checked by SHA-256.
    *   `pytest --opengate=simulate`: reruns the OpenGATE simulations (needs opengate, hours of CPU) into `p142/data/simulated/`, checks them against the stored values within 3 combined standard uncertainties, then compares radot.
*   **Uncertainty**: GATE organ-mean uncertainty uses a per-part model (electrons: mean β range; photons: mean organ chord 4V/S). Checked with 40 Lu177 batches (`batch_uncertainty.py`, `p142/p142_lu177_batch_uncertainty.json`): liver within 2σ; the photon model underestimates the cross-doses (up to ~40 %), asserted as a ratio (`benchmarks.PHOTON_UNCERTAINTY_RATIO_RANGE`).
*   **Same data, same mass**: the VRT references use ICRP 107 decay data as radot (`"database": "icrp107"`, lines ≥ 1 keV; needs the OpenGATE decay data fix, PRs #1298–#1305) and radot's density rule (`p142/radot_density_table.txt`, tolerance 0.005, opengate default materials table). `p142/create_campaigns.py` refuses other settings and records them in `reference.json`. GATE organ means are mass-weighted (`benchmarks.gate_mean_dose_rate`).
*   **Report**: `python validation/opengate/report.py` writes `docs/7_validation_opengate.md`; a test fails when the page is out of date.
*   **Trap**: under pytest, `import opengate` resolves to the `validation/opengate/` folder (namespace package). Never `import opengate` directly in validation code; the opengate version is read from the install record.
*   **Bremsstrahlung**: the references need opengate with the `bremsstrahlung` option of `opengate_dose_rate` (OpenGATE PR #1223, on by default); without it the Y90 cross-doses are 10 to 140 times too low (for Lu177 and I131 it is below 1 %). `p142/create_campaigns.py` refuses an opengate without it.
*   **Cross-doses**: large differences except heart/stomach come from the anatomy (phantom vs patient geometry, organ distances, mass scaling); shown, only Kidney_R asserted. History and decisions in `docs_wip/old/dev_readme_080_opengate_validation.md` (done).

## 4. SNMMI Challenge Evaluation (`validation/snmmi/`)

*   **Data**: SNMMI 177Lu Dosimetry Challenge (Deep Blue, CC BY-NC 4.0, research only). Downloaded by hand into `data/snmmi_challenge/` (gitignored, or `$RADOT_SNMMI_DATA`), converted by `prepare_data.py`. Never commit or redistribute the images, the masks, or any voxel-level output derived from them (converted NIfTI, TIA or dose maps, OpenGATE outputs).
*   **Committed results**: the per-VOI values in `validation/snmmi/results/*.json` (`t5_radot.json`, `t4_radot.json`, `stp_radot.json`): needed to generate the page and run the tests without the data, and to check that a rerun reproduces them. Source, licence (CC BY-NC 4.0) and the data owners' acknowledgement in `validation/snmmi/results/README.md`; nothing voxel-level in them.
*   **Reference**: no ground truth; radot is compared with the participants' statistics (`challenge_stats.json`, parsed from Brosch-Lenz 2023 Supplemental Table 1). Patient 4 = A, patient 6 = B.
*   **Single source of truth**: `cases.py` (patients, VOIs, paths, statistics access). `t5.py` computes task 5 (TIA map + VOIs → doses; adds `gate` when `run_gate.py` has produced the OpenGATE map, used through `--dose-rate-map`). `test_snmmi.py`: the statistics and page tests run in CI, the T5 tests are skipped without the data.
*   **Report**: `python validation/snmmi/report.py` writes `docs/8_validation_snmmi.md` from the stored `results/t5_radot.json` and `results/t4_radot.json` (no data needed); a test fails when the page is out of date. After rerunning `t5.py` or `t4.py` (T4 reads the T5 results: run T5 first), regenerate the page.
*   **T4** (`t4.py`): `radot integrate` per VOI on the 4 SPECT with the VOIs of each scan, then organs `svalue` on the TIA table, lesions the T5 `ldm` dose × TIA ratio; fit after (`ldm_fit_after`): LDM dose rate per scan with the CT of that scan, then `radot integrate`; `gate_fit_after`: the same with the GATE map of each scan (`run_gate.py --scan k`). `gate_hybrid`: one GATE map at scan k + the VOI kinetics (`--kinetics`), one value per k. **STP** (`stp.py`, after T4): `hanscheid2018` on each scan, `svalue` and GATE map engines, vs the T4 median (`results/stp_radot.json`). `prepare_data.py` converts the 4 scans, their CTs and the masks of each scan (`masks_scan<k>/`).
*   **Status and findings**: `docs_wip/dev_readme_082_snmmi_challenge.md`.

---

## 5. Reference Documentation Map

Refer to these Markdown documents in the `docs/` directory for detailed specifications and user guides:
*   [quickstart.md](docs/quickstart.md): End-to-end CLI usage and Python API workflows.
*   [6a_dose.md](docs/6a_dose.md): Dosimetry overview: organ vs voxel level, energy deposition × time model table, choosing a method, inputs/outputs, CLI and API.
*   [6b_dose_organ.md](docs/6b_dose_organ.md): Organ-level methods (S-values, mass scaling, Hänscheid 2017/2018, Madsen 2018, svalue, Jackson 2013).
*   [6c_dose_voxel.md](docs/6c_dose_voxel.md): Voxel-level methods (LDM, cascade, dose rate, external Monte Carlo map, ROI uncertainty).
*   [6e_time_integration.md](docs/6e_time_integration.md): `radot integrate`: models, error models, AICc selection, ROI table, fit first and fit after (ROI level implemented; voxel level and hybrid planned).
*   [3a_images_units.md](docs/3a_images_units.md): Unit conversions (`bq`, `bqml`, `suv`, `sul`) and LBM strategies.
*   [5a_radionuclide.md](docs/5a_radionuclide.md): ICRP-107 and IAEA LiveChart decay cascade data integration and prioritization.
*   [1a_dicom.md](docs/1a_dicom.md): DICOM conversion, series sorting, and sidecar metadata extraction.
*   [1b_meta.md](docs/1b_meta.md): Companion JSON sidecar specifications and schema.
*   [2a_segmentation.md](docs/2a_segmentation.md): TotalSegmentator automation and TG-263 label mapping.
*   [4_images_resample.md](docs/4_images_resample.md): Grid resampling and total activity preservation.
*   [2b_roi_names.md](docs/2b_roi_names.md): Comprehensive ROI mapping policy and cascade stages.
*   [6d_stats.md](docs/6d_stats.md): Volume, mass, and statistical dosimetry reporting.
*   [5b_opendose.md](docs/5b_opendose.md): OpenDose S-values and phantom caching.
*   [3c_peak.md](docs/3c_peak.md): SUVpeak equations, spherical volume integration, and Gaussian filtering.
*   [1c_check.md](docs/1c_check.md): `radot check`, input quality checks, levels, thresholds.
*   [viewing.md](docs/viewing.md): Viewing radot images with vvv (units and labels read from the sidecars, use cases, `.tfm` trap).
*   [logging.md](docs/logging.md): Configuration and levels of the package logging system.
*   [python.md](docs/python.md): Python API reference and integration recipes.
*   [7_validation_opengate.md](docs/7_validation_opengate.md): Generated comparison with OpenGATE (do not edit).
*   [8_validation_snmmi.md](docs/8_validation_snmmi.md): Generated comparison with the SNMMI challenge participants (do not edit).
*   [validation/opengate/README.md](validation/opengate/README.md): How the OpenGATE reference was produced and how to run each validation level.
*   [validation/snmmi/README.md](validation/snmmi/README.md): SNMMI challenge data, how to prepare them and run T4 and T5.
*   [docs_wip/dev_readme_000_status.md](docs_wip/dev_readme_000_status.md): Start here: work in progress (with the list of open notes), next steps, open plans.
*   [docs_wip/dev_readme_999_later.md](docs_wip/dev_readme_999_later.md): Postponed items, by closed note.
*   Closed notes in `docs_wip/old/`: 060 OpenDose hosting (Zenodo record 23841128), 070 consolidation towards v0.1, 075 `radot check`, 080 OpenGATE validation (history and decisions), 095 docs (organ vs voxel dosimetry, vvv page), 100 audit of the choices made on the user's behalf (fixed in PR #16–#28; what to record → 110).

