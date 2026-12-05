# Data sources and preprocessing

## Biomechanical reference

Camargo et al. (2021), *A comprehensive, open-source dataset of lower limb biomechanics in multiple conditions of stairs, ramps, and level-ground ambulation and transitions*, provides reference joint moments, angles and power for unassisted gait. The three version-2 deposits use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cite the article and relevant deposit and identify any changes made to the original data. [Article](https://doi.org/10.1016/j.jbiomech.2021.110320) · [Part 1](https://doi.org/10.17632/fcgm3chfff.2) · [Part 2](https://doi.org/10.17632/k9kvm5tn3f.2) · [Part 3](https://doi.org/10.17632/jj3r5f9pnf.2)

From a separate checkout with the project dependencies installed, run:

```bash
python scripts/run_data_pipeline.py --download
```

Omit `--download` when the complete local source files are already available. Downloading selects required trial members, uses ZIP CRC32 for each retrieved member and records a local SHA-256 digest. Original MAT files go under `data/biomechanics/raw/`. The expected directory structure and the original processed-data release are documented in [the dataset notes](../data/biomechanics/README.txt).

The pipeline aligns measurements by time, uses each leg's heel-strike sequence to segment cycles, normalizes accepted cycles to 101 gait-phase points and converts units to N m/kg, radians, rad/s and W/kg. It retains missing regions and quality flags. The group reference averages participant-level profiles with equal weights. The [assumption file](../data/biomechanics/assumptions.json) specifies thresholds, and [biomechanics results](../results/biomechanics/) retain coverage, processing, extraction and held-out validation records.

For the two original-file unit tests, place `SubjectInfo.mat` at `data/biomechanics/raw/SubjectInfo.mat` and one original four-inch `stair_1_*.mat` condition file under `data/biomechanics/raw/AB06/<session>/stair/conditions/`. These fixture files are available in the first data deposit. The model calculations and paper figures use the group reference and work without the original MAT files. The older release is an optional shortcut for derived gait inputs. Verify its SHA-256 before extracting and use a separate checkout to preserve the paper snapshots.

## Additional sources

- [Published metabolic values](../data/literature/) record extracted comparator values and their scope. The Pandolf load-carriage law is evaluated in code. The associated source links and calibration protocols appear in [references](references.md).
- [Reference-speed evidence](../results/validation/reference_speed/) includes observed-phase fit results and the paired trial receipt. Published peak moments motivate speed sensitivity. The numerical model retains the original phase reference for the main simulations.
- [Scenario inputs](../configs/scenarios.json) define the competition-supplied parameters and synthetic route geometry. The [parameter registry](parameter_registry.csv) identifies assumptions for the routes, wear and payload, fatigue, timing, capacity, and operations.
- [Fixed-policy evidence](../data/reference/fixed_policy/) contains the shared design screen and original Monte Carlo records. These are synthetic model outputs. The 12 gzip parts contain tabular draws with identical headers and can be read directly with Python's `gzip` and `csv` modules.
