# Reproduction guide

Install the pinned packages from [requirements.txt](../requirements.txt) with Python 3.13.9. Run commands from the repository root.

```bash
python reproduce.py --check
python -m unittest discover -s tests -v
python reproduce.py --quick
python reproduce.py --all --workers 4
python reproduce.py --figures
```

A clean clone can run the manuscript workflow using tracked group references and frozen study inputs. Two tests exercise original Camargo MAT files and are skipped when the files are absent. See [Data sources](data_sources.md) for the exact fixtures and full reference preprocessing.

The study was verified on a Windows CPU with four workers. Allow several minutes and at least 1 GB of free disk space for the clone and generated files. Peak CPU and memory use depend on the worker count. For original Camargo preprocessing, budget separate space for the selected source files and derived strides. Download sizes and source availability are controlled by the data provider.

## Study stages

```bash
python -m experiments.study select --workers 4
python -m experiments.study confirm
python -m experiments.study risk --workers 4
python -m experiments.study reference_risk
python -m experiments.study science
python -m experiments.verification summarize
```

`select` executes the declared 100-policy set across the frozen 72-case grid. It writes the policy registry consumed by `confirm`, `risk` and `science`. `confirm` executes the independent and corner trials, held-step convergence, electrical perturbations and sampled command audit. `risk` simulates 12,000 draws with seed 20261201. The independent confirmation uses seed 20261205. `reference_risk` re-scores 144,000 frozen trial inputs under the paper's common severity definitions. `science` recomputes the 576 metabolic scenarios, break-even bounds, repeated ascent, pace and stair sensitivity, and conditional fleet and rescue economics.

Generated results land in `_reproduction/results`. Set `MOUNTAIN_RESULTS_OUTPUT` to a separate empty directory to isolate repeated or concurrent runs. Verification checks row order, headers, classifications and numeric fields against the archived data with absolute tolerance 1e-9 and relative tolerance 1e-10. Compressed CSVs are compared after decompression. The two original risk classes represent distinct fixed-reference re-scoring and selected-controller simulation.

## Reference experiments

```bash
python -m experiments.historical_tables --check
python -m experiments.verification replay
python -m experiments.reference_experiments --stage baseline
```

The first command recalculates seven historical tables. The replay checks six joint feasibility tables and 238 reference-speed cases. The multijoint baseline replays another 144 dynamic cases. The archives also retain the integrated numerical convergence and sensitivity tables in [results/baseline](../results/baseline/).

To rerun the original broad screening and fixed-policy simulations, set `MOUNTAIN_RESULTS_OUTPUT` to a fresh directory outside `results/` and `data/`. Use separate directories for each command because the reference and manuscript records use some common table names.

```bash
python -m experiments.reference_experiments --stage screen
python -m experiments.reference_experiments --stage risk
```

These commands execute the earlier scientific comparisons, including 6,552 screen entries and 144,000 simulated records. The original [frozen reference files](../data/reference/fixed_policy/) are retained for the manuscript workflow. The frozen fixed-policy fields match when projected from the current raw-risk export, which includes additional command diagnostics. The prior upper-bracket sensitivity used the earlier power-bound implementation. Use the archived files when checking the original scope.

## Paper figures

```bash
python -m figures.scripts.paper_figures
python -m figures.scripts.supporting_figures
```

The seven main groups use six checked extracts plus analytic ramp and joint-capability formulas. The supporting renderer uses the full tables, including the two model-evaluation panels used in the paper. `--all` re-derives the six extracts from its newly computed results before rendering. All outputs include vector PDFs and 300 dpi PNGs. The [paper figure index](../figures/figure_index.csv) lists the exact paper assets, source paths and conditions. PDF bytes may differ with renderer metadata and font versions.

## External source data

Follow [Data sources](data_sources.md) to download and preprocess the official Camargo data in a separate checkout. This regenerates the tracked biomechanical summaries alongside the external local products. Keeping that checkout separate preserves the frozen evidence checksums used by the manuscript workflow.

To re-evaluate the historical observed-phase speed fit, unpack the processed reference release into an external scratch directory. Preserve its bundled stride QC, normalized stride arrays and manifest. Copy the acquired Camargo ramp inverse-kinematics and condition subtrees under a sibling directory named `raw_ik` within that scratch directory, preserving the subject and session hierarchy. Provide that directory to the reference-speed runner.

```bash
python -m experiments.reference_speed --cache path/to/reference-cache --subject-profiles path/to/reference-cache/results/biomechanics/subject_profiles.csv
```

Use a separate checkout for this command because it writes to `results/validation/reference_speed`. Archived provenance receipts retain the paths and revision identifiers used at the time of each experiment.
