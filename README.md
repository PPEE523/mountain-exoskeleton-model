# When Does Hiking Assistance Pay for Its Weight?

*Performance Evaluation and Deployment Decisions for Assistive Exoskeletons in Mountain Scenic Areas*

## Research Overview

How much weight can a hiking exoskeleton add before carrying it costs more energy than its assistance saves? This study links the energetic trade-off to route completion, joint feasibility and fleet operation. It compares tourist and rescue scenarios on three constructed mountain routes using published metabolic and biomechanical references.

## Mathematical Models

| Module | What it estimates |
| --- | --- |
| Metabolic cost | Human power and energy with unaided walking, passive wear and signed assistance |
| Fatigue and battery dynamics | Ascent, fatigue, recovery, state of charge and competing stopping events |
| Biomechanical feasibility | Phase-resolved hip, knee and ankle demands, residual torque and actuator requirements |
| Risk estimation | Battery depletion, gait mismatch and executed overload, with bounds for unknown outcomes |
| Robust assistance control | Commands constrained by shared power, load and timing variation, and a forward battery budget |
| Hardware and controller optimization | A finite Pareto comparison on a common candidate set and matched conditions |
| Deployment economics | Conditional fleet contribution, service coverage and dedicated rescue logistics |

The [mathematical model](docs/mathematical_model.md) specifies the equations and verification scope. The [parameter registry](docs/parameter_registry.csv) records numerical values and provenance.

## Key Findings

- **Analytical bound.** For a tourist on S1 with a 1 kg battery, a positive-power cap of 0.4 W/kg and metabolic gain 2, the ideal break-even limit is **1.612 kg of additional bilateral hardware**.
- **Matched simulations.** The selected 7.2 kg hip–ankle design completed the 3 km S1 route, gaining **417.11 m**, in all 32 independent and 144 corner trials. Across the 32 independent comparisons it used **3.73–28.35 Wh more human energy than unaided walking**.
- **Joint and battery constraints.** The 11,398 audited walking commands respected the declared sampled joint and power limits. The minimum modeled torque margin was **0 N m**.
- **Design and operations.** Of 100 shared policies, 66 completed the full set of 72 stress scenarios. Joint selection reduced mean gross human energy from **493.749 to 492.405 Wh** relative to conditional sequential selection. The service model admitted **zero configurations** pending hardware, descent and complete-service evidence.

## Repository Structure

| Path | Contents |
| --- | --- |
| [src/](src/) | Metabolic, joint, control, fatigue, battery, risk and fleet models |
| [configs/](configs/) | Route, scenario and experiment settings |
| [data/](data/) | Source metadata, literature values and frozen reference inputs, including risk draws and design screening |
| [scripts/](scripts/) | Camargo data acquisition, preprocessing and validation |
| [experiments/](experiments/) | Study stages, reference experiments and numerical verification |
| [results/](results/) | Frozen paper tables, gait references, baselines and validation |
| [figures/](figures/) | Plotting code, extracted data and PDF/PNG outputs |
| [tests/](tests/) | Unit and model regression tests |
| [docs/](docs/) | Model specification, data provenance and result indexes |

## Installation

Use Python **3.13.9**. The dependency pins and commands were verified on Windows. From the repository root, run:

```powershell
python -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -r requirements.txt
```

On POSIX systems, activate with `source .venv/bin/activate`.

## Reproduction

```bash
python reproduce.py --check
python reproduce.py --quick
python reproduce.py --all --workers 4
python reproduce.py --figures
```

| Command | What runs |
| --- | --- |
| `--check` | Imports the runtime dependencies, verifies frozen checksums and counts, and checks six manuscript plot extracts |
| `--quick` | Recomputes seven historical tables and a selected tourist trip at 25% initial charge |
| `--all` | Replays validation baselines, simulates the common policy set and finalist risk trials, re-scores the frozen reference draws, recomputes metabolic, ascent and fleet analyses, and generates the figures |
| `--figures` | Regenerates the current manuscript and supporting plots from frozen inputs |

New outputs go under `_reproduction/`. See the [reproduction guide](docs/reproducibility.md) for independent commands, raw-data processing, resource requirements and test fixtures.

## Results

The [result index](docs/result_index.md) and [claim traceability table](docs/claim_traceability.csv) map the paper's conclusions to the underlying records. The [figure index](figures/figure_index.csv) maps all eight manuscript figure numbers to scripts, conditions, data and archived outputs. The [model evaluation](docs/model_evaluation.md) summarizes numerical and reference-data validation.

## Data Sources

Camargo et al. provide the unassisted ramp and stair reference under CC BY 4.0. The pipeline normalizes gait cycles and joint units, tracks incomplete coverage and aggregates participants with equal weights. Pandolf supplies the load-carriage equation, and published studies supply external comparison values. Routes, uncertain loads and operating scenarios are constructed study inputs. [Source files, licenses and download commands](docs/data_sources.md)

## Limitations

The results apply to the modeled terrain, load, phase and hardware assumptions. The gain and stair coefficients are exploratory, and the reference curves do not establish individual response or complete-cycle speed effects. The study includes no field trial or verified continuous-duty actuator envelope. Descent, complete-service safety and realized demand remain unmeasured.
