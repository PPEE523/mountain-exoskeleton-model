# Reproduce V3.0-rc2

Run the commands from the repository root using the rc2 checkout. The frozen rc1 experiment is `results/final_v3/` at `e1fe19d62feccb74780f986acbe72c717b425ab4`. The workflow reads its shortlist, fixed-reference risk draws and historical baselines in place. The new calculation writes to `results/final_v3_rc2/` and the figure renderer writes to `figures/final_v3_rc2/`. The separate rc1 paper draft and rc1 wrappers can be reproduced in a separate checkout of the rc1 commit.

The accepted Windows run used Python 3.13.9, NumPy 2.3.5, SciPy 1.16.3, Matplotlib 3.10.6 and Pillow 12.0.0. The retained `requirements-final-v3.txt` records the prior rc1 environment. Recover `data/biomechanics/raw/SubjectInfo.mat` and an original AB06 four-inch stair condition under `data/biomechanics/raw/AB06/` to reproduce the zero-skip test result. Follow the [dataset instructions](../../data/biomechanics/README.txt) for the official source and local layout. The tracked group waveforms are sufficient for the rc2 experiment stages and M01/M02/M03 dynamic regression below.

```powershell
python -m pip install numpy==2.3.5 scipy==1.16.3 matplotlib==3.10.6 Pillow==12.0.0 requests
python -m unittest discover -s tests -v
python reproduce.py --check
python -m experiments.v3_rc2_delivery replay
python -m experiments.final_v3 --stage baseline
python -m experiments.v3_rc2 all --workers 4
python -m experiments.v3_rc2_figures
python -m experiments.v3_rc2_delivery index
python -m experiments.v3_rc2_delivery frozen
```

`all` runs `select`, `confirm`, `risk`, `reference_risk` and `science` in that order. `confirm`, `risk` and `science` read the exact selected policy ID from `select`. The fixed-reference stage reads the unchanged 1 m/s raw trial parts and computes new metrics without rerunning their simulation. The `risk_trials_unified.csv.gz` key is route, population, RMS, reserve, diagnostic flag, policy and draw. The `finalist_risk_trials.csv.gz` key uses policy ID and draw. Both files decompress directly to UTF-8 CSV. The detailed command audit includes all executed walking commands in independent, corner, convergence and electrical confirmation trials. Selection and finalist risk use runtime checks on every command. Relaxed diagnostic runs retain any actual modeled breaches and prefix exposures.

Verify the archived release from a fresh checkout before rerunning. The verification normalizes CRLF to LF for text files and uses raw bytes for binary files. Replay logs, solver-dependent last bits and exported graphics can vary by Python environment, platform and font availability. An intentional fresh reproduction can create its own manifest with `python -m experiments.v3_rc2_delivery manifest` after the calculations and figures. [Archived checksums](SHA256SUMS.txt)

```powershell
python -m experiments.v3_rc2_delivery verify
```

The [final release report](../../docs/final/FINAL_RELEASE_REPORT.md) records interpretation and limits. See [claim traceability](claim_traceability.csv) for individual table links and the [figure index](figure_index.csv) for English captions and source data.
