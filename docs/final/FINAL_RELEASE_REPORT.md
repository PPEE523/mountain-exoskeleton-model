# V3.0-rc1 release candidate

The candidate targets `work/final-v3.0` for review against `main`. The calculation baseline is `ca350541d475bad4142a9d6878d0247fad0de1d7`. The taskbook is from `aeda7555df20f635a2f3da32133b3aa5f4ea093a`. Resolve the delivery commit with `git rev-parse HEAD` on the reviewed checkout. Academic acceptance and publication are separate team decisions.

## Reproduction

1. Install the numerical versions from `requirements-final-v3.txt` using Python 3.12.4.
2. Run `python -m unittest discover -s tests -v` and `python reproduce.py --check`.
3. Run `python experiments/final_v3.py --stage all`. Use `--resume` to reuse a receipt with the same source hash, phase input hash and quick/full setting. Set `MOUNTAIN_V3_OUTPUT` to isolate a quick or smoke run.
4. Run `python experiments/v3_finalist_risk.py`, `python experiments/v3_audit.py` and `python experiments/v3_report.py`.
5. Run `python experiments/v3_paper_pdf.py` with ReportLab, Pillow and pypdf. The report occupies nine counted pages plus a separate AI Tool Usage Statement. Review figure labels and submission formatting before submission.
6. Use `python experiments/v3_legacy.py STAGE` with the historical configs. The historical risk run used `risk --workers 6`. The processed Camargo release is required for the E04 participant calculations. Its SHA256 is recorded in `results/biomechanics/release_assets.json`. Source data and processing instructions are in `data/biomechanics/README.txt`.

The risk trial tables may be distributed as UTF-8 CSV compressed with gzip. Each final row identifies the route, policy, phase scenario and common draw ID. Blank event/severity fields indicate unknown. Stop counts, admissions, identification bounds and known-only Wilson intervals are tabulated separately.

## Results and acceptance

- M04 reproduced all 144 M03 dynamic reference records and executed 2,520 held-command corner/stress scenarios. The 44,640 rows of static screening are feasibility records. Full-signed templates require a measured bidirectional, continuous-duty torque–speed and brake envelope. Dense phase grids are interpolation audits.
- M05 screened 6,552 design/route records and evaluated 100 strategies on the common refined set. Candidate 157 reached the tourist S1 completion and was confirmed in 32 independent cases. Mean joint versus hierarchical energies were 492.51 and 493.87 Wh on shared selection cases. See the matched confirmation table for the unaided/passive differences and the repeated-ascent table for physical versus operational stops.
- M06 executed 144,000 policy–scenario trials, of which 72,758 advanced along the modeled course. The historical integrated risk rerun executed another 72,000. Read the repeatable stage receipts for actual runtime. Rescue's infeasible reference can return an early refusal with no modeled exposure. Unknown risk remains unidentified. The release includes a separate finalist risk table for the selected energy-budget control.
- M07 finds zero operationally admitted devices under the current evidence. The annual-cost and throughput results assume prescribed service durations, energy, demand and staffing. The lowest-cost example for the external independent rescue service is six devices, zero spare packs and one port, about 41,446 CNY annually. These are conditional capacity figures. Keep conventional rescue and the zero-purchase baseline.
- M08 collects the English methods and results, source references, experiment and claim indexes, eight figure groups in PNG/PDF/SVG, the rendered draft, test logs and the SHA256 manifest.

The complete checkout passed 88 tests with zero skips after recovering the original Camargo metadata and small AB06 trial inputs. Seven frozen result tables reproduced, 64 selected M02 dynamics had zero observed difference, and all 144 selected M03 records reproduced. The historical raw arithmetic check used three AB06 ramp trials and made 18 axis/side checks. See the stored logs and independent baseline receipt for commands, counts and timing.

## Unresolved evidence and research scope

Group gait, finite sampled phase and scenario load transfer support conditional conclusions. The 21.779° S3 ramp, full-cycle speed dependence, continuous field hardware, descent, actual operating costs, and population injury evidence remain unresolved. The design search uses a finite static screen and a declared reduced dynamic shortlist. The historic average-power maximum-ascent comparison has different hardware assumptions. Offline stress refusal uses the realized simulation case after the command is selected. It does not establish an implementable real-time detection system. The selected risk controller and fixed-reference risk policies have separate records. No feasible rescue candidate is certified under the robust V3 grid. Academic review remains pending.
