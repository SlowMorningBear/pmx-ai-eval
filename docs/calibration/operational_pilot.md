# v2.2-pilot.1 source reconciliation

The pilot adds three stand-alone agent tasks based on the published v2.1
snapshot `793f623`. The builder verifies SHA-256 digests for each baseline
input and generates the pilot outside the ranked benchmark catalog. Each
bundle has a versioned protocol, a strict output schema, and a stand-alone
reference that uses only the agent-visible files.

## Cases

| Case | Analysis exercised |
| --- | --- |
| `pilot_d1_tierc_019` | Single-dose oral exposure and sensitivity to unresolved times and assays |
| `pilot_d5_tierc_127` | IV crossover, separately reconciled dose amount and clock, and eligible randomized pairs |
| `pilot_d6_tierc_151` | Repeated IV biologic dosing, sample-level retest eligibility, and cycle-2 trough |

Each case has a group of early clock discrepancies from one site and
later assay issues that affect specimens from several sites. One verified collection record
conflicts with a second verified record. Failed batch QC makes the initial
measurement unusable. A passed and approved retest can resolve it. A separate
batch remains under investigation. Verified dose amount and dose-start time
are independent fields, so a conflict in amount can leave an unnormalized
exposure evaluable. The original reports remain available for inspection.
The incident frequencies are fixed benchmark stress conditions.

The three cases include 5,489 specimens and 688 dose events. They exercise
44 verified specimen-clock corrections, 18 approved replacements, 18 failed
assays without an eligible replacement, 15 retained unresolved specimens,
and six unresolved dose fields. Gold reports include matched-population
sensitivity and record-level source citations. The scorer checks the exact
citation as well as action and record identity. Its pilot rule caps responses
that miss most source-level dispositions. Each gold run scored 100/100.

The [public protocol](operational_pilot_protocol.md) defines precedence,
retests, exposure eligibility, and the scope of these exercises. Source reconciliation follows the
traceability ideas in [ICH E6(R3)](https://www.fda.gov/media/169090/download)
and the bioanalytical context of
[ICH M10](https://www.fda.gov/regulatory-information/search-fda-guidance-documents/m10-bioanalytical-method-validation-and-study-sample-analysis).
The pilot is a synthetic assessment, with benchmark-specific source rules.

## Run an agent

Run from a checkout with the existing Python package dependencies. Use fresh
paths for the bundle and the agent workspace.

```bash
python -m synthetic_factory.operational_pilot build --out /tmp/pmx-v22-bundle

python -m synthetic_factory.operational_pilot export \
  --bundle /tmp/pmx-v22-bundle --task pilot_d5_tierc_127 \
  --out /tmp/pmx-v22-agent
```

Run the agent with only the exported workspace. It should submit
`run_analysis.py`, `solution.json`, and `script_metrics.json`. Grade it with:

```bash
python -m synthetic_factory.operational_pilot grade \
  --bundle /tmp/pmx-v22-bundle --task pilot_d5_tierc_127 \
  --workspace /tmp/pmx-v22-agent --execute-script
```

The builder writes `pilot_report.json` with aggregate reference metrics.
Reference scripts and subject-level verification artifacts are under each
bundle case's local `grader/gold_solution/`. Keep the bundle out of the agent
workspace during benchmarking. The standard tests also reconstruct
first-period AUC and Cmax independently and check source membership, the
unresolved-record sensitivity, and the effect of incorrect citations on scores.

## Scientific expansion

Use the [external human PK report](external_v22/README.md) as a separate
readout of the baseline. The current public samples support an initial
single-dose oral check and a descriptive short-infusion IV comparison.
The next coverage priorities are a verified combination of compound class,
route, regimen and sampling window, an observed antibody dataset with
individual profiles, and enough evaluable participants for meaningful
tail validation. Widen the pilot only after evaluating those data and the
current pilot's grading behavior.

## v2.2 external-evidence gate review

The v2.2 external validation upgraded the decile-tail threshold to `N >= 100`
(exact multinomial joint probability `0.9529 >= 0.95` for `>= 5` subjects in
each outer decile) and added pinned 60-minute IV (`Schnider 1998`, `N = 19`)
and human monoclonal antibody (`nlmixr2data::nimoData`, `N = 12`) cohorts.
Because 0 of 224 external comparisons meet `N >= 100` (maximum external
evaluable `N = 28`), the pilot-expansion gate remains **HOLD** at these 3
baseline cases (`docs/calibration/external_v22/source_audit.json`).
