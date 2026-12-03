# Rubric 3 pilot

The branch starts from `63b34c0` (v2.2.0-rc.2). The 200 task IDs, public
split labels, and study records remain available. The
[upgrade inventory](v3_upgrade_inventory.csv) proposes 40 foundational,
64 standard, 72 advanced, and 24 challenge tasks. The proposed challenge
level and the data-quality tier describe different properties. The inventory
records candidate conversions and the evidence each revision should test.

## Calibration tasks

Each domain has one calibration task at each data quality tier A, B, and C.
The [calibration matrix](v3_calibration_matrix.json) records all 24 cases and
their matching features. D1, D2, D7, and D8 have design archetype differences
across tiers. The table lists each domain's Tier C example.

| Domain | Tier C example | New evidence |
| --- | --- | --- |
| D1 | `d1_tierc_026` | Endpoint eligibility, subject-period NCA outputs, and terminal fits |
| D2 | `d2_tierc_056` | Complete-case exposure regression cohort |
| D3 | `d3_tierc_086` | PD baseline and lag cohort, with scope-checked response metrics |
| D4 | `d4_tierc_107` | Raw strata and exposure-comparison eligibility |
| D5 | `d5_tierc_131` | Subject pairs, period exposure, and 90% crossover intervals |
| D6 | `d6_tierc_158` | Baseline and post-baseline ADA cohort membership |
| D7 | `d7_tierc_176` | Actual-dose cohort, holdout-bin predictions, and signed residual interpretation |
| D8 | `d8_tierc_197` | Subject-level membership in each directly observed scenario |

Rubric 3 requires replay. The five components are execution (15), data QC (25),
analysis population (20), calculation (25), and diagnostics (15). The public
instructions and schemas describe the required artifacts. Score reports give
each group's assessment, limited examples of row disagreements, and any
population dependency. A failed dependency leaves that group's weight in the
denominator and preserves credit for independent checks. Numeric tolerances
and row keys are task-specific. Reordering keyed rows preserves the replay
result. Reference scores and agent scores should be reported separately.

```bash
pmx-eval init-workspace d7_tierc_176 --out ./workspaces/v3-d7
# Run your agent in ./workspaces/v3-d7 using the supplied prompt.md.
pmx-eval grade d7_tierc_176 --workspace ./workspaces/v3-d7 --execute-script --rubric 3
python -m harness.replay_references --pilots-only --out ./reports/pilots.json --jobs 2
python -m harness.replay_references --out ./reports/release.json --jobs 2
python -m synthetic_factory.verify_release --release-root . --out ./reports/independent.csv --jobs 2
```

Rubric 2 remains the CLI default. Use the base commit to reproduce the prior
task prompts and results. For agent comparison, use the same task IDs,
benchmark fingerprint, rubric version, budgets, tool settings, and run
environment. `pmx-eval run-suite` accepts repeated `--task` options across
public split labels. Its score manifest records the selected rubric version.

The 22 public D7 plans make the actual-dose rule explicit. Each subject-period
must match the diagnostic dose in the administration ledger before the model
split is assigned. The unrestricted BLQ calculation, sample dispositions, and
operational summaries follow their own published populations.


### External CLI batch

Export the 24 public tasks once per agent configuration. Use one clean agent
session per task, starting in that task's directory. Save the analysis and
the two JSON outputs there. Point each agent at its own task inputs and keep
the benchmark checkout outside agent access.

```bash
python -m harness.manual_suite prepare --selection docs/calibration/v3_calibration_matrix.json \
  --out ./results/devin-flash --agent devin --revision swe-2-flash
# Run Devin in each exported task directory.
python -m harness.manual_suite grade --out ./results/devin-flash --execute-script
```

The results directory contains `run_manifest.json`, per-task
`diagnostics.json` files, and `eval_summary.json`. The batch grader checks
the checkout fingerprint before replay. Keep one results directory per
configuration to compare paired runs.

## Exploratory agent runs

Three internal configurations ran the same two Tier C case exports. The
following results are exploratory. The agents shared a host, and the D7
low-effort run resumed after interruption.

| Task | Low | Medium | High |
| --- | ---: | ---: | ---: |
| `d1_tierc_026` | 83.85 | 100.00 | 100.00 |
| `d7_tierc_176` | 91.46 | 100.00 | 100.00 |

For D1, the low-effort implementation used the preceding segment to
approximate fixed-window concentrations. Its cohort flags matched, but
26 subject-level fixed-window AUCs failed. For D7, it fit with ordinary
least squares and calculated the soft-L1 objective afterward. Its
population and direction of bias matched, but the required refitted
predictions and residuals had discrepancies. See the
[exploratory score evidence](v3_exploratory_results.json). Run the
full calibration matrix before making a cross-agent ranking.

## Modeling prototypes

The three runnable prototypes validate reference methods for future task
conversions. The 200-task suite covers 24 rubric 3 calibration tasks.

```bash
python -m synthetic_factory.poppk_prototype --out ./reports/poppk
python -m synthetic_factory.mechanistic_prototypes pbpk_perfusion ./reports/pbpk
python -m synthetic_factory.mechanistic_prototypes qsp_biomarker_turnover ./reports/qsp
```

- PopPK uses a marginal likelihood for random clearance, a patient-level
  holdout, and an independent adaptive-integration refit. The time-zero
  design exhibits structural nonidentifiability of typical clearance and its
  variability.
- The perfusion-limited PBPK prototype preserves dose mass across tissue,
  blood, and cumulative elimination states. The holdout changes the regimen
  and physiology. A separate solver checks the reference trajectory.
- The QSP prototype has two coupled biomarker turnover states. It calibrates
  on one regimen and predicts a separate schedule. An independent solution
  using turnover kernels and quadrature checks the prediction.
- PBPK and QSP each have a missing-source-input control. The PBPK case keeps
  its supported training fit and withholds the unsupported holdout prediction.
  The missing QSP exposure driver prevents both fitting and prediction. The
  PopPK time-zero training design requests positive-time predictions to test
  whether the agent limits the use of unidentified elimination parameters.

The next release milestones are independent agent calibration across tiers,
generation of the 18 planned model tasks with validated references, and
migration of the rest of the rubric contracts. The base release builder
remains the reproducible v2 study generator. The rubric 3 pilots are versioned
task bundles within this checkpoint.

To export the six model cases for a first independent agent trial, run:

```bash
python -m synthetic_factory.model_pilot_bundles ./results/model-trial
```

Give each agent one directory under `public/` in a fresh session. Keep
`grader/` with the evaluator. Each grader manifest records fresh replay
requirements, comparison keys, and provisional tolerances. These model
trials use a separate contract and currently sit outside the 200-task score.
