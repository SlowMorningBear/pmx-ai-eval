# Model selection and prediction pilot

This standalone pilot tests whether a candidate can reconcile source evidence,
fit competing models, diagnose misfit on a withheld regimen, and preserve the
predictions supported by a new regimen. The four studies are outside the
200-task catalog. They use fictional clinical data and abstract biomarker
responses.

## Frozen experiment design

| Family | Study IDs | Model comparison |
| --- | --- | --- |
| Clinical IV PK | IV_308, IV_516 | One- and two-compartment disposition after time-varying infusions |
| Biomarker PD | PD_214, PD_693 | Direct response and an indirect turnover model under pulses of measured exposure |

For each study, a model is fitted on the declared training population. The
complete validation regimens and their outcomes are available only for model
comparison and residual analysis. Final query outcomes are evaluator-only.
Forecast credit measures agreement with the audited fitted reference and with
the query support decisions. The error against unseen simulated outcomes is
a separate descriptive diagnostic. Its denominator reports how many of the
held-back queries were actually predicted.

Freeze case files, row keys, weights and tolerances before grading candidates.
Use separate fresh sessions for each matched configuration and case, with
the same public inputs, task instruction and software environment. The
primary matrix assigns both higher configurations all four cases. The lower
configuration runs IV_308 and PD_214 as exploratory controls. Independent
repeat sessions on IV_516 and PD_214 are designated in advance for the two
higher configurations. Run the submitted analysis with a 120-second replay
limit. The internal model service leaves token use unmetered by this harness,
so these comparisons cannot verify equal authoring token budgets. The case
directories are separated on a shared host; the agents are instructed to
stay within their assigned directory.

Keep every submission and replay outcome. Interpret score differences by
the specific error and its repeatability across sessions. The four studies
and two designated repeats are a pilot for estimating where the ceiling is.
They do not establish a general agent ranking.

## Reproduce a case

```bash
python -m harness.model_selection_pilot prepare IV_516 --out ./pilot/iv-516
cp -R ./pilot/iv-516/public ./pilot/agent-iv-516
# Run your agent inside ./pilot/agent-iv-516.
python -m harness.model_selection_pilot grade ./pilot/iv-516 \
  --submission ./pilot/agent-iv-516 --execute-script
```

Give the agent only its copy of `public/`. Keep the original bundle and its
`evaluator/` directory with the evaluator. The manifest binds the public
files, fitted reference and prospective outcomes by content hash. The grader
replays a reviewed submission in a fresh directory. Table scores use keyed
row overlap with exact categorical and null checks and declared numerical
tolerances. Report submission and replay failures separately from scientific
scores.

## Independent reference checks

| Case | Selected model | Validation log-RMSE, simpler / richer | Supported forecasts | Reference log-RMSE on hidden outcomes |
| --- | --- | ---: | ---: | ---: |
| IV_308 | One compartment | 0.03478 / 0.03958 | 7/9 | 0.00777 |
| IV_516 | Two compartments | 0.35412 / 0.03368 | 7/9 | 0.01796 |
| PD_214 | Turnover | 0.14145 / 0.02089 | 24/32 | 0.02157 |
| PD_693 | Direct | 0.02418 / 0.22204 | 24/32 | 0.02700 |

An augmented matrix exponential reproduced the source eligibility, validation
residuals and interval AUCs for both IV studies. Independent numerical
integration restarted at each driver change reproduced the PD forecasts and
residual diagnostics. For PD_214, the direct model's validation residuals had
a positive mean during rising exposure and a negative mean during recovery.
The recovery mean was −0.03140, above the prespecified −0.05 cutoff. The lag
flag stays false. Validation prediction error still clearly favors turnover.

## Paired agent results

| Case | Low, first run | Medium, first run | High, first run | Medium / high, fresh repeat |
| --- | ---: | ---: | ---: | ---: |
| IV_308 | 100 | 100 | 100 | — |
| IV_516 | — | 100 | 100 | 100 / 100 |
| PD_214 | 85 | 100 | 100 | 100 / 100 |
| PD_693 | — | 100 | 100 | — |

In PD_214 the low configuration reported all eight validation diagnostic
rows and omitted the 24 training diagnostic rows. Its model selection,
forecasts and both training fits passed. Both higher configurations reached
the score ceiling on all four studies and in the two preselected repeats.

Two additional transfer checks used the first-run scripts from all three
configurations. In the IV case, a confirmed 98 mg infusion from 9.1 to
11.6 hours unlocked two queries. An equivalent conversion from micrograms
to milligrams kept the N41 inputs physically identical. The PD check
qualified segment I767, lowered I788 to the inclusive envelope limit of
9.0, and ended I726 one minute earlier to create an unresolved driver gap.
Four PD queries gained support and nine lost it. Training inputs and fits
were preserved in both checks. All three configurations reproduced their
original scores. These are script transfers outside the fresh-session
matrix. The [run log](v3_model_selection_runs.json) records the case hashes,
outcome error, and per-table scores.

The model candidates and selection rules are specified by the protocols and
the validation differences are large. A further upper-end comparison needs
cases where the analyst must derive and defend the candidate models,
quantify uncertainty in model or prediction support, and test those
decisions on held-back evidence.
