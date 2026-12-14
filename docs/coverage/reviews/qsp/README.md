# Calibration review for 082 and 085

[Design and acceptance rules](protocol.md)

## Independent preflight

The separate analyst saw only the public model plans and two source ledgers per study in a working directory. Access was instruction limited on a shared machine. No answer files were supplied. The raw [082](082.json) and [085](085.json) fits are from the analyst's direct-scale implementation with two starts and DOP853 at relative tolerance 1e-11. The original implementation uses DOP853 at 2e-8 and log-scale fitting. For a second solver check the archived verifier below switches to LSODA at 1e-11 with central differences. All implementations use SciPy least squares and the same normal log CDF.

From the repository root run `OPENBLAS_NUM_THREADS=1 python docs/coverage/reviews/qsp/baseline.py` to independently refit and compare to the original answer fields.

| Task | Quantified and censored | Accepted fits | Selected grid value | Objective | Maximum absolute parameter error | Maximum original prediction error |
| --- | --- | --- | --- | --- | --- | --- |
| 082 | 18 and 2 | 11 of 15 | 0.285 | 18.857159 | 0.00000152 | 0.00000125 |
| 085 | 17 and 3 | 11 of 11 | 0.095 | 16.679545 | 0.00000110 | 0.00000398 |

The error columns round up LSODA differences across best estimates and both range endpoints for three parameters and 22 or 33 forecast rows. Both profiles reach a search boundary. The retained grid spans 0.088 to 0.5 for feedback and 0.02 to 0.41 for the initial less-responsive fraction. The latter spans the entire grid. A precise estimate of that baseline fraction would overstate what this exercise resolves.

The new designs test pointwise decisions within these conditional fits. They cannot establish patient-level uncertainty, structural identifiability, real-world tumor response or any treatment choice.

## Independent challenge receipts

Frozen at 3371ef2 before the four runs. Regenerate with `OPENBLAS_NUM_THREADS=1 python docs/coverage/reviews/qsp/prospective.py`. The receipt names below refer to original and truncated calibration. All times and outputs of the new schedules remain present.

| Run | Accepted grid | Best grid | Qualified | Withheld | Decisions changed by adding marginal box corners |
| --- | --- | --- | --- | --- | --- |
| [082 full](082-full.json) | 11/15 | 0.285 | 25 | 3 | 2 |
| [082 reduced](082-reduced.json) | 15/15 | 0.025 | 18 | 10 | 4 |
| [085 full](085-full.json) | 11/11 | 0.095 | 8 | 34 | 8 |
| [085 reduced](085-reduced.json) | 11/11 | 0.225 | 8 | 34 | 8 |

On 082 seven newly wide mean envelopes lose qualification. On 085 the count stays at eight, but two entries lose qualification and two others gain it. A count-only check would miss all four. The two refitted coefficients change for each fixed grid point. A conditional envelope can shrink after deletion because the evaluated points move. This does not establish improved information or a narrower confidence interval. Even the closest width is more than 0.0002 from the threshold. Requiring joint witnesses guards against combining unrelated marginal extremes.

## Production reconciliation

The staged implementation retains the original grid and adds three separately scored outputs. `model_profile` covers every grid point. `model_envelope` requires joint witnesses, including when the best-fit value is withheld. `model_release` scores the decision and any releasable estimate together. The weights are 4 in calculation, then 4 and 5 in diagnostics. Other fields still carry credit. Inspect the separate joint qualification for the six model groups across original and changed sources.

Run these from the repository root with the package installed.

```bash
OPENBLAS_NUM_THREADS=1 python docs/coverage/reviews/qsp/compare.py
OPENBLAS_NUM_THREADS=1 python docs/coverage/reviews/qsp/trial/check.py
python -m unittest discover -s tests -p 'test_qsp_forecasts.py'
python -m unittest discover -s tests -p 'test_model_transfers.py'
```

[Comparison](comparison.json) covers 1,940 fields, including keys and nulls. The maximum absolute difference on a fitted coefficient was under 0.0000033 and on a conditional mean or bound under 0.0000031. All accepted sets, witnesses and release decisions agreed. The independent analysis removed late rows. The transfer fixtures keep them as NOT_COLLECTED with blank results. Both led to the same adjudications. The earlier calibration files are byte-identical, and both original answer objects are identical after dropping the three added groups.

## Limited agent trial

One low-reasoning-effort subagent wrote [one program](trial/solve.py) for two model substudies in the same session. The instruction provided only the public model plans and ledgers, specified input and output paths, allowed SciPy and warned of revised inputs. The working directory was separate with instruction-based isolation on shared storage. [082](trial/082.json) and [085](trial/085.json) are the original submissions. No repair was applied to the program.

[Results](trial/results.json) show full row credit in all six model groups for both originals and the three dependent replays. During instrument validation, direct comparisons against NumPy scalars in memory falsely rejected four profile tables. The archived diagnostic uses the official JSON serialization boundary. All five source conditions were rescored without modifying the candidate. The official grader and tolerances did not change.

This is a scoped ceiling observation. The trial omitted the parent clinical workflows, full submission packaging and execution scoring. It provides no whole-task score, independent package replication or evidence for a low, middle and high ordering. The older matched study used a different contract. Keep the original and current scores separate. Test multiple independent packages on the whole bundle before attributing a score difference to reasoning or harness quality.
