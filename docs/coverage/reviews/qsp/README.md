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
