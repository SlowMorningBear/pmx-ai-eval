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
