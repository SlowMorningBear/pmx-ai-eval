# Local Pi comparison and current matched control

[Run the same three tasks with a local Qwen model](../../../RUN_LOCAL_QWEN.md). No real Qwen results are recorded here yet.

## What the current sample tells us

On [68584ff](https://github.com/SlowMorningBear/pmx-ai-eval/commit/68584ff0112b4c7a0ceb13a1853fdb98b02bab5d) the native Codex agent earned full marks in all nine cells. Each cell is a single fresh session on one assigned study. Only reasoning effort was varied. No common authoring time limit was imposed. The environment did not supply a pinned model revision. All three studies come from the development split.

| Requested effort | Easy · NCA 007 | Standard · DDI 119 | Hard · PopPK 052 | Submitted / replayed |
| --- | ---: | ---: | ---: | ---: |
| Low | 100 | 100 | 100 | 3 / 3 |
| Medium | 100 | 100 | 100 | 3 / 3 |
| High | 100 | 100 | 100 | 3 / 3 |

All nine passed rubric 3 without hard gates. Verified outcomes include 23 reliable AUCinf profiles among 32 in 007, and 24 eligible crossover pairs in 119. The DDI exposure ratios were 1.9666 for AUClast and 1.2583 for Cmax. All three sessions correctly avoided applying bioequivalence limits. In 052 all three reproduced the 208 evaluable exposure profiles and the adjusted log creatinine clearance coefficient of −0.31714, and passed the modeled substudy checks across clock scenarios. The primary field in 052 is a fixed scope statement. Only 119 tests a multi-option primary decision here.

This sample shows a ceiling on these particular tasks. It leaves 197 tasks, repeatability, other harnesses and five domains untested in this comparison. A low effort setting on this host is a poor proxy for a small local model. A claim about the entire bank still needs independently specified configurations on the same frozen selection with repeat runs. Do not add a local run as a fourth row without disclosing differences in budget, tools, server and model.

## Audit trail

The [protocol](protocol.md), [lock](panel_lock.json) and [IDs](three.json) preceded authoring in a7a1856. Fresh sessions received the locked prompt with a directory restriction and short reply instruction. Access limits on a shared host were by instruction. The authoring exports were checked against the clean inputs. [First submissions](attempts) retain original scripts and gzip-compressed JSON. [Results](results.json) include SHA-256 digests of uncompressed files. A second pass through the manual suite agreed on scores, replay statuses, dimensions and gates. Both passes use the same scorer. They test reproducibility and do not independently validate every scientific reference.

After inspecting candidate code, use an isolated checkout of this report's version with the locked scorer and inputs. From the repository root run

```bash
PYTHONPATH=. OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python docs/calibration/local_pi/replay.py --execute-script
python docs/calibration/local_pi/historycheck.py
```

## Earlier evidence kept separate

The second command recomputes the historical matched rows from the archived JSON. These studies used different snapshots or configurations. The rows below cannot be combined with the current sample to calculate band scores.

| Earlier comparison | Low | Medium | High | Interpretation |
| --- | ---: | ---: | ---: | --- |
| [24 tasks across eight domains](../v3_batch_calibration.json) | 4.17 | 100 | 100 | Low delivered 3/24 and replayed 1/24. Both other profiles replayed 24/24. |
| [Exploratory NCA 026](../v3_exploratory_results.json) | 83.85 | 100 | 100 | Single study |
| [Exploratory D7 176](../v3_exploratory_results.json) | 91.46 | 100 | 100 | Single study |
| [PopPK 056](../modeled_validation.md) | 0 | 0 | 85 | Schema failure, omitted helper, optional-count penalty respectively |
| [QSP 082](../modeled_validation.md) | 0 | 100 | 100 | Low produced no JSON |
| [PBPK 179](../modeled_validation.md) | 0 | 0 | 100 | Low entry path error and medium helper omission. High replay retried after interruption. |

The [low-only follow-up](../v3_low_supplement.json) averaged 33.16 over 23 reassigned cases, with ten completed replays. It remains a separate cohort. The three historical modeling scores average 0 / 33.33 / 95. Helper handling and scope scoring changed later. These results mix operational failures and scientific errors. They cannot establish a stable medium versus high difference.

## Pi delivery checks

The [integration receipt](integration.json) covers a real Pi CLI using a scripted local server on Linux. The server directed Pi to read the prompt and execute each archived low-effort script. This tests tool execution, stopping after one task, offline progress, resuming the remaining two and grading. Only the three-case workflow was replayed through Pi. The other selections were exported without authoring. These checks provide no model-quality observations.

The [balanced 30](balanced30.json) selection excludes the three cases above and restricts the catalog to dev. Sort by SHA-256 of the UTF-8 string `42:<task_id>` in ascending order. In each reporting band take the first record per domain, requiring modeled substudies in hard D2, D3 and D7. Fill the two remaining places per band from the other records in hash order. The matrix validator checked the resulting band quotas, domain and model coverage. This engineering selection has no registered package comparison.

## Independent scientific spot checks

A separate raw-data calculation used numerical quadrature along the prescribed linear-up/log-down segments. For 007 the Cmax, AUClast and AUC0–24 geometric means were 3468.5631, 21506.4259 and 17815.5538. There were 23 reliable terminal profiles. For 119 a log-scale regression with subject and period effects yielded AUC ratio 1.96656 (90% CI 1.88671–2.04978) and Cmax ratio 1.25825 (1.20623–1.31251) among 24 pairs. For 052 a separate partial-regression check gave 208 observations, geometric mean AUC per mg 70.2081213 and adjusted log renal coefficient −0.31714071. This check covers the descriptive endpoint in 052. The full nonlinear model was checked through replay.

## Additional control, separate from the nine scores

From a clean export of 052 take the archived low-effort run.py under docs/calibration/local_pi/attempts/low/d2_tierc_052. In the descriptive AUC point list only, replace `0 if x.LLOQ_Flag_Raw else x.c` with `0 if x.LLOQ_Flag_Raw or x.t==0 else x.c`. Generate both outputs and replay with rubric 3. This resets four recorded nonzero predose values among 208 evaluable profiles without explanation. The geometric mean changed to 70.1963020 and the coefficient to −0.31722142. Both stayed inside the 1% relative tolerance. The score remained 100 without a hard gate. This tests provenance sensitivity, not a clinically material error. The plan permits an explicitly justified zero for an isolated dose. A future revision should record measured vs substituted anchors and justification by sample before considering any change in scoring. Do not tighten the global numerical tolerance to target this one example.
