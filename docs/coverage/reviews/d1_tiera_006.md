# 006 · Paired accumulation and repeat-dose NCA

## Checkpoint 1 · Design lock

Baseline [4114bcc](https://github.com/SlowMorningBear/pmx-ai-eval/tree/4114bcc9a9d6c0ce6ed2a47f27a835bb2307a91e). New contract `repeat_nca_v1`, jobs 01 and 02. Preserve the original 36-person single-occasion analysis, its four metrics and its source files. Add a second, independent synthetic oral cohort to the same task. Its question is whether measured 24-hour exposure differs between the seventh and first scheduled doses. Data quality A means clean source records. Prespecified missed administrations are explicit clinical events. Keep the existing reporting band for longitudinal comparison and review the band in calibration.

- The NCA author generates 36 new participants, seven daily scheduled doses of 100 mg, absolute study hours, and two ten-point sample grids at 0, 0.5, 1, 2, 4, 6, 8, 12, 16 and 24 h. Day 1 and day 7 start at hours 0 and 144. Record predose sampling order at ties. Vary internal sample times. Include two documented intervening omissions and an accurately recorded dose-6 timing shift. Preserve evaluable single intervals in those participants. Use no forced assay failures in the clean baseline.
- Simulate a fictional immediate-release linear one-compartment drug with first-order absorption. Use independent lognormal subject effects on apparent CL, volume and absorption, with median values 5 L/h, 85 L and 1.3/h. Superpose actual administered inputs only. Use a modest proportional assay error, positive LLOQ and an observed initial blank. Derive the seed from the version string before examining results. Review all 36 two-occasion curves. Check dimensional scaling, terminal half-life, peak timing and accumulation against the analytical model. Public oral comparators provide a broad scale check only. [Anchor table](../../calibration/small_molecule_anchors.csv)
- Start each observed interval at its index dose, use the pre-dose sample at time zero, and require an exact quantified 24-hour end before any next dose, at least one interior positive sample and no intervening administration. Use observed times and linear-up/log-down integration. An initial pre-exposure BLQ is zero. Day-7 carryover must be measured. Flag and bridge internal BLQ. Require all seven administrations and two positive evaluable intervals for pairing. Report the last actual dosing gap, day-7 predose, per-interval decisions and paired log ratio. No inference of steady state.
- Estimate the geometric mean ratio and paired log-scale Student 90% interval. Use exact memberships, counts, reason codes, record IDs and missingness. For numeric evidence use absolute 0.000001 and relative 0.000001 tolerances, with an independent comparison at or below these limits. Retain unrelated primary credit. Require exact paired membership before inference credit. A wrong denominator must fail the interval group. Test removal of the seventh administration, late boundary after redosing, missing carryover, internal BLQ and zero or one eligible pair.
- An independent analyst receives only the public protocol and synthetic course. Seal their calculation before exposing gold. Require a different integral implementation, independent cohort reconstruction and comparison of every numerical and categorical field. Publish differences, analytical checks, validation and reviewer limitations before merging the case.

## Resume

Start from this branch's latest commit. Check the checkpoint log in [phase 4 progress](../PHASE4.md). Implementation files should be staged outside the catalog until a complete task can be regenerated. Recheck the inventory, fields, scorer, revised-source control, clean replays and independent review before installing the revised case.

## Checkpoint 2 · First draw and independent analysis

Seed 15622418044579756504 from the first eight SHA-256 bytes of repeat_nca_v1. Regeneration reproduced both CSV hashes. There are 252 dose records (250 administered), 720 draws and 36 initial blanks. The independent analyst received the public files alone. [Sealed outputs and hashes](006/independent.SHA256) predate the reference implementation. The original wording about clock time was ambiguous. The delivered plan specifies absolute actual_h and occasion-relative nominal_h. The analyst had already used the correct clocks. No data or estimands changed.

Review of all 36 paired profiles on [linear](006_linear.png) and [log](006_log.png) axes showed variable carryover, occasional crossings (including RC025 after the day-6 omission) and the largest peak in RC011. The day-1 BLQ is omitted on log axes. Day-1 and day-7 median observed peaks were 1006 and 1388 ng/mL at median sampled peak times of 3.01 and 2.03 h. The median day-7 predose was 426 ng/mL. This clean cohort does not demonstrate internal BLQ handling or real-world source conflicts.

To reproduce the independent check from the repo root, run these commands. The historical plan is restored only in the temporary copy for hash verification. Preserve the signed-off inputs even if future reference versions change.

```sh
scratch=$(mktemp -d)
cp docs/coverage/reviews/006/{independent.py,independent.SHA256} "$scratch/"
python -c 'import sys; from synthetic_factory.repeat_course import Path, write_public; write_public(Path(sys.argv[1]))' "$scratch/public"
cp docs/coverage/reviews/006/plan_as_reviewed.md "$scratch/public/docs/repeat_plan.md"
(cd "$scratch" && python independent.py && sha256sum -c independent.SHA256)
```

Exact output hashes may depend on library and platform versions. Use the field comparison tests for numerical reproducibility across platforms. The optional plotting script requires matplotlib.

## Checkpoint 3 · Numerical review

The independent analysis in b04f8fa used grouped source tables, numerical quadrature of linear and exponential interpolants, and a Student interval. The standalone implementation uses CSV ledgers, analytical trapezoids with a logarithmic mean, and explicit t quantiles. Run `python -m unittest discover -s tests -p test_repeat_nca.py`. Keys, types, status, missingness and all other discrete fields agreed. Maximum absolute difference over 361 floating values was 7.28 × 10⁻¹² in this run.

| Input | Evidence rows | Eligible pairs | AUC ratio | Log SE | 90% interval |
| --- | ---: | ---: | ---: | ---: | --- |
| First draw | 143 | 34 | 1.338507278 | 0.024808234 | 1.283474111–1.395900172 |
| Withhold RC003 day 7 | 142 | 33 | 1.349245498 | 0.024208986 | 1.295035641–1.405724565 |

RC009 and RC025 retain both windows but fail adherence. The revised ledger tests response to corrected administration data with unchanged measured concentrations. It is a source correction exercise, not a new simulation of the concentrations after a withheld dose.

For the typical synthetic subject, elimination half-life is 11.78 h and the continuous first peak occurs at 2.49 h. Integrating the superposed noiseless curve for days 1, 7 and 100 reproduced the closed form to seven decimal places. The limiting exposure is 20,000 h·ng/mL per interval. The observed AUC per mg ranges from 103.23 to 356.79 h·ng/mL/mg across both days. The public oral examples provide scale context only. The compound and clearance are fictional, with no product equivalence or clinical validation implied. Independent review here means a separate agent implementation in the same environment. This leaves cross-platform, human clinical and fresh candidate checks open.

## Checkpoint 5 · Grading and source transfer

Independent agent review of 9fb5115 confirmed the four new arrays. The reviewer identified excessive coupling of dose history and inference credit. The final contract scores the subject ID, status and administered count exactly. A separate group checks the recorded trough and dose gap per person. The seven public tables feed nine scoring groups, including the original summary check.

| Control | Observed behavior |
| --- | --- |
| Reverse windows and round log ratios to seven decimal places | 100 points |
| Swap RC001 and RC009 membership with the correct total count | 86 points, no population or inference credit for the substudy |
| Change only one prior gap | 35/36 history rows pass, membership and inference retain credit |
| Change the denominator and duplicate a window | Zero inference credit and 71 matched windows |
| Reuse the same executable on a corrected source | The recalculating reference scores 100 on both inputs. A fixed-answer script scores 100 on baseline and below 86 on the revision. |

Reproduce with `python -m unittest discover -s tests -p 'test_repeat*.py' -v`. For a candidate use `python -m harness.catalog_transfer prepare --task d1_tiera_006 --out results/006` and provide only the baseline directory. Run `python -m harness.catalog_transfer grade --bundle results/006 --submission PATH --out results/006-grade.json --execute-script` with the frozen initial submission. Keep evaluator files inaccessible to the candidate. This public revision is a regression test. Its subject and modification are discoverable in the repository.

The original score distribution cannot be used for this revision. The first independent reference and the tests supply technical evidence only. No new model runs have been counted.

## Checkpoint 6 · Scope and disposition

The 006 bundle moved from `474c6f63e11bf04b5892609c07299ce7dd5aebfab8b9fcdef7d6cfcaf04fc7c5` to `e3281162ec4819dd2cf6065015c6f86abbea6e5ea15b146a80225a218c3247b5`. The original trial remains the primary work. This adds one separately graded oral substudy in the existing easy slot. Keep the band provisional until new performance data are available.

[Observed profile table](006/profiles.csv) · [Reproduction script](006/profile_summary.py). Between-person sample CVs on days 1 and 7 were 25.08% and 23.09% for Cmax, 42.17% and 47.12% for observed Tmax, and 20.32% and 25.63% for interval AUC. The day-7 predose CV was 47.83%. Among adherent pairs the sample SD of the within-person log AUC change was 0.14466. These two occasions differ in prior dosing, so this does not estimate replicate measurement error. One adjacent increase with both observed times at least eight hours after dose occurred in RC001 on day 7 (1357 to 1433 ng/mL). Retain both values. There is no adjudicated error.

| Review on 12 December 2026 | Evidence and disposition | Review role |
| --- | --- | --- |
| Source and population | b04f8fa, first draw and independent ledger. Two incomplete courses retain observed intervals. Pass for the defined cohort. | Codex author and independent analyst agent |
| Scientific computation | 76cf6a6, both derivations and analytical checks agree. Pass for the stated endpoints. | Independent analyst agent and Codex |
| Plausibility | 1aaa552, observed dose-normalized peaks and AUC within the existing broad unit checks. Accept for synthetic exercises only. Human domain review remains open. | Codex |
| Score construct | 9fb5115 reviewed independently, corrected in 1aaa552. Separate dose history and membership. Candidate discrimination is untested. | Independent review agent and Codex |
| Reproducibility | 1aaa552, deterministic second build and revised-dose replay. [Full reference receipt](../../calibration/v3_full_reference_report.json.gz). | Codex automated checks |

The independent implementation, visual inspection and checks are agent work. No external clinical sign-off, agency acceptance, cross-agent separation or evidence of steady state is claimed.
