"""Evidence for the two prespecified, synthetic decision studies."""
import math
from scipy.stats import beta


def equality_factor(ratio, missing_fraction_sum):
    if ratio == 1:
        return 1.
    if not missing_fraction_sum:
        return None
    return math.exp(abs(math.log(ratio)) / missing_fraction_sum)


def critical_hits(n, target, confidence):
    """First integer whose two-sided exact interval clears the threshold."""
    if not n:
        return None
    q = (1 - confidence) / 2
    if beta.ppf(q, n, 1) < target:
        return None
    lo, hi = 1, n
    while lo < hi:
        mid = (lo + hi) // 2
        if beta.ppf(q, mid, n-mid+1) >= target:
            hi = mid
        else:
            lo = mid+1
    return lo


def decision_evidence(evidence, plan):
    claims = []
    if plan["domain"] == "D4":
        for r in evidence["renal_missingness_bounds"]:
            total, ref = r["dosed_subjects"], r["reference_dosed_subjects"]
            m, mr = r["missing_auc_subjects"], r["reference_missing_auc_subjects"]
            low, high = r["ratio_lower"], r["ratio_upper"]
            # The two extremes are symmetric about log(R). Reconstruct R before display rounding.
            ratio = math.sqrt(low * high)
            name = r["stratum"]
            claims.append(dict(source="renal_missingness_bounds."+name, population=name,
                               n=total-m, total=total, reference_n=ref-mr, reference_total=ref,
                               estimate=ratio, lower=low, upper=high, unit="ratio",
                               uncertainty="MISSINGNESS_RANGE",
                               equality_factor=equality_factor(ratio, m/total+mr/ref)))
        severe, = [r for r in evidence["renal_missingness_bounds"] if r["stratum"] == "SEVERE"]
        scope = dict(source="renal_missingness_bounds.SEVERE", direction=severe["direction_stability"],
                     inference="OBSERVED_ONLY", dose_advice="NO_CLINICAL_TARGET")
    else:
        cfg = plan["scenario"]
        q = (1-cfg["confidence_level"]) / 2
        for r in evidence["scenario_dose_support"]:
            mg = int(r["dose_level"])
            n, k = r["eligible_subjects"], r["observed_attainers"]
            need = critical_hits(n, cfg["minimum_attainment"], cfg["confidence_level"])
            low = 100*beta.ppf(q, k, n-k+1) if k else 0.
            high = 100*beta.ppf(1-q, k+1, n-k) if n > k else 100.
            claims.append(dict(source=f"scenario_dose_support.{mg}", population=f"{mg}mg",
                               n=n, total=r["assigned_subjects"], hits=k,
                               estimate=100*k/n if n else None, unit="%",
                               lower=low if n else None, upper=high if n else None,
                               uncertainty="EXACT_95" if n else "NO_ELIGIBLE",
                               minimum_hits=need, additional_hits=max(0, need-k) if need is not None else None))
        support, = evidence["trial_support"]
        p, = [r for r in evidence["trial_exposure"] if r["mg"] == 150]
        direct = any(r["meets_attainment_criterion"] for r in evidence["scenario_dose_support"])
        scope = dict(source="trial_exposure.150", population="150mg", unit="ng*h/mL",
                     projection="CONDITIONAL_MEAN_ONLY" if support["bridge_support"] else "WITHHOLD",
                     donors=p["count"] or 0, mean_auc=p["mean_auc"], inference="NO_EFFICACY_VERDICT",
                     direct_supported=direct, selection_supported=support["selection_supported"])
    return {"decision_claims": claims, "decision_scope": [scope]}


def decision_memo(evidence):
    scope, = evidence["decision_scope"]
    claims = {r["population"]: r for r in evidence["decision_claims"]}
    if "SEVERE" in claims:
        r = claims["SEVERE"]
        conclusion = ("includes equality" if r["lower"] <= 1 <= r["upper"]
                      else "stays above equality" if r["lower"] > 1 else "stays below equality")
        tipping = ("No finite multiplier can reach equality." if r["equality_factor"] is None else
                   f"Equality becomes possible at a factor of {r['equality_factor']:.4f}.")
        alternative = ("Selective missingness could alter the comparison." if
                       r["n"]<r["total"] or r["reference_n"]<r["reference_total"] else
                       "Other baseline differences could alter the comparison.")
        return (f"Period 1 severe renal impairment versus normal renal function showed an observed 24-hour AUC per mg "
                f"ratio of {r['estimate']:.4f} ({r['n']}/{r['total']} severe evaluable). "
                f"The factor-two missingness range {r['lower']:.4f} to {r['upper']:.4f} {conclusion}. "
                f"{tipping} {alternative} No clinical target was specified, "
                "so these observations cannot justify a dose adjustment.")
    r = claims["100mg"]
    exposure = (f"A conditional 150 mg projection gives mean AUC {scope['mean_auc']:.2f} ng*h/mL."
                if scope["mean_auc"] is not None else
                "Failed bridge validation precludes the 150 mg projection.")
    selection = ("The hypothetical selection simulation is supported." if scope["selection_supported"]
                 else "Withhold simulated trial selection.")
    history = ("A historical dose qualifies." if scope["direct_supported"] else "No historical dose qualifies.")
    if r["n"]:
        description = ("falls below" if r["lower"]<90 else "meets or exceeds")
        observed = (f"At 100 mg {r['hits']}/{r['n']} reached target. "
                    f"The exact 95% lower limit {r['lower']:.2f}% {description} 90%.")
        if r["additional_hits"] is None:
            shortfall = "Even all successes at fixed n cannot qualify."
        elif r["additional_hits"] == 0:
            shortfall = "No additional successes are needed at fixed n."
        else:
            shortfall = f"At fixed n, {r['additional_hits']} more successes would be needed."
    else:
        observed = "No eligible 100 mg participants were observed."
        shortfall = "The fixed-n shortfall is undefined."
    other = claims["150mg"]
    direct = (f"At 150 mg {other['hits']}/{other['n']} reached target." if other["n"]
              else "At 150 mg there are no eligible direct observations.")
    return (f"{history} {observed} {shortfall} {direct} {exposure} {selection} "
            "Lack of direct support could reflect limited data and cannot establish ineffectiveness.")
