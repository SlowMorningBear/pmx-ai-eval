"""Repeated oral PK. Public analysis without access to validation assays."""
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import exprel, log_ndtr, logsumexp, ndtr, roots_legendre


def rp_sources(root):
    p, d, s, edits = [pd.read_csv(root/"data/repeat_pk"/(k+".csv")) for k in
                       ("participants", "administrations", "samples", "corrections")]
    if p.subject.duplicated().any() or pd.concat([s.record, d.record]).duplicated().any():
        raise ValueError("Repeated key")
    p = p.set_index("subject").sort_index()
    d, s = (t.set_index("record").sort_index() for t in (d, s))
    if set(d.subject) != set(p.index) or set(s.subject) != set(p.index):
        raise ValueError("Unmatched participant")
    edits = edits[edits.authorized == "Y"].sort_values("date")
    if edits.duplicated(["record", "field", "date"]).any():
        raise ValueError("Unresolved revision tie")
    revisions = {}
    for row in edits.itertuples():
        table = d if row.record in d.index else s
        allowed = ("amount_mg", "clock_h") if table is d else ("disposition", "clock_h")
        if row.field not in allowed or table.at[row.record, "subject"] != row.subject:
            raise ValueError("Unlinked revision")
        table.at[row.record, row.field] = row.value if row.field == "disposition" else float(row.value)
        revisions[row.record] = row.date
    d = d.sort_values(["subject", "day"])
    if (not np.array_equal(d.day.values, np.tile(np.arange(1, 15), len(p))) or
            not d.groupby("subject").size().eq(14).all()):
        raise ValueError("Incomplete daily event keys")
    resolved = (d.status.isin(["OBSERVED", "HOLD", "REPORTED"]) &
                d.status.eq("HOLD").eq(d.amount_mg.eq(0)) & d.amount_mg.between(0, 200) &
                (d.clock_h-24*(d.day-1)).between(0, .5))
    cutoff = d[~resolved].groupby("subject").day.min()
    d.loc[~resolved, "status"] = "UNRESOLVED"
    s = s.join(d.set_index(["subject", "day"]).clock_h.rename("dose_clock"), on=["subject", "day"])
    s["partition"] = s.subject.map(p.partition)
    masked = s.partition == "validation"
    affected = s.day.ge(s.subject.map(cutoff))
    history = ~masked & ~affected & s.subject.isin(cutoff.index)
    if (not (affected | (s.clock_h.gt(s.dose_clock) & s.clock_h.lt(24*s.day))).all() or
            not s.disposition.isin(["RETAIN", "REJECT"]).all() or
            not s.partition.isin(["calibration", "validation"]).all() or
            not s.lloq.gt(0).all() or not s.blq.isna().equals(masked) or
            not s.ng_ml.isna().equals(masked | s.blq.eq(1)) or
            not s.blq[~masked].isin([0, 1]).all() or
            (s.ng_ml < s.lloq).any()):
        raise ValueError("Invalid sample, masking or assay support")
    doses = [dict(record=r.Index, subject=r.subject, day=int(r.day),
                  clock_h=r.clock_h if np.isfinite(r.clock_h) else None,
                  amount_mg=float(r.amount_mg) if np.isfinite(r.amount_mg) else None,
                  status=r.status, revision=revisions.get(r.Index)) for r in d.itertuples()]
    s["action"] = np.select([s.disposition.eq("REJECT"), affected, history, masked, s.blq.eq(1)],
                            ["REJECT", "UNRESOLVED", "HISTORY_ONLY", "FORECAST", "CENSORED"],
                            default="QUANTIFIED")
    samples = [dict(record=r.Index, subject=r.subject, partition=r.partition,
                    elapsed_h=None if affected.at[r.Index] else r.clock_h-r.dose_clock,
                    revision=revisions.get(r.Index), action=r.action) for r in s.itertuples()]
    use = s[s.action.isin(["FORECAST", "CENSORED", "QUANTIFIED"])]
    # Only earlier validation windows can remain for an unresolved participant.
    # Mask the unused suffix to keep vectorized propagation finite.
    d.loc[~resolved, "amount_mg"] = 0.
    d.loc[~resolved, "clock_h"] = 24*(d.day[~resolved]-1)
    return (p, d, use), dict(rp_doses=doses, rp_samples=samples)


class RPPanel:
    """Aligned subjects, dose events and retained records for one partition."""
    def __init__(self, data, part, omit=False):
        people, doses, samples = data
        self.people = p = people[(people.partition == part) & people.index.isin(samples.subject)]
        d = doses[doses.subject.isin(p.index)]
        self.samples = s = samples[samples.partition == part].sort_values(["day", "record"])
        self.index = p.index.get_indexer(s.subject)
        self.scale = ((p.weight_kg.values/70)**.75*(p.crcl_ml_min.values/90)**.25)[:, None]
        self.v = (75*p.weight_kg.values/70)[:, None]
        amounts = d.amount_mg.mask(d.status.eq("REPORTED") & omit, 0)
        self.days = []
        drive = np.zeros_like(self.v)
        decay = np.exp(-.25)
        for day in range(1, 15):
            mg = amounts.values[day-1::14, None]
            start = d.clock_h.values[day-1::14, None]-24*(day-1)
            mask = s.day.values == day
            self.days.append((mg, start, drive, self.index[mask], s.clock_h.values[mask, None]-24*(day-1)))
            drive = decay*drive+(1-decay)*mg/100

    def log_curve(self, model, c, b, eta):
        # Linear superposition. Existing states age for the full day under
        # today's elimination rate. New input ages only from actual dose time.
        ka = 1.2
        gut = central = np.zeros_like(self.v)
        k0 = c*self.scale/self.v*np.exp(eta)
        values = []
        for dose, start, drive, ids, time in self.days:
            k = k0*np.exp(b*drive) if model == "clearance" else k0
            mg = dose*np.exp(-b*drive) if model == "input" else dose

            def transfer(rate, t):
                return ka*t*np.exp(-np.minimum(ka, rate)*t)*exprel(-np.abs(ka-rate)*t)

            if len(ids):
                rate = k[ids]
                amount = (central[ids]*np.exp(-rate*time) + gut[ids]*transfer(rate, time)
                          + mg[ids]*transfer(rate, time-start[ids]))
                values.append(np.log(amount*1000/self.v[ids]))
            central = central*np.exp(-24*k) + gut*transfer(k, 24) + mg*transfer(k, 24-start)
            gut = gut*np.exp(-24*ka)+mg*np.exp(-ka*(24-start))
        return np.vstack(values)


def rp_nodes(n):
    x, w = roots_legendre(n)
    z = x*9
    return z, w*9*np.exp(-.5*z*z)/np.sqrt(2*np.pi)


def rp_joint(panel, curves, sigma, nodes, assays):
    z, w = nodes
    if not assays.index.equals(panel.samples.index):
        raise ValueError("Incorrect specimen order")
    below = assays.blq.values == 1
    value = np.log(np.where(below, panel.samples.lloq.values, assays.ng_ml.values))
    standardized = (value[:, None]-curves)/sigma
    ll = -.5*standardized**2-np.log(sigma*np.sqrt(2*np.pi))
    ll[below] = log_ndtr(standardized[below])
    density = np.tile(np.log(w), (len(panel.people), 1))
    np.add.at(density, panel.index, ll)
    total = logsumexp(density, axis=1)
    return total, (np.exp(density-total[:, None])*z).sum(axis=1)


def rp_fit(panel, model):
    changing = model != "constant"
    nodes = rp_nodes(320)
    limits = [np.log([2, 25]), np.log([.05, 1]), np.log([.05, 1])]
    if changing:
        limits.append((-.8, 1.2))

    def evaluate(x, rule=nodes):
        c, omega, sigma = np.exp(x[:3])
        curves = panel.log_curve(model, c, x[3] if changing else 0., rule[0]*omega)
        return rp_joint(panel, curves, sigma, rule, panel.samples)

    def objective(x):
        return -float(evaluate(x)[0].sum())

    answers = []
    for c, omega, sigma, b in ((6, .25, .2, .15), (12, .45, .35, .6)):
        x0 = np.r_[np.log([c, omega, sigma]), b][:len(limits)]
        result = minimize(objective, x0, method="L-BFGS-B", bounds=limits,
                          options=dict(ftol=1e-12, maxls=40, gtol=1e-6))
        if result.success and all(lo < p < hi for p, (lo, hi) in zip(result.x, limits)):
            answers.append(result)
    fields = "c omega sigma b loglik aic se_log_c se_log_omega se_log_sigma se_b shrinkage"
    row = dict(model=model, status="FIT_FAILED", converged=len(answers), **dict.fromkeys(fields.split()))
    if len(answers) < 2 or abs(answers[0].fun-answers[1].fun) > .001:
        return row, []
    x = min(answers, key=lambda fit: fit.fun).x
    h = 1e-4
    steps = h*np.eye(len(x))
    info = np.array([[(objective(x+i+j)-objective(x+i-j)-objective(x-i+j)+objective(x-i-j))/(4*h*h)
                      for j in steps] for i in steps])
    if np.linalg.eigvalsh(info).min() <= 0 or np.linalg.cond(info) >= 1e8:
        row["status"] = "INFORMATION_FAILED"
        return row, []
    ll, means = evaluate(x)
    if np.max(abs(ll-evaluate(x, rp_nodes(640))[0])) > .0001:
        row["status"] = "INTEGRATION_FAILED"
        return row, []
    se = np.sqrt(np.diag(np.linalg.inv(info)))
    c, omega, sigma = np.exp(x[:3])
    row.update(status="OK", c=c, omega=omega, sigma=sigma, b=x[3] if changing else None,
               loglik=ll.sum(), aic=2*(len(x)-ll.sum()), se_log_c=se[0], se_log_omega=se[1],
               se_log_sigma=se[2], se_b=se[3] if changing else None,
               shrinkage=1-means.std(ddof=1))
    subjects = [dict(model=model, subject=key, loglik=value, post_eta=eta)
                for key, value, eta in zip(panel.people.index, ll, omega*means)]
    return row, subjects


def rp_choice(rows):
    fits = {row["model"]: row["aic"] for row in rows if row["status"] == "OK"}
    selected = "NONE"
    if fits:
        best = min(fits.values())
        if fits.get("constant", np.inf) <= best+2:
            selected = "constant"
        else:
            selected = "clearance" if fits.get("clearance", np.inf) <= best+1e-6 else "input"
    return dict(selected=selected, scope="CONDITIONAL" if len(fits) == 3 else "EXPLORATORY",
                mechanism="UNRESOLVED" if len(fits) < 3 or abs(fits["clearance"]-fits["input"]) <= 6
                else "NOT_ESTABLISHED", input_equivalence="F_OR_FRACTION_SWALLOWED")


def rp_predict(panel, fit, label):
    z, w = rp_nodes(240)
    means = panel.log_curve(fit["model"], fit["c"], fit["b"], z*fit["omega"])
    sd = fit["sigma"]

    def cdf(x):
        return (ndtr((x[:, None]-means)/sd)*w).sum(axis=1)

    def quantile(q):
        lo, hi = means.min(axis=1)-5*sd, means.max(axis=1)+5*sd
        for _ in range(44):
            mid = (lo+hi)/2
            left = cdf(mid) < q
            lo, hi = np.where(left, mid, lo), np.where(left, hi, mid)
        return np.exp((lo+hi)/2)

    prob = cdf(np.log(panel.samples.lloq.values))
    return [dict(record=key, model=label, lower=a, median=b, upper=c, p_blq=p)
            for key, a, b, c, p in zip(panel.samples.index, quantile(.05), quantile(.5), quantile(.95), prob)]


def rp_forecasts(data, fits, choice):
    primary = RPPanel(data, "validation")
    forecasts = []
    for row in fits:
        if row["status"] != "OK":
            continue
        forecasts.extend(rp_predict(primary, row, row["model"]))
        if row["model"] == choice["selected"]:
            forecasts.extend(rp_predict(RPPanel(data, "validation", omit=True), row, "omit"))
    return forecasts


def rp_evidence(root):
    data, evidence = rp_sources(root)
    panel = RPPanel(data, "calibration")
    fits, subjects = [], []
    for model in ("constant", "clearance", "input"):
        row, results = rp_fit(panel, model)
        fits.append(row)
        subjects.extend(results)
    choice = rp_choice(fits)
    evidence.update(rp_fit=fits, rp_subject=subjects, rp_choice=[choice],
                    rp_forecast=rp_forecasts(data, fits, choice))
    return evidence
