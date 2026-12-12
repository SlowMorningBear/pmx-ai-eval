"""174. Exact Gaussian posterior reduction with one optional censored draw."""

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.special import log_ndtr


def _diag_data(frame):
    ids, index = np.unique(frame.subject, return_inverse=True)
    t = frame.actual_h.to_numpy()
    offset = np.log(frame.actual_mg.to_numpy()*1.2/1.08*(np.exp(-.12*t)-np.exp(-1.2*t)))
    late = frame.nominal_h.to_numpy() >= 12
    cens = frame.blq.to_numpy().astype(bool)
    y = np.log(np.where(cens, frame.lloq, frame.concentration)) - offset
    ci = index[cens]
    if len(np.unique(ci)) != len(ci):
        raise ValueError("Multiple censored samples per subject require a different integral")

    def evaluate(x, posterior=False):
        theta = x[0]
        omega, early = np.exp(x[1:3])
        sd = np.where(late, np.exp(x[-1]), early)
        d = y-theta
        weights = (~cens)/sd**2
        precision = omega**-2 + np.bincount(index, weights)
        mean = np.bincount(index, weights*d)/precision
        # Marginal log density of quantified measurements, including determinants.
        ll = -.5*(np.log(2*np.pi*sd[~cens]**2).sum() + np.log(omega**2*precision).sum()
                  + weights @ (d*d) - precision @ (mean*mean))
        predictive_sd = np.sqrt(sd[cens]**2 + 1/precision[ci])
        z = (d[cens]-mean[ci])/predictive_sd
        lp = log_ndtr(z)
        if not posterior:
            return -float(ll + lp.sum())
        mills = np.exp(-.5*z*z-.5*np.log(2*np.pi)-lp)
        mean[ci] -= mills/(precision[ci]*predictive_sd)
        residual = d/np.hypot(omega, sd)
        residual[cens] = np.nan
        return mean, np.exp(offset+theta), sd, residual

    return len(ids), evaluate


def _diag_fit(fun, split):
    bounds = [(0., 5.)] + [(np.log(.02), np.log(2.))]*(2+split)
    answers = []
    for theta, omega, sd in [(2, .2, .2), (3, .55, .35)]:
        x0 = np.r_[theta, np.log([omega]+[sd]*(1+split))]
        fit = minimize(fun, x0, bounds=bounds, method="L-BFGS-B", jac="3-point",
                       options={"ftol": 1e-13, "gtol": 1e-7, "maxls": 50})
        if fit.success and all(lo < p < hi for p, (lo, hi) in zip(fit.x, bounds)):
            answers.append(fit)
    if len(answers) != 2 or abs(answers[0].fun-answers[1].fun) > .0001:
        return len(answers), None
    best = min(answers, key=lambda a: a.fun)
    x = best.x
    h = 1e-4
    steps = np.eye(len(x))*h
    info = np.array([[(fun(x+i+j)-fun(x+i-j)-fun(x-i+j)+fun(x-i-j))/(4*h*h)
                      for j in steps] for i in steps])
    eigen = np.linalg.eigvalsh((info+info.T)/2)
    if eigen[0] <= 0 or eigen[-1]/eigen[0] >= 1e8:
        return 2, None
    return 2, (x, best.fun, eigen[-1]/eigen[0], np.sqrt(np.linalg.inv(info)[0, 0]))


def _diag_vpc(frame, pred, omega, sd, labels):
    first = frame.assign(pred=pred, sd=sd).query("replicate == 1")
    first = first.sort_values(["subject", "nominal_h"])
    n = first.subject.nunique()
    bins = sorted(first.nominal_h.unique())
    rng = np.random.default_rng(17403)
    effects = rng.standard_normal((400, n))*omega
    errors = rng.standard_normal((400, n, len(bins)))
    for j, hour in enumerate(bins):
        block = first[first.nominal_h == hour]
        if block.subject.nunique() != n or len(block) != n:
            raise ValueError("Incomplete replicate grid")
        p = block.pred.to_numpy()
        target = np.median(p)
        samples = p*np.exp(effects + errors[:, :, j]*block.sd.to_numpy())
        below = samples < block.lloq.to_numpy()
        ok = (~below).sum(axis=1) >= 20
        lo, hi = np.quantile(below.sum(axis=1), [.05, .95])
        row = dict(**labels, nominal_h=float(hour), target=target, n=n,
                   blq=int(block.blq.sum()), blq_lo=lo, blq_hi=hi, supported=int(ok.sum()))
        corrected = np.where(below, np.nan, samples*target/p)
        observed = block.concentration.to_numpy()*target/p
        levels = [.1, .5, .9]
        q = np.nanquantile(observed, levels) if n-row["blq"] >= 20 else [None]*3
        bands = (np.quantile(np.nanquantile(corrected[ok], levels, axis=1), [.05, .95], axis=1)
                 if ok.sum() >= 380 else [[None]*3]*2)
        for i, field in enumerate(("q10", "q50", "q90")):
            row.update({field: q[i], field+"_lo": bands[0][i], field+"_hi": bands[1][i]})
        yield row


def diagnostic_evidence(workspace):
    data = pd.read_csv(workspace / "data/diagnostic/samples.csv")
    if (data.sample_id.duplicated().any() or data.groupby("subject").partition.nunique().max() != 1
            or not data.blq.eq(1).equals(data.concentration.isna())):
        raise ValueError("Check diagnostic identity, split and censoring")
    result = {f"diag_{k}": [] for k in ("support", "fit", "choice", "residual", "vpc")}
    for panel, group in data.groupby("panel"):
        train = group[group.partition == "calibration"].sort_values("sample_id")
        valid = group[group.partition == "validation"].sort_values("sample_id")
        for part, frame in (("calibration", train), ("validation", valid)):
            result["diag_support"].append(dict(panel=panel, partition=part, subjects=frame.subject.nunique(),
                samples=len(frame), blq=int(frame.blq.sum()), late=int((frame.nominal_h >= 12).sum()),
                reduced=frame[frame.actual_mg < frame.assigned_mg].subject.nunique()))
        _, objective = _diag_data(train)
        n, test = _diag_data(valid)
        fits = {}
        for model in ("common", "split"):
            labels = dict(panel=panel, model=model)
            fields = "theta omega sigma_early sigma_late v_f cl_f loglik aic condition se_theta shrinkage validation_nll"
            row = dict(**labels, status="NO_LATE_SUPPORT", converged=0, **dict.fromkeys(fields.split()))
            result["diag_fit"].append(row)
            if model == "split" and train.nominal_h.min() >= 12:
                row["status"] = "NO_EARLY_SUPPORT"
                continue
            if model == "split" and train.nominal_h.max() < 12:
                continue
            row["converged"], fit = _diag_fit(objective, model == "split")
            if fit is None:
                row["status"] = "FIT_FAILED"
                continue
            x, nll, condition, se = fit
            means, pred, sd, residual = objective(x, posterior=True)
            omega = np.exp(x[1])
            volume = 1000*np.exp(-x[0])
            row.update(status="OK", theta=x[0], omega=omega, sigma_early=np.exp(x[2]), sigma_late=np.exp(x[-1]),
                       v_f=volume, cl_f=.12*volume, loglik=-nll, aic=2*(len(x)+nll), condition=condition,
                       se_theta=se, shrinkage=1-means.std(ddof=1)/omega, validation_nll=test(x)/n)
            fits[model] = row
            for key, t, p, r in zip(train.sample_id, train.actual_h, pred, residual):
                result["diag_residual"].append(dict(**labels, sample_id=key, actual_h=t, pred=p,
                                                    residual=None if np.isnan(r) else r))
            result["diag_vpc"].extend(_diag_vpc(train, pred, omega, sd, labels))
        choice = dict(panel=panel, selected=next(iter(fits), "NONE"), delta_aic=None, validation_gain=None)
        if len(fits) == 2:
            delta = fits["common"]["aic"]-fits["split"]["aic"]
            choice.update(selected="split" if delta > 6 else "common", delta_aic=delta,
                          validation_gain=fits["common"]["validation_nll"]-fits["split"]["validation_nll"])
        result["diag_choice"].append(choice)
    return result
