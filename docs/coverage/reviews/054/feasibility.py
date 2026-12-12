"""Deterministic feasibility checks only. No candidate records or random draws."""
import json
import numpy as np
from scipy.integrate import quad_vec, trapezoid
from scipy.linalg import expm
from scipy.special import exprel, ndtr, roots_legendre

KA = 1.2
R = np.exp(-.25)


def advance(gut, central, k, h):
    shared = np.exp(-np.minimum(KA, k)*h)
    transfer = KA*h*shared*exprel(-np.abs(k-KA)*h)
    return gut*np.exp(-KA*h), central*np.exp(-k*h)+gut*transfer


def profile(volume, schedule, eta, matrix=False):
    state = 0.
    gut = central = 0.
    values = {}
    for day in range(1, 15):
        dose = 100.
        if schedule == "reduction" and day >= 8:
            dose = 65.
        if schedule == "hold" and day in (10, 11):
            dose = 0.
        cl = 8.5*np.exp(.45*state+eta)
        k = cl/volume
        gut += dose

        def at(t):
            if matrix:
                return expm(np.array([[-KA, 0.], [KA, -k]])*t) @ [gut, central]
            return advance(gut, central, k, t)

        if day in (1, 7, 11, 14):
            values[day] = at(22)[1]*1000/volume
            if not matrix and np.ndim(eta) == 0 and eta == 0:
                t = np.linspace(0., 24., 2401)
                y = at(t)[1]*1000/volume
                values[str(day)+"_summary"] = dict(cl=cl, half_life_h=np.log(2)/k, tmax=t[y.argmax()],
                                                    cmax=y.max(), auc=trapezoid(y,t))
        gut, central = at(24)
        state = R*state+(1-R)*dose/100
    return values


def feasibility():
    checks = {}
    residual = 0.
    for schedule in ("standard", "hold", "reduction"):
        points = profile(75., schedule, 0.)
        for eta in (-.64, 0., .64, np.log(75*KA/8.5)):
            dense = profile(75., schedule, eta, True)
            exact = profile(75., schedule, eta)
            residual = max(residual, *(abs(exact[k]-v) for k, v in dense.items()))

        def below(z):
            curves = profile(75., schedule, .32*z)
            return ndtr(np.log(20/np.array([curves[1], curves[7], curves[14]]))/.24)

        nodes, weights = roots_legendre(160)
        z = nodes*9
        fixed = below(z) @ (9*weights*np.exp(-.5*z*z)/np.sqrt(2*np.pi))
        adaptive, _ = quad_vec(lambda x: below(x)*np.exp(-.5*x*x)/np.sqrt(2*np.pi), -9, 9,
                               epsabs=1e-10, epsrel=1e-10)
        assert abs(adaptive-fixed).max() < 1e-7
        checks[schedule] = dict(typical=points, blq_at_22h_by_day=dict(zip((1,7,14), fixed)),
                                max_blq_diff=max(abs(adaptive-fixed)))
    assert residual < 1e-8
    checks["max_abs_state_check_ng_ml"] = residual
    return checks


if __name__ == "__main__":
    print(json.dumps(feasibility(), indent=2, allow_nan=False))
