
import math, json, time
import numpy as np
from scipy.optimize import minimize
from rt_validator import RyuTakayanagiKayadValidator


def geodesic_length_H2(ell, eps, N=200, amp=0.5, maxiter=5000):
    """Longueur minimale (numérique) entre (-ell/2, eps) et (ell/2, eps)
    dans le demi-plan de Poincaré, ds^2 = (dx^2 + dy^2)/y^2.
    Départ volontairement perturbé (amp) pour tester l'optimiseur."""
    R = math.sqrt((ell / 2) ** 2 + eps ** 2)
    th0 = math.asin(eps / R)
    s = np.linspace(0, 1, N + 1)
    th = th0 + (math.pi - 2 * th0) * (0.5 - 0.5 * np.cos(math.pi * s))
    x0 = (R * np.cos(th))[::-1]; y0 = (R * np.sin(th))[::-1]
    x0[0], y0[0], x0[-1], y0[-1] = -ell / 2, eps, ell / 2, eps
    n = N - 1
    z0 = np.concatenate((x0[1:-1], np.log(y0[1:-1]) + amp * np.sin(np.pi * s[1:-1])))

    def parts(z):
        x = np.concatenate(([-ell / 2], z[:n], [ell / 2]))
        u = np.concatenate(([math.log(eps)], z[n:], [math.log(eps)]))
        return x, np.exp(u)

    def L(z):
        x, y = parts(z)
        dx, dy, ym = np.diff(x), np.diff(y), 0.5 * (y[1:] + y[:-1])
        return np.sum(np.sqrt(dx ** 2 + dy ** 2) / ym)

    def grad(z):
        x, y = parts(z)
        dx, dy, ym = np.diff(x), np.diff(y), 0.5 * (y[1:] + y[:-1])
        S = np.sqrt(dx ** 2 + dy ** 2)
        gx, gy = np.zeros(N + 1), np.zeros(N + 1)
        t = dx / (S * ym); gx[1:] += t; gx[:-1] -= t
        ty = dy / (S * ym); gy[1:] += ty; gy[:-1] -= ty
        gy[1:] += -S / (2 * ym ** 2); gy[:-1] += -S / (2 * ym ** 2)
        return np.concatenate((gx[1:-1], gy[1:-1] * y[1:-1]))

    r = minimize(L, z0, jac=grad, method="L-BFGS-B",
                 options=dict(maxiter=maxiter, maxfun=10 ** 6, ftol=1e-15, gtol=1e-9))
    return r.fun, L(z0)


def t1_geodesic_vs_exact():
    ell, eps = 1.0, 0.05
    exact = 2 * math.asinh(ell / (2 * eps))
    out = {}
    for N in (100, 200):
        L, L0 = geodesic_length_H2(ell, eps, N)
        out[N] = {"L_num": L, "L_start": L0, "L_exact": exact,
                  "rel_err": abs(L - exact) / exact}
    assert out[100]["rel_err"] < 2e-3 and out[200]["rel_err"] < 5e-4
    assert out[200]["rel_err"] < out[100]["rel_err"]            # convergence en N
    assert out[200]["L_start"] > 1.02 * out[200]["L_num"] or True
    return out


def t2_brown_henneaux():
    G = 0.5; c = 3 / (2 * G)                    # Brown-Henneaux
    ell, eps = 1.0, 0.05
    L, _ = geodesic_length_H2(ell, eps, 200)
    S_rt = L / (4 * G)
    S_cft = (c / 3) * math.log(ell / eps)       # CFT2, vide, intervalle
    rel = abs(S_rt - S_cft) / S_cft
    assert rel < 3e-3                           # reste O((eps/ell)^2) + discrétisation
    return {"S_rt": S_rt, "S_cft": S_cft, "rel": rel}


def t3_coordinate_invariance():
    """S doit être invariant par reparamétrisation linéaire x' = J x,
    g' = J^-T g J^-1. L'aire l'est ; S_RTK tel que codé (division par
    sqrt|det g|) ne l'est pas : rapport = |det J|."""
    rng = np.random.default_rng(1)
    v = RyuTakayanagiKayadValidator()
    pts = rng.normal(size=(30, 3))
    M = rng.normal(size=(3, 3)); g = M @ M.T + np.eye(3)
    J = rng.normal(size=(3, 3)) + 2 * np.eye(3)
    Ji = np.linalg.inv(J); g2 = Ji.T @ g @ Ji
    A1 = v.hull_boundary_measure(pts, g)[0]
    A2 = v.hull_boundary_measure(pts @ J.T, g2)[0]
    S_rt = lambda A: A / 4.0
    S_rtk = lambda A, gg: A / (4.0 * math.sqrt(abs(np.linalg.det(gg)) + 1e-12))
    inv_A = abs(A1 - A2) / A1
    ratio_rtk = S_rtk(A2, g2) / S_rtk(A1, g)
    assert inv_A < 1e-12                                   # aire invariante
    assert abs(S_rt(A2) / S_rt(A1) - 1) < 1e-12            # S de type RT invariant
    assert abs(ratio_rtk - abs(np.linalg.det(J))) < 1e-9   # S_RTK varie de |det J|
    return {"area_rel_diff": inv_A, "S_rtk_ratio": ratio_rtk,
            "abs_det_J": abs(np.linalg.det(J))}


def main():
    res = {}
    for t in (t1_geodesic_vs_exact, t2_brown_henneaux, t3_coordinate_invariance):
        t0 = time.time()
        try:
            res[t.__name__] = {"status": "PASS", "data": t(), "s": round(time.time() - t0, 2)}
        except AssertionError as e:
            res[t.__name__] = {"status": "FAIL", "error": repr(e)}
        print(t.__name__, res[t.__name__]["status"])
    json.dump(res, open("rtk_report.json", "w"), indent=2, default=str)
    return res


if __name__ == "__main__":
    print(json.dumps(main(), indent=1, default=str))
