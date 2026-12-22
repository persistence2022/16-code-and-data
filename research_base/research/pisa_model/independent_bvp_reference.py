from pathlib import Path
import sys, csv, json
ROOT = Path(__file__).resolve().parent
import numpy as np
from scipy.integrate import solve_bvp

def curve(x, xu, k, n, yu):
    x = np.asarray(x)
    u = np.abs(x)
    s = np.sign(x)
    if n == 0:
        return s * np.minimum(k * u, yu)
    aa = 1 - 2 * n
    b = 2 * n * u / xu - (1 - n) * (1 + u * k / yu)
    c = (1 - n) * u * k / yu - n * (u / xu) ** 2
    q = 2 * c / (-b + np.sqrt(np.maximum(0, b * b - 4 * aa * c)))
    return s * np.where(u >= xu, yu, q * yu)

def solve_case(L, targets):
    D = 10.0
    t = 0.091
    E = 200000000000.0
    nu = 0.3
    kappa = 0.5
    Dr = 0.75
    h = 50.0
    ref = 10000000.0
    EI = E * np.pi * D ** 3 * t / 8
    GA = E / (2 * (1 + nu)) * np.pi * D * t * kappa
    e = 0.629

    def soil(z):
        sig = 10090 * z
        G = 875 * 101300 / (0.3 + 0.7 * e ** 2) * np.sqrt(0.6 * sig / 101300)
        return (sig, G)

    def reactions(z, w, theta):
        sig, G = soil(z)
        safe = np.where(sig > 0, sig, 1)
        v = w * G / (D * safe)
        th = theta * G / safe
        p = sig * D * curve(v, 146.1 - 92.11 * Dr, 8.731 - 0.6982 * Dr - 0.9178 * z / D, 0.917 + 0.06193 * Dr, 0.3667 + 25.89 * Dr + (0.3375 - 8.9 * Dr) * z / L)
        mu = 0.2605 + (-0.1989 + 0.2019 * Dr) * z / L
        m = np.abs(p) * D * np.sign(th) * np.minimum(17 * np.abs(th), mu)
        return (p, m)

    def toe(w, theta):
        sig, G = soil(L)
        r = L / D
        hb = sig * D ** 2 * curve(w * G / (D * sig), 0.515 + 2.883 * Dr + (0.1695 - 0.7018 * Dr) * r, 6.505 - 2.985 * Dr + (-0.007969 - 0.4299 * Dr) * r, 0.09978 + 0.7974 * Dr + (0.004994 - 0.07005 * Dr) * r, 0.09952 + 0.7996 * Dr + (0.03988 - 0.1606 * Dr) * r)
        mb = sig * D ** 3 * curve(theta * G / sig, 44.89, 0.3515, 0.3 + 0.4986 * Dr, 0.09981 + 0.371 * Dr + (0.01998 - 0.09041 * Dr) * r)
        return (hb, mb)

    def ode(x, y):
        w, theta, mhat, vhat = y
        p, m = reactions(x * L, w * D, theta)
        return np.vstack((L / D * (theta + ref * vhat / GA), ref * L * L * mhat / EI, (m - ref * vhat) / ref, L * p / ref))
    mesh = np.linspace(0, 1, 121)
    guess = np.zeros((4, len(mesh)))
    result = []
    sol = None
    for target in targets:

        def bc(ya, yb):
            hb, mb = toe(yb[0] * D, yb[1])
            return np.array([ya[0] - target / D, ya[2] + h / L * ya[3], yb[3] + hb / ref, yb[2] + mb / (ref * L)])
        if sol is None:
            guess[0] = target / D * (1 - 2 * mesh)
            guess[1] = -2 * target / L
            guess[2] = 0.02
            guess[3] = -0.01
        else:
            mesh = sol.x
            guess = sol.y * (target / previous)
        sol = solve_bvp(ode, bc, mesh, guess, tol=2e-07, bc_tol=1e-09, max_nodes=20000)
        assert sol.success, (L, target, sol.message)
        H = -sol.y[3, 0] * ref
        result.append(dict(case_id='C1' if L == 20 else 'C4', L_m=L, head_w_m=target, H_N=H, head_theta_rad=sol.y[1, 0], collocation_nodes=len(sol.x), max_rms_residual=float(max(sol.rms_residuals)), boundary_residual=float(max(abs(bc(sol.y[:, 0], sol.y[:, -1]))))))
        previous = target
    return result
records = []
for L in [20.0, 60.0]:
    records += solve_case(L, [0.001, 0.01, 0.1, 0.5, 1.0])
with (ROOT / 'results/independent_bvp_reference.csv').open('w', newline='', encoding='utf-8') as f:
    w = csv.DictWriter(f, list(records[0]))
    w.writeheader()
    w.writerows(records)
print(json.dumps(records, indent=2))
