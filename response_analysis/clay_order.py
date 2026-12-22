from __future__ import annotations

import csv
from itertools import permutations
from pathlib import Path
from statistics import mean

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "response_analysis"
BASE = ROOT / "research_base" / "research"
L, HEIGHT, THICK, D0, D1 = 35., 87.5, .091, 8.75, 9.625
E = 200.e9
REACTIONS = ("p", "m", "HB", "MB")
TOL = 1e-9
HREF = 21885572.4205542


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as file:
        return list(csv.DictReader(file))


def write_csv(name, rows):
    OUT.mkdir(exist_ok=True, parents=True)
    with (OUT / name).open("w", newline="", encoding="utf-8-sig") as file:
        writer = csv.DictWriter(file, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


class WidenedBeam:
    def __init__(self, ne, thickness=THICK):
        self.ne = ne
        self.thickness = float(thickness)
        if ne < 1 or not 0. < self.thickness < D1 / 2:
            raise ValueError("Invalid mesh or wall thickness in metres")
        length = L / ne
        nd = 3 * ne + 2
        xi, wg = np.polynomial.legendre.leggauss(4)
        s = (xi + 1) / 2
        wg *= length / 2
        nv = np.array([1-3*s**2+2*s**3, length*s*(1-s)**2,
                       length*s*(1-s)*(1-2*s), 3*s**2-2*s**3, length*(s**3-s**2)]).T
        nt = np.array([6*s*(s-1)/length, 1-4*s+3*s**2, -6*s*(1-s),
                       6*s*(1-s)/length, 3*s**2-2*s]).T
        curvature = np.array([(12*s-6)/length**2, (6*s-4)/length,
                              (12*s-6)/length, (6-12*s)/length**2, (6*s-2)/length]).T
        self.a = np.zeros((8*ne+2, nd))
        self.k = np.zeros((nd, nd))
        ei = E*np.pi*D1**3*self.thickness/8
        self.ke = ei * (curvature.T * wg) @ curvature
        self.ke[2, 2] += length * .5 * E / 2.6 * np.pi * D1 * self.thickness
        for i in range(ne):
            el = slice(3*i, 3*i+5)
            self.a[4*i:4*i+4, el] = nv
            self.a[4*(ne+i):4*(ne+i)+4, el] = nt
            self.k[el, el] += self.ke
        self.a[-2:, -2:] = np.eye(2)
        self.scale = np.ones(nd)
        self.scale[::3] = D1
        self.z = ((np.arange(ne)[:, None]+s)*length).ravel()
        self.w = np.r_[np.tile(wg, 2*ne), 1., 1.]
        soil = read_csv(BASE / "soil_profiles" / "offshore_profiles_0p05m.csv")
        depth = np.array([float(row["z_m"]) for row in soil])
        if depth[0] > 0 or depth[-1] < L or np.any(np.diff(depth) <= 0):
            raise ValueError("Profile does not cover the pile on an increasing depth grid")
        points = np.r_[self.z, self.z, L, L]
        self.g, self.su = [
            np.interp(points, depth, [float(row[key]) for row in soil])*factor
            for key, factor in (("G0_MPa", 1e6), ("su_kPa", 1e3))
        ]

    def internal(self, q):
        block = np.lib.stride_tricks.sliding_window_view(q, 5)[::3].copy()
        block[:, 3] -= block[:, 0]
        block[:, 0] = 0
        f = block @ self.ke.T
        result = np.zeros_like(q)
        result[:-2] += f[:, :3].ravel()
        result[3::3] += f[:, 3]
        result[4::3] += f[:, 4]
        return result

    def law(self, diameters):
        dp, dm, dh, db = diameters
        r, q = self.z/dp, self.z/dm
        k = np.r_[10.60-1.65*r, 1.42-.09643*q, 2.717-.3575*L/dh, .2146-.002132*L/db]
        n = np.r_[.939-.03345*r, 0*q, .8793-.03150*L/dh, 1.079-.1087*L/db]
        y = np.r_[10.70-7.101*np.exp(-.3085*r), .2899-.04775*q,
                  .4038+.04812*L/dh, .8192-.08588*L/db]
        u = np.r_[0*r+241.4, (.2899-.04775*q)/(1.42-.09643*q), 235.7, 173.1]
        sx = self.g/self.su/np.r_[0*r+dp, 1+0*q, dh, 1]
        sy = self.w*self.su*y*np.r_[0*r+dp, 0*q+dm**2, dh**2, db**3]
        a = 1-2*n
        b1 = 2*n/u-(1-n)*k/y
        c1 = (1-n)*k/y

        def evaluate(dx):
            x = np.minimum(abs(dx)*sx, u)
            b = b1*x-(1-n)
            c = c1*x-n*(x/u)**2
            disc = b*b-4*a*c
            if disc.min() < -1e-12:
                raise ArithmeticError("Conic discriminant negative")
            eta = 2*c/(-b+np.sqrt(np.maximum(0, disc)))
            eta = np.where(x < u, eta, 1.)
            deriv = -(b1*eta+c1-2*n*x/u**2)/np.where(x < u, 2*a*eta+b, 1.)
            return np.sign(dx)*sy*eta, sx*sy*np.where(x < u, deriv, 0.)

        return evaluate

    def solve(self, target, mask):
        ds = [D1 if mask & (1 << j) else D0 for j in range(4)]
        law = self.law(ds)
        q = np.zeros(len(self.k))
        f = np.zeros_like(q)
        worst = 0.
        for force in np.linspace(0, target, 40)[1:]:
            f[:2] = force, -force*HEIGHT
            for it in range(60):
                soil, tangent = law(self.a @ q)
                residual = self.internal(q) + self.a.T @ soil - f
                sr = self.scale*residual
                rho = abs(sr).max()/max(1., abs(self.scale*f).max())
                if rho < TOL:
                    worst = max(worst, rho)
                    break
                jac = self.k + (self.a.T*tangent) @ self.a
                step = np.linalg.solve(self.scale[:, None]*jac*self.scale, -sr)
                q += self.scale*step
            else:
                raise ArithmeticError(f"{self.ne=} {force=} {mask=} {rho=}")
        return q[0]*1000, rho, worst


def run():
    states, orders, summary = [], [], []
    for ne in (40, 80):
        beam = WidenedBeam(ne)
        for fraction in (.1, 1.):
            h = HREF*fraction
            common = dict(elements=ne, fraction=fraction, H_N=h)
            responses = [beam.solve(h, mask) for mask in range(16)]
            v = [resp[0] for resp in responses]
            gap = v[0] - v[-1]
            if gap <= 0:
                raise ValueError("Non-positive endpoint gap")
            for mask, value in enumerate(v):
                ds = {f"D_{name}_m": D1 if mask & (1 << j) else D0
                      for j, name in enumerate(REACTIONS)}
                states.append(dict(**common, mask=mask, **ds, v_mm=value))
            shares = []
            for order in permutations(range(4)):
                mask = 0
                delta = {}
                for j in order:
                    nxt = mask | (1 << j)
                    delta[REACTIONS[j]] = v[mask]-v[nxt]
                    mask = nxt
                pct = {k: 100*delta[k]/gap for k in REACTIONS}
                if abs(sum(pct.values())-100) > 1e-9:
                    raise ArithmeticError("Order sum does not close")
                shares.append(pct)
                orders.append(dict(**common, order=">".join(REACTIONS[j] for j in order),
                                   gap_mm=gap, **{k+"_mm": delta[k] for k in REACTIONS},
                                   **{k+"_pct": pct[k] for k in REACTIONS},
                                   leader=max(pct, key=pct.get)))
            entry = dict(**common, vF_mm=v[0], vU_mm=v[-1], gap_mm=gap)
            for name in REACTIONS:
                vals = [record[name] for record in shares]
                entry[name+"_min_pct"] = min(vals)
                entry[name+"_mean_pct"] = mean(vals)
                entry[name+"_max_pct"] = max(vals)
                entry[name+"_wins"] = sum(max(r, key=r.get) == name for r in shares)
            summary.append(entry)
    for name, table in [("clay_states.csv", states), ("clay_orders.csv", orders),
                        ("clay_summary.csv", summary)]:
        write_csv(name, table)


if __name__ == "__main__":
    run()
