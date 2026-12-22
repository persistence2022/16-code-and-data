import csv
from itertools import permutations
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "outputs" / "joint"
SOURCE = (ROOT / "research_base" / "research" / "soil_profiles" /
          "offshore_profiles_0p05m.csv")
PROFILE = np.loadtxt(SOURCE, skiprows=1, usecols=[0, 1, 5], delimiter=",").T
HREF = 21.8855724205542
HEIGHT = 87.5
LENGTH = 35.
D0 = 8.75
D1 = 9.625
LABELS = ("p", "m", "HB", "MB")
STEP = 1e-4 * D0


def conic(x, xu, k, n, yu):
    """Odd conic resistance on the physical branch, with saturation."""
    xx = np.minimum(np.abs(x), xu)
    r = xx / xu
    y = k * xx / yu
    a = 1 - 2*n
    b = 2*n*r - (1-n)*(1+y)
    c = (1-n)*y - n*r*r
    disc = b*b - 4*a*c
    if disc.min() < -1e-12:
        raise ArithmeticError("Negative conic discriminant")
    return np.sign(x)*yu*2*c / (-b + np.sqrt(np.maximum(0, disc)))


def solve(N, *, force=None, displacement=None, t=.091, su=1., D=D1,
          diameters=(D0,)*4, initial=None):
    """Solve Y'=(theta+V/GA, M/EI, m-V, p) at cell midpoints.

    Use central differences for local tangent entries. Eliminate the
    increment at each interior node in terms of the unknown head increment.
    A 4 by 4 linear solve enforces both head and both toe conditions.
    """
    if (force is None) == (displacement is None):
        raise ValueError("Set exactly one head control parameter")
    dp, dm, dh, db = diameters
    dz = LENGTH / N
    z = (np.arange(N)+.5)*dz
    s = np.interp(z, PROFILE[0], PROFILE[1])*.001*su
    g = np.interp(z, PROFILE[0], PROFILE[2])
    sb = np.interp(LENGTH, PROFILE[0], PROFILE[1])*.001*su
    gb = np.interp(LENGTH, PROFILE[0], PROFILE[2])
    EI = 2e5*np.pi*t*D**3/8
    GA = 2e5/2.6*.5*np.pi*t*D

    def lateral(v):
        r = z/dp
        return s*dp*conic(v*g/s/dp, 241.4, 10.6-1.65*r, .939-.03345*r,
                          10.7-7.101*np.exp(-.3085*r))

    def couple(theta):
        r = z/dm
        u = .2899-.04775*r
        return s*dm**2*np.clip(theta*g/s*(1.42-.09643*r), -u, u)

    def shear(v):
        r = LENGTH/dh
        return sb*dh**2*conic(v*gb/sb/dh, 235.7, 2.717-.3575*r,
                              .8793-.0315*r, .4038+.04812*r)

    def moment(theta):
        r = LENGTH/db
        return sb*db**3*conic(theta*gb/sb, 173.1, .2146-.002132*r,
                              1.079-.1087*r, .8192-.08588*r)

    if displacement is None:
        top = np.array([[0, 0, 0, 1], [0, 0, 1, 0]], float)
        rhs = np.array([-force, HEIGHT*force])
    else:
        top = np.array([[1, 0, 0, 0], [0, 0, 1, HEIGHT]], float)
        rhs = np.array([displacement, 0])
    Y = np.zeros((N+1, 4)) if initial is None else initial.copy()
    for iteration in range(60):
        v, theta, M, V = .5*(Y[:-1]+Y[1:]).T
        field = np.array([theta+V/GA, M/EI, couple(theta)-V, lateral(v)]).T
        defect = np.diff(Y, axis=0)-dz*field
        b1 = top@Y[0] - rhs
        w, x, bm, bv = Y[-1]
        b2 = np.array([bm+moment(x), bv+shear(w)])
        residual = max(abs(defect).max(), abs(b1).max(), abs(b2).max())
        if residual < 1.e-10:
            shares = (np.array([np.sum(z*lateral(v))*dz,
                                np.sum(couple(theta))*dz,
                                LENGTH*shear(w), moment(x)])
                      / Y[0, 3] / HEIGHT)
            if abs(shares.sum()-1.) > 1.e-7:
                raise ArithmeticError("Moment balance failed")
            return Y, shares

        dv, dr = 1.e-8, 1.e-10
        J = np.zeros((N, 4, 4))
        J[:, 0, 1] = 1
        J[:, 0, 3] = 1/GA
        J[:, 1, 2] = 1/EI
        J[:, 2, 1] = (couple(theta+dr)-couple(theta-dr))/(2*dr)
        J[:, 2, 3] = -1
        J[:, 3, 0] = (lateral(v+dv)-lateral(v-dv))/(2*dv)
        J *= .5*dz
        U = np.zeros((N, 5, 5))
        U[:, :4] = np.linalg.solve(
            np.eye(4)-J, np.concatenate([np.eye(4)+J, -defect[:, :, None]], axis=2))
        U[:, 4, 4] = 1
        k = 1
        while k < N:
            U[k:] = U[k:]@U[:-k]
            k *= 2
        bottom = np.array([[0, (moment(x+dr)-moment(x-dr))/(2*dr), 1, 0],
                           [(shear(w+dv)-shear(w-dv))/(2*dv), 0, 0, 1]], float)
        A = np.r_[top, bottom@U[-1, :4, :4]]
        dy = np.linalg.solve(A, -np.r_[b1, b2+bottom@U[-1, :4, 4]])
        Y[0] += dy
        Y[1:] += U[:, :4]@np.r_[dy, 1]
    raise ArithmeticError(f"Newton iteration did not converge ({residual=})")

def slope(N, H, D, ds, state):
    """Differentiate each reaction by perturbing its diameter and solving twice."""
    values = []
    for j in range(4):
        results = []
        for direction in (-1, 1):
            diam = [ds]*4
            diam[j] += direction*STEP
            results.append(solve(N, force=H, D=D, diameters=diam,
                                 initial=state)[0][0, 0])
        values.append((results[1]-results[0])/(2*STEP))
    return np.array(values)


def report(row, key, vals):
    row.update({name+"_"+key: val for name, val in zip(LABELS, vals)})


def path(N, fraction, n=16):
    """Compare nominal derivatives and finite changes on a fixed wider beam."""
    H = HREF*fraction
    yy, ratios = solve(N, force=H, D=D0)
    v0 = yy[0, 0]*1000
    local = slope(N, H, D0, D0, yy)
    samples, v = [], []
    for ds in np.linspace(D0, D1, n+1):
        yy, _ = solve(N, force=H, diameters=(ds,)*4, initial=yy)
        samples.append(slope(N, H, D1, ds, yy))
        v.append(yy[0, 0]*1000)
    weights = np.array([1]+[4 if j % 2 else 2 for j in range(1, n)]+[1])
    I = -1000*weights@samples*(D1-D0)/(3*n)
    gap = v[0]-v[-1]
    row = dict(cells=N, fraction=fraction, H_MN=H, t_mm=91,
               v0_mm=v0, vF_mm=v[0], vU_mm=v[-1], gap_mm=gap,
               total_mm=v0-v[-1], signed_closure_pct=100*(I.sum()/gap-1.))
    report(row, "moment_pct", 100*ratios)
    report(row, "local_pct", 100*local/local.sum())
    report(row, "integral_mm", I)
    report(row, "gap_pct", 100*I/gap)
    report(row, "total_pct", 100*I/(v0-v[-1]))
    return row


def all_orders(N, t, su, fraction, order_table):
    """Reuse 16 states across 24 orders. Positive increments mean improvement."""
    control = dict(displacement=.07) if fraction is None else dict(force=HREF*fraction)
    vals = []
    y = None
    for mask in range(16):
        ds = [D1 if mask & (1 << j) else D0 for j in range(4)]
        y, _ = solve(N, **control, t=t, su=su, diameters=ds, initial=y)
        vals.append(-y[0, 3] if fraction is None else -y[0, 0]*1000)
    head = dict(cells=N, t_mm=round(t*1000), su_factor=su,
                control="70mm" if fraction is None else "force",
                H_MN="" if fraction is None else HREF*fraction)
    out = np.zeros((24, 4))
    for i, order in enumerate(permutations(range(4))):
        mask = 0
        for j in order:
            out[i, j] = vals[mask+(1 << j)]-vals[mask]
            mask += 1 << j
        row = dict(**head, order="-".join(LABELS[x] for x in order),
                   unit="MN" if fraction is None else "mm",
                   leader=LABELS[int(np.argmax(out[i]))])
        report(row, "increment", out[i])
        order_table.append(row)
    width = vals[15]-vals[0]
    if abs(out.sum(axis=1)-width).max() > 1e-9:
        raise ArithmeticError("Order sum inconsistent")
    summary = {} if fraction is not None else dict(
        **head, HF_MN=vals[0], HU_MN=vals[15], width_MN=width)
    report(summary, "mean_order_pct", 100*out.mean(axis=0)/width)
    report(summary, "wins", np.bincount(np.argmax(out, axis=1), minlength=4))
    return summary


def decisions(N, H, t, su):
    row = dict(cells=N, H_MN=H, t_mm=round(t*1000), su_factor=su)
    for code, ds in [("F", D0), ("U", D1)]:
        y, _ = solve(N, force=H, t=t, su=su, diameters=(ds,)*4)
        v = y[0, 0]*1000
        r = abs(np.degrees(y[0, 1]))
        stress = abs(y[:, 2]).max()*4/(np.pi*t*D1**2)
        row[code+"_v_mm"] = v
        row[code+"_abs_rotation_deg"] = r
        row[code+"_peak_MPa"] = stress
        row[code+"_joint_pass"] = int(v <= 70 and r <= .25 and stress <= 345)
    return row


def write_table(name, data):
    with (OUT/name).open("w", encoding="utf-8-sig", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(data[0]))
        writer.writeheader()
        writer.writerows(data)


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    shares, orders, limits, checks = [], [], [], []
    for N in (256, 512, 1024):
        for fraction in (.10, .28, .30, 1.):
            row = path(N, fraction)
            row.update(all_orders(N, .091, 1., fraction, orders))
            shares.append(row)
        for t, su in [(.091, 1.), (.15, .9), (.15, 1.), (.15, 1.05)]:
            limits.append(all_orders(N, t, su, None, orders))
        for force in (10.30, 10.40):
            checks.append(decisions(N, force, .091, 1.))
        for su in (.9, 1., 1.05):
            checks.append(decisions(N, HREF*.55, .15, su))
    write_table("clay_shares.csv", shares)
    write_table("clay_orders.csv", orders)
    write_table("clay_limits.csv", limits)
    write_table("clay_force_checks.csv", checks)


if __name__ == "__main__":
    main()
