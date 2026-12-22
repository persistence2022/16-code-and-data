from itertools import product
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).resolve().parents[1]
OUT = DATA / "outputs" / "joint"
CLAY = pd.read_csv(DATA / "research_base/research/soil_profiles/offshore_profiles_0p05m.csv")
L, H_ARM, D, E, NU, KAPPA = 35.0, 87.5, 9.625, 200e9, 0.3, 0.5
V_SCALE, T_SCALE, R = 0.070, 0.005, 1.0e7
V_LIM, T_LIM, S_LIM = 70.0, 0.250, 345.0
PROBE = 10.300
DR = 0.55


def conic(x, xu, k, n, yu):
    """Odd PISA conic. This routine is used only for 0 < n < 1."""
    a = np.minimum(np.abs(x), xu)
    r, t = a / xu, a * k / yu
    linear = (1 - n) * (1 + t) - 2 * n * r
    constant = (1 - n) * t - n * r**2
    radicand = linear**2 - 4 * (1 - 2 * n) * constant
    if np.min(radicand) < -1e-12:
        raise ArithmeticError("Negative conic discriminant")
    disc = np.sqrt(np.maximum(0, radicand))
    ordinate = 2 * constant / (linear + disc + 1e-30)
    return np.where(a >= xu, 1.0, ordinate) * yu * np.sign(x)


def soil(profile, z, ds):
    """Supply reactions at all midpoint depths and at the last (toe) depth."""
    x, s, ld = z / ds, z / L, L / ds
    clay = profile == "Clay_D2"
    if clay:
        sig = 1e3 * np.interp(z, CLAY.z_m, CLAY.su_kPa)
        g = 1e6 * np.interp(z, CLAY.z_m, CLAY.G0_MPa)
        p_coeff = (241.4, 10.60 - 1.650*x, .9390 - .03345*x,
                   10.70 - 7.101*np.exp(-.3085*x))
        mk, my = 1.420 - .09643*x, .2899 - .04775*x
        hb = (235.7, 2.717 - .3575*ld, .8793 - .03150*ld, .4038 + .04812*ld)
        mb = (173.1, .2146 - .002132*ld, 1.079 - .1087*ld, .8192 - .08588*ld)
    elif profile == "Sand_D2t_Dr55":
        dr = DR
        sig = 10090*z
        e = .741 - .056/.15*(dr - .45)
        g = 875*101300 / (.3 + .7*e**2) * np.sqrt(.6*sig/101300)
        p_coeff = (146.1 - 92.11*dr, 8.731 - .6982*dr - .9178*x,
                   .917 + .06193*dr, .3667 + 25.89*dr + (.3375 - 8.900*dr)*s)
        mk, my = 17.0, .2605 + (-.1989 + .2019*dr)*s
        hb = (.515 + 2.883*dr + (.1695 - .7018*dr)*ld,
              6.505 - 2.985*dr + (-.007969 - .4299*dr)*ld,
              .09978 + .7974*dr + (.004994 - .07005*dr)*ld,
              .09952 + .7996*dr + (.03988 - .1606*dr)*ld)
        mb = (44.89, .3515, .3 + .4986*dr,
              .09981 + .3710*dr + (.01998 - .09041*dr)*ld)
    else:
        raise ValueError(profile)

    def evaluate(w, theta):
        a = w*g/(sig*ds)
        b = theta*g/sig
        p = sig*ds*conic(a, *p_coeff)
        m = np.clip(b*mk, -my, my)*ds*(sig*ds if clay else abs(p))
        toe_h = sig[-1]*ds**2*conic(a[-1], *hb)
        toe_m = sig[-1]*ds**3*conic(b[-1], *mb)
        return p, m, toe_h, toe_m

    return evaluate


def solve(profile, wall, section, ds, n, control):
    """Implicit midpoint on n intervals, Newton iteration with block elimination.

    State is [w/V_SCALE, theta/T_SCALE, M/(R*L), V/R]. In depth z,
    w'=theta+V/(kGA), theta'=M/EI, M'=m-V, V'=p.
    Head: M(0)+h V(0)=0, H=-V(0). Toe: V(L)+HB=M(L)+MB=0.
    """
    if section == "thin_wall":
        area, inertia = np.pi*D*wall, np.pi*D**3*wall/8
    elif section == "exact_annulus":
        area = np.pi*wall*(D-wall)
        inertia = np.pi/64*(D**4 - (D-2*wall)**4)
    else:
        raise ValueError(section)
    ei = E*inertia
    kga = KAPPA*E/(2*(1+NU))*area
    bc, target = {
        "displacement": (0, V_LIM*1e-3/V_SCALE),
        "rotation": (1, -np.deg2rad(T_LIM)/T_SCALE),
        "load": (3, -PROBE*1e6/R),
    }[control]
    evaluate = soil(profile, np.append((np.arange(n)+.5)*L/n, L), ds)

    def equations(state):
        u, th, moment, shear = state.T
        p, m, toe_h, toe_m = evaluate(u*V_SCALE, th*T_SCALE)
        rhs = np.stack((L/V_SCALE*(T_SCALE*th + R*shear/kga),
                        L/T_SCALE*R*L*moment/ei,
                        m/R-shear, L*p/R), axis=1)
        rhs[-1, 2] = moment[-1] + toe_m/(L*R)
        rhs[-1, 3] = shear[-1] + toe_h/R
        return rhs

    s = np.linspace(0, 1, n+1)
    y = np.stack((1-1.4*s, -1+.8*s, 2.5*(1-s), -1+s), axis=1)
    eye = np.eye(4)
    for it in range(40):
        mid = y.copy()
        mid[:-1] = (y[1:]+y[:-1])/2
        f = equations(mid)
        r = y[1:] - y[:-1] - f[:-1]/n
        head = np.array([y[0, bc] - target, y[0, 2] + H_ARM/L*y[0, 3]])
        edge = max(abs(head).max(), abs(f[-1, 2:]).max())
        interior = np.max(np.abs(r))
        if interior < 1e-11 and edge < 1e-10:
            break
        jac = np.stack([(equations(mid + v*1e-6) - f)*1e6 for v in eye], axis=2)
        x = jac[:-1]/(2*n)
        trans = np.zeros((n+1, 5, 5))
        trans[0] = np.eye(5)
        trans[:, 4, 4] = 1
        right = np.concatenate((eye+x, -r[:, :, None]), axis=2)
        trans[1:, :4] = np.linalg.solve(eye-x, right)
        step = 1
        while step <= n:
            trans[step:] = trans[step:] @ trans[:-step]
            step *= 2
        toe = jac[-1, 2:] @ trans[-1, :4]
        mat = np.vstack((eye[bc], eye[2] + H_ARM/L*eye[3], toe[:, :4]))
        rhs = np.r_[-head, -f[-1, 2:] - toe[:, -1]]
        dx = np.linalg.solve(mat, rhs)
        y += trans[:, :4] @ np.r_[dx, 1.0]
    else:
        raise RuntimeError((profile, wall, section, ds, n, control, edge, interior))

    return dict(H_MN=-y[0, 3]*R*1e-6, v_mm=y[0, 0]*V_SCALE*1e3,
                abs_theta_deg=abs(np.rad2deg(T_SCALE*y[0, 1])),
                peak_stress_MPa=np.max(abs(y[:, 2]))*R*L*D/(2*inertia)*1e-6)


def main():
    OUT.mkdir(exist_ok=True, parents=True)
    endpoints, probes, intervals = [], [], []
    for profile, section, t in product(("Clay_D2", "Sand_D2t_Dr55"),
                                       ("thin_wall", "exact_annulus"), (.091, .150)):
        key = dict(profile=profile, wall_mm=round(1000*t), section=section)
        for n in (768, 1536):
            critical = {}
            for branch, ds in [("frozen", 8.75), ("updated", D)]:
                inputs = (profile, t, section, ds, n)
                label = dict(**key, intervals=n, branch=branch, Ds_m=ds)
                disp = solve(*inputs, "displacement")
                rot = solve(*inputs, "rotation")
                active = "displacement" if disp["H_MN"] < rot["H_MN"] else "rotation"
                state = disp if active == "displacement" else rot
                assert state["peak_stress_MPa"] < S_LIM
                assert state["v_mm"] <= V_LIM+1e-6 and state["abs_theta_deg"] <= T_LIM+1e-8
                critical[branch] = state["H_MN"]
                endpoints.append(dict(**label, H_70mm_MN=disp["H_MN"],
                                      theta_at_70mm_deg=disp["abs_theta_deg"],
                                      H_0p25deg_MN=rot["H_MN"], v_at_0p25deg_mm=rot["v_mm"],
                                      control=active, H_joint_MN=state["H_MN"],
                                      peak_stress_joint_MPa=state["peak_stress_MPa"]))
                if key["wall_mm"] == 91:
                    x = solve(*inputs, "load")
                    passed = (x["v_mm"] <= V_LIM and x["abs_theta_deg"] <= T_LIM
                              and x["peak_stress_MPa"] <= S_LIM)
                    probes.append(dict(**label, **x, joint_pass=passed))
            lo, hi = critical["frozen"], critical["updated"]
            intervals.append(dict(**key, intervals=n, H_frozen_MN=lo,
                                  H_updated_MN=hi, width_MN=hi-lo))
    ends = pd.DataFrame(endpoints)
    probes = pd.DataFrame(probes)
    pairs = pd.DataFrame(intervals)
    assert len(ends) == 32 and len(probes) == 16 and len(pairs) == 16
    for name, table in [("endpoints", ends), ("probe_10p300_MN", probes),
                        ("joint_intervals", pairs)]:
        table.to_csv(OUT / f"{name}.csv", index=False, encoding="utf-8-sig",
                     float_format="%.12g")



if __name__ == "__main__":
    main()

