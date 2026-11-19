"""Vertical 1-D ascent, driven by OpenRocket's own thrust, mass and drag-coefficient
histories, to see what thicker (heavier) fins cost in apogee and top speed.

    m dv/dt = T(t) - m g - 1/2 rho(h) v^2 Cd(M) A_ref

It ignores weathercocking and the small extra drag of a thicker fin edge, so it
is only used for differences between fin designs; the baseline is checked
against OpenRocket's apogee and top speed.
"""
import numpy as np

G0 = 9.80665


def isa(h):
    T = 288.15 - 0.0065 * h
    p = 101325 * (T / 288.15) ** 5.2559
    return p / (287.05 * T), np.sqrt(1.4 * 287.05 * T)


def simulate(flight_raw, extra_mass=0.0, ref_area=None, dt=0.002):
    d = flight_raw
    i_apo = int(d['Altitude'].idxmax())
    asc = d.iloc[:i_apo + 1]
    t_d, T_d, m_d = d['Time'].values, d['Thrust'].values, d['Mass'].values
    mach_d, cd_d = asc['Mach number'].values, asc['Drag coefficient'].values
    order = np.argsort(mach_d)
    mach_s, cd_s = mach_d[order], cd_d[order]
    A = ref_area

    t, h, v = 0.0, 0.0, 0.0
    hs, vs = [0.0], [0.0]
    while True:
        T = np.interp(t, t_d, T_d)
        m = np.interp(t, t_d, m_d) + extra_mass
        rho, a = isa(h)
        cd = np.interp(v / a, mach_s, cd_s)
        acc = (T - m * G0 - 0.5 * rho * v * abs(v) * cd * A) / m
        if t < 0.05 and acc < 0:          # still sitting on the pad
            acc = 0.0
        v += acc * dt
        h += v * dt
        t += dt
        hs.append(h); vs.append(v)
        if v < 0 and t > 1:
            break
    return {'apogee': max(hs), 'vmax': max(vs)}
