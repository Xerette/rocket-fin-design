"""Fin design study for my L1 rocket: is a 4 mm printed PETG fin thick enough?

Runs everything and writes results/:
  flutter_margin_vs_thickness.png   flutter margin against fin thickness (the design chart)
  flutter_along_flight.png          airspeed vs flutter speed through the ascent
  fea_fin_stress.png                FEA stress map and root stress against beam theory
  summary.json                      every number quoted in the README

    python run_study.py            (about 3 minutes; the FEA mesh study is most of it)
"""
import json
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.tri import Triangulation

from fin.geometry import Fin
from fin.materials import PETG, PLA
from fin.flight import load_flight
from fin import flutter, loads, fea, ascent

TARGET = 1.5            # required flutter margin: flutter speed / max airspeed
FLIGHT_CSV = 'data/openrocket_flight_H128W.csv'
INK, INK2, GRID = '#1f2328', '#57606a', '#d0d7de'
BLUE, ORANGE, GREEN, GREY = '#2f6db5', '#d9822b', '#2e8b57', '#8c959f'
plt.rcParams.update({'font.size': 10, 'axes.edgecolor': INK2, 'axes.labelcolor': INK,
                     'xtick.color': INK2, 'ytick.color': INK2, 'axes.titlecolor': INK,
                     'axes.spines.top': False, 'axes.spines.right': False,
                     'axes.grid': True, 'grid.color': GRID, 'grid.linewidth': 0.6})

fin0 = Fin.from_json()
flight = load_flight(FLIGHT_CSV)
raw = pd.read_csv(FLIGHT_CSV)
A_ref = np.pi * fin0.body_radius**2
out = {'fin': {'root_chord_mm': fin0.root_chord * 1e3, 'tip_chord_mm': fin0.tip_chord * 1e3,
               'span_mm': fin0.span * 1e3, 'sweep_mm': fin0.sweep * 1e3,
               'thickness_mm': fin0.thickness * 1e3, 'area_cm2': fin0.area * 1e4,
               'aspect_ratio': fin0.aspect_ratio, 'taper': fin0.taper,
               't_over_c': fin0.thickness_ratio,
               'eps_aft_centroid': flutter.epsilon(fin0, 'aft centroid')},
       'flight': {'max_airspeed': float(flight.v.max()), 'apogee': flight.apogee,
                  'max_q': float(flight.q.max()),
                  't_max_airspeed': float(flight.t[np.argmax(flight.v)])}}

# ---------------------------------------------------------------- 1. ascent model check
base = ascent.simulate(raw, 0.0, A_ref)
out['ascent_check'] = {'apogee_1d': base['apogee'], 'vmax_1d': base['vmax'],
                       'apogee_openrocket': flight.apogee, 'vmax_openrocket': float(flight.v.max())}


def design_point(fin, mat, G, variant):
    """Flutter margin for a fin, including the slower flight a heavier fin gives."""
    dm = fin.count * fin.area * (fin.thickness * mat.density - fin0.thickness * fin0.density)
    sim = ascent.simulate(raw, dm, A_ref)
    i = int(np.argmax(flight.v))
    vf = float(flutter.flutter_speed(fin, G, flight.p[i], flight.a[i], variant))
    m_flight = flutter.min_margin(fin, G, flight, variant)[0]       # on the baseline trajectory
    speed_ratio = sim['vmax'] / base['vmax']
    return {'margin': m_flight / speed_ratio, 'vf': vf, 'vmax': flight.v.max() * speed_ratio,
            'dm': dm, 'apogee': flight.apogee + (sim['apogee'] - base['apogee'])}


# ---------------------------------------------------------------- 2. flutter, current fin
cur = {}
for v in flutter.VARIANTS:
    for gname, G in [('low', PETG.G_low), ('nom', PETG.G_nom), ('high', PETG.G_high)]:
        m, vf, vair, t = flutter.min_margin(fin0, G, flight, v)
        cur[f'{v}|{gname}'] = {'margin': m, 'flutter_speed': vf, 'airspeed': vair, 't': t}
out['current_4mm'] = cur

# ---------------------------------------------------------------- 3. thickness trade
ts = np.linspace(3.0, 7.0, 41) * 1e-3
trade = {}
for v in flutter.VARIANTS:
    for gname, G in [('low', PETG.G_low), ('nom', PETG.G_nom), ('high', PETG.G_high)]:
        trade[f'PETG|{v}|{gname}'] = [design_point(fin0.with_thickness(t), PETG, G, v)['margin'] for t in ts]
trade['PLA|aft centroid|nom'] = [design_point(fin0.with_thickness(t), PLA, PLA.G_nom, 'aft centroid')['margin']
                                 for t in ts]


def t_for(key):
    m = np.array(trade[key])
    return float(np.interp(TARGET, m, ts)) if m.max() >= TARGET else float('nan')


req = {k: t_for(k) * 1e3 for k in trade}
out['thickness_for_target_mm'] = req
t_rec = np.ceil(req['PETG|aft centroid|low'] * 2) / 2 * 1e-3       # round up to 0.5 mm
t_alt = np.ceil(req['PETG|aft centroid|nom'] * 2) / 2 * 1e-3
fin_rec = fin0.with_thickness(t_rec)
rec = {}
for name, f, G in [('recommended', fin_rec, PETG.G_low), ('if_G_measured_nominal', fin0.with_thickness(t_alt), PETG.G_nom)]:
    dp = design_point(f, PETG, G, 'aft centroid')
    # stability: extra fin mass moves the CG aft
    i = int(np.argmax(flight.v))
    with open('data/fin_geometry.json') as fh:
        x_fin = json.load(fh)['rocket_length'] - 0.0127 - f.root_chord + f.centroid[0]
    m_tot = flight.mass[i]
    cg_new = (flight.cg[i] * m_tot + dp['dm'] * x_fin) / (m_tot + dp['dm'])
    stab_old = (flight.cp[i] - flight.cg[i]) / (2 * f.body_radius)
    stab_new = (flight.cp[i] - cg_new) / (2 * f.body_radius)
    rec[name] = {'thickness_mm': f.thickness * 1e3, 'margin_worst': dp['margin'],
                 'margin_TN4197_nom': design_point(f, PETG, PETG.G_nom, 'TN 4197')['margin'],
                 'added_mass_g': dp['dm'] * 1e3, 'apogee': dp['apogee'],
                 'apogee_loss_m': flight.apogee - dp['apogee'], 'vmax': dp['vmax'],
                 'stability_cal_before': stab_old, 'stability_cal_after': stab_new}
out['recommendation'] = rec

# ---------------------------------------------------------------- 4. loads + FEA
gust = loads.gust_load(fin0, flight)
out['gust'] = {k: float(v) for k, v in gust.items()}
cases = {'handling 50 N at tip': ('tip', loads.HANDLING_LOAD),
         'gust at max airspeed (x1.5)': ('pressure', gust['N'])}


def fea_case(fin, load, mesh=(32, 24, 2)):
    r = fea.solve_fin(fin, PETG, load, *mesh)
    pts, xi = fea.root_line(fin, fin.thickness)
    syy, vm = fea.stress_at(r, pts, PETG)
    kind, F = load
    arm = fin.span if kind == 'tip' else fin.centroid[1]
    # beam theory one thickness out from the root, for a like-for-like comparison
    y = fin.thickness
    c_y = fin.root_chord - (fin.root_chord - fin.tip_chord) * y / fin.span
    if kind == 'tip':
        M_y = F * (fin.span - y)
    else:   # uniform pressure: moment of the panel area outboard of y
        ys = np.linspace(y, fin.span, 400)
        cs = fin.root_chord - (fin.root_chord - fin.tip_chord) * ys / fin.span
        w = F / fin.area * cs
        M_y = np.trapezoid(w * (ys - y), ys)
    beam = 6 * M_y / (c_y * fin.thickness**2)
    return r, xi, syy, vm, {'peak_bending_MPa': float(syy.max() / 1e6),
                            'peak_at_chord_frac': float(xi[np.argmax(syy)]),
                            'mean_bending_MPa': float(syy.mean() / 1e6),
                            'beam_theory_MPa': float(beam / 1e6),
                            'peak_over_beam': float(syy.max() / beam),
                            'peak_von_mises_MPa': float(vm.max() / 1e6),
                            'tip_deflection_mm': r['tip_deflection'] * 1e3,
                            'safety_factor': float(PETG.flex_strength / syy.max()),
                            'ndof': int(r['ndof'])}


fea_out, keep = {}, {}
for fname, f in [('current', fin0), ('recommended', fin_rec)]:
    for cname, load in cases.items():
        r, xi, syy, vm, s = fea_case(f, load)
        fea_out[f'{fname}|{cname}'] = s
        keep[(fname, cname)] = (r, xi, syy, vm)
        print(f'{fname:12s} {cname:28s} peak {s["peak_bending_MPa"]:.1f} MPa '
              f'(beam {s["beam_theory_MPa"]:.1f}), SF {s["safety_factor"]:.1f}')
out['fea'] = fea_out
# break load at the tip, from linearity
out['tip_break_load_N'] = {k: loads.HANDLING_LOAD * PETG.flex_strength / (v['peak_bending_MPa'] * 1e6)
                           for k, v in fea_out.items() if k.endswith('handling 50 N at tip')}

# mesh convergence, current fin, handling load
conv = []
for mesh in [(12, 9, 1), (24, 18, 1), (32, 24, 2), (40, 30, 2)]:
    r, xi, syy, vm, s = fea_case(fin0, cases['handling 50 N at tip'], mesh)
    conv.append({'mesh': 'x'.join(map(str, mesh)), 'ndof': s['ndof'],
                 'peak_bending_MPa': s['peak_bending_MPa'], 'mean_bending_MPa': s['mean_bending_MPa'],
                 'tip_deflection_mm': s['tip_deflection_mm']})
out['mesh_convergence'] = conv

json.dump(out, open('results/summary.json', 'w'), indent=2, default=float)

# ================================================================ plots
# --- design chart
fig, ax = plt.subplots(figsize=(8.6, 5.0))
tmm = ts * 1e3
lo, nom, hi = (np.array(trade[f'PETG|aft centroid|{g}']) for g in ('low', 'nom', 'high'))
ax.fill_between(tmm, lo, hi, color=BLUE, alpha=0.15, lw=0, label='PETG, shear modulus 0.45-0.75 GPa')
ax.plot(tmm, nom, color=BLUE, lw=2.3, label='PETG, aft-centroid variant (sized to this)')
ax.plot(tmm, trade['PETG|TN 4197|nom'], color=BLUE, lw=1.4, ls='--', label='PETG, TN 4197 as published')
ax.plot(tmm, trade['PETG|extra 1/2|nom'], color=GREY, lw=1.2, ls=':', label='PETG, "extra 1/2" online form')
ax.plot(tmm, trade['PLA|aft centroid|nom'], color=ORANGE, lw=1.4, ls='-.', label='PLA, aft-centroid variant')
ax.axhline(TARGET, color=INK2, lw=1)
ax.text(3.05, TARGET + 0.04, f'required margin {TARGET:.1f}', color=INK2, fontsize=9)
ax.axhline(1.0, color='#cf222e', lw=1)
ax.text(3.05, 1.0 + 0.04, 'flutter', color='#cf222e', fontsize=9)
for t, lab in [(fin0.thickness * 1e3, 'as designed\n4.0 mm'), (t_rec * 1e3, f'recommended\n{t_rec*1e3:.1f} mm')]:
    ax.axvline(t, color=INK, lw=0.8, ls=(0, (2, 2)))
    ax.text(t + 0.05, 0.45, lab, va='bottom', fontsize=9, color=INK)
ax.set_xlabel('fin thickness [mm]')
ax.set_ylabel('flutter speed / max airspeed')
ax.set_title('Fin flutter margin against thickness (H128W flight, OpenRocket)', loc='left')
ax.set_xlim(3, 7)
ax.set_ylim(0.4, None)
ax.legend(loc='upper left', fontsize=8.5, frameon=False)
fig.tight_layout()
fig.savefig('results/flutter_margin_vs_thickness.png', dpi=160)

# --- along the flight
fig, ax = plt.subplots(figsize=(8.6, 4.4))
ax.plot(flight.t, flight.v, color=INK, lw=2, label='airspeed (OpenRocket)')
for f, col, lab in [(fin0, BLUE, '4.0 mm'), (fin_rec, GREEN, f'{t_rec*1e3:.1f} mm')]:
    lo_ = flutter.flutter_speed(f, PETG.G_low, flight.p, flight.a, 'aft centroid')
    hi_ = flutter.flutter_speed(f, PETG.G_high, flight.p, flight.a, 'aft centroid')
    ax.fill_between(flight.t, lo_, hi_, color=col, alpha=0.18, lw=0)
    ax.plot(flight.t, flutter.flutter_speed(f, PETG.G_nom, flight.p, flight.a, 'aft centroid'),
            color=col, lw=1.8, label=f'flutter speed, {lab} PETG')
i = int(np.argmax(flight.v))
ax.annotate('end of burn: fastest point,\nlowest margin', (flight.t[i], flight.v[i]),
            xytext=(1.7, 22), fontsize=9, color=INK2, arrowprops=dict(arrowstyle='->', color=INK2))
ax.set_xlabel('time from launch [s]')
ax.set_ylabel('speed [m/s]')
ax.set_xlim(0, flight.t[-1])
ax.set_ylim(0, None)
ax.set_title('Where the margin is smallest: airspeed vs flutter speed through the ascent', loc='left')
ax.legend(loc='upper right', fontsize=8.5, frameon=False)
fig.tight_layout()
fig.savefig('results/flutter_along_flight.png', dpi=160)

# --- FEA
r, xi, syy, vm = keep[('current', 'handling 50 N at tip')]
mesh = r['mesh']
nx, ny = 121, 91
eta = np.linspace(0.0005, 0.9995, ny)
xg = np.linspace(0.0005, 0.9995, nx)
E_, X_ = np.meshgrid(eta, xg)
c_ = (1 - E_) * fin0.root_chord + E_ * fin0.tip_chord
Xp = (E_ * fin0.sweep + X_ * c_).ravel()
Yp = (E_ * fin0.span).ravel()
pts = np.vstack([Xp, Yp, np.full_like(Xp, fin0.thickness / 2 * 0.999)])
_, vm_s = fea.stress_at(r, pts, PETG)
fig, (a1, a2) = plt.subplots(1, 2, figsize=(10.5, 4.3), gridspec_kw={'width_ratios': [1.1, 1]})
tri = Triangulation(Xp * 1e3, Yp * 1e3)
top = 3 * np.ceil(vm_s.max() / 1e6 / 3)
cs = a1.tricontourf(tri, vm_s / 1e6, levels=np.linspace(0, top, int(top / 1.5) + 1), cmap='viridis')
a1.plot(np.array([0, fin0.root_chord, fin0.sweep + fin0.tip_chord, fin0.sweep, 0]) * 1e3,
        np.array([0, 0, fin0.span, fin0.span, 0]) * 1e3, color=INK, lw=1)
a1.set_aspect('equal')
a1.grid(False)
a1.set_xlabel('chordwise [mm]  (root clamped along y = 0)')
a1.set_ylabel('spanwise [mm]')
a1.set_title('von Mises stress, 50 N at the tip [MPa]', loc='left', fontsize=10)
fig.colorbar(cs, ax=a1, shrink=0.8, ticks=np.arange(0, top + 0.1, 3))
s = fea_out['current|handling 50 N at tip']
a2.plot(xi * 100, syy / 1e6, color=BLUE, lw=2, label='FEA, one thickness out from the root')
a2.axhline(s['beam_theory_MPa'], color=ORANGE, lw=1.6, ls='--', label='beam theory (uniform along chord)')
a2.axhline(PETG.flex_strength / 1e6, color='#cf222e', lw=1)
a2.text(2, PETG.flex_strength / 1e6 + 1.2, 'printed PETG flexural strength 60 MPa', color='#cf222e', fontsize=8.5)
a2.set_ylim(0, 68)
a2.set_xlabel('position along root chord [% from leading edge]')
a2.set_ylabel('spanwise bending stress [MPa]')
a2.set_title(f'Sweep puts {s["peak_over_beam"]:.2f}x the beam-theory stress at the trailing edge', loc='left', fontsize=10)
a2.legend(loc='center left', fontsize=8.5, frameon=False)
fig.tight_layout()
fig.savefig('results/fea_fin_stress.png', dpi=160)

print(json.dumps({'current_4mm': {k: round(v['margin'], 2) for k, v in cur.items()},
                  'thickness_for_target_mm': {k: round(v, 2) for k, v in req.items()},
                  'recommendation': rec, 'gust': out['gust'], 'tip_break_load_N': out['tip_break_load_N'],
                  'mesh_convergence': conv, 'ascent_check': out['ascent_check']}, indent=1, default=float))
