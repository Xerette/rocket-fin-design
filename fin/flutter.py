"""Fin flutter speed from NACA TN 4197 (Martin, 1958).

The criterion in TN 4197 for a panel of exposed aspect ratio A, taper ratio
lambda and thickness ratio t/c, made of material with shear modulus G, in air
at pressure p with speed of sound a:

    (V_f / a)^2 = G / [ DN * A^3 / ((t/c)^3 (A + 2)) * (lambda + 1)/2 * p ]

    DN = 24 eps gamma / pi

eps is how far the section's centre of mass sits behind the quarter chord, as
a fraction of chord, and gamma = 1.4 for air. TN 4197 assumes eps = 0.25 (mass
at mid-chord). Writing the constant with sea-level pressure in psi,
24 * 0.25 * 1.4 * 14.696 / pi = 39.3, which is the 39.3 that appears in the
report, so this form is consistent with the original.

Three variants are computed, because they disagree and the design should be
sized to the lowest:

  'TN 4197'          eps = 0.25, as published
  'aft centroid'     eps from the planform centroid of the swept fin
                     (62.9 % of root chord -> eps = 0.38); a swept fin carries
                     its area aft, which lowers the flutter speed
  'extra 1/2'        a form with an extra factor of 1/2 in the denominator that
                     circulates in online calculators; it raises V_f by sqrt(2)
                     and is shown only to make that difference visible

Limits (from TN 4197 itself): an empirical boundary from wind-tunnel and
flight data on metal surfaces, "stretched" to low aspect ratio, swept, tapered
panels; it assumes a clamped root and an isotropic, homogeneous material.
"""
import numpy as np

GAMMA = 1.4
VARIANTS = ('TN 4197', 'aft centroid', 'extra 1/2')


def epsilon(fin, variant):
    if variant == 'aft centroid':
        return fin.centroid[0] / fin.root_chord - 0.25
    return 0.25


def flutter_speed(fin, G, p, a, variant='TN 4197'):
    """Flutter speed [m/s] for shear modulus G [Pa], pressure p [Pa], sound speed a [m/s]."""
    A, lam, tc = fin.aspect_ratio, fin.taper, fin.thickness_ratio
    DN = 24 * epsilon(fin, variant) * GAMMA / np.pi
    denom = DN * A**3 / (tc**3 * (A + 2)) * (lam + 1) / 2 * np.asarray(p)
    if variant == 'extra 1/2':
        denom = denom / 2
    return np.asarray(a) * np.sqrt(G / denom)


def margin_along_flight(fin, G, flight, variant='TN 4197'):
    """Flutter speed / airspeed at every point of the powered + coasting ascent."""
    vf = flutter_speed(fin, G, flight.p, flight.a, variant)
    return vf, vf / np.maximum(flight.v, 1e-6)


def min_margin(fin, G, flight, variant='TN 4197'):
    vf, m = margin_along_flight(fin, G, flight, variant)
    i = int(np.argmin(m))
    return m[i], vf[i], flight.v[i], flight.t[i]


def thickness_for_margin(fin, G, flight, target, variant='TN 4197'):
    """Fin thickness [m] that gives the target minimum margin.
    V_f scales with t^1.5 (from (t/c)^3 under the square root), so this is exact."""
    m0 = min_margin(fin, G, flight, variant)[0]
    return fin.thickness * (target / m0) ** (2 / 3)
