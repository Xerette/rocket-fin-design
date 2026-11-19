"""Fin load cases and hand calculations for the root bending stress.

Load case 1, gust at maximum airspeed
    A crosswind gust w at the fastest point of the flight puts the fins at
    alpha = atan(w / V). Fin normal force from the Barrowman / Diederich fin
    lift slope (the same model OpenRocket uses), with the fin-body
    interference factor K = 1 + r / (s + r):

        CN_alpha = 2 pi (b^2/S) / (1 + sqrt(1 + (beta b^2 / (S cos Gamma_c))^2)),  beta = sqrt(1 - M^2)
        N = K q S CN_alpha alpha

    applied at the panel centroid. A 1.5 factor is applied on top, the usual
    aerospace margin between limit and ultimate load.

Load case 2, handling / landing
    A 50 N load (about a 5 kg weight) at the fin tip: picking the rocket up by
    a fin, a fin catching the ground on landing. Richard Nakka's printed-fin
    example uses the same 50 N handling load and finds it governs the root
    thickness, not the flight loads.

Hand calculation: the fin as a cantilever plate clamped at the body, root
bending stress sigma = 6 M / (c_r t^2), uniform along the root chord. FEA
(fea.py) checks this and shows where it is wrong.
"""
import numpy as np

GUST = 20 * 0.44704      # 20 mph crosswind gust [m/s]
ULTIMATE_FACTOR = 1.5
HANDLING_LOAD = 50.0     # [N]


def cn_alpha(fin, mach):
    beta = np.sqrt(max(1 - mach**2, 1e-6))
    ar = fin.span**2 / fin.area
    cos_gc = 1 / np.sqrt(1 + fin.midchord_sweep**2)
    return 2 * np.pi * ar / (1 + np.sqrt(1 + (beta * ar / cos_gc) ** 2))


def gust_load(fin, flight):
    """Normal force on one fin [N] and its spanwise lever arm [m] at max airspeed."""
    i = int(np.argmax(flight.v))
    v, mach, q = flight.v[i], flight.mach[i], flight.q[i]
    alpha = np.arctan(GUST / v)
    K = 1 + fin.body_radius / (fin.span + fin.body_radius)
    N = ULTIMATE_FACTOR * K * q * fin.area * cn_alpha(fin, mach) * alpha
    return {'N': N, 'alpha_deg': np.degrees(alpha), 'q': q, 'v': v, 'mach': mach,
            'cn_alpha': cn_alpha(fin, mach), 'K': K, 'arm': fin.centroid[1]}


def root_stress_beam(fin, M):
    """Root bending stress [Pa] from simple beam theory for a root moment M [N m]."""
    return 6 * M / (fin.root_chord * fin.thickness**2)
