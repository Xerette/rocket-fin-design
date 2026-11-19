"""Ascent data exported from an OpenRocket simulation (see export_openrocket.py)."""
from dataclasses import dataclass
import numpy as np
import pandas as pd


@dataclass
class Flight:
    t: np.ndarray       # time [s]
    h: np.ndarray       # altitude [m]
    v: np.ndarray       # airspeed [m/s]
    mach: np.ndarray
    p: np.ndarray       # static pressure [Pa]
    rho: np.ndarray     # air density [kg/m^3]
    a: np.ndarray       # speed of sound [m/s]
    thrust: np.ndarray  # [N]
    mass: np.ndarray    # [kg]
    cd: np.ndarray      # drag coefficient on the body reference area
    cg: np.ndarray      # [m from nose tip]
    cp: np.ndarray
    raw: pd.DataFrame
    apogee: float       # from the full trajectory [m]

    @property
    def q(self):
        return 0.5 * self.rho * self.v**2


def load_flight(path='data/openrocket_flight_H128W.csv', ascent_only=True):
    d = pd.read_csv(path)
    apogee = float(d['Altitude'].max())
    if ascent_only:
        # launch to apogee, from 15 m/s up (below that the loads are negligible)
        i_apo = int(d['Altitude'].idxmax())
        d = d.iloc[:i_apo + 1]
        d = d[d['Total velocity'] > 15].reset_index(drop=True)
    return Flight(d['Time'].values, d['Altitude'].values, d['Total velocity'].values,
                  d['Mach number'].values, d['Air pressure'].values, d['Air density'].values,
                  d['Speed of sound'].values, d['Thrust'].values, d['Mass'].values,
                  d['Drag coefficient'].values, d['CG location'].values,
                  d['CP location'].values, d, apogee)
