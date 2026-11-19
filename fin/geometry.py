"""Trapezoidal fin geometry (a clipped delta is a trapezoid with a swept leading edge)."""
import json
from dataclasses import dataclass, replace


@dataclass(frozen=True)
class Fin:
    root_chord: float      # c_r [m]
    tip_chord: float       # c_t [m]
    sweep: float           # leading-edge sweep length, root LE to tip LE [m]
    span: float            # b, root to tip [m]
    thickness: float       # t [m]
    count: int = 3
    body_radius: float = 0.0287
    density: float = 1270.0

    @classmethod
    def from_json(cls, path='data/fin_geometry.json'):
        d = json.load(open(path))
        return cls(d['root_chord'], d['tip_chord'], d['sweep'], d['span'],
                   d['thickness'], d['count'], d['body_radius'], d['density'])

    def with_thickness(self, t):
        return replace(self, thickness=t)

    # --- planform ---
    @property
    def area(self):                      # one fin panel [m^2]
        return 0.5 * (self.root_chord + self.tip_chord) * self.span

    @property
    def aspect_ratio(self):              # exposed aspect ratio of ONE panel, b^2 / S
        return self.span ** 2 / self.area

    @property
    def taper(self):                     # lambda = c_t / c_r
        return self.tip_chord / self.root_chord

    @property
    def thickness_ratio(self):           # t / c at the root (smallest t/c, so conservative)
        return self.thickness / self.root_chord

    @property
    def centroid(self):
        """(x, y) of the planform centroid; x from the root leading edge, y from the root."""
        cr, ct, m, b = self.root_chord, self.tip_chord, self.sweep, self.span
        y = b / 3 * (cr + 2 * ct) / (cr + ct)
        x = m * (cr + 2 * ct) / (3 * (cr + ct)) + (cr**2 + cr * ct + ct**2) / (3 * (cr + ct))
        return x, y

    @property
    def midchord_sweep(self):            # tan of the mid-chord sweep angle
        return (self.sweep + 0.5 * self.tip_chord - 0.5 * self.root_chord) / self.span

    def mass(self):                      # all fins, exposed panels only [kg]
        return self.count * self.area * self.thickness * self.density
