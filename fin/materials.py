"""Material data for printed fins.

Printed parts are not the bulk plastic: layer lines, infill and print settings
change the stiffness, so every value here is a range, not a number.

PETG: Prusament PETG technical data sheet, printed ISO 527 / ISO 178 specimens,
100 % infill, flat (XY) orientation: tensile modulus 1.7 +/- 0.1 GPa, tensile
yield 39 +/- 2 MPa, flexural strength 60 +/- 1 MPa.
No shear modulus is published, so G comes from G = E / (2 (1 + nu)) with
nu = 0.38 (typical for PETG); the low and high values bracket print quality
and the isotropy assumption. G is the input the flutter result is most
sensitive to, which is why measuring it is the first item under "Next steps".

PLA: G = 1.09 GPa and flexural strength 83 MPa, the values used in Richard
Nakka's printed-fin design example (Fin Design - Example 1); E follows from
G with nu = 0.36. Shown for comparison only: PLA is stiffer than PETG but
brittle, and it softens around 60 C (a car on a sunny launch day).
"""
from dataclasses import dataclass


@dataclass(frozen=True)
class Material:
    name: str
    E: float           # Young's modulus, flat-printed [Pa]
    nu: float          # Poisson's ratio
    G_low: float       # shear modulus range [Pa]
    G_nom: float
    G_high: float
    flex_strength: float   # flexural strength, flat-printed [Pa]
    density: float     # [kg/m^3]


PETG = Material('PETG (printed, 100 % infill)', E=1.7e9, nu=0.38,
                G_low=0.45e9, G_nom=1.7e9 / (2 * 1.38), G_high=0.75e9,
                flex_strength=60e6, density=1270.0)

PLA = Material('PLA (printed)', E=2 * 1.36 * 1.09e9, nu=0.36,
               G_low=0.9e9, G_nom=1.09e9, G_high=1.2e9,
               flex_strength=83e6, density=1240.0)
