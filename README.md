# Rocket Fin Design Study: Flutter, Strength and FEA for 3D-Printed Fins

My Level 1 rocket (54 mm airframe, AeroTech H128W) was designed with three 4 mm 3D-printed PETG fins.
This study checks whether they are thick enough before I print them, from the OpenRocket flight data through
a flutter calculation to a 3D finite element model.

**Who did what:** I designed the rocket and its fins. An AI agent (Claude) wrote the flutter, loads and finite
element code in this repository. The [Checks](#checks) section shows what the results were compared with.

**Result: the 4 mm fins are strong enough, but not stiff enough.** They carry a 50 N handling load at a
safety factor of 2.8, but their flutter margin is only 0.93 to 1.20 (flutter speed over top speed) on
the conservative form of the flutter criterion, depending on how stiff the printed PETG really is.
**Thickening them to 5.5 mm brings the worst-case margin to 1.56**, at a cost of 46 g, 24 m of
apogee and 0.25 calibres of stability.

![Flutter margin against fin thickness](results/flutter_margin_vs_thickness.png)

## Results

| | 4.0 mm (as designed) | 5.5 mm (recommended) |
|---|---|---|
| Flutter margin, conservative variant (G = 0.45 to 0.75 GPa) | **0.93 to 1.20** | **1.56 to 2.02** |
| Flutter margin, NACA TN 4197 as published (G = 0.62 GPa) | 1.34 | 2.25 |
| Peak root stress, 50 N on the fin tip (FEA) | 21.5 MPa, safety factor 2.8 | 10.6 MPa, safety factor 5.7 |
| Tip load that breaks the fin | about 140 N (14 kg) | about 280 N (29 kg) |
| Peak root stress, 20 mph gust at top speed, x1.5 (FEA) | 4.5 MPa, safety factor 13 | 2.2 MPa, safety factor 28 |
| Added mass, 3 fins | | +46 g |
| Apogee (OpenRocket 677 m) | 677 m | 653 m |
| Stability at top speed | 3.66 cal | 3.41 cal |

What the numbers say:

1. **Flutter, not strength, sets the thickness.** The flight loads are small (4.5 MPa against a 60 MPa
   flexural strength), and even the 50 N handling case leaves a safety factor of 2.8. The flutter margin
   is the number that fails.
2. **Thickness is the strongest lever.** Flutter speed scales with thickness to the power 1.5, so 1.5 mm
   more (+38 %) raises it by 62 %. Thicker fins are also heavier, so the rocket flies 3.8 % slower
   (135.0 against 140.4 m/s), which adds a little more margin; the study includes this.
3. **The answer depends on an input no datasheet gives.** Printed PETG has no published shear modulus.
   Across a plausible 0.45 to 0.75 GPa the 4 mm fin goes from fluttering (0.93) to marginal (1.20).
   If a torsion test shows G is at least 0.62 GPa, 5.0 mm is enough (margin 1.57, +30 g, -16 m of apogee).
4. **Which version of the flutter equation you use matters by 40 %.** A form circulating in online
   calculators has an extra factor of 1/2 in the denominator. It says the 4 mm fin is safe (margin 1.89),
   which is exactly the wrong conclusion to be sold.
5. **Beam theory underestimates the peak root stress by a factor of 1.66.** The fin is a clipped delta
   with a straight trailing edge, so the load path from the swept, outboard part of the fin runs into
   the trailing-edge end of the root. Beam theory spreads the stress evenly along the root chord.

![Airspeed and flutter speed through the ascent](results/flutter_along_flight.png)

The margin is smallest at the end of the motor burn (1.1 s, 84 m, Mach 0.41): the rocket is at its fastest and the
air is at its densest. Higher up, the thinner air raises the flutter speed while the rocket slows down.

![FEA stress map and root stress](results/fea_fin_stress.png)

## Method

**1. Flight data.** `export_openrocket.py` reads my OpenRocket file (an `.ork` is a zip with one XML
inside), takes the fin geometry and the saved simulation time series (airspeed, Mach, pressure,
density, speed of sound, thrust, mass, drag coefficient, CG and CP) and writes them to `data/`.

| Fin (each of 3) | |
|---|---|
| Root chord / tip chord | 127.0 / 50.8 mm |
| Span / leading-edge sweep | 88.9 / 76.2 mm |
| Thickness | 4.0 mm, rounded edges, through-the-wall |
| Panel area, aspect ratio, taper ratio | 79.0 cm², 1.00, 0.40 |
| Material | PETG, printed flat, 100 % infill |

**2. Flutter (`fin/flutter.py`).** NACA TN 4197 (Martin, 1958):

$$\left(\frac{V_f}{a}\right)^2 = \frac{G}{\dfrac{24\,\varepsilon\,\gamma}{\pi}\,\dfrac{A^3}{(t/c)^3\,(A+2)}\,\dfrac{\lambda+1}{2}\,p}$$

with exposed panel aspect ratio $A = b^2/S$, taper ratio $\lambda = c_t/c_r$, thickness ratio at the
root $t/c_r$ (the smallest, so conservative), shear modulus $G$, local pressure $p$ and speed of sound
$a$. $\varepsilon$ is how far the section's centre of mass sits behind the quarter chord, as a fraction
of chord. TN 4197 assumes $\varepsilon = 0.25$; with sea-level pressure in psi,
$24 \times 0.25 \times 1.4 \times 14.696/\pi = 39.3$, which is the constant printed in the report, so
the form above matches the original. Three variants are run:

- **TN 4197 as published**, $\varepsilon = 0.25$.
- **Aft-centroid variant** (the design is sized to this one): $\varepsilon$ from the planform centroid,
  which on this swept fin is at 62.9 % of the root chord, so $\varepsilon = 0.38$. Mass further aft lowers
  the flutter speed, by 19 % here.
- **"Extra 1/2" form**, shown only to make the 41 % difference visible.

The margin is flutter speed over airspeed at every point of the ascent, and the design uses the minimum.
The required margin is 1.5. Published guidance ranges from about 1.25 (designing to 0.6 to 0.8 of the
flutter speed) up to 2.

**3. Loads (`fin/loads.py`).**
- Gust: a 20 mph crosswind gust at top speed gives a 3.6° angle of attack. The fin normal force comes
  from the Barrowman/Diederich lift slope that OpenRocket uses ($C_{N\alpha} = 2.61$ per radian at
  Mach 0.41), times the fin-body interference factor (1.24) and a 1.5 ultimate factor: 29.3 N per fin.
- Handling and landing: 50 N at the tip, the same case Richard Nakka uses for printed fins.

**4. FEA (`fin/fea.py`, scikit-fem).** The fin is a 3D linear-elastic solid with its root clamped.
- **Mesh:** a structured grid of 27-node quadratic hexahedra mapped onto the trapezoid, so the geometry
  is exact. Quadratic elements bend accurately with one or two elements through the thickness.
- **Loads:** a uniform traction on the tip face (handling) or a uniform pressure on the panel (gust).
- **Stress readout:** with an idealised clamp, the stress right at the clamped edge keeps rising as the
  mesh is refined. So the design stress is read on the surface one fin thickness out from the root, by
  differentiating the element displacement field directly (no smoothing).

**5. Ascent (`fin/ascent.py`).** A vertical 1-D model driven by OpenRocket's own thrust, mass and
drag-coefficient histories gives what the extra fin mass costs in apogee and top speed.

## Checks

| Check | Result |
|---|---|
| 1-D ascent model against OpenRocket | apogee 678 m against 677 m, top speed 140.5 against 140.4 m/s |
| FEA mean root stress against beam theory (50 N tip load) | 13.3 MPa against 13.0 MPa, within 3 % |
| FEA mesh convergence (table below) | peak within 2.5 %, tip deflection within 0.4 % over the last three meshes |
| Flutter constant | $24\varepsilon\gamma p_0/\pi$ reproduces TN 4197's 39.3 |

| Mesh (chord x span x thickness) | Unknowns | Peak root stress | Mean root stress | Tip deflection |
|---|---|---|---|---|
| 12 x 9 x 1 | 4,275 | 18.7 MPa | 11.6 MPa | 14.99 mm |
| 24 x 18 x 1 | 16,317 | 21.3 MPa | 13.0 MPa | 15.14 mm |
| 32 x 24 x 2 (used) | 47,775 | 21.5 MPa | 13.3 MPa | 15.19 mm |
| 40 x 30 x 2 | 74,115 | 21.0 MPa | 13.0 MPa | 15.20 mm |

## Limitations

- **TN 4197 is empirical.** It was fitted to metal wings and missile surfaces. Applying it to low
  aspect-ratio, swept, tapered panels is, in the report's own words, stretching the formula. It is a
  screening tool, which is why the design uses a margin and the most conservative variant.
- **Material model.** The printed fin is treated as a homogeneous, isotropic solid. A print is layered
  and slightly anisotropic, and its properties depend on slicer settings. The shear modulus is derived
  from the tensile modulus, not measured.
- **Boundary conditions.** The clamped root is an idealisation of a through-the-wall tab glued to the
  motor tube and filleted at the airframe. A real root is a little softer, so the real tip deflection
  and flutter speed are a little lower.
- **Gust load.** The gust is a uniform pressure: fine for bending, but it misplaces the chordwise
  centre of pressure, so twist under load is not captured.
- **Ascent model.** The 1-D model ignores weathercocking and the small extra drag of a thicker fin edge.
  It is used only for differences between designs.

## Next steps

1. **Measure G.** Print a strip with the same slicer settings, clamp one end, hang a known torque and
   measure the twist: $G = TL/(J\theta)$. TN 4197 itself defines G from measured torsional stiffness.
   This decides between 5.0 and 5.5 mm.
2. Add a modal analysis to the FEA and check it with a tap test on a printed fin.
3. Re-run OpenRocket with 5.5 mm fins to confirm the 1-D estimate of the apogee and stability cost.
4. Look at landing: a fin-first landing at the 6.4 m/s descent rate is the most likely way to break a
   printed fin, and 140 N is the reference for it.

## Run it

```
pip install -r requirements.txt
python export_openrocket.py "my_rocket.ork"   # optional: data/ already holds my rocket's data
python run_study.py                           # about 4 minutes; writes results/
```

## Sources

- H. J. Martin, *Summary of Flutter Experiences as a Guide to the Preliminary Design of Lifting
  Surfaces on Missiles*, NACA TN 4197, 1958 ([NTRS](https://ntrs.nasa.gov/citations/19930085030))
- R. Nakka, *Fin Design – Example 1* ([nakka-rocketry.net](https://www.nakka-rocketry.net/fin-example-1.htm)):
  printed PLA shear modulus and strength, 50 N handling load
- Prusa Research, *Prusament PETG technical data sheet*: printed tensile modulus 1.7 GPa, flexural
  strength 60 MPa
- J. Barrowman, *The Practical Calculation of the Aerodynamic Characteristics of Slender Finned
  Vehicles*, 1967: fin normal-force slope and interference factor (as implemented in OpenRocket)
- [scikit-fem](https://github.com/kinnala/scikit-fem) for the finite element model; OpenRocket 24.12
  for the flight simulation
