"""Pull the fin geometry and the ascent data out of an OpenRocket .ork file.

    python export_openrocket.py "Shourya L1 no drouge.ork"

Writes data/fin_geometry.json and data/openrocket_flight_<motor>.csv.
An .ork file is a zip with one XML file inside; the fin set and every saved
simulation (with its full time series) are in that XML.
"""
import csv
import json
import sys
import zipfile
import xml.etree.ElementTree as ET
from pathlib import Path

KEEP = ['Time', 'Altitude', 'Total velocity', 'Mach number', 'Angle of attack',
        'Air pressure', 'Air density', 'Speed of sound', 'Thrust', 'Mass',
        'Drag coefficient', 'Reference area', 'CG location', 'CP location',
        'Stability margin calibers']


def main(ork_path, sim_index=0):
    with zipfile.ZipFile(ork_path) as z:
        root = ET.fromstring(z.read(z.namelist()[0]))

    # Airframe length (to place the fins along the body) and the fin set
    stage = root.find('rocket/subcomponents/stage/subcomponents')
    length = sum(float(c.findtext('length')) for c in stage
                 if c.tag in ('nosecone', 'bodytube'))
    radius = float(stage.find('bodytube').findtext('radius'))
    fins = root.find('.//trapezoidfinset')
    mat = fins.find('material')
    fin = {
        'name': fins.findtext('name'),
        'count': int(fins.findtext('fincount')),
        'root_chord': float(fins.findtext('rootchord')),
        'tip_chord': float(fins.findtext('tipchord')),
        'sweep': float(fins.findtext('sweeplength')),
        'span': float(fins.findtext('height')),
        'thickness': float(fins.findtext('thickness')),
        'offset_from_aft_end': -float(fins.findtext('axialoffset')),
        'tab_height': float(fins.findtext('tabheight')),
        'tab_length': float(fins.findtext('tablength')),
        'material': mat.text,
        'density': float(mat.get('density')),
        'body_radius': radius,
        'rocket_length': length,
    }
    Path('data').mkdir(exist_ok=True)
    Path('data/fin_geometry.json').write_text(json.dumps(fin, indent=2))

    # Saved simulation time series
    sim = root.findall('simulations/simulation')[sim_index]
    branch = sim.find('flightdata/databranch')
    types = branch.get('types').split(',')
    idx = [types.index(k) for k in KEEP]
    motor = root.find('.//motor/designation').text
    out = Path(f'data/openrocket_flight_{motor}.csv')
    with out.open('w', newline='') as f:
        w = csv.writer(f)
        w.writerow(KEEP)
        for p in branch.findall('datapoint'):
            vals = p.text.split(',')
            w.writerow([vals[i] for i in idx])
    print(f"{sim.findtext('name')}: wrote {out} and data/fin_geometry.json")


if __name__ == '__main__':
    main(sys.argv[1], int(sys.argv[2]) if len(sys.argv) > 2 else 0)
