"""Run tagged Am-241 row transport; select --pilot for the geometry grid subset."""
import argparse
from concurrent.futures import ThreadPoolExecutor
import csv
from itertools import product
import json
import math
from pathlib import Path
import subprocess

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]


def pad_catalog():
    with (ROOT/'studies/alpha_array/config/array_98ch.csv').open() as f:
        next(f)
        return {r['channel']: (float(r['x_mm']), float(r['y_mm'])) for r in csv.DictReader(f)}


def geometry(scan):
    pads = pad_catalog()
    a, b, c = (pads[scan[k]] for k in ('exit_pad', 'exit_toward_edge_pad', 'aim_pad'))
    length = math.dist(a, b)
    if not math.isclose(length, 12., abs_tol=.01):
        raise ValueError('The named edge pads are not adjacent')
    u = tuple((p+q)/2 - scan['edge_offset_mm']*(q-p)/length for p, q in zip(a, b))
    azimuth = math.degrees(math.atan2(c[1]-u[1], c[0]-u[0]))
    row = scan['signal']
    if len(row)!=7 or len(set(row))!=7:
        raise ValueError('Expected seven distinct signal pads')
    veto = sorted(k for k in pads if k not in row and any(
        math.isclose(math.dist(pads[k], pads[s]), 12., abs_tol=.01) for s in row))
    return u, azimuth, veto


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('output', type=Path)
    p.add_argument('--config', type=Path, default=HERE/'row-scan.json')
    p.add_argument('--binary', type=Path, required=True)
    p.add_argument('--events', type=int, required=True)
    p.add_argument('--workers', type=int, default=4)
    p.add_argument('--pilot', action='store_true')
    args = p.parse_args()
    if min(args.events, args.workers) < 1:
        p.error('events/workers must be positive')
    scan = json.loads(args.config.read_text())
    base = json.loads((HERE/'paper-ne1100.json').read_text())
    base.pop('paper_density_g_cm3')
    material = scan['material']
    if material == 'paper':
        base['paper_density_g_cm3'] = scan['paper_density_g_cm3']
    (x, y), phi, veto = geometry(scan)
    base.update(collimator_material=material, bore_exit_x_mm=x, bore_exit_y_mm=y,
                slit_tilt_azimuth_deg=phi, record_primary_alpha_path=True)
    axes = [scan[k] for k in ('thickness_mm','diameter_mm','pressure_mbar')]
    angles = scan.get('bore_elevation_deg',[base['slit_tilt_deg']])
    if not angles or not all(0 < v <= 90 for v in angles):
        p.error('bore elevations must be in (0, 90] degrees from the cathode plane')
    scan['bore_elevation_deg'] = angles
    points = list(product(*axes, angles))
    if len(points) != len(set(points)):
        p.error('duplicate points')
    chosen = set(product(*[(min(v),max(v)) for v in axes])) | {(0.9,0.5,950)}
    binary = args.binary.resolve(strict=True)
    output = args.output.resolve()
    output.mkdir(parents=True)
    (output/'scan.json').write_text(json.dumps(dict(scan, events=args.events, pilot=args.pilot,
        veto=veto, exit_xy_mm=[x,y], azimuth_deg=phi), indent=2)+'\n')

    def run(index_point):
        i, (t, d, p, angle) = index_point
        case = output/f't{t:g}-d{d:g}-p{p}-a{angle:g}'
        case.mkdir()
        cfg = dict(base, cathode_thickness_cm=t/10, slit_hole_diameter_mm=d,
                   tpc_length_cm=(scan['drift_mm']+t)/10+base['anode_thickness_cm'],
                   gas_pressure_bar=p/1000, slit_tilt_deg=angle)
        config = case/'detector.json'
        config.write_text(json.dumps(cfg, indent=2)+'\n')
        seed = (62900000 if args.pilot else 63000000)+i
        cmd = [str(binary),str(config),str(case/'transport'),'tagged',str(args.events),str(seed)]
        (case/'command.json').write_text(json.dumps(cmd)+'\n')
        with (case/'transport.log').open('w') as log:
            subprocess.run(cmd, stdout=log, stderr=subprocess.STDOUT, check=True)
        events = case/'transport/events.csv'
        with events.open() as f:
            rows = list(csv.DictReader(f))
        if len(rows)!=args.events or len({r['event_id'] for r in rows})!=args.events:
            raise ValueError(f'Unexpected event count or duplicate IDs: {case}')
        print(case.name, sum(int(r['entered']) for r in rows), '/', len(rows), flush=True)
        (case/'transport.complete').touch()

    with ThreadPoolExecutor(args.workers) as pool:
        list(pool.map(run, ((i,v) for i,v in enumerate(points) if not args.pilot or v[:3] in chosen)))


if __name__ == '__main__':
    main()
