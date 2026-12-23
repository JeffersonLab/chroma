#!/usr/bin/env python3
"""Run a one-rank 4³ × 16 Pfaffian measurement in a fresh directory."""

import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time
import xml.etree.ElementTree as ET


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--chroma', type=Path, required=True)
    parser.add_argument('--redstar', type=Path, required=True, help='Redstar source checkout')
    parser.add_argument('--map', type=Path, required=True, help='Version 2 or 3 corr_pfaffian_map.bin')
    parser.add_argument('--output', type=Path, required=True, help='New run directory')
    parser.add_argument('--t-origin', type=int, choices=range(16), default=0)
    parser.add_argument('--propagator-lookup', choices=('redstar', 'direct'), default='redstar',
                        help='Prefer the reversed key (Redstar) or direct estimate (CORR_SUPERB)')
    source = parser.add_mutually_exclusive_group(required=True)
    source.add_argument('--database-dir', type=Path, help='Kanoni data with colorvec.mod and SDBs')
    source.add_argument('--on-demand', action='store_true',
                        help='Generate color vectors and use the Clover solver with empty SDB lists')
    parser.add_argument('--reference', type=Path, help='Wick correlator SDB for the identical inputs')
    parser.add_argument('--input', type=Path, help='Redstar compiler XML defining Nt_corr and expected keys')
    parser.add_argument('--dbutil', type=Path)
    parser.add_argument('--exporter', type=Path)
    args = parser.parse_args()
    checks = (args.input, args.dbutil, args.exporter)
    if (args.reference or any(checks)) and not all(checks):
        parser.error('readback needs --input, --dbutil and --exporter')

    roper = args.redstar.resolve() / 'docs/roper'
    out = args.output.resolve()
    out.mkdir(parents=True, exist_ok=False)
    env = dict(os.environ, OMP_DYNAMIC='false', VECLIB_MAXIMUM_THREADS='1', OPENBLAS_NUM_THREADS='1')
    env.setdefault('OMP_NUM_THREADS', '4')
    runs = []

    def measure(stem, tree):
        tree.find('Param/nrow').text = '4 4 4 16'
        tree.write(out / f'{stem}.ini.xml', encoding='utf-8', xml_declaration=True)
        command = [str(args.chroma.resolve()), '-i', f'{stem}.ini.xml', '-o', f'{stem}.out.xml']
        start = time.monotonic()
        with (out / f'{stem}.log').open('x') as log:
            result = subprocess.run(command, cwd=out, env=env, stdout=log, stderr=subprocess.STDOUT)
        runs.append(dict(command=command, returncode=result.returncode,
                         seconds=time.monotonic() - start, threads=env['OMP_NUM_THREADS']))
        (out / 'run.json').write_text(json.dumps(runs, indent=2) + '\n')
        result.check_returncode()
        if 'CHROMA: ran successfully' not in (out / f'{stem}.log').read_text():
            raise ValueError(f'Chroma did not finish {stem}')
        return ET.parse(out / f'{stem}.out.xml')

    tree = ET.parse(roper / 'chroma/corr_superb.ini.xml')
    measurements = tree.find('Param/InlineMeasurements')
    del measurements[1:]
    measurement = measurements[0]
    measurement.find('Name').text = 'PFAFFIAN_SUPERB'
    param = measurement.find('Param')
    param.find('t_origin').text = str(args.t_origin)
    # Cached runs can take the window from the map. On-demand color vectors
    # need it in advance, so retain the template window without a compiler XML.
    samples = int(param.findtext('Nt_forward')) if args.on_demand else 0
    if args.input:
        samples = int(ET.parse(args.input).findtext('Param/Nt_corr', '0'))
        if not 1 <= samples <= 16:
            raise ValueError('Expected Nt_corr between 1 and 16')
    param.find('Nt_forward').text = str(samples)
    ET.SubElement(param, 'propagator_lookup').text = args.propagator_lookup
    for name in ('average_1pt_diagrams', 'zeroUnsmearedGraphsP'):
        if param.find(name) is None:
            ET.SubElement(param, name)
        param.find(name).text = 'false'
    named = measurement.find('NamedObject')
    plan = named.find('corr_graph_file')
    plan.tag = 'corr_pfaffian_file'
    plan.text = str(args.map.resolve(strict=True))
    named.find('corr_file').text = 'pfaffian.sdb'
    if args.on_demand:
        color = ET.parse(roper / 'chroma/colorvec.ini.xml')
        color.find('Param/InlineMeasurements/elem/Param/t_start').text = str(args.t_origin)
        color.find('Param/InlineMeasurements/elem/Param/Nt_forward').text = str(samples)
        measure('colorvec', color)
    else:
        data = args.database_dir.resolve()
        named.find('colorvec_files/elem').text = str((data / 'colorvec.mod').resolve(strict=True))
        param.remove(param.find('flavor_to_prop'))
        for tag, filename in [('props', 'prop.sdb'), ('mesons', 'meson.deriv.sdb'),
                              ('baryons', 'baryon.sdb')]:
            ET.SubElement(param.find(tag), 'elem').text = str((data / filename).resolve(strict=True))
    report = measure('pfaffian', tree)
    reported = int(report.findtext('.//PfaffianSuperb/samples', '0'))
    if not 1 <= reported <= 16 or (samples and reported != samples) or not (out / 'pfaffian.sdb').is_file():
        raise ValueError('Unexpected Pfaffian time count or missing correlator output')
    if args.database_dir:
        log = (out / 'pfaffian.log').read_text()
        if 'Time to read 10 colorvecs' in log or 'CG_SOLVER:' in log:
            raise ValueError('Incomplete cached tensors, Chroma needed on-demand data')
    if args.reference:
        subprocess.run([sys.executable, roper / 'compare_pfaffian.py', args.reference,
                        out / 'pfaffian.sdb', '--input', args.input, '--dbutil', args.dbutil,
                        '--exporter', args.exporter, '--output', out / 'comparison'], check=True)
    elif args.input:
        # Reuse the independent SUNClass key and numbered-series checks when
        # the newly solved run has no matching Wick database.
        sys.path.insert(0, str(roper))
        sys.dont_write_bytecode = True
        from compare_pfaffian import key, read_database
        args.output = out / 'readback'
        args.output.mkdir()
        entries = ET.parse(args.input).findall('NPointList/elem')
        expected = {key(entry) for entry in entries}
        if not entries or len(entries) != len(expected):
            raise ValueError('Expected a nonempty and unique NPointList')
        metadata, values = read_database(args, 'pfaffian', out / 'pfaffian.sdb', expected, reported)
        if metadata['lattSize'].split() != ['4', '4', '4', '16'] or \
           int(metadata['t_origin']) != args.t_origin or metadata['ensemble'] != param.findtext('ensemble'):
            raise ValueError('Unexpected correlator database metadata')
        summary = dict(metadata=metadata, keys=len(values), finite_complex_samples=reported * len(values),
                       max_abs=max(abs(z) for row in values.values() for z in row))
        (args.output / 'readback.json').write_text(json.dumps(summary, indent=2) + '\n')
    print(out)


if __name__ == '__main__':
    main()
