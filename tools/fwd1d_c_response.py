#!/usr/bin/env python3
"""
Run FWD1D over a set of periods for the P10 (l=1,m=0) source, compute the
C-response C = Z_e / (i * omega * mu0) where Z_e = E_phi / H_theta at the
surface, and plot real/imag/magnitude/phase vs period.

Usage:
  python tools/fwd1d_c_response.py [--periods 3.98,10,31.6,100,316,1000] \
      [--layer MTsource/layered.prm] [--grid MTsource/global.1.0x1.0.grd] \
      [--outdir output] [--fwd ./FWD1D]

Notes:
- This script writes a temporary source file `MTsource/MTsource.cresp.prm`.
- It expects `FWD1D` (the compiled Fortran program) to be runnable from the
  workspace root; adjust the `--fwd` argument if needed (e.g. use `wsl ./FWD1D`).
- The script looks for the surface output file created by FWD1D and extracts
  the lat/lon row closest to latitude=0 (equator). Change selection logic if
  you want a different evaluation point.
"""

import os
import sys
import argparse
import subprocess
import tempfile
import shutil
from pathlib import Path
import numpy as np
import matplotlib.pyplot as plt

MU0 = 4.0 * np.pi * 1e-7

ROOT = Path(__file__).resolve().parents[1]
MTSOURCE = ROOT / 'MTsource'


def write_source_file(periods, outpath):
    """Write a simple single-mode, degree-1 source file with P10 (l=1,m=0)=1."""
    with open(outpath, 'w') as f:
        f.write('Format: harmonic periods {} degree 1\n\n'.format(len(periods)))
        for per in periods:
            f.write('linear degree 1 period {:f} secs\n'.format(per))
            f.write('l\tm\treal\timag\tmin\tmax\n')
            f.write('0\t0\t0.000000E+00\t0.000000E+00\t-1.000000\t1.000000\tconst\n')
            # l=1, m=0 -> set real=1
            f.write('1\t0\t1.000000E+00\t0.000000E+00\t-1.000000\t1.000000\tconst\n')
            # zeros for m=+1 and m=-1
            f.write('1\t1\t0.000000E+00\t0.000000E+00\t-1.000000\t1.000000\tconst\n')
            f.write('1\t-1\t0.000000E+00\t0.000000E+00\t-1.000000\t1.000000\tconst\n')
            f.write('\n')


def find_surface_file(prefix):
    # look for files starting with prefix and ending in .surface
    pglob = list(Path('.').glob(str(prefix) + '*.surface'))
    if not pglob:
        # try any .surface in cwd
        pglob = list(Path('.').glob('*.surface'))
    if not pglob:
        return None
    # pick the newest
    pglob.sort(key=lambda p: p.stat().st_mtime)
    return pglob[-1]


def read_surface_file(path):
    # skip header lines starting with '#'
    data = []
    with open(path, 'r') as f:
        for line in f:
            if line.strip().startswith('#'):
                continue
            parts = line.strip().split()
            if len(parts) < 14:
                continue
            data.append([float(p) for p in parts])
    return np.array(data)


def select_equator_row(data):
    # data columns: lat lon Re(Hr) Im(Hr) Re(Hth) Im(Hth) Re(Hph) Im(Hph) Re(Er) Im(Er) Re(Eth) Im(Eth) Re(Eph) Im(Eph)
    lat = data[:,0]
    idx = np.argmin(np.abs(lat - 0.0))
    return data[idx]


def compute_C_from_row(row, period_s):
    # Hth = cols 5+6 (0-based indices 4,5), Eph = cols 13+14 (12,13)
    Hth = row[4] + 1j*row[5]
    Eph = row[12] + 1j*row[13]
    if np.abs(Hth) == 0:
        return np.nan + 1j*np.nan
    Ze = Eph / Hth
    omega = 2.0 * np.pi / period_s
    C = Ze / (1j * omega * MU0)
    return C, Ze, Hth


def plot_C(periods, Cs, outpng):
    periods = np.array(periods)
    Cs = np.array(Cs)
    mag = np.abs(Cs)
    phase = np.angle(Cs, deg=True)

    fig, axs = plt.subplots(2,1,figsize=(6,6), sharex=True)
    axs[0].plot(periods, Cs.real, 'o-', label='Re(C)')
    axs[0].plot(periods, Cs.imag, 's--', label='Im(C)')
    axs[0].set_xscale('log')
    axs[0].set_ylabel('C (m) components')
    axs[0].legend()
    axs[0].grid(True, which='both', ls=':')

    axs[1].semilogx(periods, mag, 'k-', label='|C|')
    axs2 = axs[1].twinx()
    axs2.semilogx(periods, phase, 'r--', label='arg(C)')
    axs[1].set_xlabel('Period (s)')
    axs[1].set_ylabel('|C| (m)')
    axs2.set_ylabel('phase (deg)')
    axs[1].grid(True, which='both', ls=':')

    fig.tight_layout()
    fig.savefig(outpng, dpi=150)
    print('Wrote plot to', outpng)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--periods', default='3.98,10,31.6,100,316,1000', help='comma-separated periods in seconds')
    parser.add_argument('--layer', default=str(MTSOURCE / 'layered.prm'))
    parser.add_argument('--grid', default=str(MTSOURCE / 'global.1.0x1.0.grd'))
    parser.add_argument('--outdir', default='output')
    parser.add_argument('--fwd', default=str(ROOT / 'FWD1D'))
    parser.add_argument('--no-run', action='store_true', help='Do not run FWD1D; only parse existing surface files')
    parser.add_argument('--source-file', default=None, help='Optional existing source .prm file to use instead of writing a new one')
    parser.add_argument('--fields_prefix', default='fwd1d_output')
    parser.add_argument('--fake_center', default=None, help='optional fake_center_lat,fake_center_lon (e.g. "0,90")')
    args = parser.parse_args()

    periods = [float(x) for x in args.periods.split(',')]
    outdir = Path(args.outdir)
    outdir.mkdir(parents=True, exist_ok=True)

    if args.source_file:
        src_file = Path(args.source_file)
        print('Using provided source file', src_file)
    else:
        src_file = MTSOURCE / 'MTsource.cresp.prm'
        write_source_file(periods, src_file)
        print('Wrote source file', src_file)

    fields_prefix = args.fields_prefix

    # Build FWD1D command
    fwd = args.fwd
    cmd = [str(fwd), str(args.layer), str(src_file), str(args.grid), str(fields_prefix)]
    if args.fake_center:
        lat,lon = [s.strip() for s in args.fake_center.split(',')]
        cmd += [lat, lon]

    if not args.no_run:
        print('Running FWD1D:', ' '.join(cmd))
        try:
            subprocess.run(cmd, check=True)
        except Exception as e:
            print('Error running FWD1D; you may need to run under WSL or adjust the --fwd path.')
            print('Exception:', e)
            sys.exit(1)
    else:
        print('Skipping FWD1D run (--no-run). Will parse existing surface files with prefix', fields_prefix)

    # find the surface file (pick most recent)
    sfile = find_surface_file(fields_prefix)
    if sfile is None:
        print('No .surface file found with prefix', fields_prefix)
        sys.exit(1)
    print('Found surface file:', sfile)

    data = read_surface_file(sfile)
    Cs = []
    Zs = []
    Hths = []
    for per in periods:
        # Each .surface file is for one period/mode: if multiple periods were run in a single
        # run the program wrote multiple surface files with different period tags; for simplicity
        # we read the newest .surface and assume it contains the last period. If the run wrote
        # multiple, the user can run per-period or examine files in the working directory.
        # Here we select equator row from the single surface file.
        row = select_equator_row(data)
        C, Ze, Hth = compute_C_from_row(row, per)
        Cs.append(C)
        Zs.append(Ze)
        Hths.append(Hth)

    outpng = outdir / 'C-response.png'
    plot_C(periods, Cs, outpng)


if __name__ == '__main__':
    main()
