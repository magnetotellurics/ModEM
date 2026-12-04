#!/usr/bin/env python3
"""
Plot the Q- and C-responses written by FWD1D (OUTPUT_QRESPONSE=.true.) to
<fields_output_file>.<solver>.qresp.

The .qresp file is in the solver's NATIVE e^{-i*omega*t} time convention.
The classical geomagnetic literature (Schmucker, Weidelt, Olsen, Kuvshinov)
uses e^{+i*omega*t}, in which C = h - i*p with h, p > 0 (Im C < 0). The two
are complex conjugates of each other: C_native = conj(C_classical). This
script plots both, and the convention-independent apparent resistivity and
phase:
    rho_a = omega*mu0*|C|^2,    phi = 90 deg + arg(C_classical)
                                    = 90 deg - arg(C_native)     (0..90 deg)

Usage:
  # plot an existing .qresp file (one or several, e.g. S1 and S2 overlaid)
  python tools/plot_qresp.py output/qresp_run.s1.qresp [more.qresp ...]

  # write a log-spaced l=1 source, run FWD1D, then plot
  python tools/plot_qresp.py --run --periods 1,1e5,25 --lmax 3 \
      --layer MTsource/layered.prm --fwd "wsl ./FWD1D"

Options:
  --lmax L        degrees to plot (default: all in the file; with --run, the
                  source degree, default 1)
  --outpng PATH   output figure (default: output/C-response_qresp.png)
"""

import argparse
import shlex
import subprocess
import sys
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

MU0 = 4.0e-7 * np.pi
ROOT = Path(__file__).resolve().parents[1]


def read_qresp(path):
    """Return dict l -> (period_s, Q, C_km), plus the header lines."""
    header, rows = [], []
    with open(path) as f:
        for line in f:
            if line.startswith('#'):
                header.append(line.rstrip())
                continue
            parts = line.split()
            if len(parts) == 6:
                rows.append([float(p) for p in parts])
    a = np.array(rows)
    out = {}
    for l in np.unique(a[:, 1]).astype(int):
        b = a[a[:, 1] == l]
        b = b[np.argsort(b[:, 0])]
        out[l] = (b[:, 0], b[:, 2] + 1j * b[:, 3], b[:, 4] + 1j * b[:, 5])
    return out, header


def write_source(periods, lmax, path):
    """Single-mode source file, coefficient (l=1,m=0)=1, all others 0."""
    with open(path, 'w') as f:
        f.write('Format: harmonic periods {} degree {}\n\n'.format(len(periods), lmax))
        for per in periods:
            f.write('linear degree {} period {:f} secs\n'.format(lmax, per))
            f.write('l\tm\treal\timag\tmin\tmax\n')
            for l in range(lmax + 1):
                ms = [0] + [s * m for m in range(1, l + 1) for s in (1, -1)]
                for m in ms:
                    re = 1.0 if (l == 1 and m == 0) else 0.0
                    f.write('{}\t{}\t{:E}\t{:E}\t-1.000000\t1.000000\tconst\n'.format(l, m, re, 0.0))
            f.write('\n')


def plot(files, lmax_plot, outpng):
    fig, axs = plt.subplots(2, 2, figsize=(11, 8), sharex=True)
    (axC, axQ), (axR, axP) = axs
    styles = ['-', '--', ':', '-.']
    for ifile, path in enumerate(files):
        data, header = read_qresp(path)
        tag = Path(path).name
        ls = styles[ifile % len(styles)]
        for l in sorted(data):
            if lmax_plot and l > lmax_plot:
                continue
            T, Q, C = data[l]
            omega = 2 * np.pi / T
            Ccl = np.conj(C)                       # classical e^{+iwt}
            lab = 'l={} [{}]'.format(l, tag) if len(files) > 1 else 'l={}'.format(l)
            col = 'C{}'.format(l - 1)
            # C-response: native Re/Im, and the classical -Im (= p)
            axC.semilogx(T, C.real, ls, color=col, label='Re C  ' + lab)
            axC.semilogx(T, C.imag, ls, color=col, alpha=0.5, lw=2.5,
                         label='Im C native  ' + lab)
            axC.semilogx(T, Ccl.imag, ls, color=col, alpha=0.5, lw=1, marker='.',
                         label='Im C classical  ' + lab)
            axQ.semilogx(T, Q.real, ls, color=col, label='Re Q  ' + lab)
            axQ.semilogx(T, Q.imag, ls, color=col, alpha=0.5, lw=2.5, label='Im Q native  ' + lab)
            rho = omega * MU0 * np.abs(C * 1e3) ** 2
            phi = 90.0 + np.angle(Ccl, deg=True)
            axR.loglog(T, rho, ls, color=col, label=lab)
            axP.semilogx(T, phi, ls, color=col, label=lab)

    axC.axhline(0, color='k', lw=0.5)
    axC.set_ylabel('C (km)')
    axC.set_title('C-response: native e$^{-i\\omega t}$ (Im>0) vs classical e$^{+i\\omega t}$ (Im<0)',
                  fontsize=9)
    axC.legend(fontsize=7)
    axQ.axhline(0, color='k', lw=0.5)
    axQ.set_ylabel('Q (native)')
    axQ.set_title('Q-response, internal/external (native e$^{-i\\omega t}$)', fontsize=9)
    axQ.legend(fontsize=7)
    axR.set_ylabel(r'$\rho_a=\omega\mu_0|C|^2$ ($\Omega$m)')
    axR.set_xlabel('Period (s)')
    axR.legend(fontsize=7)
    axP.set_ylabel(r'$\phi = 90^\circ + \arg C_{classical}$ (deg)')
    axP.set_xlabel('Period (s)')
    axP.set_ylim(0, 90)
    axP.legend(fontsize=7)
    for ax in axs.flat:
        ax.grid(True, which='both', ls=':', lw=0.5)
    fig.tight_layout()
    Path(outpng).parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(outpng, dpi=150)
    print('Wrote', outpng)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('qresp', nargs='*', help='.qresp file(s) to plot')
    ap.add_argument('--run', action='store_true', help='write a source file and run FWD1D first')
    ap.add_argument('--periods', default='1,1e5,25', help='with --run: Tmin,Tmax,N (log-spaced, s)')
    ap.add_argument('--lmax', type=int, default=None)
    ap.add_argument('--layer', default='MTsource/layered.prm')
    ap.add_argument('--grid', default='MTsource/USA.0.25x0.25.grd',
                    help='with --run: any grid (Q/C do not depend on it; small is fast)')
    ap.add_argument('--fwd', default='./FWD1D', help='FWD1D command, e.g. "wsl ./FWD1D"')
    ap.add_argument('--prefix', default='output/qresp_run')
    ap.add_argument('--outpng', default=str(ROOT / 'output' / 'C-response_qresp.png'))
    args = ap.parse_args()

    files = list(args.qresp)
    if args.run:
        tmin, tmax, n = args.periods.split(',')
        periods = np.logspace(np.log10(float(tmin)), np.log10(float(tmax)), int(n))
        lsrc = args.lmax or 1
        src = 'MTsource/MTsource.qresp.prm'
        write_source(periods, lsrc, ROOT / src)
        (ROOT / Path(args.prefix).parent).mkdir(parents=True, exist_ok=True)
        cmd = shlex.split(args.fwd) + [args.layer, src, args.grid, args.prefix]
        print('Running:', ' '.join(cmd))
        subprocess.run(cmd, check=True, cwd=ROOT, stdout=subprocess.DEVNULL)
        pref = ROOT / args.prefix
        found = sorted(pref.parent.glob(pref.name + '.s?.qresp'), key=lambda p: p.stat().st_mtime)
        if not found:
            sys.exit('FWD1D wrote no .qresp file -- is OUTPUT_QRESPONSE=.true.?')
        files.append(str(found[-1]))
    if not files:
        ap.error('give a .qresp file or --run')
    plot(files, args.lmax, args.outpng)


if __name__ == '__main__':
    sys.exit(main())
