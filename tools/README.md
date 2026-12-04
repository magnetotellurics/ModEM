fwd1d_c_response helper

This folder contains `fwd1d_c_response.py`: a helper script that writes a multi-period
source file, runs `FWD1D`, parses the produced `.surface` output, computes the
C-response `C = Z_e/(i*omega*mu0)` and saves `output/C-response.png`.

Example (native/UNIX-like):

```
cd ModEM-global1d
python3 tools/fwd1d_c_response.py --periods 3.98,10,31.6,100,316,1000 \
  --layer MTsource/layered.prm --grid MTsource/global.1.0x1.0.grd \
  --outdir output --fwd ./FWD1D
```

If `FWD1D` is only runnable under WSL from Windows, prefix the command with `wsl`:

```
wsl bash -lc "cd /mnt/c/Users/Anna\ Kelbert/Developer/ModEM-global1d && python3 tools/fwd1d_c_response.py \
  --periods 3.98,10,31.6,100,316,1000 --layer MTsource/layered.prm --grid MTsource/global.1.0x1.0.grd \
  --outdir output --fwd ./FWD1D"
```

Notes:
- The script picks the equator cell (latitude=0) from the `.surface` file. Change
  `select_equator_row()` in the script if you want a different location.
- The script assumes `FWD1D` writes a `.surface` file; if you changed `OUTPUT_CONVENTION`
  or other options, verify the filenames in the working directory.

plot_qresp helper (preferred)
-----------------------------

`plot_qresp.py` plots the Q- and C-responses that `FWD1D` writes directly when
`OUTPUT_QRESPONSE=.true.` (the default): `<fields_output_file>.<solver>.qresp`,
one row per (period, degree l). These come straight from the radial solution
(`qResponse1d` / `qResponse1d_s2`), so no field extraction at a surface point is
needed and all degrees are available.

```
python tools/plot_qresp.py output/qresp_run.s1.qresp            # plot an existing file
python tools/plot_qresp.py --run --periods 1,1e5,26 --lmax 3 --fwd "wsl ./FWD1D"
```

The `.qresp` values are in the native e^{-i omega t} convention, i.e. the complex
conjugates of the classical e^{+i omega t} values (C = h - i p). The figure shows
native and classical Im C, Q, and rho_a = omega mu0 |C|^2 and phi = 90 deg + arg C_classical.

Note: `fwd1d_c_response.py` above reads only the newest `.surface` file and reuses
it for every period, so its multi-period curve is not correct; use `plot_qresp.py`.
It also defines C = Z_e/(i omega mu0), which has the wrong sign for the native
convention: there E_phi/H_theta = -i omega mu0 C.
