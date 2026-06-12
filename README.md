# EMME
ElectroMagnetic  Multi-model Eigensolver

## Result Viewer

A small Python/Tkinter GUI for inspecting `output.json` files is available at
`tools/result_viewer.py`.

Run it with:

```bash
python3 tools/result_viewer.py path/to/output.json
```

If no path is given, the viewer opens a file picker.

For PIC runs, you can reduce stored history size by setting
`history_output_interval` in the input JSON. A value of `N` writes one field
frame every `N` time steps while still keeping the internal growth-rate
diagnostics at every step.

## PIC Marker Sweep

`tools/pic_marker_sweep.py` runs repeated PIC cases while sweeping
`marker_per_cell`, stores each run in its own directory, and writes an
aggregated `summary.json`.

Example:

```bash
python3 tools/pic_marker_sweep.py test_run/input.json \
  --marker-per-cell 16 32 64 128 256 \
  --repeats 5 \
  --set method="PIC" \
  --plateau-tail 2 \
  --output-dir tmp_marker_sweep
```

Useful options:

- `--set KEY=VALUE` overrides JSON input values such as `npoints=64` or
  `beta_e=0.003`.
- `--group` and `--case-index` select which result entry to summarize when one
  run writes more than one `scan_result`.
- `--resume` reuses existing successful runs under the same output directory.
