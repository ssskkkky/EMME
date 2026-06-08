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
