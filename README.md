# GPC tool

Cleans, time-aligns and normalizes raw GPC dRI exports (ASTRA "differential refractive index data:" CSVs)
so runs on the same column, solvent and flow rate can be overlaid and compared across shoots.

## Quick start

```bash
pip install -r requirements.txt
python -m gpc_tool path/to/raw_exports -o gpc_output
python -m gpc_tool run1.csv run2.csv -o gpc_output -l labels.csv -c example_config.toml
```

Inputs can be files or folders (every `.csv` in a folder is read).

## Web app

The same tool as a page: upload raw exports, rename runs and pick colours and line styles, change any setting,
and download the overlay (PNG or editable SVG), the summary and every cleaned CSV as one zip.

```bash
streamlit run app.py
```

To host it on Streamlit Community Cloud, point a new app at this repository with `app.py` as the main file.
The lab PEG/PEO calibration is built in; a different curve can be uploaded as a JSON file.

## What it does to each run

1. **Reads** the RI section of the export (the Auto-inject section is ignored). Plain two-column CSVs also work.
2. **Time standardization.** Finds the negative system (solvent) peak near 35 min, fits its minimum to
   sub-sample precision, and shifts the run so that peak sits at exactly 35.00 min. This removes
   flow-rate and injection-timing drift between shoots. `align = "none"` skips the shift.
   Shifts over 1 min are refused and flagged.
3. **Common grid.** Every run is resampled onto the same time points (10 to 40 min, native 0.008772 min step),
   so all runs line up row for row.
4. **Baseline.** Straight line through two flat regions, 11.5–14 min and 37.5–40 min, then subtracted.
   `baseline = "constant"` uses only the pre-peak region, as the earlier JMP workflow did.
5. **Normalization.** Peak maximum between 15 and 28 min set to 1 (as on the slides). `"area"` is also available.
6. **Molar mass (optional).** With `--calibration cal.json` it adds log10(M) to every row and Mn, Mw, Mp, Đ
   to the summary, from a PEG standards curve. See `calibration_template.json`.

## Outputs

| File | Contents |
|---|---|
| `gpc_overlay.png` / `.svg` | Overlay in slide style (SVG text stays editable in PowerPoint) |
| `gpc_qc.png` | Per-run check: raw trace, baseline, baseline windows, marker position, shift applied |
| `gpc_normalized_wide.csv` | Time column plus one normalized column per run (Excel / PowerPoint charts) |
| `gpc_normalized_long.csv` | ID, time, corrected dRI, normalized RI (JMP Graph Builder layout) |
| `gpc_summary.csv` | Per run: shift, marker time, peak time, height, area, noise, S/N, MW if calibrated |
| `runs/<label>_clean.csv` | Full per-run table: aligned time, raw, baseline, corrected, normalized |
| `settings_used.json` | Exact settings for the batch, for your notebook |

## Settings

Copy `example_config.toml`, change what you need, pass it with `-c`. Rename runs and set colours with a
labels CSV (`labels_template.csv`, columns file, label, color, linestyle; linestyle can be `-`, `--`, `:` or `-.`).

## Calibration

`peg_calibration_0p4mLmin.json` holds the lab's PEG/PEO curve (21 PSS standards, 0.232–478 kDa, 4th-order fit
vs retention time at 0.4 mL/min, R² 0.99915, RMS error 6.4%). Use it with:

```bash
python -m gpc_tool raw_folder -o out --calibration peg_calibration_0p4mLmin.json
```

The per-run tables then carry elution volume and log10 M (PEG-equivalent; blank outside 15.85–28.77 min,
where the fit has no standards), and the summary carries Mn, Mw, Mp and Đ integrated over `mw_limits`
(16–28 min by default). For non-PEG polymers these are PEG-equivalent values, not absolute masses.

To build a new curve:

`calibration_template.json` takes either fitted coefficients (log10 M = a0 + a1·t + a2·t² + a3·t³) or a table
of standard peak times and Mp values, which the tool fits (order 3 by default) and reports R².
The curve's times must be on the same aligned axis: set `marker_time` to where the system peak sat when the
standards were shot (or 35.0 if the standards were processed through this tool). Molar masses outside the
standards' time range are flagged as extrapolated.

## Tools

- `tools/jrp_to_csv.py` pulls the data table out of a JMP `.jrp` (reads values only, runs nothing).
- `tools/compare_reference.py` checks tool output against a hand-normalized JMP set.
