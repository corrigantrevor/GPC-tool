# gpc_tool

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
and download the overlay (PNG or TIFF at 300 or 600 dpi, or vector SVG or PDF), the summary and every cleaned CSV as one zip. A separate button
downloads just the normalized curves as a CSV for JMP, Excel, Origin or Prism, either wide (a time column plus one
column per run, headed with its legend name) or long (Run, Time, Normalized RI, the JMP stacked layout), over
the plot range or the full processed range, optionally with elution volume and PEG-equivalent log M columns.

```bash
streamlit run app.py
```

To host it on Streamlit Community Cloud, point a new app at this repository with `app.py` as the main file
(an app pointed at `gpc_tool/__main__.py` also works: that file starts the same web app when Streamlit runs it).
The lab PEG/PEO calibration is built in; a different curve can be uploaded as a JSON file.

## What it does to each run

1. **Reads** the RI section of the export (the Auto-inject section is ignored). Plain two-column CSVs also work.
2. **Time standardization.** Finds the negative system (solvent) peak near 35 min, fits its minimum to
   sub-sample precision, and stretches the run's time axis by 35.00 / (peak time) so that peak sits at
   exactly 35.00 min (`align = "scale"`, the default). A small flow-rate drift moves every peak by the same
   fraction, so scaling corrects it; on the six PEG standards runs it cut the calibration error from 6.5% to
   5.3% and brought the two 18,600 Da standards (different kits, different days) to within 0.02 min.
   `align = "shift"` adds a constant offset instead, and `align = "none"` skips alignment.
   Runs whose system peak is more than 1 min from 35 are left unaligned and flagged.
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
vs scale-aligned retention time at 0.4 mL/min, R² 0.99945, RMS error 5.3%). Use it with:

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
standards were shot (or 35.0 if the standards were processed through this tool), and `alignment` to
`"scale"` or `"shift"` to match. The tool warns when the calibration and the settings disagree.

The lab curve (`peg_calibration_0p4mLmin.json`) comes from the six raw ReadyCal standards runs in
`peg_standards_raw/`: each apex is measured in its own run and scaled by that run's system peak, and Mp, Mw
and Mn are from the kit certificates (lots peokitr1-08 and pegkitr1sa-07). 21 standards, 4th order,
R² 0.99945, RMS error 5.3%, valid 15.75–28.59 min. The 1,010,000 Da black-cap standard is not resolved from
the exclusion region and is left out. `python tools/check_peg_standards.py peg_standards_raw` rebuilds the
comparison. Molar masses outside the
standards' time range are flagged as extrapolated.

## Tools

- `tools/jrp_to_csv.py` pulls the data table out of a JMP `.jrp` (reads values only, runs nothing).
- `tools/compare_reference.py` checks tool output against a hand-normalized JMP set.
- `tools/check_peg_standards.py` measures the standards' apex and system-peak times in raw standards runs and
  compares raw, shifted and scaled calibration fits.
