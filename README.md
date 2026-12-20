# lfpspy

**Low-frequency passive seismic (LFPS) processing in Python.**
V/H and H/V spectral ratios, vertical PSD and PSD-IZ, Cox et al. (2020) window rejection, polarization analysis, batch processing and survey maps, built on [ObsPy](https://github.com/obspy/obspy).

> Ichsan Hibatullah, [linkedin.com/in/ichsanh24](https://www.linkedin.com/in/ichsanh24). lfpspy started as the processing code of my undergraduate thesis (Skripsi). Version 2.0 is a rewrite; see [what changed](#whats-new-in-20).

## Install

```bash
pip install lfpspy            # once released on PyPI
pip install "lfpspy[excel]"   # adds openpyxl for .xlsx export
```

From source: `pip install git+https://github.com/ichsanhibatullah/lfpspy`. Python 3.10 or newer.

## Quick start

```python
import lfpspy as lf

res = lf.process("data/example_data.mseed", n_vh=1.8)
res.attributes      # f0, V/H integral, PSD-IZ, windows kept
res.plot()          # four-panel figure below
```

![Station 38 spectral analysis](https://raw.githubusercontent.com/ichsanhibatullah/lfpspy/main/docs/station38_spectral.png)

For physical units, pass the station metadata: `lf.process("st.mseed", inventory="st.xml")`. The response is removed and PSD is reported in (m/s)²/Hz, so PSD-IZ can be compared between stations with different sensors.

### Step by step

```python
rec = lf.read("station.mseed", inventory="station.xml")   # Z/N/E picked by channel code
win = lf.window(rec, length=60, overlap=0.5, band=(0.5, 10))

vh = lf.spectral_ratio(win, kind="vh", smoothing=40)       # or kind="hv"
pz = lf.psd(win, component="Z")

vh, vh_report = lf.reject_windows(vh, n=2, band=(1, 6))   # Cox et al. (2020)
pz, pz_report = lf.reject_windows(pz, method="band-power", n=3, band=(1, 4))

attrs = lf.lfps_attributes(vh, pz, vh_band=(1, 6), psd_band=(1, 4))
pol = lf.polarization(lf.window(rec, length=60, band=(1, 4)))
```

### A whole survey

```python
table = lf.batch("survey/*.mseed", inventory="survey.xml", figures="figures", n_jobs=4)
table.to_csv("results.csv", index=False)
lf.plot_map(table, value="psd_iz")
```

Or from the command line:

```bash
lfpspy "survey/*.mseed" --inventory survey.xml --out results.csv --figures figures
```

A station that fails (bad file, missing component) gets a row with the `error` column filled instead of stopping the run.

## What is computed

| Attribute | Definition |
| --- | --- |
| `f0_vh_hz`, `vh_max` | Frequency and amplitude of the V/H peak inside `vh_band` |
| `vh_integral` | Area of the V/H curve above 1 inside `vh_band` |
| `f0_psd_hz`, `psd_max` | Peak of the vertical PSD inside `psd_band` |
| `psd_iz` | Integral of the vertical PSD over `psd_band` (units²) |
| Polarization | Per-window azimuth, dip, rectilinearity (Montalbetti & Kanasewich, 1970), planarity (Jurkevics, 1988), largest eigenvalue; station summary uses axial (180°-periodic) circular statistics |

All curves and attributes use one statistic over the accepted windows (`statistic="lognormal"` by default, i.e. the geometric mean; `"median"` and `"mean"` are available), so values before and after window rejection can be compared directly.

Processing choices live in `lf.Settings`; every field can be passed to `process` or `batch` as a keyword.

## What's new in 2.0

2.0 is a clean break from 1.x. The 1.x code stays available in the git history.

**Fixes that change results**

- PSD is no longer computed on an amplitude-normalised trace. In 1.x each station was rescaled by its own min/max, so PSD-IZ could not be compared between stations and one spike could change it by orders of magnitude.
- Values before and after window rejection use the same statistic and smoothing. In 1.x "before" was the median of unsmoothed PSD and "after" the mean of smoothed PSD.
- Components are selected by channel code, not by their order in the file.
- Any window length works (1.x needed frequency bins to land exactly on the band edges).
- The filter uses the file's sampling rate instead of an assumed 100 Hz.
- PSD uses correct one-sided density scaling with taper correction (integral = variance).
- Window rejection follows Cox et al. (2020): lognormal statistics and relative convergence criteria.
- Azimuth stability uses axial circular variance instead of the linear variance of angles.
- Polarization time axis is in minutes for any window length.

**New**

- Instrument response removal and station coordinates from StationXML.
- `kind="hv"` and four ways to combine horizontals.
- `method="band-power"` window rejection for PSD-IZ.
- `batch`, `plot_map` and a command-line tool.
- Konno-Ohmachi smoothing onto log-spaced frequencies; a full station run is more than twice as fast as 1.x.
- Works with NumPy 2, tested on Python 3.10-3.13, MIT licensed.

**From 1.x to 2.0**

| 1.x | 2.0 |
| --- | --- |
| `Spectral(fname, 60).calculate(...)` | `lf.spectral_ratio(lf.window(lf.read(fname), 60))` and `lf.psd(...)` |
| `WindowReject(fname, 60).calculate(spec, n)` | `lf.reject_windows(spec, n=n, band=...)` |
| `Polarization(fname, 60).calculate(...)` | `lf.polarization(lf.window(rec, 60, band=(1, 4)))` |
| `Result(...).plot_spectral(33 arguments)` | `res.plot()` or `lf.plot_spectra(spec)` |
| `create_df_spectral`, `list_spectral`, `to_excel_spectral` | `lf.batch(...)` returns a DataFrame |

## Development

```bash
pip install -e ".[dev]"
ruff check src tests
pytest
```

The test suite uses synthetic three-component signals with a known resonance and polarization direction, plus a regression test on the bundled station.

## References

- Cox, B. R., Cheng, T., Vantassel, J. P., & Manuel, L. (2020). A statistical representation and frequency-domain window-rejection algorithm for single-station HVSR measurements. *Geophysical Journal International*, 221(3), 2170-2183.
- Konno, K., & Ohmachi, T. (1998). Ground-motion characteristics estimated from spectral ratio between horizontal and vertical components of microtremor. *BSSA*, 88(1), 228-241.
- Montalbetti, J. F., & Kanasewich, E. R. (1970). Enhancement of teleseismic body phases with a polarization filter. *Geophysical Journal International*, 21(2), 119-129.
- Jurkevics, A. (1988). Polarization analysis of three-component array data. *BSSA*, 78(5), 1725-1743.

## License

MIT. See [LICENSE](LICENSE). If you use lfpspy in published work, please cite it ([CITATION.cff](CITATION.cff)).
