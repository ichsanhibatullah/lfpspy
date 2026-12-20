"""The same workflow as quickstart.py, one step at a time, with every choice visible."""

import lfpspy as lf

rec = lf.read("data/example_data.mseed")              # Z, N, E picked by channel code
win = lf.window(rec, length=60, overlap=0.5, band=(0.5, 10))

vh = lf.spectral_ratio(win, kind="vh", horizontal="geometric-mean", smoothing=40)
pz = lf.psd(win, component="Z", smoothing=40)

# Cox et al. (2020) frequency-domain window rejection, lognormal statistics.
vh_clean, vh_report = lf.reject_windows(vh, n=1.8, band=(1, 6))
# For PSD-IZ, rejecting loud windows by band power is often the better choice.
pz_clean, pz_report = lf.reject_windows(pz, method="band-power", n=3, band=(1, 4))

attrs = lf.lfps_attributes(vh_clean, pz_clean, vh_band=(1, 6), psd_band=(1, 4))
print(attrs.to_dict())

# Polarization in the anomaly band.
pol = lf.polarization(lf.window(rec, length=60, band=(1, 4)))
print(pol.summary())

fig = lf.plot_spectra(vh_clean, band=(1, 6), n_std=1.8)
fig.savefig("vh_after_rejection.png", dpi=150, bbox_inches="tight")
