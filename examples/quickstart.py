"""Process the bundled example station in one call.

Run from the repository root:  python examples/quickstart.py
"""

import matplotlib.pyplot as plt

import lfpspy as lf

# Pass inventory="station.xml" to remove the instrument response and get PSD
# in (m/s)^2/Hz. Without it, values stay in counts.
res = lf.process("data/example_data.mseed", window_length=60, n_vh=1.8)

print(res.attributes)
print(res.vh_report)
print(res.psd_report)
print(res.polarization.summary())

res.plot().savefig("station_spectral.png", dpi=150, bbox_inches="tight")
res.plot_polarization().savefig("station_polarization.png", dpi=150, bbox_inches="tight")
plt.show()
