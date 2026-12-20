"""Process a folder of stations and map PSD-IZ across the survey.

    python examples/survey.py path/to/folder station.xml

The same is available from the command line:

    lfpspy "path/to/folder/*.mseed" --inventory station.xml --out results.csv --figures figures
"""

import sys

import lfpspy as lf

folder = sys.argv[1]
inventory = sys.argv[2] if len(sys.argv) > 2 else None

table = lf.batch(folder, inventory=inventory, figures="figures", n_jobs=4)
table.to_csv("survey_results.csv", index=False)
print(table[["station", "f0_vh_hz", "vh_integral", "psd_iz", "error"]])

# Needs coordinates, which come from the inventory.
if {"latitude", "longitude"} <= set(table.columns):
    lf.plot_map(table, value="psd_iz").savefig("psd_iz_map.png", dpi=150, bbox_inches="tight")
