"""Case study 6: Michaelis-Menten parameters from real measurements.

Question: on a classic experimental dataset, do the fitted parameters agree with an
independent fit, and do the intervals separate the two treatments?
Input:  data/public/puromycin.csv (R datasets package; fetch it first with
        `python examples/fetch_public_data.py`)
Output: examples/case_study_results/case6_puromycin.csv
"""

import sys

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from _case_study_common import RESULTS, ROOT
from enzyme_kinetics import batch_michaelis_menten

path = ROOT / "data" / "public" / "puromycin.csv"
if not path.exists():
    sys.exit("Run 'python examples/fetch_public_data.py' first (see that script for the sources).")

data = pd.read_csv(path)
fits = batch_michaelis_menten(data, group_by="state", substrate="conc", velocity="rate")

# Independent check: the same model fitted on the log scale with a different optimiser,
# so agreement is not simply the same code run twice.
checks = []
for state, group in data.groupby("state"):
    x, y = group["conc"].to_numpy(float), group["rate"].to_numpy(float)
    solution = least_squares(lambda t: np.exp(t[0]) * x / (np.exp(t[1]) + x) - y,
                             np.log([y.max(), np.median(x)]), xtol=1e-15, ftol=1e-15)
    vmax, km = np.exp(solution.x)
    checks.append({"state": state, "Vmax_independent": vmax, "Km_independent": km})

table = fits.merge(pd.DataFrame(checks), on="state")
table["Vmax_rel_diff"] = abs(table["Vmax"] - table["Vmax_independent"]) / table["Vmax"]
table["Km_rel_diff"] = abs(table["Km"] - table["Km_independent"]) / table["Km"]
table.to_csv(RESULTS / "case6_puromycin.csv", index=False)

print(table[["state", "n", "Vmax", "Vmax_ci_low", "Vmax_ci_high",
             "Km", "Km_ci_low", "Km_ci_high", "r_squared"]].round(4).to_string(index=False))
print(f"\nLargest relative difference from the independent fit: "
      f"{max(table['Vmax_rel_diff'].max(), table['Km_rel_diff'].max()):.2e}")

treated = table.set_index("state").loc["treated"]
untreated = table.set_index("state").loc["untreated"]
print("\nVmax intervals overlap:" if treated["Vmax_ci_low"] <= untreated["Vmax_ci_high"]
      else "\nVmax intervals do not overlap:",
      f"treated {treated['Vmax_ci_low']:.1f} to {treated['Vmax_ci_high']:.1f}, "
      f"untreated {untreated['Vmax_ci_low']:.1f} to {untreated['Vmax_ci_high']:.1f}")
print("Km intervals overlap:" if treated["Km_ci_low"] <= untreated["Km_ci_high"]
      else "Km intervals do not overlap:",
      f"treated {treated['Km_ci_low']:.4f} to {treated['Km_ci_high']:.4f}, "
      f"untreated {untreated['Km_ci_low']:.4f} to {untreated['Km_ci_high']:.4f}")
