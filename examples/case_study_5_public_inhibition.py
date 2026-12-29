"""Case study 5: a mechanism chosen from real inhibition measurements.

Question: on a published inhibition dataset, which mechanism do the data support,
and which of the fitted models should not be reported at all?
Input:  data/public/vmkmki.csv (R nlstools package; fetch it first with
        `python examples/fetch_public_data.py`)
Output: examples/case_study_results/case5_public_inhibition.csv
"""

import sys

import pandas as pd
from _case_study_common import RESULTS, ROOT
from enzyme_kinetics import compare_inhibition_models, fit_inhibition

path = ROOT / "data" / "public" / "vmkmki.csv"
if not path.exists():
    sys.exit("Run 'python examples/fetch_public_data.py' first (see that script for the sources).")

data = pd.read_csv(path)
s, i, v = data["S"], data["I"], data["v"]
print(f"{len(data)} measurements, {data['S'].nunique()} substrate and "
      f"{data['I'].nunique()} inhibitor concentrations")

ranking = compare_inhibition_models(s, i, v)
if ranking.attrs.get("excluded_rows"):
    print(ranking.attrs["excluded_rows"])
ranking.to_csv(RESULTS / "case5_public_inhibition.csv", index=False)
print(ranking[["model", "Vmax", "Km", "Ki", "aicc", "delta_aicc", "akaike_weight"]]
      .round(3).to_string(index=False))

print("\nWarnings reported for each fit:")
for _, row in ranking.iterrows():
    print(f"  {row['model']}: {row['note'] or 'none'}")

best = ranking.loc[0, "model"]
fit = fit_inhibition(s, i, v, model=best)
print(f"\nSelected model: {best}")
print(fit.table().round(3).to_string(index=False))
