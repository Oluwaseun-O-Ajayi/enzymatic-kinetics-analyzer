"""Shared helpers for the case-study scripts."""

from pathlib import Path
import sys
import warnings

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
warnings.filterwarnings("ignore", category=RuntimeWarning)

DATA = ROOT / "data"
RESULTS = Path(__file__).resolve().parent / "case_study_results"
RESULTS.mkdir(exist_ok=True)

# True parameters used to simulate the bundled data (see examples/make_example_data.py)
TRUE_MM = {("EnzA", "pH7"): (1.0, 5.0), ("EnzA", "pH8"): (1.4, 3.0),
           ("EnzB", "WT"): (0.8, 10.0), ("EnzB", "Mutant"): (0.8, 25.0)}
TRUE_INHIBITION = {"Vmax": 12.0, "Km": 4.0, "Ki": 2.5, "mechanism": "competitive"}


def save(table, filename: str):
    """Write a case-study result table to `case_study_results/`.

    Floating-point columns are rounded to six significant figures first. Iterative
    fitting converges to slightly different last digits from run to run, depending on
    the BLAS build and the order in which the fits run, so writing full precision makes
    the saved results differ on every run. Six significant figures is far beyond the
    precision of any parameter reported here and makes the files reproducible.
    """
    rounded = table.copy()
    for column in rounded.select_dtypes("number"):
        rounded[column] = [float(f"{value:.6g}") for value in rounded[column]]
    rounded.to_csv(RESULTS / filename, index=False)
    return rounded
