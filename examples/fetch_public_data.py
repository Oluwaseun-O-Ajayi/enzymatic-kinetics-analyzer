"""Download the two public experimental datasets used by case studies 5 and 6.

The files are not redistributed with this package: they belong to GPL-licensed R
packages, while this package is MIT licensed, so they are fetched from their sources
into `data/public/` (which is not tracked by git).

    Puromycin   R `datasets` package (GPL-2 | GPL-3), via the Rdatasets archive.
                Initial reaction rates of a Puromycin-treated and an untreated enzyme
                preparation; 23 measurements at six substrate concentrations.
    vmkmki      R `nlstools` package (GPL-3), provided by INRA UMR1233 and distributed
                with that package. Rates at five nonzero substrate concentrations and
                six inhibitor concentrations, in duplicate, plus zero-substrate rows.
                The package documentation does not name the enzyme or the units.

Run:

    python examples/fetch_public_data.py

Reading `vmkmki` needs pyreadr, because the file is an R binary:

    pip install ".[realdata]"
"""

import sys
import urllib.error
import urllib.request
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
PUBLIC = ROOT / "data" / "public"

PUROMYCIN_URL = ("https://raw.githubusercontent.com/vincentarelbundock/Rdatasets/master/"
                 "csv/datasets/Puromycin.csv")
VMKMKI_URL = "https://raw.githubusercontent.com/cran/nlstools/master/data/vmkmki.rda"


def _download(url: str, target: Path) -> bool:
    if target.exists():
        print(f"already present: {target.relative_to(ROOT)}")
        return True
    try:
        with urllib.request.urlopen(url, timeout=60) as response:
            target.write_bytes(response.read())
    except (urllib.error.URLError, TimeoutError, OSError) as exc:
        print(f"could not download {url}: {exc}")
        return False
    print(f"written: {target.relative_to(ROOT)}")
    return True


def main() -> int:
    PUBLIC.mkdir(parents=True, exist_ok=True)
    ok = _download(PUROMYCIN_URL, PUBLIC / "puromycin.csv")

    rda = PUBLIC / "vmkmki.rda"
    csv = PUBLIC / "vmkmki.csv"
    if not csv.exists():
        if _download(VMKMKI_URL, rda):
            try:
                import pyreadr
            except ImportError:
                print("pyreadr is not installed, so vmkmki.rda was not converted to CSV.\n"
                      'Install it with: pip install ".[realdata]"')
                return 1
            pyreadr.read_r(str(rda))["vmkmki"].to_csv(csv, index=False)
            print(f"written: {csv.relative_to(ROOT)}")
        else:
            ok = False
    else:
        print(f"already present: {csv.relative_to(ROOT)}")
    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
