#!/usr/bin/env python3
"""Regenerate every dataset in data/ from a fixed seed.

You do not need to run this: the CSV files ship with the package. It is here so you
can see that nothing in data/ is real and so the data can be rebuilt at any size.

    python make_data.py            # default sizes, writes into ./data
    python make_data.py --n-nsclc 3000 --n-hospital 5000
"""
from __future__ import annotations

import argparse
from pathlib import Path

from generators import hospital, nsclc

HERE = Path(__file__).resolve().parent


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-nsclc", type=int, default=1500)
    ap.add_argument("--n-hospital", type=int, default=4000)
    ap.add_argument("--seed", type=int, default=2027)
    ap.add_argument("--out", type=Path, default=HERE / "data")
    a = ap.parse_args()

    pts, enc = hospital.generate(a.n_hospital, a.seed)
    (a.out / "hospital").mkdir(parents=True, exist_ok=True)
    pts.to_csv(a.out / "hospital" / "patients.csv", index=False)
    enc.to_csv(a.out / "hospital" / "encounters.csv", index=False)
    print(f"hospital: {len(pts):,} patients, {len(enc):,} encounters")

    tables = nsclc.generate(a.n_nsclc, a.seed)
    nsclc.write(tables, a.out / "nsclc")
    for k, v in tables.items():
        print(f"nsclc/{k}.csv: {len(v):,} rows")


if __name__ == "__main__":
    main()
