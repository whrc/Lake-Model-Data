#!/usr/bin/env python3
"""Prepare LAKE_NSF 2023-07-01..2024-12-30 setup, driver, and meteo for NSF ponds."""

from __future__ import annotations

import re
import shutil
from pathlib import Path
import sys

import pandas as pd

_DATA = Path(__file__).resolve().parent.parent / "data"
if str(_DATA) not in sys.path:
    sys.path.insert(0, str(_DATA))

from generate_inflow_outflow import DEFAULT_MIN_LEVEL_M  # noqa: E402
from generate_inflows_outflows_leakybucket_v2 import (  # noqa: E402
    patch_setup_tribheat3,
    write_leaky_tributaries_for_pond,
)
from leaky_bucket_params import NSF_PONDS, SITE_NOTEBOOK_CONFIG  # noqa: E402

LAKE_NSF = Path("/home/amullen/LAKE_NSF")
METEO_DIR = LAKE_NSF / "meteo"
SETUP_DIR = LAKE_NSF / "setup"
DATE_START = "2023-07-01"
DATE_END = "2024-12-30"  # native NSF meteo files end on this day (not 31 Dec)
ACCUM_BEGIN = "2023070112"
ACCUM_END = "2024123012"


def _accum_stamp(date_str: str) -> str:
    ts = pd.Timestamp(date_str)
    return f"{ts.year:04d}{ts.month:02d}{ts.day:02d}12"


def clip_meteo_to_window(
    pond: str,
    date_start: str = DATE_START,
    date_end: str = DATE_END,
) -> tuple[Path, int]:
    src = METEO_DIR / SITE_NOTEBOOK_CONFIG[pond]["meteo_file"]
    if not src.is_file():
        raise FileNotFoundError(src)
    df = pd.read_csv(src)
    df["Date"] = pd.to_datetime(dict(year=df.Year, month=df.Month, day=df.Day))
    sub = df[(df["Date"] >= pd.Timestamp(date_start)) & (df["Date"] <= pd.Timestamp(date_end))]
    if sub.empty:
        raise ValueError(f"{pond}: no meteo rows in {date_start}..{date_end}")
    tintegr = len(sub)
    if tintegr < 365:
        raise ValueError(f"{pond}: only {tintegr} meteo rows in window — check {src}")
    out = METEO_DIR / f"{pond}-2022-2024.dat"
    sub.drop(columns=["Date"]).to_csv(out, index=False)
    return out, tintegr


def _patch_keyword(path: Path, key: str, value: str) -> None:
    text = path.read_text(encoding="utf-8")
    pattern = re.compile(rf"^({re.escape(key)}\s+).*$", re.MULTILINE)
    if not pattern.search(text):
        raise KeyError(f"{key} not found in {path}")
    text = pattern.sub(rf"\g<1>{value}", text, count=1)
    path.write_text(text, encoding="utf-8")


def _pond_base_setup(pond: str) -> Path:
    """Each NSF pond has its own LAKE setup (grid, output depths, physics knobs)."""
    path = SETUP_DIR / f"{pond}_setup.dat"
    if not path.is_file():
        raise FileNotFoundError(
            f"No base setup for {pond!r}: expected {path}. "
            "Create setup/<pond>_setup.dat before running prepare."
        )
    return path


def _pond_base_driver(pond: str, project: str) -> Path:
    """Driver carries morphometry, h10, area_lake; prefer native pond file over campaign copy."""
    for candidate in (
        SETUP_DIR / f"{pond}_driver.dat",
        SETUP_DIR / f"{project}_driver.dat",
    ):
        if candidate.is_file():
            return candidate
    raise FileNotFoundError(
        f"No driver for {pond!r}: expected setup/{pond}_driver.dat"
    )


def copy_and_patch_setup_driver(
    pond: str,
    project: str,
    tintegr_days: int,
    date_start: str = DATE_START,
    date_end: str = DATE_END,
) -> tuple[Path, Path]:
    setup_src = _pond_base_setup(pond)
    driver_src = _pond_base_driver(pond, project)

    setup_out = SETUP_DIR / f"{project}_setup.dat"
    driver_out = SETUP_DIR / f"{project}_driver.dat"
    if setup_src.resolve() != setup_out.resolve():
        shutil.copy2(setup_src, setup_out)
    if driver_src.resolve() != driver_out.resolve():
        shutil.copy2(driver_src, driver_out)

    ts0 = pd.Timestamp(date_start)
    _patch_keyword(setup_out, "accum_begin", _accum_stamp(date_start))
    _patch_keyword(setup_out, "accum_end", _accum_stamp(date_end))
    patch_setup_tribheat3(
        setup_out,
        inflow_basename=f"{project}_leaky_inflows.dat",
        outflow_basename=f"{project}_leaky_outflows.dat",
    )

    _patch_keyword(driver_out, "dataname", f"'{project}'")
    _patch_keyword(driver_out, "year0", str(ts0.year))
    _patch_keyword(driver_out, "month0", str(ts0.month))
    _patch_keyword(driver_out, "day0", str(ts0.day))
    _patch_keyword(driver_out, "tinteg", str(tintegr_days))

    return setup_out, driver_out


def write_base_leaky_tribs(pond: str, project: str) -> tuple[Path, Path]:
    meteo = METEO_DIR / f"{project}.dat"
    driver = SETUP_DIR / f"{project}_driver.dat"
    inflow = METEO_DIR / f"{project}_leaky_inflows.dat"
    outflow = METEO_DIR / f"{project}_leaky_outflows.dat"
    write_leaky_tributaries_for_pond(
        pond,
        meteo,
        driver,
        inflow,
        outflow,
        inflow_temp_offset_c=0.0,
        min_level_m=DEFAULT_MIN_LEVEL_M,
    )
    return inflow, outflow


def prepare_pond(
    pond: str,
    date_start: str = DATE_START,
    date_end: str = DATE_END,
) -> dict[str, Path]:
    project = f"{pond}-2022-2024"
    meteo, tintegr = clip_meteo_to_window(pond, date_start, date_end)
    setup, driver = copy_and_patch_setup_driver(
        pond, project, tintegr, date_start, date_end
    )
    trib_in, trib_out = write_base_leaky_tribs(pond, project)
    return {
        "project": project,
        "meteo": meteo,
        "setup": setup,
        "driver": driver,
        "leaky_inflows": trib_in,
        "leaky_outflows": trib_out,
    }


def main() -> None:
    import argparse

    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--ponds",
        nargs="*",
        default=list(NSF_PONDS),
        help="Ponds to prepare",
    )
    parser.add_argument("--date-start", default=DATE_START)
    parser.add_argument("--date-end", default=DATE_END)
    args = parser.parse_args()
    for pond in args.ponds:
        info = prepare_pond(pond, args.date_start, args.date_end)
        driver_text = info["driver"].read_text(encoding="utf-8")
        import re

        m = re.search(r"^tinteg\s+(\d+)", driver_text, re.MULTILINE)
        tinteg = m.group(1) if m else "?"
        print(
            f"Prepared {pond}: {info['project']} "
            f"({args.date_start}..{args.date_end}, tinteg={tinteg})"
        )


if __name__ == "__main__":
    main()
