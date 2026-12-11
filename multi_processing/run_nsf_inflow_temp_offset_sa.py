#!/usr/bin/env python3
"""
NSF pond inflow temperature offset sensitivity (air T + offset, -20..+20 °C).

Uses multi.py + leaky_bucket_v2 tribs; writes summary tables under
Lake-Model-Data/model_output/NSF_sites/inflow_temp_offset_calibration/.
"""

from __future__ import annotations

import argparse
import re
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import yaml

_REPO = Path(__file__).resolve().parent.parent
_DATA = _REPO / "data"
if str(_DATA) not in sys.path:
    sys.path.insert(0, str(_DATA))
if str(_REPO) not in sys.path:
    sys.path.insert(0, str(_REPO))

from auxiliary_scripts.output_postprocessing import parse_univariate_file  # noqa: E402
from leaky_bucket_params import NSF_PONDS  # noqa: E402
from prepare_nsf_2022_2024_project import (  # noqa: E402
    DATE_END,
    DATE_START,
    prepare_pond,
)

LAKE_NSF = Path("/home/amullen/LAKE_NSF")
METEO_DIR = LAKE_NSF / "meteo"
SETUP_DIR = LAKE_NSF / "setup"
OUT_ROOT = _REPO / "model_output" / "NSF_sites" / "inflow_temp_offset_calibration"
OBS_TEMP_DO_CSV = _DATA / "NSF_sites" / "in_situ" / "temp_do_cond_cleaned.csv"
OBS_DEPTH_LOGGER_CSV = _DATA / "NSF_sites" / "in_situ" / "water_temp_depth_cleaned.csv"
MULTI_PY = Path(__file__).resolve().parent / "multi.py"
MAX_PARALLEL_RUNS = 8

DEFAULT_OFFSET_MIN = -20
DEFAULT_OFFSET_MAX = 20

def temp_offsets(offset_min: int, offset_max: int) -> list[int]:
    if offset_min > offset_max:
        raise ValueError(f"offset_min ({offset_min}) > offset_max ({offset_max})")
    return list(range(offset_min, offset_max + 1))

# Mirrors ``generate_inflows_outflows_leakybucket_v2.py`` CLI defaults (dynamic level).
LBV2_TRIB_OPTIONS = {
    "min_level_m": 0.01,
    "dttribupdate_days": 1.0,
}

# Depth logger file uses LAKE pond names; temp/DO file uses sonde site codes.
OBS_SITES_TEMP_DO = {
    "RabbitCreek": ["RCBP2.1", "RCBP2.2"],
    "TKL917": ["N_TKL_917", "Temperature on osmosampler TKL_917"],
}
OBS_DEPTH_LOGGER_PONDS = frozenset({"Situkuyuk", "TKL524", "TKL884"})
# Sonde ponds: ignore temp obs before 1 June of each observation year (RC, TKL917).
OBS_TEMP_DO_EARLIEST_JUNE1 = frozenset({"RabbitCreek", "TKL917"})
# Match ``situkuyuk.ipynb``: drop late-season temperature obs after this day (inclusive kept).
TEMP_OBS_LAST_DAY = pd.Timestamp("2024-08-23")

WATER_TEMP_FILE = "water_temp  1  1f2.dat"


def find_water_temp_path(run_dir: Path) -> Path | None:
    """LAKE output path (run root after consolidate, or under results/.../time_series)."""
    direct = run_dir / WATER_TEMP_FILE
    if direct.is_file():
        return direct
    matches = sorted(run_dir.rglob(WATER_TEMP_FILE))
    return matches[0] if matches else None


def offset_label(offset_c: float) -> str:
    return f"{int(offset_c):+d}".replace("+", "p").replace("-", "m")


def water_temp_archive_path(sa_work: Path, offset_c: float) -> Path:
    return sa_work / f"water_temp_inflow_offset_{offset_label(offset_c)}C.dat"


def parse_offset_from_archive_name(name: str) -> int | None:
    m = re.search(r"inflow_offset_((?:m|p)\d+)C", name)
    if not m:
        return None
    lab = m.group(1)
    val = int(lab[1:])
    return -val if lab.startswith("m") else val


def archive_water_temp_series(sa_work: Path, run_dir: Path, offset_c: float) -> Path | None:
    """Copy modeled water-temp file next to offset_metrics.csv; return destination."""
    dest = water_temp_archive_path(sa_work, offset_c)
    if dest.is_file():
        return dest
    src = find_water_temp_path(run_dir)
    if src is None:
        return None
    shutil.copy2(src, dest)
    return dest


def load_obs_daily(pond: str) -> pd.Series:
    """
    Daily mean observed water temperature (through ``TEMP_OBS_LAST_DAY``).

    Depth loggers: ``water_temp_depth_cleaned.csv``, ``site`` = LAKE pond name.
    Sonde ponds: ``temp_do_cond_cleaned.csv`` via ``OBS_SITES_TEMP_DO`` (e.g.
    RabbitCreek → RCBP2.1/RCBP2.2; TKL917 → N_TKL_917 + osmosampler label).
    """
    if pond in OBS_DEPTH_LOGGER_PONDS:
        df = pd.read_csv(OBS_DEPTH_LOGGER_CSV, parse_dates=["time"])
        df = df.loc[df["site"] == pond].copy()
        df["temp_C"] = pd.to_numeric(df["temp_C"], errors="coerce")
        df = df.dropna(subset=["temp_C"])
        df["date"] = df["time"].dt.normalize()
    else:
        df = pd.read_csv(OBS_TEMP_DO_CSV)
        sites = OBS_SITES_TEMP_DO[pond]
        df = df.loc[df["site"].isin(sites)].copy()
        df["date"] = pd.to_datetime(df["date"]).dt.normalize()
        df["temp_C"] = pd.to_numeric(df["temp_C"], errors="coerce")
        df = df.dropna(subset=["temp_C"])
    df = df.loc[df["date"] <= TEMP_OBS_LAST_DAY]
    if pond in OBS_TEMP_DO_EARLIEST_JUNE1:
        june1 = pd.to_datetime(
            {"year": df["date"].dt.year, "month": 6, "day": 1}
        )
        df = df.loc[df["date"] >= june1]
    daily = df.groupby("date", as_index=True)["temp_C"].mean().sort_index()
    daily.name = "obs_temp_c"
    daily.index.name = "Date"
    return daily


def model_daily_column_mean_temp_from_file(fpath: Path) -> pd.Series:
    """
  Daily mean water-column temperature from ``water_temp  1  1f2.dat``.

  For each output time: mean over valid layer temperatures (whole column), then
  mean those values across any output times on the same calendar day.
  """
    parsed = parse_univariate_file(str(fpath), "water_temp")
    parsed["Date"] = pd.to_datetime(
        dict(
            year=pd.to_numeric(parsed["year"], errors="coerce"),
            month=pd.to_numeric(parsed["month"], errors="coerce"),
            day=pd.to_numeric(parsed["day"], errors="coerce"),
        )
    )
    parsed["hour"] = pd.to_numeric(parsed["hour"], errors="coerce")
    parsed["depth"] = pd.to_numeric(parsed["depth"], errors="coerce")
    parsed["water_temp"] = pd.to_numeric(parsed["water_temp"], errors="coerce")
    valid = parsed["water_temp"].notna() & ~np.isclose(
        parsed["water_temp"], -999.0, rtol=0.0, atol=0.5
    )
    parsed = parsed.loc[valid]
    if parsed.empty:
        raise ValueError(f"no valid water_temp in {fpath}")
    profile_mean = parsed.groupby(["Date", "hour"], as_index=False)["water_temp"].mean()
    daily = (
        profile_mean.groupby("Date", as_index=True)["water_temp"].mean().sort_index()
    )
    daily.name = "mod_temp_c"
    return daily


def model_daily_column_mean_temp(run_dir: Path) -> pd.Series:
    fpath = find_water_temp_path(run_dir)
    if fpath is None:
        raise FileNotFoundError(run_dir / WATER_TEMP_FILE)
    return model_daily_column_mean_temp_from_file(fpath)


def rmse_bias(mod: pd.Series, obs: pd.Series) -> tuple[float, float, int]:
    merged = pd.concat([mod, obs], axis=1, join="inner").dropna()
    if merged.empty:
        return float("nan"), float("nan"), 0
    err = merged["mod_temp_c"] - merged["obs_temp_c"]
    rmse = float(np.sqrt(np.mean(err**2)))
    bias = float(np.mean(err))
    return rmse, bias, len(merged)


def save_sa_temp_validation_plot(
    pond: str,
    sa_work: Path,
    obs: pd.Series,
    pond_df: pd.DataFrame,
    best_offset: float,
) -> Path | None:
    """Daily observed vs modeled (best inflow-temp offset); RMSE vs offset curve."""
    import matplotlib.dates as mdates
    import matplotlib.pyplot as plt

    valid = pond_df.dropna(subset=["water_temp_rmse_c"])
    if valid.empty:
        return None

    best_offset = int(best_offset)
    archive = water_temp_archive_path(sa_work, best_offset)
    if not archive.is_file():
        return None

    mod = model_daily_column_mean_temp_from_file(archive)
    merged = pd.concat(
        [mod.rename("mod_temp_c"), obs.rename("obs_temp_c")],
        axis=1,
        join="inner",
    ).dropna()
    if merged.empty:
        return None

    out_path = sa_work / f"{pond}_sa_temp_vs_obs.png"

    from matplotlib import gridspec

    fig = plt.figure(figsize=(12, 7))
    gs = gridspec.GridSpec(2, 1, height_ratios=[2.1, 1])
    ax_ts = fig.add_subplot(gs[0])
    ax_rmse = fig.add_subplot(gs[1])

    obs_dates = mdates.date2num(pd.to_datetime(merged.index).to_numpy())
    ax_ts.plot(
        obs_dates,
        merged["obs_temp_c"].to_numpy(dtype=float),
        "o",
        ms=3,
        alpha=0.65,
        color="0.25",
        label="Observed (daily mean)",
        zorder=1,
    )
    mod_dates = mdates.date2num(pd.to_datetime(mod.index).to_numpy())
    ax_ts.plot(
        mod_dates,
        mod.to_numpy(dtype=float),
        "-",
        lw=1.8,
        color="C0",
        label=f"Modeled (inflow T = airT + {best_offset:+d} °C)",
        zorder=2,
    )
    ax_ts.set_ylabel("Water temperature (°C)")
    ax_ts.set_title(
        f"{pond}: Inflow temperature sensitivity — best offset {best_offset:+d} °C"
    )
    ax_ts.legend(loc="upper right", frameon=False)
    ax_ts.grid(True, alpha=0.25)
    tmin = pd.to_datetime(mod.index.min())
    tmax = max(pd.to_datetime(mod.index.max()), pd.to_datetime(merged.index.max()))
    span_days = max((tmax - tmin).days, 1)
    month_interval = 3 if span_days > 450 else (2 if span_days > 150 else 1)
    ax_ts.xaxis.set_major_locator(mdates.MonthLocator(interval=month_interval))
    ax_ts.xaxis.set_major_formatter(mdates.DateFormatter("%b %Y"))
    plt.setp(ax_ts.xaxis.get_majorticklabels(), rotation=0, ha="center")

    ax_sc = ax_ts.inset_axes([0.22, 0.26, 0.34, 0.34])
    x_obs = merged["obs_temp_c"].to_numpy(dtype=float)
    y_mod = merged["mod_temp_c"].to_numpy(dtype=float)
    ax_sc.scatter(x_obs, y_mod, s=12, alpha=0.55, c="C0")
    lims = [
        min(float(x_obs.min()), float(y_mod.min())) - 0.5,
        max(float(x_obs.max()), float(y_mod.max())) + 0.5,
    ]
    ax_sc.plot(lims, lims, "k--", lw=0.8, alpha=0.5)
    ax_sc.set_xlim(lims)
    ax_sc.set_ylim(lims)
    ax_sc.set_xlabel("Obs (°C)", fontsize=8)
    ax_sc.set_ylabel("Mod (°C)", fontsize=8)
    ax_sc.tick_params(labelsize=7)
    rmse, bias, n = rmse_bias(mod, obs)
    ax_sc.text(
        0.05,
        0.95,
        f"n={n}\nRMSE={rmse:.2f}°C\nbias={bias:+.2f}°C",
        transform=ax_sc.transAxes,
        va="top",
        fontsize=8,
        bbox=dict(boxstyle="round,pad=0.3", fc="white", alpha=0.85, lw=0),
    )

    ax_rmse.plot(
        pond_df["inflow_temp_offset_c"].to_numpy(),
        pond_df["water_temp_rmse_c"].to_numpy(dtype=float),
        "o-",
        color="C3",
        ms=4,
        lw=1.2,
    )
    ax_rmse.axvline(best_offset, color="C0", ls="--", lw=1, alpha=0.8)
    ax_rmse.set_xlabel("Inflow temperature offset (°C)")
    ax_rmse.set_ylabel("RMSE (°C)")
    ax_rmse.set_title("Offset sensitivity")
    ax_rmse.grid(True, alpha=0.25)

    fig.tight_layout()
    fig.savefig(out_path, dpi=160, bbox_inches="tight")
    plt.close(fig)
    print(f"Wrote {out_path}")
    return out_path


def build_sa_yaml(
    pond: str, project: str, work_dir: Path, offsets: list[int]
) -> dict:
    n = len(offsets)
    return {
        "work_dir": str(work_dir),
        "path_to_model_dir": str(LAKE_NSF),
        "project_name": f"{project}-inflow-temp-sa",
        "n_runs": n,
        "plot_depth": None,
        "max_parallel_runs": MAX_PARALLEL_RUNS,
        "use_leaky_bucket_v2": True,
        "leaky_bucket_pond": pond,
        "trib_meteo_stem": project,
        "modules": {"bgc": False, "morphometry": False, "inflows_outflows": True},
        "inflow_targets": ["dynamic_level", "temp"],
        "inflow_init_values": [1, 0.0],
        "inflow_perturbations": [
            [1] * n,
            offsets,
        ],
        "inflow_logparams": [[0] * n, [0] * n],
        "inflow_years": None,
        "inflow_months": None,
        "dynamic_level_lake_setup_patch": {},
        "generate_inflow_outflow_options": dict(LBV2_TRIB_OPTIONS),
        "skip_lake_if_file_exists": [
            str(water_temp_archive_path(work_dir, off)) for off in offsets
        ],
    }


def ensure_sa_aliases(project: str, sa_project: str) -> None:
    """multi.py expects setup/meteo files named {sa_project}.* under LAKE_NSF."""
    pairs = [
        (METEO_DIR / f"{sa_project}.dat", METEO_DIR / f"{project}.dat"),
        (SETUP_DIR / f"{sa_project}_setup.dat", SETUP_DIR / f"{project}_setup.dat"),
        (SETUP_DIR / f"{sa_project}_driver.dat", SETUP_DIR / f"{project}_driver.dat"),
    ]
    for link, target in pairs:
        if link.is_symlink() or link.exists():
            link.unlink()
        link.symlink_to(target)


def run_multi(config_path: Path) -> None:
    subprocess.run(
        [sys.executable, str(MULTI_PY), str(config_path)],
        check=True,
        cwd=str(MULTI_PY.parent),
    )


def write_base_tribs(pond: str, project: str, offset_c: float) -> None:
    from generate_inflows_outflows_leakybucket_v2 import write_leaky_tributaries_for_pond

    meteo = LAKE_NSF / "meteo" / f"{project}.dat"
    driver = LAKE_NSF / "setup" / f"{project}_driver.dat"
    inflow = LAKE_NSF / "meteo" / f"{project}_leaky_inflows.dat"
    outflow = LAKE_NSF / "meteo" / f"{project}_leaky_outflows.dat"
    write_leaky_tributaries_for_pond(
        pond,
        meteo,
        driver,
        inflow,
        outflow,
        inflow_temp_offset_c=offset_c,
        min_level_m=LBV2_TRIB_OPTIONS["min_level_m"],
        inflow_o2_from_inflow_temp=True,
    )


def run_base_lake(project: str) -> None:
    """Run from ``LAKE_NSF`` root (same layout as ``bash launch <project>``)."""
    out_dir = LAKE_NSF / "results" / project
    if out_dir.is_dir():
        shutil.rmtree(out_dir)
    subprocess.run(
        f"bash crproj {project}; ./lake.out",
        shell=True,
        check=True,
        cwd=str(LAKE_NSF),
    )


def collect_offset_metrics(
    pond: str,
    sa_work: Path,
    project_name: str,
    obs: pd.Series,
    offsets: list[int],
) -> pd.DataFrame:
    rows = []
    for i, offset in enumerate(offsets):
        run_dir = sa_work / f"{project_name}-{i}"
        archived_path = water_temp_archive_path(sa_work, offset)
        if not archived_path.is_file():
            archived = archive_water_temp_series(sa_work, run_dir, offset)
            if archived is not None:
                archived_path = archived
        try:
            if archived_path.is_file():
                mod = model_daily_column_mean_temp_from_file(archived_path)
            else:
                mod = model_daily_column_mean_temp(run_dir)
            rmse, bias, n = rmse_bias(mod, obs)
        except Exception as exc:  # noqa: BLE001
            rmse, bias, n = float("nan"), float("nan"), 0
            print(f"{pond} offset={offset}: failed metrics ({exc})")
        rows.append(
            {
                "pond": pond,
                "inflow_temp_offset_c": offset,
                "water_temp_rmse_c": rmse,
                "water_temp_bias_c": bias,
                "n_compare_days": n,
                "water_temp_file": archived_path.name if archived_path.is_file() else "",
            }
        )
    return pd.DataFrame(rows)


def collect_metrics_from_archives(
    pond: str, sa_work: Path, obs: pd.Series
) -> pd.DataFrame:
    """Score every ``water_temp_inflow_offset_*C.dat`` in ``sa_work`` (no run-dir index)."""
    archives = sorted(sa_work.glob("water_temp_inflow_offset_*C.dat"))
    rows = []
    for path in archives:
        offset = parse_offset_from_archive_name(path.name)
        if offset is None:
            continue
        try:
            mod = model_daily_column_mean_temp_from_file(path)
            rmse, bias, n = rmse_bias(mod, obs)
        except Exception as exc:  # noqa: BLE001
            rmse, bias, n = float("nan"), float("nan"), 0
            print(f"{pond} offset={offset} archive={path.name}: ({exc})")
        rows.append(
            {
                "pond": pond,
                "inflow_temp_offset_c": offset,
                "water_temp_rmse_c": rmse,
                "water_temp_bias_c": bias,
                "n_compare_days": n,
                "water_temp_file": path.name,
            }
        )
    if not rows:
        return pd.DataFrame(
            columns=[
                "pond",
                "inflow_temp_offset_c",
                "water_temp_rmse_c",
                "water_temp_bias_c",
                "n_compare_days",
                "water_temp_file",
            ]
        )
    return (
        pd.DataFrame(rows)
        .sort_values("inflow_temp_offset_c")
        .reset_index(drop=True)
    )


def archive_batch_from_run_dirs(
    sa_work: Path, project_name: str, offsets: list[int]
) -> None:
    for i, offset in enumerate(offsets):
        run_dir = sa_work / f"{project_name}-{i}"
        archive_water_temp_series(sa_work, run_dir, offset)


def finalize_pond_sa_metrics(
    pond: str, sa_work: Path, obs: pd.Series, project_name: str
) -> tuple[pd.DataFrame, float, float, float]:
    pond_df = collect_metrics_from_archives(pond, sa_work, obs)
    pond_df.to_csv(sa_work / "offset_metrics.csv", index=False)
    valid = pond_df.dropna(subset=["water_temp_rmse_c"])
    if valid.empty:
        raise RuntimeError(f"{pond}: no valid RMSE values for any archived offset")
    best = valid.loc[valid["water_temp_rmse_c"].idxmin()]
    best_offset = float(best["inflow_temp_offset_c"])
    best_rmse = float(best["water_temp_rmse_c"])
    best_bias = float(best["water_temp_bias_c"])
    print(
        f"{pond}: best offset {best_offset:+.0f} °C among "
        f"{len(pond_df)} archives (RMSE={best_rmse:.3f})"
    )
    save_sa_temp_validation_plot(pond, sa_work, obs, pond_df, best_offset)
    remove_sa_run_trees(sa_work, project_name)
    return pond_df, best_offset, best_rmse, best_bias


def clear_pond_sa_outputs(sa_work: Path, project_name: str) -> None:
    """Remove prior archives, metrics, and LAKE workdirs so a full SA can rerun."""
    for f in sa_work.glob("water_temp_inflow_offset_*C.dat"):
        f.unlink()
    for pattern in (
        "offset_metrics.csv",
        "plots.pdf",
        "config.yaml",
        "sample_matrix.csv",
        "*_sa_temp_vs_obs.png",
    ):
        for p in sa_work.glob(pattern):
            p.unlink(missing_ok=True)
    remove_sa_run_trees(sa_work, project_name)


def remove_sa_run_trees(sa_work: Path, project_name: str) -> None:
    for entry in list(sa_work.iterdir()):
        if entry.name.startswith(project_name) and entry.is_dir():
            shutil.rmtree(entry)
        elif entry.name == "plots.pdf":
            entry.unlink(missing_ok=True)


def load_summary_offsets() -> dict[str, float]:
    path = OUT_ROOT / "inflow_temp_offset_summary.csv"
    if not path.is_file():
        raise FileNotFoundError(
            f"Missing {path}; run inflow-temperature SA first or create the summary."
        )
    df = pd.read_csv(path)
    return {
        str(row["pond"]): float(row["optimal_inflow_temp_offset_c"])
        for _, row in df.iterrows()
    }


def rescore_pond_archives(pond: str) -> dict:
    """Recompute RMSE/bias/optimal offset from archived SA water_temp (current obs filters)."""
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    sa_work = OUT_ROOT / "sa_runs" / pond
    obs = load_obs_daily(pond)
    n_obs = len(obs)
    june_note = (
        ", ≥1 Jun each year"
        if pond in OBS_TEMP_DO_EARLIEST_JUNE1
        else ""
    )
    print(
        f"{pond}: rescore with {n_obs} daily obs "
        f"(through {TEMP_OBS_LAST_DAY.date()}{june_note})"
    )
    prefix = f"{pond}-2022-2024-inflow-temp-sa"
    _, best_offset, best_rmse, best_bias = finalize_pond_sa_metrics(
        pond, sa_work, obs, prefix
    )
    return {
        "pond": pond,
        "project": f"{pond}-2022-2024",
        "optimal_inflow_temp_offset_c": best_offset,
        "water_temp_rmse_c": best_rmse,
        "water_temp_bias_c": best_bias,
    }


def run_base_pond(
    pond: str,
    offset_c: float,
    date_start: str = DATE_START,
    date_end: str = DATE_END,
) -> dict:
    """Clip meteo, patch setup/driver, leaky-bucket v2 tribs, then campaign LAKE."""
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    info = prepare_pond(pond, date_start, date_end)
    project = info["project"]
    print(
        f"{pond}: {date_start}..{date_end}; leaky v2 tribs; "
        f"inflow T offset {offset_c:+.0f} °C"
    )
    write_base_tribs(pond, project, offset_c)
    run_base_lake(project)
    return {
        "pond": pond,
        "project": project,
        "optimal_inflow_temp_offset_c": offset_c,
        "water_temp_rmse_c": float("nan"),
        "water_temp_bias_c": float("nan"),
    }


def process_pond(
    pond: str,
    skip_sa: bool = False,
    archive_metrics_only: bool = False,
    fresh: bool = False,
    offsets: list[int] | None = None,
    skip_base_lake: bool = False,
    only_missing: bool = False,
    date_start: str = DATE_START,
    date_end: str = DATE_END,
) -> dict:
    if offsets is None:
        offsets = temp_offsets(DEFAULT_OFFSET_MIN, DEFAULT_OFFSET_MAX)
    OUT_ROOT.mkdir(parents=True, exist_ok=True)
    info = prepare_pond(pond, date_start, date_end)
    project = info["project"]
    obs = load_obs_daily(pond)
    if pond in OBS_SITES_TEMP_DO:
        june_note = (
            ", ≥1 Jun each year"
            if pond in OBS_TEMP_DO_EARLIEST_JUNE1
            else ""
        )
        print(
            f"{pond}: obs from temp_do_cond sites {OBS_SITES_TEMP_DO[pond]} "
            f"({len(obs)} daily means through {TEMP_OBS_LAST_DAY.date()}{june_note})"
        )
    sa_work = OUT_ROOT / "sa_runs" / pond
    sa_work.mkdir(parents=True, exist_ok=True)
    prefix = f"{project}-inflow-temp-sa"
    if fresh and not archive_metrics_only:
        clear_pond_sa_outputs(sa_work, prefix)
    if only_missing and not archive_metrics_only:
        offsets = [
            o
            for o in offsets
            if not water_temp_archive_path(sa_work, o).is_file()
        ]
        if not offsets:
            print(f"{pond}: all offsets in range already archived — refreshing metrics")
            _, best_offset, best_rmse, best_bias = finalize_pond_sa_metrics(
                pond, sa_work, obs, prefix
            )
            return {
                "pond": pond,
                "project": project,
                "optimal_inflow_temp_offset_c": best_offset,
                "water_temp_rmse_c": best_rmse,
                "water_temp_bias_c": best_bias,
            }
    config = build_sa_yaml(pond, project, sa_work, offsets)
    config_path = sa_work / "config.yaml"
    with config_path.open("w", encoding="utf-8") as f:
        yaml.safe_dump(config, f, sort_keys=False)

    prefix = config["project_name"]
    if archive_metrics_only:
        for i, offset in enumerate(offsets):
            run_dir = sa_work / f"{prefix}-{i}"
            archive_water_temp_series(sa_work, run_dir, offset)
        _, best_offset, best_rmse, best_bias = finalize_pond_sa_metrics(
            pond, sa_work, obs, prefix
        )
    elif not skip_sa:
        ensure_sa_aliases(project, config["project_name"])
        run_multi(config_path)
        archive_batch_from_run_dirs(sa_work, prefix, offsets)
        _, best_offset, best_rmse, best_bias = finalize_pond_sa_metrics(
            pond, sa_work, obs, prefix
        )
        if not skip_base_lake:
            write_base_tribs(pond, project, best_offset)
            run_base_lake(project)
    else:
        offsets_map = load_summary_offsets()
        if pond not in offsets_map:
            raise KeyError(
                f"{pond}: no optimal_inflow_temp_offset_c in "
                f"{OUT_ROOT / 'inflow_temp_offset_summary.csv'}"
            )
        best_offset = offsets_map[pond]
        best_rmse = float("nan")
        best_bias = float("nan")
        write_base_tribs(pond, project, best_offset)
        run_base_lake(project)

    summary = {
        "pond": pond,
        "project": project,
        "optimal_inflow_temp_offset_c": best_offset,
        "water_temp_rmse_c": best_rmse,
        "water_temp_bias_c": best_bias,
    }

    return summary


def main() -> None:
    parser = argparse.ArgumentParser(description="NSF inflow temperature offset SA")
    parser.add_argument(
        "--ponds",
        nargs="*",
        default=list(NSF_PONDS),
        help="Ponds to process (default: all NSF ponds)",
    )
    parser.add_argument("--skip-sa", action="store_true", help="Skip SA (tribs/base only)")
    parser.add_argument(
        "--base-only",
        action="store_true",
        help=(
            "Prepare 2023-07-01..2024-12-30 (or --date-*), regenerate leaky v2 tribs "
            "using optimal offsets from inflow_temp_offset_summary.csv, run base LAKE"
        ),
    )
    parser.add_argument(
        "--date-start",
        default=DATE_START,
        help="Campaign window start (default: %(default)s)",
    )
    parser.add_argument(
        "--date-end",
        default=DATE_END,
        help="Campaign window end (default: %(default)s)",
    )
    parser.add_argument(
        "--archive-metrics-only",
        action="store_true",
        help="Archive water_temp from existing SA dirs, score offsets, remove run trees (no LAKE)",
    )
    parser.add_argument(
        "--rescore-archives",
        action="store_true",
        help=(
            "Rescore existing water_temp archives with current obs filters; "
            "rewrite offset_metrics.csv, validation plots, and summary"
        ),
    )
    parser.add_argument(
        "--update-base-if-changed",
        action="store_true",
        help=(
            "With --rescore-archives: regenerate leaky v2 tribs and run base LAKE "
            "only for ponds whose optimal offset changed vs prior summary"
        ),
    )
    parser.add_argument(
        "--fresh",
        action="store_true",
        help="Delete prior SA archives and run trees for each pond before running",
    )
    parser.add_argument(
        "--offset-min",
        type=int,
        default=DEFAULT_OFFSET_MIN,
        help="Minimum inflow T offset vs air (°C)",
    )
    parser.add_argument(
        "--offset-max",
        type=int,
        default=DEFAULT_OFFSET_MAX,
        help="Maximum inflow T offset vs air (°C)",
    )
    parser.add_argument(
        "--no-base-lake",
        action="store_true",
        help="After SA, score offsets and plot; do not regenerate tribs or run campaign LAKE",
    )
    parser.add_argument(
        "--only-missing",
        action="store_true",
        help="Run LAKE only for offsets in range with no archived water_temp yet (keeps existing archives)",
    )
    args = parser.parse_args()
    if args.update_base_if_changed and not args.rescore_archives:
        parser.error("--update-base-if-changed requires --rescore-archives")

    summary_path = OUT_ROOT / "inflow_temp_offset_summary.csv"
    prev_summary: pd.DataFrame | None = None
    if summary_path.is_file():
        prev_summary = pd.read_csv(summary_path)

    if args.rescore_archives:
        summaries = []
        for pond in args.ponds:
            print(f"=== {pond} rescore ===")
            summaries.append(rescore_pond_archives(pond))
        summary_df = pd.DataFrame(summaries).sort_values("pond")
        if prev_summary is not None:
            merged = prev_summary.merge(
                summary_df,
                on="pond",
                how="outer",
                suffixes=("_prev", "_new"),
            )
            for _, row in merged.iterrows():
                prev_off = row.get("optimal_inflow_temp_offset_c_prev")
                new_off = row.get("optimal_inflow_temp_offset_c_new")
                pond = row["pond"]
                if pd.isna(prev_off):
                    print(f"{pond}: new optimal offset {new_off:+.0f} °C (no prior summary)")
                elif float(prev_off) != float(new_off):
                    print(
                        f"{pond}: optimal offset changed "
                        f"{float(prev_off):+.0f} → {float(new_off):+.0f} °C"
                    )
                else:
                    print(f"{pond}: optimal offset unchanged ({float(new_off):+.0f} °C)")
        summary_df.to_csv(summary_path, index=False)
        print(f"Wrote {summary_path}")

        if args.update_base_if_changed:
            for row in summaries:
                pond = row["pond"]
                new_off = float(row["optimal_inflow_temp_offset_c"])
                prev_off: float | None = None
                if prev_summary is not None:
                    hit = prev_summary.loc[prev_summary["pond"] == pond]
                    if not hit.empty:
                        prev_off = float(hit.iloc[0]["optimal_inflow_temp_offset_c"])
                if prev_off is not None and prev_off == new_off:
                    continue
                print(
                    f"=== {pond} base LAKE (offset {new_off:+.0f} °C, "
                    f"{args.date_start}..{args.date_end}) ==="
                )
                run_base_pond(pond, new_off, args.date_start, args.date_end)
        return

    if args.base_only:
        offsets_map = load_summary_offsets()
        summaries = []
        for pond in args.ponds:
            if pond not in offsets_map:
                raise KeyError(
                    f"{pond}: missing from {OUT_ROOT / 'inflow_temp_offset_summary.csv'}"
                )
            print(f"=== {pond} base LAKE ({args.date_start}..{args.date_end}) ===")
            summaries.append(
                run_base_pond(
                    pond,
                    offsets_map[pond],
                    args.date_start,
                    args.date_end,
                )
            )
    else:
        offsets = temp_offsets(args.offset_min, args.offset_max)
        summaries = []
        for pond in args.ponds:
            print(f"=== {pond} (offsets {offsets[0]}..{offsets[-1]} °C) ===")
            summaries.append(
                process_pond(
                    pond,
                    skip_sa=args.skip_sa,
                    archive_metrics_only=args.archive_metrics_only,
                    fresh=args.fresh,
                    offsets=offsets,
                    skip_base_lake=args.no_base_lake,
                    only_missing=args.only_missing,
                    date_start=args.date_start,
                    date_end=args.date_end,
                )
            )

    summary_df = pd.DataFrame(summaries)
    if prev_summary is not None:
        summary_df = (
            pd.concat([prev_summary, summary_df], ignore_index=True)
            .drop_duplicates(subset=["pond"], keep="last")
            .sort_values("pond")
        )
    summary_df.to_csv(summary_path, index=False)
    print(f"Wrote {OUT_ROOT / 'inflow_temp_offset_summary.csv'}")


if __name__ == "__main__":
    main()
