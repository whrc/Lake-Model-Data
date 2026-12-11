"""Calibrated leaky-bucket parameters per pond (shared by notebook + trib generator)."""

from __future__ import annotations

import os
from datetime import datetime, timezone
from pathlib import Path
from typing import Any, Mapping, Optional, Tuple

import pandas as pd

PARAMS_CSV = Path(__file__).resolve().parent / "leaky_bucket_params.csv"

PONDS_WITH_DEPTH = ("Situkuyuk", "TKL524", "TKL884")
NSF_PONDS = ("Situkuyuk", "RabbitCreek", "TKL524", "TKL884", "TKL917")

# base_inflow_m_day, c_ratio, et_scale, base_outflow_m_day
DEFAULT_LEAKY_PARAMS = (0.001, 5.0, 1.0, 0.0)
DEFAULT_LEAKY_TRIPLE = DEFAULT_LEAKY_PARAMS  # backward-compatible name

# Notebook / Hamon PET setup (edit initial_depth_m per pond when known).
SITE_NOTEBOOK_CONFIG: dict[str, dict[str, Any]] = {
    "Situkuyuk": {"lat_deg": 67.6, "initial_depth_m": 1.7, "meteo_file": "Situkuyuk.dat"},
    "TKL524": {"lat_deg": 65.0, "initial_depth_m": 2.75, "meteo_file": "TKL524.dat"},
    "TKL884": {"lat_deg": 65.0, "initial_depth_m": 1.5, "meteo_file": "TKL884.dat"},
    "RabbitCreek": {"lat_deg": 67.6, "initial_depth_m": 1.0, "meteo_file": "RabbitCreek.dat"},
    "TKL917": {"lat_deg": 65.0, "initial_depth_m": 1.5, "meteo_file": "TKL917.dat"},
}

OBS_TIME_START = "2024-06-05"
OBS_TIME_END = "2024-08-20"

CSV_COLUMNS = [
    "pond",
    "base_inflow_m_day",
    "c_ratio",
    "et_scale",
    "base_outflow_m_day",
    "noise_sigma_m",
    "initial_depth_m",
    "lat_deg",
    "calib_start",
    "calib_end",
    "updated_utc",
]


def lake_meteo_dir() -> Path:
    root = os.environ.get("LAKE_NSF")
    if root:
        return Path(root) / "meteo"
    return Path("/home/amullen/LAKE_NSF/meteo")


def obs_csv_path() -> Path:
    return Path(__file__).resolve().parent / "NSF_sites/in_situ/water_temp_depth_cleaned.csv"


def _empty_params_table() -> pd.DataFrame:
    rows = []
    for pond in NSF_PONDS:
        cfg = SITE_NOTEBOOK_CONFIG[pond]
        rows.append(
            {
                "pond": pond,
                "base_inflow_m_day": float("nan"),
                "c_ratio": float("nan"),
                "et_scale": float("nan"),
                "base_outflow_m_day": float("nan"),
                "noise_sigma_m": float("nan"),
                "initial_depth_m": cfg["initial_depth_m"],
                "lat_deg": cfg["lat_deg"],
                "calib_start": "",
                "calib_end": "",
                "updated_utc": "",
            }
        )
    return pd.DataFrame(rows, columns=CSV_COLUMNS)


def load_params_table() -> pd.DataFrame:
    if not PARAMS_CSV.is_file():
        df = _empty_params_table()
        df.to_csv(PARAMS_CSV, index=False)
        return df
    df = pd.read_csv(PARAMS_CSV)
    for col in CSV_COLUMNS:
        if col not in df.columns:
            df[col] = float("nan") if col not in ("pond", "calib_start", "calib_end", "updated_utc") else ""
    return df


def get_pond_params(pond: str) -> dict[str, Any]:
    pond = pond.strip()
    df = load_params_table()
    hit = df.loc[df["pond"] == pond]
    if hit.empty:
        raise KeyError(
            f"Unknown pond {pond!r}. Known ponds: {list(df['pond'])}. "
            f"Add a row to {PARAMS_CSV.name} or run MCMC in leaky_bucket.ipynb."
        )
    row = hit.iloc[0].to_dict()
    return row


def save_pond_params(pond: str, **values: Any) -> Path:
    """Upsert one pond row (typically after MCMC)."""
    pond = pond.strip()
    if pond not in NSF_PONDS:
        raise ValueError(f"pond must be one of {NSF_PONDS}, got {pond!r}")

    df = load_params_table()
    if pond not in df["pond"].tolist():
        df = pd.concat([df, pd.DataFrame([{"pond": pond}])], ignore_index=True)

    idx = df.index[df["pond"] == pond][0]
    for key, val in values.items():
        if key in CSV_COLUMNS and key != "pond":
            df.at[idx, key] = val
    df.at[idx, "updated_utc"] = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    df.to_csv(PARAMS_CSV, index=False)
    return PARAMS_CSV


def _float_or_none(val: Any) -> Optional[float]:
    if val is None or (isinstance(val, float) and pd.isna(val)):
        return None
    if val == "":
        return None
    return float(val)


def _normalize_leaky_params(
    leaky_params: Tuple[float, ...],
) -> Tuple[float, float, float, float]:
    if len(leaky_params) == 3:
        return (
            float(leaky_params[0]),
            float(leaky_params[1]),
            float(leaky_params[2]),
            0.0,
        )
    if len(leaky_params) == 4:
        return tuple(float(x) for x in leaky_params)  # type: ignore[return-value]
    raise ValueError(
        "leaky_params must be (base_inflow, c_ratio, et_scale) or "
        "(base_inflow, c_ratio, et_scale, base_outflow)"
    )


def resolve_leaky_params(
    *,
    pond: Optional[str] = None,
    leaky_params: Optional[Tuple[float, ...]] = None,
    base_inflow_m_day: Optional[float] = None,
    c_ratio: Optional[float] = None,
    et_scale: Optional[float] = None,
    base_outflow_m_day: Optional[float] = None,
    defaults: Tuple[float, float, float, float] = DEFAULT_LEAKY_PARAMS,
) -> Tuple[float, float, float, float]:
    """
    Resolve (base_inflow_m_day, c_ratio, et_scale, base_outflow_m_day).

    Priority:
      1. ``leaky_params`` tuple (3- or 4-float; 3-tuple assumes base_outflow=0)
      2. Per-parameter CLI overrides
      3. CSV row for ``pond``
      4. ``defaults``
    """
    if leaky_params is not None:
        return _normalize_leaky_params(leaky_params)

    stored: Mapping[str, Any] = {}
    if pond:
        stored = get_pond_params(pond)

    def pick(cli: Optional[float], key: str, default_index: int) -> float:
        if cli is not None:
            return float(cli)
        from_csv = _float_or_none(stored.get(key))
        if from_csv is not None:
            return from_csv
        return float(defaults[default_index])

    return (
        pick(base_inflow_m_day, "base_inflow_m_day", 0),
        pick(c_ratio, "c_ratio", 1),
        pick(et_scale, "et_scale", 2),
        pick(base_outflow_m_day, "base_outflow_m_day", 3),
    )


def resolve_leaky_triple(
    *,
    pond: Optional[str] = None,
    leaky_params: Optional[Tuple[float, ...]] = None,
    base_inflow_m_day: Optional[float] = None,
    c_ratio: Optional[float] = None,
    et_scale: Optional[float] = None,
    base_outflow_m_day: Optional[float] = None,
    defaults: Tuple[float, float, float, float] = DEFAULT_LEAKY_PARAMS,
) -> Tuple[float, float, float, float]:
    """Alias for :func:`resolve_leaky_params` (returns four parameters)."""
    return resolve_leaky_params(
        pond=pond,
        leaky_params=leaky_params,
        base_inflow_m_day=base_inflow_m_day,
        c_ratio=c_ratio,
        et_scale=et_scale,
        base_outflow_m_day=base_outflow_m_day,
        defaults=defaults,
    )


def resolve_lat_deg(
    pond: Optional[str],
    cli_lat: Optional[float],
    default_lat: float = 65.0,
) -> float:
    if cli_lat is not None:
        return float(cli_lat)
    if pond:
        row = get_pond_params(pond)
        lat = _float_or_none(row.get("lat_deg"))
        if lat is not None:
            return lat
        if pond in SITE_NOTEBOOK_CONFIG:
            return float(SITE_NOTEBOOK_CONFIG[pond]["lat_deg"])
    return default_lat
