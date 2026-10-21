#!/usr/bin/env python3
"""
Build LAKE-model tributary inflow / outflow ASCII files from a meteo CSV and a driver file.

- Meteo file: same format as LAKE_NSF/meteo/*.dat (Year, Month, Day, Temp in K, Precip in m/s, ...).
- Driver file: LAKE driver; initial liquid water depth is read from keyword ``h10`` (m).
- Inflow temperature: daily air temperature (meteo Temp, °C) plus an optional offset (°C).
  Use ``--inflow-temp-offset-c 2`` for inflow temp = air T + 2 °C each day (default offset 0).
- Other inflow fields are static scalars (optional arguments).
- Inflow discharge (``U``) is **non-zero only when the leaky bucket is active** (not on
  rolling cold-lock days at ``h10``), for both tribheat=3 (dynamic level) and tribheat=2
  (fixed level; ``U`` written as velocity). Temp/tracer columns are still written every day.
- Outflow ``level`` (m): the leaky bucket runs whenever air temperature has **not** been
  **strictly below** ``warm_temp_threshold_c`` on **every** day of the last ``cold_lock_days``
  (default 5) ending that day; otherwise level is fixed at ``h10``. When the model leaves that
  cold spell (spring), depth **resets** to ``h10`` and the bucket continues. Depth is clamped to
  ``[min_level_m, h10]`` (never zero when ``min_level_m > 0``), then ``level`` is Gaussian-smoothed
  (default ~21-day window) for stable LAKE forcing.
  Hamon PET as in leaky_bucket.ipynb.

Use ``--plot`` to write a PNG next to this script (``<meteo_stem>_leaky_bucket_timeseries.png``).

Column order (no CSV headers) depends on water-level mode:

- Dynamic level (``use_dynamic_level=True``, tribheat=3 bulk):
  Inflow:  Date, U(discharge m³/s), depth, width, temp, sal, Ux, Uy, DOC, POC, DIC, CH4, O2
  Outflow: Date, U, depth0, depth, width, level

- Fixed level (``use_dynamic_level=False``, tribheat=2 time-dependent profiles):
  Inflow:  Date, width, U(velocity m/s), temp, sal, Ux, Uy, DOC, POC, DIC, CH4, O2
  Outflow: Date, width, U(velocity m/s)
  Discharge ``inflow_static.u`` (m³/s) is converted to velocity via ``U = Q / (depth * width)``.
  Velocity is **zero on the same cold-lock days** as tribheat=3 dynamic inflow (aligned timing).
"""

from __future__ import annotations

import argparse
from dataclasses import dataclass
from pathlib import Path
from typing import Optional, Tuple, Union

import numpy as np
import pandas as pd

_SCRIPT_DIR = Path(__file__).resolve().parent


# ---------------------------------------------------------------------------
# Plots (saved next to this script; no GUI required)
# ---------------------------------------------------------------------------


def _safe_plot_stem(name: str) -> str:
    import re

    n = re.sub(r"[^\w\-.]+", "_", (name or "plot").strip())
    n = n.strip("_")[:100]
    return n or "leaky_bucket"


def save_leaky_bucket_timeseries_plot(
    dates: pd.Series,
    precip_m_per_day: np.ndarray,
    temp_c: np.ndarray,
    level_m: np.ndarray,
    *,
    title: str = "",
    output_path: Optional[Union[str, Path]] = None,
) -> Path:
    """
    Save a ``leaky_bucket.ipynb``-style figure (precip + water level) as PNG.

    Default path: ``<this_script_dir>/<title>_leaky_bucket_timeseries.png``
    Uses the Agg backend (works without a display).
    """
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import seaborn as sns
    from matplotlib.patches import Patch

    dates = pd.to_datetime(dates)
    plot_df = pd.DataFrame(
        {
            "Date": dates,
            "Precip_mm": np.asarray(precip_m_per_day, dtype=float) * 1000.0,
            "Temp": np.asarray(temp_c, dtype=float),
            "depth_m": np.asarray(level_m, dtype=float),
        }
    )

    colors = np.where(plot_df["Temp"].to_numpy(dtype=float) > 0, "darkblue", "lightblue")
    rain_patch = Patch(color="darkblue", label="Rain (T > 0°C)", alpha=0.5)
    snow_patch = Patch(color="lightblue", label="Snow (T ≤ 0°C)", alpha=0.5)

    site_title = title or "Lake"
    fig, ax = plt.subplots(1, 1, figsize=(10, 4.5))
    ax.set_title(f"Leaky Bucket Model: {site_title}")

    sns.lineplot(
        data=plot_df,
        x="Date",
        y="depth_m",
        ax=ax,
        color="red",
        label="Modeled water level",
        linewidth=0.8,
    )
    ax.set_ylabel("Water level (m)")
    ax.set_xlabel("Date")

    ax_precip = ax.twinx()
    ax_precip.bar(
        plot_df["Date"],
        plot_df["Precip_mm"],
        width=1.0,
        color=colors,
        linewidth=0.0,
        align="center",
        alpha=0.5,
    )
    ax_precip.set_ylabel("Precipitation (mm/day)")
    ax_precip.set_xlim(ax.get_xlim())

    h, lab = ax.get_legend_handles_labels()
    h.extend([rain_patch, snow_patch])
    lab.extend(["Rain (T > 0°C)", "Snow (T ≤ 0°C)"])
    ax.legend(h, lab, frameon=False, loc="best")

    fig.autofmt_xdate()
    plt.tight_layout()

    if output_path is None:
        out = _SCRIPT_DIR / f"{_safe_plot_stem(site_title)}_leaky_bucket_timeseries.png"
    else:
        out = Path(output_path)

    fig.savefig(out, dpi=150, bbox_inches="tight")
    plt.close(fig)
    return out.resolve()


# ---------------------------------------------------------------------------
# Driver parsing (Situkuyuk_driver.dat style)
# ---------------------------------------------------------------------------


def _read_driver_keyword(driver_path: Union[str, Path], keyword: str) -> float:
    """Return the numeric value after ``keyword`` on a non-comment line."""
    path = Path(driver_path)
    with path.open(encoding="utf-8", errors="replace") as f:
        for raw in f:
            line = raw.split("#")[0].strip()
            if not line:
                continue
            parts = line.split()
            if len(parts) >= 2 and parts[0] == keyword:
                return float(parts[1])
    raise ValueError(f"Keyword '{keyword}' not found in {path}")


def read_initial_lake_depth_m(driver_path: Union[str, Path]) -> float:
    """Initial liquid water thickness from driver ``h10`` (m)."""
    return _read_driver_keyword(driver_path, "h10")


def read_latitude_deg(driver_path: Union[str, Path]) -> float:
    """Latitude from driver ``phi`` (deg N), for Hamon PET."""
    return _read_driver_keyword(driver_path, "phi")


# ---------------------------------------------------------------------------
# Leaky bucket + PET (from leaky_bucket.ipynb; PET fixed to use explicit dates)
# ---------------------------------------------------------------------------


def gaussian_smooth_level(
    level: np.ndarray,
    *,
    window: int = 21,
    sigma: Optional[float] = None,
    min_level_m: float = 0.0,
) -> np.ndarray:
    """
    Symmetric 1-D Gaussian smooth with edge padding (reflect would change ends; edge repeats
    endpoints). Produces gentler transitions at abrupt step changes (e.g. cold-lock to h10)
    than a short flat rolling mean. ``window`` is forced odd and >= 3 when > 1.
    """
    y = np.asarray(level, dtype=float)
    n = y.size
    if n == 0:
        return y
    w = int(window)
    if w <= 1:
        return y.copy()
    if w % 2 == 0:
        w += 1
    half = w // 2
    sig = float(sigma) if sigma is not None else w / 4.0
    if sig <= 0.0:
        raise ValueError("sigma must be positive")
    x = np.arange(-half, half + 1, dtype=float)
    kern = np.exp(-0.5 * (x / sig) ** 2)
    kern /= kern.sum()
    padded = np.pad(y, (half, half), mode="edge")
    out = np.convolve(padded, kern, mode="valid")
    assert out.shape == y.shape
    floor = float(min_level_m)
    return np.maximum(out, floor)


def pond_water_balance(
    params: Tuple[float, float, float],
    precip_m: np.ndarray,
    pet_m: np.ndarray,
    initial_depth_m: float,
    *,
    min_level_m: float = 0.0,
) -> np.ndarray:
    """
    Daily depth (m). params = (catchment_runoff_ratio, seepage_m_day, et_scale).
    inflow = precip * (1 + c_ratio); outflow = seepage + PET * et_scale.
    Depth is clamped to [min_level_m, initial_depth_m] each day (cannot exceed initial level).
    """
    c_ratio, seepage_m_day, et_scale = params
    h_max = float(initial_depth_m)
    h_min = float(min_level_m)
    depths = np.zeros(len(precip_m), dtype=float)
    current = h_max
    for t in range(len(precip_m)):
        inflow = precip_m[t] * (1.0 + c_ratio)
        outflow = seepage_m_day + pet_m[t] * et_scale
        current = max(h_min, min(h_max, current + inflow - outflow))
        depths[t] = current
    return depths


def rolling_cold_lock_mask(
    temp_c: np.ndarray,
    *,
    warm_temp_threshold_c: float = 5.0,
    cold_lock_days: int = 5,
) -> np.ndarray:
    """
    True on day *i* when **each** of the last ``cold_lock_days`` days (inclusive) is strictly
    below ``warm_temp_threshold_c``. The first ``cold_lock_days - 1`` indices are always False
    (full window required). Matches ``level_from_rolling_cold_leaky_bucket`` logic.
    """
    if cold_lock_days < 1:
        raise ValueError("cold_lock_days must be >= 1")

    temp_c = np.asarray(temp_c, dtype=float)
    n = len(temp_c)
    thr = float(warm_temp_threshold_c)
    w = int(cold_lock_days)

    cold_lock = np.zeros(n, dtype=bool)
    for i in range(w - 1, n):
        cold_lock[i] = bool(np.all(temp_c[i - w + 1 : i + 1] < thr))
    return cold_lock


def level_from_rolling_cold_leaky_bucket(
    meteo_df: pd.DataFrame,
    precip_m: np.ndarray,
    pet_m: np.ndarray,
    leaky_params: Tuple[float, float, float],
    initial_depth_m: float,
    *,
    warm_temp_threshold_c: float = 5.0,
    cold_lock_days: int = 5,
    min_level_m: float = 0.0,
) -> np.ndarray:
    """
    Leaky bucket applies on day *i* unless **each** of the last ``cold_lock_days`` days
    (indices ``i - cold_lock_days + 1`` … ``i``, inclusive) has air temp **strictly below**
    ``warm_temp_threshold_c``. Those "cold-locked" days hold ``initial_depth_m``.
    The first ``cold_lock_days - 1`` days are never cold-locked (full window required).
    On the first day **after** a cold-lock spell, depth resets to ``initial_depth_m`` (spring).
    Dynamic depths are clamped to ``[min_level_m, initial_depth_m]`` (never below ``min_level_m``).
    """
    if cold_lock_days < 1:
        raise ValueError("cold_lock_days must be >= 1")

    n = len(meteo_df)
    temp = meteo_df["Temp"].to_numpy(dtype=float)
    precip_m = np.asarray(precip_m, dtype=float)
    pet_m = np.asarray(pet_m, dtype=float)

    cold_lock = rolling_cold_lock_mask(
        temp,
        warm_temp_threshold_c=warm_temp_threshold_c,
        cold_lock_days=cold_lock_days,
    )

    c_ratio, seepage_m_day, et_scale = leaky_params
    h_max = float(initial_depth_m)
    h_min = float(min_level_m)
    level_m = np.zeros(n, dtype=float)
    current = h_max
    prev_lock = False

    for i in range(n):
        if cold_lock[i]:
            level_m[i] = h_max
            current = h_max
            prev_lock = True
        else:
            if prev_lock:
                current = h_max
            prev_lock = False
            inflow = precip_m[i] * (1.0 + c_ratio)
            outflow = seepage_m_day + pet_m[i] * et_scale
            current = max(h_min, min(h_max, current + inflow - outflow))
            level_m[i] = current

    return level_m


def calculate_daily_pet_m(
    temp_c: np.ndarray,
    dates: pd.Series,
    lat_deg: float,
) -> np.ndarray:
    """Hamon PET (m/day) from air temperature (°C) and latitude."""
    day_of_year = pd.to_datetime(dates).dt.dayofyear.to_numpy()
    gamma = 2 * np.pi / 365 * (day_of_year - 1)
    declination = (
        0.006918
        - 0.399912 * np.cos(gamma)
        + 0.070257 * np.sin(gamma)
        - 0.006758 * np.cos(2 * gamma)
        + 0.000907 * np.sin(2 * gamma)
    )
    lat_rad = np.radians(lat_deg)
    cos_hr_angle = -np.tan(lat_rad) * np.tan(declination)
    cos_hr_angle = np.clip(cos_hr_angle, -1.0, 1.0)
    hr_angle = np.arccos(cos_hr_angle)
    daylight_hours = 2 * np.degrees(hr_angle) / 15

    temp_c = np.asarray(temp_c, dtype=float)
    es = 0.6108 * np.exp((17.27 * temp_c) / (temp_c + 237.3))
    pet_mm = (
        2.1 * (daylight_hours / 12.0) ** 2 * (es / (temp_c + 273.3)) * 100.0
    )
    return pet_mm / 1000.0


def load_meteo_dataframe(meteo_path: Union[str, Path]) -> pd.DataFrame:
    """Load meteo CSV; add Date, Temp (°C), Precip (m/day)."""
    df = pd.read_csv(meteo_path)
    df = df.copy()
    df["Date"] = pd.to_datetime(df[["Year", "Month", "Day"]])
    # LAKE meteo: Temp in K -> °C (match leaky_bucket.ipynb: subtract 273)
    df["Temp"] = df["Temp"] - 273.0
    # Precip in file is m/s -> m/day
    df["Precip"] = df["Precip"].astype(float) * 86400.0
    df.loc[df["Precip"] < 0, "Precip"] = 0.0
    return df


@dataclass
class InflowStatic:
    """Static tributary fields (tribheat=2 style); use -999 for unused tracers."""

    width: float = 0.5
    u: float = 0.1
    depth: float = 2.5
    sal: float = -999.0
    ux: float = -999.0
    uy: float = -999.0
    doc: float = -999.0
    poc: float = -999.0
    dic: float = -999.0
    ch4: float = -999.0
    o2: float = -999.0


@dataclass
class OutflowStatic:
    # LAKE trib.f90 maps depth0/depth to water-column half-levels; use 0 (surface) not a few cm,
    # or grid rounding can collapse the outlet thickness and blow up U_tribout.
    depth0: float = 0.0
    depth: float = 2.5


# Default leaky-bucket parameters from TKL524 calibration in leaky_bucket.ipynb (illustrative).
DEFAULT_LEAKY_PARAMS: Tuple[float, float, float] = (
    5.366202951950946, #3.7780017655431504,
    0.02005233391535097, #0.012612336640402264,
    1.8491948678905278e-07 #2.4629676560539345e-08,
)

# Default floor for outflow ``level`` when LAKE ``deadvol`` is 0 (m).
DEFAULT_MIN_LEVEL_M: float = 0.01
# LAKE ``missing_value`` (``driving_params_mod.f90``): outflow ``level`` at this value disables
# level-tracking outflow under tribheat=3 (``trib.f90``).
LAKE_MISSING_VALUE = -999.0


def resolve_min_level_m(
    min_level_m: Optional[float],
    initial_depth_m: float,
) -> float:
    """Minimum leaky-bucket water level (m); must be in (0, initial_depth_m]."""
    h_max = float(initial_depth_m)
    if h_max <= 0.0:
        raise ValueError("initial_depth_m (driver h10) must be > 0")
    h_min = float(DEFAULT_MIN_LEVEL_M if min_level_m is None else min_level_m)
    if h_min <= 0.0:
        raise ValueError("min_level_m must be > 0")
    if h_min > h_max:
        raise ValueError(f"min_level_m ({h_min}) must be <= initial_depth_m / h10 ({h_max})")
    return h_min


def inflow_temperature_c(
    air_temp_c: np.ndarray,
    inflow_temp_offset_c: Optional[float] = None,
) -> np.ndarray:
    """Return inflow temperature (°C) = air temperature + offset.

    ``inflow_temp_offset_c`` is a delta added to each day's air temperature.
    Values ``None`` or ``-9999`` mean zero offset (inflow temp equals air temp).
    """
    air = np.asarray(air_temp_c, dtype=float)
    if inflow_temp_offset_c is None or inflow_temp_offset_c == -9999:
        return air.copy()
    return air + float(inflow_temp_offset_c)


def build_inflow_outflow_dataframes(
    meteo_df: pd.DataFrame,
    initial_depth_m: float,
    *,
    latitude_deg: float,
    leaky_params: Tuple[float, float, float] = DEFAULT_LEAKY_PARAMS,
    warm_temp_threshold_c: float = 5.0,
    cold_lock_days: int = 5,
    level_smooth_window: int = 21,
    level_smooth_sigma: Optional[float] = None,
    min_level_m: Optional[float] = None,
    inflow_static: Optional[InflowStatic] = None,
    outflow_static: Optional[OutflowStatic] = None,
    inflow_temp_offset_c: Optional[float] = None,
    static_inflow_temp_c: Optional[float] = None,
    use_dynamic_level: bool = True,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Return (inflows_df, outflows_df) ready to write without headers.

    ``meteo_df`` must contain columns Date, Temp (°C), Precip (m/day).

    Inflow ``temp`` is ``meteo_df["Temp"] + inflow_temp_offset_c`` (°C). Offset 0 or omitted
    uses air temperature only. ``static_inflow_temp_c`` is a deprecated alias for the offset.

    When ``use_dynamic_level`` is True (default), write **tribheat=3** bulk files: inflow
    ``U`` is discharge (m³/s) set to ``inflow_static.u`` only when the leaky bucket drives
    water level (**not** cold-locked at ``initial_depth_m``); otherwise ``U`` is 0. Outflow
    ``level`` follows the leaky bucket (see below).

    When ``use_dynamic_level`` is False, write **tribheat=2** time-dependent profile files
    (no outflow ``level`` column). ``inflow_static.u`` (m³/s) is converted to velocity
    ``U = Q / (depth * width)`` on inflow/outflow rows. **Inflow timing matches dynamic runs:**
    velocity is zero on rolling cold-lock days (same mask as tribheat=3 discharge gating).

    Dynamic leaky-bucket ``level`` applies only if ``use_dynamic_level`` is True: unless the last
    ``cold_lock_days`` are all strictly below ``warm_temp_threshold_c``; then ``initial_depth_m``.
    Resets to ``initial_depth_m`` when leaving a cold-lock spell. Depths are floored at
    ``min_level_m`` (default 0.01 m if unset). ``level`` is then Gaussian-smoothed
    (``level_smooth_window`` / optional ``level_smooth_sigma``); set ``level_smooth_window`` to 1
    to disable.
    """
    inflow_static = inflow_static or InflowStatic()
    outflow_static = outflow_static or OutflowStatic()
    h_min = resolve_min_level_m(min_level_m, initial_depth_m)

    meteo_df = meteo_df.sort_values("Date").reset_index(drop=True)
    n = len(meteo_df)

    date_str = meteo_df["Date"].dt.strftime("%Y%m%d")
    temp_offset = (
        inflow_temp_offset_c
        if inflow_temp_offset_c is not None
        else static_inflow_temp_c
    )
    inflow_temp = inflow_temperature_c(meteo_df["Temp"].to_numpy(), temp_offset)

    cold_lock = rolling_cold_lock_mask(
        meteo_df["Temp"].to_numpy(dtype=float),
        warm_temp_threshold_c=warm_temp_threshold_c,
        cold_lock_days=cold_lock_days,
    )

    if use_dynamic_level:
        pet_m = calculate_daily_pet_m(
            meteo_df["Temp"].to_numpy(),
            meteo_df["Date"],
            latitude_deg,
        )
        precip_m = meteo_df["Precip"].to_numpy(dtype=float)
        level_m = level_from_rolling_cold_leaky_bucket(
            meteo_df,
            precip_m,
            pet_m,
            leaky_params,
            initial_depth_m,
            warm_temp_threshold_c=warm_temp_threshold_c,
            cold_lock_days=cold_lock_days,
            min_level_m=h_min,
        )
        u_discharge = np.where(cold_lock, 0.0, float(inflow_static.u))

        inflows = pd.DataFrame(
            {
                "Date": date_str,
                "U": u_discharge,
                "depth": inflow_static.depth,
                "width": inflow_static.width,
                "temp": inflow_temp,
                "sal": inflow_static.sal,
                "Ux": inflow_static.ux,
                "Uy": inflow_static.uy,
                "DOC": inflow_static.doc,
                "POC": inflow_static.poc,
                "DIC": inflow_static.dic,
                "CH4": inflow_static.ch4,
                "O2": inflow_static.o2,
            }
        )

        outflow_level = level_m
        if level_smooth_window > 1:
            outflow_level = gaussian_smooth_level(
                np.asarray(outflow_level, dtype=float),
                window=level_smooth_window,
                sigma=level_smooth_sigma,
                min_level_m=h_min,
            )
        else:
            outflow_level = np.clip(outflow_level, h_min, None)

        outflows = pd.DataFrame(
            {
                "Date": date_str,
                "U": u_discharge,
                "depth0": outflow_static.depth0,
                "depth": outflow_static.depth,
                "width": inflow_static.width,
                "level": outflow_level,
            }
        )
    else:
        # tribheat=2: U is velocity (m/s). Same cold-lock gating as tribheat=3 discharge.
        q = float(inflow_static.u)
        depth = float(inflow_static.depth)
        width = float(inflow_static.width)
        cross_section = depth * width
        u_vel = (q / cross_section) if cross_section > 0.0 else 0.0
        u_daily = np.where(cold_lock, 0.0, u_vel)

        inflows = pd.DataFrame(
            {
                "Date": date_str,
                "width": width,
                "U": u_daily,
                "temp": inflow_temp,
                "sal": inflow_static.sal,
                "Ux": inflow_static.ux,
                "Uy": inflow_static.uy,
                "DOC": inflow_static.doc,
                "POC": inflow_static.poc,
                "DIC": inflow_static.dic,
                "CH4": inflow_static.ch4,
                "O2": inflow_static.o2,
            }
        )
        outflows = pd.DataFrame(
            {
                "Date": date_str,
                "width": width,
                "U": u_daily,
            }
        )

    # Match notebook: fill NaN with -999 for inflow tracers (temp is always set)
    inflows = inflows.fillna(-999.0)

    assert len(inflows) == n and len(outflows) == n
    return inflows, outflows


def generate_inflow_outflow(
    meteo_path: Union[str, Path],
    driver_path: Union[str, Path],
    inflow_out_path: Union[str, Path],
    outflow_out_path: Union[str, Path],
    *,
    latitude_deg: Optional[float] = None,
    leaky_params: Tuple[float, float, float] = DEFAULT_LEAKY_PARAMS,
    warm_temp_threshold_c: float = 5.0,
    cold_lock_days: int = 5,
    level_smooth_window: int = 21,
    level_smooth_sigma: Optional[float] = None,
    min_level_m: Optional[float] = None,
    inflow_static: Optional[InflowStatic] = None,
    outflow_static: Optional[OutflowStatic] = None,
    inflow_temp_offset_c: Optional[float] = None,
    static_inflow_temp_c: Optional[float] = None,
    show_plots: bool = False,
    use_dynamic_level: bool = True,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Main API: read meteo + driver, write inflow/outflow files.

    If ``latitude_deg`` is None, ``phi`` is read from the driver file.
    Initial depth is ``h10`` from the driver.

    Inflow temperature (°C) is daily air temperature plus ``inflow_temp_offset_c`` (default 0).
    ``static_inflow_temp_c`` is a deprecated alias for the offset.

    Inflow ``U`` is non-zero only on days when the leaky bucket applies (zero on rolling
    cold-lock days at fixed ``h10``), for both dynamic (tribheat=3 discharge) and fixed-level
    (tribheat=2 velocity) files. Fixed level has no outflow ``level`` column.

    If ``show_plots`` is True, saves a leaky-bucket timeseries PNG next to this script
    (same directory as ``generate_inflow_outflow.py``) and prints its path.

    See ``level_from_rolling_cold_leaky_bucket`` for ``warm_temp_threshold_c`` and
    ``cold_lock_days``. Outflow ``level`` is Gaussian-smoothed after the bucket unless
    ``level_smooth_window`` is 1; see ``build_inflow_outflow_dataframes`` for ``level_smooth_sigma``.
    """
    meteo_df = load_meteo_dataframe(meteo_path)
    h0 = read_initial_lake_depth_m(driver_path)
    lat = latitude_deg if latitude_deg is not None else read_latitude_deg(driver_path)

    inflows, outflows = build_inflow_outflow_dataframes(
        meteo_df,
        h0,
        latitude_deg=lat,
        leaky_params=leaky_params,
        warm_temp_threshold_c=warm_temp_threshold_c,
        cold_lock_days=cold_lock_days,
        level_smooth_window=level_smooth_window,
        level_smooth_sigma=level_smooth_sigma,
        min_level_m=min_level_m,
        inflow_static=inflow_static,
        outflow_static=outflow_static,
        inflow_temp_offset_c=inflow_temp_offset_c,
        static_inflow_temp_c=static_inflow_temp_c,
        use_dynamic_level=use_dynamic_level,
    )

    inflow_out_path = Path(inflow_out_path)
    outflow_out_path = Path(outflow_out_path)
    inflow_out_path.parent.mkdir(parents=True, exist_ok=True)
    outflow_out_path.parent.mkdir(parents=True, exist_ok=True)

    # Same as gen_in_outflows_file.ipynb: no index, no header
    inflows.to_csv(inflow_out_path, index=False, header=False)
    outflows.to_csv(outflow_out_path, index=False, header=False)

    if show_plots:
        mdf = meteo_df.sort_values("Date").reset_index(drop=True)
        saved = save_leaky_bucket_timeseries_plot(
            mdf["Date"],
            mdf["Precip"].to_numpy(),
            mdf["Temp"].to_numpy(),
            outflows["level"].to_numpy(),
            title=str(Path(meteo_path).stem),
        )
        print(f"Saved plot {saved}")

    return inflows, outflows


def _parse_leaky_params(s: str) -> Tuple[float, float, float]:
    parts = [float(x) for x in s.split(",")]
    if len(parts) != 3:
        raise argparse.ArgumentTypeError(
            "leaky_params must be three comma-separated floats: c_ratio,seepage_m_day,et_scale"
        )
    return (parts[0], parts[1], parts[2])


def main() -> None:
    p = argparse.ArgumentParser(
        description=(
            "Generate LAKE inflow/outflow files from meteo + driver. "
            "Outflow level = h10 when the last N days are all colder than --warm-threshold; "
            "otherwise leaky bucket; spring reset to h10 after such a cold spell (see --cold-lock-days)."
        )
    )
    p.add_argument("meteo", type=Path, help="Meteo CSV (e.g. Situkuyuk.dat)")
    p.add_argument("driver", type=Path, help="LAKE driver file (e.g. Situkuyuk_driver.dat)")
    p.add_argument("inflow_out", type=Path, help="Output inflows path")
    p.add_argument("outflow_out", type=Path, help="Output outflows path")
    p.add_argument(
        "--lat",
        type=float,
        default=None,
        help="Latitude (deg N) for Hamon PET; default: read ``phi`` from driver",
    )
    p.add_argument(
        "--leaky-params",
        type=_parse_leaky_params,
        default=None,
        help=(
            "Leaky-bucket parameters c_ratio,seepage_m_day,et_scale "
            f"(default: TKL524-calibrated {DEFAULT_LEAKY_PARAMS})"
        ),
    )
    p.add_argument(
        "--warm-threshold",
        type=float,
        default=5.0,
        metavar="C",
        help=(
            "Cold lock when air temp (°C) is strictly below this value on each of the last "
            "N days (--cold-lock-days); otherwise leaky bucket applies (default: 5)"
        ),
    )
    p.add_argument(
        "--cold-lock-days",
        type=int,
        default=5,
        metavar="N",
        help=(
            "Number of consecutive ending days that must all be strictly below --warm-threshold "
            "to fix level at h10; leaving that spell resets depth to h10 (default: 5)"
        ),
    )
    p.add_argument(
        "--level-smooth-window",
        type=int,
        default=21,
        metavar="DAYS",
        help=(
            "Gaussian smoothing window for outflow level in days (odd length; even values bump "
            "up by 1). Use 1 to disable smoothing (default: 21)"
        ),
    )
    p.add_argument(
        "--level-smooth-sigma",
        type=float,
        default=None,
        metavar="SIGMA",
        help=(
            "Gaussian kernel sigma in days; default is window/4 when omitted (broader kernel = "
            "smoother transitions at cold-spell boundaries)"
        ),
    )
    p.add_argument(
        "--min-level-m",
        type=float,
        default=0.5,
        metavar="M",
        help=(
            "Minimum outflow water level (m); leaky bucket never goes below this "
            f"(default {DEFAULT_MIN_LEVEL_M} if omitted). Must be > 0 and <= driver h10."
        ),
    )
    p.add_argument("--width", type=float, default=InflowStatic.width)
    p.add_argument("--u", type=float, default=InflowStatic.u, dest="u_vel")
    p.add_argument("--inflow-depth", type=float, default=InflowStatic.depth)
    p.add_argument("--sal", type=float, default=InflowStatic.sal)
    p.add_argument("--ux", type=float, default=InflowStatic.ux)
    p.add_argument("--uy", type=float, default=InflowStatic.uy)
    p.add_argument("--doc", type=float, default=InflowStatic.doc)
    p.add_argument("--poc", type=float, default=InflowStatic.poc)
    p.add_argument("--dic", type=float, default=InflowStatic.dic)
    p.add_argument("--ch4", type=float, default=InflowStatic.ch4)
    p.add_argument("--o2", type=float, default=InflowStatic.o2)
    p.add_argument(
        "--inflow-temp-offset-c",
        "--static-inflow-temp-c",
        type=float,
        default=None,
        dest="inflow_temp_offset_c",
        metavar="DELTA_C",
        help=(
            "Offset added to daily air temperature for inflow temp (°C), e.g. 2 → air T + 2. "
            "Default 0 (inflow temp equals meteo air temperature)."
        ),
    )
    p.add_argument(
        "--fixed-level",
        action="store_true",
        help=(
            "Write tribheat=2 time-dependent profile files (no leaky-bucket / level tracking). "
            "Discharge --u is converted to velocity via depth*width."
        ),
    )
    p.add_argument("--depth0", type=float, default=OutflowStatic.depth0)
    p.add_argument("--outflow-depth", type=float, default=OutflowStatic.depth)
    p.add_argument(
        "--plot",
        action="store_true",
        help=(
            "Save leaky-bucket timeseries PNG next to generate_inflow_outflow.py "
            "(<meteo_stem>_leaky_bucket_timeseries.png); no display required."
        ),
    )

    args = p.parse_args()
    if args.cold_lock_days < 1:
        p.error("--cold-lock-days must be >= 1")
    if args.level_smooth_window < 1:
        p.error("--level-smooth-window must be >= 1")
    leaky = args.leaky_params if args.leaky_params is not None else DEFAULT_LEAKY_PARAMS

    istatic = InflowStatic(
        width=args.width,
        u=args.u_vel,
        depth=args.inflow_depth,
        sal=args.sal,
        ux=args.ux,
        uy=args.uy,
        doc=args.doc,
        poc=args.poc,
        dic=args.dic,
        ch4=args.ch4,
        o2=args.o2,
    )
    ostatic = OutflowStatic(depth0=args.depth0, depth=args.outflow_depth)

    generate_inflow_outflow(
        args.meteo,
        args.driver,
        args.inflow_out,
        args.outflow_out,
        latitude_deg=args.lat,
        leaky_params=leaky,
        warm_temp_threshold_c=args.warm_threshold,
        cold_lock_days=args.cold_lock_days,
        level_smooth_window=args.level_smooth_window,
        level_smooth_sigma=args.level_smooth_sigma,
        min_level_m=args.min_level_m,
        inflow_static=istatic,
        outflow_static=ostatic,
        inflow_temp_offset_c=args.inflow_temp_offset_c,
        show_plots=args.plot,
        use_dynamic_level=not args.fixed_level,
    )
    print(f"Wrote {args.inflow_out} and {args.outflow_out}")


if __name__ == "__main__":
    main()

"""
examples
Dabrowski measured groundwater temperatures: 3.7 – 16.8 C; mean: 9.9C +-2.0. 
Stream inlet temperature was 8.5C compared with average lake temperature of 17.9C +-0.3

This is 0.012 - 0.043 m3 m-2 d-1

SRBP wetted bed surface = 3656 m2

discharge (m3/s) = (flow rate (m3 m-2 d-1) * wetted bed surface (m2)) / 86400 (s/d)
discharge_min = (0.012 * 3656) / 86400 = 0.0005
discharge_max = (0.043 * 3656) / 86400 = 0.0018

u is discharge (m3/s)

python generate_inflow_outflow.py \
  /home/amullen/LAKE_NSF/meteo/STK-245-CM2-1year-dyn.dat \
  /home/amullen/LAKE_NSF/setup/STK-245-CM2-1year-dyn_driver.dat \
  /home/amullen/LAKE_NSF/meteo/STK-245-CM2-1year-dyn_inflows_uh_ta_inflows.dat \
  /home/amullen/LAKE_NSF/meteo/STK-245-CM2-1year-dyn_outflows_uh_ta_outflow.dat \
  --width 40.0 \
  --u 0.0018 \
  --inflow-depth 1.7 \
  --outflow-depth 1.7 \
  --plot

python generate_inflow_outflow.py \
  /home/amullen/LAKE_NSF/meteo/STK-245-CM2-full.dat \
  /home/amullen/LAKE_NSF/setup/STK-245-CM2-full_driver.dat \
  /home/amullen/LAKE_NSF/meteo/STK-245-CM2-full_inflows.dat \
  /home/amullen/LAKE_NSF/meteo/STK-245-CM2-full_outflows.dat \
  --width 40.0 \
  --u 0.0018 \
  --inflow-depth 0.5 \
  --outflow-depth 1.7 \
  --plot \
  --inflow-temp-offset-c 0.0

python generate_inflow_outflow.py \
  /home/amullen/LAKE_NSF/meteo/STK-245-CM2-full-tplus2.dat \
  /home/amullen/LAKE_NSF/setup/STK-245-CM2-full-tplus2_driver.dat \
  /home/amullen/LAKE_NSF/meteo/STK-245-CM2-full-tplus2_inflows.dat \
  /home/amullen/LAKE_NSF/meteo/STK-245-CM2-full-tplus2_outflows.dat \
  --width 40.0 \
  --u 0.0018 \
  --inflow-depth 0.5 \
  --outflow-depth 1.7 \
  --plot \
  --inflow-temp-offset-c 2.0

python generate_inflow_outflow.py \
  /home/amullen/LAKE_NSF/meteo/STK-585-CM2-full.dat \
  /home/amullen/LAKE_NSF/setup/STK-585-CM2-full_driver.dat \
  /home/amullen/LAKE_NSF/meteo/STK-585-CM2-full_inflows.dat \
  /home/amullen/LAKE_NSF/meteo/STK-585-CM2-full_outflows.dat \
  --width 40.0 \
  --u 0.0018 \
  --inflow-depth 0.5 \
  --outflow-depth 1.7 \
  --plot \
  --inflow-temp-offset-c 0.0
"""
