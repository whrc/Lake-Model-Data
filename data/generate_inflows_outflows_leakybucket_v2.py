#!/usr/bin/env python3
"""
Generate LAKE tributary inflow / outflow files (mirrors ``generate_inflow_outflow.py`` API)
using the calibrated leaky-bucket water balance:

  inflow depth (m/day)  = base_inflow_m_day + P + P * c_ratio
  outflow depth (m/day) = base_outflow_m_day + PET * et_scale

Cold-lock, spring reset to ``h10``, Gaussian level smoothing, tribheat=2/3 column layout,
inflow temperature, and plotting match ``generate_inflow_outflow.py``.

Inflow dissolved O₂ (mol/m³): constant ``--o2``, missing (default ``-999``), or
``--inflow-o2-henry`` for daily air-saturated equilibrium from inflow temperature
(LAKE ``HENRY_CONST`` / ``o2_pres_atm0``).

Calibrated values live in ``leaky_bucket_params.csv`` (per pond). Use ``--pond NAME``
or pass ``--leaky-params`` / individual flags. See ``leaky_bucket.ipynb``.
"""

from __future__ import annotations

import argparse
import re
from pathlib import Path
from typing import Optional, Tuple, Union

import numpy as np
import pandas as pd

from leaky_bucket_params import resolve_lat_deg, resolve_leaky_params

from generate_inflow_outflow import (
    DEFAULT_MIN_LEVEL_M,
    InflowStatic,
    OutflowStatic,
    _read_driver_keyword,
    calculate_daily_pet_m,
    gaussian_smooth_level,
    inflow_temperature_c,
    load_meteo_dataframe,
    read_initial_lake_depth_m,
    read_latitude_deg,
    resolve_min_level_m,
    rolling_cold_lock_mask,
    save_leaky_bucket_timeseries_plot,
)

LAKE_MISSING = -999.0

# LAKE ``METH_OXYG_CONSTANTS`` / ``HENRY_CONST`` (``lake_modules.f90``, ``phys_func.f90``).
KELVIN0_C = 273.15
HENRY_CONST0_O2 = 1.3e-5  # mol/(m**3*Pa)
HENRY_TEMP_DEP_O2 = 1.7e3  # K
HENRY_TEMP_REF_K = 298.15
O2_PRES_ATM_DEFAULT_PA = 21278.0  # o2_pres_atm0

# Illustrative defaults; prefer posteriors from leaky_bucket.ipynb
LeakyParamsV2 = Tuple[float, float, float, float]
DEFAULT_LEAKY_PARAMS_V2: LeakyParamsV2 = (0.001, 5.0, 1.0, 0.0)
DEFAULT_WARM_TEMP_THRESHOLD_C = 5.0
DEFAULT_COLD_LOCK_DAYS = 5
DEFAULT_LEVEL_SMOOTH_WINDOW = 21


def read_area_lake_m2(driver_path: Union[str, Path]) -> float:
    return _read_driver_keyword(driver_path, "area_lake")


def daily_inflow_depth_m(
    precip_m_day: float,
    *,
    base_inflow_m_day: float,
    c_ratio: float,
) -> float:
    p = float(precip_m_day)
    return float(base_inflow_m_day) + p + p * float(c_ratio)


def daily_outflow_depth_m(
    pet_m_day: float,
    *,
    et_scale: float,
    base_outflow_m_day: float = 0.0,
) -> float:
    return float(base_outflow_m_day) + float(pet_m_day) * float(et_scale)


def level_from_leaky_bucket_v2(
    temp_c: np.ndarray,
    precip_m: np.ndarray,
    pet_m: np.ndarray,
    *,
    h0: float,
    leaky_params: LeakyParamsV2,
    warm_temp_threshold_c: float = DEFAULT_WARM_TEMP_THRESHOLD_C,
    cold_lock_days: int = DEFAULT_COLD_LOCK_DAYS,
    min_level_m: float = 0.0,
) -> np.ndarray:
    """
    Same timing as ``level_from_rolling_cold_leaky_bucket`` in ``generate_inflow_outflow.py``:
    cold-lock at ``h0``, spring reset when leaving a cold spell; otherwise new inflow/outflow
    depth balance.
    """
    base_inflow_m_day, c_ratio, et_scale, base_outflow_m_day = leaky_params
    temp_c = np.asarray(temp_c, dtype=float)
    precip_m = np.asarray(precip_m, dtype=float)
    pet_m = np.asarray(pet_m, dtype=float)
    n = len(temp_c)

    cold_lock = rolling_cold_lock_mask(
        temp_c,
        warm_temp_threshold_c=warm_temp_threshold_c,
        cold_lock_days=cold_lock_days,
    )

    h_max = float(h0)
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
            inf = daily_inflow_depth_m(
                precip_m[i],
                base_inflow_m_day=base_inflow_m_day,
                c_ratio=c_ratio,
            )
            outf = daily_outflow_depth_m(
                pet_m[i],
                et_scale=et_scale,
                base_outflow_m_day=base_outflow_m_day,
            )
            current = max(h_min, min(h_max, current + inf - outf))
            level_m[i] = current

    return level_m


def simulate_pond_levels(
    dates: Union[pd.Series, np.ndarray],
    precip_m: np.ndarray,
    pet_m: np.ndarray,
    temp_c: np.ndarray,
    *,
    h0: float,
    base_inflow_m_day: float,
    c_ratio: float,
    et_scale: float,
    base_outflow_m_day: float = 0.0,
    warm_temp_threshold_c: float = DEFAULT_WARM_TEMP_THRESHOLD_C,
    cold_lock_days: int = DEFAULT_COLD_LOCK_DAYS,
    min_level_m: float = 0.0,
) -> np.ndarray:
    """Notebook / MCMC helper; same physics as ``level_from_leaky_bucket_v2``."""
    return level_from_leaky_bucket_v2(
        temp_c,
        precip_m,
        pet_m,
        h0=h0,
        leaky_params=(base_inflow_m_day, c_ratio, et_scale, base_outflow_m_day),
        warm_temp_threshold_c=warm_temp_threshold_c,
        cold_lock_days=cold_lock_days,
        min_level_m=min_level_m,
    )


def outflow_level_for_lake(
    temp_c: np.ndarray,
    precip_m: np.ndarray,
    pet_m: np.ndarray,
    *,
    initial_depth_m: float,
    leaky_params: LeakyParamsV2,
    warm_temp_threshold_c: float = DEFAULT_WARM_TEMP_THRESHOLD_C,
    cold_lock_days: int = DEFAULT_COLD_LOCK_DAYS,
    min_level_m: Optional[float] = None,
    level_smooth_window: int = DEFAULT_LEVEL_SMOOTH_WINDOW,
    level_smooth_sigma: Optional[float] = None,
) -> np.ndarray:
    """
    Outflow ``level`` written for LAKE trib files: leaky bucket with ``resolve_min_level_m``,
    optional Gaussian smoothing, then capped at driver h10 / ``initial_depth_m``.
    """
    h_min = resolve_min_level_m(min_level_m, initial_depth_m)
    level_m = level_from_leaky_bucket_v2(
        temp_c,
        precip_m,
        pet_m,
        h0=initial_depth_m,
        leaky_params=leaky_params,
        warm_temp_threshold_c=warm_temp_threshold_c,
        cold_lock_days=cold_lock_days,
        min_level_m=h_min,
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
    return np.minimum(outflow_level, float(initial_depth_m))


def depth_rate_to_discharge_m3s(depth_m_per_day: np.ndarray, area_m2: float) -> np.ndarray:
    depth_m_per_day = np.asarray(depth_m_per_day, dtype=float)
    return depth_m_per_day * float(area_m2) / 86400.0


def lake_henry_constant(
    temp_k: np.ndarray,
    *,
    henry_const0: float = HENRY_CONST0_O2,
    temp_dep: float = HENRY_TEMP_DEP_O2,
    temp_ref_k: float = HENRY_TEMP_REF_K,
) -> np.ndarray:
    """Match LAKE ``HENRY_CONST`` — Henry constant [mol/(m³·Pa)] at temperature ``temp_k``."""
    temp_k = np.asarray(temp_k, dtype=float)
    return henry_const0 * np.exp(temp_dep * (1.0 / temp_k - 1.0 / temp_ref_k))


def inflow_o2_equilibrium_mol_m3(
    inflow_temp_c: np.ndarray,
    *,
    o2_pres_atm_pa: float = O2_PRES_ATM_DEFAULT_PA,
) -> np.ndarray:
    """
    Dissolved O₂ at air–water equilibrium (mol/m³), same as LAKE surface clip:
    ``o2_pres_atm * HENRY_CONST(...)`` with default ``o2_pres_atm0``.
    """
    temp_c = np.asarray(inflow_temp_c, dtype=float)
    temp_k = temp_c + KELVIN0_C
    henry = lake_henry_constant(temp_k)
    return o2_pres_atm_pa * henry


def resolve_inflow_o2_column(
    inflow_temp_c: np.ndarray,
    inflow_static: InflowStatic,
    *,
    inflow_o2_from_inflow_temp: bool,
) -> np.ndarray:
    """Tributary O₂ column: missing (-999), constant scalar, or daily Henry saturation."""
    n = len(inflow_temp_c)
    if inflow_o2_from_inflow_temp:
        return inflow_o2_equilibrium_mol_m3(inflow_temp_c)
    if inflow_static.o2 > -900:
        return np.full(n, float(inflow_static.o2), dtype=float)
    return np.full(n, LAKE_MISSING, dtype=float)


def build_inflow_outflow_dataframes(
    meteo_df: pd.DataFrame,
    initial_depth_m: float,
    *,
    latitude_deg: float,
    leaky_params: LeakyParamsV2 = DEFAULT_LEAKY_PARAMS_V2,
    area_lake_m2: float,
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
    static_level_at_h10: bool = False,
    zero_inflow: bool = False,
    inflow_o2_from_inflow_temp: bool = False,
    inflow_o2_pres_atm_pa: float = O2_PRES_ATM_DEFAULT_PA,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """
    Parallel to ``generate_inflow_outflow.build_inflow_outflow_dataframes``.

    Dynamic tribheat=3: inflow ``U`` is catchment discharge (m³/s) from the leaky-bucket
    inflow depth on open-water days, zero on cold-lock days. Outflow ``level`` follows the
    bucket unless ``static_level_at_h10`` is True (constant ``initial_depth_m`` / h10).
    Outflow ``U`` matches inflow ``U`` (LAKE adjusts outlet Q when ``level`` is set).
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

    precip_m = meteo_df["Precip"].to_numpy(dtype=float)
    inflow_depth_rate = np.array(
        [
            daily_inflow_depth_m(p, base_inflow_m_day=leaky_params[0], c_ratio=leaky_params[1])
            for p in precip_m
        ],
        dtype=float,
    )
    q_in = depth_rate_to_discharge_m3s(inflow_depth_rate, area_lake_m2)
    if zero_inflow:
        u_discharge = np.zeros(len(meteo_df), dtype=float)
    else:
        u_discharge = np.where(cold_lock, 0.0, q_in)

    if inflow_o2_from_inflow_temp:
        inflow_o2 = inflow_o2_equilibrium_mol_m3(
            inflow_temp, o2_pres_atm_pa=inflow_o2_pres_atm_pa
        )
    else:
        inflow_o2 = resolve_inflow_o2_column(
            inflow_temp,
            inflow_static,
            inflow_o2_from_inflow_temp=False,
        )

    if use_dynamic_level:
        if static_level_at_h10:
            outflow_level = np.full(n, float(initial_depth_m))
        else:
            pet_m = calculate_daily_pet_m(
                meteo_df["Temp"].to_numpy(),
                meteo_df["Date"],
                latitude_deg,
            )
            outflow_level = outflow_level_for_lake(
                meteo_df["Temp"].to_numpy(dtype=float),
                precip_m,
                pet_m,
                initial_depth_m=initial_depth_m,
                leaky_params=leaky_params,
                warm_temp_threshold_c=warm_temp_threshold_c,
                cold_lock_days=cold_lock_days,
                min_level_m=min_level_m,
                level_smooth_window=level_smooth_window,
                level_smooth_sigma=level_smooth_sigma,
            )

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
                "O2": inflow_o2,
            }
        )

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
        q = u_discharge
        depth = float(inflow_static.depth)
        width = float(inflow_static.width)
        cross_section = depth * width
        u_vel = np.where(cross_section > 0.0, q / cross_section, 0.0)

        inflows = pd.DataFrame(
            {
                "Date": date_str,
                "width": width,
                "U": u_vel,
                "temp": inflow_temp,
                "sal": inflow_static.sal,
                "Ux": inflow_static.ux,
                "Uy": inflow_static.uy,
                "DOC": inflow_static.doc,
                "POC": inflow_static.poc,
                "DIC": inflow_static.dic,
                "CH4": inflow_static.ch4,
                "O2": inflow_o2,
            }
        )
        outflows = pd.DataFrame(
            {
                "Date": date_str,
                "width": width,
                "U": u_vel,
            }
        )

    inflows = inflows.fillna(LAKE_MISSING)
    assert len(inflows) == n and len(outflows) == n
    return inflows, outflows


def generate_inflow_outflow(
    meteo_path: Union[str, Path],
    driver_path: Union[str, Path],
    inflow_out_path: Union[str, Path],
    outflow_out_path: Union[str, Path],
    *,
    latitude_deg: Optional[float] = None,
    leaky_params: LeakyParamsV2 = DEFAULT_LEAKY_PARAMS_V2,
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
    static_level_at_h10: bool = False,
    zero_inflow: bool = False,
    inflow_o2_from_inflow_temp: bool = False,
    inflow_o2_pres_atm_pa: float = O2_PRES_ATM_DEFAULT_PA,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    meteo_df = load_meteo_dataframe(meteo_path)
    h0 = read_initial_lake_depth_m(driver_path)
    lat = latitude_deg if latitude_deg is not None else read_latitude_deg(driver_path)
    area_m2 = read_area_lake_m2(driver_path)

    inflows, outflows = build_inflow_outflow_dataframes(
        meteo_df,
        h0,
        latitude_deg=lat,
        leaky_params=leaky_params,
        area_lake_m2=area_m2,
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
        static_level_at_h10=static_level_at_h10,
        zero_inflow=zero_inflow,
        inflow_o2_from_inflow_temp=inflow_o2_from_inflow_temp,
        inflow_o2_pres_atm_pa=inflow_o2_pres_atm_pa,
    )

    inflow_out_path = Path(inflow_out_path)
    outflow_out_path = Path(outflow_out_path)
    inflow_out_path.parent.mkdir(parents=True, exist_ok=True)
    outflow_out_path.parent.mkdir(parents=True, exist_ok=True)
    inflows.to_csv(inflow_out_path, index=False, header=False)
    outflows.to_csv(outflow_out_path, index=False, header=False)

    if show_plots and use_dynamic_level:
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


# Backward-compatible alias
generate_leaky_bucket_trib_files = generate_inflow_outflow


def leaky_statics_from_driver(
    driver_path: Union[str, Path],
    *,
    inflow_depth: Optional[float] = None,
    width: Optional[float] = None,
) -> Tuple[InflowStatic, OutflowStatic]:
    """Match CLI defaults: inflow depth/width from args or ``InflowStatic``; outflow depth = driver h10."""
    h10 = read_initial_lake_depth_m(driver_path)
    istatic = InflowStatic(
        width=float(width if width is not None else InflowStatic.width),
        u=0.0,
        depth=float(inflow_depth if inflow_depth is not None else InflowStatic.depth),
    )
    ostatic = OutflowStatic(depth=float(h10))
    return istatic, ostatic


def write_leaky_tributaries_for_pond(
    pond: str,
    meteo_path: Union[str, Path],
    driver_path: Union[str, Path],
    inflow_out_path: Union[str, Path],
    outflow_out_path: Union[str, Path],
    *,
    inflow_temp_offset_c: Optional[float] = None,
    leaky_params: Optional[LeakyParamsV2] = None,
    min_level_m: Optional[float] = None,
    inflow_depth: Optional[float] = None,
    inflow_static: Optional[InflowStatic] = None,
    inflow_o2_from_inflow_temp: bool = False,
    use_dynamic_level: bool = True,
    **kwargs: object,
) -> Tuple[pd.DataFrame, pd.DataFrame]:
    """Preferred entry for SA / prep: same path as ``python generate_inflows_outflows_leakybucket_v2.py``."""
    istatic, ostatic = leaky_statics_from_driver(driver_path, inflow_depth=inflow_depth)
    if inflow_static is not None:
        istatic = inflow_static
    leaky = leaky_params or resolve_leaky_params(pond=pond)
    return generate_inflow_outflow(
        meteo_path,
        driver_path,
        inflow_out_path,
        outflow_out_path,
        leaky_params=leaky,
        inflow_static=istatic,
        outflow_static=ostatic,
        inflow_temp_offset_c=inflow_temp_offset_c,
        min_level_m=min_level_m,
        inflow_o2_from_inflow_temp=inflow_o2_from_inflow_temp,
        use_dynamic_level=use_dynamic_level,
        **kwargs,
    )


def patch_setup_tribheat3(
    setup_path: Union[str, Path],
    *,
    inflow_basename: str,
    outflow_basename: str,
) -> None:
    path = Path(setup_path)
    text = path.read_text(encoding="utf-8")

    trib_block = (
        "# --- leaky_bucket_v2 tributaries (tribheat=3)\n"
        "tribheat 3\n"
        "N_tribin 1\n"
        "1\n"
        "N_triblev 1\n"
        f"fileinflow  '{inflow_basename}'\n"
        f"fileoutflow '{outflow_basename}'\n"
        "iefflloc 1\n"
        "dttribupdate 1.\n"
    )

    active = re.compile(
        r"(?ms)^tribheat\s+\d+\n"
        r"N_tribin\s+\d+\n"
        r"(?:.*?\n)*?"
        r"^dttribupdate\s+[\d.]+\n",
    )
    if active.search(text):
        text = active.sub(trib_block, text, count=1)
    else:
        commented = re.compile(
            r"(?ms)^#tribheat\s+\d+\n"
            r"#N_tribin\s+\d+\n"
            r"#1\n"
            r"#N_triblev\s+\d+\n"
            r"#fileinflow\s+'[^']+'\n"
            r"#fileoutflow\s+'[^']+'\n"
            r"#iefflloc\s+\d+\n"
            r"#dttribupdate\s+[\d.]+\n"
            r"#\n"
            r"tribheat\s+0\n"
            r"N_tribin\s+0\n"
            r"N_triblev\s+0\n"
            r"iefflloc\s+0\n"
            r"dttribupdate\s+0\.\n",
        )
        if commented.search(text):
            text = commented.sub(trib_block, text, count=1)
        else:
            raise ValueError(f"Could not find tributary block to replace in {path}")

    stale = re.compile(
        r"(?ms)^tribheat\s+0\n"
        r"N_tribin\s+0\n"
        r"N_triblev\s+0\n"
        r"iefflloc\s+0\n"
        r"dttribupdate\s+0\.\n",
    )
    text = stale.sub("", text)
    path.write_text(text, encoding="utf-8")


def _parse_leaky_params_v2(s: str) -> LeakyParamsV2:
    parts = [float(x) for x in s.split(",")]
    if len(parts) == 3:
        return (parts[0], parts[1], parts[2], 0.0)
    if len(parts) == 4:
        return (parts[0], parts[1], parts[2], parts[3])
    raise argparse.ArgumentTypeError(
        "leaky-params must be three or four comma-separated floats: "
        "base_inflow_m_day,c_ratio,et_scale[,base_outflow_m_day]"
    )


def main() -> None:
    p = argparse.ArgumentParser(
        description=(
            "Generate LAKE inflow/outflow files from meteo + driver (v2 leaky bucket). "
            "Same cold-lock / level-tracking layout as generate_inflow_outflow.py."
        )
    )
    p.add_argument("meteo", type=Path, help="Meteo CSV (e.g. Situkuyuk-2022-2024.dat)")
    p.add_argument("driver", type=Path, help="LAKE driver file")
    p.add_argument("inflow_out", type=Path, help="Output inflows path")
    p.add_argument("outflow_out", type=Path, help="Output outflows path")
    p.add_argument(
        "--lat",
        type=float,
        default=None,
        help="Latitude (deg N) for Hamon PET; default: read ``phi`` from driver",
    )
    p.add_argument(
        "--pond",
        type=str,
        default=None,
        metavar="NAME",
        help=(
            "Pond/site name (Situkuyuk, TKL524, TKL884). "
            "Loads missing leaky-bucket params from leaky_bucket_params.csv."
        ),
    )
    p.add_argument(
        "--leaky-params",
        type=_parse_leaky_params_v2,
        default=None,
        help=(
            "base_inflow_m_day,c_ratio,et_scale[,base_outflow_m_day] "
            "(overrides --pond and individual flags)"
        ),
    )
    p.add_argument("--base-inflow-m-day", type=float, default=None)
    p.add_argument("--c-ratio", type=float, default=None)
    p.add_argument("--et-scale", type=float, default=None)
    p.add_argument("--base-outflow-m-day", type=float, default=None)
    p.add_argument(
        "--warm-threshold",
        type=float,
        default=5.0,
        metavar="C",
        help="Cold-lock threshold (°C); default 5",
    )
    p.add_argument(
        "--cold-lock-days",
        type=int,
        default=5,
        metavar="N",
        help="Rolling cold-lock window (days); default 5",
    )
    p.add_argument(
        "--level-smooth-window",
        type=int,
        default=DEFAULT_LEVEL_SMOOTH_WINDOW,
        metavar="DAYS",
    )
    p.add_argument("--level-smooth-sigma", type=float, default=None, metavar="SIGMA")
    p.add_argument(
        "--min-level-m",
        type=float,
        default=None,
        metavar="M",
        help=f"Minimum outflow level (m); default {DEFAULT_MIN_LEVEL_M}",
    )
    p.add_argument("--width", type=float, default=InflowStatic.width)
    p.add_argument(
        "--inflow-depth",
        type=float,
        default=InflowStatic.depth,
        help="Tributary inflow depth column (m); outflow U uses driver h10 for depth",
    )
    p.add_argument("--sal", type=float, default=InflowStatic.sal)
    p.add_argument("--ux", type=float, default=InflowStatic.ux)
    p.add_argument("--uy", type=float, default=InflowStatic.uy)
    p.add_argument("--doc", type=float, default=InflowStatic.doc)
    p.add_argument("--poc", type=float, default=InflowStatic.poc)
    p.add_argument("--dic", type=float, default=InflowStatic.dic)
    p.add_argument("--ch4", type=float, default=InflowStatic.ch4)
    p.add_argument("--o2", type=float, default=InflowStatic.o2)
    p.add_argument(
        "--inflow-o2-henry",
        action="store_true",
        help=(
            "Set inflow O2 to air-saturated Henry equilibrium from daily inflow "
            "temperature (LAKE Henry constants; mol/m³). Overrides --o2."
        ),
    )
    p.add_argument(
        "--inflow-o2-pres-atm-pa",
        type=float,
        default=O2_PRES_ATM_DEFAULT_PA,
        metavar="PA",
        help=f"O2 partial pressure for --inflow-o2-henry; default {O2_PRES_ATM_DEFAULT_PA}",
    )
    p.add_argument(
        "--inflow-temp-offset-c",
        "--static-inflow-temp-c",
        type=float,
        default=None,
        dest="inflow_temp_offset_c",
        metavar="DELTA_C",
    )
    p.add_argument(
        "--static-level-h10",
        action="store_true",
        help=(
            "Tribheat=3: keep outflow level at driver h10 every day "
            "(skip leaky-bucket level; inflow U still from bucket)."
        ),
    )
    p.add_argument(
        "--zero-inflow",
        action="store_true",
        help="Set tributary inflow discharge to 0 m³/s every day (outflow U also 0).",
    )
    p.add_argument(
        "--fixed-level",
        action="store_true",
        help="Write tribheat=2 profile files (no outflow level column).",
    )
    p.add_argument("--depth0", type=float, default=OutflowStatic.depth0)
    p.add_argument(
        "--outflow-depth",
        type=float,
        default=None,
        help="Outflow structure depth (m); default driver h10",
    )
    p.add_argument(
        "--plot",
        action="store_true",
        help="Save leaky-bucket timeseries PNG next to generate_inflow_outflow.py",
    )
    p.add_argument(
        "--patch-setup",
        type=Path,
        default=None,
        metavar="SETUP.DAT",
        help="Enable tribheat=3 and point fileinflow/fileoutflow at outputs",
    )

    args = p.parse_args()
    if args.cold_lock_days < 1:
        p.error("--cold-lock-days must be >= 1")
    if args.level_smooth_window < 1:
        p.error("--level-smooth-window must be >= 1")
    if args.fixed_level and args.static_level_h10:
        p.error("--fixed-level and --static-level-h10 cannot be used together")

    leaky = resolve_leaky_params(
        pond=args.pond,
        leaky_params=args.leaky_params,
        base_inflow_m_day=args.base_inflow_m_day,
        c_ratio=args.c_ratio,
        et_scale=args.et_scale,
        base_outflow_m_day=args.base_outflow_m_day,
        defaults=DEFAULT_LEAKY_PARAMS_V2,
    )
    lat_deg = resolve_lat_deg(args.pond, args.lat) if args.pond else args.lat

    h10 = read_initial_lake_depth_m(args.driver)
    out_depth = float(h10 if args.outflow_depth is None else args.outflow_depth)

    istatic = InflowStatic(
        width=args.width,
        u=0.0,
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
    ostatic = OutflowStatic(depth0=args.depth0, depth=out_depth)

    inflows, outflows = generate_inflow_outflow(
        args.meteo,
        args.driver,
        args.inflow_out,
        args.outflow_out,
        latitude_deg=lat_deg,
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
        static_level_at_h10=args.static_level_h10,
        zero_inflow=args.zero_inflow,
        inflow_o2_from_inflow_temp=args.inflow_o2_henry,
        inflow_o2_pres_atm_pa=args.inflow_o2_pres_atm_pa,
    )

    print(f"Wrote {args.inflow_out} and {args.outflow_out}")
    print(
        f"  pond = {args.pond!r}\n"
        f"  leaky_params (base_inflow, c_ratio, et_scale, base_outflow) = {leaky}\n"
        f"  Q_in max = {inflows['U'].max():.6g} m³/s"
    )
    if "level" in outflows.columns:
        print(f"  level min/max = {outflows['level'].min():.3f} / {outflows['level'].max():.3f} m")

    if args.patch_setup is not None:
        patch_setup_tribheat3(
            args.patch_setup,
            inflow_basename=Path(args.inflow_out).name,
            outflow_basename=Path(args.outflow_out).name,
        )
        print(f"Patched setup: {args.patch_setup}")


if __name__ == "__main__":
    main()
