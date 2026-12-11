import functools as ft

import shutil
import multiprocessing
import ast
import subprocess
import re
import datetime
import os
import shlex
import sys
from pathlib import Path
from functools import partial
import numpy as np
from scipy.stats import loguniform, uniform
import pandas as pd
import numpy as np
import seaborn as sns
import matplotlib.pyplot as plt
from matplotlib.backends.backend_pdf import PdfPages
import matplotlib.dates as mdates
import glob
import argparse
import yaml

# generate_inflow_outflow.py (Lake-Model-Data/data/)
_GIF_DIR = Path(__file__).resolve().parent.parent / "data"
if str(_GIF_DIR) not in sys.path:
    sys.path.insert(0, str(_GIF_DIR))
import generate_inflow_outflow as _gif  # noqa: E402

_LBV2_DIR = _GIF_DIR
if str(_LBV2_DIR) not in sys.path:
    sys.path.insert(0, str(_LBV2_DIR))
import generate_inflows_outflows_leakybucket_v2 as _lbv2  # noqa: E402


# Map YAML inflow SA target names → InflowStatic field (temp → inflow_temp_offset_c)
_INFLOW_TARGET_ATTR = {
    "width": "width",
    "U": "u",
    "sal": "sal",
    "Ux": "ux",
    "Uy": "uy",
    "DOC": "doc",
    "POC": "poc",
    "POCL": "poc",
    "DIC": "dic",
    "CH4": "ch4",
    "O2": "o2",
}

_INFLOW_TARGET_OUTPUT_COL = {
    "width": "width",
    "U": "U",
    "sal": "sal",
    "Ux": "Ux",
    "Uy": "Uy",
    "DOC": "DOC",
    "POC": "POC",
    "POCL": "POC",
    "DIC": "DIC",
    "CH4": "CH4",
    "O2": "O2",
    "temp": "temp",
}

# SA control flags in inflow_targets (not written to tributary static fields)
_INFLOW_CONTROL_TARGETS = frozenset({"dynamic_level", "dynamic_water_level"})


# LAKE driving_params_mod.f90: outflow level == missing_value disables level-tracking outflow.
_LAKE_MISSING_VALUE = -999.0


def _parse_dynamic_level_flag(value) -> bool:
    """Truthy → tribheat=3 + leaky-bucket level; 0 / false → tribheat=2 fixed-level profiles."""
    if isinstance(value, str):
        return value.strip().lower() not in {"0", "false", "no", "off"}
    try:
        return bool(int(float(value)))
    except (TypeError, ValueError):
        return bool(value)

# Tribheat=3 bulk inflow: when flow direction is unspecified (-999), write 0 for Ux/Uy so
# LAKE does not treat tributary direction as ``missing_value`` while concentrations use -999.
_INFLOW_UX_UY_MISSING_TO_ZERO_ATTRS = ("ux", "uy")
_INFLOW_UX_UY_MISSING_TO_ZERO_COLS = ("Ux", "Uy")


def _apply_inflow_ux_uy_zero_if_missing(istatic: _gif.InflowStatic) -> None:
    for attr in _INFLOW_UX_UY_MISSING_TO_ZERO_ATTRS:
        v = getattr(istatic, attr, None)
        if v is None:
            continue
        try:
            fv = float(v)
        except (TypeError, ValueError):
            continue
        if np.isclose(fv, -999.0, rtol=0.0, atol=0.5):
            setattr(istatic, attr, 0.0)


def _inflow_df_ux_uy_missing_to_zero(inflows_df: pd.DataFrame) -> None:
    """In-place: -999 / NaN in Ux, Uy columns → 0 (after ``fillna(-999)`` in generate_inflow_outflow)."""
    for col in _INFLOW_UX_UY_MISSING_TO_ZERO_COLS:
        if col not in inflows_df.columns:
            continue
        num = pd.to_numeric(inflows_df[col], errors="coerce")
        arr = num.to_numpy(dtype=float, copy=True)
        bad = np.isnan(arr) | np.isclose(arr, -999.0, rtol=0.0, atol=0.5)
        inflows_df.loc[bad, col] = 0.0


def _format_lake_setup_patch_value(v) -> str:
    if isinstance(v, bool):
        return "1" if v else "0"
    if isinstance(v, int) and not isinstance(v, bool):
        return str(v)
    if isinstance(v, float):
        if v == 0.0:
            return "0."
        if abs(v) >= 1e4 or (0 < abs(v) < 1e-4):
            return f"{v:.10g}"
        s = f"{v:g}"
        if "." not in s and "e" not in s.lower():
            return s + "."
        return s
    return str(v).strip()


def _patch_lake_setup_dat(setup_file: str, updates: dict) -> None:
    """Rewrite or insert LAKE ``*_setup.dat`` keyword lines (first token = keyword)."""
    if not updates:
        return
    pending = {k: _format_lake_setup_patch_value(val) for k, val in updates.items()}
    with open(setup_file, "r") as f:
        lines = f.readlines()
    out = []
    for line in lines:
        s = line.strip()
        if s.startswith("#") or not s:
            out.append(line)
            continue
        parts = s.split()
        kw0 = parts[0]
        if kw0 in pending:
            out.append(f"{kw0} {pending.pop(kw0)}\n")
        else:
            out.append(line)
    if pending:
        insert_at = len(out)
        for i, line in enumerate(out):
            if line.strip() == "end":
                insert_at = i
                break
        extra = [f"{k} {v}\n" for k, v in pending.items()]
        out[insert_at:insert_at] = extra
    with open(setup_file, "w") as f:
        f.writelines(out)


def _gif_options_from_conf(conf: dict) -> dict:
    raw = conf.get("generate_inflow_outflow_options") or {}
    kw: dict = {}

    if raw.get("lat") is not None:
        kw["latitude_deg"] = float(raw["lat"])
    lp = raw.get("leaky_params")
    if lp is not None:
        kw["leaky_params"] = tuple(float(x) for x in lp)
    if conf.get("use_leaky_bucket_v2") and conf.get("leaky_bucket_pond"):
        from leaky_bucket_params import resolve_leaky_params

        kw["leaky_params"] = resolve_leaky_params(pond=conf["leaky_bucket_pond"])
    if raw.get("warm_temp_threshold_c") is not None:
        kw["warm_temp_threshold_c"] = float(raw["warm_temp_threshold_c"])
    if raw.get("cold_lock_days") is not None:
        kw["cold_lock_days"] = int(raw["cold_lock_days"])
    if raw.get("level_smooth_window") is not None:
        kw["level_smooth_window"] = int(raw["level_smooth_window"])
    if raw.get("level_smooth_sigma") is not None:
        kw["level_smooth_sigma"] = float(raw["level_smooth_sigma"])
    if raw.get("min_level_m") is not None:
        kw["min_level_m"] = float(raw["min_level_m"])
    if raw.get("show_plots"):
        kw["show_plots"] = bool(raw["show_plots"])
    return kw


def _is_meteo_air_temp_placeholder(value) -> bool:
    """Values like -9999 mean zero offset (inflow temp = air temperature only)."""
    try:
        return float(value) <= -900.0
    except (TypeError, ValueError):
        return True


def _lake_combined_output_indicates_failure(text: str) -> bool:
    """LAKE/Fortran builds often exit with status 0 after ``STOP``; detect abort from stdout/stderr."""
    t = (text or "").lower()
    return (
        "fortran runtime error" in t
        or "error termination" in t
        or "there is no water and ice layers" in t
        # LAKE typo / alternate spelling observed in diagnostics
        or "warining in bathym:" in t
        or "warning in bathym:" in t
        or "unknown keyword [" in t
        or "not all necessary parameters are present in setup &" in t
    )


def _line_is_all_integer_tokens(s: str) -> bool:
    s = (s or "").strip()
    if not s or s.startswith("#"):
        return False
    for tok in s.split():
        try:
            int(tok)
        except ValueError:
            return False
    return True


def _normalize_ntribin_itribloc_block(
    setup_file: str,
    quadrants: list,
) -> None:
    """LAKE/N_tribin: Fortran reads tributary grid quadrant indices immediately after ``N_tribin N``.

    Templates often have ``N_tribin 0`` with no following line; when SA sets ``N_tribin`` to a
    positive count, ``read(*,*) itribloc(...)`` would otherwise consume the next keyword line
    (e.g. ``N_triblev``) and fail with \"Bad integer for item 1\".

    This removes blank lines, orphaned integer-only lines, and stray ``itribloc`` lines after
    ``N_tribin``, then inserts a single line with ``N`` integers (LAKE quadrant 1–4 per tributary).

    References: ``LAKE_NSF/source/model/driving_params_mod.f90`` (CASE ``N_tribin``).
    """
    with open(setup_file, "r") as f:
        lines = [ln.rstrip("\n\r") for ln in f.readlines()]

    idx = None
    for i, line in enumerate(lines):
        s = line.strip()
        if s.startswith("#") or not s:
            continue
        parts = s.split()
        if len(parts) >= 2 and parts[0] == "N_tribin":
            idx = i
            break

    if idx is None:
        raise ValueError(f"N_tribin not found in setup file {setup_file!r}")

    n_from_file = int(lines[idx].strip().split()[1])
    if n_from_file <= 0:
        return

    qs = [int(q) for q in quadrants]
    while len(qs) < n_from_file:
        qs.append(qs[-1] if qs else 1)
    qs = qs[:n_from_file]

    remove = set()
    j = idx + 1
    while j < len(lines):
        s = lines[j].strip()
        if s == "" or s.startswith("#"):
            remove.add(j)
            j += 1
            continue
        if _line_is_all_integer_tokens(s):
            remove.add(j)
            j += 1
            continue
        break

    new_lines = lines[: idx + 1] + [" ".join(str(q) for q in qs)] + [
        lines[k] for k in range(len(lines)) if k > idx and k not in remove
    ]

    with open(setup_file, "w") as f:
        f.write("\n".join(new_lines) + "\n")


class Auxilary_scripts():
    def parse_univariate_file(self, filepath, variable_name):
        try:
            if os.path.getsize(filepath) == 0:
                return None
            file = pd.read_csv(
                filepath, delimiter=r"\s+", skiprows=7, index_col=None, header=None
            )
        except (pd.errors.EmptyDataError, ValueError):
            return None
        file.columns = [
            "year",
            "month",
            "day",
            "hour",
            "integration_time",
            "depth",
            variable_name,
        ]
        file["Date"] = pd.to_datetime(
            {"Year": file["year"], "Month": file["month"], "Day": file["day"]}
        )

        return file
    def parse_layer_file(self,filepath):
    
        layers=pd.read_csv(filepath, delimiter=r"\s+", skiprows=19, index_col=None, header=None)
        layers.columns=['year', 'month', 'day', 'hour', 'integration_time', 'water layer thickness, m', 
                               'W mixed layer thickness, m', 'E mixed layer thickness, m', 'S mixed layer thickness, m', 'N mixed layer thickness, m',
                               'W lower layer thickness, m', 'E lower layer thickness, m', 'S lower layer thickness, m', 'N lower layer thickness, m',
                               'ice layer thickness,   m', 'snow layer thickness,  m', 'bottom ice thickness,  m', 'reservoir volume,  m**3', 'volume deficit (accumulated),  m**3']
        layers['Date'] = pd.to_datetime({'Year': layers['year'], 'Month': layers['month'], 'Day':layers['day']})
        layers['mean_mixed_layer_thickness'] = layers[['W mixed layer thickness, m', 'E mixed layer thickness, m', 'S mixed layer thickness, m', 'N mixed layer thickness, m']].mean(axis=1)
        layers['mean_lower_layer_thickness'] = layers[['W lower layer thickness, m', 'E lower layer thickness, m', 'S lower layer thickness, m', 'N lower layer thickness, m']].mean(axis=1)
        layers = layers.drop(columns = ['W mixed layer thickness, m', 'E mixed layer thickness, m', 'S mixed layer thickness, m', 'N mixed layer thickness, m',
                                        'W lower layer thickness, m', 'E lower layer thickness, m', 'S lower layer thickness, m', 'N lower layer thickness, m'])
        layers['run_name'] = filepath.split('/')[-2]

        return layers

class log_wrapper:
    def __init__(self, cmdline, tag):
        self.cmdline = cmdline
        self.tag = tag

    def __enter__(self):
        print(f"Running: {self.cmdline}")

    def __exit__(self, exc_type, exc_value, traceback):
        if exc_type:
            print(f"Error occurred in {self.tag}: {exc_value}")
        else:
            print(f"{self.tag} completed successfully.")

class SensitivityAnalysis():
    '''
    This function lets LAKE model runs in parallel
    '''
    def __init__(self, conf):     

        self.conf=conf
        self.work_dir = self.conf['work_dir']
        
        self.project_name = self.conf['project_name']
        self.path_to_model_dir = self.conf['path_to_model_dir']

        #self.file_setup = os.path.join(self.path_to_model_dir,f"setup/{self.project_name}_setup.dat")
        #self.file_driver = os.path.join(self.path_to_model_dir,f"setup/{self.project_name}_driver.dat")
        #self.file_data = os.path.join(self.path_to_model_dir,f"data/{self.project_name}.dat")
        #self.file_meteo = os.path.join(self.path_to_model_dir,f"meteo/{self.project_name}.dat")

        self.n_runs = self.conf['n_runs']
        self.run_names = []
        self.run_dirs = []
        self.run_skip = [False] * self.n_runs

        for i in range(self.n_runs):
            run_name=f"{self.project_name}-{i}"
            self.run_names.append(run_name)
            self.run_dirs.append(os.path.join(self.work_dir, run_name))

        self.target_string = ""
        self.file_list = []
        self.target_values = []
        self.setup_driver_list = []
        
        #change this parameter depending on your username in google cloud
        self.setup_folder = ""

        #self.completed_runs = []
        self.plots_output = os.path.join(self.work_dir,'plots.pdf')

    def copy_required_files(self, new_directory, new_name):
        #Copy necessary files to the new directory change this to your location on 
        #your computer if you are running from root directory then just leave it like that
        os.mkdir(os.path.join(new_directory, 'results'))
        os.mkdir(os.path.join(new_directory, 'setup'))
        #os.mkdir(os.path.join(new_directory, 'data'))
        os.mkdir(os.path.join(new_directory, 'meteo'))
                        
        source_files = [
            os.path.join(self.path_to_model_dir, 'driver_file.dat'),
            #os.path.join(self.path_to_model_dir, 'data', f'{self.project_name}.dat'),
            os.path.join(self.path_to_model_dir, 'meteo', f'{self.project_name}.dat'),
            os.path.join(self.path_to_model_dir, 'setup_file.dat'),
            os.path.join(self.path_to_model_dir, 'setup', f'{self.project_name}_setup.dat'),
            os.path.join(self.path_to_model_dir, 'setup', f'{self.project_name}_driver.dat'),
            os.path.join(self.path_to_model_dir, 'crproj'),
            os.path.join(self.path_to_model_dir, 'launch'),
            os.path.join(self.path_to_model_dir, 'lake.out'),
            os.path.join(self.path_to_model_dir, 'tools'),
            os.path.join(self.path_to_model_dir, 'source'),
            os.path.join(self.path_to_model_dir, 'objfiles'),
            os.path.join(self.path_to_model_dir, 'results/debug'),
            os.path.join(self.path_to_model_dir, 'results/control_point')
        ]

        dests = [
            new_directory,
            #os.path.join(new_directory, 'data', f'{new_name}.dat'),
            os.path.join(new_directory, 'meteo', f'{new_name}.dat'),
            new_directory,
            os.path.join(new_directory, 'setup', f'{new_name}_setup.dat'),
            os.path.join(new_directory, 'setup', f'{new_name}_driver.dat'),
            new_directory,
            new_directory,
            new_directory,
            os.path.join(new_directory, 'tools'),
            os.path.join(new_directory, 'source'),
            os.path.join(new_directory, 'objfiles'),
            os.path.join(new_directory, 'results/debug'),
            os.path.join(new_directory, 'results/control_point')
        ]

        for source, dest in zip(source_files, dests):
            try:
                if os.path.isfile(source):
                    shutil.copy2(source, dest)
                elif os.path.isdir(source):
                    shutil.copytree(source, dest)
                else:
                    print(f'{source} does not exist')
                    break
            except:
                print(f'failed to copy source file {source} to destination {dest}')
                break
    
    def find_target(self, targets, new_values, number, is_mult = False, inflows = False):
        """
        Search for the specified target string in the setup and driver files and change its value.

        Args:
            targets (str): The string to search for in the setup and driver files.
            new_values (list): A list of new values corresponding to each file in self.setup_driver_list.
            is_mult (bool): new_value has multiple values corresponding to multiple lines in setup/driver file
        """
        # Make a copy of the new_values list to avoid modifying the original list
        
        if number != len(self.setup_driver_list) and not is_mult:
            raise ValueError(f"Number of new values({len(new_values)}) must be equal to the number of files in self.setup_driver_list({len(self.setup_driver_list)}).")
        
        if targets == ["ngrid_out"]:
            for (setup_file, driver_file), target_value in zip(self.setup_driver_list, new_values):
              
                print(f"Current target: {targets}, value: {target_value}")

                self.process_file_and_update_value(setup_file, targets[0], target_value, is_mult,inflows)
                self.process_file_and_update_value(driver_file, targets[0], target_value, is_mult,inflows)

        else:
            for (setup_file, driver_file), target_value in zip(self.setup_driver_list, new_values):

                for target,value in zip(targets,target_value):
                    #print("Target values is",value)
                    if target == "dataname":
                        self.process_file_and_update_value(driver_file, target,target_value)
                        continue

                    self.process_file_and_update_value(setup_file, target,value,is_mult,inflows)

                    #self.process_file_and_update_value(driver_file, target,value,is_mult,inflows)

    def process_file_and_update_value(self, file_path, target, new_value, is_mult = False, inflows=False):
        """
        Process the specified file, search for the target string, and update its value.

        Args:
            file_path (str): The path of the file to process.
            target (str): The string to search for in the file.
            new_value (str): The new value to replace the found target string.
            is_mult (bool): new_value has multiple values corresponding to multiple lines in setup/driver file
        """
        with open(file_path, 'r') as file:
            lines = file.readlines()

        with open(file_path, 'w') as file:
            target_section = False
            value_updated = False

            for line in lines:
                line = line.strip()

                if line.startswith("#"):
                    # Skip lines starting with #
                    continue

                if line.startswith("end"):
                    # Stop processing further lines after encountering "end"
                    if value_updated==False:
                        file.write(f'{target} {new_value}\n{line}\n')
                    else:
                        file.write(line + "\n")
                    break

                parts = line.split()
                kw = parts[0] if parts else ""

                if (kw == "fileinflow" or kw == "fileoutflow") and new_value is None:
                    file.write(f"#{line}\n")
                    value_updated = True
                    continue
                elif kw == target and not is_mult:
                    file.write(f"{target} {new_value}\n")
                    value_updated = True
                    continue
                elif kw == target and is_mult:
                    if isinstance(new_value, list):

                        file.write(f"{target} {len(new_value)} \n")
                        file.write("\n".join(map(str, new_value)) + "\n")
                    else:

                        file.write(f"{target} {len(new_value)} \n")
                        file.write(new_value.to_string(index=False, header=False) + "\n")
                    target_section = True
                    continue
                elif re.match(r'^\d', line) and target_section:
                    continue
                elif not re.match(r'^\d', line) and target_section:
                    target_section = False
                    file.write(line + "\n")
                    value_updated = True
                    continue
                else:
                    # Copy the line as is
                    file.write(line + "\n")

    def gen_samples(self, bounds, log_param, n_runs):

        if log_param:
            samples = loguniform.rvs(bounds[0], bounds[1], size=n_runs)
        else:
            samples = uniform.rvs(bounds[0], bounds[1]-bounds[0], size=n_runs)
        return samples

    def perturb_params(self, p_names, N, p_initial=None, perturbations=None, logparams=None, seed=None):
        # Set random seed if provided
        if seed is not None:
            np.random.seed(int(seed))

        samples = []
                        
        for name, init, perturbation, log_param in zip(p_names, p_initial, perturbations, logparams):
                
            if isinstance(perturbation, (list, tuple)):
 
                if len(perturbation) == 2:
                    samples.append(self.gen_samples(perturbation, log_param, N))

                elif int(len(perturbation)) == int(N):
                    samples.append(perturbation)
                    
                else:
                    print('if passing a list as perturbation, must be a range of length 2,')
                    print('or explicit values for each run of length n_runs')

            if isinstance(perturbation, float):

                p_bounds = [init - (init * perturbation), init + (init * perturbation)]
                samples.append(self.gen_samples(p_bounds, log_param, N))
        
        samples = np.array(samples)

        return samples.transpose()

    def mod_inflows_via_generate_inflow_outflow(
        self,
        path_to_meteo_file,
        setup_file,
        driver_file,
        inflow_keys,
        inflow_values,
        years_to_apply=None,
        months_to_apply=None,
    ):
        """
        Write ``*_inflows.dat`` / ``*_outflows.dat`` using ``Lake-Model-Data/data/generate_inflow_outflow.py``.
        ``inflow_*`` sample values override tributary scalars (``InflowStatic``).
        ``dynamic_level`` in ``inflow_targets`` selects the LAKE tributary mode:

        - ``dynamic_level=1``: tribheat=3 bulk format + leaky-bucket outflow ``level``
        - ``dynamic_level=0`` and ``U`` > 0: tribheat=2 time-dependent profile format
          (discharge ``U`` converted to velocity)
        - ``dynamic_level=0`` and ``U`` == 0: tribheat=0 (tributaries off; no inflow/outflow
          files). Fixed ``h10`` is enforced via driver ``trib_inflow -9999``.

        Optional YAML block ``generate_inflow_outflow_options`` controls bucket / smoothing /
        geometry defaults.

        ``dttribupdate`` in the LAKE setup (days between tributary file reads) is set to
        ``dttribupdate_days`` from that block, or top-level ``dttribupdate_days``, default **1.0**
        to match daily ``generate_inflow_outflow`` rows. It must be **> 0** (required for
        tribheat=2/3 updates; tribheat=3 also divides by ``dttribupdate * 86400`` when applying
        outflow ``level``).

        If ``inflow_years`` / ``inflow_months`` are set, rows outside that calendar window have
        perturbed inflow columns zeroed (legacy ``mod_inflows_outflows_steady_state`` behavior).
        """
        path_to_meteo_file = str(path_to_meteo_file)
        driver_file = str(driver_file)
        meteo_raw = pd.read_csv(path_to_meteo_file)

        if years_to_apply is None:
            years_allowed = set(meteo_raw["Year"].unique())
        else:
            years_allowed = set(years_to_apply)
        if months_to_apply is None:
            months_allowed = set(meteo_raw["Month"].unique())
        else:
            months_allowed = set(months_to_apply)

        meteo_path = Path(path_to_meteo_file)
        inflow_basename = meteo_path.stem + "_inflows.dat"
        outflow_basename = meteo_path.stem + "_outflows.dat"
        meteo_dir = meteo_path.parent.resolve()
        inflows_path = str(meteo_dir / inflow_basename)
        outflows_path = str(meteo_dir / outflow_basename)

        opts = dict(self.conf.get("generate_inflow_outflow_options") or {})
        for ck, dk in (
            ("inflow_depth", "inflow_depth"),
            ("outflow_depth", "outflow_depth"),
            ("depth0", "depth0"),
            ("sal", "sal"),
        ):
            if dk not in opts and self.conf.get(ck) is not None:
                opts[dk] = self.conf[ck]

        for yaml_key, attr in (
            ("inflow_depth", "depth"),
            ("sal", "sal"),
            ("ux", "ux"),
            ("uy", "uy"),
            ("doc", "doc"),
            ("poc", "poc"),
            ("dic", "dic"),
            ("ch4", "ch4"),
            ("o2", "o2"),
            ("width", "width"),
            ("u", "u"),
        ):
            if yaml_key in opts:
                setattr(istatic, attr, float(opts[yaml_key]))

        istatic, ostatic = _lbv2.leaky_statics_from_driver(
            driver_file,
            inflow_depth=float(opts["inflow_depth"]) if "inflow_depth" in opts else None,
            width=float(opts["width"]) if "width" in opts else None,
        )
        if "depth0" in opts:
            ostatic.depth0 = float(opts["depth0"])
        if "outflow_depth" in opts:
            ostatic.depth = float(opts["outflow_depth"])

        inflow_temp_offset_c = 0.0
        use_dynamic_level = True
        for key, raw_val in zip(inflow_keys, inflow_values):
            if str(key) in _INFLOW_CONTROL_TARGETS:
                use_dynamic_level = _parse_dynamic_level_flag(raw_val)
                continue
            if key == "temp":
                if not _is_meteo_air_temp_placeholder(raw_val):
                    inflow_temp_offset_c = float(raw_val)
                continue

            attr = _INFLOW_TARGET_ATTR.get(str(key))
            if attr is None:
                raise ValueError(
                    f"Unsupported inflow target '{key}'. "
                    f"Supported: {_INFLOW_TARGET_ATTR.keys()}; use 'temp' for offset from air "
                    f"temperature (°C), or values <= -900 for zero offset (air T only)."
                )
            setattr(istatic, attr, float(raw_val))

        _apply_inflow_ux_uy_zero_if_missing(istatic)

        # Q=0 + fixed level: skip tributary files entirely (tribheat=0). Water level is still
        # relaxed toward driver h10 via trib_inflow=-9999 in BATHYMETRY (lake.f90).
        disable_tributaries = (not use_dynamic_level) and float(istatic.u) == 0.0

        gif_kw = _gif_options_from_conf(self.conf)
        gif_kw["use_dynamic_level"] = use_dynamic_level

        if disable_tributaries:
            tribheat = 0
            inflow_basename = None
            outflow_basename = None
        else:
            if self.conf.get("use_leaky_bucket_v2"):
                trib_stem = self.conf.get("trib_meteo_stem")
                if trib_stem:
                    inflow_basename = f"{trib_stem}_leaky_inflows.dat"
                    outflow_basename = f"{trib_stem}_leaky_outflows.dat"
                    inflows_path = str(meteo_dir / inflow_basename)
                    outflows_path = str(meteo_dir / outflow_basename)
                leaky = gif_kw.get("leaky_params") or _lbv2.DEFAULT_LEAKY_PARAMS_V2
                inflows_df, outflows_df = _lbv2.generate_inflow_outflow(
                    path_to_meteo_file,
                    driver_file,
                    inflows_path,
                    outflows_path,
                    leaky_params=leaky,
                    inflow_static=istatic,
                    outflow_static=ostatic,
                    inflow_temp_offset_c=inflow_temp_offset_c,
                    warm_temp_threshold_c=gif_kw.get(
                        "warm_temp_threshold_c", _lbv2.DEFAULT_WARM_TEMP_THRESHOLD_C
                    ),
                    cold_lock_days=gif_kw.get(
                        "cold_lock_days", _lbv2.DEFAULT_COLD_LOCK_DAYS
                    ),
                    level_smooth_window=gif_kw.get(
                        "level_smooth_window", _lbv2.DEFAULT_LEVEL_SMOOTH_WINDOW
                    ),
                    level_smooth_sigma=gif_kw.get("level_smooth_sigma"),
                    min_level_m=gif_kw.get("min_level_m"),
                    use_dynamic_level=use_dynamic_level,
                )
            else:
                inflows_df, outflows_df = _gif.generate_inflow_outflow(
                    path_to_meteo_file,
                    driver_file,
                    inflows_path,
                    outflows_path,
                    inflow_static=istatic,
                    outflow_static=ostatic,
                    inflow_temp_offset_c=inflow_temp_offset_c,
                    **gif_kw,
                )
            _inflow_df_ux_uy_missing_to_zero(inflows_df)

            dt = pd.to_datetime(inflows_df["Date"].astype(str), format="%Y%m%d")
            inside = dt.dt.year.isin(years_allowed) & dt.dt.month.isin(months_allowed)
            outside_mask = ~inside.to_numpy()

            if outside_mask.any():
                for tgt in inflow_keys:
                    if str(tgt) in _INFLOW_CONTROL_TARGETS:
                        continue
                    col = _INFLOW_TARGET_OUTPUT_COL.get(str(tgt))
                    if col is None or col not in inflows_df.columns:
                        continue
                    inflows_df.loc[outside_mask, col] = 0.0

            inflows_df.to_csv(inflows_path, index=False, sep=" ", header=False)
            outflows_df.to_csv(outflows_path, index=False, sep=" ", header=False)

            # tribheat=3 bulk + level tracking for dynamic; tribheat=2 profiles for fixed level
            tribheat = 3 if use_dynamic_level else 2

        self.process_file_and_update_value(setup_file, target="tribheat", new_value=tribheat)
        self.process_file_and_update_value(setup_file, target="N_tribin", new_value=1)
        self.process_file_and_update_value(setup_file, target="N_triblev", new_value=1)
        self.process_file_and_update_value(setup_file, target="iefflloc", new_value=1)
        self.process_file_and_update_value(setup_file, target="fileinflow", new_value=inflow_basename)
        self.process_file_and_update_value(
            setup_file, target="fileoutflow", new_value=outflow_basename
        )

        if not disable_tributaries:
            dtt_days = opts.get("dttribupdate_days")
            if dtt_days is None:
                dtt_days = self.conf.get("dttribupdate_days", 1.0)
            dtt_days = float(dtt_days)
            if dtt_days <= 0:
                raise ValueError(
                    "dttribupdate_days must be > 0 for tribheat=2/3 "
                    "(LAKE requires a tributary update interval; tribheat=3 also divides by "
                    "dttribupdate * 86400 s when applying outflow level)."
                )
            self.process_file_and_update_value(
                setup_file, target="dttribupdate", new_value=dtt_days
            )

        quad_raw = (
            self.conf.get("inflow_tributary_locations")
            or self.conf.get("inflow_tributary_quadrants")
        )
        if quad_raw is None:
            tributary_quadrants = [1]
        else:
            tributary_quadrants = [int(x) for x in quad_raw]
        _normalize_ntribin_itribloc_block(setup_file, tributary_quadrants)
        self._configure_lake_water_level_mode(
            setup_file, driver_file, use_dynamic_level
        )

    def _configure_lake_water_level_mode(
        self, setup_file: str, driver_file: str, use_dynamic_level: bool
    ) -> None:
        """
        Align LAKE setup/driver with SA ``dynamic_level`` flag.

        Dynamic (leaky-bucket): tribheat=3 bulk files with time-varying outflow ``level``,
        driver ``trib_inflow -9999`` (level target comes from outflow file).

        Fixed with flow: tribheat=2 time-dependent profile files. Fixed Q=0: tribheat=0
        (tributaries disabled). In both fixed cases driver ``trib_inflow -9999`` relaxes
        water depth toward ``h10``.
        """
        self.process_file_and_update_value(driver_file, target="trib_inflow", new_value=-9999.0)
        self.process_file_and_update_value(driver_file, target="effl_outflow", new_value=0)

        if use_dynamic_level:
            self._apply_dynamic_level_setup_patches(setup_file)
            return

        raw = self.conf.get("fixed_level_lake_setup_patch")
        if raw is None:
            updates = {"deadvol": 0}
        elif isinstance(raw, dict):
            updates = {k: v for k, v in raw.items() if v is not None}
        else:
            raise ValueError(
                "fixed_level_lake_setup_patch must be a mapping of setup keywords to values"
            )
        if updates:
            _patch_lake_setup_dat(setup_file, updates)

    def _apply_dynamic_level_setup_patches(self, setup_file: str) -> None:
        """
        Adjust the copied ``{project_name}_setup.dat`` for tribheat=3 + leaky-bucket ``level``
        outflow (same project tree; no alternate -dyn template).

        ``dynamic_level_lake_setup_patch`` in YAML: mapping of setup keywords to values.
        If the key is **omitted**, no automatic patches are applied. Use
        ``dynamic_level_lake_setup_patch: {deadvol: 0.15}`` (or other keywords) to override
        setup values. Use ``dynamic_level_lake_setup_patch: {}`` explicitly for no patches.
        """
        raw = self.conf.get("dynamic_level_lake_setup_patch")
        if raw is None:
            return
        elif isinstance(raw, dict) and len(raw) == 0:
            return
        else:
            updates = {k: v for k, v in raw.items() if v is not None}
        if not updates:
            return
        _patch_lake_setup_dat(setup_file, updates)

    def run_lake(self, run_name, run_dir):
        """Runs the model for each single model seperately """
        try:
            completed_process = subprocess.run(
                f"bash crproj {run_name}; ./lake.out",
                shell=True,
                check=True,
                cwd=run_dir,
                stdout=subprocess.PIPE,  # Capture standard output
                stderr=subprocess.PIPE,  # Capture standard error
                text=True               # Return output as text
            )
            print("Project created.")
            print("Standard Output:")
            print(completed_process.stdout)
          

        except subprocess.CalledProcessError as e:
            print(f"Error occurred during model run. Exit code: {e.returncode}")
            print("Standard Output:")
            print(e.stdout)
            print("Standard Error:")
            print(e.stderr)
            raise e
        
    def run_experiment_parallel(self):
        """Using multiprocessing pool runs all of the processes in parallel, 
        which in turn uses self.run_model to run each process"""

        max_parallel = self.conf.get("max_parallel_runs")
        if max_parallel is not None:
            max_parallel = int(max_parallel)
            if max_parallel < 1:
                raise ValueError("max_parallel_runs must be >= 1")

        failed = []
        if max_parallel:
            for start in range(0, len(self.run_dirs), max_parallel):
                chunk = [
                    (rn, rd, idx)
                    for idx, (rn, rd) in enumerate(
                        zip(self.run_names[start : start + max_parallel], self.run_dirs[start : start + max_parallel]),
                        start=start,
                    )
                    if not self.run_skip[idx]
                ]
                if not chunk:
                    continue
                processes = [
                    multiprocessing.Process(target=self.run_lake, args=(rn, rd))
                    for rn, rd, _ in chunk
                ]
                for process in processes:
                    process.start()
                for process in processes:
                    process.join()
                for i, process in enumerate(processes):
                    if process.exitcode != 0:
                        failed.append((chunk[i][0], process.exitcode))
        else:
            processes = []
            for i, (run_name, run_dir) in enumerate(zip(self.run_names, self.run_dirs)):
                if self.run_skip[i]:
                    continue
                process = multiprocessing.Process(
                    target=self.run_lake, args=(run_name, run_dir)
                )
                processes.append(process)
            for process in processes:
                process.start()
            for process in processes:
                process.join()
            failed = [
                (self.run_names[i], processes[i].exitcode)
                for i in range(len(processes))
                if processes[i].exitcode != 0
            ]

        if failed:
            raise RuntimeError(
                "One or more model runs exited with a non-zero code: "
                + ", ".join(f"{name} (exit={code})" for name, code in failed)
            )
        print("All experiments ran successfully.")

    def change_morphometry(self, morphometry_name, setup_file, driver_file, ngrid_out_interval = 0.2):
        """Changes morphometry parameter in driver file, 
        also changes required h10(max depth) parameter in driver file.
        and changes ngrid_out paramater in a setup file which is list of depths in every 0.2 m of specified morphometry
        Input parameter number just tells us muber of projects
        """
        morphometry = np.array(self.conf['morphometries'][morphometry_name])
        #h10
        max_depth = np.abs(np.max(morphometry.transpose()[0]))
        max_area = np.abs(np.max(morphometry.transpose()[1]))
        ngrid_out_depths = np.floor_divide(max_depth,ngrid_out_interval)+1
                 
        n_grid_list = []
        #ngrid_out
        curr = 0.0
            
        for i in range(int(ngrid_out_depths)+1):
            if curr >= max_depth:
                break
            else:
                n_grid_list.append(curr)
                curr+=ngrid_out_interval
        
        self.process_file_and_update_value(driver_file, target='morphometry', new_value=pd.DataFrame(morphometry), is_mult = True)
        self.process_file_and_update_value(driver_file, target='h10', new_value=max_depth)
        self.process_file_and_update_value(driver_file, target='area_lake', new_value=max_area)
        self.process_file_and_update_value(setup_file, target='ngrid_out', new_value=pd.DataFrame(n_grid_list), is_mult = True)

    def plot_depths(self,project_names,directories):
        varfile = {
            "t_water":"water_temp  1  1f2.dat",
            "ch4":"methane_water  1  1f2.dat",
            "sal_water":"sal_water  1  1f2.dat",
            "co2":"co2_water  1  1f2.dat",
            "do":"oxygen_water  1  1f2.dat",
            "phosph":"phosph_water  1  1f2.dat",
            "chla":"chla  1  1f2.dat",
            "pocl":"POCL  1  1f2.dat",
            "pocd":"POCD  1  1f2.dat",
            "doc":"DOC  1  1f2.dat",
            "sod":"sod  1  1f2.dat",
            "prodox":"prodox  1  1f2.dat"}
        
        for project_name, directory in zip(project_names, directories):
            path_to_folder = os.path.join(directory, f"results/{project_name}/time_series")
            path_to_file = os.path.join(path_to_folder, varfile['sod'])

            fig, axes = plt.subplots(len(varfile), 1, figsize=(10, 2*len(varfile)), sharex=True, sharey=True)
            
            for i, (var, file_name) in enumerate(varfile.items()):
                path_to_file = os.path.join(path_to_folder, file_name)
                if os.path.exists(path_to_file):
                    run_data = pd.read_csv(path_to_file, delim_whitespace=True, header=None, names=['Date', var])
                    run_data['Date'] = pd.to_datetime(run_data['Date'])
                    
                    axes[i].plot(run_data['Date'], run_data['sod'], label=var)
                    axes[i].set_facecolor('#d6d6d6')
                    axes[i].set_ylabel(var, fontsize=13)
                    axes[i].yaxis.set_label_position("right")
                    axes[i].tick_params(axis='both', which='major', labelsize=13)
                    axes[i].legend(loc='upper right')
            
            locator = mdates.MonthLocator()
            fmt = mdates.DateFormatter('%b')
            X = plt.gca().xaxis
            X.set_major_locator(locator)
            X.set_major_formatter(fmt)
            
            plt.xticks(rotation=0)
            plt.xlim(pd.to_datetime('2022-10-15'), pd.to_datetime('2023-05-15'))
            fig.supylabel('Measurements', fontsize=13)
            fig.tight_layout()
            
            #plt.savefig(os.path.join(directory, f'{project_name}_timeseries_plots.jpg'), dpi=300)
            plt.close(fig)

    def gen_bgc_sample_matrix(self):

        return self.perturb_params(self.conf['bgc_targets'], 
                       self.n_runs, p_initial=self.conf['bgc_init_values'], 
                       perturbations=self.conf['bgc_perturb'], 
                       logparams=self.conf['bgc_logparams'], 
                       seed=1)
        
    def gen_in_outflows_sample_matrix(self):
        
        return self.perturb_params(self.conf['inflow_targets'], 
                       self.n_runs, p_initial=self.conf['inflow_init_values'], 
                       perturbations=self.conf['inflow_perturbations'], 
                       logparams=self.conf['inflow_logparams'], 
                       seed=1)
        
    def gen_morphometry_sample_matrix(self):
        
        conf_morphometries = self.conf['morphometries']
        sa_morphometry_names = []

        if self.n_runs != len(conf_morphometries.keys()):
            print(f'mismatch between number of runs ({self.n_runs}) and number of morphometries')
            print(f'supplied in conf file ({len(conf_morphometries.keys())}), looping through morphometries to fill runs')
        
        j=0
        for i in range(0,self.n_runs):
            sa_morphometry_names.append(list(conf_morphometries.keys())[j])
            j+=1
            if j == len(conf_morphometries.keys()):
                j=0
        
        print(f'setting morphometries, using {sa_morphometry_names} from config file')
        
        return sa_morphometry_names
                       
    def create_sensitivity_analysis(self):
        """Combines all of the methods needed to run the multiprocessing model"""
        sample_matrix = pd.DataFrame()
        sample_matrix['sample'] = np.arange(self.n_runs)

        if self.conf['modules']['bgc']:
            self.bgc_samle_matrix = self.gen_bgc_sample_matrix()
            sample_matrix[self.conf['bgc_targets']] = self.bgc_samle_matrix

        if self.conf['modules']['morphometry']:
            self.sa_morphometry_names = self.gen_morphometry_sample_matrix()
            sample_matrix['morphometry_name'] = self.sa_morphometry_names

        if self.conf['modules']['inflows_outflows']:
            self.inflows_samle_matrix = self.gen_in_outflows_sample_matrix()
            sample_matrix[self.conf['inflow_targets']] = self.inflows_samle_matrix
        
        sample_matrix.to_csv(os.path.join(self.work_dir, 'sample_matrix.csv'), index=False)

        skip_paths = self.conf.get("skip_lake_if_file_exists") or []

        #generate working directories
        for i, (run_name, run_dir) in enumerate(zip(self.run_names, self.run_dirs)):

            if (
                i < len(skip_paths)
                and skip_paths[i]
                and os.path.isfile(skip_paths[i])
            ):
                self.run_skip[i] = True
                print(
                    f"Skipping {run_name}: archived output exists ({skip_paths[i]})"
                )
                continue

            setup_file = os.path.join(run_dir, 'setup', f'{run_name}_setup.dat')
            driver_file = os.path.join(run_dir, 'setup', f'{run_name}_driver.dat')
            meteo_file = os.path.join(run_dir, 'meteo', f'{run_name}.dat')

            #remove if already exists
            if os.path.isdir(run_dir):
                shutil.rmtree(run_dir)

            #create directories
            os.mkdir(run_dir)
            self.copy_required_files(run_dir, run_name)
            self.setup_driver_list.append((setup_file,driver_file))
            
            #change dataname in driver file to path to input data
            self.process_file_and_update_value(os.path.join(run_dir, 'setup', f'{run_name}_driver.dat'), 
                                               target='dataname', new_value=f'\'{run_name}\'')
           
            #set morphometries if necessary
            if self.conf['modules']['morphometry']:
                self.change_morphometry(self.sa_morphometry_names[i], setup_file, driver_file, ngrid_out_interval = 0.2)

            if self.conf['modules']['inflows_outflows']:
                self.mod_inflows_via_generate_inflow_outflow(
                    meteo_file,
                    setup_file,
                    driver_file,
                    self.conf['inflow_targets'],
                    self.inflows_samle_matrix[i],
                    self.conf['inflow_years'],
                    self.conf['inflow_months'],
                )
            
            if not self.conf['modules']['inflows_outflows']:
                self.process_file_and_update_value(setup_file, target='tribheat', new_value=0)
        
        #modify biogeochemical params if necesarry       
        if self.conf['modules']['bgc']:
            self.find_target(self.conf['bgc_targets'], self.bgc_samle_matrix, 
                             self.conf['n_runs'], is_mult = False, inflows = False)

    def remove_file_or_dir(self, file):
        if os.path.isfile(file):
            os.remove(file)
        elif os.path.isdir(file):
            shutil.rmtree(file)
        else:
            print(f'file not found: {file}')
            return

    def consolidate_outputs(self):
        for i, (d, n) in enumerate(zip(self.run_dirs, self.run_names)):
            if self.run_skip[i] or not os.path.isdir(d):
                continue
            if not os.path.isdir(os.path.join(d, "results", n, "time_series")):
                continue

            #remove everything besides results folder
            for entry in os.listdir(d):
                if 'results' not in entry:
                    self.remove_file_or_dir(os.path.join(d, entry))

            #move all results from time_series to root of run directory
            ts_dir = os.path.join(d, 'results', n, 'time_series')
            for entry in os.listdir(ts_dir):
                shutil.move(os.path.join(ts_dir, entry), os.path.join(d, entry))

            self.remove_file_or_dir(os.path.join(d,'results'))
    
    def auto_plot(self):
        
        """Plots all the specified parameters,uses varfile dictionary 
        for dynamic acccess of file names in the result folder, 
        all of the plots are saved in the location specified in this variable, 
        self.plots_output which is in pdf format
        Also, inputs are directories which is list of locations of 
        each project and also list of project_names"""
        
        au = Auxilary_scripts()
        plotting_vars = ['t_water','sal_water', 'ch4', 'co2', 'do', 'phosph', 'chla', 'pocl', 'pocd', 'doc', 'sod', 'prodox']

        varfile = {
            "t_water":"water_temp  1  1f2.dat",
            "ch4":"methane_water  1  1f2.dat",
            "sal_water":"sal_water  1  1f2.dat",
            "co2":"co2_water  1  1f2.dat",
            "do":"oxygen_water  1  1f2.dat",
            "phosph":"phosph_water  1  1f2.dat",
            "chla":"chla  1  1f2.dat",
            "pocl":"POCL  1  1f2.dat",
            "pocd":"POCD  1  1f2.dat",
            "doc":"DOC  1  1f2.dat",
            "sod":"sod  1  1f2.dat",
            "prodox":"prodox  1  1f2.dat"
        }
        with PdfPages(self.plots_output) as pdf:
            for var in plotting_vars:
                fig, ax = plt.subplots(figsize=(12, 6))
                depth_label = "depth avg."
                plotted_any = False

                for run_dir, run_name in zip(self.run_dirs, self.run_names):
                    path_to_file = os.path.join(run_dir, varfile[var])

                    if not os.path.exists(path_to_file):
                        print(f"File {path_to_file} does not exist. Skipping...")
                        continue

                    parsed_file = au.parse_univariate_file(path_to_file, var)
                    if parsed_file is None or len(parsed_file) == 0:
                        print(
                            f"File {path_to_file} empty or unreadable. Skipping..."
                        )
                        continue
                    if var not in parsed_file.columns:
                        print(
                            f"Column {var!r} missing after parse: {path_to_file}. Skipping..."
                        )
                        continue

                    if self.conf["plot_depth"] is not None:
                        file_depths = parsed_file["depth"].unique()
                        min_diff_index = np.argmin(
                            np.abs(file_depths - self.conf["plot_depth"])
                        )
                        closest_depth = file_depths[min_diff_index]
                        parsed_file = parsed_file.loc[
                            parsed_file["depth"] == closest_depth
                        ]
                        depth_label = str(closest_depth)
                    else:
                        depth_label = "depth avg."

                    y = pd.to_numeric(parsed_file[var], errors="coerce")
                    mask_valid = y.notna() & ~np.isclose(
                        y.astype(float), -999.0, rtol=0.0, atol=0.5
                    )
                    filtered_data = parsed_file.loc[mask_valid]

                    if filtered_data.empty:
                        print(
                            f"No valid points for {var} in {path_to_file} at plot depth. Skipping..."
                        )
                        continue

                    ax.plot(
                        filtered_data["Date"].to_numpy(),
                        pd.to_numeric(filtered_data[var], errors="coerce").to_numpy(),
                        label=f"{run_name}",
                    )
                    plotted_any = True

                if plotted_any:
                    ax.set_title(
                        f"Time Series of {var.replace('_', ' ').title()}, plot depth: {depth_label}"
                    )
                    ax.set_xlabel("Date")
                    ax.set_ylabel(var.replace("_", " ").title())
                    ax.legend()
                    pdf.savefig(fig)
                else:
                    print(
                        f"No data plotted for {var}; omitting page from PDF."
                    )
                plt.close(fig)

    def run_sensitivity_analysis(self):
        print('running experiment in parallel')
        self.run_experiment_parallel()
        print('experiment completed, consolidating outputs')
        self.consolidate_outputs()
        print('plotting')
        self.auto_plot()

def main(config_file):
    # Read YAML file
    with open(config_file, 'r') as stream:
        conf = yaml.safe_load(stream)

    sensitivity = SensitivityAnalysis(conf)
    sensitivity.create_sensitivity_analysis()
    sensitivity.run_sensitivity_analysis()

if __name__ == "__main__":
    parser = argparse.ArgumentParser(
                    prog='multi.py',
                    description='Runs sensitivity analysis for the LAKE model',
                    epilog='usage: python multi.py path/to/yaml/config.yaml')
    parser.add_argument('config', help='path to .yaml config file for LAKE SA')

    args = parser.parse_args()

    main(args.config)
