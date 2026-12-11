# NSF inflow temperature offset calibration

Sensitivity: tributary temperature = daily air T + offset (°C), offsets **−20 … +20** (1 °C steps).

## Run

```bash
cd /home/amullen/Lake-Model-Data/multi_processing
python3 prepare_nsf_2022_2024_project.py   # once, or before each campaign
python3 run_sa_lake.py                     # all ponds (or run_nsf_inflow_temp_offset_sa.py)
python3 run_nsf_inflow_temp_offset_sa.py --ponds Situkuyuk TKL524
```

Uses `multi.py` with `use_leaky_bucket_v2` and parameters from `data/leaky_bucket_params.csv`.

## Outputs

| File | Description |
|------|-------------|
| `inflow_temp_offset_summary.csv` | Optimal offset, RMSE, bias per pond |
| `sa_runs/<pond>/offset_metrics.csv` | Full offset sweep metrics |
| `sa_runs/<pond>/water_temp_inflow_offset_*C.dat` | LAKE `water_temp  1  1f2.dat` per offset (kept when run dirs are removed) |
| `sa_runs/<pond>/<pond>_sa_temp_vs_obs.png` | Observed vs best-offset modeled daily temps + RMSE curve |
| `sa_runs/<pond>/config.yaml` | SA configuration |

After each pond: SA run directories under `sa_runs/<pond>/` are removed; **base** trib files are updated in `LAKE_NSF/meteo/*_leaky_{inflows,outflows}.dat` and the **2022–2024** simulation is run under `LAKE_NSF/results/<pond>-2022-2024/`.

## Validation (daily mean temperatures)

| Pond | Observations | Model |
|------|----------------|--------|
| Situkuyuk, TKL524, TKL884 | `water_temp_depth_cleaned.csv` (daily mean of logger) | Daily mean of **water-column** mean (all valid layers per output time) |
| RabbitCreek, TKL917 | `temp_do_cond_cleaned.csv` (site codes in script) | Same column-mean model series |

`n_compare_days` = calendar days with both obs and a valid modeled profile, **through 2024-08-23** (late-season temperature obs excluded, as in `situkuyuk.ipynb`).
