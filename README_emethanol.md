# Danish renewable e-methanol optimization — corrected model

This is a correction to the public 2025 representative-day model, not an update to the paper or a new estimate of commercial methanol prices. The original notebook and saved figures remain available in [Git history](https://github.com/mrezajbh/mrezajbh/blob/ef11008682b64b5d0038dad9ae7585bf9786e25b/Untitled.ipynb).

## What was corrected

* Each representative hour is weighted by its season's number of days (90, 92, 92, 91). The weights sum to 8,760 hours, not 365. The same weights drive annual energy, gas production, methanol delivery and the shortage-hour constraint.
* The original notebook specified both 300 allowable deficit days and an economic denominator of 335 operating days. At 1,500 t/day these imply different minimum annual outputs: 97,500 and 502,500 t/year. The corrected default is **30 deficit days** (335 operating days), matching the original economic denominator; the 300-day case is an explicit sensitivity.
* Hourly actual methanol production is a decision variable limited to the nominal 62.5 t/h. Gas inventories use production minus stoichiometric consumption; no gas can be counted both as product feed and gas put into storage. The deficit constraint limits hours below nameplate. Binary flags are conservative indicators, so the actual count is calculated from physical throughput.
* Synthesis load follows production rather than being a constant. The specified 0.16 MWh/t compression duty is included alongside 0.4 MWh/t methanol synthesis. Synthesis capacity is rated at 25 MW; compression CAPEX was not supplied and remains excluded.
* Storage obeys installed capacity at every hour, and consecutive repetitions of seasonal days are linked using cyclic annual inventory. This differs from linking four single days without accounting for the season lengths. Curtailment is permitted, and battery charging efficiency is 90%.
* The levelized cost denominator is solved annual delivered methanol, not an independently imposed output. A fractional MILP (Dinkelbach iterations) minimizes that cost with a minimum annual production requirement, allowing output above the minimum when economical. The published solution includes a lower-bound certificate.
* Original lower capacity bounds and all original unit costs, energy intensities and financial assumptions are retained. The corrected model offers two capacity modes: `legacy` with the original relative lower/upper limits and `expanded` retaining lower limits but allowing larger equipment. The legacy mode is infeasible on the exact four-day dataset, so expanded is the default **scenario**, not a claim that the original bounds were feasible.

## Reproduced original and corrected results

The original source was run unchanged through its numerical reporting section, using the same two 2018 CSV files and Gurobi 14.0.0. It reproduced its stored objective and model fingerprint `0x81133f99`.

| Metric | Original notebook | Corrected: 30 deficit days | Corrected: 300 deficit days |
|---|---:|---:|---:|
| Minimum annual production (t/yr) | 97,500 in sizing; 502,500 in cost denominator | 502,500 | 97,500 |
| Actual delivered methanol (t/yr) | Not modeled | 516,082 | 493,169 |
| Levelized methanol cost (EUR/t) | 1,056.15 (not valid as production cost) | 9,469.33 | 9,010.11 |
| Total CAPEX (MEUR) | 4,910.95 | 46,315.61 | 42,350.49 |
| Annual cost (MEUR/yr) | 530.71 | 4,886.95 | 4,443.51 |
| Gross renewable generation (GWh/yr) | 67.17 reported; 1,602.87 with corrected weighting | 36,574.56 | 33,806.15 |
| Actual hours below full production | Not modeled (365 reported from 96 flags; correctly weighted flags = 8,760) | 641 (limit 720) | 1,096 (limit 7,200) |
| Wind (MW) | 1,313.91 | 11,605.28 | 11,363.84 |
| Solar PV (MW) | 328.48 | 22,245.81 | 20,050.65 |
| Electrolyzer (MW) | 102.26 | 1,316.45 | 1,044.78 |
| Plasma (MW) | 876.50 | 4,517.34 | 3,288.49 |
| Battery (MWh) | 8.90 | 20,827.23 | 34,533.93 |
| H2 inventory capacity (t) | 166.95 | 860.45 | 166.95 |
| CO inventory capacity (t) | 1,168.66 | 6,023.12 | 1,168.66 |
| Methanol synthesis power (MW) | 4.45 | 25.00 | 25.00 |

Raw numerical summaries: [30-day scenario](emethanol_results/emethanol_30_deficit_days_summary.json), [300-day scenario](emethanol_results/emethanol_300_deficit_days_summary.json).

For the 30-day case, the original relative upper bounds allow at most 16.522 TWh/year on the selected days, compared with at least 29.740 TWh/year required before battery losses. For the 300-day case the equivalent values are 3.206 and 5.771 TWh/year. Both **fail a necessary energy balance**; expanded capacity solutions cannot be interpreted as small adjustments to the original design. The 300-day scenario allows, but does not require, up to 7,200 deficient hours. The levelized-cost optimizer chose production substantially greater than its 97,500 t/year minimum.

## Chronological 2018 fixed-capacity replay

The four original days are biased towards low wind: their weighted wind capacity factor is 10.62%, versus **25.63%** over the full 2018 series (PV: 13.23% vs 12.70%). These dates are retained for comparability, not recommended as adequate statistical representatives of Denmark's annual weather.

The expanded designs were separately replayed on all 8,760 chronological hours (cyclic inventories, same capacities, maximum annual delivery) using SciPy/HiGHS. The LP does not enforce deficit-hour constraints, but the resulting dispatch is directly checked against them.

| Metric | 30-day design | 300-day design |
|---|---:|---:|
| Delivered methanol (t/yr) | 544,000 | 507,347 |
| Hours below full rate | 107 | 1,062 |
| Meets minimum output and deficit limits | Yes | Yes |
| Levelized cost at replayed output (EUR/t) | 8,983.37 | 8,758.33 |
| Renewable curtailment (TWh/yr) | 18.47 | 17.38 |

[30-day replay](emethanol_results/emethanol_30_full_year_replay.json) · [300-day replay](emethanol_results/emethanol_300_full_year_replay.json)

These are *fixed-capacity screening results*, not new globally optimized annual designs. A chronological capacity re-optimization is recommended before drawing conclusions about the optimal technology mix or publishing revised costs. Startup, ramp limits, separate storage/inverter power ratings and compressor CAPEX are not modeled; gas and energy coefficients, rounded stoichiometry, unit costs, and financial assumptions have not been independently validated for industrial deployment.

## Reproduce

Install dependencies: `python -m pip install numpy pandas gurobipy scipy matplotlib` (Gurobi license required). Place the original files in a data directory:

* `ninja_pv_country_DK_merra-2_nuts-2_corrected.csv` (DK01 column)
* `ninja_wind_country_DK_current_merra-2_nuts-2_corrected.csv` (DK_TOTAL column)

Both were retrieved from the Denmark directories in the official [Renewables.ninja v1.3 archives](https://www.renewables.ninja/downloads) ([PV](https://www.renewables.ninja/downloads/Ninja-PV-v1.3.7z), [wind](https://www.renewables.ninja/downloads/Ninja-Wind-v1.3.7z)). Extract only these two exact files. The PV file's internal metadata labels the series SARAH despite its MERRA-2 filename; the original filename and data column were preserved, and the original numerical run was reproduced. Data license: CC BY-NC 4.0; raw data are not republished here. References: [Pfenninger & Staffell (2016)](https://doi.org/10.1016/j.energy.2016.08.060), [Staffell & Pfenninger (2016)](https://doi.org/10.1016/j.energy.2016.08.068).

SHA-256 of exact input files in this run:

* PV: `5a6b6003219d8282d370d22e146a84756dd4bb03d27301040b66c17751e56937`
* Wind: `6f59b8d338fa4dcd8e82b5f5678d3057ea1a896c3250f12871ce0d58927ce598`

Run [Untitled.ipynb](Untitled.ipynb) or use:

```bash
python emethanol_optimization.py --data-dir DK --outage-days 30 --time-limit 30
python emethanol_optimization.py --data-dir DK --outage-days 300 --time-limit 30
python emethanol_full_year_replay.py emethanol_30_deficit_days_summary.json --data-dir DK
python -m unittest -v test_emethanol_optimization.py
```

The optimization writes a summary JSON and representative-hour dispatch CSV. The regression tests check inputs, target consistency, energy infeasibility and a synthetic feasible case. Both real-data dispatches were additionally checked by expanding inventory trajectories to 8,760 hours and verifying all hourly balances, storage bounds, delivered production, shortage hours and cost.

## Additional update: chronological capacity re-optimization

The 30-day case was subsequently re-sized on all 8,760 chronological hours. Dropping the binary deficit-hour restriction while retaining annual delivery provides a valid lower bound; a restricted set of 720 lowest-output hours from that solution was then used for a feasible capacity re-optimization. Both transformed LPs terminated optimally (SciPy/HiGHS). The unrestricted chronological mixed-integer optimum lies within the resulting interval, not necessarily exactly at either endpoint.

| Metric | LP relaxation (lower bound) | Feasible restricted-hour solution |
|---|---:|---:|
| LCOM (EUR/t) | 7,288.02 | 7,288.16 |
| Delivered methanol (t/y) | 502,500 | 502,526 |
| Hours below nameplate | 728 (not feasible) | 720 |
| CAPEX (MEUR) | 34,149.73 | 34,152.28 |
| Wind (MW) | 11,144.51 | 11,149.02 |
| Solar (MW) | 8,541.58 | 8,536.00 |
| Electrolyzer (MW) | 1,213.88 | 1,213.27 |
| Plasma (MW) | 4,517.34 | 4,517.34 |
| Battery (MWh) | 45.89 | 45.89 |
| H2 inventory (t) | 1,188.98 | 1,189.94 |
| CO inventory (t) | 6,023.12 | 6,023.12 |
| Gross renewable generation (TWh/y) | 34.525 | 34.529 |
| Normalized curtailment (TWh/y) | 4.783 | 4.785 |

The optimality bracket is €0.13149/t wide (0.001804%), and the capacity-optimized design costs approximately 23% less than the corrected four-day design. The code normalizes simultaneous battery charge/discharge while preserving hourly balances and inventory. Original representative-day and fixed-capacity replay curtailment metrics are raw, nonunique solver outputs and should not be directly compared with this normalized figure. This is the preferred corrected design result for the specified 2018 case and inherited technology/cost assumptions, not an industrial commercial-cost estimate.

Reproduce with the same weather inputs extracted into DK/:

```bash
python emethanol_chronological_sizing.py
```

[Chronological sizing code](emethanol_chronological_sizing.py) · [Lower-bound summary](emethanol_results/emethanol_30_chronological_lower_bound.json) · [Feasible summary](emethanol_results/emethanol_30_chronological_feasible.json)
