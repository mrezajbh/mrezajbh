"""Corrected Danish representative-day e-methanol sizing model (2018).
Run in the repository directory with the two Renewables.ninja CSVs.
All powers are MW, energy MWh, mass tonnes, rates tonnes/hour, costs MEUR.
"""
from pathlib import Path
import argparse
import json
import numpy as np
import pandas as pd
import gurobipy as gp
from gurobipy import GRB

PV_FILE = "ninja_pv_country_DK_merra-2_nuts-2_corrected.csv"
WIND_FILE = "ninja_wind_country_DK_current_merra-2_nuts-2_corrected.csv"
DAY_INDEX = (15, 105, 196, 288)  # zero-based, retained exactly from original notebook
SEASON_DAYS = (90, 92, 92, 91)
SEASONS = ("Winter", "Spring", "Summer", "Fall")
RATE = 1500 / 24  # t methanol/h at nameplate
H2_SHARE, CO_SHARE = 0.125, 0.875  # original rounded stoichiometry
H2_ENERGY, CO_ENERGY = 49, 60  # MWh/t H2 or CO
SYNTH_ENERGY, COMPRESSION_ENERGY = 0.4, 0.16  # MWh/t methanol
ETA = 0.9
# MEUR per MW, MWh or tonne (original unit costs converted from EUR/kW, EUR/kg)
UNIT_COST = dict(wind=1.15, pv=.475, electrolyzer=.610, plasma=3.,
                 synthesis=3.5, battery=.250, h2tank=.400, cotank=.400)
OPEX = dict(wind=.02, pv=.02, electrolyzer=.03, plasma=.03,
            synthesis=.05, battery=.01, h2tank=0., cotank=0.)
CRF = .075 / (1 - 1.075**-30)


def read_ninja(directory="."):
    """Read the exact 2018 UTC series, retaining original columns."""
    def read(name, column):
        f = Path(directory) / name
        frame = pd.read_csv(f, skiprows=2, usecols=["time", column])
        frame["time"] = pd.to_datetime(frame["time"], utc=True)
        s = frame.loc[frame.time.dt.year == 2018].set_index("time")[column]
        expected = pd.date_range("2018-01-01", periods=8760, freq="h", tz="UTC")
        if not s.index.equals(expected):
            raise ValueError(f"{name}: expected exactly 8760 ordered UTC hours in 2018")
        a = s.to_numpy(dtype=float)
        if not np.all(np.isfinite(a)) or np.any((a < 0) | (a > 1)):
            raise ValueError(f"{name}: invalid capacity factors")
        return a
    return read(PV_FILE, "DK01"), read(WIND_FILE, "DK_TOTAL")


def representative_days(pv, wind):
    ix = np.concatenate([np.arange(day*24, (day+1)*24) for day in DAY_INDEX])
    return np.asarray(pv)[ix], np.asarray(wind)[ix], ix


def capacity_bounds(outage_days):
    # Keep original relative sizing ranges, now referenced to the consistent
    # minimum annual output. Synthesis itself is sized for nameplate production.
    avg = RATE * (365-outage_days)/365
    h2, co = H2_SHARE*avg, CO_SHARE*avg
    elz, plasma, synth = H2_ENERGY*h2, CO_ENERGY*co, SYNTH_ENERGY*avg
    total = elz + plasma + synth
    return dict(wind=(2*total, 4*total), pv=(.5*total,total),
                electrolyzer=(1.5*elz,2*elz), plasma=(1.5*plasma,2*plasma),
                battery=(2*synth,48*synth), h2tank=(h2*24*5,h2*24*14),
                cotank=(co*24*5,co*24*14))


def solve(pv, wind, outage_days=30, season_days=SEASON_DAYS, time_limit=60,
          verbose=False, capacity_mode="expanded"):
    """Minimize actual annualized cost/annual delivered methanol (fractional MILP).
    Minimum production and maximum hours below full output share one consistent
    target. Storage chronology repeats each representative day consecutively;
    first- and last-repetition inventory checks enforce every intervening day.
    A feasible but time-limited run reports its certified lower cost bound.
    """
    pv, wind = np.asarray(pv,float), np.asarray(wind,float)
    if pv.shape != (96,) or wind.shape != (96,) or not np.all(np.isfinite([pv,wind])) or np.any((np.array([pv,wind])<0)|(np.array([pv,wind])>1)):
        raise ValueError("Expected 96 finite hourly capacity factors between zero and one")
    if len(season_days)!=4 or any(int(d)!=d or d<=0 for d in season_days) or sum(season_days)!=365:
        raise ValueError("Four positive integer season weights must sum to 365")
    if not 0 <= outage_days < 365:
        raise ValueError("outage_days must be in [0,365)")
    weights = np.repeat(season_days,24)
    periods = range(96)
    target = 1500*(365-outage_days)
    max_deficit = 24*outage_days
    model = gp.Model("Danish_e_methanol_weighted_days")
    model.Params.OutputFlag = int(verbose)
    model.Params.Threads = 4
    model.Params.TimeLimit = time_limit
    model.Params.MIPGap = 0.0001
    model.Params.MIPGapAbs = 0.001  # MEUR/year in fractional subproblems
    bounds = capacity_bounds(outage_days)
    if capacity_mode not in ("legacy", "expanded"):
        raise ValueError("capacity_mode must be legacy or expanded")
    # Original upper bounds fail even the annual energy lower bound on the
    # matched data. Expanded case retains the original lower bounds, allowing
    # the solver to size equipment above the former upper limits.
    max_legacy_energy = float(weights @ (pv*bounds["pv"][1]+wind*bounds["wind"][1]))
    min_required_energy = target*(H2_SHARE*H2_ENERGY+CO_SHARE*CO_ENERGY+SYNTH_ENERGY+COMPRESSION_ENERGY)
    if capacity_mode == "legacy" and max_legacy_energy < min_required_energy:
        raise ValueError(f"Original capacity bounds infeasible: maximum renewable generation {max_legacy_energy:.1f} MWh < minimum demand {min_required_energy:.1f} MWh")
    caps = {k:model.addVar(lb=lo,ub=hi if capacity_mode=="legacy" else GRB.INFINITY,name=k)
            for k,(lo,hi) in bounds.items()}
    synth = RATE*SYNTH_ENERGY
    product = model.addVars(periods,lb=0,ub=RATE,name="methanol_tph")
    deficit = model.addVars(periods,vtype=GRB.BINARY,name="below_nameplate")
    elz = model.addVars(periods,lb=0,name="electrolyzer_MW")
    plasma = model.addVars(periods,lb=0,name="plasma_MW")
    charge = model.addVars(periods,lb=0,name="charge_MW")
    discharge = model.addVars(periods,lb=0,name="discharge_MW")
    curtail = model.addVars(periods,lb=0,name="curtailed_MW")
    stores = {k:model.addVars(periods,lb=0,name=k+"_level") for k in ("battery","h2tank","cotank")}
    delta = {k:model.addVars(range(4),lb=-GRB.INFINITY,name=k+"_daily_delta") for k in stores}
    for t in periods:
        model.addConstr(elz[t]<=caps["electrolyzer"])
        model.addConstr(plasma[t]<=caps["plasma"])
        model.addConstr(product[t]>=RATE*(1-deficit[t]))
        model.addConstr(caps["wind"]*wind[t]+caps["pv"]*pv[t]+discharge[t]
                        ==elz[t]+plasma[t]+(SYNTH_ENERGY+COMPRESSION_ENERGY)*product[t]+charge[t]+curtail[t])
    annual_prod = gp.quicksum(weights[t]*product[t] for t in periods)
    model.addConstr(annual_prod>=target,name="minimum_annual_methanol")
    model.addConstr(gp.quicksum(weights[t]*deficit[t] for t in periods)<=max_deficit,name="annual_deficit_hours")
    # Inventory changes use NET gas production minus stoichiometric consumption.
    # No gas can be supplied and simultaneously counted as stored.
    rates = {"battery":lambda t:ETA*charge[t]-discharge[t],
             "h2tank":lambda t:elz[t]/H2_ENERGY-H2_SHARE*product[t],
             "cotank":lambda t:plasma[t]/CO_ENERGY-CO_SHARE*product[t]}
    for k,levels in stores.items():
        minimum = .2*caps[k] if k=="battery" else 0
        for d,repeat in enumerate(season_days):
            first,last=d*24,d*24+23
            next_first=((d+1)%4)*24
            for t in range(first,last+1):
                # Correct bounds on installed capacity, not its search upper bound.
                model.addConstr(levels[t]>=minimum)
                model.addConstr(levels[t]<=caps[k])
                last_repeat=levels[t]+(repeat-1)*delta[k][d]
                model.addConstr(last_repeat>=minimum)
                model.addConstr(last_repeat<=caps[k])
                if t<last:
                    model.addConstr(levels[t+1]==levels[t]+rates[k](t))
            model.addConstr(delta[k][d]==levels[last]+rates[k](last)-levels[first])
            # End of final repetition = next season start, with annual cyclic balance.
            model.addConstr(levels[next_first]==levels[first]+repeat*delta[k][d])
    capex = {k:UNIT_COST[k]*c for k,c in caps.items()}
    capex["synthesis"] = UNIT_COST["synthesis"]*synth
    total_capex = gp.quicksum(capex.values())
    annual_cost = gp.quicksum((CRF+OPEX[k])*v for k,v in capex.items())
    # Dinkelbach iterations, with valid fractional bounds even if MILP time-limited.
    # Cost units are MEUR/t in the objective; multiply by 1e6 for EUR/t.
    ratio=0.
    best_lower=0.
    history=[]
    for iteration in range(12):
        model.setObjective(annual_cost-ratio*annual_prod,GRB.MINIMIZE)
        model.optimize()
        if model.SolCount==0:
            raise RuntimeError(f"No feasible solution; Gurobi status {model.Status}")
        cost=float(annual_cost.getValue())
        tonnes=float(annual_prod.getValue())
        new_ratio=cost/tonnes
        b=float(model.ObjBound)
        # f(r)=min(C-rQ), Q in [target, RATE*8760].
        lower=ratio+b/(target if b<0 else RATE*8760)
        best_lower=max(best_lower,min(new_ratio,lower))
        history.append(dict(iteration=iteration+1,lcoc_EUR_t=new_ratio*1e6,
                            lower_bound_EUR_t=best_lower*1e6,solver_status=int(model.Status)))
        if (new_ratio-best_lower)*1e6 <= .1 or abs(new_ratio-ratio)*1e6<=.001:
            break
        ratio=new_ratio
    v=lambda x:np.array([x[t].X for t in periods])
    delivered=v(product)
    actual_deficit=int(np.sum(weights[delivered<RATE-1e-5]))
    flag_hours=float(weights @ v(deficit))
    capacity={k:float(c.X) for k,c in caps.items()}
    capacity["synthesis"]=synth
    frame=pd.DataFrame(dict(season=np.repeat(SEASONS,24),hour=np.tile(np.arange(24),4),
        weight_days=weights,wind_MW=capacity["wind"]*wind,pv_MW=capacity["pv"]*pv,
        electrolyzer_MW=v(elz),plasma_MW=v(plasma),methanol_tph=delivered,
        h2_tph=v(elz)/H2_ENERGY,co_tph=v(plasma)/CO_ENERGY,
        synthesis_MW=SYNTH_ENERGY*delivered,compression_MW=COMPRESSION_ENERGY*delivered,
        charge_MW=v(charge),discharge_MW=v(discharge),curtailment_MW=v(curtail),
        below_nameplate=delivered<RATE-1e-5))
    for k in stores:
        frame[k+"_first_day_level"]=v(stores[k])
        frame[k+"_daily_delta"]=np.repeat([delta[k][d].X for d in range(4)],24)
        frame[k+"_last_day_level"]=frame[k+"_first_day_level"]+(weights-1)*frame[k+"_daily_delta"]
    weighted=lambda col:float(weights @ frame[col].to_numpy())
    summary=dict(capacity_mode=capacity_mode,legacy_max_renewable_MWh_y=max_legacy_energy,minimum_required_MWh_y=min_required_energy,outage_days_allowed=outage_days,minimum_methanol_t_y=target,
                 delivered_methanol_t_y=tonnes,actual_deficit_hours=actual_deficit,
                 flagged_deficit_hours=flag_hours,maximum_deficit_hours=max_deficit,
                 full_load_equivalent_shortfall_hours=(RATE*8760-tonnes)/RATE,
                 capex_MEUR=float(total_capex.getValue()),annual_cost_MEUR_y=cost,
                 lcoc_EUR_t=new_ratio*1e6,lcoc_lower_bound_EUR_t=best_lower*1e6,
                 lcoc_certified_within_EUR_t=(new_ratio-best_lower)*1e6,
                 gross_renewable_MWh_y=weighted("wind_MW")+weighted("pv_MW"),
                 curtailed_MWh_y=weighted("curtailment_MW"),
                 hydrogen_t_y=weighted("h2_tph"),carbon_monoxide_t_y=weighted("co_tph"),
                 capacities_MW_MWh_t=capacity,iterations=history)
    # Check independently in physical units: annual cyclic closure and gas consumption.
    if tonnes<target-.01 or actual_deficit>max_deficit or abs(summary["hydrogen_t_y"]-H2_SHARE*tonnes)>.01 or abs(summary["carbon_monoxide_t_y"]-CO_SHARE*tonnes)>.01:
        raise RuntimeError("Result failed annual production, deficit or gas mass-balance validation")
    expected_power=weighted("electrolyzer_MW")+weighted("plasma_MW")+weighted("synthesis_MW")+weighted("compression_MW")+(1-ETA)*weighted("charge_MW")
    if abs(summary["gross_renewable_MWh_y"]-summary["curtailed_MWh_y"]-expected_power)>.05:
        raise RuntimeError("Annual power balance failed")
    return summary,frame


def run(directory=".", outage_days=30, output_dir=".", time_limit=60, verbose=False, capacity_mode="expanded"):
    pv,wind=read_ninja(directory)
    pv,wind,ix=representative_days(pv,wind)
    summary,frame=solve(pv,wind,outage_days,time_limit=time_limit,verbose=verbose,capacity_mode=capacity_mode)
    frame.insert(0,"original_hour_2018",ix)
    output=Path(output_dir);output.mkdir(parents=True,exist_ok=True)
    tag=f"emethanol_{outage_days:g}_deficit_days"
    (output/(tag+"_summary.json")).write_text(json.dumps(summary,indent=2)+"\n")
    frame.to_csv(output/(tag+"_dispatch.csv"),index=False)
    return summary,frame


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--data-dir",default=".")
    p.add_argument("--output-dir",default=".")
    p.add_argument("--outage-days",type=float,default=30)
    p.add_argument("--time-limit",type=float,default=60,help="Seconds per fractional MILP subproblem")
    p.add_argument("--capacity-mode",choices=["legacy","expanded"],default="expanded")
    p.add_argument("--verbose",action="store_true")
    args=p.parse_args()
    summary,_=run(args.data_dir,args.outage_days,args.output_dir,args.time_limit,args.verbose,args.capacity_mode)
    print(json.dumps(summary,indent=2))
