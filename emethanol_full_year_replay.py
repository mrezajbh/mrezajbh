"""Chronological 8760-hour fixed-capacity screening using SciPy/HiGHS.
No capacity re-optimization; maximize annual methanol throughput. A deficit-hour
limit is checked on the returned dispatch, not enforced in this LP. A failing
check does not prove that no alternative dispatch can meet the limit.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from emethanol_optimization import (read_ninja, RATE, H2_SHARE, CO_SHARE,
    H2_ENERGY, CO_ENERGY, SYNTH_ENERGY, COMPRESSION_ENERGY, ETA)


def replay(pv, wind, design, time_limit=120):
    pv,wind=np.asarray(pv,float),np.asarray(wind,float)
    if pv.shape!=(8760,) or wind.shape!=(8760,):
        raise ValueError("Expected complete 2018 weather series")
    if not np.all(np.isfinite([pv,wind])) or np.any((np.array([pv,wind])<0)|(np.array([pv,wind])>1)):
        raise ValueError("Invalid resource capacity factors")
    n=8760
    cap=design["capacities_MW_MWh_t"]
    renew=wind*cap["wind"]+pv*cap["pv"]
    # Variables in 9 blocks: elz, plasma, methanol, charge, discharge,
    # curtailed, battery SOC, H2 SOC, CO SOC. Period start inventory, cyclic.
    elz,plasma,product,charge,discharge,curtail,bat,h2,co=range(9)
    rows,cols,data=[],[],[]
    def term(r,t,k,value):
        rows.append(r);cols.append(k*n+t);data.append(value)
    rhs=np.zeros(4*n)
    for t in range(n):
        nxt=(t+1)%n
        for k,value in ((elz,1),(plasma,1),(product,SYNTH_ENERGY+COMPRESSION_ENERGY),
                        (charge,1),(discharge,-1),(curtail,1)):
            term(t,t,k,value)
        rhs[t]=renew[t]
        for k,value in ((bat,-1),(charge,-ETA),(discharge,1)):
            term(n+t,t,k,value)
        term(n+t,nxt,bat,1)
        for k,value in ((h2,-1),(elz,-1/H2_ENERGY),(product,H2_SHARE)):
            term(2*n+t,t,k,value)
        term(2*n+t,nxt,h2,1)
        for k,value in ((co,-1),(plasma,-1/CO_ENERGY),(product,CO_SHARE)):
            term(3*n+t,t,k,value)
        term(3*n+t,nxt,co,1)
    mat=coo_matrix((data,(rows,cols)),shape=(4*n,9*n)).tocsc()
    bounds=[]
    for b in [(0,cap["electrolyzer"]),(0,cap["plasma"]),(0,RATE),
              (0,None),(0,None),(0,None),(.2*cap["battery"],cap["battery"]),
              (0,cap["h2tank"]),(0,cap["cotank"])]:
        bounds.extend([b]*n)
    objective=np.zeros(9*n)
    objective[product*n:(product+1)*n]=-1
    result=linprog(objective,A_eq=mat,b_eq=rhs,bounds=bounds,method="highs",
                   options={"time_limit":time_limit})
    if not result.success:
        raise RuntimeError(f"Chronological replay failed: {result.message}")
    dispatch=result.x.reshape(9,n)
    delivered=float(dispatch[product].sum())
    deficit=int(np.sum(dispatch[product]<RATE-1e-5))
    return dict(delivered_methanol_t_y=delivered,actual_deficit_hours=deficit,
                meets_minimum_delivery=bool(delivered>=design["minimum_methanol_t_y"]-.01),
                meets_maximum_deficit_hours=bool(deficit<=design["maximum_deficit_hours"]),
                cost_EUR_t=design["annual_cost_MEUR_y"]*1e6/delivered,
                gross_renewable_MWh_y=float(renew.sum()),curtailed_MWh_y=float(dispatch[curtail].sum()),
                pv_capacity_factor=float(pv.mean()),wind_capacity_factor=float(wind.mean()),
                max_balance_residual=float(np.max(np.abs(mat@result.x-rhs))))


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("design",help="Summary JSON from representative-day solve")
    p.add_argument("--data-dir",default=".")
    p.add_argument("--time-limit",type=float,default=120)
    p.add_argument("--output",default="full_year_replay.json")
    args=p.parse_args()
    design=json.loads(Path(args.design).read_text())
    pv,wind=read_ninja(args.data_dir)
    result=replay(pv,wind,design,args.time_limit)
    Path(args.output).write_text(json.dumps(result,indent=2)+"\n")
    print(json.dumps(result,indent=2))
