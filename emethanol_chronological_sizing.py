"""Chronological 2018 capacity sizing: certified relaxed lower bound and feasible
upper bound using restricted deficit-hour sets. No claim of global MILP optimum
unless bounds coincide. Uses Charnes-Cooper scaling for exact LP cost ratios.
"""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.optimize import linprog
from scipy.sparse import coo_matrix
from emethanol_optimization import (read_ninja, capacity_bounds, RATE, H2_SHARE,
    CO_SHARE,H2_ENERGY,CO_ENERGY,SYNTH_ENERGY,COMPRESSION_ENERGY,ETA, UNIT_COST,OPEX,CRF)
N=8760
CAPS=list(capacity_bounds(30))
BLOCKS=["electrolyzer_MW","plasma_MW","methanol_tph","charge_MW","discharge_MW","curtailment_MW","battery_MWh","h2tank_t","cotank_t"]
SCALE=500000.

def solve(pv,wind,allowed=None,outage_days=30,legacy=False,time_limit=180):
    pv,wind=np.asarray(pv,float),np.asarray(wind,float)
    if pv.shape!=(N,) or wind.shape!=(N,) or not np.isfinite([pv,wind]).all() or np.any((np.array([pv,wind])<0)|(np.array([pv,wind])>1)):
        raise ValueError("Invalid 8760-hour weather")
    if allowed is not None:
        allowed=set(allowed)
        if len(allowed)>24*outage_days or any(i<0 or i>=N for i in allowed):
            raise ValueError("Invalid allowed deficit set")
    # transformed decision variables Y=scale*x/Q, lambda=scale/Q.
    cix={k:9*N+j for j,k in enumerate(CAPS)}; lam=9*N+len(CAPS); nv=lam+1
    er=[];ec=[];ev=[];eq=[];ur=[];uc=[];uv=[];ub=[]
    def E(terms,rhs=0):
        i=len(eq);eq.append(rhs)
        for j,v in terms: er.append(i);ec.append(j);ev.append(v)
    def U(terms,rhs=0):
        i=len(ub);ub.append(rhs)
        for j,v in terms: ur.append(i);uc.append(j);uv.append(v)
    for t in range(N):
        el,p,q,b_in,b_out,cur,bs,hs,cs=[k*N+t for k in range(9)]
        nt=(t+1)%N
        E([(el,1),(p,1),(q,SYNTH_ENERGY+COMPRESSION_ENERGY),(b_in,1),(b_out,-1),(cur,1),(cix['wind'],-wind[t]),(cix['pv'],-pv[t])])
        E([(6*N+nt,1),(bs,-1),(b_in,-ETA),(b_out,1)])
        E([(7*N+nt,1),(hs,-1),(el,-1/H2_ENERGY),(q,H2_SHARE)])
        E([(8*N+nt,1),(cs,-1),(p,-1/CO_ENERGY),(q,CO_SHARE)])
        U([(el,1),(cix["electrolyzer"],-1)])
        U([(p,1),(cix["plasma"],-1)])
        if allowed is not None and t not in allowed: E([(q,1),(lam,-RATE)])
        else: U([(q,1),(lam,-RATE)])
        U([(bs,1),(cix["battery"],-1)])
        U([(bs,-1),(cix["battery"],.2)])
        U([(hs,1),(cix["h2tank"],-1)])
        U([(cs,1),(cix["cotank"],-1)])
    E([(2*N+t,1) for t in range(N)],SCALE)
    for k,(lo,hi) in capacity_bounds(outage_days).items():
        U([(cix[k],-1),(lam,lo)])
        if legacy: U([(cix[k],1),(lam,-hi)])
    Aeq=coo_matrix((ev,(er,ec)),shape=(len(eq),nv)).tocsc()
    Aub=coo_matrix((uv,(ur,uc)),shape=(len(ub),nv)).tocsc()
    obj=np.zeros(nv)
    for k,j in cix.items(): obj[j]=UNIT_COST[k]*(CRF+OPEX[k])
    obj[lam]=UNIT_COST["synthesis"]*(CRF+OPEX["synthesis"])*RATE*SYNTH_ENERGY
    bounds=[(0,None)]*nv
    bounds[lam]=(SCALE/(RATE*N),SCALE/(1500*(365-outage_days)))
    result=linprog(obj,A_ub=Aub,b_ub=ub,A_eq=Aeq,b_eq=eq,bounds=bounds,method="highs-ipm",
                   options={"time_limit":time_limit})
    if not result.success: raise RuntimeError(f"Sizing LP failed: {result.message}")
    x=result.x/result.x[lam]
    f=pd.DataFrame(x[:9*N].reshape(9,N).T,columns=BLOCKS)
    c={k:float(x[j]) for k,j in cix.items()};c["synthesis"]=RATE*SYNTH_ENERGY
    f["wind_MW"]=wind*c["wind"];f["pv_MW"]=pv*c["pv"]
    # Remove simultaneous charging/discharging without affecting net SOC,
    # product, installed capacity or objective; excess energy is curtailed.
    simultaneous=np.minimum(f.charge_MW,f.discharge_MW/ETA).clip(lower=0)
    f["charge_MW"]-=simultaneous
    f["discharge_MW"]-=ETA*simultaneous
    f["curtailment_MW"]+=(1-ETA)*simultaneous
    annual_product=f.methanol_tph.sum()
    capex={k:UNIT_COST[k]*c[k] for k in c}
    annual_cost=sum((CRF+OPEX[k])*v for k,v in capex.items())
    actual=int((f.methanol_tph<RATE-1e-5).sum())
    summary=dict(mode="relaxation" if allowed is None else "fixed_deficit_set",capacity_mode="legacy" if legacy else "expanded",
        outage_days_allowed=outage_days,maximum_deficit_hours=24*outage_days,actual_deficit_hours=actual,
        allowed_hour_count=None if allowed is None else len(allowed),minimum_methanol_t_y=1500*(365-outage_days),
        delivered_methanol_t_y=float(annual_product),lcoc_EUR_t=annual_cost*1e6/annual_product,
        capex_MEUR=sum(capex.values()),annual_cost_MEUR_y=annual_cost,capacities_MW_MWh_t=c,capex_components_MEUR=capex,
        gross_renewable_MWh_y=float((f.wind_MW+f.pv_MW).sum()),curtailed_MWh_y=float(f.curtailment_MW.sum()),
        hydrogen_t_y=float(f.electrolyzer_MW.sum()/H2_ENERGY),carbon_monoxide_t_y=float(f.plasma_MW.sum()/CO_ENERGY),
        battery_charge_MWh_y=float(f.charge_MW.sum()),battery_discharge_MWh_y=float(f.discharge_MW.sum()),
        simultaneous_charge_discharge_removed_MWh=float(simultaneous.sum()),
        max_balance_residual=float(np.max(np.abs(Aeq@result.x-eq))),solver_status=result.message)
    assert abs(result.fun*1e6/SCALE-summary["lcoc_EUR_t"])<1e-4
    np.testing.assert_allclose(f.wind_MW+f.pv_MW+f.discharge_MW,f.electrolyzer_MW+f.plasma_MW+f.methanol_tph*(SYNTH_ENERGY+COMPRESSION_ENERGY)+f.charge_MW+f.curtailment_MW,atol=1e-5,rtol=0)
    for col,delta,low,high in [
        ("battery_MWh",ETA*f.charge_MW-f.discharge_MW,.2*c["battery"],c["battery"]),
        ("h2tank_t",f.electrolyzer_MW/H2_ENERGY-H2_SHARE*f.methanol_tph,0,c["h2tank"]),
        ("cotank_t",f.plasma_MW/CO_ENERGY-CO_SHARE*f.methanol_tph,0,c["cotank"])]:
        s=f[col].to_numpy();np.testing.assert_allclose(np.roll(s,-1)-s,delta,atol=1e-5,rtol=0)
        assert s.min()>=low-1e-5 and s.max()<=high+1e-5
    assert annual_product>=summary["minimum_methanol_t_y"]-.01
    if allowed is not None: assert actual<=24*outage_days
    return summary,f

def save(tag,summary,frame):
    Path(tag+".json").write_text(json.dumps(summary,indent=2)+"\n")
    frame.to_csv(tag+".csv",index=False)
    print(tag,json.dumps(summary),flush=True)

if __name__=="__main__":
    pv,wind=read_ninja("DK")
    s,f=solve(pv,wind)
    save("year_relaxed",s,f)
    if s["actual_deficit_hours"]<=s["maximum_deficit_hours"]:
        save("year_feasible",s,f)
    else:
        # Restrict allowable shortfalls to the 720 worst output hours in the relaxed
        # solution. Other hours forced to nameplate; this is a feasible upper bound.
        allowed=np.argsort(f.methanol_tph.to_numpy(),kind="stable")[:720]
        s,f=solve(pv,wind,allowed=allowed)
        save("year_feasible",s,f)
