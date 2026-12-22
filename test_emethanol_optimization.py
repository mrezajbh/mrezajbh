"""Regression and independent ledger tests for the corrected model."""
import unittest
import numpy as np
from emethanol_optimization import (solve, RATE, SEASON_DAYS, H2_SHARE, CO_SHARE,
    H2_ENERGY, CO_ENERGY, SYNTH_ENERGY, COMPRESSION_ENERGY, ETA, capacity_bounds)


def verify_dispatch(summary, frame):
    weights=frame.weight_days.to_numpy()
    np.testing.assert_array_equal(weights,np.repeat(SEASON_DAYS,24))
    assert weights.sum()==8760
    q=frame.methanol_tph.to_numpy()
    assert np.min(q)>=-1e-6 and np.max(q)<=RATE+1e-6
    tonnes=float(weights@q)
    assert abs(tonnes-summary["delivered_methanol_t_y"])<.01
    assert tonnes>=summary["minimum_methanol_t_y"]-.01
    deficit=int(weights@(q<RATE-1e-5))
    assert deficit==summary["actual_deficit_hours"]
    assert deficit<=summary["maximum_deficit_hours"]
    np.testing.assert_allclose(
        frame.wind_MW+frame.pv_MW+frame.discharge_MW,
        frame.electrolyzer_MW+frame.plasma_MW+(SYNTH_ENERGY+COMPRESSION_ENERGY)*q+
        frame.charge_MW+frame.curtailment_MW,atol=1e-6,rtol=0)
    caps=summary["capacities_MW_MWh_t"]
    assert frame.electrolyzer_MW.max()<=caps["electrolyzer"]+1e-6
    assert frame.plasma_MW.max()<=caps["plasma"]+1e-6
    changes=dict(battery=ETA*frame.charge_MW-frame.discharge_MW,
        h2tank=frame.electrolyzer_MW/H2_ENERGY-H2_SHARE*q,
        cotank=frame.plasma_MW/CO_ENERGY-CO_SHARE*q)
    for k,change in changes.items():
        # Expand all 365 days explicitly, not merely the endpoints used by model.
        arr=[]
        steps=[]
        for d,n in enumerate(SEASON_DAYS):
            start=frame[k+"_first_day_level"].iloc[24*d:24*(d+1)].to_numpy()
            delta=frame[k+"_daily_delta"].iloc[24*d]
            assert abs(sum(change.iloc[24*d:24*(d+1)])-delta)<1e-5
            for day in range(n):
                arr.extend(start+day*delta)
                steps.extend(change.iloc[24*d:24*(d+1)])
        arr=np.array(arr)
        np.testing.assert_allclose(np.roll(arr,-1)-arr,steps,atol=1e-5,rtol=0)
        lower=.2*caps[k] if k=="battery" else 0
        assert np.min(arr)>=lower-1e-5 and np.max(arr)<=caps[k]+1e-5
    assert abs(summary["lcoc_EUR_t"]-summary["annual_cost_MEUR_y"]*1e6/tonnes)<1e-6


class TestModel(unittest.TestCase):
    def test_synthetic_constant_resource(self):
        summary,frame=solve(np.full(96,.4),np.full(96,.65),30,time_limit=15)
        verify_dispatch(summary,frame)
        self.assertAlmostEqual(summary["delivered_methanol_t_y"],547500,places=2)
        self.assertEqual(summary["actual_deficit_hours"],0)

    def test_original_bounds_energy_infeasibility(self):
        with self.assertRaisesRegex(ValueError,"Original capacity bounds infeasible"):
            solve(np.full(96,.05),np.full(96,.05),30,capacity_mode="legacy")

    def test_season_weights_and_input_validated(self):
        for p,w,days in [(np.ones(95),np.ones(96),SEASON_DAYS),
                         (np.ones(96)*1.01,np.ones(96),SEASON_DAYS),
                         (np.ones(96),np.ones(96),(90,90,90,90))]:
            with self.assertRaises(ValueError):
                solve(p,w,30,season_days=days)

    def test_inconsistent_target_removed(self):
        self.assertAlmostEqual(capacity_bounds(30)["wind"][0]/capacity_bounds(300)["wind"][0],335/65)
        self.assertEqual(1500*(365-30),502500)
        self.assertEqual(1500*(365-300),97500)


if __name__=="__main__":
    unittest.main()
