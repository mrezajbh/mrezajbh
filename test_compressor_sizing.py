"""Tests of "Compressor sizing and capex".

Run: python -m unittest test_compressor_sizing -v

The first tests hold the code to mathematics: the formula itself, its two limits, the units and the
energy balance. The last test compares it with the reference equations of state in CoolProp and is
skipped when CoolProp is not installed (pip install CoolProp).

Equations of state that CoolProp 8.1.0 names for the six gases (its list of references,
CoolPropBibTeXLibrary.bib), with the addresses of their records:
    Air: E. W. Lemmon, R. T Jacobsen, S. G. Penoncello and D. G. Friend, Journal of Physical and
        Chemical Reference Data 29, 331-385 (2000), https://doi.org/10.1063/1.1285884
    Nitrogen: R. Span, E. W. Lemmon, R. T Jacobsen, W. Wagner and A. Yokozeki, Journal of Physical
        and Chemical Reference Data 29, 1361-1433 (2000), https://doi.org/10.1063/1.1349047
    Oxygen: R. Schmidt and W. Wagner, Fluid Phase Equilibria 19, 175-200 (1985),
        https://doi.org/10.1016/0378-3812(85)87016-3, and R. B. Stewart, R. T Jacobsen and W. Wagner,
        Journal of Physical and Chemical Reference Data 20, 917-1021 (1991),
        https://doi.org/10.1063/1.555897
    Carbon dioxide: R. Span and W. Wagner, Journal of Physical and Chemical Reference Data 25,
        1509-1596 (1996), https://doi.org/10.1063/1.555991
    Helium: D. O. Ortiz-Vega, K. R. Hall, J. C. Holste, A. H. Harvey and E. W. Lemmon, NIST IR 8474
        (2023), https://doi.org/10.6028/NIST.IR.8474
    Hydrogen (normal hydrogen): J. W. Leachman, R. T Jacobsen, S. G. Penoncello and E. W. Lemmon,
        Journal of Physical and Chemical Reference Data 38, 721-748 (2009),
        https://doi.org/10.1063/1.3160306
"""
import builtins
import contextlib
import io
import math
import unittest
from importlib.machinery import SourceFileLoader
from importlib.util import module_from_spec, spec_from_loader
from pathlib import Path

HERE = Path(__file__).resolve().parent
NAMES = ("Compressor sizing and capex", "Compressor sizing and capex New Version")


def load(name):
    """The code files have no .py ending, so they are loaded by their path."""
    loader = SourceFileLoader("compressor_sizing", str(HERE / name))
    module = module_from_spec(spec_from_loader(loader.name, loader))
    loader.exec_module(module)
    return module


cs = load(NAMES[0])
Compressor, GAMMA = cs.Compressor, cs.GAMMA
R = 6.02214076e23 * 1.380649e-23   # J/(mol K): Avogadro constant times Boltzmann constant, both fixed by the SI since 2019


def isentropic_kw(v1_m3_per_s, p1_bar, p2_bar, gamma):
    """The formula, written a second time: with temperatures and the energy balance, per mole."""
    t1 = 300.0                                                   # any value: it cancels
    moles = p1_bar * 1e5 * v1_m3_per_s / (R * t1)                # ideal gas law
    cp = gamma * R / (gamma - 1.0)
    t2s = t1 * (p2_bar / p1_bar) ** ((gamma - 1.0) / gamma)
    return moles * cp * (t2s - t1) / 1e3


class TestFormula(unittest.TestCase):
    def test_air_from_1_to_10_bar(self):
        # 60 m^3/min are 1 m^3/s; gamma = 1.4 gives gamma / (gamma - 1) = 3.5 and the exponent 2/7
        power = Compressor(60.0, 10.0, 1.0, gamma=1.4).calculate_power()
        self.assertAlmostEqual(power, 3.5e5 * (10.0 ** (2.0 / 7.0) - 1.0) / 1e3, places=9)
        self.assertAlmostEqual(power, 325.744, places=3)

    def test_same_as_the_energy_balance_per_mole(self):
        for gamma in (1.1, 1.2884, 1.4, 5.0 / 3.0):
            for p1, p2 in ((1.0, 1.5), (1.0, 10.0), (3.0, 20.0), (0.2, 1.0)):
                with self.subTest(gamma=gamma, p1=p1, p2=p2):
                    c = Compressor(90.0, p2, 1.0, gamma=gamma, inlet_pressure=p1)
                    self.assertAlmostEqual(c.calculate_power() / isentropic_kw(1.5, p1, p2, gamma), 1.0, places=12)

    def test_flow_is_per_minute(self):
        a = Compressor(60.0, 8.0, 0.8).calculate_power()
        b = Compressor(120.0, 8.0, 0.8).calculate_power()
        self.assertAlmostEqual(b / a, 2.0, places=12)
        self.assertAlmostEqual(a, isentropic_kw(1.0, 1.0, 8.0, 1.4) / 0.8, places=9)

    def test_efficiency_divides_the_power(self):
        ideal = Compressor(100.0, 6.0, 1.0).calculate_power()
        for eta in (0.5, 0.7, 0.9):
            self.assertAlmostEqual(Compressor(100.0, 6.0, eta).calculate_power(), ideal / eta, places=9)
            self.assertAlmostEqual(Compressor(100.0, 6.0, 1.0).calculate_power(efficiency=eta), ideal / eta, places=9)

    def test_temperature_does_not_change_the_power(self):
        cold = Compressor(100.0, 6.0, 0.8, temperature=250.0).calculate_power()
        hot = Compressor(100.0, 6.0, 0.8, temperature=400.0).calculate_power()
        self.assertEqual(cold, hot)

    def test_limit_of_a_small_pressure_rise(self):
        # for p2 close to p1 the gas keeps its volume and the work is volume * pressure rise
        c = Compressor(60.0, 1.0 + 1e-6, 1.0, gamma=1.4, inlet_pressure=1.0)
        self.assertAlmostEqual(c.calculate_power() / (1.0 * 1e-6 * 1e5 / 1e3), 1.0, places=6)

    def test_between_isothermal_work_and_constant_volume(self):
        # p1 V1 ln(p2/p1) < isentropic work < V1 (p2 - p1): the gas heats up, and its volume shrinks
        for gamma in (1.05, 1.2884, 1.4, 5.0 / 3.0):
            for ratio in (1.2, 3.0, 10.0, 50.0):
                with self.subTest(gamma=gamma, ratio=ratio):
                    power = Compressor(60.0, ratio, 1.0, gamma=gamma, inlet_pressure=1.0).calculate_power()
                    self.assertGreater(power, 1e5 * math.log(ratio) / 1e3)
                    self.assertLess(power, 1e5 * (ratio - 1.0) / 1e3)

    def test_gamma_towards_1_gives_the_isothermal_work(self):
        power = Compressor(60.0, 10.0, 1.0, gamma=1.0 + 1e-7).calculate_power()
        self.assertAlmostEqual(power / (1e5 * math.log(10.0) / 1e3), 1.0, places=5)

    def test_outlet_temperature_and_energy_balance(self):
        for eta in (1.0, 0.8, 0.6):
            for gamma in (1.2884, 1.4, 5.0 / 3.0):
                with self.subTest(eta=eta, gamma=gamma):
                    c = Compressor(60.0, 10.0, eta, gamma=gamma, temperature=298.15)
                    t2 = c.outlet_temperature()
                    moles = 1e5 * 1.0 / (R * 298.15)
                    cp = gamma * R / (gamma - 1.0)
                    self.assertAlmostEqual(moles * cp * (t2 - 298.15) / 1e3 / c.calculate_power(), 1.0, places=12)
        c = Compressor(60.0, 10.0, 1.0, gamma=1.4, temperature=298.15)
        self.assertAlmostEqual(c.outlet_temperature(), 298.15 * 10.0 ** (2.0 / 7.0), places=9)
        self.assertAlmostEqual(c.outlet_temperature(temperature=350.0) / c.outlet_temperature(), 350.0 / 298.15, places=12)

    def test_the_first_version_against_the_isentropic_power(self):
        # first version: gamma * flow * (p2 - p1) / efficiency, here for air from 1 to 10 bar
        first = 1.4 * 1.0 * (10e5 - 1e5) / 1e3
        self.assertEqual(round(first / Compressor(60.0, 10.0, 1.0, gamma=1.4).calculate_power(), 2), 3.87)


class TestInputAndCost(unittest.TestCase):
    def test_refused_values(self):
        bad = (dict(flow_rate=0.0), dict(flow_rate=-1.0), dict(discharge_pressure=1.0), dict(discharge_pressure=0.5),
               dict(efficiency=0.0), dict(efficiency=1.2), dict(gamma=1.0), dict(gamma=0.9),
               dict(temperature=0.0), dict(inlet_pressure=0.0), dict(inlet_pressure=-1.0))
        for change in bad:
            with self.subTest(change=change):
                values = dict(flow_rate=100.0, discharge_pressure=10.0, efficiency=0.8, gamma=1.4, temperature=298.15, inlet_pressure=1.0)
                values.update(change)
                with self.assertRaises(ValueError):
                    Compressor(**values)
        with self.assertRaises(ValueError):
            Compressor(100.0, 10.0, 0.8).calculate_power(efficiency=0.0)
        with self.assertRaises(ValueError):
            Compressor(100.0, 10.0, 0.8).calculate_power(inlet_pressure=10.0)

    def test_costs_are_entries(self):
        c = Compressor(100.0, 10.0, 0.8)
        power = c.calculate_power()
        self.assertAlmostEqual(c.estimate_capex(650.0), 650.0 * power, places=6)
        self.assertAlmostEqual(c.estimate_capex(650.0, 1.3), 650.0 * power * 1.3, places=6)
        self.assertAlmostEqual(c.estimate_maintenance_cost(400.0, 0.02), 400.0 + 0.02 * power, places=6)
        with self.assertRaises(TypeError):
            c.estimate_capex()                                   # no default cost
        with self.assertRaises(TypeError):
            c.estimate_maintenance_cost()
        with self.assertRaises(ValueError):
            c.estimate_capex(-1.0)

    def _ask(self, answers):
        answers = iter(answers)
        old = builtins.input
        builtins.input = lambda prompt="": next(answers)
        try:
            with contextlib.redirect_stdout(io.StringIO()):
                return cs.get_input()
        finally:
            builtins.input = old

    def test_entries_reach_the_right_values(self):
        # order of the questions: flow, inlet pressure, discharge pressure, temperature, efficiency, gas, material
        c, gas = self._ask(["120", "2", "9", "320", "0.75", "hydrogen", "Stainless Steel"])
        self.assertEqual((c.flow_rate, c.inlet_pressure, c.discharge_pressure, c.temperature, c.efficiency), (120.0, 2.0, 9.0, 320.0, 0.75))
        self.assertEqual((gas, c.gamma, c.material), ("Hydrogen", GAMMA["Hydrogen"], "Stainless Steel"))

    def test_empty_entries_take_the_defaults(self):
        c, gas = self._ask(["100", "", "10", "", "0.8", "", ""])
        self.assertEqual((c.inlet_pressure, c.temperature, c.gamma, c.material, gas), (1.0, 298.15, GAMMA["Air"], "Steel", "Air"))

    def test_a_number_as_heat_capacity_ratio_and_a_wrong_entry(self):
        # a discharge pressure below the inlet pressure is refused and the questions start again
        c, gas = self._ask(["100", "5", "2", "", "0.8", "1.3", "",
                            "100", "1", "5", "", "0.8", "1.3", ""])
        self.assertEqual((c.inlet_pressure, c.discharge_pressure, c.gamma), (1.0, 5.0, 1.3))

    def test_the_two_files_are_the_same(self):
        self.assertEqual((HERE / NAMES[0]).read_bytes(), (HERE / NAMES[1]).read_bytes())


try:
    import CoolProp
    from CoolProp.CoolProp import PropsSI
except ImportError:
    CoolProp = None

FLUID = {"Air": "Air", "Nitrogen": "Nitrogen", "Oxygen": "Oxygen", "Carbon Dioxide": "CarbonDioxide", "Helium": "Helium", "Hydrogen": "Hydrogen"}


@unittest.skipIf(CoolProp is None, "CoolProp is not installed")
class TestAgainstReferenceEquations(unittest.TestCase):
    T1 = 298.15

    def test_heat_capacity_ratios(self):
        self.assertEqual(set(GAMMA), set(FLUID))
        for gas, fluid in FLUID.items():
            with self.subTest(gas=gas):
                cp0 = PropsSI("CP0MOLAR", "T", self.T1, "P", 101325.0, fluid)
                gamma0 = cp0 / (cp0 - PropsSI("GAS_CONSTANT", fluid))
                self.assertAlmostEqual(GAMMA[gas], gamma0, delta=5e-5)

    def test_power_and_outlet_temperature(self):
        # Oxygen is left out: the paper of its equation of state covers temperatures up to 300 K.
        # Per gas: largest difference of the power in percent, largest difference of the outlet
        # temperature in K, and the upper temperature in K that the paper of the equation states.
        limits = {"Air": (0.4, 12.5, 2000.0), "Nitrogen": (0.4, 12.5, 1000.0), "Helium": (0.4, 12.5, 1500.0),
                  "Hydrogen": (0.4, 12.5, 1000.0), "Carbon Dioxide": (3.0, 36.5, 1100.0)}
        largest = {}
        for gas, (percent, kelvin, upper) in limits.items():
            fluid = FLUID[gas]
            h1 = PropsSI("HMOLAR", "T", self.T1, "P", 1e5, fluid)
            s1 = PropsSI("SMOLAR", "T", self.T1, "P", 1e5, fluid)
            volume = 1.0 / PropsSI("DMOLAR", "T", self.T1, "P", 1e5, fluid)        # m^3/mol at the inlet
            for p2 in (3.0, 5.0, 10.0, 20.0):
                with self.subTest(gas=gas, p2=p2):
                    real_kw = (PropsSI("HMOLAR", "P", p2 * 1e5, "SMOLAR", s1, fluid) - h1) / volume / 1e3   # for 1 m^3/s
                    real_t2 = PropsSI("T", "P", p2 * 1e5, "SMOLAR", s1, fluid)
                    c = Compressor(60.0, p2, 1.0, gamma=GAMMA[gas], temperature=self.T1, inlet_pressure=1.0)
                    self.assertLess(real_t2, upper)
                    self.assertLess(abs(c.calculate_power() / real_kw - 1.0) * 100.0, percent)
                    self.assertGreater(c.outlet_temperature(), real_t2)
                    self.assertLess(c.outlet_temperature() - real_t2, kelvin)
                    largest[gas] = max(largest.get(gas, 0.0), c.outlet_temperature() - real_t2)
        # the two figures that the code file names: 12 K for air and 36 K for carbon dioxide at 20 bar
        self.assertEqual((round(largest["Air"]), round(largest["Carbon Dioxide"])), (12, 36))

    def test_heat_capacity_rises_with_temperature(self):
        # the reason why the outlet temperature of the formula is too high; helium keeps its heat capacity
        for gas in ("Air", "Nitrogen", "Hydrogen", "Carbon Dioxide"):
            with self.subTest(gas=gas):
                low, high = (PropsSI("CP0MOLAR", "T", t, "P", 101325.0, FLUID[gas]) for t in (self.T1, 600.0))
                self.assertGreater(high, low)
        low, high = (PropsSI("CP0MOLAR", "T", t, "P", 101325.0, "Helium") for t in (self.T1, 600.0))
        self.assertAlmostEqual(high / low, 1.0, places=9)


if __name__ == "__main__":
    unittest.main()
