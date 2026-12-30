"""The same four cases in EnergyPlus, as a check of data_hall.py.

    pip install pyenergyplus-lbnl==26.1.0      (EnergyPlus 25.2 with the weather file of Dulles)
    python energyplus_check.py

Runs energyplus/case_1.idf to case_4.idf for a typical year and writes results_energyplus.csv.
"""
import tempfile
from pathlib import Path

import pandas as pd
import pyenergyplus
from pyenergyplus.api import EnergyPlusAPI

from data_hall import CASES, DT_WATER, celsius, hall, plant, pump_power

WEATHER = (Path(pyenergyplus.__file__).parent / "data" / "weather"
           / "USA_VA_Sterling-Washington.Dulles.Intl.AP.724030_TMY3.epw")


def energyplus(case):
    """Hourly electricity of the chiller and heat taken out by the evaporator and by the coils, kWh."""
    with tempfile.TemporaryDirectory() as folder:
        api = EnergyPlusAPI()
        state = api.state_manager.new_state()
        api.runtime.set_console_output_status(state, False)
        code = api.runtime.run_energyplus(
            state, ["-w", str(WEATHER), "-r", "-d", folder, f"energyplus/case_{case}.idf"])
        if code:
            raise RuntimeError((Path(folder) / "eplusout.err").read_text())
        hourly = pd.read_csv(Path(folder) / "eplusout.csv")

    def column(name):
        return hourly[[c for c in hourly.columns if name in c]].sum(axis=1).to_numpy() / 3.6e6

    return (column("Chiller Electricity Energy"), column("Chiller Evaporator Cooling Energy"),
            column("Cooling Coil Total Cooling Energy"))


def python_model(T_out, water_F, free_cooling, chillers, air_handlers):
    """data_hall.py under the conditions of the EnergyPlus model.

    There the heat of the pumps goes into the water, and the free cooling coil does not warm the air
    in front of the condenser.
    """
    heat = hall(air_handlers)[0]
    total = heat + pump_power(heat)
    compressors, _, free, _ = plant(T_out, celsius(water_F), free_cooling, chillers,
                                    total, heat / DT_WATER, preheat=False)
    return compressors.sum() / 1000, int((total - free <= 0.01 * heat).sum())


T_out = pd.read_csv("dulles_tmy3.csv").outdoor_C.to_numpy(float)
rows = []
for case, values in CASES.items():
    chiller, evaporator, coils = energyplus(case)
    reference = chiller.sum() / 1000
    mwh, off = python_model(T_out, **values)
    rows.append({
        "case": case,
        "python_MWh": mwh,
        "energyplus_MWh": reference,
        "difference_percent": 100 * (mwh / reference - 1),
        "python_off_h": off,
        "energyplus_off_h": int((evaporator < 0.01 * coils).sum()),
    })
table = pd.DataFrame(rows).round(1)
table.to_csv("results_energyplus.csv", index=False)
print("Electricity of the chillers and hours without compressors")
print(table.to_string(index=False))
