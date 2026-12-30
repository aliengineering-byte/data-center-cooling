"""Runs the cases of RackCooling.mo in OpenModelica.

    python run_cases.py

Needs OpenModelica with the Modelica Standard Library 4.0.0; the compiler omc has to be on the PATH.
The compiled models go into the folder build, the tables into the folder results.
"""
import math
import shutil
import subprocess
from pathlib import Path

import numpy as np
import pandas as pd

from cold_plate_network import die_temperature, pressure_loss

BUILD, RESULTS = Path("build"), Path("results")
LIMIT = 95.0                                     # C, assumed limit of the chip


def build(model, outputs):
    """Compiles a model of RackCooling.mo. outputs is a regular expression for the results to keep."""
    BUILD.mkdir(exist_ok=True)
    shutil.copy("RackCooling.mo", BUILD)
    (BUILD / f"{model}.mos").write_text(
        'loadModel(Modelica, {"4.0.0"}); getErrorString();\n'
        'loadFile("RackCooling.mo"); getErrorString();\n'
        f'buildModel(RackCooling.{model}, fileNamePrefix="{model}", outputFormat="csv", '
        f'variableFilter="{outputs}"); getErrorString();\n')
    log = subprocess.run(["omc", f"{model}.mos"], cwd=BUILD, capture_output=True, text=True).stdout
    if not (BUILD / f"{model}_init.xml").exists():
        raise RuntimeError(log)


def run(model, stop, step, changes=None):
    """Runs a compiled model to the time stop. changes gives new values to parameters by name."""
    command = [str((BUILD / model).resolve()), f"-stopTime={stop}", f"-stepSize={step}", "-r=run.csv"]
    if changes:
        command.append("-override=" + ",".join(f"{name}={float(value)!r}" for name, value in changes.items()))
    (BUILD / "run.csv").unlink(missing_ok=True)
    log = subprocess.run(command, cwd=BUILD, capture_output=True, text=True).stdout
    if not (BUILD / "run.csv").exists():
        raise RuntimeError(log)
    return pd.read_csv(BUILD / "run.csv")


def pump_failure(delay=None, stop=230, step=0.02, **changes):
    """The duty pump fails at 200 s, the backup starts after the delay in s. Time zero is the failure."""
    case = {"pump.tTrip": 200, "pump.delay": 1e9 if delay is None else delay}
    case.update({f"pump.{name}": value for name, value in changes.items()})
    r = run("Rack", stop, step, case)
    r["time"] -= 200
    return r


def time_to_limit(r, chip="Tchip"):
    return r.time[(r.time > 0) & (r[chip] > LIMIT)].min()


def longest_delay(hottest, low=2.0, high=4.0):
    """Longest delay of the backup pump that keeps the chip below the limit."""
    while high - low > 0.01:
        middle = (low + high) / 2
        if hottest(middle) < LIMIT:
            low = middle
        else:
            high = middle
    return low


def cold_plate():
    rows = []
    for flow in (1, 1.5, 2, 2.5, 3, 4, 5, 6):                      # L/min
        r = run("ColdPlateNodes", 60, 1, {"Q": flow / 60000})
        rows.append({"flow_Lmin": flow,
                     "openmodelica_K": r.Tmax.iloc[-1] - 40,
                     "python_K": die_temperature(10, flow / 60000).max() - 40,
                     "pressure_loss_kPa": pressure_loss(flow / 60000) / 1000})
    table = pd.DataFrame(rows)
    table.round(3).to_csv(RESULTS / "cold_plate.csv", index=False)
    print("Hottest point of the chip above the coolant inlet")
    print(table.round(2).to_string(index=False))
    print(f"Largest difference to Python: {(table.openmodelica_K - table.python_K).abs().max():.4f} K\n")


def manifold():
    rows, flows = [], pd.DataFrame({"server": range(1, 17)})
    for D in (20, 25, 32, 40, 50):                                  # mm
        end = run("Rack", 300, 1, {"D": D / 1000}).iloc[-1]
        flows[f"{D}_mm"] = [end[f"Qs[{i}]"] for i in range(1, 17)]
        rows.append({"diameter_mm": D,
                     "total_flow_Lmin": end.Qtot,
                     "first_server_Lmin": end["Qs[1]"],
                     "last_server_Lmin": end["Qs[16]"],
                     "hottest_chip_C": end.Tchip,
                     "inlet_velocity_ms": end.Qtot / 60000 / (math.pi / 4 * (D / 1000)**2),
                     "supply_Pa": end["server[1].a.p"],
                     "return_Pa": end["server[1].b.p"]})
        if D == 40:
            first = max(end[f"server[{i}].first.Td"] for i in range(1, 17))
            back = 40 + 64000 / (1007.21 * 3980.39 * end.Qtot / 60000)
            head = (end["pump.b.p"] - end["pump.a.p"]) / 1000
    table = pd.DataFrame(rows)
    table.round(3).to_csv(RESULTS / "manifold.csv", index=False)
    flows.round(3).to_csv(RESULTS / "manifold_flow.csv", index=False)
    print("Manifold diameter at full load")
    print(table.iloc[:, :6].round(2).to_string(index=False))
    print(f"With 40 mm: pump {head:.0f} kPa, coolant returns at {back:.0f} C, "
          f"the first chip of a branch is at {first:.1f} C\n")


def failure():
    cases = {f"{d}_s": pump_failure(d) for d in (1, 2, 3, 4)}
    cases["no_backup"] = pump_failure()
    table = pd.DataFrame({"time_s": cases["no_backup"].time})
    for name, r in cases.items():
        table[name] = np.interp(table.time_s, r.time, r.Tchip)
    table[(table.time_s >= -1) & (table.time_s <= 8)].round(3).to_csv(RESULTS / "pump_failure.csv", index=False)
    print("Pump failure")
    print(f"  no backup: the chip passes {LIMIT:.0f} C after {time_to_limit(cases['no_backup']):.1f} s")
    print(f"  the backup has to start within "
          f"{longest_delay(lambda d: pump_failure(d, 212).Tchip.max()):.1f} s")
    for tau in (0.5, 2.0):
        print(f"  with a run-down constant of {tau} s: {time_to_limit(pump_failure(stop=215, tau=tau)):.1f} s")


def load_step():
    r = run("Rack", 600, 0.25, {"load1": 0.3, "load2": 1.0, "tStep": 300})
    after = r[r.time > 299]
    print(f"\nLoad step from 30 to 100 %: hottest chip {after.Tchip.max():.0f} C, "
          f"coolant supply at most {after['cdu.T'].max():.1f} C")


if __name__ == "__main__":
    RESULTS.mkdir(exist_ok=True)
    build("ColdPlateNodes", "Tmax|Tout")
    build("Rack", r"Tchip|Qtot|Qs.*|cdu\\.T|pump\\.[ab]\\.p|server.*(first|second)\\.Td|server.*\\.[ab]\\.p|"
                  r"server.*line\\.b\\.T")
    cold_plate()
    manifold()
    failure()
    load_step()
