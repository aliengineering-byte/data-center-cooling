"""The pump failure with the full node network of the chip instead of the reduced one.

    python run_cases.py             (once, it compiles the loop model)
    python pump_failure_check.py

The two cold plates of a branch of the last server get the flow and the inlet temperature of the loop model.
"""
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import splu

from cold_plate_network import network, steady
from run_cases import LIMIT, longest_delay, pump_failure

net = network(10)
STEP = 0.01                                      # s
storage = sp.diags(net.C / STEP).tocsc()


def two_plates(loop, end=7.0):
    """Hottest point of the second chip against time (implicit Euler). loop is a result of pump_failure."""
    t = np.arange(-1, end, STEP)
    Q = np.interp(t, loop.time, loop["Qs[16]"]) / 60000 / 2
    T_in = np.interp(t, loop.time, loop["server[16].line.b.T"])
    first = steady(net, Q[0], T_in[0])
    second = steady(net, Q[0], first[-net.n:].mean())
    chip = [second[:net.lid].max()]
    for q, T in zip(Q[1:], T_in[1:]):
        solver = splu(storage + net.K + q * net.K_flow)
        first = solver.solve(storage @ first + net.heat + q * T * net.inlet)
        second = solver.solve(storage @ second + net.heat + q * first[-net.n:].mean() * net.inlet)
        chip.append(second[:net.lid].max())
    return t, np.array(chip)


if __name__ == "__main__":
    loop = pump_failure(stop=208)
    t, chip = two_plates(loop)
    before = loop.Tchip[loop.time < 0].iloc[-1]
    print(f"Before the failure: {chip[0]:.1f} C, reduced model {before:.1f} C")
    limit = loop.time[(loop.time > 0) & (loop.Tchip > LIMIT)].min()
    print(f"Without backup the chip passes {LIMIT:.0f} C after {t[chip > LIMIT][0]:.1f} s, reduced model {limit:.1f} s")
    delay = longest_delay(lambda d: two_plates(pump_failure(d, stop=208))[1].max(), 2.0, 3.0)
    print(f"The backup has to start within {delay:.1f} s")
