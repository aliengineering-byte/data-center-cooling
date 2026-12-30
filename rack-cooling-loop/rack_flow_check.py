"""The flow of the 16 servers in the pipe network code pandapipes, as a check of Rack in RackCooling.mo.

    pip install pandapipes==0.12.0 pandapower==3.1.2 "pandas<3"
    python rack_flow_check.py

Takes the pressures at the first server from results/manifold.csv (written by run_cases.py) and writes
results/pandapipes_flow.csv.
"""
import math
import warnings

import numpy as np
import pandapipes as pp
import pandas as pd

warnings.filterwarnings("ignore")

rho, cp, mu = 1007.21, 3980.39, 1.19927e-3                  # 25 % propylene glycol at 45 C
a_plate, k_ports, k_quick = 1.88609e8, 1.57486e12, 9.06485e11      # cold plate and quick disconnects
A6, A10 = math.pi / 4 * 0.006**2, math.pi / 4 * 0.010**2    # m2


def rack(D, supply, back, K_plate):
    """The piping of the rack. K_plate is the loss coefficient of a cold plate, referred to a 6 mm tube."""
    net = pp.create_empty_network(fluid=pp.create_constant_fluid(
        "pg25", "liquid", density=rho, viscosity=mu, heat_capacity=cp))

    def junction():
        return pp.create_junction(net, pn_bar=2, tfluid_k=315)

    def pipe(a, b, length, diameter, K):
        return pp.create_pipe_from_parameters(net, a, b, length_km=length / 1000, diameter_m=diameter,
                                              k_mm=0.0015, loss_coefficient=K)

    S, R = [junction() for _ in range(16)], [junction() for _ in range(16)]      # the two manifolds
    for i in range(15):
        pipe(S[i], S[i + 1], 0.1, D, 0.2)
        pipe(R[i + 1], R[i], 0.1, D, 0.4)

    K_quick = k_quick * 2 * A10**2 / rho
    hoses = []
    for i in range(16):
        a, b = junction(), junction()
        hoses.append(pipe(S[i], a, 1, 0.010, 1 + K_quick))
        pipe(b, R[i], 1, 0.010, 1 + K_quick)
        for _ in range(2):                                  # two branches with two plates in series
            c, d, e, f = junction(), junction(), junction(), junction()
            pipe(a, c, 1.2, 0.006, 4)
            pipe(c, d, 1e-6, 0.006, K_plate[i])
            pp.create_heat_exchanger(net, d, e, qext_w=-1000.0)
            pipe(e, f, 1e-6, 0.006, K_plate[i])
            pp.create_heat_exchanger(net, f, b, qext_w=-1000.0)

    pp.create_ext_grid(net, S[0], p_bar=supply / 1e5 - 1.01325, t_k=313.15, type="pt")
    pp.create_ext_grid(net, R[0], p_bar=back / 1e5 - 1.01325, type="p")
    return net, hoses


def flows(D, supply, back):
    """Flow of each server in L/min. The loss of the plates depends on the flow, so it is repeated."""
    q = np.full(16, 5.8)
    for _ in range(20):
        Q = q / 60000 / 2                                   # one branch, m3/s
        K_plate = (a_plate * Q + k_ports * Q**2) * 2 * A6**2 / (rho * Q**2)
        net, hoses = rack(D, supply, back, K_plate)
        pp.pipeflow(net, friction_model="colebrook", mode="sequential", iter=200, tol_m=1e-9, tol_p=1e-9)
        new = net.res_pipe.mdot_from_kg_per_s.values[hoses] / rho * 60000
        if abs(new - q).max() < 1e-5:
            return new
        q = new.copy()
    raise RuntimeError("no convergence")


manifold = pd.read_csv("results/manifold.csv")
modelica = pd.read_csv("results/manifold_flow.csv")
table = pd.DataFrame({"server": range(1, 17)})
for case in manifold.itertuples():
    name = f"{case.diameter_mm}_mm"
    table[name] = flows(case.diameter_mm / 1000, case.supply_Pa, case.return_Pa)
    difference = 100 * (table[name] / modelica[name] - 1).abs().max()
    print(f"{case.diameter_mm} mm: {table[name].max():.2f} to {table[name].min():.2f} L/min, "
          f"within {difference:.2f} % of OpenModelica")
table.round(3).to_csv("results/pandapipes_flow.csv", index=False)
