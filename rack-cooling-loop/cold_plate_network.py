"""One chip of 1 kW on a copper cold plate as a network of nodes and conductors.

    python cold_plate_network.py

The layers are die, lid, base and coolant. Every node follows C dT/dt = q + sum of G (Tj - Ti). The same
network is ColdPlateNodes in RackCooling.mo; here it is solved with a sparse matrix, as a check.
"""
import math
from types import SimpleNamespace

import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import spsolve

# coolant: 25 % propylene glycol in water at 45 C
rho, cp, mu, k = 1007.21, 3980.39, 1.19927e-3, 0.4902

# geometry in m, conductivity in W/mK, interface layers in m2K/W, heat capacity in J/m3K
side, die = 0.050, 0.040
t_die, t_lid, t_base = 0.775e-3, 2e-3, 3e-3
fin_height, fin_thickness, gap = 3e-3, 0.1e-3, 0.2e-3
k_copper, k_silicon = 390.0, 110.0
R_solder, R_grease = 5e-6, 1e-5
c_copper, c_silicon = 3.45e6, 1.65e6

# laminar flow in rectangular channels, Shah and London (1978)
channels = int(side / (fin_thickness + gap))
flow_area = channels * gap * fin_height
Dh = 2 * gap * fin_height / (gap + fin_height)
a = gap / fin_height
f_Re = 96 * (1 - 1.3553*a + 1.9467*a**2 - 1.7012*a**3 + 0.9564*a**4 - 0.2537*a**5)
Nu = 8.235 * (1 - 2.0421*a + 3.0853*a**2 - 2.4765*a**3 + 1.0578*a**4 - 0.1861*a**5)
h = Nu * k / Dh
m = math.sqrt(2 * h / (k_copper * fin_thickness))
fin_efficiency = math.tanh(m * fin_height) / (m * fin_height)
hA = h * (fin_efficiency * channels * 2 * fin_height * side + channels * gap * side)


def pressure_loss(Q):
    """Pressure loss of the plate and its two ports in Pa for a flow Q in m3/s."""
    u = Q / flow_area
    Re = rho * u * Dh / mu
    u_port = Q / (math.pi * 0.006**2 / 4)
    return f_Re / Re * side / Dh * rho * u**2 / 2 + 2.5 * rho * u_port**2 / 2


def network(n=20, P=1000.0, grease=R_grease):
    """The network on n x n cells.

    Steady state: (K + Q*K_flow) T = heat + Q*T_in*inlet. C holds the heat capacities.
    """
    d = side / n                                 # size of a cell
    A = d * d
    nd = round(die / d)                          # cells of the die
    edge = (n - nd) // 2
    lid, base, cool = nd * nd, nd * nd + n * n, nd * nd + 2 * n * n      # first node of each layer
    N = nd * nd + 3 * n * n
    K, K_flow = sp.lil_matrix((N, N)), sp.lil_matrix((N, N))
    heat, inlet, C = np.zeros(N), np.zeros(N), np.zeros(N)

    def conductor(i, j, G):
        K[i, i] += G
        K[j, j] += G
        K[i, j] -= G
        K[j, i] -= G

    G_die_lid = A / (t_die / k_silicon + R_solder + t_lid / 2 / k_copper)
    G_lid_base = A / (t_lid / 2 / k_copper + grease + t_base / 2 / k_copper)
    G_base_cool = 1 / (t_base / 2 / k_copper / A + n**2 / hA)

    for i in range(nd):
        for j in range(nd):
            p = i * nd + j
            conductor(p, lid + (i + edge) * n + j + edge, G_die_lid)
            heat[p] = P / nd**2
            C[p] = A * t_die * c_silicon
            if i + 1 < nd:
                conductor(p, p + nd, k_silicon * t_die)
            if j + 1 < nd:
                conductor(p, p + 1, k_silicon * t_die)

    for i in range(n):                           # i runs along the flow
        for j in range(n):
            c = i * n + j
            conductor(lid + c, base + c, G_lid_base)
            conductor(base + c, cool + c, G_base_cool)
            for layer, G in ((lid, k_copper * t_lid), (base, k_copper * t_base)):
                if i + 1 < n:
                    conductor(layer + c, layer + c + n, G)
                if j + 1 < n:
                    conductor(layer + c, layer + c + 1, G)
            # the flow carries heat one way, from cell to cell
            K_flow[cool + c, cool + c] = rho * cp / n
            if i == 0:
                inlet[cool + c] = rho * cp / n
            else:
                K_flow[cool + c, cool + c - n] = -rho * cp / n
            C[lid + c] = A * t_lid * c_copper
            C[base + c] = (A * t_base + channels * fin_thickness * fin_height * side / n**2) * c_copper
            C[cool + c] = flow_area * side / n**2 * rho * cp
    return SimpleNamespace(K=K.tocsc(), K_flow=K_flow.tocsc(), heat=heat, inlet=inlet, C=C, nd=nd, n=n,
                           lid=lid, base=base, cool=cool)


def steady(net, Q, T_in=40.0):
    """All temperatures in C for a flow Q in m3/s."""
    return spsolve(net.K + Q * net.K_flow, net.heat + Q * T_in * net.inlet)


def die_temperature(n=20, Q=3 / 60000, **changes):
    """Temperatures of the die, first index along the flow."""
    net = network(n, **changes)
    return steady(net, Q)[:net.lid].reshape(net.nd, net.nd)


if __name__ == "__main__":
    print(f"{channels} channels, h = {h:.0f} W/m2K, fin efficiency {fin_efficiency:.2f}")
    for n in (10, 20, 30):
        print(f"{n} x {n} cells: hottest point {die_temperature(n).max():.2f} C")

    print("\nFlow in L/min, hottest point above the inlet in K, pressure loss in kPa")
    for flow in (1, 1.5, 2, 3, 4, 5, 6):
        Q = flow / 60000
        print(f"{flow:4} {die_temperature(10, Q).max() - 40:8.2f} {pressure_loss(Q) / 1000:8.1f}")

    net = network(20)
    T = steady(net, 3 / 60000)
    lid, base, cool = (T[i:i + 400].mean() for i in (net.lid, net.base, net.cool))
    print("\nWhere the temperature rise at 3 L/min comes from")
    print(f"  coolant                {cool - 40:5.1f} K")
    print(f"  fins and film          {base - cool:5.1f} K")
    print(f"  grease and copper      {lid - base:5.1f} K")
    print(f"  package, die to lid    {T.max() - lid:5.1f} K")
    print(f"Half the resistance of the grease: {die_temperature(20, grease=R_grease / 2).max() - T.max():.1f} K")
