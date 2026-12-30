"""Cooling plant of a 1 MW data hall near Washington Dulles Airport.

    python data_hall.py

1. fits the efficiency of air-cooled chillers to catalog data (chiller_catalog.csv)
2. sizes the main equipment
3. runs four versions of the plant through a typical year (dulles_tmy3.csv, 8,760 hours)

Prints the results and writes results.csv and figures/results.png.
"""
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import brentq, least_squares


def celsius(f):
    return (f - 32) / 1.8


def fahrenheit(c):
    return c * 1.8 + 32


TON, CFM, GPM = 3.51685, 2118.88, 15850.3        # kW per ton, cfm per m3/s, gpm per m3/s

# heat in the hall, kW
SERVERS, LIGHTS, DISTRIBUTION, OUTDOOR_AIR = 1000.0, 6.0, 15.0, 5.0

# air: 75 F to the servers, 97 F back to the air handlers
T_SUPPLY, T_RETURN = celsius(75), celsius(97)
RHO_AIR, CP_AIR = 1.15, 1.006                    # kg/m3, kJ/kgK
FAN_PRESSURE, FAN_EFF = 350.0, 0.62              # Pa with five air handlers running

# water with 30 % ethylene glycol, 16 F warmer after the air handlers
DT_WATER = 16 / 1.8
RHO_WATER, CP_WATER = 1040.0, 3.68               # kg/m3, kJ/kgK
PUMP_PRESSURE, PUMP_EFF = 280.0, 0.68 * 0.93     # kPa, pump and motor

# free cooling coil of one chiller. Data sheet: 1,120 kW of water from 26 to 20 C without
# compressors at 9.1 C outdoors. The air flow, 112 m3/s, is an assumption.
C_AIR = 112 * 1.2 * 1.006                        # kW/K
C_WATER_REF = 1120 / 6                           # kW/K
CONDUCTANCE_REF = 1120 / (26 - 9.1)              # kW/K
FANS_CHILLER = 32.0                              # kW per chiller at full speed

PRICE = 0.113                                    # $ per kWh, average commercial price in Virginia

CASES = {
    1: dict(water_F=45, free_cooling=False, chillers=1, air_handlers=5),
    2: dict(water_F=66, free_cooling=False, chillers=1, air_handlers=5),
    3: dict(water_F=66, free_cooling=True, chillers=1, air_handlers=5),
    4: dict(water_F=66, free_cooling=True, chillers=2, air_handlers=6),
}


# ---------------------------------------------------------------- hall and pumps

def hall(air_handlers):
    """Heat to remove (kW), air flow (m3/s) and fan power (kW). Five air handlers are needed."""
    fans = 0.0
    for _ in range(30):                          # the fans add to the heat
        heat = SERVERS + LIGHTS + DISTRIBUTION + OUTDOOR_AIR + fans
        air = heat / (RHO_AIR * CP_AIR * (T_RETURN - T_SUPPLY))
        fans = air * FAN_PRESSURE / FAN_EFF / 1000 * (5 / air_handlers)**2
    return heat, air, fans


def water_flow(heat):
    return heat / (RHO_WATER * CP_WATER * DT_WATER)          # m3/s


def pump_power(heat):
    return water_flow(heat) * PUMP_PRESSURE / PUMP_EFF       # kW


# ---------------------------------------------------------------- chiller

def carnot_share(T_water, T_out, share, d_cond, d_evap, min_lift):
    """COP as a fixed share of the ideal value between evaporator and condenser temperature."""
    T_evap = T_water - d_evap
    T_cond = np.maximum(T_out + d_cond, T_evap + min_lift)
    return share * (T_evap + 273.15) / (T_cond - T_evap)


def fit_chiller(catalog):
    """The four numbers of carnot_share. The Vertiv chillers have free cooling, so they count double."""
    weight = np.where(catalog.chiller.str.startswith("Vertiv"), 2, 1)

    def error(p):
        return (carnot_share(catalog.water_C, catalog.outdoor_C, *p) / catalog.cop - 1) * weight

    return least_squares(error, [0.48, 13, 5, 24], bounds=([0.3, 6, 1, 8], [0.65, 20, 9, 40])).x


catalog = pd.read_csv("chiller_catalog.csv")
CHILLER = fit_chiller(catalog)


def cop(T_water, T_out):
    return carnot_share(T_water, T_out, *CHILLER)


# ---------------------------------------------------------------- free cooling coil

def coil(c_water, c_air, UA):
    """Heat per degree between the two inlets (kW/K) of a crossflow coil, effectiveness-NTU method."""
    c_min, c_max = min(c_water, c_air), max(c_water, c_air)
    ntu, r = UA / c_min, c_min / c_max
    effectiveness = 1 - np.exp(ntu**0.22 / r * (np.exp(-r * ntu**0.78) - 1))
    return effectiveness * c_min


UA_REF = brentq(lambda UA: coil(C_WATER_REF, C_AIR, UA) - CONDUCTANCE_REF, 5, 2000)


def coil_at(c_water, speed=1.0):
    """The same coil at another water flow and fan speed; 85 % of the resistance is on the air side."""
    resistance = 0.85 * speed**-0.6 + 0.15 * (c_water / C_WATER_REF)**-0.8
    return coil(c_water, C_AIR * speed, UA_REF / resistance)


# ---------------------------------------------------------------- plant

def plant(T_out, T_water, free_cooling, chillers, heat, c_water, preheat=True):
    """Every hour: compressor power, fan power and heat taken by the outdoor air, all in kW.

    Also gives the outdoor temperature below which the compressors are off.
    """
    T_back = T_water + heat / c_water
    free, fans, T_off = np.zeros_like(T_out), np.zeros_like(T_out), np.nan
    if free_cooling:
        K = chillers * coil_at(c_water / chillers)
        free = np.clip(K * (T_back - T_out), 0, heat)
        T_off = T_back - heat / K
        # when it is cold enough the fans slow down until the coils just carry the load
        speeds = np.linspace(0.15, 1, 60)
        K_speeds = [chillers * coil_at(c_water / chillers, s) for s in speeds]
        speed = np.interp(heat / np.maximum(T_back - T_out, 1e-6), K_speeds, speeds)
        fans = chillers * FANS_CHILLER * np.where(free < heat, free / heat, speed**3)
    T_cond_air = T_out + (free / (chillers * C_AIR) if preheat else 0)      # the coil sits in front
    compressors = (heat - free) / cop(T_water, T_cond_air)
    return compressors, fans, free, T_off


def year(T_out, water_F, free_cooling, chillers, air_handlers):
    """Electricity in MWh and hours of one case."""
    heat, _, air_fans = hall(air_handlers)
    compressors, fans, free, T_off = plant(
        T_out, celsius(water_F), free_cooling, chillers, heat, heat / DT_WATER)
    hours = len(T_out)
    r = {
        "chillers_MWh": compressors.sum() / 1000,
        "free_cooling_fans_MWh": fans.sum() / 1000,
        "air_handler_fans_MWh": air_fans * hours / 1000,
        "pumps_MWh": pump_power(heat) * hours / 1000,
    }
    r["total_MWh"] = sum(r.values())
    r["cost_usd"] = r["total_MWh"] * 1000 * PRICE
    r["compressors_off_h"] = int((free >= heat).sum())
    r["partly_free_h"] = int(((free > 0) & (free < heat)).sum())
    r["compressors_off_below_F"] = fahrenheit(T_off)
    return r


# ---------------------------------------------------------------- figure

def draw(results, T_out):
    plt.rcParams.update({
        "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "font.size": 9,
        "axes.formatter.use_mathtext": True, "axes.unicode_minus": False, "axes.linewidth": 0.7,
        "xtick.direction": "in", "ytick.direction": "in", "patch.linewidth": 0.6, "hatch.linewidth": 0.5})
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.5, 2.7), width_ratios=[1, 1.12], layout="constrained")

    x, bottom = np.arange(4), np.zeros(4)
    for column, label, style in (
            ("chillers_MWh", "Chillers", dict(facecolor="0.35")),
            ("free_cooling_fans_MWh", "Free cooling fans", dict(facecolor="white", hatch="/////")),
            ("air_handler_fans_MWh", "Air handler fans", dict(facecolor="0.72")),
            ("pumps_MWh", "Pumps", dict(facecolor="white"))):
        height = results[column].to_numpy()
        a.bar(x, height, 0.6, bottom=bottom, edgecolor="black", label=label, **style)
        bottom += height
    for i in x:
        a.text(i, bottom[i] + 45, f"{bottom[i]:,.0f}", ha="center")
    a.set_xticks(x, [f"Case {i}" for i in results.index])
    a.tick_params(axis="x", length=0)
    a.set_ylim(0, 3800)
    a.set_yticks(range(0, 3001, 500), [f"{v:,}" for v in range(0, 3001, 500)])
    a.set_ylabel("Electricity (MWh per year)")
    a.legend(loc="upper center", ncol=2, fontsize=8.5, handlelength=1.2, columnspacing=0.8,
             fancybox=False, edgecolor="black", framealpha=1)
    a.set_title("(a)", fontsize=9)

    F = fahrenheit(T_out)
    one, both = results.compressors_off_below_F[3], results.compressors_off_below_F[4]
    warm = 82
    groups = [F[F <= one], F[(F > one) & (F <= both)], F[(F > both) & (F < warm)], F[F >= warm]]
    b.hist(groups, bins=np.arange(0, 103, 3), stacked=True, rwidth=1, edgecolor="black", linewidth=0.5,
           color=["0.35", "0.62", "0.85", "white"])
    for T, label, side, dx in ((one, "one chiller", "right", -1.5), (both, "both chillers", "left", 1.5)):
        b.plot([T, T], [0, 1100], color="black", lw=0.9, ls=(0, (4, 2.5)))
        b.text(T + dx, 1070, f"{label},\n${T:.0f}\\mathrm{{^\\circ F}}$", ha=side, va="top")
    b.set_xlim(0, 102)
    b.set_ylim(0, 1100)
    b.set_xlabel(r"Outdoor temperature ($\mathrm{^\circ F}$)")
    b.set_ylabel("Hours per year")
    b.set_title("(b)", fontsize=9)
    fig.savefig("figures/results.png", dpi=200)


# ---------------------------------------------------------------- main

if __name__ == "__main__":
    T_out = pd.read_csv("dulles_tmy3.csv").outdoor_C.to_numpy(float)

    error = cop(catalog.water_C, catalog.outdoor_C) / catalog.cop - 1
    print(f"Chiller model: {CHILLER[0]:.2f} of the ideal COP, within {100 * abs(error).max():.0f} % of the catalogs")

    heat, air, fans = hall(5)
    print(f"Cooling load   {heat:,.0f} kW = {heat / TON:.0f} tons, of which fans {fans:.0f} kW")
    print(f"Air flow       {air * CFM:,.0f} cfm")
    print(f"Water flow     {water_flow(heat) * GPM:.0f} gpm, pumps {pump_power(heat):.0f} kW")
    print(f"Hottest day    {(heat + pump_power(heat)) / TON:.0f} tons with the heat of the pumps")
    print(f"Buffer tank    {water_flow(heat) * 300 * 264.17:,.0f} gal for 5 minutes, plus a margin for mixing")

    results = pd.DataFrame({i: year(T_out, **case) for i, case in CASES.items()}).T.rename_axis("case")
    for column in ("compressors_off_h", "partly_free_h"):
        results[column] = results[column].astype(int)
    results.round(1).to_csv("results.csv")
    print()
    print(results[["chillers_MWh", "total_MWh", "cost_usd", "compressors_off_h"]].round(0).astype(int).to_string())
    print(f"\nCase 4 needs {100 * (1 - results.total_MWh[4] / results.total_MWh[1]):.0f} % less electricity than case 1.")
    draw(results, T_out)
