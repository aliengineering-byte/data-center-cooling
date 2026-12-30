"""Draws figures/cold_plate.png and figures/rack.png from the tables in results.

    python draw_figures.py          after run_cases.py and rack_flow_check.py
"""
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cold_plate_network import die_temperature, pressure_loss

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "font.size": 9,
    "axes.formatter.use_mathtext": True, "axes.unicode_minus": False, "axes.linewidth": 0.7,
    "axes.titlesize": 9, "lines.linewidth": 1.0, "legend.fancybox": False, "legend.edgecolor": "black",
    "legend.framealpha": 1, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True})
DEG = r"$\mathrm{^\circ C}$"


def cold_plate():
    table = pd.read_csv("results/cold_plate.csv")
    fig, (a, b, c) = plt.subplots(1, 3, figsize=(6.5, 2.3), layout="constrained")

    x = (np.arange(16) + 0.5) * 2.5                         # centers of the 16 x 16 cells of the die, mm
    lines = a.contour(x, x, die_temperature(20).T, levels=np.arange(60, 71, 2), colors="black", linewidths=0.8)
    a.clabel(lines, levels=[66, 70], fmt="%d", fontsize=8, manual=[(20, 36), (20, 12)])
    a.set(aspect="equal", xlim=(0, 40), ylim=(0, 40), xticks=range(0, 41, 10), yticks=range(0, 41, 10),
          xlabel="Along the flow (mm)", ylabel="Across (mm)", title="(a)")

    b.plot(table.flow_Lmin, table.openmodelica_K, color="black", label="OpenModelica")
    b.plot(table.flow_Lmin, table.python_K, "x", color="black", ms=5, label="Python")
    b.set(xlim=(0.5, 6.5), ylim=(26, 42), xticks=range(1, 7), xlabel="Coolant flow (L/min)",
          ylabel="Chip above inlet (K)", title="(b)")
    b.legend(fontsize=8.5, handlelength=1.4)

    flow = np.linspace(0.8, 6.2, 60)
    c.plot(flow, pressure_loss(flow / 60000) / 1000, color="black")
    c.set(xlim=(0.5, 6.5), ylim=(0, 40), xticks=range(1, 7), xlabel="Coolant flow (L/min)",
          ylabel="Pressure loss (kPa)", title="(c)")
    fig.savefig("figures/cold_plate.png", dpi=200)


def rack():
    modelica = pd.read_csv("results/manifold_flow.csv")
    check = pd.read_csv("results/pandapipes_flow.csv")
    failure = pd.read_csv("results/pump_failure.csv")
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.5, 2.5), layout="constrained")

    for D, style in ((20, (0, (1, 1.6))), (25, (0, (4, 2))), (32, (0, (6, 2, 1, 2))), (40, "-")):
        a.plot(modelica.server, modelica[f"{D}_mm"], color="black", ls=style, label=f"{D} mm")
        a.plot(check.server[::3], check[f"{D}_mm"][::3], "x", color="black", ms=4.5, mew=0.9)
    a.plot([], [], "x", color="black", ms=4.5, mew=0.9, label="pandapipes")
    a.set(xlim=(0.3, 16.7), ylim=(4.4, 7.8), xticks=range(1, 17, 3), xlabel="Server, counted from the pump end",
          ylabel="Flow of the server (L/min)", title="(a)")
    a.legend(ncol=2, fontsize=8.5, handlelength=1.9, columnspacing=0.9, loc="upper right")

    for name, label, x, y in (("1_s", "1 s", 2.42, 83.5), ("2_s", "2 s", 3.32, 89.0), ("3_s", "3 s", 4.22, 92.3),
                              ("4_s", "4 s", 5.1, 102.0)):
        b.plot(failure.time_s, failure[name], color="black")
        b.text(x, y, label, va="center")
    b.plot(failure.time_s, failure.no_backup, color="black", ls=(0, (4, 2)), lw=1.2)
    b.text(4.25, 107.2, "no backup", ha="right", va="center")
    b.axhline(95, color="black", lw=0.6, ls=(0, (1, 1.5)))
    b.text(-0.8, 95.6, f"limit 95 {DEG}", va="bottom")
    b.set(xlim=(-1, 8), ylim=(74, 110), xlabel="Time after the pump failure (s)", ylabel=f"Hottest chip ({DEG})",
          title="(b)")
    fig.savefig("figures/rack.png", dpi=200)


cold_plate()
rack()
