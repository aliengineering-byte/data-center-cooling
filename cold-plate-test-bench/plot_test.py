"""Draws figures/test_run.png from the log of the test, test_run.csv.

    python plot_test.py
"""
import matplotlib.pyplot as plt
import pandas as pd

plt.rcParams.update({
    "font.family": "serif", "font.serif": ["cmr10"], "mathtext.fontset": "cm", "font.size": 9,
    "axes.formatter.use_mathtext": True, "axes.unicode_minus": False, "axes.linewidth": 0.7,
    "lines.linewidth": 0.9, "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True,
    "ytick.right": True})

log = pd.read_csv("test_run.csv")
minutes = log.time_s / 60

fig, (a, b, c) = plt.subplots(3, 1, figsize=(6.5, 3.0), sharex=True, height_ratios=[1.5, 1, 1],
                              layout="constrained")
a.plot(minutes, log.T_chip_C, color="black")
a.plot(minutes, log.T_in_C, color="0.55")
a.set(ylim=(30, 99), yticks=[40, 60, 80])
a.set_ylabel("Temperature\n" + r"($\mathrm{^\circ C}$)", linespacing=1.5)
a.text(6.2, 66, "chip", ha="center", va="top")
a.text(8.6, 43, "coolant inlet", ha="center")
b.plot(minutes, log.flow_Lmin, color="black")
b.set(ylim=(0, 7), yticks=[0, 3, 6], ylabel="Flow\n(L/min)")
c.plot(minutes, 100 * log.valve, color="black")
c.set(ylim=(-5, 70), yticks=[0, 25, 50], ylabel="Valve\n(%)", xlim=(0, 17.3), xticks=range(0, 18, 2),
      xlabel="Time (min)")

# the parts of the test that are recorded
recording = log.state == "RECORD"
for _, part in log[recording].groupby((recording != recording.shift()).cumsum()):
    for axis in (a, b, c):
        axis.axvspan(part.time_s.iloc[0] / 60, part.time_s.iloc[-1] / 60, color="0.9", lw=0, zorder=0)

a.text(5.2, 88.5, "five flows (shaded: recorded)", ha="center", va="center")
a.text(11.6, 88.5, "heater off", ha="center", va="center")
a.text(13.9, 88.5, "power step", ha="center", va="center")
failure = log.time_s[log.state == "PUMP_LOSS"].iloc[0] / 60
a.annotate("pump fails", xy=(failure, 73), xytext=(17.1, 88.5), ha="right", va="center",
           arrowprops=dict(arrowstyle="-", lw=0.5, relpos=(0.78, 0)))
fig.savefig("figures/test_run.png", dpi=200)
