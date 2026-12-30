"""Virtual test bench for a liquid-cooled cold plate: data acquisition, PID control, alarms and logging.

The program has the structure of a LabVIEW test program: a device layer, an acquisition loop, a state
machine, a PID controller, alarms and a TDMS log file. The device layer is a simulation. For a real bench
only the class Bench has to be replaced, for example by calls to the nidaqmx package of NI.

python bench.py          valve step test, then the full test; writes valve_step.csv, test_run.csv, test_run.tdms
"""
import csv
import random
from collections import deque

RHO, CP = 1007.2, 3980.0             # 25 % propylene glycol in water
RATE = 10                            # samples per second
CHANNELS = ("time_s", "state", "flow_Lmin", "power_W", "T_in_C", "T_out_C", "T_lid_C", "T_chip_C",
            "dp_kPa", "valve")


class Bench:
    """Simulated hardware: heater chip on a cold plate, coolant tank, pump and chiller valve."""

    def __init__(self, seed=11, dt=0.01):
        rnd = self.rnd = random.Random(seed)
        self.dt = dt
        # calibration errors stay constant during a test
        self.bias = {k: rnd.uniform(-0.12, 0.12) for k in ("T_in", "T_out", "T_lid", "T_chip")}
        self.gain = {"flow": 1 + rnd.uniform(-0.006, 0.006), "power": 1 + rnd.uniform(-0.003, 0.003)}
        self.heater, self.pump, self.valve_cmd = 0.0, 0.0, 0.4
        self.flow, self.valve, self.speed = 0.0, 0.4, 0.0
        self.Td = self.Tl = self.Tb = 40.0
        self.Tf = [40.0] * 5
        self.tank = 40.0
        self.pipe = deque([(0.25e-3, 40.0)])          # coolant between tank and plate
        self.sensor = {"T_in": 40.0, "T_out": 40.0, "T_lid": 40.0, "T_chip": 40.0}
        self.pump_failed = False

    def write(self, heater, pump, valve):
        self.heater, self.pump, self.valve_cmd = heater, pump, min(1.0, max(0.0, valve))

    def _advance(self):
        dt = self.dt
        if self.pump_failed:
            self.flow -= self.flow**2 / max(self.pump, 1e-6) / 0.95 * dt      # run-down of the pump
        else:
            self.flow += (self.pump - self.flow) * dt / 0.5
        self.valve += (self.valve_cmd - self.valve) * dt / 2.0
        q = max(self.flow, 1e-3) / 60000
        self.pipe.appendleft((q * dt, self.tank))
        out = q * dt
        while out > 0:                                 # plug flow through the hose
            v, T_in = self.pipe[-1]
            if v > out:
                self.pipe[-1] = (v - out, T_in)
                out = 0
            else:
                self.pipe.pop()
                out -= v
        R_dl, R_lb, UA = 0.01586, 0.00708, 172.1       # K/W, K/W, W/K
        C_d, C_l, C_b, C_f = 2.05, 17.25, 34.5, 20.0   # J/K
        up, w = T_in, RHO * CP * q
        for i in range(5):
            self.Tf[i] = (C_f / 5 / dt * self.Tf[i] + w * up + UA / 5 * self.Tb) / (C_f / 5 / dt + w + UA / 5)
            up = self.Tf[i]
        self.Td = (C_d / dt * self.Td + self.heater + self.Tl / R_dl) / (C_d / dt + 1 / R_dl)
        self.Tl += dt / C_l * ((self.Td - self.Tl) / R_dl - (self.Tl - self.Tb) / R_lb - 0.15 * (self.Tl - 23))
        self.Tb += dt / C_b * ((self.Tl - self.Tb) / R_lb - UA * (self.Tb - sum(self.Tf) / 5))
        self.tank += dt / (RHO * CP * 4e-3) * (w * (up - self.tank) - 110 * self.valve * (self.tank - 18))
        for k, T, tau in (("T_in", T_in, 1.0), ("T_out", up, 1.0), ("T_lid", self.Tl, 0.3), ("T_chip", self.Td, 0.1)):
            self.sensor[k] += (T - self.sensor[k]) * dt / tau

    def read(self):
        """One sample of all channels, 1/RATE seconds after the last one."""
        for _ in range(round(1 / RATE / self.dt)):
            self._advance()
        g, q = self.rnd.gauss, self.flow / 60000
        x = {k + "_C": T + self.bias[k] + g(0, 0.05) for k, T in self.sensor.items()}
        x["flow_Lmin"] = self.flow * self.gain["flow"] * (1 + g(0, 0.004))
        x["power_W"] = self.heater * self.gain["power"] * (1 + g(0, 0.002))
        x["dp_kPa"] = (1.886e8 * q + 1.575e12 * q * q) / 1000 + g(0, 0.08)
        return x


class PID:
    """PI(D) controller of the chiller valve: a warmer coolant opens the valve."""

    def __init__(self, Kp, Ti, Td=0.0):
        self.Kp, self.Ti, self.Td, self.I, self.last = Kp, Ti, Td, 0.4, None

    def step(self, setpoint, value, dt):
        e = value - setpoint
        d = 0.0 if self.last is None else (value - self.last) / dt
        self.last = value
        u = self.Kp * (e + self.Td * d) + self.I
        if 0 < u < 1 or (u >= 1) == (e < 0):           # no integration while the valve is at its end
            self.I += self.Kp / self.Ti * e * dt
        return min(1.0, max(0.0, u))


def valve_step(bench):
    """Open-loop test: valve from 40 to 50 % at 3 L/min and 1 kW."""
    rows = []
    for n in range(4200 * RATE):
        t = n / RATE
        bench.write(1000.0, 3.0, 0.40 if t < 2400 else 0.50)
        x = bench.read()
        if t >= 2280 and n % 5 == 0:
            x.update(time_s=round(t - 2400, 2), state="VALVE_STEP", valve=0.40 if t < 2400 else 0.50)
            rows.append(x)
    return rows


def run_test(bench, pid, flows=(1.5, 2.0, 3.0, 4.0, 6.0), power=1000.0, setpoint=40.0):
    """The test program: a state machine that runs once per sample."""
    state, point, t, t_state, rows = "START", 0, 0.0, 0.0, []
    low_flow, window = 0, deque(maxlen=60 * RATE)
    heater, pump = 0.0, flows[0]
    while state != "DONE":
        x = bench.read()                                                      # acquisition
        t += 1 / RATE
        valve = pid.step(setpoint, x["T_in_C"], 1 / RATE)                     # control
        low_flow = low_flow + 1 if x["flow_Lmin"] < 0.7 * pump else 0         # alarms
        if state not in ("START", "ALARM") and (x["T_chip_C"] > 95 or (low_flow >= 3 and t - t_state > 5)
                                                or (low_flow >= 3 and state == "PUMP_LOSS")):
            state, t_state, heater = "ALARM", t, 0.0
        window.append((x["T_in_C"], x["T_chip_C"]))
        x.update(time_s=round(t, 2), state=state, valve=valve)                # logging
        rows.append(x)
        in_state = t - t_state
        new = state
        if state == "START" and in_state > 5 and low_flow == 0:
            new, heater = "SETTLE", power
        elif state == "SETTLE" and in_state > 60 and steady(window, setpoint):
            new = "RECORD"
        elif state == "RECORD" and in_state >= 60:
            point += 1
            if point < len(flows):
                new, pump = "SETTLE", flows[point]
            else:
                new, heater, pump = "ZERO", 0.0, 3.0
        elif state == "ZERO" and in_state > 120 and steady(window):
            new, heater = "POWER_STEP", power
        elif state == "POWER_STEP" and in_state >= 240:
            new, bench.pump_failed = "PUMP_LOSS", True
        elif state == "ALARM" and in_state >= 30:
            new = "DONE"
        if state in ("SETTLE", "ZERO") and in_state > 1800:                   # not steady after 30 min
            new, heater = "ALARM", 0.0
        if new != state:
            state, t_state = new, t
        bench.write(heater, pump, valve)                                      # outputs
    return rows


def steady(window, setpoint=None):
    """True when the last minute shows no drift and the inlet is at its set point (if one is given)."""
    n = window.maxlen // 2
    if len(window) < window.maxlen:
        return False
    w = list(window)
    mean = lambda part, k: sum(p[k] for p in part) / len(part)
    drift = max(abs(mean(w[n:], k) - mean(w[:n], k)) for k in (0, 1))
    return drift < 0.05 and (setpoint is None or abs(mean(w, 0) - setpoint) < 0.1)


def save_csv(rows, name):
    with open(name, "w", newline="") as f:
        out = csv.writer(f)
        out.writerow(CHANNELS)
        for r in rows:
            out.writerow([r[c] if c == "state" else round(r[c], 4) for c in CHANNELS])


def save_tdms(rows, name):
    """TDMS is the log format of LabVIEW; the file opens in LabVIEW, DIAdem and MATLAB."""
    import numpy as np
    from nptdms import ChannelObject, RootObject, TdmsWriter
    with TdmsWriter(name) as w:
        w.write_segment([RootObject({"test": "cold plate, simulated bench", "rate_Hz": RATE})] + [
            ChannelObject("bench", c, [r[c] for r in rows] if c == "state" else np.array([r[c] for r in rows]))
            for c in CHANNELS])


if __name__ == "__main__":
    save_csv(valve_step(Bench(seed=11)), "valve_step.csv")
    # gains from tune_pid.m
    rows = run_test(Bench(seed=11), PID(Kp=0.30, Ti=92.0))
    save_csv(rows, "test_run.csv")
    save_tdms(rows, "test_run.tdms")
    print(len(rows), "samples,", rows[-1]["time_s"], "s")
