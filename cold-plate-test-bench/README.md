# Virtual test bench for a cold plate

A test program for a cold plate with a 1 kW chip, run on a simulated bench. It reads the sensors, holds the coolant at 40 °C, steps through five flows, watches the limits and writes a log. The controller is tuned in MATLAB and checked in Simulink, and MATLAB evaluates the test. The [report](report.pdf) has two pages.

No hardware was used. The bench is a simulation of the chip, the cold plate, a coolant tank, a hose and a chiller valve. Every sensor has noise and a calibration error that the analysis does not know.

![Structure of the test program](figures/program.png)

The program is in Python and has the structure of a LabVIEW program. The names in italics are the LabVIEW functions for the same step. LabVIEW itself was not used, but the log is also saved as TDMS, which LabVIEW opens. For a real bench only the class `Bench` has to be replaced.

![Temperatures, flow and valve during the test](figures/test_run.png)

## Results

- The valve step gives a gain of -45 K per unit of valve, a time constant of 309 s and a dead time of 7.6 s. With the SIMC rule the PI controller gets Kp = 0.30 1/K and Ti = 92 s.
- Thermal resistance from chip to coolant inlet: R = 0.0284 + 0.0110/Q in K/W, with Q in L/min, within about 1 %.
- Grease layer: 10.6 ± 1.6 mm²K/W. The value set in the simulation was 11.3.
- When the pump fails, the flow alarm switches the heater off after 0.5 s and the chip stays below 73 °C.

![Thermal resistance, power step and control loop](figures/matlab_results.png)

(a) Thermal resistance at five flows. (b) Power step. (c) Simulink: set point from 40 to 42 °C, then the heater at half power after 15 minutes.

## Running it

Python runs the test and writes the logs:

```
python bench.py        # valve_step.csv, test_run.csv, test_run.tdms
python plot_test.py    # figures/test_run.png
```

MATLAB (R2024a, with Simulink for the second step), with this folder as the current folder:

```
tune_pid               % fits the valve step and sets the gains
build_coolant_pid      % builds and runs the Simulink model coolant_pid.slx
simulate_loop          % the same loop without Simulink, as a check
analyze_test           % thermal resistance, uncertainty, power step, pump failure
```

## Limits

On a real bench the thermocouples have to be calibrated first, because the uncertainty comes almost only from them, and the gains have to be found again from a valve step.
