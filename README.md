# Data center cooling

Three models of data center cooling, from the building down to the chip. Every folder has the code, the results and a short report.

| Folder | Subject | Tools |
|---|---|---|
| [data-hall-plant](data-hall-plant) | Cooling plant of a 1 MW data hall in Northern Virginia: sizing, then every hour of a typical year | Python, EnergyPlus |
| [rack-cooling-loop](rack-cooling-loop) | Liquid-cooled rack with 64 chips of 1 kW: chip temperature, flow of each server, failure of the pump | Modelica (OpenModelica), Python, pandapipes |
| [cold-plate-test-bench](cold-plate-test-bench) | Test of a cold plate on a simulated bench: test program, temperature control, data analysis | Python, MATLAB, Simulink |

**Data hall.** With water at 66 °F instead of 45 °F, free cooling and the standby units in operation, the cooling needs 62 % less electricity, and the compressors are off for more than half of the year.

![Electricity for cooling in four cases, and hours of the year by outdoor temperature](data-hall-plant/figures/results.png)

**Rack.** With coolant at 40 °C the hottest chip is at 77 °C. If the pump fails, the chip passes 95 °C after a little more than 3 seconds, so the backup pump has to start within 2.7 seconds.

![Flow of each server for four manifold diameters, and hottest chip after a pump failure](rack-cooling-loop/figures/rack.png)

**Test bench.** The thermal resistance of the cold plate is found within about 1 %, and the test gives back the resistance of the grease layer that was set in the simulation.

![Temperatures, flow and valve during the test](cold-plate-test-bench/figures/test_run.png)

## Running the code

```
pip install -r requirements.txt
cd data-hall-plant
python data_hall.py
```

The rack model also needs [OpenModelica](https://openmodelica.org), and the analysis of the test needs MATLAB with Simulink. The details are in each folder.

Everything here is simulation with published or typical data. No hardware was used, and none of it is the design of a real product.

Ali Tavakoli, December 2026
