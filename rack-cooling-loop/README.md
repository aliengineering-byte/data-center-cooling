# Cooling loop of a liquid-cooled server rack

A rack with 16 servers and 64 chips of 1 kW, modeled at two levels: one chip on its cold plate as a network of nodes and conductors, and the complete loop with pumps, manifolds, hoses, cold plates and heat exchanger as a one-dimensional flow model. The [report](report.pdf) has three pages.

![The two models](figures/models.png)

These are the methods of Thermal Desktop and GT-SUITE. Neither program was used here: both models are written in Modelica and run in OpenModelica, which is free.

## Results

- With coolant at 40 °C the hottest chip is at 77 °C. About half of the temperature rise is inside the package, so more flow helps little.
- A manifold of 40 mm keeps the flow of all servers within 2.5 %. With 20 mm the first server gets 6.7 L/min and the last one 4.7 L/min.
- If the pump fails and nothing else happens, the hottest chip passes 95 °C after a little more than 3 seconds. A backup pump has to start within 2.7 seconds.

![Temperature of the die, chip temperature and pressure loss against the flow](figures/cold_plate.png)

![Flow of each server, and hottest chip after a pump failure](figures/rack.png)

## Running it

`RackCooling.mo` opens in OMEdit. Choose `Rack`, `PumpTrip`, `LoadStep` or `ColdPlateNodes` and press Simulate.

All cases of the report, with `omc` on the PATH and the Modelica Standard Library 4.0.0 installed:

```
python run_cases.py            # all OpenModelica cases, about one minute, tables in results
python rack_flow_check.py      # flow of the servers in pandapipes
python pump_failure_check.py   # pump failure with the full node network
python draw_figures.py         # figures
```

`python cold_plate_network.py` solves the node network of the chip without OpenModelica.

## Checks

- The node network was solved again with a separate solver in Python. The chip temperature agrees within 0.001 K.
- The piping was solved again in pandapipes. The flow of every server agrees within 0.2 %.
- In the loop each chip has only three nodes. With the full network of 364 nodes the chip passes 95 °C after 3.2 instead of 3.4 seconds.

## Limits

The data are typical values, not those of a product. The heat is spread evenly over the die, boiling and throttling of the chips are left out, and the inertia of the coolant is neglected. The interface layers and the run-down of the pump are assumed, and they matter most.
