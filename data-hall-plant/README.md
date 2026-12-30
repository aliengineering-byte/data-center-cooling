# Cooling plant of a 1 MW data hall

An air-cooled hall with 1,000 kW of servers near Washington Dulles Airport. The plant is sized first. Then it runs through the 8,760 hours of a typical year, to see how much electricity warmer water and free cooling save. The [report](report.pdf) has three pages.

![Schematic of the plant](figures/plant.png)

The cooling load is 304 tons. The plant has six air handlers (one on standby), a 500 gpm loop with 30 % glycol, two air-cooled chillers of 354 tons with free cooling coils (one on standby) and a buffer tank of 2,800 gal.

| Case | Water | Free cooling | Chillers | Air handlers | Electricity (MWh/year) | Compressors off (h/year) |
|---|---|---|---|---|---|---|
| 1 | 45 °F | no | 1 | 5 | 2,418 | 0 |
| 2 | 66 °F | no | 1 | 5 | 2,088 | 0 |
| 3 | 66 °F | yes | 1 | 5 | 1,152 | 3,381 |
| 4 | 66 °F | yes | 2 | 6 | 915 | 4,892 |

![Electricity in the four cases, and hours of the year by outdoor temperature](figures/results.png)

## Running it

```
python data_hall.py          # sizes, results.csv, figures/results.png
python energyplus_check.py   # the same four cases in EnergyPlus, results_energyplus.csv
```

## How it works

- **Chiller.** The efficiency is a fixed share of the ideal (Carnot) efficiency between the water and the outdoor air. It is fitted to 64 catalog points and stays within 9 % of them.
- **Free cooling.** The coil is calculated with the effectiveness-NTU method. One point of the data sheet sets its size.
- **Fans.** On cold days the fans of the chillers slow down. Six air handlers at a lower speed need 31 % less power than five.

## Check with EnergyPlus

The folder `energyplus` has the input files of the four cases. The electricity of the chillers agrees within 3.2 % and the hours without compressors within 2 %.

| Case | Chillers, Python (MWh) | Chillers, EnergyPlus (MWh) | Compressors off, Python (h) | Compressors off, EnergyPlus (h) |
|---|---|---|---|---|
| 1 | 1,948 | 1,950 | 0 | 0 |
| 2 | 1,613 | 1,616 | 0 | 0 |
| 3 | 554 | 566 | 3,381 | 3,315 |
| 4 | 403 | 417 | 4,892 | 4,804 |

For this comparison the Python model uses the same assumptions as the EnergyPlus model: the heat of the pumps goes into the water, and the air in front of the condenser is not warmed by the free cooling coil.

## Data

- `dulles_tmy3.csv`: outdoor temperature from the TMY3 weather file of Dulles (NREL).
- `chiller_catalog.csv`: York YLAA0175HE and Trane CGAM130 from the EnergyPlus data set `AirCooledChiller.idf`, and Vertiv Liebert AFC from the data sheets.

## Limits

This is a preliminary design. The server load is constant, the air flow through the chillers is an assumption, and humidity control and the cost of the equipment are not included.
