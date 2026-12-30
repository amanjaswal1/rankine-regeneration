# Rankine Cycle: How Many Feedwater Heaters, and Where?

Steam plants bleed turbine steam to preheat the boiler feedwater. This repo solves the cycle for any number of heaters and finds the best extraction points numerically, then compares them with the textbook rule of equal temperature rise per heater.

> [!CAUTION]
> **XSteam is required and is not included.** This code will not run without it. Download [X Steam by Magnus Holmgren](https://www.mathworks.com/matlabcentral/fileexchange/9817-x-steam-thermodynamic-properties-of-water-and-steam) (free, MATLAB File Exchange) and put `XSteam.m` in this folder.

![Efficiency vs heaters](figures/fig1_efficiency_vs_heaters.png)

## Idea

Once the extraction pressures are fixed, every enthalpy is known. The heater energy balances are then **linear** in the bled steam fractions $y$:

$$
A\,y = b
$$

One backslash solves the plant, however many heaters it has. `fminsearch` then searches over the extraction temperatures.

## Results (160 bar / 540 °C, 0.10 bar condenser)

| Heaters | Equal-rise rule | Optimised | Gain from the last heater |
|---|---|---|---|
| 0 | 37.08 % | 37.08 % | – |
| 1 | 40.18 % | 40.18 % | 3.11 points |
| 2 | 40.91 % | 41.14 % | 0.95 |
| 3 | 41.69 % | 41.86 % | 0.72 |
| 5 | 42.47 % | 42.60 % | 0.34 |
| 8 | 43.08 % | 43.17 % | 0.14 |

- **Returns shrink fast.** Five heaters cut fuel per MWh by 13 %. The eighth heater adds only 0.14 points.
- **The textbook rule is good, not optimal.** From two heaters up, it gives away 0.09 to 0.22 points.

![Five-heater cycle](figures/fig3_five_heater_cycle.png)

## Run it

MATLAB R2019b or newer, no toolboxes. Add `XSteam.m` first (see the note at the top).

```matlab
plant = rankine_cycle();                        % default plant data
c = place_heaters(plant, 5, 'equal');           % textbook rule
[c, T] = place_heaters(plant, 5, 'optimal');    % numerical optimum
c.eta, T
make_figures                                    % every figure and number above (~2 min)
run_tests                                       % 4 checks
```

| File | What it does |
|---|---|
| `make_figures.m` | Plot code: recreates every image in `figures/` |
| `run_tests.m` | Checks the code against known answers |
| `rankine_cycle.m` | Solves the cycle: heater balances, work, heat, efficiency |
| `place_heaters.m` | Equal-rise rule, numerical optimum, or your own temperatures |

**Checked against:** two textbook cycles (26.0 % and 46.3 %) and the first law, which closes to round-off.

**Limits:** ideal heaters (no terminal temperature difference or pressure drops), no reheat, no cost model.

## Credit

Water and steam properties (IAPWS-IF97) come from [X Steam](https://www.mathworks.com/matlabcentral/fileexchange/9817-x-steam-thermodynamic-properties-of-water-and-steam) by Magnus Holmgren. The rest is a personal project, rewritten to log my code in a cleaner form.
