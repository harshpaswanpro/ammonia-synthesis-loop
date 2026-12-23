# Ammonia Synthesis Loop Model

`Python · NumPy · SciPy · reaction equilibrium · mass balance`

Only part of the gas turns into ammonia on each pass, so the rest is recycled. **How do pressure, temperature and purge change output, recycle flow and inert build-up?**

![Demo](assets/demo.gif)

*The loop filling from empty. Ammonia output settles quickly, but inert gas takes over a hundred passes to level off.*

> Results come from a mathematical model, not from a real plant.

## What I found

- At 200 bar and 450 °C the loop makes **189.1 t/day** from 1,000 kmol/h of feed, with 294.5 kWh of compression per tonne.
- Each pass converts 31.6% of the nitrogen. **Recycling raises that to 93.9% overall.**
- Cooler is better for equilibrium: 43.5% per pass at 400 °C against 21.7% at 500 °C.
- **Purge is a trade-off.** Cutting it from 10% to 1% adds 29.8 t/day, but inerts in the converter rise from 3.8% to 21.8%.

## Results

### Is the chemistry right?

![Is the chemistry right?](assets/1_equilibrium_check.png)

The equilibrium constant is compared with a published table. The largest gap is 7.0% between 400 and 600 °C, where plants operate, and 13.0% at 300 °C.

### Pressure and temperature

![Pressure and temperature](assets/2_conversion_map.png)

56 converged loops. High pressure and low temperature help, as Le Chatelier's principle says. Real catalysts are too slow at the cool end, which is why plants run hotter.

### How much to purge

![How much to purge](assets/3_purge_tradeoff.png)

Below about 2% purge, inerts and recycle flow climb steeply for little extra ammonia.

## How it works

1. **Mix** fresh feed (3:1 hydrogen to nitrogen, 1% argon) with recycled gas.
2. **React.** Solve for the amount of ammonia at equilibrium, using the Gillespie-Beattie constant and Dyson-Simon fugacity coefficients. A 25 °C approach allows for not quite reaching equilibrium.
3. **Cool and separate** liquid ammonia at -10 °C.
4. **Purge** a little gas to remove argon, then recycle the rest.
5. **Repeat** until the recycle stream stops changing (378 passes for the base case).

## Run it

Needs Python 3.11 or newer. It takes about a minute.

```bash
pip install -r requirements.txt
python run.py            # rebuilds every chart and result
python test_project.py   # runs the checks
```

## Checks

- The equilibrium constant is within 6% of published values at 400, 450 and 500 °C
- Hydrogen and nitrogen atoms are conserved
- Pressure and temperature trends obey Le Chatelier's principle
- The whole-loop mass balance closes
- Less purge means more inerts

## Limits and assumptions

- This is an equilibrium model with no catalyst kinetics, so 31.6% per pass is an upper estimate. The published figure for real plants is about 15%.
- Ammonia left in the gas is taken as twice the Raoult's law value, an assumption for high pressure. It gives 2.9%, inside the 2 to 5% range published for real plants.
- Gas dissolved in the liquid ammonia, heat integration and refrigeration power are left out.
- Published values are from Wikipedia, [Haber process](https://en.wikipedia.org/wiki/Haber_process).

## Files

| File | What it holds |
|---|---|
| `run.py` | Data, analysis and charts |
| `style.py` | Chart style |
| `test_project.py` | Automated checks |
| `assets/` | Charts and demo |
| `results/` | Tables and `metrics.json`, the source of every number above |
