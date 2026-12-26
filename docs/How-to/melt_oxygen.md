# Run a planet with much sulfur or nitrogen

This page is for a planet with more than about 100 ppmw of S or N per mass of the mantle. It is also for a start more than 3 log units below the iron-wüstite buffer. For such planets, the oxygen that S and N set free from the melt changes the result. The [explanation](../Explanations/melt_oxygen.md) gives the reasons, the [tutorial](../Tutorials/melt_oxygen.md) a planet to run.

## 1. Take the oxygen budget from the same setting

The key `melt_oxygen` of `ddict` is `'sulfide_nitride'` by default. Use 1 setting for all solves of a planet. The oxygen budget means something else with each setting, so a budget from a solve with `'none'` gives a wrong oxygen fugacity with `'sulfide_nitride'`.

```python
start = equilibrium_atmosphere(budget, molten)
later = equilibrium_atmosphere_authoritative_O(
    budget | {'O': start['O_kg_total']},
    cooler,
    fO2_hint=molten['fO2_shift_IW'],
)
```

Take the budget from `O_kg_total`. The sum of `O_kg_atm` and `O_kg_liquid` is the oxygen of the volatiles, and it changes while the planet freezes.

If you have an oxygen mass of your own, ask what it counts. If it is the oxygen of gas and dissolved volatiles, subtract the oxygen from the silicate at that state:

```python
from calliope.melt_oxygen import oxygen_per_kg

per_s, per_n = oxygen_per_kg('sulfide_nitride')  # the setting of your solve
o_budget = o_volatiles - per_s * s_melt_kg - per_n * n_nitride_kg
```

All masses are in kg. Count only the nitrogen that is nitride, the output `N_kg_nitride`.

## 2. Accept a budget of 0 or below

A planet with little H and C can have a negative oxygen budget. Pass it as it is, and do not set it to 0. CALLIOPE raises a `ValueError` only below the [lowest possible value of your setting](../Explanations/melt_oxygen.md#budget), with a margin of `rtol` of that value or 10 kg. With `'none'` and without melt the lowest value is 0 and has no margin.

A budget above the lowest one can still have no state. The solve then ends with a `RuntimeError` that names the nearest offset. A negative budget has none once the melt is gone, because a gas cannot hold less than no oxygen. In a real planet, iron of the silicate would give the missing oxygen. End the run while some melt is left, or model the iron.

## 3. Read the marks

| Output | Meaning | What to do |
|---|---|---|
| `melt_overfull` = 1 | the melt holds more S or N than it can | use the offset with care; do not use the split of that element between gas and mantle |
| `S_ppmw_melt` > `S_ppmw_limit` | sulfur is the reason | in a real planet a sulfide liquid would hold the rest |
| `N_ppmw_melt` > `N_ppmw_limit` | nitrogen is the reason | in a real planet a nitride would hold the rest |
| `melt_overfull` = 0 with 3.6 wt% of N or more | a nitride can form here too | treat the split of N as uncertain |

The log has 1 warning per element and Python process, so check the outputs and not the log when you run many planets.

## 4. Compare the settings

To see how much a result depends on this oxygen, repeat the run with `'none'`, with the budget of a start with `'none'`. A small difference means that the oxygen from the silicate does not matter for this planet. `'sulfide'` leaves out nitrogen only.

## See also

- [Configuration](configuration.md#optional-oxygen-from-the-silicate): the key and the outputs.
- [Authoritative-oxygen mode](authoritative_oxygen.md): the solve with an oxygen budget.
