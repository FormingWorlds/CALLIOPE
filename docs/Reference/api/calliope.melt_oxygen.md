# `calliope.melt_oxygen`

This module gives the oxygen that S and N in the melt set free from the silicate, and the S and N contents above which a solve marks its melt. A solve reads the setting from `ddict['melt_oxygen']`. It can return contents above the limits: it then sets `melt_overfull` = 1 and logs a warning. [Oxygen from dissolved sulfur and nitrogen](../../Explanations/melt_oxygen.md) derives the numbers and names the papers.

| Constant&nbsp;or&nbsp;function | Value or inputs | Meaning |
|---|---|---|
| `MELT_OXYGEN` | `'none'`, `'sulfide'`, `'sulfide_nitride'` | settings, each with its oxygen \[kg/kg\] per S and per nitride N of the melt |
| `DEFAULT_MELT_OXYGEN` | `'sulfide_nitride'` | setting of a solve without the key |
| `O_PER_SULFIDE_S` | 0.49903 kg/kg | 1 O per S |
| `O_PER_NITRIDE_N` | 1.71332 kg/kg | 1.5 O per N |
| `O_SILICATE` | 0.4419 kg/kg | O of the peridotite KLB-1, the most that S and N can replace |
| `N_LIMIT_PPMW` | 95 000 ppmw | N content above which a melt is marked |
| `sulfur_limit` | temperature \[K\], pressure at the melt surface \[bar\], log10 of the oxygen fugacity in bar | S content above which a melt is marked \[ppmw\], above 0 and at most $10^6$; `ValueError` for an input that no melt has |
| `oxygen_per_kg` | setting | its 2 numbers of `MELT_OXYGEN`; `ValueError` for any other value |

`sulfur_limit` rests on runs at 1 bar to 2.5 GPa near the iron-wüstite buffer and 1 bar to 4 GPa below it. Its pressure terms stay constant above these pressures. The output `S_ppmw_limit` of a solve is this limit, or the S that replaces all O of the silicate beside the nitride where that is less.

::: calliope.melt_oxygen
    options:
      inherited_members: false
      show_source: true
