# `calliope.melt_oxygen`

[Oxygen from dissolved sulfur and nitrogen](../../Explanations/melt_oxygen.md) derives the numbers and gives their limits. A solve reads the setting from `ddict['melt_oxygen']`.

| Name | Value or inputs | Meaning |
|---|---|---|
| `MELT_OXYGEN` | `'none'`, `'sulfide'`, `'sulfide_nitride'` | settings, each with its oxygen \[kg/kg\] per S and per nitride N of the melt |
| `DEFAULT_MELT_OXYGEN` | `'sulfide_nitride'` | setting of a solve without the key |
| `O_PER_SULFIDE_S` | 0.49903 kg/kg | 1 O per S |
| `O_PER_NITRIDE_N` | 1.71332 kg/kg | 1.5 O per N |
| `N_LIMIT_PPMW` | 95 000 ppmw | largest N content of a melt |
| `sulfur_limit` | temperature \[K\], pressure at the melt surface \[bar\], log10 of the oxygen fugacity in bar | largest S content of a melt \[ppmw\], above 0 and at most $10^6$ |
| `oxygen_per_kg` | setting | its 2 numbers of `MELT_OXYGEN`; `ValueError` for any other value |

`sulfur_limit` rests on runs at 1 bar to 2.5 GPa near the iron-wüstite buffer and 1 bar to 4 GPa below it. Its pressure terms stay constant above these pressures.

::: calliope.melt_oxygen
    options:
      inherited_members: false
      show_source: true
