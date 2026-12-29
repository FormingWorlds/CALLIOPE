# The IW buffer at depth

The iron-wüstite (IW) buffer of Hirschmann (2021)[^cite-hirschmann2021] is calibrated to 100 GPa. This tutorial evaluates the buffer along a deep mantle profile with `sastre27`, which extends it above 100 GPa, reads the flags of the values, and shows why a solve with `sastre27` gives the same result as a solve with `hirschmann`. The [explanation](../Explanations/oxygen_fugacity.md#the-iw-buffer-above-100-gpa-sastre27) gives the method.

By the end of it you will:

- have evaluated `sastre27` and `hirschmann` on a profile of pressure and temperature;
- know how to read the flags of a value with `sastre27_flags`;
- know when the choice of the two buffers changes a result.

## Step 1: the buffer along a profile

`OxygenFugacity.sastre27` takes the temperature in K and the pressure in bar, as `OxygenFugacity.hirschmann` does. The profile below runs from 50 GPa to the base of the magma ocean of an 8.6 Earth-mass planet.

```python
import numpy as np

from calliope.oxygen_fugacity import OxygenFugacity

of = OxygenFugacity('sastre27')
P_gpa = np.array([50.0, 100.0, 136.0, 330.0, 1230.0])
T = np.array([3500.0, 4200.0, 5000.0, 6500.0, 8428.0])  # a hot super-Earth mantle profile
deep = of.sastre27(T, P_gpa * 1e4)  # P in bar, as for hirschmann
poly = of.hirschmann(T, P_gpa * 1e4)
for p, t, d, h in zip(P_gpa, T, deep, poly):
    print(f'{p:7.0f} GPa {t:6.0f} K  sastre27 {d:8.2f}  hirschmann {h:10.2f}')
```

The first value with a flag logs one warning per process, then the values follow:

```text
sastre27 IW buffer used outside its well-constrained range (flag bits [1, 2, 4, 8, 16]); see calliope.iw_pressure.sastre27_flags
     50 GPa   3500 K  sastre27     5.98  hirschmann       5.98
    100 GPa   4200 K  sastre27    11.44  hirschmann      10.97
    136 GPa   5000 K  sastre27    13.78  hirschmann      12.38
    330 GPa   6500 K  sastre27    22.15  hirschmann     -64.70
   1230 GPa   8428 K  sastre27    37.85  hirschmann  -14455.09
```

At 50 GPa the two buffers are equal, because 50 GPa is below the anchor pressure, above which `sastre27` adds its volume term. The anchor is 100 GPa up to 3000 K and 66.509 GPa from 3200 K. Between 3000 and 3200 K the code blends the results of the 2 anchors. So at 100 and 136 GPa `sastre27` already adds the volume term and differs from `hirschmann` by about 0.5 and 1.4 dex. At 330 and 1230 GPa the Hirschmann polynomial falls to unphysical values, while `sastre27` keeps rising with pressure.

## Step 2: the flags

```python
from calliope.iw_pressure import sastre27_flags

for p, t, f in zip(P_gpa, T, sastre27_flags(T, P_gpa)):
    print(f'{p:7.0f} GPa {t:6.0f} K  flags {int(f):3d}  bits {[b for b in (1, 2, 4, 8, 16, 32, 64) if f & b]}')
```

```text
     50 GPa   3500 K  flags   1  bits [1]
    100 GPa   4200 K  flags   1  bits [1]
    136 GPa   5000 K  flags   1  bits [1]
    330 GPa   6500 K  flags   7  bits [1, 2, 4]
   1230 GPa   8428 K  flags  31  bits [1, 2, 4, 8, 16]
```

Bit 1 marks a temperature outside the calibration of the Hirschmann fit (1000 to 3000 K), bit 2 the depths above 136 GPa, where no melt data constrain $\Delta\mathrm{IW}$, bit 4 the depths above 288 GPa, where Fe$_2$O is stable, bit 8 the FeO volume above the database of Komabayashi (2014)[^cite-komabayashi2014], and bit 16 a B1 FeO volume where B8 or B2 FeO is stable. At 330 GPa and 6500 K the term uses the volumes of liquid iron and liquid FeO, so bit 16 is clear there. The [explanation](../Explanations/oxygen_fugacity.md#limits-and-flags) lists all 7 bits. A profile that you show in a figure should mark or leave out the flagged depths that matter for its claim.

## Step 3: why a solve gives the same result

A solve uses the buffer at the 1 bar reference only, where `sastre27` is `hirschmann`. A call of the object itself takes the temperature in K and the shift $\Delta\mathrm{IW}$, here 2000 K and +1.5, and evaluates the buffer at 1 bar:

```python
print(OxygenFugacity('sastre27')(2000.0, 1.5) == OxygenFugacity('hirschmann')(2000.0, 1.5))
```

```text
True
```

The 2 buffers are bit-for-bit equal there, and `tests/test_iw_pressure_solve.py` runs a solve with each name. So `fO2_model='sastre27'` gives the same partial pressures as the default. The two differ only when you ask for the buffer at depth, for example for a $\Delta\mathrm{IW}$ profile through the mantle.

[^cite-hirschmann2021]: M. M. Hirschmann, *[Iron-wüstite revisited: a revised calibration accounting for variable stoichiometry and the effects of pressure](https://doi.org/10.1016/j.gca.2021.08.039)*, Geochimica et Cosmochimica Acta, 313, 74-84, 2021. [SciX](https://scixplorer.org/abs/2021GeCoA.313...74H/abstract).
[^cite-komabayashi2014]: T. Komabayashi, *[Thermodynamics of melting relations in the system Fe-FeO at high pressure: Implications for oxygen in the Earth's core](https://doi.org/10.1002/2014JB010980)*, Journal of Geophysical Research: Solid Earth, 119, 4164-4177, 2014. [SciX](https://scixplorer.org/abs/2014JGRB..119.4164K/abstract).
