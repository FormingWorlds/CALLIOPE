# `calliope.solve`

The [mass-balance page](../../Explanations/mass_balance.md) and the [authoritative-oxygen page](../../Explanations/authoritative_oxygen.md) explain what these functions compute. This page lists the steps and limits of the 2 searches that give a cold start, then the functions.

## Start in ln(p) { #start-in-ln-p }

`_log_pressure_start` solves $\ln(M_e(\mathbf{p}) / m_e^\mathrm{target}) = 0$ for $\ln p_i$ with the MINPACK routine `hybr`.

The unknowns are the pressures of the elements with a budget; the other primaries are 0. Each draw gives up to 3 solves with the real solubility laws. They start from the root with the CO$_2$, CO and CH$_4$ laws held at their maxima, from the root without C in the melt, and from the draw. A root from the held laws ends the search. After a root from another start, the rest of the draws are solved with the real laws only, and the root of lowest total pressure is the start of the solve. [Which state CALLIOPE returns](../../Explanations/mass_balance.md#which-state) explains this order.

| Item | Value | Constant |
|---|---|---|
| Draw of H$_2$O, CO$_2$, N$_2$ and the noble gases | log-uniform, $10^{-12}$ bar to `p_guess_max` ($10^5$ bar) | `P_GUESS_MIN_BAR`, `P_GUESS_MAX_BAR` |
| Draw of S$_2$ | the same width in $\ln p$; its top is the pressure of S$_2$ in equilibrium with `p_guess_max` of SO$_2$ where that is lower | |
| Generator of the draws | its own, seed 0 | `LOG_START_SEED` |
| Largest number of draws | 20 | `LOG_START_DRAWS` |
| Largest number of residual calls per solve | 600 | `LOG_START_MAXFEV` |
| A solve gives a root if every $\lvert\ln(M_e / m_e^\mathrm{target})\rvert$ is at most | $10^{-8}$, or `rtol` if that is smaller | `LOG_START_TOL` |
| Without a root, the best solve is the start if it is at most | $10^{-2}$ | `LOG_START_MAX` |

The top of the S$_2$ draw matters for an oxygen-rich gas, where nearly all S sits in SO$_2$: at IW+18 and 1500 K on the default buffer, $10^5$ bar of SO$_2$ is in equilibrium with $5 \times 10^{-21}$ bar of S$_2$.

## Search of the buffer offset { #search-of-the-buffer-offset }

`_warm_start_authoritative_O` finds the $\Delta\mathrm{IW}$ at which the buffered solve holds the O budget. $M_\mathrm{O}$ is the O of gas and melt, $M_\mathrm{O}^\mathrm{target}$ the budget and $M_\mathrm{O}^\mathrm{sil}$ the [O from the silicate](../../Explanations/melt_oxygen.md), all in kg. The search compares 2 masses that are never below 0:

$$
M_\mathrm{held} = M_\mathrm{O} + \max(-M_\mathrm{O}^\mathrm{target}, 0),
\qquad
M_\mathrm{due} = M_\mathrm{O}^\mathrm{sil} + \max(M_\mathrm{O}^\mathrm{target}, 0).
$$

Its root is $g = \ln(M_\mathrm{held} / M_\mathrm{due}) = 0$. Where $M_\mathrm{due}$ is 0, $g$ is $+\infty$. The buffered solves use `fsolve` only and at most 200 attempts each (`WARM_START_NGUESS`).

A buffered solve counts as failed if it stops with a runtime, arithmetic or value error, does not close every element, holds no O, or gives a value that is not finite. No $\Delta\mathrm{IW}$ is solved twice in a search.

1. **Start.** `fO2_hint`, clipped to $[-6, +8]$ and to the upper end of the [range of $\Delta\mathrm{IW}$](../../Explanations/authoritative_oxygen.md#range-of-iw). While the buffered solve fails, the search takes the next nearest value of this window, 2 dex apart (`WARM_START_STEP_DEX`), on both sides of the hint.
2. **Walk.** Steps of 2 dex inside the range until $g$ changes sign: up if $g < 0$ at the start and down if $g > 0$, then to the other side. If the buffered solve at a new point fails, the search solves at the midpoint between the last good value and the nearest failed one, and repeats this until a midpoint gives a sign change or the gap is 0.25 dex (`WARM_START_MIN_GAP_DEX`). In the second case the walk goes on 2 dex past the failed point. A root between 2 failed points is not tried. If neither side gives a sign change, the search takes the solved value where $|g|$ has its smallest local minimum. The bounded Brent method looks for the extremum of $g$ between the 2 neighbours of this value, to $0.1 \sqrt{r_\mathrm{tol}}$ dex (`WARM_START_EXTREMUM`). If a root lies on each side of it, the search takes the side with the solved value where $|g|$ is smaller.
3. **Narrow.** The Illinois method, a secant method that keeps the root between 2 values of opposite sign. If the buffered solve at a secant point fails, or $g$ is infinite at one of the 2 values, the midpoint takes its place.

The search ends at the first of these stops:

- $|g| < 10^{-3}$ `rtol` (`WARM_START_LN_O_RTOL`): this buffered solve is the start.
- No sign change in the whole range and no failed solve: `NoOffsetHoldsO`, a kind of `RuntimeError`, which names the O budget and the nearest $\Delta\mathrm{IW}$. The solve stops there too, or with a metal goes on as below.
- No sign change after a failed solve, 40 buffered solves (`WARM_START_MAX_SOLVES`), an interval $10^{-8}$ dex wide (`WARM_START_BRACKET_DEX`), or failed solves at a secant point and its midpoint: the attempts start from random draws, after a warning.

At each stop after the first one, a buffered solve with $|M_\mathrm{held} - M_\mathrm{due}| \le \max(r_\mathrm{tol}\, M_\mathrm{due}, 10\ \mathrm{kg})$ is the start instead.

**With a metal**, each pass of the solve holds the partition coefficients of the last pass. Those of the first passes belong to a start metal, so no $\Delta\mathrm{IW}$ may hold the O budget there. Each pass after the first one has at least 2 attempts: from the pressures of the pass before, and from this search. If a pass finds no state, or 30 passes do not converge, `_settled_metal` runs the search once more with the metal settled at each $\Delta\mathrm{IW}$. It starts at the $\Delta\mathrm{IW}$ of `p_guess`, or at `fO2_hint`. The passes then go on from the metal, the coefficients, the pressures and the $\Delta\mathrm{IW}$ of its result. If this search ends without a state, the solve ends with its error.

Random draws take the 4 pressures log-uniform over $[10^{-12}, 10^5]$ bar, and $\Delta\mathrm{IW}$ at `fO2_hint` on the first attempt and from $\mathrm{Uniform}(-6, +8)$ on every restart.

## Functions

::: calliope.solve
    options:
      inherited_members: false
      show_source: true
