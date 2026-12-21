# Effective growth $f$ for *Anopheles stephensi*: current proposal

Draft for discussion, 11 December 2026, revised 16 and 21 December 2026. This note covers only the effective growth $f$. The rest of the model (dispersal, mating, density dependence, detection) is in the [README](https://github.com/idem-lab/anopheles_stephensi_expansion/blob/18-calibrate-f/README.md); the working is in [#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18).

**What $f$ is.** $f_{c,m}$ is the effective growth in pixel $c$ and month $m$: the expected number of adults, of both sexes, at the next monthly census per mated female, before density dependence. It comes from a life table for *An. stephensi*, with every term evaluated at the month's mean air temperature $T$.

## 1. Equations

A female's life is counted on one clock, her egg-laying cycles: she lays her first batch at age $a_1$ after emergence, then one batch every $\tau$ days.

**Egg-laying cycles and gonotrophic cycles.** An egg-laying cycle here is the interval between two batches. If each batch takes exactly one blood meal, it is the gonotrophic cycle: blood meal, egg development, laying.
- **The model doesn't count blood meals, so it doesn't rely on that assumption.** Both the cycle length $\tau$ and the field survival $S$ are measured per laying:
  - Mahmood & Reisen 1981 timed the second cycle from a blood meal to the next laying;
  - Reisen et al. 1986 counted completed cycles from ovarian dilatations, which females gain by laying.
- **Extra blood meals are already in $S$.** If females feed more than once per batch, the extra feeding trips happen within the measured cycle.
- **The first cycle is different.** $a_1$ runs from emergence, so it also covers maturation and mating, plus any extra blood meals that pregravid females need before their first batch.

**Timing of egg laying**

```math
a_1(T) = \begin{cases} \dfrac{1}{\beta \, (T - T_0)} & T_0 < T < 27 \ \text{°C} \\[6pt] 4.37 \ \text{days} & T \ge 27 \ \text{°C} \end{cases} \qquad\qquad \tau(T) = \max\left(2, \ \frac{43.4}{T - 8.9}\right) \ \text{days}
```

with $\beta$ = 0.0167 per day per °C and $T_0$ = 13.3 °C, set by two measured values (Section 2).

**Survival to her $k$-th batch** ($k = 0$ is the first)

```math
\omega_k(T) = S^{\,k+1} \, \omega_{\mathrm{lab}}(a_1 + k\tau; \ T), \qquad \omega_{\mathrm{lab}}(a; \ T) = \exp\left[-\frac{g_0(T)}{g_1(T)} \left(e^{\,g_1(T)\,(a - 3)} - 1\right)\right] \ \text{for } a \ge 3
```

$S$ is the field survival per egg-laying cycle, and $\omega_{\mathrm{lab}}$ the background survival to age $a$ (Gompertz; it is 1 before age 3, when the lab records start).

**Eggs and juveniles**

```math
p_{LA}(T) = \mathrm{DAS}(T)^{1/\mathrm{MDR}(T)}, \qquad D_J(T) = \frac{1}{\mathrm{MDR}(T)}, \qquad D_E(T) = 0.19 \, D_J(T)
```

$b(T)$ is the mean number of eggs per batch of a female that lays. Females that never lay are not counted again here: in the field they stay nulliparous, so the parity data behind $S$ already count them among the females that do not reach a batch (Section 2). $p_{LA}$ is the lab survival from first instar to adult and $D_J$ its duration in days. DAS is the daily survival of the aquatic stages and MDR their development rate, both from the first instar. $D_E$ is the duration of the egg stage, a fixed share of $D_J$; egg survival is in $s_J$.

**Net reproductive number**: adult daughters per newly emerged female over her life, before density dependence.

```math
R(T) = (1 - \sigma) \, s_J \, p_{LA} \, b \sum_{k \ge 0} \omega_k
```

**Growth rate and effective growth.** The growth rate $r$, per day, is the root of the Euler–Lotka equation, and $f$ follows from it:

```math
1 = \sum_{k \ge 0} (1 - \sigma) \, s_J \, p_{LA} \, b \, \omega_k \, e^{-r \, (D_E + D_J + a_1 + k\tau)}, \qquad\qquad f_{c,m} = \frac{e^{\,r \, d_m}}{1 - \sigma}
```

- $d_m$ is the number of days in month $m$.
- $e^{r d_m} = R^{g}$, with $g = r d_m / \ln R$ the number of generations in the month. So $f$ compounds over the generations that fit in a month: about 0.5 at 16 °C and up to 2.1 at 32 °C.
- Growth happens in females. Dividing by $1 - \sigma$ turns it into adults of both sexes.

**In the stochastic model** (README Eq 15), $f$ is the mean of the growth draw. Each mated female either contributes nothing, because she never lays or dies before her first batch, or a negative binomial number of adults:

```math
\bar F^{+} \sim \mathrm{Binomial}\left(\bar F, \ p_1\right), \qquad J \sim \mathrm{NegBin}\left(\text{mean} = \frac{\lambda}{p_1} \bar F^{+}, \ \text{size} = \theta \, \bar F^{+}\right), \qquad p_1 = \omega_0
```

$\bar F$ is the number of mated females, $\bar F^{+}$ those that contribute, $J$ the adults at the next census before density dependence, and $\lambda$ the patch mean of $f$. $\theta = m^2/(v - m)$, from the mean $m$ and variance $v$ of a contributing female's daughters over one generation. $p_1$ and $\theta$ come from the same life table.

## 2. Where the parameter values come from

| Term | What it is | Source | How we get the value | Depends on $T$ |
|:--|:--|:--|:--|:--|
| $p_{LA}(T)$ | Survival from first instar to adult | Paaijmans et al. 2013, **lab**: 6 cups of 50 first-instar larvae at each of 16–36 °C, every 2 °C | Daily survival fitted as a binomial GAM smooth in $T$, with development time as exposure; $p_{LA}$ = DAS raised to 1/MDR. Data as compiled by Villena et al. 2022. It starts at first instar, so egg hatch is not in it: hatch is in $s_J$. | Yes |
| $D_J(T)$ | Days from first instar to adult | Paaijmans et al. 2013, **lab**, 16–34 °C | Development rate MDR fitted as a Brière curve by MCMC, with the code of Villena et al. 2022; $D_J$ = 1/MDR. | Yes |
| $D_E(T)$ | Days in the egg stage, from laying to hatching | Abbasi et al. 2023, **lab**: each stage timed separately at water temperatures of 12.5–39.5 °C, a colony from Bandar Abbas (Iran) | A fixed share of $D_J$, 0.19: degree-days to 50% hatching (44.5) over those for the rest of development (236.9), Table 4. As a share it has the temperature response of $D_J$; in *An. arabiensis* and *An. funestus* the egg and larval thresholds are close (Lyons et al. 2013). The less invasive end; the lever is 0.12, from Fazeli-Dinan et al. 2022 at 27 °C (1.11 days against 9.41). Only the duration: egg survival is in $s_J$. | Yes |
| $s_J$ | Juvenile field survival factor: egg hatch times the field shortfall in juvenile survival relative to the lab | Not measured | Inferred with the model, with a prior on (0, 1]. No field estimate for *An. stephensi* exists. | No |
| $\sigma$ | Share of offspring that are male | Not measured | Fixed at 0.5, an equal sex ratio (Fisher's principle). Lab emergence counts are close: 152 of 318 male in Fazeli-Dinan et al. 2022. | No |
| $b(T)$ | Mean eggs per batch of a female that lays | Miazgowicz et al. 2020, **lab**, same cups | Mean eggs per laying day over all batches at each lab temperature, taking one laying day as one batch; interpolated linearly between lab temperatures. Only batch sizes come from the cups: the cup females first laid late (median 11 days after emergence at 28 °C, against 4.4 days in Mahmood & Reisen 1981), so the timing comes from Mahmood & Reisen. | Yes |
| $S$ | Field survival per egg-laying cycle: 0.31 | Reisen et al. 1986, **field**: wild females age-graded by ovarian dilatations, Punjab (Pakistan), 24 months in 1978–80 | Their daily survival $s_2$, averaged over the 17 months above 20 °C, is 0.552 (a death rate of 0.59 per day). Over the 2-day warm-season cycle that is $e^{-1.18}$ = 0.31 per cycle. Applied per cycle at every temperature: parity barely changed with season (0.32 in the 7 months below 20 °C, 0.34 above) although winter cycles were longer, and their per-cycle survival (Table 5) is 0.21–0.41. The first cycle counts once, however long $a_1$ is. Females that never lay, including those that never mate, stay nulliparous, so $S$ counts them too: the cups' share that never laid (18–31%) is not applied on top. | No |
| $\omega_{\mathrm{lab}}(a; T)$ | Background survival to age $a$ | Miazgowicz et al. 2020, **lab**, same females | Gompertz hazard, with $\log g_0$ and $g_1$ cubic in $T$, fitted to the per-female records, which start 3 days after emergence. Applied on every day alive, on top of $S$. | Yes |
| $a_1(T)$ | Age at first batch, from emergence | Mahmood & Reisen 1981, **lab**: insectary and incubators, a Punjab strain | Two values from Table 1: 12.77 days at 18 °C and 4.37 days at 26–28 °C, taken as 27 °C. The rate $1/a_1$ is interpolated linearly in $T$ through them, so no eggs are laid below 13.3 °C. Held at 4.37 days above 27 °C: **our assumption**, following the paper's note that warm cycles stop shortening because females lay at dusk. | Yes |
| $\tau(T)$ | Days between batches | Mahmood & Reisen 1981, **lab**, Fig. 1 | The paper's cycle rate, $(T - 8.9)/43.4$ per day, fitted below 28 °C. Floored at 2 days, as the paper notes for warm conditions. | Yes |
| $d_m$ | Days in the month | Calendar | 28–31 (30.4 in the examples below). | No |
| $p_1$, $\theta$ | Noise in the growth draw | Same life table, no new data | $p_1 = \omega_0$. $\theta$ comes from how many batches a female lives to lay ($\omega_k$), the batch sizes in the cups (from the nearest lab temperature, rescaled to the mean $b(T)$ at $T$) and which eggs survive (binomial). Neither depends on $s_J$. | Yes |

**Values across temperature** (the $f$ rows also depend on $s_J$, which the model infers):

| | 16 °C | 20 °C | 24 °C | 28 °C | 32 °C | 36 °C |
|:--|--:|--:|--:|--:|--:|--:|
| $a_1$, age at first batch (days) | 22.3 | 8.9 | 5.6 | 4.4 | 4.4 | 4.4 |
| $\tau$, days between batches | 6.11 | 3.91 | 2.87 | 2.27 | 2.00 | 2.00 |
| $D_E$, days in the egg stage | 6.1 | 3.2 | 2.1 | 1.6 | 1.5 | 1.7 |
| $D_J$, days from first instar to adult | 32.2 | 16.7 | 11.1 | 8.6 | 7.8 | 9.2 |
| $p_{LA}$, survival from first instar to adult | 0.08 | 0.71 | 0.83 | 0.85 | 0.79 | 0.04 |
| $b$, mean eggs per batch | 72 | 88 | 95 | 97 | 88 | 67 |
| $\omega_{\mathrm{lab}}(a_1)$, background survival to the first batch | 0.79 | 0.98 | 0.99 | 0.99 | 0.97 | 0.96 |
| $g$, generations per month | 0.48 | 1.00 | 1.53 | 1.96 | 2.12 | 1.88 |
| $f$ with $s_J = 0.2$ | 0.92 | 5.38 | 13.25 | 24.60 | 19.73 | 0.03 |
| $f$ with $s_J = 1$ | 2.0 | 27.5 | 160.2 | 604.7 | 618.4 | 0.7 |
| $p_1$ | 0.244 | 0.301 | 0.304 | 0.304 | 0.299 | 0.294 |
| $\theta$ | 1.70 | 1.64 | 1.92 | 2.07 | 2.44 | 1.97 |

## 3. Worked example: a life table at 26 °C

A life table follows a group of newborns through life. At each age it records how many are still alive ($l_x$) and how many offspring each one produces ($m_x$). Summing $l_x m_x$ over ages gives the offspring per newborn, and so the growth of the population per generation.

Here the group is **1,000 female eggs laid at a constant 26 °C**, and $s_J$ = 0.2 (an illustrative value; the model infers it). At 26 °C:

- **Egg to adult.** A female egg becomes an adult female with probability $s_J p_{LA}$ = 0.2 × 0.848 = 0.170, after $D_E + D_J$ = 1.8 + 9.6 = 11.5 days. So about 170 of the 1,000 become adult females.
- **Adult survival.** Each adult female survives to her first batch with $\omega_0 = S \omega_{\mathrm{lab}}(a_1)$ = 0.307 × 0.991 = 0.304, and lays it at $a_1$ = 4.7 days after emergence. $S$ also counts the females that never lay. She lays again every $\tau$ = 2.54 days, surviving each cycle with $S$ = 0.31 times a background survival of 0.89–0.98.
- **Eggs.** Each batch has $b$ = 95.9 eggs, so $m_x = (1 - \sigma) b$ = 47.9 female eggs. ($b$ = 95.9 is interpolated between the cup means at 24 °C, 94.7, and 28 °C, 97.1.)

| Batch $k$ | Her age (days since emergence) | $x$: her age from the egg (days) | Adult survival to the batch, $\omega_k$ | Of 1,000 female eggs, mothers alive to lay it ($1000 l_x$) | Female eggs per batch ($m_x$) | Female eggs laid by the group ($1000 l_x m_x$) | Same, weighted by $e^{-rx}$ |
|--:|--:|--:|--:|--:|--:|--:|--:|
| 0 | 4.7 | 16.2 | 0.3045 | 51.65 | 47.9 | 2,476.2 | 749.4 |
| 1 | 7.3 | 18.7 | 0.0921 | 15.63 | 47.9 | 749.2 | 188.0 |
| 2 | 9.8 | 21.2 | 0.0278 | 4.72 | 47.9 | 226.1 | 47.0 |
| 3 | 12.3 | 23.8 | 0.0084 | 1.42 | 47.9 | 68.1 | 11.7 |
| 4 | 14.9 | 26.3 | 0.0025 | 0.43 | 47.9 | 20.4 | 2.9 |
| 5 | 17.4 | 28.9 | 0.0008 | 0.13 | 47.9 | 6.1 | 0.7 |
| 6 and later | | | | 0.05 | 47.9 | 2.6 | 0.2 |
| **Total** | | | | | | **3,549** | **1,000** |

**Reading the table**

- **Net reproductive number, $R$ = 3.55.** The 1,000 female eggs lay 3,549 female eggs over their lives, so each generation multiplies the population by 3.55. 70% of these eggs come from first batches, because only 31% of females survive each cycle.
- **Generation time, $T_c$ = 17.3 days.** This is the mothers' mean age at laying, counted from the egg ($\sum x l_x m_x / R$).
- **Growth rate, $r$ = 0.074 per day.** This is the daily rate at which the eggs laid, each discounted by $e^{-rx}$ for how late it is laid, add up to exactly the 1,000 eggs the group started from (last column).
- **Over a month**, the female population grows by $e^{30.4 r}$ = 9.5. That equals $R^{g}$ with $g$ = 1.78 generations in the month. So $f$ = 9.5 / (1 − σ) = **19.0 adults per mated female**.
- **Growth draw:** $p_1 = \omega_0$ = 0.304, the chance that a mated female survives to lay her first batch, and $\theta$ = 1.92.

## 4. Illustrative time series

These runs simulate one patch with no dispersal and $s_J$ = 0.2. In each run, a single mated female arrives at month 0. Each month then has four steps (README Eqs 15–17):

1. mating, which needs a male in the patch;
2. the growth draw;
3. density dependence, with an illustrative strength;
4. sex assignment.

Each panel shows 25 runs.

![Illustrative time series](fig_timeseries.png)

- **Most lone founders fail.** 15 of 25 runs in (a), and 16 of 25 in (c), die out in the first month. Almost always, the founder did not survive to lay her first batch ($p_1 \approx$ 0.30). On average, a lone founder's line dies out with probability about 0.70 at 26 °C.
- **Survivors grow to carrying capacity** within about four months, and stay close to it (a).
- **Small populations stay fragile** (b). At about 20 adults, a single month in which none of the 10 or so females contributes ends the population. With $p_1$ = 0.30 that happens in about 3% of months ($0.70^{10}$). All 25 runs had died out by month 36.
- **Seasonality** (c). Each month has its own $f$, from that month's temperature. Populations sit at carrying capacity in summer and recover in spring. In winter they shrink several-fold, because $f$ falls below 2 and the female population declines.

## 5. Schematic: what each term is and where it comes from

![Schematic of f](fig_schematic.png)

## 6. What changes from the older model

- **Monthly time step.** The model takes one step per calendar month, to match the monthly climate data, instead of one step per generation. A month holds 0.5–2.1 generations, depending on temperature.
- **$f$ is population growth, not lifetime eggs.** Before, $f$ was a female's lifetime eggs that survive to adulthood: one generation's output. Now $f$ is the expected number of adults at the next monthly census per mated female, computed from the population's growth rate $r$. It therefore compounds over the generations within the month.

## References

- Abbasi M, et al. 2023. *Environmental Entomology* 52:1126–1138. doi:10.1093/ee/nvad092
- Fazeli-Dinan M, et al. 2022. *Malaria Journal* 21:178. doi:10.1186/s12936-022-04201-x
- Lyons CL, Coetzee M, Chown SL. 2013. *Parasites & Vectors* 6:104. doi:10.1186/1756-3305-6-104
- Mahmood F, Reisen WK. 1981. *Mosquito News* 41:41–50.
- Miazgowicz KL, et al. 2020. *Proceedings of the Royal Society B* 287:20201093.
- Paaijmans KP, Heinig RL, Seliga RA, Blanford JI, Blanford S, Murdock CC, Thomas MB. 2013. *Global Change Biology* 19:2373. doi:10.1111/gcb.12240
- Reisen WK, Mahmood F, Niaz S, Azra K, Parveen T, Mukhtar R, Aslam Y, Siddiqui TF. 1986. *Annals of Tropical Medicine and Parasitology* 80:77–95. doi:10.1080/00034983.1986.11811986
- Villena OC, et al. 2022. *Ecology* 103:e3685. doi:10.1002/ecy.3685
