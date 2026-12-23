# *Anopheles stephensi* range expansion in Africa.

This project maps the potential distribution and spread of *Anopheles stephensi* into Africa, updating previous work by [Sinka and colleagues (2020)](https://doi.org/10.1073/pnas.2003976117)

[Methods (legacy)](methods.md): notes on the earlier, deterministic spread model, which is being replaced. The new model is described [below](#model-description).

## Project status

The aim is unchanged: a mechanistic, dynamic species distribution model (SDM) for the invasive malaria vector *An. stephensi* in Africa. What is changing is the population model behind it.

- **Kept from the earlier work:**
  - **the mechanistic climate component.** Life-history traits measured in the lab (development, egg laying and survival, as functions of temperature) are combined with field survival in a life table. Evaluated at each month's air temperature, it gives how fast a population can grow that month;
  - **the detection model.** It describes how first detections of *An. stephensi* come to be recorded.
- **Being built:** a stochastic metapopulation model on monthly time steps, adapted from the sister repository [idem-lab/wolbachia-stephensi-sim](https://github.com/idem-lab/wolbachia-stephensi-sim), where a time step is one generation. Its dispersal is rebuilt here as two processes, *creep* and *jump*, and will later be shared back with the sister repository. The model is specified [below](#model-description). It now runs from parameter values to simulated detections (`R/run_pipeline.R`), but several inputs are still placeholders, so its output is not a result yet ([#32](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/32)).
- **Being replaced:** the earlier deterministic dynamic range model, written in the R package [greta](https://greta-stats.org) and fitted by Hamiltonian Monte Carlo (HMC). Its code (`R/an_stephensi_suitability_spread.R`) stays in the repository for reference.
- **Later: inference.** A stochastic model like this one cannot be fitted with HMC. It will be fitted, and used for prediction, with amortised simulation-based inference (SBI) in the Python library [BayesFlow](https://bayesflow.org). In amortised SBI, a neural network is trained once on many simulated datasets and then maps observed data to the posterior of the parameters. So the model is written as a simulator: a function from parameter values to simulated detection data.

The scripts in `R/` are standalone and run top to bottom. Most of them belong to the inherited components or to the earlier model.

## Model description

> [!NOTE]
> **The maths below is provisional.** The maintainers have agreed it provisionally, for discussion before the model is coded, and it may change. Open questions are collected in [Open questions](#open-questions). The working discussion is in issue [#5](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/5), and for effective growth in [#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18).

Every symbol is explained where it first appears and listed again in [Symbols](#symbols). Abbreviations are spelled out in the [Glossary](#glossary). Equations are numbered (1) to (22), with (1a) and (6a) added later so that the other numbers stay the same.

### Overview

The model follows wild-type *An. stephensi* only: it has no Wolbachia, cytoplasmic incompatibility or maternal transmission. It is a metapopulation model: the landscape is divided into patches, each holding its own counts of adult females and males. Time moves in monthly steps, and the population updates are random draws, so two runs with the same parameters give different outcomes. Biological generations are not tracked one by one: a month holds a different number of them at each temperature, and their combined effect is summarised for each month by a life table.

- **Climate** enters through the monthly effective growth: the expected number of adults, of both sexes, at the next census per mated female, without density dependence. It comes from a life table evaluated at the month's air temperature.
- **Larval habitat** comes from the volume of buildings, and places with almost no buildings have none. It sets the strength of density dependence, because larvae compete for it. It also enters jump dispersal: the probability of being carried by people, and where carried mosquitoes land.
- **Spread** happens by dispersal, as creep and jump.
- **Detection** turns the simulated populations into an outcome, found or not found, for each recorded search for the mosquito.

**Relation to the sister model.** The model is a wild-type-only version of the model in [idem-lab/wolbachia-stephensi-sim](https://github.com/idem-lab/wolbachia-stephensi-sim) (its README, "Model definition"). It keeps that model's order of events and most of its probability distributions, drops every Wolbachia term, adds seasonality, and rebuilds dispersal as creep and jump. It also runs on monthly steps instead of one step per generation, so quantities defined per generation are converted to the month (see [Step length](#step-length)). Whether the two repositories can share one clock is discussed in [#21](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/21). Compared with the sister model:
- **changed:** effective growth (2)–(6), now from a life table and per month; mating (9), now a check for a male in the patch; adult dispersal (10)–(14); the growth draw (15), the sister model's brood step, which now counts adults, lets some females contribute nothing, and changes from month to month; density dependence (16), the sister model's juvenile competition, which now thins the adult census and whose strength is converted to the month; and detection (21), (22), now drawn only for recorded searches;
- **dropped:** juvenile dispersal, since this model has no juvenile stage;
- **as in the sister model:** sex assignment (17).

### Space and time

The model uses three kinds of spatial unit.

- **Patches,** indexed by $k$ and $\ell$, are squares of whole pixels, or single pixels. They hold the population dynamics.
  - **The aim is one patch per pixel** ([#29](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/29)), and the simulator now runs that way ([#34](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/34)). Larger patches are for quick tests: they need less computing, but mix mosquitoes over a wider area.
  - **The same model runs on any grid.** Its parameters mean the same at any patch size, within two limits ([#30](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/30); `R/checks/check_grid_free_rules.R`):
    - **Patch width:** at most about twice the distance creep covers in a month, $\xi \sqrt{g}$. A female who enters a patch is spread over all of it by the next month, so wide patches spread too fast. In a uniform climate, spread was within 5% of its speed on 3 km cells up to that limit, 13–18% too fast at 2.5 times, and 39–53% too fast at 4 times.
    - **Patch population:** at least about 30 mated females at the seasonal low. Below about 10, a patch on its own usually dies out by chance, whatever its climate. If a patch has room for fewer than about 8 to 15 adults, depending on the climate, a female alone there cannot even replace herself, because her offspring compete with one another. This is why the smallest habitat has room for 30 (1a). Even so, on pixels the mosquito spreads slowly or not at all where larval habitat is sparse. Pixels and 25 km patches come close to each other from a few hundred adults per pixel (`R/checks/check_pixels_against_patches.R`).
  - A 50 km patch, the size used in the sister repository, is within the first limit only if creep covers at least 25 km a month.
- **Pixels,** indexed by $c$, are squares of equal area: 25/7 km wide, about 3.57 km, or 12.8 km². They hold the environment and the search sites:
  - the effective growth $f$ (4), which measures how fast each month's climate lets a population grow, is computed on them;
  - the built volume behind larval habitat is added up over them;
  - the detection weights (20) share a patch's adults out over its pixels.

  Every pixel belongs to exactly one patch.
  - **Why equal area.** The model assumes patches of equal size. TerraClimate, a global dataset of monthly climate, comes on 1/30° cells, which shrink away from the equator: over Africa, from 13.7 to 10.9 km². So the climate is reprojected instead of bending the model to the data's grid. Going finer than TerraClimate would add nothing.
  - **How.** The projection is Lambert azimuthal equal-area, centred on 5° N, 20° E. Each pixel takes the temperature of the TerraClimate cell that holds its centre. Interpolating would smooth the peaks and valleys of mountains, and with them the growth. Averaged over 250 km squares, monthly growth changes by about 2% at most (`R/checks/check_equal_area_pixels.R`).
  - **What it costs.** Equal area does not mean equal distance. Distances are off by less than 2% over half of Africa's land, by up to 4% in the Horn of Africa, and by up to 9% in the far corners.
- **Admin-1 units,** indexed by $u$ and $v$, are the first-level administrative units of each country (provinces, states or regions). They are used only for jump dispersal. A jump goes from the unit of the origin patch to another unit of the same country, or to another country as a whole. So a destination $v$ is either an admin-1 unit or, across a border, a whole country. $u(\ell)$ is the admin-1 unit that contains patch $\ell$.

**How patches and pixels connect.** Pixels set each patch's effective growth $\lambda_{k,t}$ (6) and larval habitat $L_k$ (1) by aggregation. A patch's adults go back down to pixels only for detection (20). With one patch per pixel, the two grids merge: nothing is aggregated, and the detection weights all equal 1.

**Time.** One time step is one calendar month. There are $G = 12$ steps per year: TerraClimate is monthly, so finer steps would add nothing ([#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18)). Step $t$ covers the interval $`[y_0 + t/G,\ y_0 + (t+1)/G)`$, where $y_0$ is the first year of the simulation. Each step is one calendar month, written $m(t)$, of $d_m$ days, and takes that month's climate. Every patch goes through the same events at the same time. Seasonality enters through the effective growth $\lambda_{k,t}$, which varies by month, and through the quantities converted to the month with it.

**Time step, not generation.** "Generation" means the biological generation, from egg to egg. A month holds about 0.5 of them at 16 °C and up to 2.1 at 32 °C, so a time step is not a generation, as it is in the sister model.

### One month at a glance

Within month $t$, every patch goes through these steps in order:

1. **Mating** (9). If the patch has at least one male, all its females are mated; otherwise none are.
2. **Adult dispersal** (10)–(14). Only mated females disperse. Each one is either not carried by people, and then creeps (which includes staying in the home patch), or is carried and jumps to another admin-1 unit or country, where she lands in proportion to habitat.
3. **Growth** (15). Each mated female, in the patch where she ended up, either contributes nothing, because she never lays or dies before her first batch, or contributes a random number of adults, of both sexes, to the next census, before density dependence. The mean over all mated females is that patch's effective growth for the month. It stands for the month's growth from every generation within it, not for eggs or for a brood.
4. **Density dependence** (16). The adults at the next census are thinned in a Beverton–Holt form. Competition among larvae causes it, so its strength depends on the patch's larval habitat, but the model computes only its result for the adults at the census.
5. **Sex assignment** (17). The adults that remain are split into males and females. They make up the population at the start of month $t + 1$.

The model has no juvenile stage, so only adults disperse. Carriage of eggs, larvae and pupae by people is absorbed into the adult jump rate (see [Dispersal](#dispersal-creep-and-jump)).

Ages and life stages are not tracked. The month's growth, from every age and every generation within the month, is summarised by the effective growth. The adults of month $t$ are not carried forward separately: the population at the start of month $t + 1$ consists only of the adults from step 5.

**Which adults the model counts.** Its numbers are the adults that emerge in one generation, not those alive on a given day. The equations require this: $R$ counts adult daughters per newly emerged female (3), $p_1$ is a newly emerged female's chance of surviving to lay (15), and $\kappa$ limits the adults that emerge in one generation (16).
- **Fewer are alive at one moment.** In a settled population, the life table gives 4.1–4.7 adults emerging per generation for each one alive, at 16–36 °C. So 30 adults in the model are about 7 on a given day.
- **The month does not change the count.** It stays one generation's adults, however many generations the month holds.
- **It matters when the model is compared with field counts.** An estimate of the adults alive on one day has to be multiplied by about 4.5 first.

**Detection** runs alongside the dynamics without changing them. For each recorded search, it turns the site's adults over that year into a probability that the search finds the mosquito (20)–(22).

### Larval habitat

```math
h_c = \begin{cases} a_c \left(x_c / x_{\min}\right)^{\zeta} & x_c \ge x_{\min} \\ 0 & x_c < x_{\min} \end{cases} \qquad \zeta \ge 0, \qquad L_k = \sum_{c \in k} h_c \qquad\qquad (1)
```

$h_c$ is the larval habitat in pixel $c$, as an area. It depends on one covariate, built volume, because *An. stephensi* is mainly found in man-made water containers. In eastern Ethiopia, for example, it made up 95.8% of the *Anopheles* larvae in artificial habitats, but 5.8% of those in natural ones ([doi:10.1186/s12936-025-05527-y](https://doi.org/10.1186/s12936-025-05527-y)).
- **$x_c$ is the pixel's built volume:** the total volume of its buildings above ground in 2020, in m³, non-residential ones included. It comes from the Global Human Settlement Layer (GHSL, release R2023A) and is not standardised. Coastal buildings that stand in a pixel centred at sea count towards the nearest pixel on land, up to 50 km away, as search sites do.
- **$x_{\min}$ = 1,000 m³ is the smallest built volume that counts as habitat.** A pixel with less has none. This keeps 38% of Africa's pixels, and all 107 sites where the mosquito has been found.
- **$a_c$ is the pixel's area,** 12.8 km² everywhere. It gives $h_c$ its units: a pixel with exactly $x_{\min}$ has habitat equal to its area.
- **$\zeta$ sets how fast habitat grows with built volume.** At 0, every pixel with habitat has the same amount. At 1, habitat is proportional to built volume. Below 1, buildings in big towns provide less each. $\zeta$ is inferred, with the prior Normal(0.8, 0.3) cut off at zero.

$L_k$ is the larval habitat of patch $k$: the sum of $h_c$ over the pixels in the patch. It sets the strength of density dependence in the patch (16). It also enters jump dispersal, through the probability of being carried (7) and where carried females land (13).

**Room for adults.** The smallest habitat has room for $C_{\min}$ = 30 adults of both sexes. That fixes the density-dependence coefficient in (16):

```math
\kappa = \frac{a_c}{C_{\min}} \qquad\qquad (1a)
```

So $\kappa$ is 0.43 km² per adult, and it is not inferred. A patch has room for $L_k / \kappa$ adults, which for a single pixel with habitat is $C_{\min} (x_c / x_{\min})^{\zeta}$. Room is a ceiling: the most adults that can emerge in one generation ([which adults the model counts](#one-month-at-a-glance)). How full it gets depends on growth (16).

**Patches with no habitat** ($L_k = 0$) never hold a mosquito. Creeping females do not enter them ([creep shares](#dispersal-creep-and-jump)), and carried females never land there: they land in proportion to habitat (13), or die if their destination has none. So the quantities that divide by habitat, in (6), (7), (16) and (20), are not needed there. Three searched sites lie in such pixels. Nobody found the mosquito at them, and the model never will.

**These values are judgements.** [The note on the smallest habitat](docs/smallest_habitat/smallest_habitat.md) gives the reasons, the alternatives (room for 15 or 60 adults) and a fault in the built-volume layer. It writes $V_c$ and $V_{\min}$ for $x_c$ and $x_{\min}$.

### Seasonal effective growth

Effective growth comes from a life table for *An. stephensi*, evaluated at each month's mean air temperature $T$. The work, its sources and its checks are in [#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18). Humidity is not in the default; it runs as a sensitivity analysis ([#24](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/24)).

**Egg-laying cycles.** A female lays her first batch of eggs at age $a_1(T)$ after emergence, then one batch every $\tau(T) = \max\left(2, \ 43.4/(T - 8.9)\right)$ days. Both come from Mahmood & Reisen 1981. Her survival to her $k$-th batch ($k = 0$ is the first) is

```math
\omega_k(T) = S^{\,k+1} \, \omega_{\mathrm{lab}}(a_1 + k\tau; \ T) \qquad\qquad (2)
```

- **$S = 0.31$ is the field survival per egg-laying cycle,** from the parity data of Reisen et al. 1986. Most field deaths come on the trips each cycle needs: host-seeking and feeding, then finding water and laying. The first cycle counts once, however long $a_1$ is. Females that never lay, including those that never mate, stay nulliparous, so $S$ also counts failure to lay ([#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18)). The lab share of females that never laid is not applied on top.
- **$\omega_{\mathrm{lab}}(a; T)$ is the background survival:** the lab survival to age $a$ (Miazgowicz et al. 2020), applied on every day alive.

**Net reproductive number.** The number of adult daughters per newly emerged female over her life, without density dependence, is

```math
R(T) = (1 - \sigma) \, s_J \, p_{LA}(T) \, b(T) \sum_{k \ge 0} \omega_k(T) \qquad\qquad (3)
```

- **$\sigma$** is the share of offspring that are male (17).
- **$b(T)$ is the batch size:** the mean number of eggs per batch of a female that lays, from the Miazgowicz et al. 2020 records. Females that never lay, and so average mating failure, are counted in $S$ (2), not here.
- **$p_{LA}(T) = \mathrm{DAS}(T)^{1/\mathrm{MDR}(T)}$ is the lab survival from first instar to adult,** and $D_J = 1/\mathrm{MDR}(T)$ is its duration in days. DAS (daily aquatic survival) is the daily probability that a larva or pupa survives. MDR (mosquito development rate) is the rate of development from first instar to adult, per day. The data behind both start at the first instar (Paaijmans et al. 2013), so the egg stage is not in them. The life-history code calls $p_{LA}$ PEA.
- **$s_J$ is the juvenile field survival factor,** in $(0, 1]$: the egg hatch rate times the field shortfall in juvenile survival relative to the lab. It is inferred. It takes the place of the free scale $\psi$ of earlier versions.

**Growth rate and effective growth.** The intrinsic growth rate $r$, per day, is the root of the Euler–Lotka equation. The effective growth of pixel $c$ in month $m$ follows from it:

```math
1 = (1 - \sigma) \, s_J \, p_{LA} \, b \sum_{k \ge 0} \omega_k \, e^{-r (D_E + D_J + a_1 + k\tau)}, \qquad f_{c,m} = \frac{e^{\, r \, d_m}}{1 - \sigma} \qquad\qquad (4)
```

$d_m$ is the number of days in month $m$. $f_{c,m}$ is the expected number of adults, of both sexes, at the next census per mated female, without density dependence. It reproduces the population's growth over the month.
- **It is a growth factor, not eggs.** It compounds over the biological generations that fit in the month, so it can exceed a female's lifetime egg output. Earlier notes, including [#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18), called it effective fecundity; the name was changed so that it is not read as eggs.
- **It counts adults of both sexes.** The female population grows by $(1 - \sigma) f$, the monthly growth factor (18).
- **A cold month has long generations,** so $r$ stays near 0 and the month is damped instead of lethal.

**The egg stage.** $D_E + D_J + a_1 + k\tau$ is the mother's age at her $k$-th batch, counted from the egg. $D_E(T) = 0.19 D_J(T)$ is the duration of the egg stage, from laying to hatching.
- **A share of $D_J$.** The development data behind MDR start at the first instar. As a fixed share, the egg stage has the same temperature response as the rest of development, which holds when all stages share a lower threshold. In *An. arabiensis* and *An. funestus* the egg threshold is close to the larval one (Lyons et al. 2013, [doi:10.1186/1756-3305-6-104](https://doi.org/10.1186/1756-3305-6-104)).
- **The share.** 0.19 is from Abbasi et al. 2023 ([doi:10.1093/ee/nvad092](https://doi.org/10.1093/ee/nvad092), Table 4, 50% completion): 44.5 degree-days for the egg stage against 236.9 for the rest of development. It is the less invasive end. The lever is 0.12, from Fazeli-Dinan et al. 2022 at 27 °C: 1.11 days against 9.41.
- **Only the duration.** Egg survival, the hatch rate, is in $s_J$.
- **Size of the effect.** It lengthens every generation, so it lowers $f$ in warm months. At $s_J = 1$, $f$ is 0.73, 0.59, 0.50 and 0.51 of its value without the egg stage at 20, 24, 28 and 32 °C ([#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18)).

**Generations per month.** The generation time $T_g$ and the number of biological generations in month $m$, $g$, are

```math
T_g = \frac{\ln R}{r}, \qquad g_{c,m} = \frac{d_m}{T_g} \qquad\qquad (5)
```

so that $e^{r d_m} = R^{g}$. $g$ is about 0.48, 1.0, 1.5, 2.0, 2.1 and 1.9 at 16, 20, 24, 28, 32 and 36 °C, and barely depends on $s_J$. (When $R = 1$, $T_g$ is the limit, the mean age of mothers at laying.) $g$ converts quantities defined per generation to the month (see [Step length](#step-length)).

**Computing $f$ for any $s_J$.** $f \approx s_J^{g} f_1$, where $f_1$ is $f$ at $s_J = 1$: within 2% at 16–32 °C for $s_J$ from 0.1 to 1. So $f$ is not $s_J$ times a fixed shape. The pipeline saves $f_1$, $g$, $R$, and the growth draw's $p_1$ and $\theta$ (15) for each pixel and month, and the simulator computes $f$ for each value of $s_J$. $p_1$ and $\theta$ do not depend on $s_J$.

**Patch value.** The effective growth of patch $k$ in month $t$ is the habitat-weighted mean of $f$ over the patch's pixels, for the month of that step:

```math
\lambda_{k,t} = \frac{\sum_{c \in k} f_{c,m(t)} \, h_c}{\sum_{c \in k} h_c} \qquad\qquad (6)
```

Through (15) and (16), $\lambda_{k,t}$ is the expected number of adults at the next census per mated female when there is no density dependence.

**Patch values of $g$ and $R$.** The step-length conversions also need the patch's generations per month and its net reproductive number:

```math
g_{k,t} = \frac{\sum_{c \in k} g_{c,m(t)} \, f_{c,m(t)} \, h_c}{\sum_{c \in k} f_{c,m(t)} \, h_c}, \qquad R_{k,t} = \Lambda_{k,t}^{1/g_{k,t}} \qquad\qquad (6a)
```

where $\Lambda_{k,t} = (1 - \sigma) \lambda_{k,t}$ is the patch's monthly growth factor (18).
- **$g$ is weighted by growth as well as habitat,** so it counts the generations behind the average new adult, not those of an average square kilometre. Density dependence, creep and carriage by people act once per generation on the lineages that lead to these adults. A cold pixel goes through few generations, but it also produces few of the new adults.
- **$R$ follows from $\Lambda$ and $g$,** because $\Lambda = R^g$ holds in every pixel. A habitat-weighted mean of the pixels' $R$ would not do: it can fall on the other side of 1 from $\Lambda$, which would make density dependence (16) negative.
- **Both change with $s_J$ and $\zeta$,** through $f$ and $h$, so they are computed along with $\lambda$ for each parameter draw.

The growth draw needs patch values $p_{1,k,t}$ and $\theta_{k,t}$ too. How to aggregate those from pixels is still [open](#open-questions).

**Where $f$ comes from.**
- **The life table** is fitted to the Miazgowicz et al. 2020 records of 390 females followed daily at constant temperatures of 16–36 °C. DAS and MDR are the fits in `R/estimate_lifehistory_parameters.R`, saved in `data/life_history_params/dehydrated/` and used at fixed values. [#4](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/4) checked that a refit reproduces the saved *An. stephensi* fits within Monte Carlo error. The saved MDR curve uses draws from one MCMC chain only ([#15](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/15)).
- **$f$ itself** is computed from TerraClimate air temperature with the R package [mosmicrosim](https://github.com/goldingn/mosmicrosim) ([#6](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/6)).
- **Months outside 16–36 °C.** The life table covers only the lab range. A month whose mean air temperature falls outside it is evaluated at the nearer edge, 16 or 36 °C, at both ends alike. This is decided (see "Decided since, for this repository" under [Open questions](#open-questions)). The traits beyond the edges are probably worse, so this choice favours the mosquito.
  - **Hot summers at detected sites.** On Sudan's Red Sea coast, *An. stephensi* larvae were found in 2016 and again in late 2017 or early 2018, in cool-season sampling (Ahmed et al. 2021, [doi:10.3201/eid2711.210040](https://doi.org/10.3201/eid2711.210040)). Between the two, the July and August means reached 37.7 °C at Tokar and 36.2 °C at Port Sudan ([#22](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/22)). No detection falls in a month above 36 °C.
    - **The clamp already carries these populations through.** A hot month is a dip, not an extinction. At Tokar in 2017, July and August each have $\Lambda = 0.33$ at $s_J = 1$, and the year still multiplies the population by $10^{20.6}$ ($10^{4.4}$ at $s_J = 0.2$).
    - **Buffered habitat is the likely mechanism, but the records do not require it.** The larvae came from septic tanks, manholes and construction water tanks (Ahmed et al. 2021): covered or underground water, which stays nearer the annual mean than the summer air. But the excess over the life table's range, at most 1.7 °C, is no larger than the uncertainty in what a month's mean temperature means for the mosquito ([#7](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/7); `notes.md`).
    - **Not modelled.** Buffered habitat will be added only if the clamp proves to be a problem (`notes.md`).
  - **What a clamped month does:**
    - at 16 °C it is mild: $\Lambda$ is 1.01 at $s_J = 1$ and 0.46 at $s_J = 0.2$;
    - at 36 °C it is severe: 0.34 and 0.017.
  - **Future option: no recruitment below 15 °C.** It is backed by a paper: Paaijmans et al. 2013 ([doi:10.1111/gcb.12240](https://doi.org/10.1111/gcb.12240)), the study behind the *An. stephensi* DAS fit.
    - They reared larvae from the first instar at constant temperatures.
    - Survival to adult was 0–22% at 16 °C and zero in all six cups at 36 °C.
    - They estimate that larvae cannot complete development below about 15 °C.

    Under this option, a month below 15 °C adds no new adults. Its growth is only the survival of the adults present, on the 16 °C adult schedule. The same paper puts the upper limit at 36 °C, so applied at both ends the option would also stop recruitment above 36 °C. Under open-air temperatures, that would remove the populations recorded on Sudan's Red Sea coast in 2016–2018 ([#22](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/22)).
  - **Where the choice matters.** At the 107 African sites with a detection, every month outside the range in 2012–2025 lies within 1.8 °C of an edge, and every site can hold a population in every year at $s_J$ of 0.2 or more. So the choice changes little there ([#22](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/22), [#36](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/36)). It matters for long cold seasons at the edges of the range.

**Basis for $\lambda$, and a planned check.** Before relying on the current fits, the maintainers plan another search for lab studies published since the last literature search ([#23](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/23)). The reasons are caveats on the current sources:
- each *An. stephensi* aquatic trait rests on one lab study;
- the adult survival and egg records come from one lab colony, a type form, while invading populations are mostly *mysorensis*;
- field survival per cycle comes from one field population (Punjab, 1978–80), and the age at the first batch from one insectary study at two temperatures.

The sister repository collected some newer sources ([wolbachia-stephensi-sim#74](https://github.com/idem-lab/wolbachia-stephensi-sim/issues/74)), for example Huxley et al. 2025 on desiccation and Yared et al. 2025 on habitat in Kebri Dehar. It also found that lab egg-to-adult survival made its fecundity far too high, and scaled it down. Here $s_J$ plays that role.

### Step length

A month holds $g$ biological generations, a different number at each temperature (5). Quantities defined per generation are converted to the month as follows ([#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18#issuecomment-7572928947)).

| Kind of process | Example | Per month | Exact? |
|:--|:--|:--|:--|
| Growth | $f$, $\lambda$ (4), (6) | $e^{r d_m}/(1 - \sigma)$, which equals $R^g/(1 - \sigma)$ | yes |
| Independent probability per lineage | being carried (7) | $1 - (1 - P)^g$ for a probability $P$ per generation | yes |
| Displacement that adds up | creep scale $\xi$ (8) | $\xi \sqrt{g}$ | yes: the kernel is Gaussian |
| Density dependence | coefficient $\alpha$ (16) | strength multiplied by $(1 - 1/\Lambda)/(1 - 1/R)$ | yes: Beverton–Holt steps compose exactly |
| Noise in the growth draw | $p_1$, $\theta$ (15) | the values for one generation, applied to the month's draw | no: the noise from later generations within the month is left out |

- **$\xi$, $\varepsilon^A$ and $\kappa$ are defined per generation,** so that they mean the same at every temperature.
- **Assumptions:** within a month, the temperature is that month's, and the population is in its stable age distribution.
- **In a patch,** the conversions use the patch's $g$ and $R$ (6a). The table's "exact" holds when all the patch's pixels have the same temperature; otherwise the conversions are approximations.
- **When a month is exactly one generation,** $g = 1$ and every row reduces to the per-generation model of the sister repository.

### Dispersal: creep and jump

Dispersal is split into two processes by **what the human mobility data can resolve**, not by distance.

- **Jump** is movement by people between the admin-1 units of a country, and between countries.
  - **Volumes** come from models fitted to human mobility data at the data's own level. No human mobility is predicted below admin-1.
  - **Departure:** every mated female in a unit has the same probability of being carried, per generation.
  - **Arrival:** a carried female lands at random within its destination, in proportion to larval habitat. The destination is an admin-1 unit, or a whole country for a jump across a border. If it has no habitat at all, she dies.
- **Creep** is all movement below that resolution: adult flight, plus local human movement that carries mosquitoes by accident.
  - **One kernel:** creep is a single continuous distance kernel with an inferred scale $\xi$, in km per generation, which is $\xi \sqrt{g}$ over a month. It is not fitted to mobility data, and not split into flight and human parts.
  - **Borders:** creep ignores unit and country borders on purpose.
  - **Adults only, for now.** This is a stated limitation: the juvenile share of creep cannot be identified, which is not the same as being absent.

**Only mated females disperse.** The model has no juvenile stage to move. Its nearest quantity, the adults expected at the next census before density dependence ($J$, 15), is a month's descendants, so moving it would not convert carriage to the month: from crowded patches it would be overstated, by up to about 10 times. Their carriage by people is absorbed into the adult jump rate $\varepsilon^A$, which therefore means carriage of all stages, expressed per mated female ([#9](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/9#issuecomment-7573968458)). The sister repository, whose step is one generation, keeps juvenile dispersal.

Dispersing females do not die on the way. (In the sister model's notation, journey survival is $S^A = 1$.) Their survival to the first batch is charged at the destination, through its $\lambda$ and $p_1$. This is a simplification. On average it is the same as charging it before dispersal, because $S$ does not depend on temperature. Only the background survival differs, so a female's output can be off by up to about 20% between a cool patch and a warm one, and by 3% or less between warm patches.

The ingredients of dispersal are as follows.

**Habitat of a unit or country.** $L_u = \sum_{k \in u} L_k$, and the same for a destination $v$.

**Creep shares.** $\chi_{\ell k,t}$ is the share of creeping females in patch $\ell$ that end up in patch $k$ in month $t$, so $\sum_k \chi_{\ell k,t} = 1$. There is no separate parameter for leaving: $\chi_{\ell\ell,t}$ is the share that stays.
- **Scale.** $\xi$ is the standard deviation of a female's displacement along each axis of the grid, per generation. Over the month it is $\xi \sqrt{g_{\ell,t}}$, with the patch's $g$ from (6a).
- **From kernel to shares.** Females move between whole patches, so each displacement is a Gaussian one rounded to whole patches. The Gaussian is set so that, after rounding, the standard deviation of a female's displacement along each axis is exactly $\xi \sqrt{g_{\ell,t}}$, whatever the patch size. Without this adjustment, that distance would depend on patch size. This sets how far females move, not how variable the counts are: each creeping female moves independently (11).
- **Edges and gaps.** A female whose creep would take her out to sea, outside the modelled region, or into a patch with no habitat stays in her own patch. So creep loses no female. Creep crosses a gap in habitat only if a single month's move spans it, and where habitat is patchy, females move less on average than $\xi$ says. The alternative, kept as a switch, is that she searches: her move is redrawn until she reaches habitat. That spreads the mosquito faster ([note](docs/smallest_habitat/smallest_habitat.md)).
- **Shape.** The kernel is Gaussian. Only then is the conversion to the month, $\xi \sqrt{g}$, exact: many small Gaussian moves add up to a Gaussian.

**Probability of being carried.** For a mated female (superscript $A$, for adult) in patch $\ell$, over month $t$:

```math
P^A_{\ell,t} = 1 - \exp\left(-g_{\ell,t} \, \varepsilon^A \, \frac{V_{u(\ell)}}{L_{u(\ell)}}\right) \qquad\qquad (7)
```

$V_u$ is the unit's journey volume to other units and countries. $\varepsilon^A$ is the jump rate, which is inferred. The hazard per generation, $\varepsilon^A V_u / L_u$, is proportional to journeys per unit of habitat. It is the same for every mated female in the unit, and the probability saturates at 1 as journeys increase. Over a month the hazard is multiplied by the patch's generations per month, $g_{\ell,t}$ (6a). That is the same as $1 - (1 - P)^g$, with $P$ the probability per generation.

**Route shares.** $q_{uv}$ is the share of unit $u$'s journey volume that goes to destination $v$, so $\sum_{v \neq u} q_{uv} = 1$.

**Landing shares.** A carried mosquito that arrives in destination $v$ lands in patch $k$ of $v$ with probability $L_k / L_v$. If $v$ has no habitat ($L_v = 0$), she dies. People, not mosquitoes, decide where a jump goes, so nothing keeps her from being carried somewhere unsuitable. This is not the same as creep, where a female who would reach no habitat stays.

**Expected dispersal.** Put together, the expected share of mated females in patch $\ell$ that end up in patch $k$ in month $t$ is

```math
d^A_{\ell k,t} = \left(1 - P^A_{\ell,t}\right) \chi_{\ell k,t} \; + \; P^A_{\ell,t} \sum_{v \neq u(\ell)} q_{u(\ell) v} \, [k \in v] \, \frac{L_k}{L_v} \qquad\qquad (8)
```

where $`[k \in v]`$ is 1 if patch $k$ lies in destination $v$ and 0 otherwise. The first term is creep by those not carried, and the second is jump.

Each row of (8) sums to 1, less the share carried to destinations with no habitat. The simulation does not apply this matrix directly. It draws individuals as in (10)–(14), which have these expected shares plus extra variation.

**Computing.** The ingredients are built once per landscape. Only the parts that depend on parameters ($\chi$ on $\xi$; $L$ and the landing shares on $\zeta$; $P$ on $\varepsilon^A$ and $\zeta$) are updated for each parameter draw. Both $\chi$ and $P$ also depend on the patch's $g$ (6a), so they have up to 12 versions, one per calendar month, and they change with $s_J$ and $\zeta$ too ([#8](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/8)). The full dispersal design and its open decisions are in [#9](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/9).

### The update from one month to the next

**State.** $F_{k,t}$ and $M_{k,t}$ are the numbers of adult females and males in patch $k$ at the start of month $t$, counted as [one generation's emerging adults](#one-month-at-a-glance). Equations (9)–(17) take them to $F_{k,t+1}$ and $M_{k,t+1}$.

**Distributions used.**
- $\mathrm{Binomial}(n, p)$, $\mathrm{Multinomial}(n, \pi)$ and $\mathrm{Bernoulli}(p)$ have their usual meanings.
- $\mathrm{DirMult}(n; a)$ is a Dirichlet-multinomial draw of $n$ individuals over categories, with Dirichlet shape vector $a$: draw the shares from a Dirichlet distribution with shape $a$, then the counts from a multinomial with those shares. Every shape vector here is a concentration $\gamma$ times a vector of mean shares $\pi$. The larger $\gamma$, the closer the draw is to a plain multinomial. The smaller $\gamma$, the lumpier the draw, as if individuals moved in groups. With two categories, it is a beta-binomial draw.
- $\mathrm{NegBin}(\text{mean} = \mu, \text{size} = s)$ is a negative binomial with variance $\mu + \mu^2 / s$.

#### Mating

A female in patch $k$ is mated if the patch has at least one male, so the number of mated females is

```math
\tilde F_{k,t} = F_{k,t} \, [M_{k,t} > 0] \qquad\qquad (9)
```

- **Average mating failure is already in $\lambda$,** through $S$ (2): field females that never mate stay nulliparous, so the parity data count them. This step adds only what depends on the patch: a patch with no males, which happens in small populations.
- **It is the sister model's mating step in the limit $\beta \to \infty$.** There, a female is mated with probability $1 - \exp(-\beta M/F)$, where $\beta$ is the mating efficiency. The limit assumes that one male can mate every female in his patch, and $\beta$ no longer needs a value.
- **It barely depends on patch size.** A mother's sons and daughters emerge in the same patch, so her daughters usually find a male there even if she arrived alone. In tests, the chance that a line founded by 10 mated females lasts a year changed by about one percentage point or less between all of them sharing a patch and each having her own.
- **It is applied once a month,** from the sex ratio at the start of the month. That is right on average, because offspring sex is assigned afresh each generation. It misses chance shortages of males in later generations within the month, in very small lineages ([#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18#issuecomment-7573638973)).

#### Adult dispersal

Only mated females disperse. In each origin patch $\ell$ they are first split into those not carried by people, who creep, and those carried, who jump:

```math
\left(\tilde F^{\mathrm{creep}}_{\ell,t}, \ \tilde F^{\mathrm{jump}}_{\ell,t}\right) \sim \mathrm{DirMult}\left(\tilde F_{\ell,t}; \ \gamma_B(\tilde F_{\ell,t}) \left(1 - P^A_{\ell,t}\right), \ \gamma_B(\tilde F_{\ell,t}) \, P^A_{\ell,t}\right), \qquad \gamma_B(n) = \frac{n - B}{B - 1} \qquad\qquad (10)
```

The not-carried females are spread over destination patches $k$, including $k = \ell$ (staying), by the creep shares. $\chi_{\ell \cdot,t}$ is row $\ell$ of $\chi$ in month $t$, the vector of $\chi_{\ell k,t}$ over all $k$:

```math
\left(\tilde F^{\mathrm{creep}}_{\ell k,t}\right)_{k} \sim \mathrm{Multinomial}\left(\tilde F^{\mathrm{creep}}_{\ell,t}, \ \chi_{\ell \cdot,t}\right) \qquad\qquad (11)
```

The carried females are spread over destinations $v$ (other admin-1 units of the same country, and other countries) by the route shares of their unit:

```math
\left(\tilde F^{\mathrm{jump}}_{\ell v,t}\right)_{v \neq u(\ell)} \sim \mathrm{DirMult}\left(\tilde F^{\mathrm{jump}}_{\ell,t}; \ \gamma_B(\tilde F^{\mathrm{jump}}_{\ell,t}) \, q_{u(\ell) \cdot}\right) \qquad\qquad (12)
```

Those that reach destination $v$ land in its patches in proportion to habitat:

```math
\left(\tilde F^{\mathrm{jump}}_{\ell v k,t}\right)_{k \in v} \sim \mathrm{Multinomial}\left(\tilde F^{\mathrm{jump}}_{\ell v,t}, \ \left(L_k / L_v\right)_{k \in v}\right) \qquad\qquad (13)
```

The mated females in patch $k$ after dispersal are those that crept there, from any patch, plus those that jumped there:

```math
\bar F_{k,t} = \sum_{\ell} \left(\tilde F^{\mathrm{creep}}_{\ell k,t} + \sum_{v} \tilde F^{\mathrm{jump}}_{\ell v k,t}\right) \qquad\qquad (14)
```

with $\tilde F^{\mathrm{jump}}_{\ell v k,t} = 0$ when $k$ is not in $v$. Females carried to a destination with no habitat appear in no patch: they are lost.

**Carried females move in groups of $B$; creeping females move independently.**
- **What $B$ does.** The concentration $\gamma_B(n)$ makes a draw of $n$ females $B$ times as variable as a multinomial one, as if they moved in groups of $B$. With $B = 1$ the draw is multinomial. If $n \le B$, they all move together.
- **Why a group size.** It means the same at any patch size, because the variances of separate patches add up, as long as patches hold more than $B$ mated females. A fixed concentration does not: splitting a patch into smaller ones averages the lumps away.
- **After the journey,** each female lands on her own (13).
- **$B$ is fixed at 30.** This is an assumption, with no data behind it. Other values are to be tried in a sensitivity analysis.

#### Growth draw

Each mated female either contributes nothing to the next census or contributes a random number of adults, of both sexes, before density dependence. She contributes with probability $p_1 = \omega_0$ (2), the chance that she survives to lay her first batch. $S$ counts females that never lay, so $p_1$ counts them too. Given how many contribute, their total is negative binomial:

```math
\bar F^{+}_{k,t} \sim \mathrm{Binomial}\left(\bar F_{k,t}, \ p_{1,k,t}\right), \qquad J_{k,t} \sim \mathrm{NegBin}\left(\text{mean} = \frac{\lambda_{k,t}}{p_{1,k,t}} \, \bar F^{+}_{k,t}, \ \text{size} = \theta_{k,t} \, \bar F^{+}_{k,t}\right) \qquad\qquad (15)
```

$`\bar F^{+}_{k,t}`$ is the number of mated females that contribute, and $J_{k,t}$ the adults at the next census in patch $k$, before density dependence. With no contributing females, $J_{k,t} = 0$. The mean is unchanged: $E[J_{k,t}] = \lambda_{k,t} \bar F_{k,t}$. Females take the values of the patch they dispersed to. In the sister model this step draws a brood of juveniles with a fixed dispersion; here $J$ counts adults, and $\lambda$, $p_1$ and $\theta$ change from month to month.

**Where the noise comes from** ([#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18#issuecomment-7608899159)). $\lambda$ is the deterministic part: $\omega_0$ is already in its mean, and the draw only makes its randomness explicit. Most of the variance of the real process is a zero that can be named. At 18–34 °C with $s_J = 0.2$, 0.70–0.74 of new females leave no daughters, almost all (0.70–0.71) because they do not survive to lay their first batch, never laying included. That zero is drawn explicitly, and the negative binomial carries the rest.
- **$p_1 = \omega_0$** is 0.24–0.30 at 16–36 °C, and 0.29–0.30 at 18–34 °C.
- **$\theta$ is the spread among females that contribute, over one generation:** how many batches a female lives to lay, the eggs in each batch and which eggs become adult daughters. It is $m^2 / (v - m)$, from the mean $m$ and variance $v$ of her daughters: 1.6–2.5 at 16–36 °C.
- **Both come from temperature alone.** Neither depends on $s_J$: thinning the eggs by survival leaves $\theta$ unchanged. Nothing is fitted to a target, so months with $R \le 1$ need no special case.
- **What the draw leaves out:** within the same month, her daughters' own chance of dying or never laying. It is in the mean but not in the spread, because $p_1$ and $\theta$ describe one generation. So lines die out slightly too rarely at low $s_J$. A single founder dies out with chance 0.70–0.71, against 0.74–0.75 from the life table, at 24–32 °C with $s_J = 0.2$. At $s_J = 1$ the two are within about 0.01.

#### Density dependence

Density dependence comes from larvae competing for larval habitat. The model does not track larvae: it computes only the result of that competition for the adult census. The adults at the next census are thinned from $J_{k,t}$ in a Beverton–Holt form:

```math
\hat N_{k,t} \sim \mathrm{Binomial}\left(J_{k,t}, \ \frac{1}{1 + \alpha_{k,t} J_{k,t}}\right), \qquad \alpha_{k,t} = \frac{\kappa}{L_k} \cdot \frac{1 - 1/\Lambda_{k,t}}{1 - 1/R_{k,t}} \qquad\qquad (16)
```

$\hat N_{k,t}$ is the number of adults at the next census, before sex assignment. The share of $J_{k,t}$ that is kept falls as $J_{k,t}$ grows. The expected number kept, $J_{k,t} / (1 + \alpha_{k,t} J_{k,t})$, rises with $J_{k,t}$ but never exceeds $1 / \alpha_{k,t}$. The density-dependence coefficient $\kappa$, defined per generation, is fixed by the adults that the smallest habitat has room for (1a). It is divided by the patch's larval habitat $L_k$ because that is the habitat larvae compete for: density dependence is weaker where there is more habitat, so, other things being equal, patches with more habitat hold more mosquitoes.

**Conversion to the month.** $\kappa / L_k$ is the strength of density dependence in one generation. A month holds several generations, each with its own density dependence, and Beverton–Holt steps compose exactly into one Beverton–Holt step. So the month's strength is the generation's times $(1 - 1/\Lambda_{k,t})/(1 - 1/R_{k,t})$, where $\Lambda_{k,t}$ is the monthly growth factor (18) and $R_{k,t}$ the patch's net reproductive number (6a).
- **Size of the factor:** 1.00–1.07 at 20–32 °C when $s_J = 1$, 1.00–1.74 when $s_J = 0.1$, and 0.23–0.49 at 16 °C. It tends to $g$ as $R$ tends to 1.
- **The equilibrium is the generation model's.** In constant conditions, without dispersal or noise, a patch settles at $(1 - \sigma)(1 - 1/R_{k,t}) L_k / \kappa$ mated females, whatever the step length. With the males, that is a share $1 - 1/R_{k,t}$ of its room (1a).

#### Sex assignment

```math
M_{k,t+1} \sim \mathrm{Binomial}\left(\hat N_{k,t}, \ \sigma\right), \qquad F_{k,t+1} = \hat N_{k,t} - M_{k,t+1} \qquad\qquad (17)
```

$\sigma$ is the share of new adults that are male, fixed at 0.5.
- **Eggs are 1:1.** Males are XY, and Fisher's principle keeps parents investing equally in sons and daughters.
- **Emergence is 1:1 only if larvae of both sexes survive equally.** A mother's investment ends when she lays, so larval deaths do not shift the egg ratio, but they can shift the emergence ratio. The juvenile survival used here (DAS, $p_{LA}$) comes from larval counts that do not record sex, so equal survival is assumed.
- **The data agree when larvae are not crowded.** *An. stephensi* larvae reared one per cell gave 152 males of 318 adults (0.48; Fazeli-Dinan et al. 2022, Table 2, three water treatments pooled).
- **Larvae reared in groups gave a male bias.** Larvae reared in groups at several densities, some with *Aedes aegypti*, gave 247 males of 423 (0.58; Evans et al. 2021, all temperatures and densities pooled). That may mean female larvae die more under competition. If so, the effect belongs in density dependence (16), and it would act in crowded patches, not at the low densities that decide invasion.

### Persistence

The legacy model had a fixed carrying capacity $K_k$ for each patch. This model has none. A patch has a fixed amount of room (1a), but how full it gets depends on its growth (16). Whether it can hold a population at all is decided by its growth over a year, as follows.

The monthly growth factor of patch $k$ in month $t$ is

```math
\Lambda_{k,t} = (1 - \sigma) \, \lambda_{k,t} \qquad\qquad (18)
```

$\Lambda_{k,t}$ is the expected number of mated females at the next census per mated female, when the population is small, so that density dependence is negligible, and without dispersal. A mated female contributes $\lambda_{k,t}$ adults to the next census, a share $1 - \sigma$ of them female, and at a normal sex ratio all of them are mated (9). For a single pixel it is $e^{r d_m}$. It is not $R$ (3), which is per biological generation, nor the malaria transmission number $R_0$.

A patch can hold a population over the year if its monthly growth factors over the $G$ months of a year multiply to more than 1:

```math
\prod_{t=1}^{G} \Lambda_{k,t} > 1 \qquad\qquad (19)
```

For a single pixel this is the same as $\sum_m r_m d_m > 0$: the daily growth rate, averaged over the year, is positive. Without noise, the model settles into a cycle that repeats every $G$ months.

### Initial state and introductions

The model's grid covers Africa only, so the native range of *An. stephensi* lies outside the model's domain. Every patch starts empty, and the mosquito has to be brought in.

**Interim rule: one introduction.** It lets the simulator run until the full model of introductions is settled in [#3](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/3).
- **Where:** the patch that holds the port of Djibouti. The place is fixed.
- **When:** the start of month $t_0$, which is inferred and can be any month of the year. Djibouti's hottest month is unsuitable, but founders that arrive in a cooler one can establish long before they are first found.
- **How many:** $N_0$ females and $N_0$ males, with $N_0$ inferred. They count as newly emerged adults, like all others in the model, so the females mate if at least one male is there (9).

### Detection

Detection is the simulator's observation step. It is adapted from the legacy model, and now driven by simulated abundance. It is no longer evaluated as a likelihood: under SBI, the simulator draws detections instead.

**Only recorded searches count.** The World Health Organization Malaria Threats Map (WHO MTM) lists where and when people looked for invasive *An. stephensi*, and whether they found it. Each site $i$ and year $y$ with a record is one search. Africa has 269 searches at 249 sites, from 2012 to 2025: 119 found the mosquito and 150 did not (file last updated by WHO on 29 January 2026). The simulator draws an outcome for each of them, and nothing for other places and years.
- **A non-detection means that someone looked and did not find it.** The legacy model treated every site as searched in every year, and added background points as non-detections. The records do not support that: 231 of the 249 sites have a record in one year only.
- **The first detection at a site is not when the mosquito arrived.** Of the 107 sites where it was found, 106 were positive in their first year of record. So the year says that it was there by then.
- **Where and when people searched is taken as given.** This assumes that the choice followed what was already known, not mosquitoes that nobody had reported.
- **Failed searches are missing from some countries.** All 34 searches in Sudan and Djibouti found it, probably because failed ones went unreported ([open question 14](#open-questions)). Elsewhere they are reported, for example 46 in Nigeria.
- **Misplaced sites are corrected.** Two sources mixed up units, which put 20 sites 17–101 km from where they should be (one of them over 400 km in the latest file). `R/functions/detection_records.R` lists each correction and its reason. One failed search is left out, because its position is wrong and cannot be recovered ([#36](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/36)).
- **A search that runs into a later year counts in the year it started** (26 of the 566 records).

$k(i)$ and $c(i)$ are the patch and the pixel that contain site $i$.

**Adults at a search site.** A patch's adults are shared out over its pixels in proportion to habitat times the effective growth, and site $i$ gets the share of its pixel:

```math
A_{i,t} = N_{k(i),t} \, w_{i,t}, \qquad w_{i,t} = \frac{f_{c(i),m(t)} \, h_{c(i)}}{\sum_{c \in k(i)} f_{c,m(t)} \, h_c} \qquad\qquad (20)
```

$N_{k,t} = F_{k,t} + M_{k,t}$ is the number of adults in patch $k$ at the start of month $t$. $f$ is the same effective growth that sets $\lambda$ in (6). If $f$ is zero in every pixel of a patch in some month, the weights fall back to habitat alone, $h_{c(i)} / L_{k(i)}$.

**Probability that a search finds it.**

```math
p_{i,y} = 1 - \exp\left(-\rho \, \frac{1}{G} \sum_{t \in y} A_{i,t}\right) \qquad\qquad (21)
```

The sum runs over the months $t$ in year $y$, so $\frac{1}{G} \sum_{t \in y} A_{i,t}$ is the year's mean number of adults at the site. The form is the probability of at least one event when events happen at rate $\rho$ per adult. The detection rate $\rho$ is inferred and lies between 0 and 1. It is the same for every search, so differences in effort between searches are ignored. It is per adult that emerges in a generation, as everywhere in the model. Per adult alive on the day of the search it would be about 4.5 times higher, and that ratio barely changes with temperature ([which adults the model counts](#one-month-at-a-glance)).

**Search outcomes.** For each recorded search,

```math
D_{i,y} \sim \mathrm{Bernoulli}(p_{i,y}) \qquad\qquad (22)
```

$D_{i,y}$ is 1 if the search at site $i$ in year $y$ finds the mosquito, and 0 if it does not. The simulator returns one outcome per search, in the same order as the observed ones.

## Symbols

Role says where a value comes from:
- **data input:** read from data;
- **fixed plug-in:** a fixed value or function, chosen or estimated outside this model;
- **inferred:** a parameter to be estimated by SBI;
- **derived:** computed from other symbols;
- **simulated:** a random quantity drawn by the simulator.

Statuses marked "open" are still to be decided.

**Indices and units**

| Symbol | Meaning | Units or range | Indexed by | Role |
|:--|:--|:--|:--|:--|
| $t$ | Time step: one calendar month | integer | — | index |
| $m(t)$ | Calendar month of step $t$ | 1 to 12 | $t$ | derived |
| $d_m$ | Days in month $m$: the step length | 28 to 31 | $m$ | fixed plug-in |
| $y$ | Calendar year; $t \in y$ means the months in year $y$ | year | — | index |
| $y_0$ | First year of the simulation | year | — | fixed plug-in |
| $G$ | Time steps per year | 12 | — | fixed plug-in |
| $k$, $\ell$ | Patch: a grid cell with its own population, one pixel in the final model. $\ell$ is the origin in dispersal | — | — | index |
| $c$ | Pixel: a 12.8 km² square of the equal-area grid | — | — | index |
| $u$, $v$ | Admin-1 unit, or a whole country when it is a destination across a border. $u$ is the origin | — | — | index |
| $u(\ell)$ | Admin-1 unit containing patch $\ell$ | — | $\ell$ | data input |
| $i$ | Search site: a WHO MTM location in Africa | — | — | index |
| $k(i)$, $c(i)$ | Patch and pixel containing site $i$ | — | $i$ | data input |

**Environment and growth**

| Symbol | Meaning | Units or range | Indexed by | Role |
|:--|:--|:--|:--|:--|
| $a_c$ | Pixel area, the same for every pixel | 12.8 km² | — | fixed plug-in |
| $x_c$ | Built volume of pixel $c$: all its buildings above ground, 2020 (1) | m³, ≥ 0 | $c$ | data input |
| $x_{\min}$ | Smallest built volume that counts as habitat (1) | 1,000 m³ per pixel | — | fixed plug-in (assumed) |
| $C_{\min}$ | Adults, both sexes, that the smallest habitat has room for (1a) | 30 | — | fixed plug-in (assumed) |
| $\zeta$ | How fast habitat grows with built volume (1) | ≥ 0 | — | inferred |
| $h_c$ | Larval habitat of pixel $c$ (1) | area; 0, or at least $a_c$ | $c$ | derived |
| $L_k$ | Larval habitat of patch $k$ (1) | area, ≥ 0 | $k$ | derived |
| $L_u$, $L_v$ | Larval habitat of a unit or country, the sum of $L_k$ over its patches | area, ≥ 0 | $u$, $v$ | derived |
| $T$ | Monthly mean air temperature | °C | $c$, $m$ | data input |
| MDR, DAS | Life-history functions fitted to lab data (see [Glossary](#glossary)) | see Glossary | functions of $T$ | fixed plug-in |
| $a_1(T)$ | Age at the first egg batch, from emergence | days | $T$ | fixed plug-in |
| $\tau(T)$ | Days between later batches | days, ≥ 2 | $T$ | fixed plug-in |
| $S$ | Field survival per egg-laying cycle, failure to lay included (2) | 0.31 | — | fixed plug-in |
| $\omega_{\mathrm{lab}}(a; T)$ | Background survival: lab survival to age $a$ (2) | 0 to 1 | $a$, $T$ | fixed plug-in |
| $\omega_k(T)$ | Survival to the $k$-th batch (2) | 0 to 1 | $k$, $T$ | derived |
| $b(T)$ | Batch size: mean eggs per batch of a female that lays (3) | eggs, > 0 | $T$ | fixed plug-in |
| $p_{LA}(T)$, $D_J(T)$ | Lab survival from first instar to adult, $\mathrm{DAS}^{1/\mathrm{MDR}}$, and its duration, $1/\mathrm{MDR}$ (3), (4) | 0 to 1; days | $T$ | derived |
| $D_E(T)$ | Duration of the egg stage, $0.19 D_J$ (4); the share 0.19 is fixed, with 0.12 as a lever | days | $T$ | derived |
| $s_J$ | Juvenile field survival factor: egg hatch times the field shortfall in juvenile survival (3) | 0 to 1 | — | inferred |
| $R$ | Net reproductive number: adult daughters per newly emerged female over her life, without density dependence (3); for a patch (6a) | ≥ 0 | $c$, $m$; $k$, $t$ for a patch | derived |
| $r$ | Intrinsic growth rate (4) | per day | $c$, $m$ | derived |
| $f_{c,m}$ | Effective growth of a pixel (4): expected adults, both sexes, at the next census per mated female, without density dependence | ≥ 0 | $c$, $m$ | derived |
| $f_1$ | $f$ at $s_J = 1$ | ≥ 0 | $c$, $m$ | fixed plug-in, computed from inputs |
| $T_g$, $g$ | Generation time, and biological generations per month (5); $g$ for a patch (6a) | days; ≥ 0 | $c$, $m$; $k$, $t$ for a patch | derived |
| $\lambda_{k,t}$ | Effective growth of a patch (6) | ≥ 0 | $k$, $t$ | derived |

**Dispersal**

| Symbol | Meaning | Units or range | Indexed by | Role |
|:--|:--|:--|:--|:--|
| $\xi$ | Creep scale, mated females; $\xi \sqrt{g}$ over a month | km per generation | — | inferred |
| — | Creep kernel shape | Gaussian | — | fixed plug-in |
| $\chi_{\ell k,t}$ | Share of the creeping females of patch $\ell$ that end up in patch $k$ in month $t$; $\chi_{\ell\ell,t}$ is staying, which includes moves that led to no habitat or off the land | 0 to 1; each row sums to 1 | $\ell$, $k$, $t$ | derived |
| $V_u$ | Journey volume from unit $u$ to other units and countries | journeys, ≥ 0 | $u$ | data input (from mobility models) |
| $q_{uv}$ | Share of $u$'s journey volume going to $v$ | 0 to 1; each row sums to 1 | $u$, $v$ | data input (from mobility models) |
| $\varepsilon^A$ | Jump rate: carriage of all stages by people, per mated female per generation (7) | ≥ 0 | — | inferred |
| $P^A_{\ell,t}$ | Probability that a mated female in patch $\ell$ is carried in month $t$ (7) | 0 to 1 | $\ell$, $t$ | derived |
| $B$ | Group size: how many mated females are carried together, in effect (10), (12) | 30 | — | fixed plug-in (assumed) |
| $\gamma_B(n)$ | Dirichlet concentration that makes $n$ females move as if in groups of $B$ (10) | ≥ 0 | — | derived |
| $d^A_{\ell k,t}$ | Expected share of mated females moving from $\ell$ to $k$ in month $t$ (8) | 0 to 1; each row sums to 1, less the share carried to destinations with no habitat | $\ell$, $k$, $t$ | derived |
| $S^A$ | Survival during dispersal (sister-model notation) | 1 | — | fixed plug-in |

**Population dynamics**

| Symbol | Meaning | Units or range | Indexed by | Role |
|:--|:--|:--|:--|:--|
| $F_{k,t}$, $M_{k,t}$ | Adult females and males at the start of month $t$, counted as one generation's emerging adults | count | $k$, $t$ | simulated (state) |
| $N_{k,t}$ | Adults, $F_{k,t} + M_{k,t}$ | count | $k$, $t$ | simulated |
| $\tilde F_{k,t}$ | Mated females: all females if the patch has a male, otherwise none (9) | count | $k$, $t$ | simulated |
| $`\tilde F^{\mathrm{creep}}_{\ell,t}`$, $`\tilde F^{\mathrm{jump}}_{\ell,t}`$ | Mated females in $\ell$ that are not carried, and that are carried (10) | count | $\ell$, $t$ | simulated |
| $\tilde F^{\mathrm{creep}}_{\ell k,t}$ | Not-carried mated females moving from $\ell$ to $k$ (11) | count | $\ell$, $k$, $t$ | simulated |
| $\tilde F^{\mathrm{jump}}_{\ell v,t}$ | Carried mated females going from $\ell$ to destination $v$ (12) | count | $\ell$, $v$, $t$ | simulated |
| $\tilde F^{\mathrm{jump}}_{\ell v k,t}$ | Of those, the ones landing in patch $k$ of $v$ (13) | count | $\ell$, $v$, $k$, $t$ | simulated |
| $\bar F_{k,t}$ | Mated females in $k$ after dispersal (14) | count | $k$, $t$ | simulated |
| $p_{1,k,t}$ | Chance that a mated female contributes to the next census: she survives to lay her first batch, $\omega_0$ (15) | 0 to 1; about 0.24 to 0.30 | $k$, $t$ | derived from the life table |
| $\bar F^{+}_{k,t}$ | Mated females in $k$ that contribute (15) | count | $k$, $t$ | simulated |
| $\theta_{k,t}$ | Size of the growth draw per contributing female: the spread among females that lay, over one generation (15) | > 0; about 1.6 to 2.5 | $k$, $t$ | derived from the life table |
| $J_{k,t}$ | Adults at the next census in $k$, both sexes, before density dependence (15) | count | $k$, $t$ | simulated |
| $\kappa$ | Density-dependence coefficient, per generation (1a), (16) | 0.43 km² per adult | — | derived from $a_c$ and $C_{\min}$ |
| $\alpha_{k,t}$ | Strength of density dependence in patch $k$ over month $t$ (16) | > 0; per adult | $k$, $t$ | derived |
| $\hat N_{k,t}$ | Adults at the next census, after density dependence (16) | count | $k$, $t$ | simulated |
| $\sigma$ | Sex ratio: share of new adults that are male (17) | 0.5 | — | fixed plug-in |
| $\Lambda_{k,t}$ | Monthly growth factor: mated females at the next census per mated female, at low density, without dispersal (18) | ≥ 0 | $k$, $t$ | derived |
| $t_0$ | Month of the introduction (interim rule) | month | — | inferred |
| $N_0$ | Females introduced; as many males arrive with them (interim rule) | count | — | inferred |
| — | Place of the introduction (interim rule) | Djibouti | — | fixed plug-in |

**Detection**

| Symbol | Meaning | Units or range | Indexed by | Role |
|:--|:--|:--|:--|:--|
| $w_{i,t}$ | Share of patch $k(i)$'s adults allocated to site $i$ (20) | 0 to 1 | $i$, $t$ | derived |
| $A_{i,t}$ | Adults allocated to site $i$ (20) | ≥ 0 | $i$, $t$ | simulated |
| $\rho$ | Detection rate per adult at the site, per search (21); adults as counted for $F$ and $M$ | 0 to 1 | — | inferred |
| $p_{i,y}$ | Probability that a search at site $i$ in year $y$ finds the mosquito (21) | 0 to 1 | $i$, $y$ | derived |
| $D_{i,y}$ | Outcome of the search at site $i$ in year $y$ (22) | 0 or 1 | recorded searches $i$, $y$ | simulated; compared with the data |

**Notation**
- $`[\,\cdot\,]`$ is 1 if the statement inside is true and 0 otherwise.
- $\chi_{\ell \cdot,t}$ and $q_{u \cdot}$ are rows of $\chi$ and $q$: the vectors of $\chi_{\ell k,t}$ over $k$, and of $q_{uv}$ over $v$.

## Glossary

| Abbreviation | Meaning |
|:--|:--|
| admin-1 | First-level administrative unit of a country, such as a province, state or region |
| DAS | Daily aquatic survival: the daily probability that a larva or pupa survives, as a function of temperature |
| DirMult | Dirichlet-multinomial distribution |
| GHSL | Global Human Settlement Layer, the source of built volume, $x_c$ |
| HMC | Hamiltonian Monte Carlo, the sampler used to fit the legacy model |
| MDR | Mosquito development rate: the inverse of the development time from first instar to adult, per day, as a function of temperature |
| NegBin | Negative binomial distribution, given by its mean and size |
| PEA | Probability of survival to adult, $\mathrm{DAS}^{1/\mathrm{MDR}}$, from the first instar for *An. stephensi*; written $p_{LA}$ here |
| SBI | Simulation-based inference |
| SDM | Species distribution model |
| TerraClimate | A global gridded dataset of monthly climate at 1/30° resolution (a name, not an abbreviation) |
| WHO MTM | World Health Organization Malaria Threats Map, the source of the detection records |

## Open questions

The whole model description is provisional. These points are still open.

**Climate and growth** (see [#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18); a question handed on to another issue names it)
1. **Hot and cold months: decided.** Months outside 16–36 °C are clamped to the nearer edge, at both ends (see "Decided since, for this repository" below). Kept here so that the other questions keep their numbers.
2. **A prior for $s_J$** on $(0, 1]$. It includes egg hatch, and no *An. stephensi* field estimate exists ([#22](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/22)).
3. **The age at the first batch, $a_1(T)$,** rests on two temperatures in one insectary study, and it sets the generation time. More sources are being sought ([#23](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/23)).
4. **Fixed curves ignore their own uncertainty.** Only the posterior-mean life-history curves are saved ([#16](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/16)), and the saved MDR curve uses draws from one MCMC chain only ([#15](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/15)).
5. **Are the current lab fits good enough?** Another search for recent lab studies is planned before relying on them (see "Basis for $\lambda$" under [Seasonal effective growth](#seasonal-effective-growth), and [#23](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/23)).
6. **Monthly mean or hourly temperature.** Should $f_{c,m}$ use the monthly mean air temperature, or average over the hours of the month? This is tested in [#7](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/7).
7. **Patch values of $p_1$ and $\theta$.** How to aggregate them from pixels to patches; the rule for $g$ and $R$ is decided (6a). Also whether to smooth $\theta$, which now steps where the nearest lab temperature changes (between 22 and 23, 26 and 27, 30 and 31, and 34 and 35 °C). Now in [#25](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/25).
8. **Detection weights with the new $f$** (20). $f$ is a monthly growth factor that compounds over generations, and it depends on $s_J$, so it varies much more between pixels than abundance does. At $s_J = 1$ it is about 6 times higher at 24 °C than at 20 °C. The equilibrium abundance under (16) is proportional to $L_k (1 - 1/R_{k,t})$ instead, which differs by only 2% between those temperatures. Should the weights use something closer to abundance? Now in [#25](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/25).

**Dispersal** (see [#9](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/9))

9. **Group size of carried females, $B$: decided.** It is fixed at 30, an assumption (see "Decided since, for this repository" below). Kept here so that the other questions keep their numbers.
10. **Creep kernel shape: decided.** It is Gaussian (see "Decided since, for this repository" below). Kept here so that the other questions keep their numbers.

**Scope and resolution**

11. **Introductions.** The model has one, at Djibouti, as an interim rule. Whether there were several, where, and how to infer them is left to [#3](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/3).
12. **Resolution.** The aim is one patch per pixel, with a readable reference version in R and a faster version for GPUs ([#29](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/29)). In R, 21 years over the whole of Africa take 70 to 80 minutes on pixels, for 1.1 billion adults. Whether the GPU version is fast enough for inference is not known yet. Monthly steps are decided for this repository; whether it can share one clock with the sister repository is discussed in [#21](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/21).

**Detection data**

13. **Search sites in unsuitable climate: decided.** They are kept (see "Decided since, for this repository" below). Kept here so that the other questions keep their numbers.
14. **Failed searches that went unreported.** All 34 searches in Sudan and Djibouti found the mosquito, and Kenya reports one failed search against 21 that found it. Taken as they are, these records make it look too common or too easy to find there. The likely answers are to model how searches get reported, or to give these records less weight ([#22](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/22)).
15. **A prior for $\rho$.** The placeholder is borrowed from the legacy model. It decides how much the searches can say about $\zeta$: many adults that are hard to find look like few that are easy to find ([note](docs/smallest_habitat/smallest_habitat.md), [#22](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/22)).

**Decided in the same discussion**
- **Detection weights use $f$.** This drops the legacy mechanistic abundance surface from `R/map_mechanistic_suitability.R` from the model altogether. $f$ itself is computed in [#6](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/6).

**Decided since, for this repository**
- **Effective growth from a per-cycle life table** (2)–(6), at air temperature, with field survival $S$ fixed and $s_J$ inferred in place of $\psi$. Humidity is a sensitivity analysis only ([#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18)).
- **Monthly steps,** with quantities defined per generation converted to the month ([Step length](#step-length)).
- **The patch's $g$ is weighted by habitat and growth, and its $R$ is $\Lambda^{1/g}$** (6a) ([#25](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/25)).
- **The egg stage lasts a fixed share of $D_J$,** 0.19, with 0.12 as a lever (4). Only its duration is added; egg survival is in $s_J$ ([#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18)).
- **The noise in the growth draw comes from survival and laying** (15). $p_1$ and $\theta$ come from the life table; nothing is fixed, inferred or fitted to a target.
- **Mating needs only one male in the patch;** average mating failure is in $f$ (9).
- **Failure to lay is counted in $S$,** not as a separate lab share (2), (3). Field females that never lay stay nulliparous, so the parity data behind $S$ already count them ([#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18)).
- **Months outside 16–36 °C are clamped to the nearer edge, at both ends** (open question 1; [#18](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/18)).
  - **What it means.** With $s_J = 1$, the monthly growth factor $e^{30.4 r}$ is 1.0 at 16 °C and 0.34 at 36 °C, against 80 at 24 °C and 302 at 28 °C. Cold months are damped rather than lethal, because their generations are long, but one very hot month can remove most of a patch's population. The model has no diapause or aestivation.
  - **Why not raise the lab curves.** The records do not call for it. No detection falls in a month above 36 °C, and with the clamp the populations recorded on Sudan's Red Sea coast dip through the hot months and recover (see "Months outside 16–36 °C" under [Seasonal effective growth](#seasonal-effective-growth)). If hot months ever need to be milder, the lever is buffered habitat, where the larvae were found, not a raised lab curve. Detection data cannot tell the two apart (`notes.md`). Buffered habitat is not modelled, and will be taken up only if the clamp proves to be a problem.
  - **A recruitment limit at 15 °C** stays recorded as a future option (see "Months outside 16–36 °C" under [Seasonal effective growth](#seasonal-effective-growth)).
- **Carried females move in groups of $B = 30$; creeping females move independently** (10)–(12) ([#30](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/30)). This replaces three Dirichlet concentrations, which changed meaning with patch size and had no data to set them. The value of $B$ is an assumption too.
- **Only recorded searches count as data** (21), (22) ([#22](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/22)). Background points, the detection density $e_i$ and its slope $\delta_1$ are dropped: they stood in for where people search.
- **Search sites in unsuitable climate are kept.** The legacy model dropped them (`R/an_stephensi_suitability_spread.R:92`). A search that finds nothing there is informative, mainly about $s_J$ and the life table near the thermal limits. The risk is a detection where the model can hold no population, which would pull the fit. That does not happen at the sites in the data for $s_J \ge 0.2$ ([#22](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/22)).
- **Larval habitat comes from built volume alone** (1) ([#38](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/38)). A pixel needs 1,000 m³ to have any, and that much has room for 30 adults, so $\kappa$ is fixed (1a). $\zeta$ is now a single exponent. The legacy model's other two covariates, tasselled-cap brightness and wetness, are dropped. If rural sites turn out to need it, natural water would come back as a separate term.
- **Adults are counted as those that emerge in a generation** ([One month at a glance](#one-month-at-a-glance)), not those alive at one moment. The 30 adults of the smallest habitat rest on this.
- **The creep kernel is Gaussian** (8) ([#9](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/9)).
- **Creep does not enter patches with no habitat** ([#38](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/38)). The female stays in her own patch, as at the coast.
- **Jumps can end where there is no habitat, and the females then die** (13) ([#38](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/38)). This has no parameter. It applies only to destinations with no habitat at all: no country, but perhaps a few admin-1 units. No share is lost on arrival elsewhere, because the jump rate $\varepsilon^A$ would absorb it: the two could not be told apart ([note](docs/smallest_habitat/smallest_habitat.md)).
- **No juvenile dispersal;** the adult jump rate absorbs carriage of all stages ([#9](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/9)).
