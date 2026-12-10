# *Anopheles stephensi* range expansion in Africa.

This project maps the potential distribution and spread of *Anopheles stephensi* into Africa, updating previous work by [Sinka and colleagues (2020)](https://doi.org/10.1073/pnas.2003976117)

[Methods (legacy)](methods.md): notes on the earlier, deterministic spread model, which is being replaced. The new model is described [below](#model-description).

## Project status

The aim is unchanged: a mechanistic, dynamic species distribution model (SDM) for the invasive malaria vector *An. stephensi* in Africa. What is changing is the population model behind it.

- **Kept from the earlier work:**
  - **the mechanistic climate component.** Life-history traits measured in the lab (development, egg laying and survival, as functions of temperature and humidity) are evaluated on microclimate to give a monthly measure of how well the climate supports the mosquito;
  - **the detection model.** It describes how first detections of *An. stephensi* come to be recorded.
- **Being built:** a stochastic, discrete-generation metapopulation model, adapted from the sister repository [idem-lab/wolbachia-stephensi-sim](https://github.com/idem-lab/wolbachia-stephensi-sim). Its dispersal is rebuilt here as two processes, *creep* and *jump*, and will later be shared back with the sister repository. The model is specified [below](#model-description). It is not implemented yet.
- **Being replaced:** the earlier deterministic dynamic range model, written in the R package [greta](https://greta-stats.org) and fitted by Hamiltonian Monte Carlo (HMC). Its code (`R/an_stephensi_suitability_spread.R`) stays in the repository for reference.
- **Later: inference.** A stochastic model like this one cannot be fitted with HMC. It will be fitted, and used for prediction, with amortised simulation-based inference (SBI) in the Python library [BayesFlow](https://bayesflow.org). In amortised SBI, a neural network is trained once on many simulated datasets and then maps observed data to the posterior of the parameters. So the model is written as a simulator: a function from parameter values to simulated detection data.

The scripts in `R/` are standalone and run top to bottom. Most of them belong to the inherited components or to the earlier model.

## Model description

> [!NOTE]
> **The maths below is provisional.** The maintainers have agreed it provisionally, for discussion before the model is coded, and it may change. Open questions are collected in [Open questions](#open-questions). The working discussion is in issue [#5](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/5).

Every symbol is explained where it first appears and listed again in [Symbols](#symbols). Abbreviations are spelled out in the [Glossary](#glossary). Equations are numbered (1) to (26).

### Overview

The model follows wild-type *An. stephensi* only: it has no Wolbachia, cytoplasmic incompatibility or maternal transmission. It is a metapopulation model: the landscape is divided into patches, each holding its own counts of adult females and males. Time moves in discrete, synchronous generations, and the population updates are random draws, so two runs with the same parameters give different outcomes.

- **Climate** enters through a monthly effective fecundity: how many adult offspring a mated female produces in a generation when there is no crowding.
- **Larval habitat** sets how strongly juveniles compete. It also enters jump dispersal: the probability of being carried by people, and where carried mosquitoes land.
- **Spread** happens by dispersal, as creep and jump.
- **Detection** turns the simulated populations into simulated records of first detection, in the same format as the observed records.

**Relation to the sister model.** The model is a wild-type-only version of the model in [idem-lab/wolbachia-stephensi-sim](https://github.com/idem-lab/wolbachia-stephensi-sim) (its README, "Model definition"). It keeps that model's order of events and its probability distributions, drops every Wolbachia term, adds seasonality, and rebuilds dispersal as creep and jump. Compared with the sister model:
- **changed:** adult dispersal (9)–(13), the brood step (14), where effective fecundity now changes from generation to generation, juvenile dispersal (15)–(18), and the annual detection probability (25);
- **as in the sister model:** mating (7)–(8), juvenile competition (19), sex assignment (20) and the detection draws (26).

### Space and time

The model uses three kinds of spatial unit.

- **Patches,** indexed by $k$ and $\ell$, are the cells of a 50 km grid over Africa, taken from the sister repository. They hold the population dynamics.
  - Patch size is a modelling choice. Smaller patches mean less mixing within each patch, but more computing.
  - 50 km is the baseline. Smaller patches will be explored after the first test runs.
- **Pixels,** indexed by $c$, are the cells of the grid of TerraClimate, a global dataset of monthly climate: 1/24°, about 4 km at the equator. They hold the environment and the detection points:
  - the climate shape $f$ (2), which measures how well each month's climate supports reproduction, is computed on this grid;
  - the larval habitat covariates are aggregated to it;
  - the detection weights (24) share a patch's adults out over its pixels.

  Pixel size is set by the data: going finer than the inputs adds nothing. Every pixel belongs to exactly one patch.
- **Admin-1 units,** indexed by $u$ and $v$, are the first-level administrative units of each country (provinces, states or regions). They are used only for jump dispersal. A jump goes from the unit of the origin patch to another unit of the same country, or to another country as a whole. So a destination $v$ is either an admin-1 unit or, across a border, a whole country. $u(\ell)$ is the admin-1 unit that contains patch $\ell$.

**How patches and pixels connect.** Pixels set each patch's effective fecundity $\lambda_{k,t}$ (3) and larval habitat $L_k$ (1) by aggregation. A patch's adults go back down to pixels only for detection (24). If patches shrank to pixel size, the two grids would merge and the detection weights would all equal 1.

This two-grid design is provisional.

**Time.** One time step is one generation. There are $G = 12$ generations per year, one per calendar month; this could change later. Generation $t$ covers the interval $`[y_0 + t/G,\ y_0 + (t+1)/G)`$, where $y_0$ is the first year of the simulation. With $G = 12$, each generation is exactly one calendar month, written $m(t)$, and takes that month's climate. Generations are synchronous: every mosquito in the model goes through the same stage at the same time. Seasonality enters only through the effective fecundity $\lambda_{k,t}$, which varies by month.

### One generation at a glance

Within generation $t$, every patch goes through these steps in order:

1. **Mating** (7)–(8). Each female is mated with a probability that rises with the ratio of males to females in the patch.
2. **Adult dispersal** (9)–(13). Only mated females disperse. Each one is either not carried by people, and then creeps (which includes staying in the home patch), or is carried and jumps to another admin-1 unit or country, where she lands in proportion to habitat.
3. **Egg laying** (14). Each mated female lays one brood in the patch where she ended up. Its mean size is that patch's effective fecundity for the month.
4. **Juvenile dispersal** (15)–(18). Juveniles either stay or jump. For now they do not creep.
5. **Juvenile competition** (19). Juveniles survive to adulthood with a probability that falls as they crowd the patch's larval habitat.
6. **Sex assignment** (20). The new adults are split into males and females. They make up generation $t + 1$.

Generations do not overlap. Males, unmated females, and mated females once they have laid play no further part. Generation $t + 1$ consists only of the new adults from step 6.

**Detection** runs alongside the dynamics without changing them. Each year, it turns the adults present in each patch at the start of each generation of that year into an annual probability of detection at each detection point (24)–(26).

### Larval habitat

```math
h_c = a_c \exp\left(x_c^\top b\right), \qquad L_k = \sum_{c \in k} h_c \qquad\qquad (1)
```

$h_c$ is the larval habitat in pixel $c$. It is the pixel's area, $a_c$, times a log-linear function of habitat covariates, $x_c$, with coefficients $b$. Pixel area is needed because 1/24° pixels shrink towards the poles. The covariates are, as in the legacy model:
- `built_volume`: built-up volume, from the Global Human Settlement Layer (GHSL);
- `tcb` and `tcw`: tasselled-cap brightness and wetness (TCB and TCW), satellite indices of surface brightness and moisture derived from imagery of the Moderate Resolution Imaging Spectroradiometer (MODIS).

There is no intercept, as in the legacy model, because it is not identifiable separately from the juvenile competition coefficient $\kappa$ in (19). The coefficients $b$ are inferred.

$L_k$ is the larval habitat of patch $k$: the sum of $h_c$ over the pixels in the patch. It sets how strongly juveniles compete in the patch (19). It also enters jump dispersal, through the probability of being carried (4) and where carried mosquitoes land (12), (17).

This habitat definition is the legacy one, chosen as a starting point because it is more thought through than the sister repository's (built-up area with a crude climate constraint, [wolbachia-stephensi-sim#75](https://github.com/idem-lab/wolbachia-stephensi-sim/issues/75)). Whether it can be improved is still worth considering.

### Seasonal effective fecundity

**Climate shape.** For pixel $c$ in month $m$, the climate shape $f_{c,m}$ is built from life-history functions fitted to published lab data:

```math
f_{c,m} = \underbrace{\mathrm{EFD}(T)}_{\text{eggs per female per day}} \times \underbrace{\mathrm{DAS}(T)^{1/\mathrm{MDR}(T)}}_{\text{egg-to-adult survival}} \times \underbrace{\frac{1}{-\log \mathrm{DS}(T, H)}}_{\text{adult lifespan, days}} \qquad\qquad (2)
```

$T$ and $H$ are hourly microclimate temperature and relative humidity. The three factors are:
- **eggs per female per day** (EFD), as a function of temperature;
- **egg-to-adult survival,** $\mathrm{DAS}(T)^{1/\mathrm{MDR}(T)}$. DAS (daily aquatic survival) is the daily probability that an aquatic stage (egg, larva or pupa) survives. MDR (mosquito development rate) is the rate of development from egg to adult, per day, so $1/\mathrm{MDR}$ is the development time in days, and DAS raised to that power is the probability of surviving the whole of development. The life-history code calls this quantity PEA (probability of egg-to-adult survival);
- **expected adult lifespan in days,** $1/(-\log \mathrm{DS})$. DS (daily survival) is the daily probability that an adult survives, as a function of temperature and humidity, so $-\log \mathrm{DS}$ is the daily mortality hazard.

Their product is the lifetime number of adult offspring per female when there is no competition. $f_{c,m}$ is the average of (2) over the hours of month $m$; whether it is the monthly mean of the hourly product or the product of the monthly means is an [open question](#open-questions).

**Where $f$ comes from.**
- **The life-history functions** are fitted in `R/estimate_lifehistory_parameters.R`, saved in `data/life_history_params/dehydrated/`, and used at fixed values. The fits are being checked in [#4](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/4).
- **$f$ itself** is computed from TerraClimate with the R package [mosmicrosim](https://github.com/goldingn/mosmicrosim), which supplies the hourly microclimate ([#6](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/6)).

**Patch value.** The effective fecundity of patch $k$ in generation $t$ is the habitat-weighted mean of $f$ over the patch's pixels, for the month of that generation, times one free scale $\psi$:

```math
\lambda_{k,t} = \psi \, \frac{\sum_{c \in k} f_{c,m(t)} \, h_c}{\sum_{c \in k} h_c} \qquad\qquad (3)
```

$\psi$ is inferred. It absorbs whatever the lab curves leave out: mortality in the field, and the conversion from lifetime output to one brood per one-month generation. Through (14) and (19), $\lambda_{k,t}$ is the mean number of offspring per mated female that reach adulthood when there is no competition.

**Basis for $\lambda$, and a planned check.** Modelling $\lambda$ as the lab-derived shape $f$ times a free scale $\psi$ is the current approach. Before relying on the current fits, the maintainers plan another search for lab studies published since the last literature search. The reasons are caveats on the current fits:
- each *An. stephensi* aquatic trait rests on one lab study;
- both adult-survival studies use the same lab colony;
- the humidity response is borrowed from *An. gambiae*.

The sister repository collected some newer sources ([wolbachia-stephensi-sim#74](https://github.com/idem-lab/wolbachia-stephensi-sim/issues/74)), for example Huxley et al. 2025 on desiccation and Yared et al. 2025 on habitat in Kebri Dehar. It also found that lab egg-to-adult survival made its fecundity far too high, and scaled it down to a field peak of 0.10. Here $\psi$ plays that role.

### Dispersal: creep and jump

Dispersal is split into two processes by **what the human mobility data can resolve**, not by distance.

- **Jump** is movement by people between the admin-1 units of a country, and between countries.
  - **Volumes** come from models fitted to human mobility data at the data's own level. No human mobility is predicted below admin-1.
  - **Departure:** every mosquito in a unit has the same probability of being carried.
  - **Arrival:** a carried mosquito lands at random within its destination, in proportion to larval habitat. The destination is an admin-1 unit, or a whole country for a jump across a border.
- **Creep** is all movement below that resolution: adult flight, plus local human movement that carries mosquitoes by accident.
  - **One kernel:** creep is a single continuous distance kernel with an inferred scale $\xi$, in km per generation. It is not fitted to mobility data, and not split into flight and human parts.
  - **Borders:** creep ignores unit and country borders on purpose.
  - **Adults only, for now.** This is a stated limitation: the juvenile share of creep cannot be identified, which is not the same as being absent.

Dispersing mosquitoes do not die on the way. (In the sister model's notation, journey survival is $S^A = S^J = 1$.)

The ingredients of dispersal are as follows.

**Habitat of a unit or country.** $L_u = \sum_{k \in u} L_k$, and the same for a destination $v$.

**Creep shares.** $\chi_{\ell k}$ is the share of the creep kernel centred on patch $\ell$ that falls in patch $k$, so $\sum_k \chi_{\ell k} = 1$. There is no separate parameter for leaving: staying is the kernel's mass in the home patch, $\chi_{\ell\ell}$. The kernel's shape (Gaussian or exponential) is still to be decided. Its scale is $\xi$.

**Probability of being carried.** For an adult (superscript $A$) or a juvenile (superscript $J$) in unit $u$, over one generation:

```math
P^A_u = 1 - \exp\left(-\varepsilon^A \, \frac{V_u}{L_u}\right), \qquad P^J_u = 1 - \exp\left(-\varepsilon^J \, \frac{V_u}{L_u}\right) \qquad\qquad (4)
```

$V_u$ is the unit's journey volume to other units and countries. $\varepsilon^A$ and $\varepsilon^J$ are the jump rates for adults and juveniles, which are inferred. The hazard, $\varepsilon V_u / L_u$, is proportional to journeys per unit of habitat. It is the same for every mosquito in the unit, and the probability saturates at 1 as journeys increase.

**Route shares.** $q_{uv}$ is the share of unit $u$'s journey volume that goes to destination $v$, so $\sum_{v \neq u} q_{uv} = 1$.

**Landing shares.** A carried mosquito that arrives in destination $v$ lands in patch $k$ of $v$ with probability $L_k / L_v$.

**Expected dispersal.** Put together, the expected share of mated adult females in patch $\ell$ that end up in patch $k$ is

```math
d^A_{\ell k} = \left(1 - P^A_{u(\ell)}\right) \chi_{\ell k} \; + \; P^A_{u(\ell)} \sum_{v \neq u(\ell)} q_{u(\ell) v} \, [k \in v] \, \frac{L_k}{L_v} \qquad\qquad (5)
```

where $`[k \in v]`$ is 1 if patch $k$ lies in destination $v$ and 0 otherwise. The first term is creep by those not carried, and the second is jump. Juveniles have the same jump term with $\varepsilon^J$, but no creep, so their kernel is replaced by staying put:

```math
d^J_{\ell k} = \left(1 - P^J_{u(\ell)}\right) [k = \ell] \; + \; P^J_{u(\ell)} \sum_{v \neq u(\ell)} q_{u(\ell) v} \, [k \in v] \, \frac{L_k}{L_v} \qquad\qquad (6)
```

Each row of (5) and (6) sums to 1. The simulation does not apply these matrices directly. It draws individuals as in (9)–(13) and (15)–(18), which have these expected shares plus extra variation.

**Computing.** The ingredients are built once per landscape. Only the parts that depend on parameters ($\chi$ on $\xi$; $L$ and the landing shares on $b$; $P$ on $\varepsilon$ and $b$) are updated for each parameter draw ([#8](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/8)). The full dispersal design and its open decisions are in [#9](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/9).

### The update from one generation to the next

**State.** $F_{k,t}$ and $M_{k,t}$ are the numbers of adult females and males in patch $k$ at the start of generation $t$. Equations (7)–(20) take them to $F_{k,t+1}$ and $M_{k,t+1}$.

**Distributions used.**
- $\mathrm{Binomial}(n, p)$, $\mathrm{Multinomial}(n, \pi)$ and $\mathrm{Bernoulli}(p)$ have their usual meanings.
- $\mathrm{DirMult}(n; a)$ is a Dirichlet-multinomial draw of $n$ individuals over categories, with Dirichlet shape vector $a$: draw the shares from a Dirichlet distribution with shape $a$, then the counts from a multinomial with those shares. Every shape vector here is a concentration $\gamma$ times a vector of mean shares $\pi$. The larger $\gamma$, the closer the draw is to a plain multinomial. The smaller $\gamma$, the lumpier the draw, as if individuals moved in groups. With two categories, it is a beta-binomial draw.
- $\mathrm{NegBin}(\text{mean} = \mu, \text{size} = s)$ is a negative binomial with variance $\mu + \mu^2 / s$.

#### Mating

The probability that a female in patch $k$ is mated is

```math
\phi_{k,t} = \begin{cases} 1 - \exp\left(-\beta \, M_{k,t} / F_{k,t}\right) & \text{if } F_{k,t} > 0, \\ 0 & \text{if } F_{k,t} = 0, \end{cases} \qquad\qquad (7)
```

where $\beta$ is the mating efficiency, a fixed value. The probability rises with the ratio of males to females and tends to 1. The number of mated females is

```math
\tilde F_{k,t} \sim \mathrm{Binomial}\left(F_{k,t}, \ \phi_{k,t}\right) \qquad\qquad (8)
```

#### Adult dispersal

Only mated females disperse. In each origin patch $\ell$ they are first split into those not carried by people, who creep, and those carried, who jump:

```math
\left(\tilde F^{\mathrm{creep}}_{\ell,t}, \ \tilde F^{\mathrm{jump}}_{\ell,t}\right) \sim \mathrm{DirMult}\left(\tilde F_{\ell,t}; \ \gamma^A_0 \left(1 - P^A_{u(\ell)}\right), \ \gamma^A_0 P^A_{u(\ell)}\right) \qquad\qquad (9)
```

The not-carried females are spread over destination patches $k$, including $k = \ell$ (staying), by the creep shares. $\chi_{\ell \cdot}$ is row $\ell$ of $\chi$, the vector of $\chi_{\ell k}$ over all $k$:

```math
\left(\tilde F^{\mathrm{creep}}_{\ell k,t}\right)_{k} \sim \mathrm{DirMult}\left(\tilde F^{\mathrm{creep}}_{\ell,t}; \ \gamma^A_{\mathrm{creep}} \, \chi_{\ell \cdot}\right) \qquad\qquad (10)
```

The carried females are spread over destinations $v$ (other admin-1 units of the same country, and other countries) by the route shares of their unit:

```math
\left(\tilde F^{\mathrm{jump}}_{\ell v,t}\right)_{v \neq u(\ell)} \sim \mathrm{DirMult}\left(\tilde F^{\mathrm{jump}}_{\ell,t}; \ \gamma^A_{\mathrm{jump}} \, q_{u(\ell) \cdot}\right) \qquad\qquad (11)
```

Those that reach destination $v$ land in its patches in proportion to habitat:

```math
\left(\tilde F^{\mathrm{jump}}_{\ell v k,t}\right)_{k \in v} \sim \mathrm{Multinomial}\left(\tilde F^{\mathrm{jump}}_{\ell v,t}, \ \left(L_k / L_v\right)_{k \in v}\right) \qquad\qquad (12)
```

The mated females in patch $k$ after dispersal are those that crept there, from any patch, plus those that jumped there:

```math
\bar F_{k,t} = \sum_{\ell} \left(\tilde F^{\mathrm{creep}}_{\ell k,t} + \sum_{v} \tilde F^{\mathrm{jump}}_{\ell v k,t}\right) \qquad\qquad (13)
```

with $\tilde F^{\mathrm{jump}}_{\ell v k,t} = 0$ when $k$ is not in $v$.

$\gamma^A_0$, $\gamma^A_{\mathrm{creep}}$ and $\gamma^A_{\mathrm{jump}}$ are Dirichlet concentrations. They set how lumpy the split into creep and jump is (9), and how lumpy each part's spread over destinations is (10)–(11). Their values, whether they are fixed or inferred, and whether the first split (9) is lumpy at all are [open](#open-questions).

#### Broods

Each mated female lays one brood per generation, a negative binomial draw with mean $\lambda_{k,t}$ and size $\theta$. The sum of $\bar F_{k,t}$ independent such broods is again negative binomial, so the juveniles produced in patch $k$ are

```math
J_{k,t} \sim \mathrm{NegBin}\left(\text{mean} = \lambda_{k,t} \bar F_{k,t}, \ \text{size} = \theta \bar F_{k,t}\right) \qquad\qquad (14)
```

With no females, $J_{k,t} = 0$. Females lay in the patch they dispersed to, so they take that patch's effective fecundity. $\theta$ sets how variable brood sizes are: the smaller it is, the more variable. The only change from the sister model is that $\lambda$ has a generation index.

#### Juvenile dispersal

Juveniles do not creep for now, so they either stay or jump. The split uses the juvenile probability of being carried, $P^J$, from (4):

```math
\left(J^{\mathrm{stay}}_{\ell,t}, \ J^{\mathrm{jump}}_{\ell,t}\right) \sim \mathrm{DirMult}\left(J_{\ell,t}; \ \gamma^J_0 \left(1 - P^J_{u(\ell)}\right), \ \gamma^J_0 P^J_{u(\ell)}\right) \qquad\qquad (15)
```

The juveniles that jump go to destinations, and land by habitat, as adults do, with concentration $\gamma^J_{\mathrm{jump}}$:

```math
\left(J^{\mathrm{jump}}_{\ell v,t}\right)_{v \neq u(\ell)} \sim \mathrm{DirMult}\left(J^{\mathrm{jump}}_{\ell,t}; \ \gamma^J_{\mathrm{jump}} \, q_{u(\ell) \cdot}\right) \qquad\qquad (16)
```

```math
\left(J^{\mathrm{jump}}_{\ell v k,t}\right)_{k \in v} \sim \mathrm{Multinomial}\left(J^{\mathrm{jump}}_{\ell v,t}, \ \left(L_k / L_v\right)_{k \in v}\right) \qquad\qquad (17)
```

The juveniles in patch $k$ after dispersal are those that stayed plus those that jumped there (again with $J^{\mathrm{jump}}_{\ell v k,t} = 0$ when $k$ is not in $v$):

```math
\bar J_{k,t} = J^{\mathrm{stay}}_{k,t} + \sum_{\ell} \sum_{v} J^{\mathrm{jump}}_{\ell v k,t} \qquad\qquad (18)
```

#### Juvenile competition

Juveniles compete for larval habitat in the patch they are in after dispersal. Survival to adulthood follows a Beverton–Holt form:

```math
\hat N_{k,t} \sim \mathrm{Binomial}\left(\bar J_{k,t}, \ \frac{1}{1 + \alpha_k \bar J_{k,t}}\right), \qquad \alpha_k = \frac{\kappa}{L_k} \qquad\qquad (19)
```

$\hat N_{k,t}$ is the number of new adults. The survival probability falls as juveniles crowd the patch. The expected number of survivors, $\bar J_{k,t} / (1 + \alpha_k \bar J_{k,t})$, rises with $\bar J_{k,t}$ but never exceeds $1 / \alpha_k = L_k / \kappa$. The competition coefficient $\kappa$ is inferred. Dividing it by the patch's habitat $L_k$ makes competition weaker where there is more habitat, so, other things being equal, patches with more habitat hold more mosquitoes.

#### Sex assignment

```math
M_{k,t+1} \sim \mathrm{Binomial}\left(\hat N_{k,t}, \ \sigma\right), \qquad F_{k,t+1} = \hat N_{k,t} - M_{k,t+1} \qquad\qquad (20)
```

$\sigma$ is the share of new adults that are male, fixed at 0.5. (Evans et al. measured 0.58 male, n = 423.)

### Persistence

The legacy model had a fixed carrying capacity $K_k$ for each patch. This model has none. Population size is limited instead by juvenile competition (19), and whether a patch can hold a population is decided by its reproduction numbers over a year, as follows.

At the equilibrium sex ratio, $M/F = \sigma / (1 - \sigma)$, the probability that a female is mated (7) is

```math
\phi^{\ast} = 1 - \exp\left(-\beta \, \frac{\sigma}{1 - \sigma}\right) \qquad\qquad (21)
```

and the reproduction number of patch $k$ in generation $t$ is

```math
R_{0,k,t} = \lambda_{k,t} \, (1 - \sigma) \, \phi^{\ast} \qquad\qquad (22)
```

$R_{0,k,t}$ is the expected number of mated daughters per mated female when the population is small, so that competition is negligible, and without dispersal. A mated female has $\lambda_{k,t}$ adult offspring, a share $1 - \sigma$ of them are female, and each of those is mated with probability $\phi^{\ast}$.

A patch can hold a population over the year if its reproduction numbers over the $G$ generations of a year multiply to more than 1:

```math
\prod_{t=1}^{G} R_{0,k,t} > 1 \qquad\qquad (23)
```

Without noise, the model settles into a cycle that repeats every $G$ generations.

### Initial state and introductions

Deferred to [#3](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/3). The 50 km grid covers Africa only, so the native range of *An. stephensi* lies outside the model's domain. The timing, location and size of introductions into Africa are listed with the inferred parameters, with the details to be settled in that issue.

### Detection

Detection is the simulator's observation step. It is the detection model inherited from the legacy model, now driven by simulated abundance. It is no longer evaluated as a likelihood: under SBI, the simulator draws detections instead.

**Detection points**, indexed by $i$, are the locations in the World Health Organization Malaria Threats Map (WHO MTM) data on invasive *An. stephensi*, with and without detections, plus background points, which enter as non-detections. $k(i)$ and $c(i)$ are the patch and the pixel that contain point $i$.

**Adults at a detection point.** A patch's adults are shared out over its pixels in proportion to habitat times the climate shape, and point $i$ gets the share of its pixel:

```math
A_{i,t} = N_{k(i),t} \, w_{i,t}, \qquad w_{i,t} = \frac{f_{c(i),m(t)} \, h_{c(i)}}{\sum_{c \in k(i)} f_{c,m(t)} \, h_c} \qquad\qquad (24)
```

$N_{k,t} = F_{k,t} + M_{k,t}$ is the number of adults in patch $k$ at the start of generation $t$. $f$ is the same climate shape that sets $\lambda$ in (3). If $f$ is zero in every pixel of a patch in some month, the weights fall back to habitat alone, $h_{c(i)} / L_{k(i)}$.

**Annual detection probability.**

```math
p_{i,y} = 1 - \exp\left(-\rho_i \, \frac{1}{G} \sum_{t \in y} A_{i,t}\right), \qquad \mathrm{logit}(\rho_i) = \delta_0 + \delta_1 \log(1 + e_i), \quad \delta_1 \ge 0 \qquad\qquad (25)
```

$p_{i,y}$ is the probability that *An. stephensi* is detected at point $i$ at least once in year $y$. The sum runs over the generations $t$ in year $y$, so $\frac{1}{G} \sum_{t \in y} A_{i,t}$ is the year's mean number of adults at the point. The form is the probability of at least one event when events happen at rate $\rho_i$ per adult over the year. The per-adult rate $\rho_i$ lies between 0 and 1. On the logit scale it is linear in $\log(1 + e_i)$, with intercept $\delta_0$ and slope $\delta_1$, both inferred. The slope is constrained to be non-negative, so detectability cannot fall as $e_i$ rises.

$e_i$ is the detection density at point $i$, read from `output/rasters/derived/an_stephensi_detection_density.tif`. That raster is a smoothed density (a Gaussian kernel with a 250 km scale) of earlier *An. stephensi* detection records.

**Detection draws.**

```math
D_{i,y} \sim \mathrm{Bernoulli}(p_{i,y}), \qquad Y_i = \min\{y : D_{i,y} = 1\} \qquad\qquad (26)
```

$D_{i,y}$ is 1 if there is a detection at point $i$ in year $y$, and $Y_i$ is the first year with a detection. $Y_i$ is right-censored at the last year: if there is no detection by then, the point is recorded as never detected. For every point, the simulator returns `year_first_detected` and `ever_detected`, the same format as the observed data (`output/tabular/first_detection.RDS`) plus the background points.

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
| $t$ | Generation | integer | — | index |
| $m(t)$ | Calendar month of generation $t$ | 1 to 12 | $t$ | derived |
| $y$ | Calendar year; $t \in y$ means the generations in year $y$ | year | — | index |
| $y_0$ | First year of the simulation | year | — | fixed plug-in |
| $G$ | Generations per year | 12 | — | fixed plug-in |
| $k$, $\ell$ | Patch: a 50 km grid cell. $\ell$ is the origin in dispersal | — | — | index |
| $c$ | Pixel: a 1/24° TerraClimate grid cell | — | — | index |
| $u$, $v$ | Admin-1 unit, or a whole country when it is a destination across a border. $u$ is the origin | — | — | index |
| $u(\ell)$ | Admin-1 unit containing patch $\ell$ | — | $\ell$ | data input |
| $i$ | Detection point: a WHO MTM location or a background point | — | — | index |
| $k(i)$, $c(i)$ | Patch and pixel containing point $i$ | — | $i$ | data input |

**Environment and fecundity**

| Symbol | Meaning | Units or range | Indexed by | Role |
|:--|:--|:--|:--|:--|
| $a_c$ | Pixel area | area | $c$ | data input |
| $x_c$ | Habitat covariates: `built_volume`, `tcb`, `tcw` | covariate values | $c$ | data input |
| $b$ | Habitat coefficients, one per covariate | real | covariate | inferred |
| $h_c$ | Larval habitat of pixel $c$ (1) | area, > 0 | $c$ | derived |
| $L_k$ | Larval habitat of patch $k$ (1) | area, > 0 | $k$ | derived |
| $L_u$, $L_v$ | Larval habitat of a unit or country, the sum of $L_k$ over its patches | area, > 0 | $u$, $v$ | derived |
| $T$, $H$ | Hourly microclimate temperature and relative humidity | °C; % | hour | data input |
| EFD, MDR, DAS, DS | Life-history functions fitted to lab data (see [Glossary](#glossary)) | see Glossary | functions of $T$ (DS: of $T$ and $H$) | fixed plug-in |
| $f_{c,m}$ | Climate shape (2): lifetime adult offspring per female without competition | ≥ 0 | $c$, $m$ | fixed plug-in, computed from inputs |
| $\psi$ | Fecundity scale: multiplies $f$ to give $\lambda$ (3) | > 0 | — | inferred |
| $\lambda_{k,t}$ | Effective fecundity (3): mean adult offspring per mated female per generation, without competition | ≥ 0 | $k$, $t$ | derived |

**Dispersal**

| Symbol | Meaning | Units or range | Indexed by | Role |
|:--|:--|:--|:--|:--|
| $\xi$ | Creep scale, adults | km per generation | — | inferred |
| — | Creep kernel shape | Gaussian or exponential | — | fixed plug-in (open) |
| $\chi_{\ell k}$ | Share of the creep kernel from patch $\ell$ that falls in patch $k$; $\chi_{\ell\ell}$ is staying | 0 to 1; each row sums to 1 | $\ell$, $k$ | derived |
| $V_u$ | Journey volume from unit $u$ to other units and countries | journeys, ≥ 0 | $u$ | data input (from mobility models) |
| $q_{uv}$ | Share of $u$'s journey volume going to $v$ | 0 to 1; each row sums to 1 | $u$, $v$ | data input (from mobility models) |
| $\varepsilon^A$, $\varepsilon^J$ | Jump rates, adults and juveniles | ≥ 0 | — | inferred; $\varepsilon^J$ may be tied to $\varepsilon^A$ (open) |
| $P^A_u$, $P^J_u$ | Probability that an adult or a juvenile in unit $u$ is carried in one generation (4) | 0 to 1 | $u$ | derived |
| $\gamma^A_0$, $\gamma^A_{\mathrm{creep}}$, $\gamma^A_{\mathrm{jump}}$ | Dirichlet concentrations for adults: the split into creep and jump (9), creep destinations (10), jump destinations (11) | > 0 | — | fixed or inferred (open) |
| $\gamma^J_0$, $\gamma^J_{\mathrm{jump}}$ | Dirichlet concentrations for juveniles: the split into staying and jump (15), jump destinations (16) | > 0 | — | fixed or inferred (open) |
| $d^A_{\ell k}$, $d^J_{\ell k}$ | Expected share of adults or juveniles moving from $\ell$ to $k$ (5), (6) | 0 to 1; each row sums to 1 | $\ell$, $k$ | derived |
| $S^A$, $S^J$ | Survival during dispersal (sister-model notation) | 1 | — | fixed plug-in |

**Population dynamics**

| Symbol | Meaning | Units or range | Indexed by | Role |
|:--|:--|:--|:--|:--|
| $F_{k,t}$, $M_{k,t}$ | Adult females and males at the start of generation $t$ | count | $k$, $t$ | simulated (state) |
| $N_{k,t}$ | Adults, $F_{k,t} + M_{k,t}$ | count | $k$, $t$ | simulated |
| $\beta$ | Mating efficiency (7) | > 0 | — | fixed plug-in (value still needed) |
| $\phi_{k,t}$ | Probability that a female is mated (7) | 0 to 1 | $k$, $t$ | derived |
| $\tilde F_{k,t}$ | Mated females (8) | count | $k$, $t$ | simulated |
| $`\tilde F^{\mathrm{creep}}_{\ell,t}`$, $`\tilde F^{\mathrm{jump}}_{\ell,t}`$ | Mated females in $\ell$ that are not carried, and that are carried (9) | count | $\ell$, $t$ | simulated |
| $\tilde F^{\mathrm{creep}}_{\ell k,t}$ | Not-carried mated females moving from $\ell$ to $k$ (10) | count | $\ell$, $k$, $t$ | simulated |
| $\tilde F^{\mathrm{jump}}_{\ell v,t}$ | Carried mated females going from $\ell$ to destination $v$ (11) | count | $\ell$, $v$, $t$ | simulated |
| $\tilde F^{\mathrm{jump}}_{\ell v k,t}$ | Of those, the ones landing in patch $k$ of $v$ (12) | count | $\ell$, $v$, $k$, $t$ | simulated |
| $\bar F_{k,t}$ | Mated females in $k$ after dispersal (13) | count | $k$, $t$ | simulated |
| $\theta$ | Brood size dispersion: negative binomial size per female (14) | > 0; about 3 to 7 as an upper bound | — | fixed plug-in or bounded (open) |
| $J_{k,t}$ | Juveniles produced in $k$ (14) | count | $k$, $t$ | simulated |
| $`J^{\mathrm{stay}}_{\ell,t}`$, $`J^{\mathrm{jump}}_{\ell,t}`$ | Juveniles in $\ell$ that stay, and that are carried (15) | count | $\ell$, $t$ | simulated |
| $`J^{\mathrm{jump}}_{\ell v,t}`$, $`J^{\mathrm{jump}}_{\ell v k,t}`$ | Carried juveniles going from $\ell$ to $v$ (16), and landing in patch $k$ of $v$ (17) | count | $\ell$, $v$, ($k$), $t$ | simulated |
| $\bar J_{k,t}$ | Juveniles in $k$ after dispersal (18) | count | $k$, $t$ | simulated |
| $\kappa$ | Juvenile competition coefficient (19) | > 0; area per juvenile | — | inferred |
| $\alpha_k$ | Strength of competition in patch $k$, $\kappa / L_k$ (19) | > 0; per juvenile | $k$ | derived |
| $\hat N_{k,t}$ | New adults that survive competition (19) | count | $k$, $t$ | simulated |
| $\sigma$ | Sex ratio: share of new adults that are male (20) | 0.5 | — | fixed plug-in |
| $\phi^{\ast}$ | Probability that a female is mated, at the equilibrium sex ratio (21) | 0 to 1 | — | derived |
| $R_{0,k,t}$ | Reproduction number: mated daughters per mated female at low density, without dispersal (22) | ≥ 0 | $k$, $t$ | derived |
| — | Introductions into Africa: timing, location and size | — | — | inferred (deferred to [#3](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/3)) |

**Detection**

| Symbol | Meaning | Units or range | Indexed by | Role |
|:--|:--|:--|:--|:--|
| $w_{i,t}$ | Share of patch $k(i)$'s adults allocated to point $i$ (24) | 0 to 1 | $i$, $t$ | derived |
| $A_{i,t}$ | Adults allocated to point $i$ (24) | ≥ 0 | $i$, $t$ | simulated |
| $e_i$ | Detection density at point $i$: smoothed density of earlier detection records | ≥ 0 | $i$ | data input |
| $\delta_0$ | Detection intercept, logit scale (25) | real | — | inferred |
| $\delta_1$ | Detection slope on $\log(1 + e_i)$ (25) | ≥ 0 | — | inferred |
| $\rho_i$ | Detection rate per adult at point $i$ (25) | 0 to 1 | $i$ | derived |
| $p_{i,y}$ | Probability of at least one detection at point $i$ in year $y$ (25) | 0 to 1 | $i$, $y$ | derived |
| $D_{i,y}$ | Detection at point $i$ in year $y$ (26) | 0 or 1 | $i$, $y$ | simulated |
| $Y_i$ | Year of first detection at point $i$, right-censored (26) | year | $i$ | simulated; compared with the data |

**Notation**
- $`[\,\cdot\,]`$ is 1 if the statement inside is true and 0 otherwise.
- $\chi_{\ell \cdot}$ and $q_{u \cdot}$ are rows of $\chi$ and $q$: the vectors of $\chi_{\ell k}$ over $k$, and of $q_{uv}$ over $v$.
- $\mathrm{logit}(p) = \log\left(p / (1 - p)\right)$.

## Glossary

| Abbreviation | Meaning |
|:--|:--|
| admin-1 | First-level administrative unit of a country, such as a province, state or region |
| DAS | Daily aquatic survival: the daily probability that an egg, larva or pupa survives, as a function of temperature |
| DirMult | Dirichlet-multinomial distribution |
| DS | Daily survival of adults: the daily probability that an adult survives, as a function of temperature and humidity |
| EFD | Eggs per female per day, as a function of temperature |
| GHSL | Global Human Settlement Layer, the source of the `built_volume` covariate |
| HMC | Hamiltonian Monte Carlo, the sampler used to fit the legacy model |
| MDR | Mosquito development rate: the inverse of the egg-to-adult development time, per day, as a function of temperature |
| MODIS | Moderate Resolution Imaging Spectroradiometer, the satellite sensor behind the `tcb` and `tcw` covariates |
| NegBin | Negative binomial distribution, given by its mean and size |
| PEA | Probability of egg-to-adult survival, $\mathrm{DAS}^{1/\mathrm{MDR}}$ |
| SBI | Simulation-based inference |
| SDM | Species distribution model |
| TCB, TCW | Tasselled-cap brightness and wetness (`tcb`, `tcw`): satellite indices of surface brightness and moisture |
| TerraClimate | A global gridded dataset of monthly climate at 1/24° resolution (a name, not an abbreviation) |
| WHO MTM | World Health Organization Malaria Threats Map, the source of the detection records |

## Open questions

The whole model description is provisional. These points are still open.

**Climate and fecundity**
1. **Cold and hot months are lethal.** $f$ falls steeply at the ends of the thermal range: about 6 lifetime adults per female at 16 °C and 1 at 36 °C, against about 140 at 24 °C (all at 80% humidity). So a single cold or hot month can wipe out a patch. The model cannot pause a generation, and it has no diapause or aestivation. Is that acceptable, or should $\lambda$ have a floor, or a cold month carry the population over?
2. **One generation per month against real generation times.** Real generation times are about 15 to 25 days in warm conditions and about 45 days at 16 °C (Evans et al.). $\psi$ absorbs the average mismatch, but not how it changes with temperature.
3. **Fixed curves ignore their own uncertainty.** Only the posterior-mean life-history curves are saved ([#4](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/4)).
4. **Are the current lab fits good enough?** Another search for recent lab studies is planned before relying on them (see "Basis for $\lambda$" under [Seasonal effective fecundity](#seasonal-effective-fecundity)).
5. **Averaging $f$ over a month.** Should $f_{c,m}$ be the monthly mean of the hourly product (2), or the product of monthly means? This is tested in [#7](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/7).

**Dispersal** (see [#9](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/9))

6. **Dirichlet concentrations.** Their values, whether they are fixed or inferred, and whether the split into creep and jump (9) is lumpy at all.
7. **Creep kernel shape:** Gaussian or exponential.
8. **Juvenile jump rate:** tie $\varepsilon^J$ to $\varepsilon^A$, or infer it separately.

**Fixed or inferred**

9. **What else could be fixed?** Candidates are $\beta$ and $\theta$ from the literature, and the dispersal concentrations.
   - $\beta$: a literature value is still needed.
   - $\theta$: proposed fixed, or bounded at about 3 to 7 from Evans et al.'s eggs per female. That is an upper bound, since it measures the spread in eggs, not in surviving offspring.

**Scope and resolution**

10. **Initial state and introductions** are deferred to [#3](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/3).
11. **Resolution.** The 50 km patches and the two-grid design are provisional; smaller patches will be explored after the first test runs. $G = 12$ generations per year could also change.

**Detection data**

12. **Detection points in unsuitable climate.** The legacy model dropped WHO MTM records, detections and non-detections alike, where annual climatic suitability was about zero (`R/an_stephensi_suitability_spread.R:92`). The new simulator has no suitability mask: populations simply die out in patches where $\prod_t R_{0,k,t}$ is below 1. Should these points be kept or dropped?
    - **Keep:** a non-detection in unsuitable climate is informative, mainly about $\psi$ near the thermal limits.
    - **Drop:** if the simulator puts $f \approx 0$ all year at a point, it can never produce a detection there. One such record (from a microclimate refuge, say, or a wrongly placed record) would then pull the fit.
    - **Depends on [#6](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/6):** ambient microclimate will mark more places as unsuitable than the legacy shaded tank did, so more records would fall in this category.

**Decided in the same discussion**
- **Detection weights use $f$.** This drops the legacy mechanistic abundance surface from `R/map_mechanistic_suitability.R` from the model altogether. $f$ itself is computed in [#6](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/6).
- **Habitat starts from the legacy approach.** $L_k$ is built from the legacy covariates, as in (1). This is a starting point, and it is still worth considering whether it can be improved. The choice matters for dispersal too, because jump probabilities and landings are weighted by habitat.
