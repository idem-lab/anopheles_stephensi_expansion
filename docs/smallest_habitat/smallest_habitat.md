# The smallest habitat: what counts as habitat, and how many adults it holds

This note records why we chose these numbers and where we stopped, in case we come back to them. The figures come from [`calculations.R`](calculations.R), and those about $\zeta$ and the straight edges from [`zeta_prior.R`](zeta_prior.R), unless another source is given.

**Status, 23 December 2026:** decided, and in the README's equations (1) and (1a), but not yet in the simulator.

## What we decided

| | Value | Alternative to switch to |
|:--|:--|:--|
| Habitat covariate | built volume only; `tcb` and `tcw` are dropped | natural water, as a separate term, if rural sites need it |
| Smallest habitat, $V_{\min}$ | 1,000 m³ of built volume per 12.8 km² pixel | — |
| **Adults it holds, $C_{\min}$** | **30, both sexes, fixed** | 15 (less invasive) or 60 |
| **Prior for $\zeta$** | **Normal(0.8, 0.3), cut off at zero** | SD of 0.2, if a narrower prior is needed |
| Creep into a pixel with no habitat | the female stays in her own pixel | she searches: her move is redrawn until she reaches habitat |

A pixel $c$ with built volume $V_c$ then has habitat as follows. The README writes $x_c$ and $x_{\min}$ for $V_c$ and $V_{\min}$, because its $V_u$ is journey volume.

```math
h_c = \begin{cases} a_c \left(V_c / V_{\min}\right)^{\zeta} & V_c \ge V_{\min} \\ 0 & V_c < V_{\min} \end{cases} \qquad \zeta \ge 0, \qquad \kappa = \frac{a_c}{C_{\min}}
```

- **$\kappa$ is no longer inferred.** It is 12.76 / 30 = 0.43 km² per adult.
- **A pixel has room for** $C_{\min} (V_c / V_{\min})^{\zeta}$ adults. This is a ceiling: the average is lower, because growth is finite and numbers vary by chance.
- **$\zeta$ sets how much room there is above the smallest habitat.** At 0, every habitat pixel has room for 30 adults. At 1, room is proportional to built volume.
- **Built volume is used in m³, not standardised.** It is the volume of all buildings above ground in 2020 (GHSL R2023A), including the non-residential ones.

## Why 30 adults

30 is a judgement, not a published figure. Three calculations bear on it.

### 1. The model needs more than about 8–14

Offspring of a lone female compete with each other inside her pixel. If there is too little room, she cannot replace herself, and the pixel is habitat in name only. Mean daughters after a month, for one mated female alone:

| | Room for 8 | 12 | 15 | 30 |
|:--|--:|--:|--:|--:|
| 20 °C, $s_J$ = 0.2 | 0.72 | 0.92 | 1.05 | 1.47 |
| 25 °C, $s_J$ = 0.3 | 0.94 | 1.34 | 1.63 | 2.87 |
| 30 °C, $s_J$ = 0.3 | 0.94 | 1.38 | 1.69 | 3.12 |

So 15 is about the least that works.

### 2. A larval survey suggests about 20–63

Yared et al. 2025 ([doi:10.1186/s12936-025-05589-y](https://doi.org/10.1186/s12936-025-05589-y)) surveyed 100 houses in Kebri Dehar, Ethiopia, every month from November 2020 to February 2021.

1. **Larvae per house.** They collected 13,635 *An. stephensi* larvae in the four surveys: 13,635 / 400 = 34 per house per survey.
2. **Larvae and pupae per adult.** In a settled population, our life table at 25 °C gives 16 for each adult alive if crowding deaths are spread evenly through development, and 52 if they all come at the end. So there are 0.7–2.2 adults alive per house.
3. **Houses in the smallest habitat.** 1,000 m³ at 150 m³ per house is 6.7 houses, which gives **4–14 adults alive at one moment**.
4. **Adults per generation.** The model's adults are closer to all those that emerge in a generation: $\kappa$ is defined per generation, and $p_1$ is a newly emerged female's chance of laying. About 4.5 emerge per generation for each one alive, which gives **20–63 adults**.

**Step 4 matters.** Without it, the survey points to 15 or fewer. With it, 30 is inside the range and 15 is below it. The README now states that the model counts the adults that emerge in a generation.

**Weak points:**
- **Most larvae were probably missed, so the range is probably low.** Twenty dips of 350 ml take 7 L, and the containers held 683 L on average. If the dips caught a tenth of the larvae, every figure is ten times higher.
- **The ratio could be lower than 16.** If crowding deaths came right after hatching, it would be 2.5, which also means more adults.
- **The houses may not be typical, so the range could be high.** They are in a city where, the authors say, a house typically has its own cement water tank. A village may hold fewer.
- **150 m³ per house is our assumption.** At 100 m³ the range is 1.5 times higher, and at 300 m³ it is halved.

### 3. The choice changes the spread a lot

Share of habitat pixels occupied after five years, with creep only, in Djibouti, Eritrea and Ethiopia:

| Adults in the smallest habitat | $\xi$ = 10 km, $\zeta$ = 0.3 | $\xi$ = 10 km, $\zeta$ = 0.6 | $\xi$ = 3 km, $\zeta$ = 0.3 |
|--:|--:|--:|--:|
| 8 | 0.4% | 25% | not run |
| 15 | 21% | 54% | 0.3% |
| **30** | **57%** | **89%** | **0.9%** |
| 60 | 86% | 96% | 1.9% |

- **Setup:** 50 females and 50 males arrive at the port in January, $s_J$ is 0.3, and the climate is the placeholder. Each figure averages two runs. Ten runs of the 57% case ranged from 53 to 64%, so differences of a few points mean nothing.
- **$C_{\min}$, $\zeta$ and $\xi$ act together,** so fixing $C_{\min}$ leaves $\zeta$ and $\xi$ to explain the speed of spread.

### Why not 15 or 60

- **15** is the least invasive value that works, but it is below the survey's range.
- **60** is at the top of that range.

**A pixel with room for 30 does not last on its own.** At a constant 25 °C and $s_J$ = 0.3, 52% of such pixels die out within two years without arrivals, against 99% with room for 15 and 2% with room for 60. So the smallest habitats depend on their neighbours.

### How many adults sustain themselves?

**About 50–80 adults, on average, at a constant 25 °C.** Any finite population dies out by chance in the end, so "sustains itself" here means a 95% chance of lasting ten years with no arrivals. A full pixel on its own needs:

| $s_J$ | Room for adults: the model's monthly step | Room: one step per generation | Adults present on average, monthly / generation |
|--:|--:|--:|--:|
| 0.1 | 246 | 392 | 100 / 158 |
| 0.2 | 83 | 116 | 58 / 79 |
| 0.3 | 67 | 86 | 53 / 67 |
| 1 | 56 | 60 | 53 / 56 |

- **Why two steps:** the monthly step leaves out the chance in a month's later generations, so its populations last slightly too long. One step per generation includes it, but moves every female in step, which exaggerates chance. The truth should lie between them.
- **The number of years matters little.** Lasting 5 or 20 years instead changes the numbers by at most about 20%.
- **Real climates need more.** A cold or hot season takes the population below its average, and the low point decides whether it survives. The README's guide of about 30 mated females at the seasonal low is the same size: about 60 adults.
- **For $C_{\min}$ = 30,** a pixel reaches room for 67 at about 14,600 m³ of built volume if $\zeta$ is 0.3, 3,800 m³ if it is 0.6, and 2,200 m³ if it is 1. Pixels with less than that need arrivals from their neighbours.

## Why 1,000 m³

It is the only value we tried that keeps every site where the mosquito has been found (WHO Malaria Threats Map, 2026 file, with misplaced sites corrected as in [#36](https://github.com/idem-lab/anopheles_stephensi_expansion/issues/36)).

| $V_{\min}$ (m³ per pixel) | Pixels kept | Found sites lost, of 107 |
|--:|--:|--:|
| **1,000** | **38%** | **0** |
| 3,000 | 32% | 1 |
| 10,000 | 26% | 6 |
| 30,000 | 19% | 9 |
| 100,000 | 11% | 12 |

The lowest found site is Tokar, Sudan, at 1,103 m³. It is a real town that the built-volume layer mostly misses, so $V_{\min}$ also allows for gaps in the layer.

## Why she stays

The question is what happens to a female whose creep ends in a pixel with no habitat. Share of habitat pixels occupied after five years, with $C_{\min}$ = 30 and $\zeta$ = 0.3:

| Rule | $\xi$ = 3 km | $\xi$ = 10 km |
|:--|--:|--:|
| She is lost | 0.6% | 30% |
| **She stays** | **0.8%** | **59%** |
| She searches | 1.9% | 84% |

Staying is also what already happens at the coast. These figures come from a one-off test on 22 December that is not in `calculations.R`. Its 59% differs from the 57% above only by chance.

## Why $\zeta$ ~ Normal(0.8, 0.3)

With $C_{\min}$ fixed, $\zeta$ is the only inferred parameter in a pixel's room for adults. The number actually there also depends on $s_J$ and climate: at the searched sites, settled populations average 34% of the room at $s_J$ = 0.1 and 93% at 1.

### What the values mean

Room per m³ of building is the same everywhere at $\zeta$ = 1: 0.03 adults, or 4.5 for a 150 m³ house. Below 1, buildings in big towns hold fewer each. At 0.8, ten times the volume gives 6.3 times the room, so each house holds 37% fewer.

| $\zeta$ | Middle habitat pixel (30,600 m³) | Fullest pixel (Cairo, 125 million m³) | All of Africa |
|--:|--:|--:|--:|
| 0.23 (lower 2.5% of the prior) | 66 | 450 | 65 million |
| 0.4 | 120 | 3,300 | 150 million |
| **0.8** | **460** | **360,000** | **1.8 billion** |
| 1 | 920 | 3.7 million | 8.5 billion |
| 1.2 | 1,800 | 39 million | 48 billion |
| 1.39 (upper 2.5%) | 3,500 | 360 million | 270 billion |

### The middle, 0.8

No study measures $\zeta$. Three kinds of evidence bear on it, and they disagree.

**1. The Kebri Dehar survey gives 0.27–1.37,** depending on how typical its 100 houses are. The town's pixel has 4.3 million m³, about 29,000 houses of 150 m³. The survey suggests 2.9–9.6 adults per house per generation.

| If | $\zeta$ |
|:--|--:|
| the 100 houses hold all the mosquitoes in the pixel | 0.27–0.41 |
| a tenth of houses are like them | 0.67–0.82 |
| all houses are like them | 0.95–1.09 |
| all are, and the dips caught a tenth of the larvae | 1.22–1.37 |

**2. *Aedes aegypti*, another container breeder, points to about 0.5–0.95.** Four surveys found 1.5–3.3 times as many pupae per house or per person in villages as in towns: [Managua](https://doi.org/10.1371/journal.pntd.0014256), [Thailand](https://doi.org/10.1179/136485908X252296), [Cambodia](https://doi.org/10.1111/j.1365-3156.2009.02368.x) and [Pune](https://doi.org/10.4103/ijph.IJPH_296_18). The range assumes that the towns have 10–1,000 times the built volume. We read only the abstracts, on PubMed. A survey in [Colombia](https://doi.org/10.1371/journal.pntd.0012605) found the opposite.

**3. Some evidence points above 1.**
- In [Delhi](https://doi.org/10.1098/rspb.2018.0826), *Aedes* numbers rose with the number of people to the power 1.24 or 2.01 in two types of deprived neighbourhood. These numbers were inferred from dengue cases, not counted. In rich areas they did not keep rising.
- *An. stephensi* itself gives no clear answer. Equal trapping in urban, peri-urban and rural sites caught 99, 10 and 0 around Dire Dawa, but 5, 2 and 31 around Awash ([doi:10.1186/s12936-025-05527-y](https://doi.org/10.1186/s12936-025-05527-y)).

### The width, 0.3

- **It covers the evidence.** 95% of the prior lies between 0.23 and 1.39, and 25% lies above 1. An SD of 0.2 would give 0.41–1.19, which leaves out part of the Kebri Dehar range at both ends.
- **The searches may say little about $\zeta$, so a narrow prior would look like a finding.** See the test below.
- **It is easier to narrow later.** Simulations drawn at 0.3 can be reweighted to 0.2. The other way round is unreliable, because too few draws fall in the tails.

$\zeta$ is cut off at zero because more buildings should not mean less room. This removes only 0.4% of the prior.

### Can the searches tell us $\zeta$?

Weakly, with the current placeholder prior for $\rho$. We simulated outcomes at the places and years of the 269 recorded searches from known values, then recovered $\zeta$. The real outcomes were not used, because $\zeta$ will be fitted to them.

| SD of the prior | SD after fitting, $\rho$ around 0.01 (placeholder) | $\rho$ around 0.0001 |
|--:|--:|--:|
| 0.2 | 0.17 | 0.09 |
| **0.3** | **0.23** | **0.10** |
| 0.4 | 0.26 | 0.11 |

- **$\rho$ decides it.** At $\rho$ = 0.01, 92% of the searches would almost surely succeed once the mosquito has settled ($\zeta$ = 0.8, $s_J$ = 0.3). More adults then change nothing. At 0.0001, 33% would.
- **$\zeta$ and $\rho$ trade off.** Many adults that are hard to find look like few that are easy to find. Their correlation after fitting is about −0.75 at $\rho$ around 0.01, and −0.94 at 0.0001. If $\rho$ were known to be 0.01, the SD would be 0.14 instead of 0.23.
- **The test is probably optimistic.** It replaces creep, jumps and chance with a front that moves out from Djibouti at a constant speed. In a one-off check that is not in the script, its adult numbers matched 24 runs of the full simulator on 25 km cells (median ratio 0.99).

### What $\zeta$ does to the spread

Three years after the introduction, with creep only (setup as in the table for $C_{\min}$; means of four runs):

| $\zeta$ | Habitat pixels occupied, $\xi$ = 10 km | Adults | Occupied, $\xi$ = 3 km |
|--:|--:|--:|--:|
| 0.4 | 19% | 0.7 million | 0.5% |
| 0.6 | 27% | 2.2 million | 0.7% |
| **0.8** | **33%** | **6.7 million** | **0.7%** |
| 1 | 37% | 21 million | 0.9% |
| 1.2 | 41% | 79 million | 1.0% |

From 0.4 to 1.2, adults rise about 100-fold, but the occupied area only doubles.

## A fault in the built-volume layer

The layer has straight edges near the border of Sudan, Eritrea and Ethiopia. They are in GHSL's own file, not made by our reprojection.

- **The clearest is at 14.62° N, between 35.5 and 37.2° E.** Going south, the share of 1 km cells with any buildings rises from 4% to 56% within two rows.
- **It changes what counts as habitat:** 20% of pixels within 20 km to the north, and 71% within 20 km to the south. The mean built volume is about the same on both sides, so faint settlement is affected, not towns.
- **Effect on the model:** creep will move more easily south of the line than north of it, for no real reason. The seven searched sites nearby are all in pixels above 1 million m³, so detection there should be little affected.
- **Elsewhere they look uncommon.** A search for sudden changes along lines of latitude found 46 in Africa, in 2,723 one-degree squares with buildings. Some may be real, since some country borders run straight. The search does not see edges that run north to south.

We have not corrected it.

## Where we left off

- **Next, build it:** built volume as a real input in place of the placeholder; the "stays" rule in the simulator.
- **The prior for $\rho$ needs an argument of its own.** It is still borrowed from the legacy model, and it decides how much the searches can say about $\zeta$.
- **Handle true zeros:** density dependence where there is no habitat, admin-1 units and countries with none, and a check that the port pixel and every found site have some.

**Reasons to come back to 30, or to $\zeta$'s prior:**
- a measured number of adults per house, or of larvae per container rather than per dip;
- a source for house volume in small settlements;
- fits in which $\zeta$ or $\xi$ is pushed to the edge of its prior;
- found sites with little built volume dying out in the model;
- counts of *An. stephensi* per house in both villages and towns, which would measure $\zeta$ directly.
