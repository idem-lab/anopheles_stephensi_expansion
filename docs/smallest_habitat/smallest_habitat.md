# The smallest habitat: what counts as habitat, and how many adults it holds

This note records why we chose these numbers and where we stopped, in case we come back to them. The figures come from [`calculations.R`](calculations.R) unless another source is given.

**Status, 23 December 2026:** decided, but not yet in the README's equations or the simulator.

## What we decided

| | Value | Alternative to switch to |
|:--|:--|:--|
| Habitat covariate | built volume only; `tcb` and `tcw` are dropped | natural water, as a separate term, if rural sites need it |
| Smallest habitat, $V_{\min}$ | 1,000 m³ of built volume per 12.8 km² pixel | — |
| **Adults it holds, $C_{\min}$** | **30, both sexes, fixed** | 15 (less invasive) or 60 |
| Creep into a pixel with no habitat | the female stays in her own pixel | she searches: her move is redrawn until she reaches habitat |

A pixel $c$ with built volume $V_c$ then has habitat

```math
h_c = \begin{cases} a_c \left(V_c / V_{\min}\right)^{\zeta} & V_c \ge V_{\min} \\ 0 & V_c < V_{\min} \end{cases} \qquad \zeta \ge 0, \qquad \kappa = \frac{a_c}{C_{\min}}
```

- **$\kappa$ is no longer inferred.** It is 12.76 / 30 = 0.43 km² per adult.
- **A pixel has room for** $C_{\min} (V_c / V_{\min})^{\zeta}$ adults. This is a ceiling: the average is lower, because growth is finite and numbers vary by chance.
- **$\zeta$ sets everything above the smallest habitat.** At 0, every habitat pixel holds 30 adults. At 1, every house holds the same number everywhere.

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

**Step 4 matters.** Without it, the survey points to 15 or fewer. With it, 30 is inside the range and 15 is below it. The README does not say outright which kind of adult the model counts.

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

## Where we left off

- **Next choice:** the prior for $\zeta$, above all its upper end. With $C_{\min}$ = 30, the middle habitat pixel has room for 84 adults at $\zeta$ = 0.3, 233 at 0.6 and 917 at 1. The most built-up pixel in Africa has room for about 1,000, 34,000 and 3.7 million.
- **Then build it:** equation (1), $\kappa$ and the symbols in the README; built volume as a real input in place of the placeholder; the "stays" rule in the simulator.
- **Handle true zeros:** density dependence where there is no habitat, admin-1 units and countries with none, and a check that the port pixel and every found site have some.

**Reasons to come back to 30:**
- a measured number of adults per house, or of larvae per container rather than per dip;
- a source for house volume in small settlements;
- fits in which $\zeta$ or $\xi$ is pushed to the edge of its prior;
- found sites with little built volume dying out in the model.
