# Part 1: Composite strength across curing methods (one-way ANOVA)

Sources: Session 9 notes, Session 9 notes code, Tutorial 9, Brooks Chapter 9.

Contents:

1. [The situation in plain words](#1-the-situation-in-plain-words)
2. [Vocabulary you need first](#2-vocabulary-you-need-first)
3. [1a: population, unit, response, factor, and what a causal claim needs](#3-1a-population-unit-response-factor-and-what-a-causal-claim-needs)
4. [1b: group summaries and boxplots](#4-1b-group-summaries-and-boxplots)
5. [1c: hypotheses and why not six t-tests](#5-1c-hypotheses-and-why-not-six-t-tests)
6. [1d: the classical ANOVA table and the F ratio](#6-1d-the-classical-anova-table-and-the-f-ratio)
7. [Formula sheet](#7-formula-sheet)
8. [Likely oral-exam questions](#8-likely-oral-exam-questions)

---

## 1. The situation in plain words

A lab makes composite specimens and cures them with one of **four methods**: ambient, thermal, uv and hybrid. Afterwards each specimen is broken and its strength is measured in MPa. There are **24 specimens per method, 96 in total**.

The engineering question is: *does the curing method change the average strength, and if so, which method is best?*

Part 1 answers the first half, the **global question** ("are all four mean strengths the same?"). Part 2 checks the assumptions, measures how big the effect is and finds out **which** methods differ.

**The link to Assignment 4 (Session 8):** there we compared **two** means with a t-test. Now there are **four** groups. Comparing every pair with its own t-test causes a multiple-testing problem (section 5), so we first ask one global question with **one-way ANOVA**.

---

## 2. Vocabulary you need first

| Term | Meaning in plain words |
|---|---|
| **Factor** | A categorical explanatory variable that splits the data into groups (Definition 9.1). Here: `curing_method`. |
| **Levels** | The categories of the factor. Here: ambient, thermal, uv, hybrid ($k = 4$). |
| **Response** | The quantitative outcome we measure. Here: `strength_mpa`. |
| **"One-way"** | One factor. It has **nothing** to do with one-sided tests. |
| **Group mean** $\bar x_i$ | Average strength in group $i$. |
| **Grand mean** $\bar x_{\cdot\cdot}$ | Average strength of all $N = 96$ specimens. |
| **Residual** $e_{ij}$ | $x_{ij} - \bar x_i$: how far a specimen is from its own group mean. |
| **Omnibus test** | A test of one global hypothesis about several parameters (Definition 9.2). It says *whether* the means differ, not *which*. |
| **Family-wise error rate** | P(at least one false "difference" among all tests we run). |
| **Balanced design** | All groups have the same size (Definition 9.3). Here yes: 24 each. |

**The model** (Session 9 notes p. 5, Brooks 9.2):

$$X_{ij} = \mu_i + \varepsilon_{ij}, \qquad \varepsilon_{ij} \sim N(0, \sigma^2) \text{ independent}$$

- $X_{ij}$ = strength of specimen $j$ in method $i$.
- $\mu_i$ = the true mean strength of method $i$.
- $\varepsilon_{ij}$ = random scatter of one specimen around its method's mean.
- $\sigma^2$ is the **same** in every group (like the pooled t-test). This is the "common variance" assumption that Part 2 checks.

---

## 3. 1a: population, unit, response, factor, and what a causal claim needs

| Item | Answer |
|---|---|
| Population | All composite specimens of this material that could be produced and cured by one of the four methods under the same lab conditions |
| Observational unit | One composite specimen |
| Response | `strength_mpa` (MPa, quantitative) |
| Factor | `curing_method` (categorical) |
| Levels | ambient, thermal, uv, hybrid ($k = 4$) |

This is step 1 of the **seven-step analysis order** (Session 9 notes p. 15, Brooks 9.6). The unit matters: if four pieces were cut from one plate, the plate (not the piece) would be the independent unit (Brooks 9.4: "4 measurements on each of 10 components ≠ 40 units").

### What design information a causal claim needs

A sentence like "hybrid curing **causes** higher strength" is a causal claim. For it to hold, the curing method must be the only systematic difference between the groups. Brooks 9.2 says random assignment of units to levels **can** support a causal claim, and Brooks 9.6 says the design must rule out systematic differences in **batches, handling and measurement**. Otherwise ANOVA only shows an **association**. The data file does not tell us how the study was run, so we would need to know:

- **How specimens were assigned to methods** (batches): were specimens from the same material batch randomly assigned to the four methods? If the hybrid specimens came from a better batch or a more experienced operator, that would look like a curing effect.
- **Whether specimens were cured one at a time or in groups** (independence): if several specimens were cured together in one oven or UV run, they share that run's conditions and are not independent observations (Brooks 9.4).
- **When and in what order specimens were made and tested** (handling, measurement): the specimen ids come in blocks (1–24 ambient, 25–48 thermal, 49–72 uv, 73–96 hybrid). If they follow production or test order, each method was handled at a different time, so changes over time (machine calibration, humidity) are **confounded** (mixed up) with the curing method.

None of this is given, so all results in this assignment are associations.

*Exam note:* the principle (random assignment; rule out batch, handling and measurement differences; independent units) is from the course. The examples (operator, oven run, calibration, humidity) are our own illustrations, and the id-block pattern is something we noticed in this dataset.

---

## 4. 1b: group summaries and boxplots

| Method | $n_i$ | mean (MPa) | SD (MPa) |
|---|---|---|---|
| ambient | 24 | 52.18 | 5.55 |
| thermal | 24 | 55.82 | 4.09 |
| uv | 24 | 55.42 | 3.44 |
| hybrid | 24 | 63.57 | 6.20 |

**Code:** `groupby("curing_method")["strength_mpa"].agg(n="size", mean="mean", std="std")`, as in Tutorial 9. Pandas' `std` divides by $n_i - 1$ (sample SD). `.reindex(methods)` only puts the rows in a sensible order.

### Reading the numbers and the boxplots

- **Between groups:** hybrid is clearly the highest (63.57 MPa), about 8 MPa above thermal and uv, which are almost equal. Ambient is lowest (52.18 MPa). The hybrid box lies almost entirely above the other three.
- **Within groups:** the spread inside each method (SD 3.44 to 6.20 MPa) is large compared with the gaps between ambient, thermal and uv. Their boxes overlap strongly. Even the weakest hybrid specimen (53.3 MPa) is weaker than many specimens of other methods.
- **Unusual point:** ambient has one specimen at 68.4 MPa, about 10 MPa above the rest of its group. It inflates the ambient SD. Part 2 follows it up as specimen 13.

**Why boxplots?** They show the centre, spread and outliers of each group side by side. This is step 3 of the seven-step order, and it is the "between vs. within" picture that ANOVA turns into numbers (Session 9 notes p. 4):

```
 same group means, small spread within        same group means, large spread within
    A      B      C                              A       B       C
           ::                                    :       :       :
    ::     --     ::                             :       --      :
    --            --                             --      :       --
    ::            ::                             :       :       :
 -> convincing difference                     -> groups overlap, not convincing
```

Our data are in between: hybrid is clearly separated, while ambient, thermal and uv overlap a lot.

---

## 5. 1c: hypotheses and why not six t-tests

$$H_0:\ \mu_{\text{ambient}} = \mu_{\text{thermal}} = \mu_{\text{uv}} = \mu_{\text{hybrid}} \qquad H_1:\ \text{not all four means are equal}$$

**Watch out (Session 9 notes p. 4):** $H_1$ does **not** say that all means differ. One differing pair is enough to make $H_0$ false.

### Why unadjusted pairwise t-tests are a poor default

With $k$ groups there are $k(k-1)/2$ pairs. For $k = 4$: **6 pairs**.

- Each test at $\alpha = 0.05$ has a 5% chance of a false "difference".
- Run six of them and the chance of **at least one** false difference, the **family-wise error rate**, is much bigger than 5%.
- The Session 9 simulation (all true means equal, $n = 10$ per group): about **0.12** for $k = 3$, **0.29** for $k = 5$, **0.62** for $k = 10$. For $k = 4$ it lies between 12% and 29%.

```
P(at least one false "difference")
0.6 |                                   *  (k=10)
0.3 |                  *  (k=5)
0.12|        *  (k=3)
0.05|--*-----------------------------------  alpha = one ANOVA test
    +--------------------------------------> number of groups k
```

So a "significant" pair might only be a result of running many tests. Brooks 9.2 adds that the exact rate is **not** $1 - 0.95^6$, because the six tests share data and are not independent; that is why the notebook does not compute that number.

**The fix:** one-way ANOVA answers the global question with **one** test at level $\alpha$. If the pairs matter, Tukey HSD (Part 2d) compares all pairs while keeping the family-wise error at $\alpha$.

---

## 6. 1d: the classical ANOVA table and the F ratio

### The idea: split the variation in two

Every specimen's distance to the grand mean splits into a "between" and a "within" part (Brooks 9.3):

$$\underbrace{x_{ij} - \bar x_{\cdot\cdot}}_{\text{total}} = \underbrace{(\bar x_i - \bar x_{\cdot\cdot})}_{\text{between}} + \underbrace{(x_{ij} - \bar x_i)}_{\text{within}}$$

Square the pieces and add over all specimens. Theorem 9.1 says:

$$SS_{\text{total}} = SS_{\text{between}} + SS_{\text{within}}, \qquad N - 1 = (k-1) + (N-k)$$

This identity always holds; it needs no normality. The assumptions only matter for the p-value.

### The table from the notebook

| Source | SS | df | MS | F | p |
|---|---|---|---|---|---|
| Between (curing method) | 1682.08 | $k-1 = 3$ | 560.69 | 22.94 | $3.6 \cdot 10^{-11}$ |
| Within (residual) | 2248.41 | $N-k = 92$ | 24.44 | | |
| Total | 3930.49 | $N-1 = 95$ | | | |

| step | formula | value |
|---|---|---|
| 1. mean square between | $SS_{\text{between}}/(k-1)$ | 1682.08 / 3 = 560.69 MPa² |
| 2. mean square within | $SS_{\text{within}}/(N-k)$ | 2248.41 / 92 = 24.44 MPa² |
| 3. F ratio | $MS_{\text{between}}/MS_{\text{within}}$ | 560.69 / 24.44 = **22.94** |
| 4. p-value | $P(F_{3,92} \ge 22.94)$ | $3.6 \cdot 10^{-11}$ |
| 5. decision | $p < 0.05$ | reject $H_0$ |

**Conclusion:** mean strength is **not** the same for all four curing methods. ANOVA does not yet say which ones differ.

**Code:** `ols("strength_mpa ~ C(curing_method)", data=strength).fit()` fits the group-means model; `C(...)` tells statsmodels the factor is categorical. `anova_lm(model, typ=2)` gives SS, df, F and p, as in the Session 9 code. `anova_lm` has no Total row or MS column, so the notebook builds them by hand from the SS and df.

A nice check: $\sqrt{MS_{\text{within}}} = \sqrt{24.44} \approx 4.94$ MPa is the pooled within-group SD, and it sits between the group SDs 3.44 and 6.20.

### What the F ratio compares

$F$ is "**signal / noise**" again (Session 9 notes p. 6):

- $MS_{\text{within}}$ estimates $\sigma^2$ **always**, whether $H_0$ is true or not. It is the noise.
- $MS_{\text{between}}$ estimates $\sigma^2$ **only if $H_0$ is true**. If the true means differ, it gets inflated by their separation.
- So under $H_0$: $F \approx 1$. If $H_0$ is false: $F$ is large.

Here $MS_{\text{between}}$ is about **23 times** $MS_{\text{within}}$, far more than the scatter of specimens within a method can explain.

**Why only the upper tail?** Evidence against $H_0$ only shows up as a *large* $F$ (Theorem 9.2). A tiny $F$ means the means are closer than expected, which is not evidence of a difference.

```
F(3, 92) density under H0
 |\
 | \
 |  \__
 |     \____
 |          \______________ . . . . . . . . . . . . . |
 +--1------------------------------------------------22.94-->
   typical under H0                           ours: far in the tail, p = 3.6e-11
```

**The link to Session 8:** with two groups and a common variance, $F = t^2$ of the **pooled** t-test. So ANOVA extends the pooled t-test, not Welch's t-test. That is why Part 2 has to check the common-variance assumption.

---

## 7. Formula sheet

| | |
|---|---|
| Model | $X_{ij} = \mu_i + \varepsilon_{ij}$, $\varepsilon_{ij} \sim N(0, \sigma^2)$ independent |
| Hypotheses | $H_0: \mu_1 = \dots = \mu_k$; $H_1$: not all equal |
| Number of pairs | $k(k-1)/2$ |
| $SS_{\text{between}}$ | $\sum_i n_i(\bar x_i - \bar x_{\cdot\cdot})^2$ |
| $SS_{\text{within}}$ | $\sum_i\sum_j (x_{ij} - \bar x_i)^2$ (sum of squared residuals) |
| Identity | $SS_{\text{total}} = SS_{\text{between}} + SS_{\text{within}}$; $N-1 = (k-1) + (N-k)$ |
| Mean squares | $MS_{\text{between}} = SS_{\text{between}}/(k-1)$, $MS_{\text{within}} = SS_{\text{within}}/(N-k)$ |
| F test | $F = MS_{\text{between}}/MS_{\text{within}} \sim F_{k-1,\,N-k}$ under $H_0$ |
| p-value | `f.sf(F, k-1, N-k)` (upper tail) |
| statsmodels | `ols("y ~ C(group)", data=df).fit()`, then `anova_lm(model, typ=2)` |

---

## 8. Likely oral-exam questions

1. **What does "one-way" mean?** One factor (curing method). It has nothing to do with one-sided tests.
2. **State the ANOVA hypotheses.** $H_0$: all four mean strengths are equal; $H_1$: not all are equal. One differing pair is enough for $H_1$.
3. **Why not just do six t-tests?** The family-wise error rate grows with the number of tests, so a "significant" pair might just come from testing many times. ANOVA asks one global question at level $\alpha$.
4. **What does the F ratio compare?** Variation between group means vs. variation within groups. Under $H_0$ both estimate $\sigma^2$, so $F \approx 1$; here $F = 22.94$.
5. **What are the degrees of freedom here?** $k - 1 = 3$ between, $N - k = 92$ within, $N - 1 = 95$ total.
6. **What does $MS_{\text{within}}$ estimate?** The common error variance $\sigma^2$ (24.44 MPa²), whether or not $H_0$ is true.
7. **Does a significant F tell you which methods differ?** No. It is an omnibus test; Tukey HSD answers the pairwise question.
8. **Why is only the upper tail used?** Only a large $MS_{\text{between}}$ relative to $MS_{\text{within}}$ is evidence against equal means.
9. **How is ANOVA related to the t-test?** With two groups, $F = t^2$ of the pooled t-test. It extends the pooled, equal-variance test, not Welch.
10. **Can we say hybrid curing causes higher strength?** Not from these data alone. That needs random assignment of specimens to methods and random test order; neither is documented.
