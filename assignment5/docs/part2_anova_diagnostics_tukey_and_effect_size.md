# Part 2: Diagnostics, post-hoc comparisons, and magnitude (ANOVA assumptions, Welch, Tukey HSD, eta-squared)

Sources: Session 9 notes, Session 9 notes code, Tutorial 9, Brooks Chapter 9.

Contents:

1. [The situation in plain words](#1-the-situation-in-plain-words)
2. [Vocabulary you need first](#2-vocabulary-you-need-first)
3. [2a: independence and residual diagnostics](#3-2a-independence-and-residual-diagnostics)
4. [2b: classical or Welch ANOVA?](#4-2b-classical-or-welch-anova)
5. [2c: eta-squared](#5-2c-eta-squared)
6. [2d: Tukey HSD](#6-2d-tukey-hsd)
7. [2e: the recommendation in MPa](#7-2e-the-recommendation-in-mpa)
8. [Formula sheet](#8-formula-sheet)
9. [Likely oral-exam questions](#9-likely-oral-exam-questions)

---

## 1. The situation in plain words

Part 1 found $F(3, 92) = 22.94$, $p = 3.6 \cdot 10^{-11}$: the four curing methods do **not** all have the same mean strength. That leaves three questions:

1. **Can we trust that F test?** It assumes independent, normal errors with a common variance. (2a, 2b)
2. **How big is the effect?** (2c, $\eta^2$)
3. **Which methods differ, and by how many MPa?** (2d, Tukey HSD)

At the end we turn everything into an engineering recommendation (2e).

**The link to Part 1:** the F test is only as good as the model $X_{ij} = \mu_i + \varepsilon_{ij}$, $\varepsilon_{ij} \sim N(0, \sigma^2)$. Part 2 checks each piece of that model, then goes beyond "yes/no" to differences in MPa.

---

## 2. Vocabulary you need first

| Term | Meaning in plain words |
|---|---|
| **Residual** $e_{ij} = x_{ij} - \bar x_i$ | A specimen minus its own group mean. It estimates the error $\varepsilon_{ij}$. |
| **Fitted value** | In one-way ANOVA: the group mean $\bar x_i$. So all specimens of one method share one fitted value. |
| **Common variance** | Every group has the same true spread $\sigma^2$. Needed to pool the groups into one $MS_{\text{within}}$. |
| **Welch's ANOVA** | Version of the F test that does **not** assume equal variances; uses adjusted df. |
| **Post-hoc test** | A follow-up after the omnibus test, to find which pairs differ. |
| **Tukey HSD** | "Honestly significant difference": all pairwise intervals at once, family-wise error kept at $\alpha$. |
| **Simultaneous CI** | A set of intervals that **all** cover their true differences with 95% probability together. |
| **Adjusted p-value** | A pairwise p-value corrected for the fact that we look at all 6 pairs. |
| **$\eta^2$ (eta-squared)** | Share of the observed squared variation that lies between the groups. |

The three model assumptions and how to check each one (Session 9 notes p. 9–10, Brooks Table 9.2):

| Assumption | How to check | If it fails |
|---|---|---|
| Independence | **From the design** – no plot can check it | p too small; use one value per unit |
| Normal errors | QQ-plot of the **residuals** (not raw $y$) | mild skew + equal $n_i$: p still OK; outliers: check the data |
| Common variance | group SDs, residual vs. fitted | Welch ANOVA |

---

## 3. 2a: independence and residual diagnostics

### Independence

Independence means one specimen tells you nothing about another. It **cannot** be seen in a plot (Brooks 9.4); it comes from how the data were produced. The description says "independent composite specimens", so each is a separate unit measured once. That is only credible if specimens were not cured together in shared batches or cut from one plate per method. This is not stated, so independence is an **assumption taken from the description**.

If it fails, the SE is too small and the p-value too small: the analysis looks more certain than it is.

### Group spreads

| Method | ambient | thermal | uv | hybrid |
|---|---|---|---|---|
| SD (MPa) | 5.55 | 4.09 | 3.44 | 6.20 |

Largest / smallest = 6.20 / 3.44 = **1.80**.

### Residual versus fitted

Because the fitted value is the group mean, the plot has **four vertical strips**, one per method:

```
residual
 +16 |   o                     <- specimen 13 (ambient)
 +10 |   :                          :
   0 |---:-------:----:-------------:---   all strips centred on 0
 -10 |   :       :    :             :
     +---+-------+----+-------------+--> fitted = group mean
       52.2    55.4 55.8          63.6
      ambient   uv thermal       hybrid
```

- All strips are centred on 0 (they must be: residuals in each group sum to 0).
- Hybrid is widest (about −10 to +10 MPa), uv narrowest. The spreads differ somewhat but not extremely.
- **Specimen 13** (ambient, 68.41 MPa) has a residual of **+16.23 MPa**, above all others.

### QQ-plot of the residuals

The residuals lie close to the straight line; only specimen 13 sits clearly above it at the top right. So the normal-error assumption is reasonable apart from that one specimen. It should be **checked in the test records** (preparation or test fault), not deleted.

**Code:** `probplot(model_a.resid, dist="norm", plot=ax)`. Note `model_a.resid`, **not** `strength["strength_mpa"]` (Session 9 notes p. 10).

### Why the pooled raw response is the wrong normality check (exam favourite)

The model says the **errors** around each group mean are normal, not the strengths themselves. If you pool all 96 raw strengths, you mix four groups with different centres. Even if every group is perfectly normal, the mixture can look skewed or bimodal:

```
 group A   group B          pooled raw y
   /\        /\                /\    /\
  /  \      /  \     -->      /  \__/  \      looks bimodal = "not normal"
 /    \    /    \            /          \     but only because the means differ!
```

So a QQ-plot of raw $y$ mostly shows the **differences between methods**, which is exactly what we want to test. Residuals $e_{ij} = x_{ij} - \bar x_i$ remove each group's mean and keep only the within-group scatter (Session 9 notes p. 9, simulated: two normal groups with means 10 and 16 give a bimodal pooled histogram).

---

## 4. 2b: classical or Welch ANOVA?

### Is the common-variance model credible?

The notebook says **yes, for this design**. The reasons:

- The SD ratio 1.80 is moderate, and part of the ambient spread is due to the single specimen 13.
- The design is **balanced** (24 per method). Session 9 notes p. 10: the worst case for classical ANOVA is unequal spreads **and** unequal $n_i$. Balance protects the classical F test (Brooks 9.4).
- There is no formal pre-test that decides for you (Brooks 9.4: "a preliminary variance test should not automatically decide"). You judge the plots, group sizes and design.

### Welch's ANOVA as a sensitivity analysis

| | F | df | p |
|---|---|---|---|
| classical ANOVA | 22.94 | (3, 92) | $3.6 \cdot 10^{-11}$ |
| Welch ANOVA | 15.57 | (3, 49.94) | $2.8 \cdot 10^{-7}$ |

**Code:** `anova_oneway(strength["strength_mpa"], groups=strength["curing_method"], use_var="unequal")`, as in Session 9 notes p. 11.

Welch weights each group by its own variance and reduces the denominator df (92 → 49.94), so its F is smaller and its p larger. **Both still reject $H_0$ very clearly.** The conclusion "mean strength differs between methods" does not depend on the equal-variance assumption. That is what a sensitivity analysis is for: try the alternative and see if the answer changes.

**When would it matter?** The Session 9 example: three server configs with SDs 1.15, 14.45, 1.15 and sizes 10, 4, 10. Classical $p = 0.44$, Welch $p = 0.003$: completely different conclusions, because a small group had a huge spread.

### Why Welch is not paired with ordinary Tukey (exam favourite)

Tukey HSD uses the **pooled** $MS_{\text{within}}$ in every pairwise interval (Theorem 9.3). If unequal variances are your reason to choose Welch, then that pooled variance is the wrong noise level for the pairs: intervals would be too narrow for high-variance pairs and too wide for low-variance ones.

| Omnibus test | Compatible pairwise follow-up |
|---|---|
| Classical ANOVA (pooled $\sigma^2$) | Tukey HSD (Tukey–Kramer) |
| Welch ANOVA (unequal variances) | Games–Howell (not in the course libraries) |

Since the classical model is credible here, the notebook uses **classical ANOVA + Tukey**, and Welch only as a check.

---

## 5. 2c: eta-squared

$$\eta^2 = \frac{SS_{\text{between}}}{SS_{\text{total}}} = \frac{1682.08}{3930.49} = \mathbf{0.428}$$

**In words:** about **43%** of the observed squared variation of strength around the grand mean lies **between** the four method means; the other 57% is variation between specimens **within** the same method.

```
SS_total = 3930.49
|=========== between 1682.08 (43%) ===========|============== within 2248.41 (57%) ==============|
```

### What $\eta^2$ is not (Tutorial 9 "common mistakes")

- **Not causation:** it does not say that curing *causes* 43% of the strength. Whether the differences are caused by curing depends on random assignment (Part 1a), not on the size of $\eta^2$.
- **Not a probability:** it is not "the chance that curing method decides a specimen's strength".
- **A sample description:** it describes these 96 specimens and can overstate the population effect, especially in small samples (Brooks 9.5).

**Why report it at all?** The p-value says **whether** the means differ; $\eta^2$ says **how much** of the variation is between groups. For engineering, the Tukey intervals in MPa are even more useful, because $\eta^2$ has no units.

**The link to Part 3:** $\eta^2$ is the ANOVA version of regression's $R^2 = SS_{\text{model}}/SS_{\text{total}}$.

---

## 6. 2d: Tukey HSD

**Why we may use it:** the classical ANOVA is credible (2b) **and** significant ($p = 3.6 \cdot 10^{-11}$). Both conditions of the task are met.

**What it does:** builds intervals for all 6 pairwise differences at once, so that **all six** cover their true values with 95% probability together (family-wise error 0.05). Theorem 9.3, equal $n$:

$$(\bar x_i - \bar x_j) \pm q_{0.95;\,k,\,N-k}\sqrt{\frac{MS_{\text{within}}}{n}}$$

$q$ comes from the **studentized-range** distribution. It replaces the t value and is larger, because it protects all pairs at once. With equal $n$ every interval has the same half-width; here it is (15.13 − 7.66)/2 ≈ **3.73 MPa**.

**Code:** `pairwise_tukeyhsd(strength["strength_mpa"], strength["curing_method"], alpha=0.05)`. `meandiff` is **group2 − group1** (groups in alphabetical order), so the table below writes each difference in that direction.

### Results

| Difference | estimate (MPa) | 95% simultaneous CI (MPa) | adj. $p$ | distinguished? |
|---|---|---|---|---|
| hybrid − ambient | 11.39 | [7.66; 15.13] | $2.3 \cdot 10^{-11}$ | yes |
| thermal − ambient | 3.64 | [−0.09; 7.37] | 0.059 | no |
| uv − ambient | 3.24 | [−0.50; 6.97] | 0.11 | no |
| thermal − hybrid | −7.75 | [−11.49; −4.02] | $2.7 \cdot 10^{-6}$ | yes |
| uv − hybrid | −8.16 | [−11.89; −4.42] | $8.0 \cdot 10^{-7}$ | yes |
| uv − thermal | −0.40 | [−4.14; 3.33] | 0.99 | no |

A pair is "distinguished" when its simultaneous interval **excludes 0** (Brooks 9.5).

```
                 -12     -8     -4      0      4      8     12    16
hybrid-ambient                          |       [=======*=======]
thermal-ambient                        [|=====*======]
uv-ambient                            [=|====*=====]
thermal-hybrid     [=======*=======]    |
uv-hybrid        [=======*=======]      |
uv-thermal                    [======*==|===]
```

**Reading:** hybrid differs from **all three** others: about 11.4 MPa above ambient, 7.8 MPa above thermal and 8.2 MPa above uv. Ambient, thermal and uv are **not distinguished** from each other.

The pvalues in `tukey.summary()` are rounded to "0.0"; the notebook prints `tukey.pvalues` with more digits so we can report e.g. $2.3 \cdot 10^{-11}$ instead of "0".

### Not significant is not equal (exam favourite)

"Not distinguished" ≠ "equal means" (Session 9 notes p. 13: "not significant ≠ equivalent").

- thermal − ambient: interval [−0.09; 7.37] contains 0, **but also** differences up to about 7 MPa. Adjusted $p = 0.059$ is close to 0.05. The data cannot rule out a practically relevant gap.
- Only uv − thermal ([−4.14; 3.33]) is centred near 0, and even it allows a few MPa either way.

---

## 7. 2e: the recommendation in MPa

The task asks to keep four things apart. The notebook's answer, condensed:

| Aspect | What we say |
|---|---|
| **Global question** | Mean strength differs between methods: $F(3, 92) = 22.94$, $p = 3.6 \cdot 10^{-11}$; Welch agrees ($F = 15.57$, $p = 2.8 \cdot 10^{-7}$); $\eta^2 = 0.43$ |
| **Pairwise** | Hybrid (63.6 MPa) beats ambient by 11.4 [7.7; 15.1], thermal by 7.8 [4.0; 11.5], uv by 8.2 [4.4; 11.9] MPa. Ambient (52.2), thermal (55.8), uv (55.4) not distinguished – not proof of equality |
| **Practical importance** | A gain of at least 4 and likely 8–11 MPa is about 15–20% of a typical 52–56 MPa. Whether that matters depends on the design strength and the cost of hybrid curing (not given). Within-method SDs of 3.4–6.2 MPa mean single hybrid specimens can still be weaker than good specimens of other methods |
| **Diagnostics** | Independence from description; QQ-plot near normal; moderate SD differences handled by balance and confirmed by Welch; specimen 13 to be checked |
| **Recommendation** | Prefer **hybrid** if higher mean strength is the goal; no basis to choose among the other three on strength alone |
| **Design limitations** | Random assignment, shared curing batches and test order unknown (ids in blocks by method) → association, not causation; only this material and these curing conditions |

This follows step 7 of the seven-step order: effect in units, uncertainty, practical importance, design limits, association vs. causation.

---

## 8. Formula sheet

| | |
|---|---|
| Residual | $e_{ij} = x_{ij} - \bar x_i$ (`model.resid`) |
| Normality check | `probplot(model.resid, dist="norm", plot=ax)` – residuals, not raw $y$ |
| Spread check | group SDs, ratio largest/smallest; residual vs. fitted |
| Welch ANOVA | `anova_oneway(y, groups=g, use_var="unequal")` |
| Effect size | $\eta^2 = SS_{\text{between}}/SS_{\text{total}}$ |
| Tukey–Kramer CI | $(\bar x_i - \bar x_j) \pm q_{1-\alpha;k,N-k}\sqrt{\frac{MS_{\text{within}}}{2}\left(\frac1{n_i} + \frac1{n_j}\right)}$ |
| Tukey, equal $n$ | margin $= q_{1-\alpha;k,N-k}\sqrt{MS_{\text{within}}/n}$ |
| Tukey in Python | `pairwise_tukeyhsd(y, g, alpha=0.05)`; `meandiff` = group2 − group1; `.pvalues` for full precision |
| Pairing rule | classical → Tukey; Welch → Games–Howell (not ordinary Tukey) |

---

## 9. Likely oral-exam questions

1. **How do you check independence?** From the design (how specimens were made, cured and tested), never from a plot. If violated, SEs and p-values are too small.
2. **Why a QQ-plot of the residuals and not of the raw strengths?** The model assumes normal errors around each group mean. Pooled raw data mix four groups with different means and can look non-normal even when every group is normal.
3. **What does the residual-vs-fitted plot look like in ANOVA?** Vertical strips, one per group, at the group means. Their widths show whether the spreads are similar.
4. **When is unequal variance a real problem?** When unequal spreads come together with unequal group sizes. Our design is balanced, which protects the classical test.
5. **Why run Welch's ANOVA if you keep the classical one?** As a sensitivity check: if both agree, the conclusion does not hinge on the equal-variance assumption. Here both reject clearly.
6. **Why not Welch + Tukey?** Tukey uses the pooled $MS_{\text{within}}$; if you doubted equal variances enough to use Welch, the pooled SE is wrong. The Welch partner is Games–Howell.
7. **What does $\eta^2 = 0.428$ mean?** 43% of the observed squared variation in strength lies between the method means. It is descriptive, not causal and not a probability.
8. **What does Tukey HSD control?** The family-wise error rate: the chance of at least one false difference among all 6 pairs stays at 5%.
9. **Why is the Tukey critical value bigger than a t value?** It must cover all pairs at once (studentized range), so each interval is wider.
10. **Thermal vs. ambient is not significant. Are they equal?** No. The interval [−0.09; 7.37] MPa still allows a 7 MPa difference. Not distinguished ≠ equal.
11. **What would you do about specimen 13?** Check the test records for a preparation or test fault; keep it unless an error is documented.
