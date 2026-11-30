# Part 2: Goodness of fit to the historical event mix (chi-square goodness-of-fit test)

Sources: Session 11 notes (pp. 2–8), Session 11 notes code, Tutorial 11, Brooks Chapter 11.2, 11.3 and 11.6.

Contents:

1. [The situation in plain words](#1-the-situation-in-plain-words)
2. [Vocabulary you need first](#2-vocabulary-you-need-first)
3. [2a: hypotheses, expected counts and the guideline](#3-2a-hypotheses-expected-counts-and-the-guideline)
4. [2b: contributions, chi-square, df and p-value](#4-2b-contributions-chi-square-df-and-p-value)
5. [2c: which categories drive the result](#5-2c-which-categories-drive-the-result)
6. [2d: conclusion, and why it names no cause](#6-2d-conclusion-and-why-it-names-no-cause)
7. [Formula sheet](#7-formula-sheet)
8. [Likely oral-exam questions](#8-likely-oral-exam-questions)

---

## 1. The situation in plain words

Historically, safety events were split like this:

| sensor | network | mechanical | power |
|---|---|---|---|
| 50% | 25% | 15% | 10% |

This model was **written down before** anyone looked at the new data. Now we have 270 new events. **Question:** is the new mix still compatible with the old 50/25/15/10 split, or has it changed?

We look at **one** categorical variable (event type) and compare it with a **given** distribution. That is a **goodness-of-fit (GOF)** test, the first of the three questions in Table 11.1.

**The link to Part 1:** we use only the bottom margin of Part 1's table (109, 70, 64, 27). The site labels play no role here.

**The idea in one line** (notes p. 3): compare what we **counted** ($O$) with what we would **expect if $H_0$ were true** ($E$). If they are far apart, $H_0$ is in trouble.

---

## 2. Vocabulary you need first

| Term | Meaning in plain words |
|---|---|
| **Specified (null) probabilities** $p_{j,0}$ | The shares $H_0$ claims for each category, given in advance. They sum to 1. |
| **Observed count** $O_j$ | What we counted in category $j$. |
| **Expected count** $E_j$ | What we would expect to count if $H_0$ were exactly true: $n \cdot p_{j,0}$. Need not be a whole number. |
| **Contribution** | $(O_j - E_j)^2 / E_j$: one category's share of the total discrepancy. |
| **Pearson chi-square statistic** $\chi^2$ | The sum of all contributions (Definition 11.2). 0 = perfect agreement. |
| **Degrees of freedom (df)** | Number of counts that can vary freely. For GOF with fully specified $p_{j,0}$: $k - 1$. |
| **Chi-square distribution** $\chi^2_{df}$ | The reference curve for the statistic under $H_0$. A sum of $df$ squared standard normal variables (Brooks 5.4). |
| **Expected-count guideline** | Every $E_j \ge 5$ before trusting the $\chi^2$ curve. A guideline, not a law, and about **expected**, not observed, counts. |

---

## 3. 2a: hypotheses, expected counts and the guideline

### Hypotheses (probability notation and in words)

- $H_0$: $p_\text{sensor} = 0.50,\ p_\text{network} = 0.25,\ p_\text{mechanical} = 0.15,\ p_\text{power} = 0.10$. The event-type mix still equals the historical mix.
- $H_1$: at least one $p_j$ differs from its specified value. The mix has changed.

Note that $H_1$ is not "all differ" and has no direction. It is just "the model is wrong somewhere".

### Expected counts

$$E_j = n \cdot p_{j,0}, \qquad n = 270$$

```python
p0 = np.array([0.50, 0.25, 0.15, 0.10])
expected_gof = n * p0
```

| type | $p_{j,0}$ | observed $O_j$ | expected $E_j$ |
|---|---|---|---|
| sensor | 0.50 | 109 | 270 × 0.50 = 135.0 |
| network | 0.25 | 70 | 270 × 0.25 = 67.5 |
| mechanical | 0.15 | 64 | 270 × 0.15 = 40.5 |
| power | 0.10 | 27 | 270 × 0.10 = 27.0 |
| total | 1.00 | 270 | 270.0 |

Both columns add to 270: the expected counts share out the **same** total according to $H_0$. Showing $O$ and $E$ side by side **before** any test is the course's standard first step (Tutorial 11 builds the same table).

### The guideline

The smallest expected count is **27.0** (power), far above 5. So the chi-square approximation is fine. Brooks 11.2 calls "every $E \ge 5$" a *conservative introductory guideline*. It is about the **expected** counts, because those describe the null distribution; a small **observed** count is not a problem in itself.

---

## 4. 2b: contributions, chi-square, df and p-value

### Each category's contribution

$$\text{contribution}_j = \frac{(O_j - E_j)^2}{E_j} = \left(\frac{O_j - E_j}{\sqrt{E_j}}\right)^2$$

The right-hand form shows what it is: a **squared, standardised miss** (notes p. 3). We divide by $E_j$ because a miss of 10 is large if you expected 20 and small if you expected 200.

| type | $O - E$ | $(O-E)^2/E$ |
|---|---|---|
| sensor | −26.0 | 676 / 135 = **5.007** |
| network | +2.5 | 6.25 / 67.5 = **0.093** |
| mechanical | +23.5 | 552.25 / 40.5 = **13.636** |
| power | 0.0 | **0.000** |
| **sum** | 0 | $\chi^2 = $ **18.736** |

Notice that the $O - E$ column sums to 0. That is always so, and it is the reason for the degrees of freedom below.

### Degrees of freedom

$$df = k - 1 = 4 - 1 = 3$$

**Why $k - 1$?** The counts must add up to $n = 270$. Once you know three of them, the fourth is fixed (notes p. 5). So only three counts can vary freely. No parameter was estimated from the data, so nothing more is subtracted.

Compare the Poisson example in the notes (Example 11.2): there the rate $\lambda$ was **estimated from the same data**, so $df = k - 1 - m = 8 - 1 - 1 = 6$, and the code used `ddof=1`. Our historical probabilities were fixed in advance, so `ddof` stays at its default 0.

### The p-value and why only the upper tail

```python
gof = stats.chisquare(observed, f_exp=expected_gof)
```

`stats.chisquare` sums the same contributions and looks up the $\chi^2_{k-1}$ tail. It returns $\chi^2 = 18.736$ (matching our hand sum) and $p = 0.00031$.

$$p = P\left(\chi^2_3 \ge 18.736 \mid H_0\right) = 0.00031$$

```
 density of chi-square with 3 df
   |  .--.
   | /    '.
   |/       '--.
   |            '----.___                       p = 0.00031
   +-----------------------|----------------------|----->
   0                     7.81                   18.74
                    (5% cut-off)             (observed)
```

A sum of squares can never be negative, and **only large values** speak against $H_0$ (the same logic as the F-test in Session 9). So the p-value is always the **upper** tail. The 5% cut-off of $\chi^2_3$ is about 7.81 (looked up for this doc, not in the notebook); our 18.74 is far beyond it.

**Decision at $\alpha = 0.05$:** $p = 0.00031 < 0.05$, so **reject $H_0$**.

**What the p-value means:** if the historical mix were still true, a discrepancy at least this large would occur in only about 3 of 10,000 samples of 270 events. It is **not** the probability that $H_0$ is true (Brooks 11.6, step 7).

---

## 5. 2c: which categories drive the result

| type | contribution | share of $\chi^2$ | direction |
|---|---|---|---|
| mechanical | 13.636 | about 73% | **more** than expected (64 vs. 40.5; 23.7% instead of 15%) |
| sensor | 5.007 | about 27% | **fewer** than expected (109 vs. 135; 40.4% instead of 50%) |
| network | 0.093 | ≈ 0 | slightly more (70 vs. 67.5) |
| power | 0.000 | 0 | exactly as expected (27 vs. 27) |

So the whole result comes from two categories: a **surplus of mechanical** events and a **shortage of sensor** events. This mirrors Brooks Example 11.1, where alignment was above and contamination below its expected count.

### Why the global test cannot tell you this

$\chi^2$ is **one number**. To get it we:

1. **squared** each miss, which throws away the **sign** (above or below?), and
2. **summed** them, which throws away **which category** the miss came from.

So very different patterns can give the same $\chi^2$ and the same $p$. The test only says "the counts as a whole do not fit $H_0$". The **location** comes from the individual contributions, and the **direction** from the sign of $O - E$. This is the GOF version of the residuals you will see in Part 3.

---

## 6. 2d: conclusion, and why it names no cause

**Conclusion in the language of the categories:** at $\alpha = 0.05$ we reject $H_0$ ($\chi^2(3) = 18.74$, $p = 0.0003$). The recorded event mix is hard to reconcile with the historical 50/25/15/10% model. Mechanical events make up a larger share than expected (23.7% vs. 15%) and sensor events a smaller share (40.4% vs. 50%); network and power agree with the model.

### Why the test says nothing about the cause

The test compares counts with a reference model. It contains **no information about why** they differ (notes p. 5: "It does NOT say why: process? inspection?"). Possible explanations that the data cannot separate:

- a real change in operations (ageing equipment → more mechanical events; a sensor upgrade → fewer sensor events),
- a change in **how events are classified or reported**,
- these **three sites and this period** differ from the data behind the historical model.

The records are observational, so none of these can be ruled out without further investigation.

### Two extra points worth knowing for the exam

- **The model was fixed in advance.** That is what makes $df = k - 1$ and the p-value valid. If we had chosen the reference probabilities after looking at the data, the test would be meaningless.
- **Equal site weights.** Because the design took exactly 90 events per site (Part 1), the overall mix of 270 gives each site the same weight. If the sites produce very different numbers of events in reality, the true overall mix could differ from this pooled sample. This is a limitation of applying a one-sample GOF test to data collected as three site samples.

---

## 7. Formula sheet

| Quantity | Expression / code |
|---|---|
| Hypotheses | $H_0: p_j = p_{j,0}$ for every $j$; $H_1$: at least one differs |
| Expected count | $E_j = n\,p_{j,0}$ |
| Contribution | $(O_j - E_j)^2 / E_j$ |
| Pearson statistic | $\chi^2 = \sum_j (O_j - E_j)^2 / E_j$ |
| df, specified model | $k - 1$ |
| df, $m$ parameters estimated from the data | $k - 1 - m$; `chisquare(..., ddof=m)` |
| p-value (upper tail only) | $P(\chi^2_{df} \ge \chi^2_\text{obs})$ |
| SciPy | `stats.chisquare(observed, f_exp=expected)` returns statistic and p-value |
| Guideline | all $E_j \ge 5$ (expected, not observed counts) |

---

## 8. Likely oral-exam questions

1. **What is a goodness-of-fit test?** It compares one categorical variable's observed counts with the counts expected under a distribution specified in $H_0$.
2. **How do you get the expected counts?** $E_j = n p_{j,0}$, e.g. mechanical $270 \times 0.15 = 40.5$.
3. **Why divide by $E$ in each term?** To standardise the miss: a miss of 23.5 matters more when 40.5 was expected than when 135 was expected.
4. **Why $df = k - 1$?** The counts must sum to $n$, so the last one is determined by the others. Subtract one more for each parameter estimated from the same data.
5. **Why is the p-value always the upper tail?** $\chi^2$ is a sum of squares; only large values mean disagreement with $H_0$.
6. **What does $p = 0.0003$ mean?** If the historical mix were true, a $\chi^2$ of 18.74 or more would happen with probability 0.0003. It is not the probability that $H_0$ is true.
7. **Which categories cause the rejection, and how do you know?** Mechanical (above expected, contribution 13.6) and sensor (below, 5.0); the contributions and the signs of $O - E$ show it, not the global $\chi^2$.
8. **Does rejecting $H_0$ tell you why the mix changed?** No. It may be a real operational change, a change in classification, or different sites or period. The test only compares counts with a model.
9. **Is the guideline about observed or expected counts?** Expected counts. It is a practical guideline for the approximation, not a mathematical law.
10. **Can you use a chi-square GOF test on binned measurements to check normality?** Not in this course. The result depends on the bin boundaries and discards information within bins; normality is checked with QQ-plots and Shapiro–Wilk (Session 7).
