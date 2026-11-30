# Part 4: A sparse 2×2 safety table (Fisher's exact test)

Sources: Session 11 notes (pp. 6, 14–17), Session 11 notes code, Brooks Chapter 11.3 (pooling), 11.4 and 11.6.

**Read Part 3's doc first.** Part 4 builds the same kind of table and the same expected counts, but the counts are too small to trust the $\chi^2$ curve.

Contents:

1. [The situation in plain words](#1-the-situation-in-plain-words)
2. [Vocabulary you need first](#2-vocabulary-you-need-first)
3. [4a: the table, row percentages and hypotheses](#3-4a-the-table-row-percentages-and-hypotheses)
4. [4b: expected counts and why chi-square is questionable](#4-4b-expected-counts-and-why-chi-square-is-questionable)
5. [4c: Fisher's exact test](#5-4c-fishers-exact-test)
6. [4d: no pooling, and what study comes next](#6-4d-no-pooling-and-what-study-comes-next)
7. [The three questions side by side](#7-the-three-questions-side-by-side)
8. [Formula sheet](#8-formula-sheet)
9. [Likely oral-exam questions](#9-likely-oral-exam-questions)

---

## 1. The situation in plain words

An **interlock** is a safety device that stops a machine when something is wrong. An **unwanted trip** is when it stops the machine for no good reason: annoying and costly, and it tempts people to bypass the interlock.

A small **pilot** compared two designs, 20 trials each:

- existing interlock: **1** unwanted trip in 20 trials,
- modified interlock: **7** unwanted trips in 20 trials.

**Question:** do the two designs have different trip probabilities? With only 8 trips in total, the table is **sparse**, and the usual chi-square approximation becomes shaky. The course's answer for a sparse $2 \times 2$ table is **Fisher's exact test** (notes p. 14, option c).

**The link to Assignment 3:** each row is a proportion (Assignment 3, Part 3): $\hat p_E = 1/20$ and $\hat p_M = 7/20$. We are comparing two proportions, written as a $2 \times 2$ table.

---

## 2. Vocabulary you need first

| Term | Meaning in plain words |
|---|---|
| **Sparse table** | A table with small counts, so some expected counts fall below about 5. |
| **Odds** | $p/(1-p)$: trips per non-trip. 1 trip and 19 non-trips gives odds $1/19$. |
| **Odds ratio (OR)** | Odds in row 1 divided by odds in row 2. OR = 1 means no difference. |
| **Exact test** | Computes the p-value from the exact probabilities of all possible tables, not from an approximate curve. |
| **Conditioning on the margins** | Fisher treats the row totals (20, 20) and column totals (8 trips, 32 non-trips) as fixed and asks how the 8 trips could have been split. |
| **Hypergeometric distribution** | The exact distribution of "how many of the 8 trips land in the existing row" when the margins are fixed and $H_0$ holds. |
| **Pooling** | Merging categories or groups into one. |

---

## 3. 4a: the table, row percentages and hypotheses

| | trip | no trip | total | trip % |
|---|---|---|---|---|
| existing interlock | 1 | 19 | 20 | **5.0%** |
| modified interlock | 7 | 13 | 20 | **35.0%** |
| total | 8 | 32 | 40 | |

```python
pilot = pd.DataFrame([[1, 19], [7, 13]], index=[...], columns=["trip", "no trip"])
pilot_pct = 100 * pilot.div(pilot.sum(axis=1), axis=0)
```

The table is typed in as **counts**: the test needs counts, not the 5% and 35%.

**Design:** two separate groups of 20 trials, one per design, so this is a **homogeneity** comparison of two groups (as in Part 3), now with $r = c = 2$.

**Hypotheses** ($p_E$, $p_M$ = probability of an unwanted trip per trial):

- $H_0$: $p_E = p_M$. Both interlocks have the same trip probability.
- $H_1$: $p_E \ne p_M$. They differ (**two-sided**, because before the pilot either design could have been worse).

---

## 4. 4b: expected counts and why chi-square is questionable

Same formula as Part 3: $E_{ij} = \text{row total} \times \text{column total} / n$.

$$E_\text{trip} = \frac{20 \cdot 8}{40} = 4.0, \qquad E_\text{no trip} = \frac{20 \cdot 32}{40} = 16.0$$

| | trip | no trip |
|---|---|---|
| existing | 4.0 | 16.0 |
| modified | 4.0 | 16.0 |

Under $H_0$ the 8 trips would be shared equally, 4 per design. **Two of the four expected counts are below 5.**

### Why the curve is questionable

- The $\chi^2_1$ curve is a **large-sample** approximation (Theorem 11.3 needs "sufficiently large expected counts").
- The statistic is really **discrete**: with 8 trips and fixed margins, the existing row can only have 0, 1, …, 8 trips, so there are only **9 possible tables**. A smooth curve describes 9 jumps badly.
- The notes show that the curve tends to be **too optimistic** (too small a $p$) in such tables: in the supplier pilot on p. 16 the $\chi^2$ curve gave $p \approx 0.025$, Fisher $p \approx 0.069$.

The same happens here (hand calculation for this doc, not in the notebook): $\chi^2 = 2 \cdot \frac{3^2}{4} + 2 \cdot \frac{3^2}{16} = 5.625$ and $P(\chi^2_1 \ge 5.625) \approx 0.018$, less than half of Fisher's 0.044 below. The curve would overstate the evidence.

---

## 5. 4c: Fisher's exact test

```python
odds_ratio, p_fisher = stats.fisher_exact(pilot)
```

Default `alternative="two-sided"`. It returns the sample odds ratio and the exact two-sided p-value.

### How the exact p-value is built

Keep the margins fixed (20 / 20 trials, 8 / 32 trips). If $H_0$ is true, the 8 trips are just a random 8 of the 40 trials, so the number $X$ in the existing row is hypergeometric. Its probabilities (worked out for this doc):

| $X$ = trips in existing row | 0 | **1** | 2 | 3 | 4 | 5 | 6 | **7** | 8 |
|---|---|---|---|---|---|---|---|---|---|
| $P(X)$ | 0.0016 | **0.0202** | 0.0958 | 0.2298 | 0.3052 | 0.2298 | 0.0958 | **0.0202** | 0.0016 |

We observed $X = 1$. The two-sided p-value adds up all tables that are **as unlikely or less likely** than ours:

$$p = 0.0016 + 0.0202 + 0.0202 + 0.0016 = 0.0436$$

That is exactly SciPy's **0.0436**. No curve was used: this is why the test is called **exact**.

### The odds ratio

$$\text{OR} = \frac{1 \cdot 13}{19 \cdot 7} = \frac{13}{133} = 0.0977$$

- Odds of a trip, existing: $1/19 = 0.053$. Odds, modified: $7/13 = 0.54$.
- OR = 0.098: the existing interlock's odds are about **0.10 times** the modified one's. Flipped: the modified interlock has about **10 times higher odds** of an unwanted trip ($1/0.0977 \approx 10.2$).
- OR depends on which row is on top. SciPy computes (top-left × bottom-right) / (top-right × bottom-left), so with "existing" first it is below 1.

### Decision and conclusion

- **Decision:** $p = 0.044 < 0.05$, reject $H_0$.
- **Conclusion:** the pilot gives evidence that the **modified** interlock has a **higher** probability of an unwanted trip than the existing one (35% vs. 5% of trials).
- **But:** $p$ is just below 0.05 and rests on **8 trips**. The size of the difference is very uncertain. One trip fewer in the modified group (6 of 20) would already give Fisher $p \approx 0.09$ (checked for this doc, not in the notebook). The result applies to the pilot's test conditions.

Compare the supplier example in the notes: there Fisher gave $p = 0.069$ and the conclusion was "not enough evidence". Same method; the answer depends on the data.

---

## 6. 4d: no pooling, and what study comes next

### Why not pool to get significance or pass the rule

Pooling (merging categories or groups) is a legitimate tool **only** when the merged category makes sense on its own and the decision is made from the scale and the expected counts, **not from $O - E$** (Brooks 11.3, notes p. 6). Pooling *after* seeing the data, because a cell is inconvenient or because the merged table gives a smaller $p$:

- changes the categories, so it changes the **question** and $H_0$;
- makes the reported p-value lose its meaning (the analysis was chosen by the data);
- can **hide** real differences or **create** apparent ones.

Notes p. 17: "Do not pool to make a test significant, or to pass $E \ge 5$ after seeing the data."

In a $2 \times 2$ table there is nothing sensible to pool anyway: merging the two interlocks deletes the comparison, and merging trip with no trip deletes the outcome. **Small counts are handled by the method (Fisher), not by changing the table.**

### What Fisher does not fix

"Fisher handles small counts, not a weak design" (notes p. 17). If the 20 trials were run on one unit, in one order, or under different conditions for the two designs, the exact p-value is exact for the wrong model.

### Recommended further evidence

- A **larger planned study** with the sample size chosen in advance, so that both trip probabilities can be estimated precisely (the planning idea from Assignment 3).
- Trials run **under the same conditions, in random order**, on **several units** so trials are independent.
- **Record the cause** of each trip, to see whether the modification creates a specific failure mode.
- **Field data** from the modified interlock in normal operation, to check whether the higher trip rate also occurs outside the pilot.

---

## 7. The three questions side by side

| | Part 2 | Part 3 | Part 4 |
|---|---|---|---|
| Question | goodness of fit | homogeneity | homogeneity, sparse $2\times 2$ |
| Expected counts | $n\,p_{j,0}$ from a given model | row × col / $n$ | row × col / $n$ |
| Smallest $E$ | 27.0 | 9.00 | **4.0** |
| Method | $\chi^2$, df = 3 | $\chi^2$, df = 6, + Monte Carlo | **Fisher's exact test** |
| Result | $\chi^2 = 18.74$, $p = 0.0003$ | $\chi^2 = 12.69$, $p = 0.048$ | OR = 0.098, $p = 0.044$ |
| Driven by | mechanical ↑, sensor ↓ | north × sensor ↑ (coastal × mechanical ↑) | modified: more trips |
| Size | contributions | $V = 0.153$ | 5% vs. 35%, OR |

---

## 8. Formula sheet

| Quantity | Expression / code |
|---|---|
| Expected count | $E_{ij} = (\text{row total})(\text{column total})/n$ |
| When to switch to Fisher | $2 \times 2$ table with some $E_{ij}$ below about 5 |
| Odds | $p/(1-p)$, estimated by trips / non-trips |
| Sample odds ratio | $\text{OR} = \dfrac{a\,d}{b\,c}$ for the table with rows $(a, b)$ and $(c, d)$ |
| Fisher p-value (two-sided) | sum of hypergeometric probabilities of all tables with the same margins that are no more likely than the observed one |
| SciPy | `odds_ratio, p = stats.fisher_exact(table)` (two-sided by default) |
| Chi-square for comparison | `stats.chi2_contingency(table, correction=False)` |
| Options for small $E$ (notes p. 14) | pool only if meaningful; Monte Carlo; Fisher for $2\times 2$; more data or report descriptively |

---

## 9. Likely oral-exam questions

1. **Why not the usual chi-square test here?** Two expected counts are 4.0, below 5. With only 8 trips the statistic takes few values, and the continuous $\chi^2_1$ curve can give a too-small p-value.
2. **What does "exact" mean in Fisher's exact test?** The p-value comes from the exact probabilities of all tables with the same margins, not from an approximating curve.
3. **How is the two-sided p-value computed?** Add the probabilities of all tables with these margins that are as likely as or less likely than the observed one: 0.0016 + 0.0202 + 0.0202 + 0.0016 = 0.0436.
4. **Interpret the odds ratio 0.098.** The odds of an unwanted trip with the existing interlock are about 0.1 times those with the modified one; the modified interlock has about 10 times higher odds.
5. **What is your conclusion?** At $\alpha = 0.05$ the pilot gives evidence that the modified interlock trips more often (35% vs. 5%), but the evidence is borderline and rests on 8 trips.
6. **Why not pool categories to get $E \ge 5$?** Pooling after seeing the data changes the question and invalidates the p-value; in a $2\times 2$ table it would remove either the comparison or the outcome. Use Fisher instead.
7. **Does Fisher's test fix a poor design?** No. It handles small counts, not dependent trials or unequal test conditions.
8. **What study would you recommend?** A larger, planned, randomised study with independent trials on several units, recording the cause of each trip, plus field data.
9. **How does this relate to comparing two proportions?** It is the same comparison ($\hat p_E = 0.05$ vs. $\hat p_M = 0.35$); for large samples the $2 \times 2$ chi-square equals the squared two-proportion z statistic (Brooks 11.6), but here the samples are too small for either approximation.
