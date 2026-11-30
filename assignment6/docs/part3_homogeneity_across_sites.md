# Part 3: Are event profiles homogeneous across sites? (chi-square test of homogeneity, residuals, Cramér's V, Monte Carlo)

Sources: Session 11 notes (pp. 2, 9–16), Session 11 notes code, Tutorial 11, Brooks Chapter 11.1, 11.3 (Monte Carlo), 11.4 and 11.5.

**Read Part 2's doc first.** Part 3 uses the same $\sum (O-E)^2/E$, but now on a two-way table, with expected counts taken from the margins.

Contents:

1. [The situation in plain words](#1-the-situation-in-plain-words)
2. [Vocabulary you need first](#2-vocabulary-you-need-first)
3. [3a: homogeneity vs. independence](#3-3a-homogeneity-vs-independence)
4. [3b: expected counts and degrees of freedom](#4-3b-expected-counts-and-degrees-of-freedom)
5. [3c: the Pearson chi-square test](#5-3c-the-pearson-chi-square-test)
6. [3d: Pearson and adjusted residuals](#6-3d-pearson-and-adjusted-residuals)
7. [3e: Cramér's V](#7-3e-cramérs-v)
8. [3f: the Monte Carlo label shuffle](#8-3f-the-monte-carlo-label-shuffle)
9. [Formula sheet](#9-formula-sheet)
10. [Likely oral-exam questions](#10-likely-oral-exam-questions)

---

## 1. The situation in plain words

Part 1 showed that the three sites *look* different: north has many sensor events, coastal many mechanical, central many network. Part 3 asks four things, in this order (notes p. 3, "five questions"):

1. **Whether:** is the difference between the site profiles more than sampling noise? (the test, 3c)
2. **Where:** which site × type cells drive it? (residuals, 3d)
3. **How large:** how strong is the association overall? (Cramér's $V$, 3e)
4. **Can we trust the curve?** does a simulation agree with the $\chi^2$ approximation? (Monte Carlo, 3f)

**The link to Part 2:** Part 2 compared one variable with a model given **from outside**. Here there is no outside model. $H_0$ says only "the three sites have the **same** profile", and the common profile is estimated from the table itself (the column margins).

---

## 2. Vocabulary you need first

| Term | Meaning in plain words |
|---|---|
| **Homogeneity** | Several populations have the same categorical distribution. |
| **Independence** | In one population, knowing one label tells you nothing about the other. |
| **Margins** | Row totals (90, 90, 90) and column totals (109, 70, 64, 27). |
| **Expected count** $E_{ij}$ | Count in cell $(i,j)$ if $H_0$ were exactly true: row total × column total / $n$. |
| **Pearson residual** $r_{ij}$ | $(O - E)/\sqrt{E}$: signed, standardised miss. Its square is the cell's contribution to $\chi^2$. |
| **Adjusted residual** $d_{ij}$ | Pearson residual rescaled so that it is roughly $N(0,1)$ under $H_0$: a z-score per cell. |
| **Cramér's $V$** | $\chi^2$ rescaled to 0–1: a size of the association that does not grow with $n$. |
| **Monte Carlo / permutation** | Simulate the null distribution by shuffling labels instead of using the $\chi^2$ curve. |

---

## 3. 3a: homogeneity vs. independence

### Why this is homogeneity

Each site contributed its **own sample of exactly 90 events** (Part 1a). The row totals were fixed by the design, not by chance. We compare three populations (the events of central, coastal and north) on one categorical variable. That is the homogeneity row of Table 11.1.

### Hypotheses

Write $p_{j\mid s}$ = probability that an event at site $s$ is of type $j$.

- $H_0$: $p_{j\mid\text{central}} = p_{j\mid\text{coastal}} = p_{j\mid\text{north}}$ for every type $j$. All three sites have the **same** event-type profile.
- $H_1$: for at least one type the three probabilities are not all equal. At least one site has a different profile.

### How an independence study would differ

| | Homogeneity (our data) | Independence |
|---|---|---|
| Sampling | a separate sample of 90 from each site | **one** random sample of events from all sites |
| What is fixed | row totals (90 each) | only $n$; events per site are random |
| Question | same profile at every site? | are site and event type associated? |
| $H_0$ | $p_{j\mid s}$ equal across sites | $p_{ij} = p_{i+}\,p_{+j}$ for every cell |
| $E_{ij}$, $\chi^2$, df | identical | identical |

The Pearson **calculation is the same**; only the design, what is fixed, and the **wording** of $H_0$ and the conclusion change (Brooks 11.4). `chi2_contingency` is the same call for both designs (notes p. 14). The design decides which sentence you are allowed to write at the end.

---

## 4. 3b: expected counts and degrees of freedom

### Where the formula comes from

If all sites had the same profile, the best estimate of that common profile is the **overall** mix (the column totals / 270). Each site would then get its 90 events split in that proportion:

$$E_{ij} = \frac{(\text{row } i \text{ total})(\text{column } j \text{ total})}{n} = 90 \cdot \frac{\text{column } j \text{ total}}{270}$$

Example, north × sensor: $E = 90 \cdot 109 / 270 = 36.33$.

```python
expected = row_tot * col_tot / N     # broadcasting: (3,1) * (1,4) -> (3,4)
```

| site | sensor | network | mechanical | power |
|---|---|---|---|---|
| central | 36.33 | 23.33 | 21.33 | 9.00 |
| coastal | 36.33 | 23.33 | 21.33 | 9.00 |
| north | 36.33 | 23.33 | 21.33 | 9.00 |

**All three rows are equal** because all row totals are 90: under $H_0$ every site is expected to show the overall profile (40.4 / 25.9 / 23.7 / 10.0%). The same thing happens in Brooks Example 11.3 (120 per line).

**Guideline check:** the minimum is **9.00** (power, every site) ≥ 5, so the $\chi^2$ approximation is acceptable.

### Degrees of freedom

$$df = (r-1)(c-1) = (3-1)(4-1) = 6$$

**Why?** With the margins fixed, you can fill in only a $2 \times 3$ block freely; the last column and the last row are then forced by the totals:

```
            sensor  network  mech.  power | total
 central      ●       ●       ●      x    |  90
 coastal      ●       ●       ●      x    |  90
 north        x       x       x      x    |  90
 total       109      70      64     27   | 270
   ● = free (2 × 3 = 6)     x = forced by the margins
```

Same formula for homogeneity and independence (notes p. 9).

---

## 5. 3c: the Pearson chi-square test

```python
chi2_stat, p_val, dof, expected_sp = stats.chi2_contingency(table, correction=False)
```

- Input: the **count** table from `pd.crosstab` (never percentages).
- `correction=False` switches off Yates' continuity correction. It only ever applies to $2 \times 2$ tables, but the course always sets it to `False` so that the result is the plain Pearson $\chi^2$ (notes p. 14).
- It returns the statistic, the p-value, df and the expected table (`expected_sp`), which is the same row × column / $n$ table computed by hand in 3b.

| Result | Value |
|---|---|
| $\chi^2$ | 12.686 |
| df | 6 |
| $p = P(\chi^2_6 \ge 12.686)$ | **0.0483** |
| Decision at $\alpha = 0.05$ | reject $H_0$ |

**Conclusion:** the data give evidence that the event-type profiles are **not the same** at central, coastal and north. But $p = 0.048$ is only just below 0.05, so the evidence is **weak**. For orientation (not in the notebook): the 5% cut-off of $\chi^2_6$ is about 12.59, and we are at 12.69. A couple of events classified differently could flip the decision. Compare Tutorial 11, where the same kind of table gave $p \approx 0.085$ and was **not** significant.

---

## 6. 3d: Pearson and adjusted residuals

The global test only says "something differs". Residuals say **where**.

### Pearson residuals: how much of $\chi^2$?

$$r_{ij} = \frac{O_{ij} - E_{ij}}{\sqrt{E_{ij}}}, \qquad r_{ij}^2 = \text{contribution of cell } (i,j)$$

| site | sensor | network | mechanical | power |
|---|---|---|---|---|
| central | −1.22 | 1.17 | −0.07 | 0.67 |
| coastal | −0.72 | −0.48 | 1.44 | 0.00 |
| north | **1.94** | −0.69 | −1.37 | −0.67 |

Squaring the four largest gives roughly $1.94^2 + 1.44^2 + 1.37^2 + 1.22^2 \approx 3.75 + 2.08 + 1.88 + 1.48 \approx 9.2$ of the total 12.69 (hand calculation for this doc). So four cells carry about three quarters of $\chi^2$, and north × sensor alone about 30%.

### Adjusted residuals: does the cell stand out?

$$d_{ij} = \frac{O_{ij} - E_{ij}}{\sqrt{E_{ij}\,(1-\hat p_{i+})(1-\hat p_{+j})}}$$

with $\hat p_{i+}$ = row share (90/270 = 1/3) and $\hat p_{+j}$ = column share. Under $H_0$ each $d_{ij} \approx N(0,1)$, so it reads like a **z-score per cell** (notes p. 12). The course's guide: $|d| > 2$ stands out.

| site | sensor | network | mechanical | power |
|---|---|---|---|---|
| central | −1.93 | 1.67 | −0.10 | 0.86 |
| coastal | −1.14 | −0.69 | **2.02** | 0.00 |
| north | **3.07** | −0.98 | −1.92 | −0.86 |

**Why is $d$ bigger than $r$?** The denominator has two factors below 1, so it is smaller. For north × sensor: $\sqrt{(1 - 1/3)(1 - 109/270)} \approx 0.63$, and $1.94 / 0.63 \approx 3.07$. The Pearson residual underestimates the cell's variability; the adjustment corrects that so the cell can be compared with $N(0,1)$.

### The heatmap

The notebook draws $d_{ij}$ with `imshow` on a diverging colour scale (`coolwarm`, fixed at −3 to +3) and writes each value in its cell, as in Tutorial 11. Red = more than expected, blue = fewer; pale = close to $H_0$. Fixing `vmin`/`vmax` symmetric around 0 keeps white at "no difference".

### Reading residuals together with row percentages

| Cell | $d$ | Row % (vs. other sites) | Reading |
|---|---|---|---|
| north × sensor | +3.07 | 53.3% (vs. 32.2, 35.6) | the **main driver**; clearly beyond 2 |
| coastal × mechanical | +2.02 | 31.1% (vs. 23.3, 16.7) | just beyond 2 |
| central × sensor | −1.93 | 32.2% | fewer than expected, close to 2 |
| north × mechanical | −1.92 | 16.7% | fewer than expected, close to 2 |
| central × network | +1.67 | 32.2% (vs. 23.3, 22.2) | visible, below 2 |
| power, all sites | < 1 in size | 7.8–12.2% | no difference |

**Pattern:** north is sensor-heavy and short of mechanical events; coastal leans mechanical; central leans network and is short of sensor events. These are the same cells Part 1d pointed at, now with a measure of how much they stand out.

### Warnings (notes p. 12, Brooks 11.5)

- **Not 12 tests.** Residuals **locate** the difference; they are correlated and balance out along each row. Checking 12 cells at $|d| > 2$ creates a multiple-comparison problem.
- **Global result is borderline.** With $p = 0.048$, cells near $|d| \approx 2$ are **leads** for investigation, not established findings. Only north × sensor stands out clearly.
- **Name what you computed.** Pearson and adjusted residuals are related but not the same; say which one you report.

---

## 7. 3e: Cramér's V

### Why we need it

$\chi^2$ grows with $n$ even when the shares stay the same. Double every count and $\chi^2$ doubles, so $p$ drops, though the profiles are unchanged. A small $p$ says "probably real", not "large". Cramér's $V$ removes the dependence on $n$:

$$V = \sqrt{\frac{\chi^2}{n \cdot \min(r-1,\ c-1)}} = \sqrt{\frac{12.686}{270 \cdot 2}} = 0.153$$

$\min(r-1, c-1) = \min(2, 3) = 2$. $V$ lies between 0 (identical profiles in every row) and 1 (perfect association).

### How to read 0.153

- **Descriptive and modest:** the profiles differ, but they overlap a lot. Sensor is the most common type at every site (tied with network at central), power the least common.
- **No universal cutoff.** Brooks 11.5: "There are no universal boundaries for weak, moderate, or strong values of $V$." Whether this size matters depends on the consequences, e.g. whether north's extra sensor events or coastal's extra mechanical events are costly or safety-critical. The notes mention Cohen's rules of thumb only as "a guide, not a verdict".
- **Compare with the notes' example:** production lines had $p < 0.001$ but $V = 0.207$. Small $p \neq$ large effect. Our $p$ is much larger and $V$ smaller.
- **Not causal, not local.** $V$ does not say which cells are involved (that is the residuals' job) and does not show that the site causes the event type.

**The link to Session 10:** $V$ plays the same role next to $\chi^2$ as $R^2$ next to the slope test: *how much*, not only *whether* (notes p. 13).

---

## 8. 3f: the Monte Carlo label shuffle

### The idea

The $\chi^2_6$ curve is an **approximation**. We can check it by building the null distribution ourselves:

1. Keep every event's **type** where it is.
2. **Shuffle the site labels** randomly among the 270 events. Each site still gets 90 events and each type keeps its total, but site and type are now unrelated: **$H_0$ is true by construction**.
3. Recompute $\chi^2$ for the shuffled table.
4. Repeat $B = 5000$ times with seed 2026 (`rng = np.random.default_rng(2026)`; `rng.permutation(sites)`).

```
 event:  type      site (real)    site (shuffle 1)   site (shuffle 2) ...
   1     mech.     north          coastal            north
   2     network   north          central            coastal
   3     sensor    north          north              central
  ...
```

### The plus-one rule

$$\hat p_{MC} = \frac{1 + \#\{\chi^2_b \ge \chi^2_\text{obs}\}}{B + 1} = \frac{1 + 247}{5000 + 1} = 0.0496$$

The $+1$ counts the observed table as one possible outcome under $H_0$ and guarantees $\hat p_{MC} > 0$ (Brooks 11.3).

### Comparison

| Method | p-value |
|---|---|
| $\chi^2_6$ curve | 0.0483 |
| Monte Carlo, 247 of 5000 | 0.0496 |

They nearly agree and both are just below 0.05, so the decision is the same. That agreement was expected with a minimum expected count of 9: the approximation is adequate here.

$\hat p_{MC}$ is itself an estimate. Its simulation error is about $\sqrt{0.05 \cdot 0.95 / 5000} \approx 0.003$ (rough figure for this doc), so another seed could easily land on the other side of 0.05. That is one more reason to call the evidence weak rather than to lean on the exact decision.

### What the simulation does and does not check

- **Checks:** the **reference distribution**, i.e. whether the $\chi^2_6$ curve gives the right tail probability for *this* table.
- **Does not check:** independence of events, consistent classification across sites, or representative sampling. Brooks 11.3: simulation "addresses the reference distribution, not defects in the study".

---

## 9. Formula sheet

| Quantity | Expression / code |
|---|---|
| Homogeneity $H_0$ | $p_{j\mid s}$ equal across all groups $s$, for every $j$ |
| Independence $H_0$ | $p_{ij} = p_{i+}\,p_{+j}$ for every cell |
| Expected count | $E_{ij} = (\text{row } i \text{ total})(\text{column } j \text{ total}) / n$ |
| Pearson statistic | $\chi^2 = \sum_i\sum_j (O_{ij}-E_{ij})^2/E_{ij}$ |
| df | $(r-1)(c-1)$ |
| SciPy | `stats.chi2_contingency(table, correction=False)` → statistic, p, df, expected |
| Pearson residual | $r_{ij} = (O_{ij}-E_{ij})/\sqrt{E_{ij}}$; $r_{ij}^2$ = contribution |
| Adjusted residual | $d_{ij} = (O_{ij}-E_{ij})/\sqrt{E_{ij}(1-\hat p_{i+})(1-\hat p_{+j})} \approx N(0,1)$; guide $\lvert d\rvert > 2$ |
| statsmodels alternative | `sm.stats.Table(table)`: `.resid_pearson`, `.standardized_resids` (= adjusted), `.chi2_contribs` |
| Cramér's $V$ | $\sqrt{\chi^2 / (n \min(r-1, c-1))}$; `scipy.stats.contingency.association(table, method="cramer")` |
| Monte Carlo p-value | $\hat p_{MC} = (1 + \#\{\chi^2_b \ge \chi^2_\text{obs}\})/(B+1)$; `rng.permutation(labels)` |

---

## 10. Likely oral-exam questions

1. **Why is this a homogeneity test and not an independence test?** Each site was sampled separately with a fixed 90 events, so the row totals are fixed by the design and we compare three populations. One random sample with both labels free would be independence.
2. **Is the calculation different for independence?** No. $E_{ij}$, $\chi^2$ and df are identical; only the design, what is fixed, and the wording of $H_0$ and the conclusion change.
3. **Where does $E_{ij}$ = row × column / $n$ come from?** Under $H_0$ every site has the overall profile (column total / $n$), so each site's 90 events are split in that proportion.
4. **Why are all rows of the expected table the same?** All row totals are 90, and under $H_0$ every site shares the same profile.
5. **Why $(r-1)(c-1)$ degrees of freedom?** With the margins fixed, only a $(r-1) \times (c-1)$ block can be filled freely.
6. **Pearson vs. adjusted residual?** Pearson: signed standardised miss, its square is the cell's share of $\chi^2$. Adjusted: rescaled to be about $N(0,1)$ under $H_0$, so you can see whether a cell stands out ($|d| > 2$).
7. **Which cells drive the result here?** North × sensor ($d = 3.07$, 53.3% sensor) clearly; coastal × mechanical ($d = 2.02$) only just.
8. **Are 12 residuals 12 tests?** No. They are correlated, they locate the global difference, and many cells raise a multiple-comparison problem. After a borderline global test, cells near 2 are leads.
9. **Why report Cramér's $V$ and not only $p$?** $\chi^2$ and $p$ depend on $n$; $V$ describes the size. $V = 0.153$ is a modest association.
10. **Is there a cutoff for a "large" $V$?** No universal one; it depends on the consequences. Cohen's rules are only a guide.
11. **What does shuffling the site labels do?** It keeps the 90 per site and the type totals but breaks any link between site and type, so it simulates $H_0$. The share of shuffled $\chi^2$ at least as large as ours estimates the p-value.
12. **Why the $+1$ in the Monte Carlo p-value?** It counts the observed table as one outcome under $H_0$ and stops the estimate from being exactly 0.
13. **What does the simulation not fix?** Dependent events, inconsistent classification or unrepresentative sampling. It only replaces the reference curve.
14. **Does the result show that the site causes the event types?** No. It shows that the sampled profiles differ; equipment, environment, workload or reporting practice may explain it.
