# Part 3: Pump flow and energy use (simple linear regression)

Sources: Session 10 notes, Session 10 notes code, Session 10 "Calculating metrics" note, Tutorial 10, Brooks Chapter 10.

Contents:

1. [The situation in plain words](#1-the-situation-in-plain-words)
2. [Vocabulary you need first](#2-vocabulary-you-need-first)
3. [3a: population, variables, range and the scatterplot](#3-3a-population-variables-range-and-the-scatterplot)
4. [3b: fitting the line and reading the coefficients](#4-3b-fitting-the-line-and-reading-the-coefficients)
5. [3c: R-squared equals r-squared](#5-3c-r-squared-equals-r-squared)
6. [3d: testing the slope](#6-3d-testing-the-slope)
7. [Formula sheet](#7-formula-sheet)
8. [Likely oral-exam questions](#8-likely-oral-exam-questions)

---

## 1. The situation in plain words

A pump was run **55 times** in benchmark tests at different flow rates (L/min). For each run the energy use (kWh) was recorded. The question: *how does mean energy use change with flow rate?*

Now the predictor is a **number** (flow rate), not a group label. So instead of comparing group means, we fit a **straight line** for the mean energy as a function of flow:

$$Y = \beta_0 + \beta_1 x + \varepsilon$$

**The link to Parts 1–2:** Session 10's table of methods:

| | response quantitative | response categorical |
|---|---|---|
| predictor categorical (groups) | t-tests, ANOVA (Parts 1–2) | $\chi^2$ test (Session 11) |
| predictor quantitative | **regression (Parts 3–4)** | not in this course |

The ideas carry over: a model = systematic part + random error, residuals = observed − fitted, and the variation splits into "explained" + "unexplained".

---

## 2. Vocabulary you need first

| Term | Meaning in plain words |
|---|---|
| **Response** $Y$ | The quantitative outcome we want to describe (Definition 10.1). Here: `energy_kwh`. |
| **Predictor** $x$ | The quantitative variable used to describe changes in the mean of $Y$. Here: `flow_l_min`. |
| **Conditional mean** $E(Y \mid x)$ | The average energy of **all** runs at flow $x$. The model says it is $\beta_0 + \beta_1 x$. |
| **Slope** $\beta_1$ | Change in mean energy per 1 L/min more flow. Units: kWh per L/min. |
| **Intercept** $\beta_0$ | Mean energy at $x = 0$. Often outside the data and then has no physical meaning. |
| **Fitted value** $\hat y_i$ | The point on the fitted line at $x_i$: $\hat\beta_0 + \hat\beta_1 x_i$ (Definition 10.2). |
| **Residual** $e_i$ | $y_i - \hat y_i$: observed minus fitted, the vertical distance to the line. |
| **Least squares** | Choose the line that makes $\sum e_i^2$ as small as possible. |
| **Residual SD** $s$ | Typical vertical distance of a run from the line, in kWh. |
| **Pearson $r$** | Direction and strength of the **linear** association, from −1 to 1, no units. |
| **$R^2$** | Share of the squared variation in $y$ around $\bar y$ accounted for by the line. |

**The model** (Session 10 notes p. 2, Brooks 10.1):

$$Y_i = \beta_0 + \beta_1 x_i + \varepsilon_i, \qquad \varepsilon_i \text{ independent}, \ E(\varepsilon_i) = 0, \ \operatorname{Var}(\varepsilon_i) = \sigma^2$$

with normal errors for exact small-sample t inference.

---

## 3. 3a: population, variables, range and the scatterplot

| Item | Answer |
|---|---|
| Population | Benchmark runs of this pump system under the test conditions, at flow rates in the observed range |
| Observational unit | One benchmark run |
| Response $Y$ | `energy_kwh` (kWh) |
| Predictor $x$ | `flow_l_min` (L/min) |
| Observed range of $x$ | **22.7 to 97.0 L/min** ($n = 55$) |

This is step 1 of the **eight-step regression workflow** (Session 10 notes p. 2, Brooks 10.7). The range matters: inside it we **interpolate**; outside it we **extrapolate**, and the data cannot check the line there (Part 4d).

**Direction matters too:** swapping $x$ and $y$ gives a different question and a different line (Session 10 notes p. 3).

### Is a straight line plausible? (look before you fit)

Session 10 notes p. 4 show four scatterplot patterns to look for:

```
 a) straight band     b) curve           c) funnel            d) one point far out
    .  . .               .     .            .    . .  .          . .
  . . .               .         .         . .  .    .           ...          o
 . .                    .  .  .          ..  .   .   .         ..
 OK                   line wrong         spread changes       check it
```

Our scatterplot looks like **a)**:

- a clear **increasing** trend, from about 15 kWh at low flow to about 48 kWh at high flow;
- no visible **curvature**;
- roughly **constant spread** (no funnel);
- flow values cover the range fairly evenly (no big **gaps**);
- one run near 30 L/min (about 29 kWh) lies clearly above the others; Part 4 follows it up (run 9).

So a linear conditional-mean model is plausible **before** fitting. Brooks 10.1: "A numerical coefficient cannot replace this visual inspection."

---

## 4. 3b: fitting the line and reading the coefficients

### How least squares works

For every run, the residual is the vertical gap to the line. Least squares picks $\hat\beta_0, \hat\beta_1$ to make $SS_{\text{res}} = \sum e_i^2$ as small as possible. Why squares? (1) positive and negative gaps don't cancel; (2) big gaps count more (Session 10 notes p. 6).

Theorem 10.1 gives the solution:

$$\hat\beta_1 = \frac{S_{xy}}{S_{xx}} = \frac{\text{how } x \text{ and } y \text{ move together}}{\text{how } x \text{ moves}}, \qquad \hat\beta_0 = \bar y - \hat\beta_1 \bar x$$

with $S_{xx} = \sum (x_i - \bar x)^2$ and $S_{xy} = \sum (x_i - \bar x)(y_i - \bar y)$. The line always goes through $(\bar x, \bar y)$, and the residuals sum to 0.

**Code** (Session 10 notes p. 7, Tutorial 10):

```python
X = sm.add_constant(x)        # adds the column of 1s for the intercept
model_r = sm.OLS(y, X).fit()  # least squares
```

Without `add_constant` statsmodels fits a line **through the origin**, which is a different model (and then $R^2 \ne r^2$).

### The results

| Quantity | Value | Code |
|---|---|---|
| $\hat\beta_0$ | 8.318 kWh | `model_r.params["const"]` |
| $\hat\beta_1$ | 0.4092 kWh per L/min | `model_r.params["flow_l_min"]` |
| $s$ | 2.938 kWh | `np.sqrt(model_r.scale)` |
| $r$ | 0.9581 | `pearsonr(x, y)` |
| $R^2$ | 0.9179 | `model_r.rsquared` |

**Fitted line:** $\hat y = 8.318 + 0.4092\,x$

### Interpretation, one by one

- **Slope 0.4092 kWh per L/min:** on **average**, a run with 1 L/min more flow uses about 0.41 kWh more energy; 10 L/min more flow goes with about 4.1 kWh higher **mean** energy. It describes the mean, not every single run. Always state units: "kWh per L/min".
- **Intercept 8.318 kWh:** the fitted mean energy at 0 L/min. **No useful engineering meaning:** 0 L/min is far below the observed 22.7 L/min, so it is an extrapolation, **not** the energy of an idle pump (Session 10 notes p. 7: "Not idle consumption"). We still need it to place the line.
- **Residual SD $s = 2.938$ kWh:** a typical run lies about 2.9 kWh above or below the line. It is the run-to-run variation flow does not explain. Formula: $s = \sqrt{SS_{\text{res}}/(n-2)}$; we divide by $n - 2$ because **two** parameters were estimated. statsmodels calls $s^2$ `model.scale`.
- **$r = 0.958$:** strong positive linear association. No units.
- **$R^2 = 0.918$:** about 92% of the squared variation in energy around $\bar y$ is accounted for by the line; about 8% remains.

**Why three summaries?** They answer different questions (Brooks Table 10.3):

| | describes | does not tell you |
|---|---|---|
| $r$ | direction and strength of linear association | slope size, prediction error, causation |
| $R^2$ | share of squared variation accounted for | model correctness, causation, future prediction accuracy |
| $s$ | typical scatter in kWh | share of variation, direction |

---

## 5. 3c: R-squared equals r-squared

| | value |
|---|---|
| $R^2$ (`model_r.rsquared`) | 0.917943 |
| $r^2 = 0.958094^2$ | 0.917943 |
| `np.isclose(R2, r**2)` | True |

They are equal, as they must be for a simple regression **with an intercept** (Brooks 10.4). Without an intercept, the identity need not hold (Tutorial 10).

### Where $R^2$ comes from

Each run's distance to $\bar y$ splits into an explained and an unexplained part (Session 10 notes p. 12):

$$\underbrace{y_i - \bar y}_{\text{total}} = \underbrace{(\hat y_i - \bar y)}_{\text{explained}} + \underbrace{(y_i - \hat y_i)}_{\text{unexplained}}$$

Square and sum (Theorem 10.2): $SS_{\text{total}} = SS_{\text{model}} + SS_{\text{res}}$, and

$$R^2 = \frac{SS_{\text{model}}}{SS_{\text{total}}} = 1 - \frac{SS_{\text{res}}}{SS_{\text{total}}}$$

**The link to Part 2:** this is the same split as $SS_{\text{total}} = SS_{\text{between}} + SS_{\text{within}}$, and $R^2$ is the regression version of $\eta^2$.

### What $r$ and $R^2$ measure and do not establish

**Measure:**
- $r$: direction and how close the points lie to a straight line (−1 to 1, no units). $r = \frac{S_{xy}}{\sqrt{S_{xx}S_{yy}}}$.
- $R^2$: share of squared variation in $y$ accounted for by the fitted line.

**Do not establish** (Session 10 notes p. 13 "Watch out", Tutorial 10):
- **Causation:** high $R^2$ ≠ cause. That depends on the design.
- **A correct model:** high $R^2$ does not prove linearity; check residuals (Part 4a). A curve can even have $r \approx 0$.
- **Effect size:** $r$ and $R^2$ have no units; "how many kWh per L/min" is the slope.
- **Prediction precision for one run:** $R^2$ is not the probability that the model is true and not the error of a single prediction; that is $s$ and the prediction interval (Part 4c).
- **A universal "strong":** there is no cutoff; it depends on context. Also $R^2$ hides the sign: $r = \pm 0.958$ both give 0.918.

---

## 6. 3d: testing the slope

### Five steps (same scheme as Sessions 7–9)

| step | content | value |
|---|---|---|
| 1. hypotheses | $H_0: \beta_1 = 0$ (no linear association) vs. $H_1: \beta_1 \ne 0$ | |
| 2. level | $\alpha$ | 0.05 |
| 3. test statistic | $t = \dfrac{\hat\beta_1 - 0}{\operatorname{SE}(\hat\beta_1)}$, df $= n - 2$ | 0.4092 / 0.0168 = **24.35**, df = 53 |
| 4. p-value | two-sided | $1.9 \cdot 10^{-30}$ → reject $H_0$ |
| 5. 95% CI | $\hat\beta_1 \pm t_{53,\,0.975}\operatorname{SE}(\hat\beta_1)$ | **[0.376; 0.443]** kWh per L/min |

**Where the SE comes from** (Brooks 10.5):

$$\operatorname{SE}(\hat\beta_1) = \frac{s}{\sqrt{S_{xx}}}$$

More scatter around the line ($s$) → less precise slope. A wider spread of flow values ($S_{xx}$) → more precise slope. The test and interval are Theorem 10.3.

**Why df = n − 2?** The same reason as in $s$: two parameters ($\beta_0$, $\beta_1$) were estimated from the 55 runs.

**Code:** `model_r.bse`, `model_r.conf_int(alpha=0.05)`, `model_r.tvalues`, `model_r.pvalues`, `model_r.df_resid`. These are the numbers from the `flow_l_min` row of `model.summary()`. The task asks us to report them, not to paste the whole summary.

### Reading the interval

Within 22.7–97.0 L/min, mean energy rises by about **0.38 to 0.44 kWh per extra L/min**, i.e. 3.8 to 4.4 kWh per extra 10 L/min. A slope of 0 is far outside, which agrees with the tiny p-value. The interval is more useful than the p-value: it gives the size in engineering units.

**The link to Part 1:** with one predictor, $F = t^2$. Here $24.35^2 \approx 593$ would be the regression F statistic; the separate F test adds nothing new.

### Association, not automatically causation

It is physically plausible that more flow needs more energy, but the test only shows an **association** in these runs (Brooks 10.5: rejecting $H_0$ "does not prove a causal effect"). Session 10 notes p. 3:

- **Experiment** (we set $x$, in **random order**) → a causal claim **can** be possible.
- **Observational** (we only record $x$) → association only.

Here the data do not say whether flow rates were set in random order. In fact the run ids increase with flow (Part 4a), so a drift over time (warm-up, wear) could be mixed into the slope.

---

## 7. Formula sheet

| | |
|---|---|
| Model | $Y_i = \beta_0 + \beta_1 x_i + \varepsilon_i$; $E(Y \mid x) = \beta_0 + \beta_1 x$ |
| Centred sums | $S_{xx} = \sum (x_i - \bar x)^2$, $S_{xy} = \sum (x_i - \bar x)(y_i - \bar y)$, $S_{yy} = \sum (y_i - \bar y)^2$ |
| LS estimates | $\hat\beta_1 = S_{xy}/S_{xx}$, $\hat\beta_0 = \bar y - \hat\beta_1 \bar x$ |
| Residual | $e_i = y_i - \hat y_i$ |
| Residual SD | $s = \sqrt{SS_{\text{res}}/(n-2)}$ (`np.sqrt(model.scale)`) |
| Correlation | $r = S_{xy}/\sqrt{S_{xx}S_{yy}}$ (`pearsonr(x, y)`) |
| SS identity | $SS_{\text{total}} = SS_{\text{model}} + SS_{\text{res}}$ |
| $R^2$ | $SS_{\text{model}}/SS_{\text{total}} = 1 - SS_{\text{res}}/SS_{\text{total}} = r^2$ (with intercept) |
| SE of slope | $s/\sqrt{S_{xx}}$ |
| Slope test / CI | $t = \hat\beta_1/\operatorname{SE}(\hat\beta_1)$, df $n-2$; $\hat\beta_1 \pm t_{n-2,\,0.975}\operatorname{SE}(\hat\beta_1)$ |
| F and t | $F = t^2$ for one predictor |
| statsmodels | `X = sm.add_constant(x)`; `sm.OLS(y, X).fit()`; `.params`, `.bse`, `.conf_int()`, `.tvalues`, `.pvalues`, `.rsquared`, `.df_resid` |

---

## 8. Likely oral-exam questions

1. **What does the model $Y = \beta_0 + \beta_1 x + \varepsilon$ describe?** The **mean** energy at each flow is a straight line; individual runs scatter around it with error $\varepsilon$.
2. **What does least squares minimise?** The sum of squared vertical residuals $\sum (y_i - \hat y_i)^2$.
3. **Interpret the slope.** On average, 1 L/min more flow goes with 0.409 kWh more energy (95% CI 0.376 to 0.443), within 22.7–97.0 L/min.
4. **Does the intercept mean the pump uses 8.3 kWh when idle?** No. 0 L/min is outside the data; the intercept only anchors the line.
5. **What is the residual SD and why divide by $n - 2$?** Typical distance of a run from the line (2.94 kWh). Two parameters were estimated, which uses up two degrees of freedom.
6. **Difference between $r$ and $R^2$?** $r$ is direction and strength of linear association (−1 to 1); $R^2 = r^2$ is the share of squared variation accounted for by the line (0 to 1, no sign).
7. **When is $R^2 = r^2$?** Simple linear regression with an intercept.
8. **Does $R^2 = 0.92$ mean the model is 92% correct?** No. It is a share of squared variation. It does not prove linearity, causation or how well a single run is predicted.
9. **How is the slope tested?** $t = \hat\beta_1/\operatorname{SE}(\hat\beta_1) = 24.35$ with 53 df, $p = 1.9 \cdot 10^{-30}$; reject $H_0: \beta_1 = 0$.
10. **What makes the slope more precise?** Smaller residual scatter $s$, more runs, and a wider spread of flow values ($S_{xx}$).
11. **Can you conclude that flow causes the energy use?** Only with a design that sets flow in random order. That is not documented, and run ids increase with flow, so it is an association.
12. **Why $F = t^2$?** With one predictor, the regression F test and the two-sided slope test are the same test.
