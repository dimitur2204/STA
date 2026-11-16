# Part 4: Regression diagnostics and prediction (residual plots, influence, CI vs. PI, extrapolation)

Sources: Session 10 notes, Session 10 notes code, Tutorial 10, Brooks Chapter 10.

Contents:

1. [The situation in plain words](#1-the-situation-in-plain-words)
2. [Vocabulary you need first](#2-vocabulary-you-need-first)
3. [4a: residual plots and the QQ-plot](#3-4a-residual-plots-and-the-qq-plot)
4. [4b: leverage and Cooks distance](#4-4b-leverage-and-cooks-distance)
5. [4c: confidence and prediction intervals at 70 L/min](#5-4c-confidence-and-prediction-intervals-at-70-lmin)
6. [4d: extrapolation to 10 or 120 L/min](#6-4d-extrapolation-to-10-or-120-lmin)
7. [4e: the practical conclusion](#7-4e-the-practical-conclusion)
8. [Formula sheet](#8-formula-sheet)
9. [Likely oral-exam questions](#9-likely-oral-exam-questions)

---

## 1. The situation in plain words

Part 3 fitted $\hat y = 8.318 + 0.4092\,x$ (energy in kWh, flow in L/min) and found a clearly non-zero slope. But "the line can always be computed. Is the **model** credible?" (Session 10 notes p. 8). Part 4:

- checks the four model assumptions with **residual plots** (4a),
- looks for single runs that **pull** the line (4b),
- uses the line to estimate the mean and predict **one** new run at 70 L/min (4c),
- explains why the line must not be used far outside the data (4d),
- and writes it all up for an engineer (4e).

**The link to Part 2:** the same logic as for ANOVA. Residuals estimate the errors; QQ-plot the residuals, not raw $y$; independence comes from the design; unusual points are investigated, not deleted.

---

## 2. Vocabulary you need first

| Term | Meaning in plain words |
|---|---|
| **Residual vs. fitted** | Residuals plotted against $\hat y_i$. Should be a patternless band around 0. |
| **Residual vs. run order** | Residuals in the order the runs were made. A trend means drift over time. |
| **QQ-plot of residuals** | Checks whether the residuals look normal: points on the line = normal. |
| **Outlier** | Large residual: far from the line **vertically** (Brooks Table 10.2). |
| **Leverage** $h_i$ | How far $x_i$ is from $\bar x$; high leverage = potential to pull the line. |
| **Influential point** | Removing it changes the line a lot. |
| **Cook's distance** $D$ | How much the fitted line moves when that one run is left out. |
| **CI for the mean** | Range for the **average** energy of all runs at $x_0$, i.e. for $E(Y \mid x_0)$. |
| **Prediction interval (PI)** | Range for the energy of **one** new run at $x_0$. |
| **Interpolation / extrapolation** | Using the line inside / outside the observed range of $x$. |

The four regression assumptions and their checks (Session 10 notes p. 8, Brooks Table 10.1):

| # | Assumption | Check | If it fails |
|---|---|---|---|
| 1 | Linear mean | residual vs. fitted: no curve | the line is the wrong model |
| 2 | Independence | design + residual vs. run order | SE too small, p too small |
| 3 | Constant spread | residual vs. fitted: no funnel | intervals and p-values wrong |
| 4 | Normal errors | QQ-plot of the **residuals** | mild skew with $n = 55$: slope test still OK; outliers: check data |

---

## 3. 4a: residual plots and the QQ-plot

**Code:** three panels as in Session 10 notes p. 11 / Tutorial 10: `scatter(model_r.fittedvalues, model_r.resid)`, `scatter(pump["run_id"], model_r.resid)`, `probplot(model_r.resid, dist="norm", plot=ax)`.

What warning signs would look like (Session 10 notes p. 9, numbered by assumption):

| Plot | Warning sign | Assumption at risk |
|---|---|---|
| residual vs. fitted | U-shape / curve | 1. linear mean |
| residual vs. fitted | funnel (spread grows) | 3. constant spread |
| residual vs. order | upward or downward trend | 2. independence (drift) |
| QQ-plot | points bend away at the ends | 4. normal errors |

### What we see

- **Linearity:** residuals scatter around 0 over all fitted values, no U-shape → a straight line describes the mean well.
- **Constant spread:** the band has about the same width (roughly −5 to +5 kWh) at low and high fitted values, no funnel → assumption reasonable.
- **Unusual observations:** **run 9** (29.74 L/min) has a residual of **+8.6 kWh**, about three times $s = 2.94$ kWh and clearly the largest. **Run 45** has the largest negative residual (**−6.8 kWh**). Both go to 4b.
- **Normal errors:** the QQ-plot lies close to the line; only run 9 sits above it at the top. With $n = 55$, the slope test and intervals are not sensitive to a mild departure (Brooks 10.3: normality is needed for exact small-sample t results, not to compute the line).
- **Run order:** no trend or drift. **But:** `run_id` increases with flow (`is_monotonic_increasing` → True). So this plot is essentially the same picture as residual vs. fitted and **cannot** separate a time drift from the flow effect.

### What the plots cannot establish

- **Independence:** plots show values, not how the runs were made. Did runs share a warm-up, the same fluid batch, or follow each other directly? Only the run log tells.
- **Representative sampling:** whether these runs reflect the pump's real operation.
- **Hidden drift:** if runs were done in increasing flow order, warming or wear is **confounded** with flow and is invisible in the residuals.

Independence and sampling must be justified from the **design** and the run log (Tutorial 10: the plots "do not establish representative sampling or independence of runs").

---

## 4. 4b: leverage and Cooks distance

### Three different ideas (Session 10 notes p. 10, Brooks Table 10.2)

```
 outlier: far from the line       high leverage: x far from x-bar     influential: removing it moves the line
        o                                                    o
   .  . . . .                    . . . . .                  . . . .  \
  . . . .                       . . . .                     . . .     o   <- pulls line down
```

A high-leverage point can pull the line towards itself and then have only a **modest** residual. So residual size alone does not measure influence.

### Leverage

For simple regression, leverage is $h_i = \dfrac{1}{n} + \dfrac{(x_i - \bar x)^2}{S_{xx}}$: the same term that appears in the CI formula of Theorem 10.4. The leverages always add up to 2 (the number of parameters), so the average is $2/n$.

| | value |
|---|---|
| average leverage $2/n$ | 0.0364 |
| largest leverage | 0.0682 (run 55, at 97 L/min, the end of the range) |

The largest is less than twice the average. The flow values cover the range evenly, so **no run has high leverage**.

**Code:** `infl = model_r.get_influence()`; `infl.hat_matrix_diag` for leverage, `infl.cooks_distance[0]` for $D$ (Tutorial 10).

### Cook's distance: the top five

| run | flow (L/min) | energy (kWh) | fitted | residual | leverage | Cook's $D$ |
|---|---|---|---|---|---|---|
| **9** | 29.74 | 29.085 | 20.487 | +8.598 | 0.0441 | **0.2068** |
| 45 | 84.24 | 35.978 | 42.788 | −6.810 | 0.0409 | 0.1193 |
| 2 | 22.93 | 13.534 | 17.701 | −4.167 | 0.0582 | 0.0660 |
| 48 | 88.11 | 40.483 | 44.371 | −3.888 | 0.0480 | 0.0464 |
| 43 | 83.81 | 38.612 | 42.612 | −4.000 | 0.0401 | 0.0404 |

**Most influential run: run 9**, $D = 0.207$. Its influence comes from its **large residual** (+8.60 kWh), not from leverage (0.044 is close to average). Both run 9 and run 45 are well below $D = 1$, a commonly used rough guide (not a course rule) for "very influential".

### Investigate, don't delete

The notebook refits without run 9 (as in Session 10 notes p. 11):

| | all 55 runs | without run 9 |
|---|---|---|
| slope (kWh per L/min) | 0.4092 | 0.4175 |
| intercept (kWh) | 8.318 | 7.674 |
| residual SD $s$ (kWh) | 2.938 | 2.704 |

The slope changes by about 2% and stays well inside the 95% CI [0.376; 0.443]. **The conclusions do not depend on this one run.** The refit is a sensitivity check, not a replacement: run 9 **stays** unless a documented error is found (Session 10 notes p. 10: "Unusual point: investigate before removing").

### Operational information to seek for run 9

- the run log: same run duration as the others? Was the flow really 29.74 L/min throughout (set point vs. measured)?
- a partly closed valve, clogged filter or a pump not yet warmed up (more energy at the same flow);
- a recording or calibration error in the energy meter or flow meter;
- fluid temperature, pressure head and operator notes for that run.

---

## 5. 4c: confidence and prediction intervals at 70 L/min

70 L/min lies **inside** 22.7–97.0 L/min, so this is interpolation.

| | value (kWh) |
|---|---|
| fitted mean $\hat y_0 = 8.318 + 0.4092 \cdot 70$ | **36.96** |
| 95% CI for the **mean** energy at 70 L/min | **[36.07; 37.85]** (width ≈ 1.8) |
| 95% PI for **one new run** at 70 L/min | **[31.00; 42.92]** (width ≈ 11.9) |

**Code** (Session 10 notes p. 18):

```python
new = pd.DataFrame({"const": [1.0], "flow_l_min": [70.0]})
frame = model_r.get_prediction(new).summary_frame(alpha=0.05)
```

`mean_ci_lower/upper` = CI for the mean; `obs_ci_lower/upper` = PI for one new run. Mixing them up is a classic mistake (Tutorial 10).

### Why the PI is wider (exam favourite)

Theorem 10.4:

$$\text{CI: } \hat y_0 \pm t_{n-2,\,0.975}\, s\sqrt{\frac1n + \frac{(x_0 - \bar x)^2}{S_{xx}}} \qquad \text{PI: } \hat y_0 \pm t_{n-2,\,0.975}\, s\sqrt{\mathbf{1} + \frac1n + \frac{(x_0 - \bar x)^2}{S_{xx}}}$$

- The **CI** only covers the uncertainty of the **estimated line**: where is the true mean $E(Y \mid x_0)$? Its SE (`mean_se` = 0.445 kWh) shrinks towards 0 as $n$ grows.
- A **single new run** scatters around that true mean with SD $\sigma$ on top. That is the extra **"1"** under the root.
- This run-to-run variation ($s = 2.94$ kWh) does **not** disappear with more data. So with a huge $n$, the CI → 0 width, but the PI → about $\pm 1.96\,s \approx \pm 5.8$ kWh.

```
 energy
   |                          PI: one new run   [31.00 ............................ 42.92]
   |                          CI: the mean                  [36.07 .. 37.85]
   |                                                              36.96
   +-------------------------------------------------------------------------> kWh
```

**The two "95%"s mean different things** (Session 10 notes p. 17): the CI contains the true mean in 95% of repeated studies; the PI contains 95% of future single runs.

Both intervals are narrowest at $\bar x$ and widen as $x_0$ moves away, because $(x_0 - \bar x)^2$ grows.

---

## 6. 4d: extrapolation to 10 or 120 L/min

**Why it is extrapolation:** the line is based only on runs between **22.7 and 97.0 L/min**. 10 L/min is below and 120 L/min above that range. The data cannot check whether the relationship is still linear there.

```
 energy                                        ?  (capacity limit? faster-than-linear losses?)
   |                                     . . /
   |                         . . . . . .  /
   |              . . . . . .
   |   ?  . . . .
   |  (fixed losses, minimum operating point?)
   +--+-----|=========== observed 22.7 ... 97.0 ===========|-----+---> flow
     10                                                          120
```

Physically the pump may behave differently:

- **at low flow** fixed losses or a minimum operating point may dominate (the intercept 8.3 kWh is already not idle energy);
- **at high flow** losses often grow faster than linearly, or the pump reaches its capacity.

The residual plots and intervals only describe the observed range. The CI and PI formulas **assume the line is still correct**, so outside the range they would understate the real uncertainty (Brooks 10.6: the formulas "do not make extrapolation far outside the observed range reliable"). Compare Session 10's server example: load 5% → extrapolation; load 110% → impossible.

### Evidence needed before extending the line

- new benchmark runs at and around 10 and 120 L/min (and in between), under the same conditions, ideally in **random order**;
- residual diagnostics on the extended data showing a straight line still fits;
- an engineering model (pump curve, hydraulic power) or manufacturer data showing energy is roughly linear in flow over the wider range, and that 120 L/min is within the pump's operating limits.

---

## 7. 4e: the practical conclusion

This is step 8 of the eight-step workflow and follows the report template of Session 10 notes p. 19 / Brooks 10.7. The task lists what must be in it; here is where each piece comes from:

| Required element | Value | From |
|---|---|---|
| Slope | **0.409 kWh per L/min** (≈ 3.8 to 4.4 kWh per 10 L/min) | 3b |
| Uncertainty | 95% CI [0.376; 0.443]; $t(53) = 24.35$, $p < 0.001$ | 3d |
| $R^2$ | 0.92 | 3b, 3c |
| Residual variation | $s = 2.94$ kWh | 3b |
| Prediction uncertainty at 70 L/min | mean 36.96 kWh, CI [36.07; 37.85]; one run PI [31.00; 42.92] (about ±6 kWh) | 4c |
| Diagnostics | no curvature, no funnel, roughly normal; run 9 (+8.6 kWh, $D = 0.21$) changes slope by only 2% → check, don't delete | 4a, 4b |
| Design limits | association only; run ids increase with flow, so drift cannot be separated from flow; independence not verifiable; valid only 22.7–97.0 L/min | 3d, 4a, 4d |

**Key message for planning:** for **one** run, the prediction uncertainty (±6 kWh) matters much more than the uncertainty of the line (±0.9 kWh). $R^2 = 0.92$ sounds very high, but single runs still vary by several kWh.

---

## 8. Formula sheet

| | |
|---|---|
| Residual plots | `scatter(model.fittedvalues, model.resid)`, `scatter(run_id, model.resid)` |
| QQ-plot | `probplot(model.resid, dist="norm", plot=ax)` |
| Leverage (simple regression) | $h_i = 1/n + (x_i - \bar x)^2/S_{xx}$; average $2/n$ (`infl.hat_matrix_diag`) |
| Cook's distance | how much the fitted line changes without run $i$ (`infl.cooks_distance[0]`) |
| Refit without a run | `keep = pump.index != i`; `sm.OLS(y[keep], X[keep]).fit()` |
| Fitted mean at $x_0$ | $\hat y_0 = \hat\beta_0 + \hat\beta_1 x_0$ |
| CI for the mean | $\hat y_0 \pm t_{n-2,1-\alpha/2}\, s\sqrt{1/n + (x_0-\bar x)^2/S_{xx}}$ |
| PI for one new run | $\hat y_0 \pm t_{n-2,1-\alpha/2}\, s\sqrt{1 + 1/n + (x_0-\bar x)^2/S_{xx}}$ |
| statsmodels | `model.get_prediction(new).summary_frame(alpha=0.05)`: `mean_ci_*` = CI, `obs_ci_*` = PI |

---

## 9. Likely oral-exam questions

1. **What does each residual plot check?** Residual vs. fitted: linearity (no curve) and constant spread (no funnel). Residual vs. order: drift / dependence. QQ-plot: normal errors.
2. **Why is the run-order plot weak here?** Run ids increase with flow, so it shows the same picture as residual vs. fitted and cannot separate time drift from flow.
3. **Can residual plots prove independence?** No. Independence and representativeness come from the design and the run log.
4. **Outlier vs. leverage vs. influence?** Outlier: large residual. Leverage: $x$ far from $\bar x$. Influential: removing it changes the line a lot. A high-leverage point can be influential with a small residual.
5. **Why is run 9 influential?** Because of its large residual (+8.6 kWh), not its leverage (0.044).
6. **Would you delete run 9?** No. Removing it changes the slope by only 2%; check the run log for a documented error first.
7. **CI vs. PI?** CI: the mean energy of all runs at 70 L/min, [36.07; 37.85]. PI: one new run, [31.00; 42.92].
8. **Why is the PI wider?** It adds the scatter of a single run around the mean (the "1" in the formula), which does not shrink with more data.
9. **What happens to both intervals as $n \to \infty$?** CI width → 0; PI → about $\pm 1.96\,\sigma$.
10. **Where are the intervals narrowest?** At $x_0 = \bar x$, because $(x_0 - \bar x)^2 = 0$.
11. **Why not predict at 120 L/min?** Outside the observed range; the data cannot check linearity there, and pump physics may change. That is extrapolation.
12. **What evidence would justify extending the line?** New runs at those flow rates in random order, diagnostics on the extended data, and an engineering or manufacturer model supporting linearity.
