# Part 1: Safety-event overview (categorical counts, contingency tables and bar charts)

Sources: Session 11 notes (pp. 1–2, 9–11), Tutorial 11, Brooks Chapter 11.1, 11.4 and 11.6.

Contents:

1. [The situation in plain words](#1-the-situation-in-plain-words)
2. [Vocabulary you need first](#2-vocabulary-you-need-first)
3. [1a: unit, population, variables and design](#3-1a-unit-population-variables-and-design)
4. [1b: frequency table and contingency table](#4-1b-frequency-table-and-contingency-table)
5. [1c: bar charts, not histograms](#5-1c-bar-charts-not-histograms)
6. [1d: describing differences before testing](#6-1d-describing-differences-before-testing)
7. [Formula sheet](#7-formula-sheet)
8. [Likely oral-exam questions](#8-likely-oral-exam-questions)

---

## 1. The situation in plain words

Three sites (central, coastal, north) record **safety events**. Every event gets two labels:

- the **site** where it happened,
- the **event type**: sensor, network, mechanical or power.

The file has **270 events**, exactly **90 per site**. Nothing is measured on a number scale: there is no "average event type". All we can do is **count** how many events fall into each category, and compare those counts.

This is new compared with the earlier assignments. Until now the response was a number (a temperature error, a strength, a time), and we used means, t-tests, ANOVA and regression. The Session 11 notes (p. 1) put it in one table:

| | response quantitative | response categorical |
|---|---|---|
| predictor categorical (groups) | t-tests, ANOVA (Sessions 8–9) | **chi-square tests (Session 11)** |
| predictor quantitative | regression (Session 10) | not in this course |

Here the response (event type) is categorical and the "predictor" (site) is categorical too, so we are in the chi-square box. Part 1 does not test anything yet. It sets up the design and the tables that Parts 2 and 3 test.

---

## 2. Vocabulary you need first

| Term | Meaning in plain words |
|---|---|
| **Categorical variable** | Puts each unit into one of a set of categories (Definition 11.1). Here: `site` and `event_type`. |
| **Nominal** | Categories with no natural order. Sensor is not "more" than power. |
| **Frequency (count)** | How many units fall into a category, e.g. 109 sensor events. |
| **Sample proportion** | Count divided by the total, e.g. 109/270 = 40.4%. |
| **Contingency table** | A table of counts for every combination of two categorical variables (Definition 11.3). |
| **Margins** | The row totals and column totals of a contingency table. |
| **Conditional proportion** | A cell count divided by its row (or column) total: the distribution *within* one group. Row percentages here. |
| **Design** | How the units were collected: what was fixed in advance and what was random. It decides which test is the right one. |

**The most important rule of the chapter** (notes p. 2, Brooks 11.1): chi-square methods use **counts**, never percentages. 20% of 10 events and 20% of 1000 events are the same share but very different evidence. Percentages show the pattern; counts carry the sampling variation.

---

## 3. 1a: unit, population, variables and design

| Item | Our answer |
|---|---|
| Observational unit | one recorded safety event |
| Population | all safety events at the three sites under the operating conditions the records represent |
| Variables | `site` (central, coastal, north) and `event_type` (sensor, network, mechanical, power), both nominal |
| Not analysed | `event_id`, it only identifies the record |

### One joint sample or three site samples?

This is the question that matters most later. Brooks (Table 11.1, notes p. 2) separates three designs:

| Question | Data structure | What is fixed |
|---|---|---|
| Goodness of fit | one sample, one variable with $k$ categories | $n$ |
| Independence | **one** sample, two labels recorded on every unit | only $n$ |
| Homogeneity | **separate** samples from several groups | the group sizes (row totals) |

In our file every site has **exactly 90 events** (records 1–90 north, 91–180 central, 181–270 coastal). Three identical totals are no accident: they were fixed by whoever collected the data. So the data are best read as **three separate site samples**, each classified by event type. That is why Part 3 is a **homogeneity** question. "The design decides, not the numbers" (notes p. 2).

### What else we would need to know

To generalise beyond these 270 records we would need:

- **How** the 90 events per site were chosen (all events in a period? the first 90? a random sample from a longer log?).
- **Which time period** they cover, and whether it is typical.
- **Independence:** several records from the same machine, or one incident triggering several records, are not independent units (Brooks 11.1 warns about repeated observations from the same machine, site or time series).
- **Same definitions:** whether all three sites classify and report event types the same way.

Independence is a **condition of every chi-square test** in Parts 2 and 3 (Theorems 11.1 and 11.3), so this is not a side remark.

---

## 4. 1b: frequency table and contingency table

### Overall counts (one variable)

```python
counts = events["event_type"].value_counts().reindex(order)
```

`value_counts()` counts each category; `.reindex(order)` puts them in a fixed order (sensor, network, mechanical, power) so that every later table and chart uses the same order.

| event type | count | percent |
|---|---|---|
| sensor | 109 | 40.4 |
| network | 70 | 25.9 |
| mechanical | 64 | 23.7 |
| power | 27 | 10.0 |
| **total** | **270** | **100.0** |

### Site-by-type contingency table (two variables)

```python
pd.crosstab(events["site"], events["event_type"], margins=True, margins_name="total")
```

`pd.crosstab` counts every combination of the two labels; `margins=True` adds the row and column totals.

| site | sensor | network | mechanical | power | total |
|---|---|---|---|---|---|
| central | 29 | 29 | 21 | 11 | 90 |
| coastal | 32 | 21 | 28 | 9 | 90 |
| north | 48 | 20 | 15 | 7 | 90 |
| **total** | **109** | **70** | **64** | **27** | **270** |

The column totals are exactly the overall counts above: the bottom margin of the two-way table *is* the one-way table.

### Row percentages (conditional proportions)

```python
row_pct = 100 * table.div(table.sum(axis=1), axis=0)
```

Each cell is divided by **its row total**, so each row adds up to 100%.

| site | sensor | network | mechanical | power |
|---|---|---|---|---|
| central | 32.2 | 32.2 | 23.3 | 12.2 |
| coastal | 35.6 | 23.3 | 31.1 | 10.0 |
| north | 53.3 | 22.2 | 16.7 | 7.8 |

**Why row and not column percentages?** The rows are the groups we compare (sites), and the row totals were fixed by the design. A row percentage answers "of north's events, what share were sensor events?", which is exactly the homogeneity question. A column percentage ("of all sensor events, what share came from north?") mixes in the fixed 90-per-site design and is not what we want to compare.

Here every row total is 90, so row percentages show the same pattern as the raw counts. With unequal group sizes the counts would be misleading, and only the percentages would be comparable.

---

## 5. 1c: bar charts, not histograms

The notebook draws two panels:

- **left:** a bar chart of the overall **counts** per event type ($n = 270$),
- **right:** a **grouped** bar chart of the **row percentages**, three bars (one per site) for each event type.

```
 share of the site's events (%), a bar reaches a level if its share is at least that level
 50 |     ▓
 40 |     ▓
 30 | ░ ▒ ▓       ░             ▒
 20 | ░ ▒ ▓       ░ ▒ ▓       ░ ▒
 10 | ░ ▒ ▓       ░ ▒ ▓       ░ ▒ ▓       ░ ▒
  0 +-------------------------------------------------
      sensor      network     mechanical  power
      ░ central   ▒ coastal   ▓ north
```

The right panel plots **conditional** distributions (each site's own profile), which is what Part 3 compares. Plotting the shares rather than the counts keeps the panel correct even if the sites had different sizes.

### Why not a histogram?

A histogram is for a **quantitative** variable:

- its bars are **bins on a number line**, so neighbouring bars are neighbouring values and they touch;
- the **bin width and order** carry meaning.

Event types have **no numerical value, no bin width and no order**. Sensor, network, mechanical and power could be listed in any order. A bar chart with **separated** bars shows exactly what the data contain: one count or share per category. Brooks 11.1 makes the same point the other way round: the methods do not treat category labels as numbers, even if they were coded 0, 1, 2, ….

---

## 6. 1d: describing differences before testing

The largest visible differences in the row percentages:

| Pattern | Numbers |
|---|---|
| North is sensor-heavy | 53.3% sensor vs. 32.2% (central) and 35.6% (coastal) |
| North has the fewest mechanical events | 16.7% |
| Coastal is mechanical-heavy | 31.1% vs. 23.3% (central) and 16.7% (north) |
| Central is network-heavy | 32.2% vs. 23.3% (coastal) and 22.2% (north) |
| Power is small everywhere | 7.8–12.2% |

### Why "not yet established"?

Each site has only 90 events. Shares from 90 events bounce around from sample to sample. As a rough guide from Assignment 3 (Part 3), the standard error of a proportion near 35% with $n = 90$ is $\sqrt{0.35 \cdot 0.65 / 90} \approx 0.05$, i.e. about **5 percentage points** (worked out for this doc, not in the notebook). So differences of a few points could be pure sampling variation. Whether the whole pattern is more than chance is the job of the test in Part 3.

### Why "not causal"?

Even if the differences are real, the table only shows that the **profiles differ**, not that the **site causes** them. Equipment, age of installations, climate, workload or reporting practice may differ between sites (notes p. 10: "Neither design shows that the line CAUSES the defect").

**The link to Part 3:** this description is step 3 of the Chapter 11 nine-step workflow ("present observed counts together with conditional proportions"). Part 3 then tests it and uses residuals to check whether the cells we pointed at here are really the ones driving the result.

---

## 7. Formula sheet

| Quantity | Expression / code |
|---|---|
| Frequency of category $j$ | $O_j$ = number of units in category $j$; `s.value_counts().reindex(order)` |
| Sample proportion | $\hat p_j = O_j / n$ |
| Contingency table with margins | `pd.crosstab(row_var, col_var, margins=True)` |
| Row total, column total | $O_{i+} = \sum_j O_{ij}$, $O_{+j} = \sum_i O_{ij}$ |
| Row percentage (conditional on row $i$) | $100 \cdot O_{ij} / O_{i+}$; `table.div(table.sum(axis=1), axis=0)` |
| Rough SE of a share (Assignment 3) | $\sqrt{\hat p(1-\hat p)/n}$ |

---

## 8. Likely oral-exam questions

1. **What is the observational unit here?** One recorded safety event. Each event gives one count to exactly one cell of the table.
2. **Why are these data three site samples and not one joint sample?** Every site has exactly 90 events, so the row totals were fixed by the design. With one random sample of events, the number per site would be random.
3. **Why does the design matter?** It decides the question: separate group samples give a homogeneity question, one sample with two labels gives an independence question. The arithmetic can be the same, but the hypotheses and conclusion differ.
4. **Why row percentages?** The rows are the groups being compared; a row percentage is each site's own event-type profile.
5. **Why can't we run a chi-square test on percentages?** Percentages lose the sample size, and the sample size determines how much the counts vary. 20% of 10 and 20% of 1000 are very different evidence.
6. **Why a bar chart and not a histogram?** Event types are unordered categories with no numerical value or bin width; a histogram's touching bins on a number line would suggest an order and scale that do not exist.
7. **North has 53% sensor events vs. about 33% elsewhere. Is that proven?** No. It is a visible difference in samples of 90; whether it exceeds sampling variation needs a test, and even then it would not show that the site causes it.
8. **What would you need to generalise?** How the 90 events per site were selected, the period covered, whether events are independent, and whether all sites classify events in the same way.
