# Statistics for clinical research: the minimum that gets you started

Every method here appears in the exercises. This page says what each one is for and how to read its
output. It does not derive anything; the reading list has the derivations.

## 1. Describing one variable

- **Continuous** (age, length of stay): report the median and interquartile range (IQR) when the
  distribution is skewed, which clinical variables almost always are. Mean and standard deviation
  only when it is roughly symmetric. Always look at a histogram first.
- **Categorical** (stage, sex, mutation yes/no): counts and percentages. Say what the denominator is.

A "Table 1" is the standard first table of any clinical paper: every baseline variable, summarised
as above, split by the groups you are about to compare. Build one before you test anything. It
shows you what is confounded with what.

## 2. Comparing two groups

| Question | Test | Assumptions | Output |
|---|---|---|---|
| Do two groups differ in a continuous variable? | Mann-Whitney U (non-parametric) | None about shape | p-value |
| Same, roughly normal data | Welch's t-test | Roughly symmetric | difference, CI, p |
| Is a category distributed differently in two groups? | Chi-square | Expected count ≥ 5 per cell | p-value |
| Same, small counts | Fisher's exact test | None | odds ratio, p |

**A p-value** is the probability of seeing a difference at least this large if there were truly no
difference. It is not the probability that the finding is true, and it says nothing about the size
of the effect. A tiny p with a tiny effect is common in large datasets.

**A confidence interval (CI)** gives the range of effect sizes consistent with the data. Report it
with every estimate. Two numbers (estimate and CI) tell the reader far more than one (p).

## 3. Survival analysis

Clinical outcomes are often *times until something happens*: death, progression, readmission. Two
things make these special.

**Censoring.** Some patients have not had the event when the data was frozen. We know they survived
*at least* this long, nothing more. Throwing them away or treating them as deaths both bias the
answer. Survival methods use the partial information correctly. Every survival dataset therefore has
two columns per outcome: a time and an event indicator (1 = event happened, 0 = censored).

**Time origin.** "Survival" from *when*? From diagnosis, from the start of a treatment, from the
sequencing report. Different origins answer different questions and can give opposite answers
(section 5).

### Kaplan-Meier (KM)

The KM curve estimates the proportion surviving at each time, using everyone who is still being
followed at that time. Read off:

- **Median survival**: the time at which the curve crosses 50%. "Not reached" means fewer than half
  have had the event.
- **Survival at a landmark**: e.g. 5-year survival = the curve's value at 60 months.
- **The number at risk** under the curve. When it is small the curve is unreliable, whatever it looks like.

### Log-rank test

Compares whole KM curves between groups. Output: a p-value. It asks "are these curves different?"
and says nothing about by how much.

### Hazard ratio (HR) and the Cox model

The **hazard** is the instantaneous risk of the event among those still at risk. A **hazard ratio**
compares that risk between groups: HR = 2 means twice the risk at every moment, HR = 0.5 half. HR
is the effect size that goes with a log-rank p.

The **Cox proportional-hazards model** estimates HRs, and can estimate several at once. That is how
you **adjust** for confounders: the HR for a mutation *adjusted for stage and age* is the mutation's
association after stage and age have been accounted for. If a crude HR of 0.6 becomes 0.9 after
adjusting for stage, most of the crude effect was stage.

The model assumes the ratio is constant over time ("proportional hazards"). Crossing KM curves are
the warning sign that it is not.

## 4. Confounding

A confounder is a variable associated with both the exposure and the outcome. EGFR mutations are
more common in never-smokers; never-smokers present differently; so a crude EGFR-vs-survival
comparison is partly a smoking comparison. The defences, in order of preference:

1. Design: compare within a stratum (stage IV only).
2. Adjustment: put the confounder in the Cox model.
3. Honesty: say what you could not adjust for.

You can only adjust for what was measured. This is why clinico-genomic databases with curated stage
and treatment are so much more useful than sequencing alone.

## 5. Two biases that fool everyone once

### Immortal-time bias

Compare patients who *received* drug X with those who did not, measuring survival from diagnosis.
To receive X a patient had to survive long enough to get it, so the X group is guaranteed a head
start: the time before X was "immortal". The X group looks better even if X does nothing.

Detecting it: ask "was group membership decided at time zero?" If it was decided later, you have it.

Fixing it: measure from the time the exposure started (survival from the start of regimen), or use a
**landmark** analysis (classify patients by what happened before a fixed time point, then measure
survival from that point), or treat exposure as time-varying.

Exercise 07 shows the bias making a nearly useless drug look spectacular.

### Left truncation (delayed entry)

Patients enter a clinico-genomic cohort when they are *sequenced*, which can be years after
diagnosis. Anyone who died before sequencing is not in the data. Survival *from diagnosis* is
therefore inflated for everyone, and more so for groups sequenced late.

The fix is to tell the model when each patient entered: in lifelines, `entry_col=` on the Cox model
and `entry=` on the KM fitter. The patient then only counts as "at risk" after their entry time.

## 6. Many tests at once: false discovery rate

Test 40 genes for a survival association and, with no true effects at all, you expect two with
p < 0.05 by chance. The Benjamini-Hochberg procedure converts p-values into **q-values** (FDR): among
the hits with q < 0.1, about 10% are expected to be false. Report q alongside p whenever you screened.

Two more rules for screens: require a minimum group size (we use 10 in each group) so a single early
death cannot create a hit, and decide the threshold before you look.

## 7. Association is not causation

Everything above estimates *associations*. A mutation that predicts shorter survival may do so
because it marks a more aggressive tumour, because it marks a patient who presented late, or because
of who gets sequenced. The data cannot tell these apart on its own. Write "is associated with", not
"causes", and list the alternative explanations you can think of.

## 8. A checklist before believing any result

- What is one row in the table I analysed? (patient? sample? regimen?)
- What is time zero, and was group membership known at time zero?
- How many patients and how many events in each group? (fewer than 10 events: be very cautious)
- Crude or adjusted? Adjusted for what?
- How many things did I test before I found this?
- Does the direction make clinical sense, and if not, what bias could produce it?
