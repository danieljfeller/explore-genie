# 09 · Capstone: answer one question end to end

You now have every tool the package teaches. The capstone is to use them on a question of your own,
and to write the result up the way you would for a collaborator who will make a decision based on it.

## Pick one question

Choose one, or propose your own (run it past your mentor first):

1. **Does CDKN2A homozygous deletion matter within EGFR-mutant patients?** Coverage, KM, adjusted
   left-truncated Cox, and the co-mutation context (is it confounded by TP53?).
2. **Does smoking status modify the EGFR effect?** Fit the adjusted model separately in never- and
   ever-smokers; compare the HRs; discuss whether the difference is real or noise.
3. **Is first-line immunotherapy associated with survival in KRAS-mutant patients?** This one has
   immortal-time traps and a time-origin choice in it. Find them before they find you.
4. **Which panel-related artefacts could change the answer to question 1 or 3?** Repeat the analysis
   excluding the UHN-48 panel, then excluding each institution in turn. Report how stable the estimate is.
5. **Hospital data: which admission characteristics predict 30-day readmission?** A logistic
   regression (`statsmodels.formula.api.logit`) on the encounter table, with odds ratios and a short
   discussion of what "predicts" means here.

## Deliverable

One notebook plus a one-page write-up (markdown is fine) with these sections:

1. **Question** in one sentence, with the population, exposure, outcome and time origin spelled out.
2. **Cohort**: how many patients, how you got there from the raw files, what you excluded and why.
   A flow of counts (1,500 → 1,362 tested → 278 EGFR-mutant → ...) is the standard way.
3. **Table 1** split by the exposure.
4. **Main result**: one figure (KM with at-risk table) and one table (crude and adjusted HR with CI and p).
5. **Checks**: at least two of: a stratified analysis, a left-truncated refit, a landmark or
   from-treatment-start refit, a leave-one-institution-out refit.
6. **Interpretation**: three to five sentences. What the data show, what could explain it other than
   the obvious story, and what you would want next (more data? a different design?).
7. **Limitations** you know about.

## How it will be read

Your mentor will look for:

- the grain of every table stated before it is used
- no untested patient counted as wild-type
- the time origin stated, and group membership known at that origin
- an effect size with a confidence interval beside every p-value
- a title on every figure that states the finding
- honest uncertainty where the numbers are small

Correct code that draws the wrong conclusion scores lower than a modest, correctly-hedged finding.
