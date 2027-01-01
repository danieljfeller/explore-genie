# Further reading

Start with the starred items. Everything else is for when a specific question comes up.

## Python and pandas

- ★ Wes McKinney, *Python for Data Analysis*, 3rd edition. Free to read online at wesmckinney.com/book. Chapters 5 to 8 (pandas basics, loading, cleaning, joining) cover everything the exercises need.
- The pandas user guide, especially "Merge, join, concatenate" and "Working with missing data": pandas.pydata.org/docs/user_guide
- The `lifelines` documentation, which is unusually readable: lifelines.readthedocs.io. Its "Survival analysis intro" page is a good companion to the statistics primer.

## Survival analysis, written for clinicians

- ★ Clark, Bradburn, Love and Altman, "Survival Analysis Part I: Basic concepts and first analyses", *British Journal of Cancer* 2003; 89: 232–238. Parts II (Cox models), III (multivariate) and IV (further concepts) follow in the same volume. Short, free, and exactly the right level.
- Bland and Altman, "The logrank test", *BMJ* 2004; 328: 1073. One page.
- Lévesque, Hanley, Kezouh and Suissa, "Problem of immortal time bias in cohort studies", *BMJ* 2010; 340: b5087. The standard reference for exercise 07.

## Clinical and genomic data

- The MIMIC-IV documentation at mimic.mit.edu describes the real tables the hospital data imitates, including what every admission-type and discharge-location code means.
- The AACR GENIE BPC data guides on Synapse (synapse.org, search "GENIE BPC NSCLC") define every column in the real release. The names in `data/nsclc/` are taken from there.
- cBioPortal (cbioportal.org) lets you explore real public studies in a browser with no coding. Reproducing one of its survival plots in Python is a good capstone.
- The OncoTree browser (oncotree.mskcc.org) for tumour type codes.

## Thinking about evidence

- Hernán and Robins, *Causal Inference: What If*. Free online. Far beyond what the exercises need, but chapter 1 to 3 reframe everything about confounding.
- Greenland et al., "Statistical tests, P values, confidence intervals, and power: a guide to misinterpretations", *European Journal of Epidemiology* 2016; 31: 337–350. Read once a year.
