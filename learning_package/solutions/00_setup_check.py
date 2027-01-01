# %% [markdown]
# # 00 · Setup check
#
# **Goal:** make sure Python, the packages and the data all work before you start.
#
# Run every cell (Shift+Enter). If a cell errors, fix that before going on. The last cell
# should print `All good`.
#
# How to read these notebooks:
#
# - Text cells explain. Code cells do.
# - Cells that say `# YOUR CODE HERE` are yours to fill in. Everything else is provided.
# - Each exercise ends with a **Check yourself** cell that prints what you should have found.
# - A matching notebook in `solutions/` has one worked answer. Try first; look second.

# %%
import sys
print(sys.version)
assert sys.version_info >= (3, 10), "Please use Python 3.10 or newer"

# %%
import numpy as np
import pandas as pd
import matplotlib
import matplotlib.pyplot as plt
import scipy
import statsmodels
import lifelines

for m in (np, pd, matplotlib, scipy, statsmodels, lifelines):
    print(f"{m.__name__:<12} {m.__version__}")

# %% [markdown]
# ## Where is the data?
#
# Every notebook uses a `DATA` path that points at the package's `data/` folder. The notebooks
# live in `exercises/` or `solutions/`, so `data/` is one level up.

# %%
from pathlib import Path

DATA = Path("..") / "data"
assert DATA.exists(), f"Cannot find {DATA.resolve()}; start Jupyter inside the exercises/ folder"

for f in sorted(DATA.glob("*/*.csv")):
    df = pd.read_csv(f)
    print(f"{str(f.relative_to(DATA)):<45} {len(df):>7,} rows  {df.shape[1]:>3} columns")

# %% [markdown]
# ## A first plot
#
# If a figure appears below, plotting works.

# %%
pts = pd.read_csv(DATA / "hospital" / "patients.csv")
ax = pts["anchor_age"].plot.hist(bins=30, edgecolor="white")
ax.set_xlabel("Age at first admission")
ax.set_title("Hospital patients: age distribution")
plt.show()

print("All good")
