# Almost regularity of graphs with minimum adjacency spectral radius

[Open the verification notebook](verification.ipynb) to read the calculations for Sections 5–7 with their saved output. Each group of cells explains how the parameters enter the proof, which inequalities are tested and how to interpret the results.

## Reproduce the calculations

Download `verification.ipynb` and run these commands in its directory using Python 3.11.

```shell
python -m pip install jupyterlab sympy==1.13.1
python -m jupyterlab verification.ipynb
```

Choose **Kernel → Restart Kernel and Run All Cells**. Keep Python assertions enabled. All inputs are in the notebook. A successful run finishes without an exception. If a check fails, start with the first failing cell.

## Find a calculation

| Paper | What to check |
|---|---|
| Section 5 | Rounding inequalities for neighbor counts, cycles and matchings |
| C1 · Proposition 6.2 | Both minimum gaps are positive over 37 intervals covering 82 tuples. |
| C2 · Proposition 6.4 and Lemma 6.5 | The sign and corner tests hold for 74 ordinary and 10 short cases. |
| C3 · Proposition 7.1 | All pivots are positive and the score is below 0.996 at each of 19 endpoints. |
| C4 · Lemma 7.2 and Proposition 7.3 | After the root estimates, 146 direct tests and 30 comparisons cover all 176 matrices. |

The paper derives the parameter ranges. The notebook checks the resulting identities and inequalities in exact arithmetic. Rounded output is for display only.
