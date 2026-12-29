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

| Paper | Calculation | Expected result |
|---|---|---|
| Proposition 5.3 | Rounding on cycles and matchings | Positive margins at the limiting widths |
| Proposition 5.4 | Rounding on $P$ and $Q_R$ | Two negative discriminants and the bound $5/8$ |
| Proposition 6.2 · C1 | Distant vertex | 37 intervals covering 82 tuples |
| Proposition 6.3 | Cases F and N | Both variance bounds below $0.018$ |
| Proposition 6.4 · C2 | Ordinary determinant tests | 74 polynomials |
| Lemma 6.5 · C2 | Short cases | 10 polynomials |
| Proposition 7.1 · C3 | Four-vertex comparison | 19 scores below $0.996$ |
| Lemma 7.2 · C4 | Distant root | Both depth estimates for each of six sign and degree pairs |
| Proposition 7.3 · C4 | Tree matrices | 146 direct tests below $0.98$ and 30 comparisons |

The paper derives the parameter ranges. The notebook checks the resulting identities and inequalities in exact arithmetic. Rounded output is for display only.
