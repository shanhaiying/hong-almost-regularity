# Almost regularity of graphs with minimum adjacency spectral radius

[Open the verification notebook](verification.ipynb) to follow Sections 5–7 of the accompanying manuscript. The explanations, code and saved results are in one file.

## Reproduce the calculations

Download `verification.ipynb`. In its directory, run the following commands with Python 3.11.

```shell
python -m pip install jupyterlab sympy==1.13.1
python -m jupyterlab verification.ipynb
```

Choose **Kernel → Restart Kernel and Run All Cells**. Keep assertions enabled. A successful run ends with `All checks passed.` If execution stops, start with the first failing cell.

## Find a calculation

| Paper | Calculation | Expected result |
|---|---|---|
| Proposition 5.2 | Rounding between levels | Minimum slacks $59/153600$ and $91/76800$ |
| Proposition 5.3 | Rounding on the two degree classes | Both discriminants negative and the required scalar bounds |
| Proposition 6.2 · C1 | Distant vertex | 82 finite tuples and 10 unbounded families |
| Proposition 6.3 | Bounds for $b\ge7$ | 34 polynomial checks |
| Proposition 6.4 (i)–(iii) · C2 | Determinant and derivative | 20 boxes, 23,652 coefficients and 60 positive leading minors at the anchors |
| Proposition 7.1 · C3 | Four vertices | 24 cases, 96 positive anchor minors and 3,320 positive coefficients |
| Section 7 | Backward recurrence on distance levels | $17/44$ and $bb_*>0.27$ |
| Proposition 7.2 · C4 | Root selection and leaf estimates | Six sign and degree pairs, both depth ranges and the exceptional case |
| Proposition 7.2 · C4 | Tree matrices | 256 vertices in 12 groups. Matrix comparison covers 168 vertices. Direct evaluation covers 88 vertices and 12 means. Every vertex satisfies the strict bound $49/50$. |

The paper derives the parameter ranges and proves that the graph constructions work. The notebook checks the resulting inequalities in exact arithmetic. Rounded values serve only for display.

