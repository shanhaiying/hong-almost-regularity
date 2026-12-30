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

| Paper | Notebook heading | Expected result |
|---|---|---|
| Proposition 5.2 | Two-level rounding | Minimum slacks $59/153600$ and $91/76800$ |
| Proposition 5.3 | Neighbor counts | Both discriminants are negative |
| Proposition 6.2 | Small degrees | 82 parameter choices and 588 inequalities |
| Proposition 6.2 | Large degrees | 10 families and 169 polynomial checks |
| Proposition 6.3 | Cases F and N | 34 polynomial checks |
| Proposition 6.4 | Parameter boxes | 16 boxes for $d\ge5$ |
| Proposition 6.4 | Coefficients and minors | 20 boxes in total, 23,652 coefficients and 60 positive leading minors |
| Proposition 7.1 | Four-vertex construction | 24 cases, 96 positive leading minors and 3,320 positive coefficients |
| Section 7 | Distance levels | $17/44$ and $bb_*>0.27$ |
| Proposition 7.2 | Root selection | Both depth ranges for all six pairs $(s,b)$ |
| Proposition 7.2 | Endpoint and leaf estimates | Six endpoint pairs and both leaf estimates |
| Proposition 7.2 | Polytope vertices | 256 vertices |
| Proposition 7.2 | Matrix comparison | 168 vertices by comparison, 88 directly and 12 means. All 256 bounds are below $49/50$. |

The paper derives the parameter ranges and proves that the graph constructions work. The notebook checks the resulting inequalities in exact arithmetic. Rounded values serve only for display.

