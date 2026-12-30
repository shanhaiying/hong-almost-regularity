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

Each heading matches the paper. The text before each code cell states what it checks. Within a proposition the cells follow the proof in order.

| Notebook heading | What the code checks |
|---|---|
| Proposition 5.2 | The rounding inequalities for both types. |
| Proposition 5.3 | The two discriminants and the bounds on neighbor counts. |
| Proposition 6.2 | The inequalities for 82 parameter choices with $3\le d\le7$, then the coefficient signs for $d\ge8$. |
| Proposition 6.3 | The bounds in cases F and N for $b\ge7$. |
| Proposition 6.4 | The coefficient signs and leading principal minors in 20 parameter boxes. |
| Proposition 7.1 | The Bernstein coefficients and four leading principal minors in each of 24 cases. |
| Section 7 | The distance estimates preceding Proposition 7.1. |
| Proposition 7.2 | The inequalities for choosing a root, the endpoint and leaf estimates, the polytope vertices and the matrix comparisons. |

The paper derives the parameter ranges and proves that the graph constructions work. The notebook checks the resulting inequalities in exact arithmetic. Rounded values serve only for display.

