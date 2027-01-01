# Verification for Almost regularity of graphs with minimum adjacency spectral radius

The manuscript uses exact terminating decimals. The verification cells use rational inequalities, polynomial coefficients and rational interval bounds. Floating-point output is provided for readability.

## R029 verification files

- [verification.ipynb](verification.ipynb) contains the explanations, executable cells and saved output cited in the manuscript.
- [verify.py](verify.py) is the annotated command-line form of the same calculations. Its 14 code blocks follow the notebook in order. Either entry point is sufficient for a full run.

The [index below](#index-of-the-calculations) links each proof to its notebook cell, script lines and expected result. The saved notebook contains the full reference output.

## Command line

Use Python 3.11 with assertions enabled. Run the following commands in this directory. The script needs SymPy and its dependencies. Jupyter is optional.

~~~sh
python -m pip install sympy==1.13.1
python -B verify.py
~~~

The last line of a successful run is `All checks passed.` Do not run with the -O or -OO flag.

## Notebook

The saved run used Python 3.11.7 and SymPy 1.13.1. Use a fresh Python environment with assertions enabled. The following commands install the dependencies and execute a copy. Run them in the directory containing verification.ipynb.

```sh
python -m pip install sympy==1.13.1 ipykernel nbconvert
python -m jupyter nbconvert --to notebook --execute --ExecutePreprocessor.timeout=600 --output reproduced.ipynb verification.ipynb
```

In Jupyter, select a kernel with these packages, restart it and run all cells in order. No input files, downloads or local project modules are used during execution. The 14 code cells should execute in order and the final line should read `All checks passed.` An assertion failure, a missing output or an interrupted run requires investigation. Some individual cells use earlier definitions.

The manuscript proves the reductions to finite parameter sets and algebraic comparisons. The calculations below check the resulting bounds. They use rational arithmetic, integer bounds on radicals and polynomial coefficient comparisons. Printed decimals are for inspection. The assertions evaluate the exact quantities.

## Index of the calculations

Numbers in the cell column count all notebook cells starting at 1, including Markdown. Each even-numbered code cell follows its explanatory cell. The lines refer to the supplied script. C1–C4 are navigation labels for the four principal checks. Locate the corresponding result in the paper by its proposition number.

| Block | Cell | Script lines | Paper | Test and expected result |
| --- | --- | --- | --- | --- |
| 01 | 2 | 20–24 | Setup | Report the Python and SymPy versions. Refuse disabled assertions. |
| 02 | 4 | 33–70 | Proposition 5.2 | Verify rounding estimates and the two-step bounds. The two displayed slacks are 59/153600 and 91/76800. |
| 03 | 6 | 78–108 | Proposition 5.3 | Check both quadratic discriminants, perturbations of denominators and the exceptional case. At i = 1 check 273/5500 > 0.045. |
| 04 | 8 | 117–340 | Proposition 6.2 · C1 | Check the 37 groups, the disjoint covering of 82 choices and all seven columns of margins. |
| 05 | 10 | 348–440 | Proposition 6.3 | Check the 34 polynomial comparisons for b ≥ 7 and the forward gap 12250369/187764645294 at y = 1. Verify the F and N gaps at b = 7 against 0.00004 and 0.00018. |
| 06 | 12 | 449–686 | Proposition 6.4 · C2 | Check 72 starting matrices and the lower bounds in the three families of rows. |
| 07 | 14 | 695–755 | Proposition 7.1 · C3 | Test the rank-one inequality and the restricted trace over their respective domains. |
| 08 | 16 | 763–788 | Section 7, before Proposition 7.1 | Check the layer recurrence, square completion and the lower bound 0.27 for the product of b and b-star. |
| 09 | 18 | 797–823 | Proposition 7.2 · C4 | Check six depth-one substitutions. Each stated separating constant must lie strictly inside its gap. |
| 10 | 20 | 831–919 | Proposition 7.2 · C4 | Check the larger depths by rational intervals and the exceptional case b = 5, s = −1, depth ≥ 3. |
| 11 | 22 | 927–946 | Proposition 7.2 · C4 | Check the six endpoint pairs for the spectral bounds and both leaf estimates for b = 5. |
| 12 | 24 | 955–1175 | Proposition 7.2 · C4 | Generate 132 negative-sign and 124 positive-sign vertices. Check the pivots and compare scalar elimination with the full inverse. |
| 13 | 26 | 1184–1305 | Supplement to Proposition 7.2 | Reconstruct the vertices using successive differences and group the data by sign, b and λ. |
| 14 | 28 | 1314–1401 | Supplement to Proposition 7.2 | Check all 256 vertices using 12 group means. Certify 168 by comparison and evaluate 88 directly. |

## Reading the four principal checks

### C1 · Small degrees

The input list in block 04 supplies the pairs `T, G` for the table, with the indicated formula for the third pair when `chi == 1`. Here `chi = 1` selects D = a and `chi = 2` selects D = b. The functions `ranges` and `singles` specify the groups. The function `check` tests both sides of the jump in the cost function and rejects repeated parameter tuples. A separate comprehension constructs the expected set. The argument for d ≥ 8 is in the paper.

The seven columns in the last output line are lower margins in millionths, rounded down. In order they refer to the trace, the budget, the first three cost constraints, the last cost estimate, the variance, the auxiliary inequalities and the minimum over all cost constraints. The expected line is

```text
Minimum gaps (millionths) 2984 23736 42848 55620 630 14091 30023
```

### C2 · Three-vertex reassignment

In block 06, `rows` gives the parameter families and `inputs` gives the endpoints for q = 1/ε. A zero degree field indicates that D varies from a starting degree. For a split interval, `pins` requests both pieces meeting at q = 12/5. The function `par` evaluates both bounds on the difference δ₁ at each chosen value of y or r. In the short rows the scaled count difference w equals 0, 1/4 and 0 for D = 3, 4 and 5, respectively.

The routine `anchors` checks that all three leading principal minors at every starting point exceed 0.06. The routine `direct` uses four values of a cubic determinant to compute its value minus its derivative at 1, with the scale factor in the paper. The routine `calc` clears denominators, then `evaluate` handles the Bernstein coefficients for short rows and the tangent error bounds at each endpoint. The routine `rate` compares coefficients in the shifted degree variable.

The printed pairs give strict lower bounds in units of 1/10000, first at the left endpoint and then at the right endpoint. For a shared table entry, take the smaller bound separately in each column. The large rows have 38 gap numerators, 300 nonzero coefficients and maximum degree 9. The fixed and short rows have 44 and 96 numerical endpoint tests.

### C3 · Rank-one inequality and restricted trace

Block 07 checks both endpoints of each interval and all six vertices of the polygon in the two outer parameters. In the lines labelled `scalar`, the first index is j. The remaining fields give the two e endpoints, the upper bound U and the maximum at each endpoint. Each of the four intervals has its own bounds. The lowered count vector is used only in the full-space rank-one test.

In the `trace` lines, `True` selects 7 ≤ b ≤ 9 and `False` selects b ≥ 10. The test uses the original ranges for the reciprocal counts and the correction for the restricted inverse. For the negative and positive signs, respectively, the strict upper bounds are 0.380 and 0.398 in the first range and 0.361 and 0.389 in the second.

### C4 · Double stars

In block 12 the functions `plus` and `minus` generate the vertices, with `clip` adding intersections along edges that cross the cutting plane. The function `check` evaluates the scalar recurrence and uses `inverse` for the full matrix. It verifies that the original value is positive, is at most the scalar bound and satisfies the relevant strict limit.

| Sign | b | Vertices | Strict upper limit for the scalar calculation |
| --- | --- | --- | --- |
| − | 4 | 36 | 0.860 |
| − | 5 | 44 | 0.897 |
| − | 6 | 52 | 0.978 |
| + | 4 | 24 | 0.985 |
| + | 5 | 40 | 0.983 |
| + | 6 | 60 | 0.873 |

Blocks 13–14 revisit the **same 256 vertices** by another method. The function `slices` reconstructs the cut in difference coordinates. The function `matrix_data` recovers the loads. The routine `compare` tests each matrix against the mean of its group. Whenever the pivot test in `dominates` fails, `moment` evaluates that vertex directly using the derivatives of the pivots. The strict threshold 49/50 applies to this supplementary test of the original matrix quantity. The scalar bounds in the table may be larger.
