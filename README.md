# Almost regularity of graphs with minimum adjacency spectral radius

[Read the computations with saved output](verification.ipynb) or [download the source files](https://github.com/shanhaiying/hong-almost-regularity/archive/refs/heads/main.zip).

The paper reduces the inequalities below to finite tests. The scripts use exact arithmetic. The counts refer to different mathematical objects and should not be added together.

| Paper | What is checked | Files in checks/ |
|---|---|---|
| Section 5 | Auxiliary inequalities for rounding neighbor counts | rounding.py |
| C1 · Proposition 6.2 | Bounds used to choose a distant vertex | c1.py |
| C2 · Proposition 6.4 and Lemma 6.5 | Polynomial inequalities for three-vertex exchanges at 74 and 10 parameter tuples, respectively | c2_aux.py, c2.py |
| C3 · Proposition 7.1 | Positivity and trace bounds for 19 matrices | c3_aux.py, c3.py |
| C4 · Lemma 7.2 and Proposition 7.3 | Distant-root bounds and the two tree constructions, including 72 and 74 retained matrices for the two signs | c4_aux.py, c4.py |

## Run the notebooks

[English](verification.ipynb) · [中文说明](verification-zh.ipynb)

Both versions contain the same 25 executable cells with saved output. Open a notebook in Jupyter and run all cells in order. The main calculations, the second reconstruction of all 84 C2 inputs and the direct test of the 30 omitted C4 matrices run without companion files. For the final optional audit, keep the repository directories next to the notebook. This audit runs the 15 checks in recheck.py.

The notebook outputs were computed with Python 3.12.16 and SymPy 1.13.1. The self-contained cells were also run with Python 3.11.7. The command-line scripts used for the paper are unchanged.

## Reproduce the computations

Extract the archive and open a terminal in the folder containing this README. We used Python 3.11 and SymPy 1.13.1. Keep assertions enabled. Do not use -O, -OO or PYTHONOPTIMIZE.

    python -m pip install -r requirements.txt
    python -B checks/verify.py

The driver checks the hashes of the eight scripts and runs them in sequence. A successful run ends with “All exact checks passed.”

## Additional checks

    python -B recheck.py
    python -B supplement/endpoint_rebuild.py .

The first command runs cross-checks from independent/, including expanded determinants and coefficient comparisons. The second reconstructs the 84 input tuples for C2, compares them with the original list with multiplicities, and checks the Bernstein signs. Both commands stop on failure. These computations check the finite inequalities. The reductions to the stated domains are proved in the paper.
