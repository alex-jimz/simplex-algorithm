# Simplex Algorithm

This project implements a simplex-based solver for linear programming problems in Python, with a two-phase approach to find a feasible basis and then optimize the objective.

The code corresponds to the project for the **Mathematical Programming** assignment and works on linear programs represented by matrices `A`, `b`, and cost vector `c`.

## Files

- `simplex.py` — implementation of the ASP1/simplex routine and problem loading logic.
- `a.txt` — matrix coefficient data for the constraints (`A`).
- `b.txt` — right-hand side vectors (`b`).
- `c.txt` — objective function coefficients (`c`).
- `P1_PM_simplex.pdf` — assignment statement/report.

## What is implemented

- Problem setup from text files.
- Feasibility checks (`rank(A)` and non-negative `b`).
- Phase I: find a feasible solution.
- Phase II: optimize objective.
- Basic termination outputs:
  - optimal solution status,
  - infeasible/unbounded cases,
  - basis variables and basic solution values,
  - reduced costs and objective value.

## How to use

### Requirements

- Python 3
- NumPy

Install dependency:

```bash
pip install numpy
```

### Run

From the project root:

```bash
python simplex.py
```

### Configure which instance to solve

`simplex.py` currently selects an instance through two integers near the end of the script:

```python
dades = 28
problema = 4
```

- `dades` selects the data block (rows layout in `a.txt`, `b.txt`, `c.txt`).
- `problema` selects the case inside that block (1..4 in the provided files).

After changing these values, re-run:

```bash
python simplex.py
```

## Notes

- The script uses `linecache`, so it expects one problem per row in `a.txt`, `b.txt`, and `c.txt` according to the indexing logic.
- This implementation is tailored to the provided dataset format and is useful for course experimentation and algorithm inspection.
