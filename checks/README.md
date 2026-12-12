# Finite comparisons

Run from the project root with Python 3.11 or later. Only the standard library is used.

```sh
python -I checks/compare.py
```

The check builds upward bounds for the transfer operators with a mesh of 2,048 cells, checks the finite class reduction, and enumerates the tally and rank comparisons. It independently reads the two tables in the manuscript source and compares every tabulated value. Integer upper bounds for the transfer ratio are first calculated with denominator 10²⁴ and then rounded upwards to the printed denominator 10⁹.

For the full numerical output, run `python -I checks/finite.py`. Each comparison uses exact integers or rational arithmetic. Assertions must remain enabled. Neither program establishes the analytic estimates in the manuscript.
