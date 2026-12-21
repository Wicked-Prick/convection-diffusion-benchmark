"""Independent checks for six complete cell-centred CSVs. Run python3 -B paired/verify.py OUT."""
import argparse
import csv
from pathlib import Path

import numpy as np
from scipy.sparse import lil_matrix
from scipy.sparse.linalg import splu
from scipy.stats import binom

GRIDS = (8, 16, 64)
DT, STEPS = 0.005, 10
HEADER = ["p", "i", "j", "x", "y", "exact", "numerical", "deepseek"]


def step(n, values):
    j, i = np.indices((n, n))
    exact = 50 * (1 + np.sign(j - i))
    # A backward path reaches the west inlet first if more than i out of
    # i+j+1 equiprobable steps go west. This bypasses the forward sweep.
    discrete = 100 * binom.sf(i, i + j + 1, 0.5)
    if np.any((values < 0) | (values > 100)):
        raise ValueError("Outside the inlet range")
    west = np.column_stack((np.full(n, 100), values[:, :-1]))
    south = np.vstack((np.zeros(n), values[:-1]))
    return exact, discrete, 2 * values - west - south


def transport(n, values):
    h = 1 / n
    mass = h**2 / DT
    matrix = lil_matrix((n*n, n*n))
    matrix.setdiag(mass)
    rhs0 = np.full(n*n, -h**2)
    slope = np.zeros(n*n)
    axis = (np.arange(n) + 0.5) * h
    x, y = np.meshgrid(axis, axis)
    field = (x*x - y*y).ravel()
    exact = (field - STEPS * DT).reshape(n, n)

    # Traverse rows, then columns. Add each internal face flux once, with
    # opposite signs in the two adjacent control volumes. F is positive.
    index = np.arange(n*n).reshape(n, n)
    for lines, sign in ((index, 1), (index.T, -1)):
        for line, s in zip(lines, axis):
            flux = s * h
            a = max(0, 1 - flux / 10)**5
            for p, q in zip(line[:-1], line[1:]):
                matrix[p, p] += a + flux
                matrix[p, q] -= a
                matrix[q, p] -= a + flux
                matrix[q, q] += a

            # Dirichlet inflow at half a cell, g = -sign*s² - t.
            lo, hi = line[0], line[-1]
            b = 2 * max(0, 1 - flux / 20)**5
            matrix[lo, lo] += b
            rhs0[lo] -= (b + flux) * sign * s**2
            slope[lo] -= b + flux
            # Outward derivative 2 on the right and -2 on top.
            matrix[hi, hi] += flux
            rhs0[hi] += 2 * sign * h * (1 - flux / 2)

    matrix = matrix.tocsc()
    factor = splu(matrix)
    for k in range(1, STEPS + 1):
        rhs = mass * field + rhs0 + k * DT * slope
        field = factor.solve(rhs)
    # The CSV contains only the final layer. Use the independently solved
    # penultimate layer in its backward Euler balance.
    residual = matrix @ values.ravel() - rhs
    return exact, field.reshape(n, n), residual


def metrics(delta):
    return f"{np.sqrt(np.mean(delta**2)):.12g}/{np.max(np.abs(delta)):.12g}"


def verify(stream, case, n):
    reader = csv.reader(stream, strict=True)
    if next(reader, None) != HEADER:
        raise ValueError("Unexpected CSV columns")
    rows = list(reader)
    if len(rows) != n*n or any(len(row) != len(HEADER) for row in rows):
        raise ValueError("Incomplete field or unexpected column count")
    for p, row in enumerate(rows):
        j, i = divmod(p, n)
        if tuple(map(int, row[:3])) != (p, i, j) or tuple(map(float, row[3:5])) != (
            (i + 0.5) / n, (j + 0.5) / n
        ):
            raise ValueError(f"Wrong index, order or centre at p={p}")

    def column(k):
        data = np.array([float(row[k]) for row in rows]).reshape(n, n)
        if not np.isfinite(data).all():
            raise ValueError(f"Nonfinite {HEADER[k]}")
        return data

    values = column(6)
    exact, discrete, residual = {"step": step, "transport": transport}[case](n, values)
    if not np.array_equal(column(5), exact):
        raise ValueError(f"{case}-{n}: incorrect analytical values")
    gap = np.max(np.abs(values - discrete))
    balance = np.max(np.abs(residual))
    if not (gap < 1e-12 and balance < 1e-12):
        raise ValueError(f"{case}-{n}: discrepancy={gap}, balance={balance}")
    report = (f"{case}-{n} cells={n*n} discrete_gap={gap:.6g} "
              f"balance_inf={balance:.6g} field_rmse/max={metrics(values - exact)}")
    if any(row[7] for row in rows):
        model = column(7)  # Partial fields must fail, never impute missing values.
        report += (f" model_exact_rmse/max={metrics(model - exact)}"
                   f" model_fvm_rmse/max={metrics(model - values)}")
    print(report)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    folder = parser.parse_args().folder
    for case in ("step", "transport"):
        for n in GRIDS:
            with (folder / f"{case}-{n}.csv").open(encoding="utf-8-sig", newline="") as stream:
                verify(stream, case, n)
    print(f"PASS: {2 * sum(n*n for n in GRIDS)} cells")
