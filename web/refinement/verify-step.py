"""Verify the stationary step sweep independently. Usage: python -B refinement/verify-step.py OUT"""
import argparse
import csv
import math
from pathlib import Path

import numpy as np
from scipy.stats import binom


GRIDS = (10, 20, 50, 100, 200, 500, 1000)


def errors(delta):
    return float(np.sqrt(np.mean(delta**2))), float(np.max(np.abs(delta)))


def check_grid(folder, n, row):
    path = folder / f"step-{n}.f64"
    if path.stat().st_size != 8 * n * n:
        raise ValueError(f"{path}: expected {n*n} Float64LE values")
    field = np.fromfile(path, dtype="<f8").reshape(n, n)
    if not np.all((field >= 0) & (field <= 100)):
        raise ValueError(f"N={n}: non-finite or out-of-range temperature")

    # Backtrack equiprobable west/south steps. West is reached first iff
    # at least i+1 of the first i+j+1 steps go west. No recurrence is used.
    j, i = np.ogrid[:n, :n]
    discrete = 100 * binom.sf(i, i + j + 1, 0.5)
    gap = np.abs(field - discrete)
    worst = gap.max()
    if not worst < 1e-11:
        p = int(gap.argmax())
        raise ValueError(f"N={n}, p={p}: binomial discrepancy {gap.flat[p]:.12g}")

    # Compare the independent discrete solution with the continuous jump.
    exact = 50.0 * (1 + np.sign(j - i))
    field_rmse, field_max = errors(discrete - exact)
    k = np.arange(n)
    profile = discrete[n - 1 - k, k]  # X–X runs from (0,1) to (1,0)
    xx_rmse, xx_max = errors(profile - exact[n - 1 - k, k])
    if np.any(np.diff(profile) > 0) or not (profile[0] > 90 and profile[-1] < 10):
        raise ValueError(f"N={n}: X–X does not cross both levels monotonically")
    x = (k + 0.5) / n
    x90, x50, x10 = np.interp([90, 50, 10], profile[::-1], x[::-1])
    if abs(x50 - 0.5) > 1e-13:
        raise ValueError(f"N={n}: misplaced front")
    width = x10 - x90
    metrics = dict(field_rmse=field_rmse, field_max=field_max,
                   xx_rmse=xx_rmse, xx_max=xx_max, width_x=width)
    for name, value in (("x90", x90), ("x50", x50), ("x10", x10),
                        ("width_xx", math.sqrt(2) * width)):
        if name in row:
            metrics[name] = value
    for name, expected in metrics.items():
        reported = float(row[name])
        if not math.isclose(reported, expected, rel_tol=1e-11, abs_tol=1e-13):
            raise ValueError(f"N={n}: {name}={reported}, expected {expected}")
    print(f"N={n:4} max_binomial={worst:.4g} field={field_rmse:.10g}/{field_max:.10g} "
          f"X-X={xx_rmse:.10g}/{xx_max:.10g} x50={x50:.10g} width_x={width:.10g}")
    return worst


def verify(folder):
    with (folder / "summary.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = list(csv.DictReader(stream))
    if sorted(int(row["n"]) for row in rows) != list(GRIDS):
        raise ValueError(f"Expected exactly one summary per grid: {GRIDS}")
    worst = max(check_grid(folder, int(row["n"]), row) for row in rows)
    print(f"PASS: {sum(n*n for n in GRIDS)} cells, max_binomial={worst:.12g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    verify(parser.parse_args().folder)
