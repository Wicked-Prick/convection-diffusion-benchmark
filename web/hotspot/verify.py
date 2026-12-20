"""Independent check of hotspot-v1; run python hotspot/verify.py OUTPUT_DIR.

Read the frozen problem, never the ADI field. If the study is present, compare
only after computing all independent solutions. No network or model access.
"""
import argparse
import csv
import json
import math
import os
from pathlib import Path

# Avoid nested BLAS parallelism during sparse exponential norm estimation.
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"

import numpy as np
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import expm_multiply


def derivatives(n, order):
    """Nodal derivatives on the interior after eliminating zero Dirichlet ends."""
    if order not in (2, 4):
        raise ValueError("Unsupported spatial order")
    if order == 2:
        d1, d2 = [-0.5, 0, 0.5], [1, -2, 1]
    else:
        d1 = np.array([1, -8, 0, 8, -1]) / 12
        d2 = np.array([-1, 16, -30, 16, -1]) / 12
    for derivative, weights in enumerate((d1, d2), 1):
        radius = order // 2
        mat = diags(weights, range(-radius, radius + 1),
                    shape=(n - 1, n - 1), format="lil", dtype=float)
        if order == 4:
            # The first interior node cannot use a centred five-node stencil.
            # Match derivatives of 1,s,...,s^5 on s=-1,0,1,2,3,4.
            moments = np.vander(np.arange(-1., 5.), increasing=True).T
            rhs = np.zeros(6)
            rhs[derivative] = math.factorial(derivative)
            stencil = np.linalg.solve(moments, rhs)[1:]  # discard boundary
            mat[0, :5] = stencil
            mat[-1, -5:] = (-1) ** derivative * stencil[::-1]
        yield mat.tocsr() * n**derivative


def solve(problem, n, order):
    """Use the product rule and a single unsplit matrix exponential."""
    u, v = problem["velocity"]
    k0, dk = problem["kappa"]
    x = np.arange(1, n) / n
    d1, d2 = derivatives(n, order)
    k = diags(k0 + dk * x)
    identity = eye(n - 1)
    # Flatten with x varying fastest. The dk*d1 term is essential.
    operator = (kron(identity, k @ d2 + (dk - u) * d1, format="csr")
                + kron(d2, k, format="csr")
                - v * kron(d1, identity, format="csr"))
    cx, cy = problem["center"]
    r2 = ((x - cx)**2 + (x[:, None] - cy)**2) / problem["radius"]**2
    initial = np.zeros_like(r2)
    inside = r2 < 1
    initial[inside] = np.exp(1 - 1 / (1 - r2[inside]))
    field = expm_multiply(problem["t"] * operator, initial.ravel()).reshape(r2.shape)
    if not (field.min() >= -1e-12 and field.max() <= 1 and
            0 < field.sum() <= initial.sum() * (1 + 1e-12)):
        raise ValueError("Range or integral check failed")
    xy = n * np.asarray(problem["points"])
    if not np.allclose(xy, xy.round(), atol=1e-12, rtol=0):
        raise ValueError("Expected nodal sampling")
    i, j = xy.round().astype(int).T - 1
    return field[j, i]


def diff(label, a, b):
    if a.shape != b.shape or not (np.isfinite(a).all() and np.isfinite(b).all()):
        raise ValueError(f"{label}: invalid sample")
    error = np.abs(a - b)
    print(f"{label}: RMSE={np.mean(error**2)**0.5:.9g} max={error.max():.9g}")
    return error.max()


def verify(out):
    case = json.loads(Path(__file__).with_name("scenario.json").read_text())
    x, y = np.array(case["points"]).T
    columns = {"x": x, "y": y}
    for order in (2, 4):
        for n in (100, 200):
            columns[f"mol{order}_{n}"] = solve(case, n, order)
    extrap = (4 * columns["mol2_200"] - columns["mol2_100"]) / 3
    columns["richardson2"] = extrap
    fine = columns["mol4_200"]
    coarse_gap = diff("MOL order 2, N=100 vs 200", columns["mol2_100"], columns["mol2_200"])
    fine_gap = diff("MOL order 4, N=100 vs 200", columns["mol4_100"], fine)
    ext_gap = diff("Richardson order 2 vs MOL order 4, N=200", extrap, fine)
    discrepancy = columns["mol2_200"] - fine
    ratio = np.linalg.norm(columns["mol2_100"] - fine) / np.linalg.norm(discrepancy)
    print(f"Order 2 vs MOL4(200), observed log2 RMS ratio={np.log2(ratio):.6f}")
    # Relative consistency checks, not bounds on the error of the PDE solution.
    if max(fine_gap, ext_gap) >= coarse_gap or ratio <= 1:
        raise ValueError("Spatial refinement inconsistent")

    study = out / "convergence.json"
    reference = out / "reference.json"
    if study.exists() or reference.exists():
        rows = json.loads(study.read_text())
        ref = json.loads(reference.read_text())
        if ref["case_id"] != case["case_id"] or ref["points"] != case["points"]:
            raise ValueError("Unexpected study case or coordinates")
        for n in (100, 200):
            row = max((r for r in rows if r["n"] == n), key=lambda r: r["steps"])
            adi = np.asarray(row["values"])
            columns[f"adi_{n}"] = adi
            temporal_gap = diff(f"ADI vs MOL order 2, N={n}, steps={row['steps']}",
                                adi, columns[f"mol2_{n}"])
            if temporal_gap >= coarse_gap:
                raise ValueError("Time integration discrepancy exceeds spatial change")
        columns["reference"] = np.asarray(ref["values"])
        ref_gap = diff(f"Reference N={ref['n']} vs MOL order 4, N=200",
                       columns["reference"], fine)
        if ref_gap >= np.max(np.abs(discrepancy)):
            raise ValueError("Finest ADI grid does not improve on MOL2(200)")

    out.mkdir(parents=True, exist_ok=True)
    with (out / "verification.csv").open("w", newline="") as stream:
        writer = csv.writer(stream)
        writer.writerow(columns)
        writer.writerows(zip(*columns.values(), strict=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    verify(parser.parse_args().output)
