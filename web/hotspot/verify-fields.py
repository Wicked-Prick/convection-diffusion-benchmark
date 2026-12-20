"""Check all 16² + 32² + 64² centres by an independent numerical method.

From web/: OPENBLAS_NUM_THREADS=1 python -B hotspot/verify-fields.py OUT
Reads hotspot/output/fields.json when present, after the independent solves.
With --fields FILE the comparison is mandatory. No ADI inputs enter the solves.
"""
import argparse
import csv
import json
from pathlib import Path

from verify import derivatives, solve  # includes single-thread BLAS settings
import numpy as np

HERE = Path(__file__).resolve().parent
SIZES = (16, 32, 64)
MESHES = (128, 256, 384)


def check_boundary(m):
    """Verify the eliminated Dirichlet boundaries, including both end stencils."""
    s = np.arange(1, m) / m
    d1, d2 = derivatives(m, 4)
    # Poisson test: f(x)g(y) vanishes on every side. Quartics are reproduced
    # even at the first/last interior nodes and next to the corners.
    f, g = s**2 - s**4, s - s**3
    lap = np.outer(g, d2 @ f) + np.outer(d2 @ g, f)
    target = np.outer(g, 2 - 12*s**2) + np.outer(-6*s, f)
    err = max(abs(lap - target).max(), abs(d1 @ f - (2*s - 4*s**3)).max())
    if not err < 1e-8:
        raise ValueError(f"Boundary stencil check failed on M={m}, error {err:g}")
    print(f"M={m} Dirichlet polynomial residual {err:.4g}")


def sample_points():
    # x varies fastest, p = j*N + i. Every centre is a node on all three meshes.
    return [[(i + 0.5) / n, (j + 0.5) / n]
            for n in SIZES for j in range(n) for i in range(n)]


def read_adi(path):
    rows = json.loads(path.read_text())
    if len(rows) != len(SIZES) or sorted(r["n"] for r in rows) != list(SIZES):
        raise ValueError("Expected exactly one field per N")
    fields = {}
    for r in rows:
        n = r["n"]
        fields[n] = {}
        for key in ("reference", "numerical"):
            a = np.asarray(r[key])
            if a.shape != (n*n,) or a.dtype.kind not in "fiu" or not np.isfinite(a).all():
                raise ValueError(f"Invalid {key} for N={n}")
            fields[n][key] = a
    return fields


def compare(out, points, mol, fields_path):
    fields = read_adi(fields_path) if fields_path else {}
    data, summary = [], []
    first = 0
    for n in SIZES:
        sl = slice(first, first + n*n)
        first += n*n
        a, b, c = (mol[m][sl] for m in MESHES)
        # The ratio here is 3/2, not 2. This is an asymptotic comparison,
        # not an analytic solution or a certified continuum error bound.
        rich = c + (c - b) / ((384 / 256)**4 - 1)
        coarse_rich = b + (b - a) / 15
        columns = {
            "mol4_128": a, "mol4_256": b, "mol4_384": c,
            "mol4_rich_128_256": coarse_rich, "mol4_rich_256_384": rich,
        }
        if fields:
            columns.update(fields[n])
        for p, (x, y) in enumerate(points[sl]):
            data.append([n, p, p % n, p // n, x, y, *(v[p] for v in columns.values())])

        def measure(label, left, right):
            delta = abs(left - right)
            rms, peak = np.linalg.norm(delta) / n, delta.max()
            if not np.isfinite(rms):
                raise ValueError(f"Invalid comparison for N={n}")
            summary.append([n, label, rms, peak, int(delta.argmax())])
            print(f"N={n:2} {label}: RMSE={rms:.9g} max={peak:.9g}")
            return np.array([rms, peak])

        coarse = measure("MOL4_128-256", a, b)
        fine = measure("MOL4_256-384", b, c)
        measure("MOL4_Richardson_change", rich, coarse_rich)
        if not np.all(fine < coarse):
            raise ValueError("MOL4 refinement inconsistent")
        if fields:
            ref = columns["reference"]
            raw = measure("reference-MOL4_384", ref, c)
            cross = measure("reference-MOL4_Richardson", ref, rich)
            baseline = measure("numerical-reference", columns["numerical"], ref)
            if not (np.all(raw < fine) and np.all(cross < baseline)):
                raise ValueError(f"Reference not resolved relative to benchmark on N={n}")

    out.mkdir(parents=True, exist_ok=True)
    for name, header, rows in [
        ("verified-centres.csv", ["n", "p", "i", "j", "x", "y", *columns], data),
        ("field-checks.csv", ["n", "comparison", "rmse", "max_abs", "p_max"], summary),
    ]:
        with (out / name).open("w", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(header)
            writer.writerows(rows)


def verify_fields(out, fields_path):
    problem = json.loads((HERE / "scenario.json").read_text())
    problem["points"] = points = sample_points()
    mol = {}
    for m in MESHES:
        check_boundary(m)
        mol[m] = solve(problem, m, 4)
    default = HERE / "output" / "fields.json"
    if fields_path is None and default.exists():
        fields_path = default
    if fields_path is None:
        print("Independent convergence only. No ADI file found.")
    compare(out, points, mol, fields_path)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--fields", type=Path)
    args = parser.parse_args()
    verify_fields(args.output, args.fields)
