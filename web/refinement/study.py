"""Offline three-grid comparison. No prompt, model data or network access."""
import argparse
import csv
import json
import math
import platform
import subprocess
from pathlib import Path
from time import perf_counter

import numpy as np
import scipy
from scipy.fft import dstn
from scipy.special import betainc

STEP = 'pure_convection_step'
SMOOTH = 'convection_diffusion'
DT = 0.005
STEPS = 10
TOL = 4e-15   # Absolute, on integrated balances, before division by cell area.
MAX_ITER = 32
HERE = Path(__file__).resolve().parent


def metrics(a, b):
    diff = a - b
    return float(np.sqrt(np.mean(diff * diff))), float(np.max(np.abs(diff)))


def axis(n):
    return (np.arange(n) + 0.5) / n


def section_crossing(x, values, level):
    k, = np.flatnonzero((values[:-1] >= level) & (values[1:] < level))
    ratio = (values[k] - level) / (values[k] - values[k + 1])
    return float(x[k] + (x[k + 1] - x[k]) * ratio)


def step_case(n):
    start = perf_counter()
    x = axis(n)
    u = np.empty((n, n))
    for j in range(n):
        west = 100.0
        for i in range(n):
            south = u[j - 1, i] if j else 0.0
            west = u[j, i] = (west + south) / 2
    seconds = perf_counter() - start
    # Integrated residual 2h * (2u - west - south).
    west = np.pad(u[:, :-1], ((0, 0), (1, 0)), constant_values=100)
    south = np.pad(u[:-1], ((1, 0), (0, 0)))
    res = float(np.max(np.abs((2 / n) * (2 * u - west - south))))
    j, i = np.ogrid[1:n+1, 1:n+1]
    independent = 100 * betainc(i, j, 0.5)
    check = metrics(u, independent)[1]
    if not (np.min(u) >= 0 and np.max(u) <= 100 and
            np.max(np.abs(u + u.T - 100)) < 1e-11 and check < 1e-10 and res < 1e-12):
        raise ArithmeticError('steady sweep failed independent checks')
    exact = np.where(j > i, 100., np.where(j == i, 50., 0.))
    profile, ref = u[::-1].diagonal(), exact[::-1].diagonal()
    if not np.all(np.diff(profile) <= 0):
        raise ArithmeticError('profile must decrease')
    x90, x50, x10 = (section_crossing(x, profile, q) for q in (90, 50, 10))
    if abs(x50 - 0.5) > 1e-13:
        raise ArithmeticError('incorrect X-X front position')
    rmse, max_abs = metrics(u, exact)
    rms_xx, max_xx = metrics(profile, ref)
    stats = dict(case_id=STEP, n=n, h=1/n, cells=n*n, t=None, dt=None,
                 steps=None, rmse=rmse, max_abs=max_abs,
                 section_rmse=rms_xx, section_max_abs=max_xx,
                 x90=x90, x50=x50, x10=x10, width_x=x10-x90,
                 width_xx=math.sqrt(2)*(x10-x90), residual_inf=res,
                 binomial_max_abs=check, seconds=seconds)
    return stats, u, zip(x, x[::-1], ref, profile)


def transport(n, workers):
    start = perf_counter()
    h = 1 / n
    mass = h*h / DT
    x = axis(n)
    square = x*x
    u = square[None, :] - square[:, None]
    flux = h*x
    down = np.maximum(0, 1 - flux / 10)**5
    up = down + flux
    inlet = 2*np.maximum(0, 1 - flux / 20)**5 + flux
    outlet = 2*h*(1 - flux/2)
    eig = 4*np.sin(np.pi*(np.arange(n)+0.5)/(2*n))**2
    inv = 1 / (mass + eig[:, None] + eig[None, :])

    def defect(v, previous, t):
        # b - A v in differences. Opposite F cancel in each row.
        r = mass*(previous - v) - h*h
        for z, a, sign in ((v, r, 1), (v.T, r.T, -1)):
            diff = z[:, 1:] - z[:, :-1]
            a[:, :-1] += down[:, None]*diff
            a[:, 1:] -= up[:, None]*diff
            a[:, 0] += inlet*(-sign*square - t - z[:, 0])
            a[:, -1] += sign*outlet
        return r

    def precondition(r):
        # P = M I - h² Δ_h, odd ghost at zero and even ghost at one.
        # The type-IV sine transform is orthonormal and self-inverse.
        def transform(v):
            return dstn(v, type=4, norm='ortho', workers=workers, overwrite_x=True)
        z = transform(r)
        z *= inv
        return transform(z)

    history = []
    solve_seconds = perf_counter() - start
    for k in range(1, STEPS + 1):
        t = DT*k
        previous = u
        u = previous.copy()
        start = perf_counter()
        for iterations in range(MAX_ITER + 1):
            r = defect(u, previous, t)
            norm = float(np.max(np.abs(r)))
            if norm <= TOL:
                break
            if iterations == MAX_ITER or not math.isfinite(norm):
                raise ArithmeticError(f'N={n} step={k} residual={norm:g}')
            u += precondition(r)
        solve_seconds += perf_counter() - start
        # Reassemble Ax-b with an independent ordering and extended precision.
        absolute, relative = audit(u, previous, k)
        if not (absolute <= TOL and relative < 1e-13):
            raise ArithmeticError(f'Balance check failed at {n}, {k}: {absolute:g}')
        history.append(dict(n=n, step=k, t=t, iterations=iterations,
                            residual_inf=absolute, relative_inf=relative,
                            solver_residual_inf=norm))
    exact = square[None, :] - square[:, None] - t
    j = (9*n) // 16
    if x[j] != (0.565 if n == 100 else 0.5625):
        raise ValueError('the chosen profile must pass through cell centres')
    rmse, max_abs = metrics(u, exact)
    line_rmse, line_max = metrics(u[j], exact[j])
    stats = dict(case_id=SMOOTH, n=n, h=h, cells=n*n, t=t, dt=DT,
                 steps=STEPS, rmse=rmse, max_abs=max_abs,
                 section_rmse=line_rmse, section_max_abs=line_max,
                 residual_inf=max(row['residual_inf'] for row in history),
                 relative_inf=max(row['relative_inf'] for row in history),
                 seconds=solve_seconds)
    return stats, u, zip(x, np.full(n, x[j]), exact[j], u[j]), history


def audit(u, previous, k):
    """Recompute the integrated residual using the original signed face fluxes."""
    n = u.shape[0]
    real = np.longdouble
    h = real(1)/n
    dt = real('0.005')
    mass = h*h/dt
    v = u.astype(real)
    b = previous.astype(real)*mass - h*h
    lhs = v*mass
    x = (np.arange(n, dtype=real)+real('0.5'))*h
    for z, az, rhs, sign in ((v, lhs, b, 1), (v.T, lhs.T, b.T, -1)):
        for side in (-1, 1):
            f = side*h*x
            inside = slice(None, -1) if side == 1 else slice(1, None)
            nbr = slice(1, None) if side == 1 else slice(None, -1)
            coeff = np.maximum(0, 1 - abs(f)/10)**5 + np.maximum(-f, 0)
            az[:, inside] += ((coeff + f)[:, None]*z[:, inside]
                              - coeff[:, None]*z[:, nbr])
            if side == -1:
                coeff = 2*np.maximum(0, 1 - abs(f)/20)**5 - f
                az[:, 0] += (coeff + f)*z[:, 0]
                rhs[:, 0] += coeff*(-sign*x*x - dt*k)
            else:
                az[:, -1] += f*z[:, -1]
                rhs[:, -1] += h*(1 - f/2)*(2*sign)
    err = np.max(abs(lhs - b))
    return float(err), float(err / np.max(abs(b)))


def write_csv(path, records):
    with path.open('w', newline='', encoding='utf-8') as out:
        writer = csv.DictWriter(out, fieldnames=list(dict.fromkeys(
            key for record in records for key in record)))
        writer.writeheader()
        writer.writerows(records)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', type=Path)
    parser.add_argument('--fields', action='store_true',
                        help='also save numerical fields as NumPy arrays (one per grid)')
    parser.add_argument('--workers', type=int, default=2, choices=range(1, 5))
    args = parser.parse_args()
    dest = args.directory
    dest.mkdir(exist_ok=True, parents=True)
    # Invoke only the small CPU solvers. No server and no API clients.
    app = json.loads(subprocess.check_output(
        ['node', '--input-type=module', '-e',
         """import {solveStep} from './step.ts'; import {solve} from './solver.ts';
         console.log(JSON.stringify([solveStep(10).field,solve(8,.005,.05).field]))"""],
        cwd=HERE.parent))
    rows, profiles, history = [], [], []
    app100 = json.loads(subprocess.check_output(
        ['node','--input-type=module','-e',
         "import {solveStep} from './step.ts'; console.log(JSON.stringify(solveStep(100).field))"],
        cwd=HERE.parent))
    start = perf_counter()
    for case, n, ref in ((STEP,10,app[0]), (SMOOTH,8,app[1]),
                         (STEP,100,app100), (SMOOTH,100,None),
                         (STEP,1000,None), (SMOOTH,1000,None)):
        if case == STEP:
            record, field, profile = step_case(n)
        else:
            record, field, profile, checks = transport(n, args.workers)
            history.extend(checks)
        if ref is not None:
            delta = metrics(field.ravel(), np.array(ref))[1]
            if not delta < 2e-13:
                raise ArithmeticError(f'web regression at N={n}: {delta:g}')
            record['web_max_abs'] = delta
        profiles.extend(dict(case_id=case, n=n, x=x, y=y, exact=exact, fvm=value)
                        for x, y, exact, value in profile)
        if case == SMOOTH:
            record['section_y'] = 0.565 if n == 100 else 0.5625
        if args.fields:
            np.save(dest/f'{case}-{n}.npy', field, allow_pickle=False)
        rows.append(record)
        print(json.dumps(record, allow_nan=False), flush=True)
    elapsed = perf_counter()-start
    rows.sort(key=lambda row: (row['case_id'] == SMOOTH, row['n']))
    write_csv(dest/'metrics.csv', rows)
    write_csv(dest/'profiles.csv', profiles)
    write_csv(dest/'residuals.csv', history)
    info = dict(python=platform.python_version(), numpy=np.__version__,
                scipy=scipy.__version__, workers=args.workers,
                longdouble_bits=int(np.finfo(np.longdouble).nmant)+1,
                elapsed_including_audit_s=elapsed, absolute_tol=TOL,
                max_iterations=MAX_ITER)
    (dest/'runtime.json').write_text(json.dumps(info, indent=2)+'\n', encoding='utf-8')
    print(info)


if __name__ == '__main__':
    main()
