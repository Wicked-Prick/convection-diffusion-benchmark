export function errors(a: number[], b: number[]) {
  const d = a.map((v, i) => Math.abs(v - b[i]));
  return {
    rmse: Math.sqrt(d.reduce((s, x) => s + x * x, 0) / d.length),
    max: Math.max(...d),
  };
}

export function stepResult(n: number, field: number[]) {
  const axis = Array.from({ length: n }, (_, i) => (i + 0.5) / n);
  const exact = axis.flatMap((y) =>
    axis.map((x) => (y > x ? 100 : y < x ? 0 : 50)),
  );
  // X–X runs from (0,1) to (1,0), perpendicular to the discontinuity.
  const section = axis.map((x, i) => {
    const j = n - 1 - i;
    const p = j * n + i;
    return { x, y: axis[j], numerical: field[p], exact: exact[p] };
  });
  return {
    n,
    t: null,
    dt: null,
    field,
    exact,
    section,
    ...errors(field, exact),
  };
}
