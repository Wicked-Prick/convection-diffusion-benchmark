import { stepGrids } from "./cases.ts";
import { solveStep } from "./step.ts";
import { solve, errors } from "./solver.ts";

function crossing(
  section: ReturnType<typeof solveStep>["section"],
  level: number,
) {
  const i = section.findIndex((p) => p.numerical <= level);
  if (i < 1) throw RangeError("Level outside profile");
  const a = section[i - 1],
    b = section[i];
  return (
    a.x + ((b.x - a.x) * (level - a.numerical)) / (b.numerical - a.numerical)
  );
}

export function fronts() {
  return stepGrids.map((n) => {
    const { section, max } = solveStep(n);
    const x90 = crossing(section, 90),
      x10 = crossing(section, 10);
    const e = errors(
      section.map((p) => p.numerical),
      section.map((p) => p.exact),
    );
    return {
      n,
      x90,
      x10,
      width_x: x10 - x90,
      width_arc: Math.SQRT2 * (x10 - x90),
      exact_width: 0,
      section_rmse: e.rmse,
      section_max: e.max,
      field_max: max,
    };
  });
}
export function times() {
  return [0.05, 0.1, 0.25].map((t) => {
    const { rmse, max } = solve(8, 0.005, t);
    return { n: 8, dt: 0.005, t, rmse, max };
  });
}
