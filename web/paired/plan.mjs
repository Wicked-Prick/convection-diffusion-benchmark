// No imports from the solver, scoring, archives or environment.
export const sizes = Object.freeze([8, 16, 64]);
export const ids = Object.freeze(
  ["step", "transport"].flatMap((task) => sizes.map((n) => task + "-" + n)),
);
export const slots = Object.freeze(ids.filter((id) => id !== "transport-8"));
export const inputReserve = 2048;
const caps = Object.freeze({
  "step-8": 2048,
  "step-16": 4096,
  "step-64": 32768,
  "transport-8": 2048,
  "transport-16": 6144,
  "transport-64": 65536,
});
export const version = "paired-v1";
export function plan(id) {
  if (!ids.includes(id)) throw RangeError("Unknown grid");
  const [task, size] = id.split("-"),
    n = Number(size);
  const condition =
    task === "step"
      ? "Steady pure advection in the unit square, no source or diffusion. 2*phi_x+2*phi_y=0. Inflow phi(0,y)=100 for y>0 and phi(x,0)=0 for x>0. Top and right are outflow. At the corners (0,0) and (1,1) prescribe 50."
      : "In the unit square for t>0 solve phi_t+y*phi_x+x*phi_y=phi_xx+phi_yy-1. Initial phi(x,y,0)=x*x-y*y. For t>0: phi(0,y,t)=-t-y*y, phi(x,0,t)=x*x-t, phi_x(1,y,t)=2, phi_y(x,1,t)=-2. Evaluate at t=0.05.";
  const content = [
    condition,
    "Use N=" +
      n +
      " cell centres on each axis: x=(i+0.5)/N, y=(j+0.5)/N. Both indices start at 0 and end at " +
      (n - 1) +
      ".",
    "Return ONLY " +
      n +
      " plain text lines, one per row j in increasing order. Start each line with its decimal row index j then a colon, followed by exactly " +
      n +
      " finite decimal numbers separated by spaces, in increasing i order. Use a decimal point if needed, up to 12 digits after it. Use integers for integer values. No exponents, commas, tables, code fences, explanations, formulas, repetitions shorthand, or ellipses. Write all " +
      n * n +
      " values.",
  ].join("\n");
  const request = {
    model: "deepseek-flash",
    thinking: { type: "disabled" },
    max_tokens: caps[id],
    messages: [{ role: "user", content }],
  };
  if (
    JSON.stringify(request).length > 1400 ||
    /[^\x20-\x7e]/.test(JSON.stringify(request))
  )
    throw Error("prompt budget");
  return { id, task, n, request, archived: !slots.includes(id) };
}
