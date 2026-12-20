import test from "node:test";
import assert from "node:assert/strict";
import { sample } from "./sample-plan.mjs";
import { checkDescription } from "./method-check.mjs";

const step = sample("step-xx-n10"),
  fine = sample("step-xx-n1000");
const smooth = sample("transport-t005-n1000");
const summary = (formula_or_scheme, approach = "analytical") => ({
  approach,
  formula_or_scheme,
  check: "MODEL_TEXT",
});

function example(plan) {
  return {
    points: plan.points.map(([x, y]) => {
      const exact =
        plan.t === null ? (y > x ? 100 : 0) : x * x - y * y - plan.t;
      return {
        x,
        y,
        exact,
        value: exact,
        fvm: exact > 0 ? exact - 1 : exact + 1,
      };
    }),
  };
}

test("recognise the full smooth solution separately from the time slice", () => {
  const data = example(smooth);
  for (const f of ["φ(x,y,t) = x² − y² − t", "x*x-y*y-t", "phi=x^2-y^2-t"]) {
    const text = checkDescription(smooth, summary(f), data);
    assert.match(text, /начальным и граничным/);
    assert.match(text, /совпали с точным решением/);
    assert.doesNotMatch(text, /MODEL_TEXT/);
  }
  assert.match(
    checkDescription(smooth, summary("φ(x,y,0.05)=x²-y²-0.05"), data),
    /Временная зависимость не проверена/,
  );
  data.points[0].value += 1;
  assert.match(
    checkDescription(smooth, summary("φ=x²-y²-t"), data),
    /расхождение с точным решением на выборке — 1,000/,
  );
});

test("recognise both step grids, never claim a check at the jump", () => {
  for (const plan of [step, fine]) {
    for (const f of [
      "φ(x,y)=100 при y>x, 0 при y<x, 50 при y=x",
      "0, если x>y; 100, если x<y",
      "phi=100 if y>x, 0 if y<x",
      "50*(1+sgn(y-x))",
    ]) {
      const text = checkDescription(plan, summary(f), example(plan));
      assert.match(text, /На самом разрыве точек нет/);
      assert.match(text, /совпали с точным решением/);
    }
  }
});

test("compare only with the requested numerical profile for known discretizations", () => {
  for (const [plan, name] of [
    [step, "upwind"],
    [smooth, "Степенная схема Патанкара"],
  ]) {
    const s = summary(name, "discretization"),
      data = example(plan);
    const mismatch = checkDescription(plan, s, data);
    assert.match(mismatch, /расхождение с МКО/);
    assert.match(mismatch, /нельзя установить/);
    for (const p of data.points) p.value = p.fvm;
    assert.match(checkDescription(plan, s, data), /совпали с МКО/);
  }
});

test("no partial matches, free-text execution, wrong branch or method inference", () => {
  for (const [plan, s] of [
    [step, summary("100 при x>y, 0 при x<y")],
    [step, summary("100 при y>x, 0 при y<x, 0 при y=x")],
    [step, summary("100 при y>x, 0 при y<x, 50 при y=x, 0 при y<x")],
    [step, summary("50*(1+sgn(x-y))")],
    [step, summary("phi=x^2-y^2-t")],
    [smooth, summary("phi=x^2-y^2-t+1")],
    [smooth, summary("phi(x,y,t)=x^2-y^2-0.05")],
    [smooth, summary("x²-y²-t", "other")],
    [smooth, summary("upwind", "discretization")],
    [smooth, summary("x²-y²-t; throw Error('MODEL_TEXT')")],
    [smooth, summary("x²-y²-t\nMODEL_TEXT")],
    [smooth, summary(null)],
  ]) {
    const text = checkDescription(plan, s, example(plan));
    assert.match(text, /проверены только значения/);
    assert.doesNotMatch(text, /MODEL_TEXT/);
  }
});

test("inconsistent rows do not yield a positive result", () => {
  const s = summary("100 (y>x), 0 (y<x)");
  for (const data of [example(fine), { points: [] }, null])
    assert.match(checkDescription(step, s, data), /Не удалось сверить/);
  for (const patch of [{ value: NaN }, { fvm: Infinity }, { exact: 0 }]) {
    const data = example(step);
    Object.assign(data.points[0], patch);
    assert.match(checkDescription(step, s, data), /Не удалось сверить/);
  }
});
