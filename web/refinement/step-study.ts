// Reproduce the archived browser/CLI timing procedure.
import { sweepStep } from "../step.ts";
import { timeStep } from "./step-metrics.ts";
export * from "./step-metrics.ts";
export const measureStep = (n: number) => timeStep(n, sweepStep);
