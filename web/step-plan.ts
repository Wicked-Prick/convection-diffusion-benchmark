// Local preview only. No transport, experiment, solver or reference input.
import { STEP, centres } from "./cases.ts";

export function stepPlan(n: number) {
  const axis = centres(n).join(", ");
  return {
    case_id: STEP,
    dry_run: true,
    n,
    request: {
      model: "deepseek-flash",
      response_format: { type: "json_object" },
      messages: [
        {
          role: "user",
          content: [
            "case_id=" + STEP,
            "Найди установившееся скалярное поле phi на единичном квадрате.",
            "Чистая конвекция со скоростью (2,2), без источника и физической диффузии. 2*dphi/dx + 2*dphi/dy = 0.",
            "Входы: phi(0,y)=100 при 0<y<=1, phi(x,0)=0 при 0<x<=1. Верхняя и правая стороны — выходы.",
            "В угловых точках (0,0) и (1,1) принято значение 50.",
            "Вычисли поле во всех сочетаниях координат центров ячеек.",
            "x=[" + axis + "]",
            "y=[" + axis + "]",
            "Верни только JSON-объект с единственным полем values. Нужен массив ровно из " +
              n * n +
              " конечных чисел. values[iy*" +
              n +
              "+ix] соответствует phi(x[ix],y[iy]). Индексы с нуля, x меняется быстрее y.",
          ].join("\n"),
        },
      ],
    },
  };
}
