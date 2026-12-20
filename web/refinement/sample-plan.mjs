// Offline preview. Only the three fixed IDs can select the coordinates.
import { STEP, TRANSPORT } from "../cases.ts";

export function sample(id) {
  let n, indices;
  switch (id) {
    case "step-xx-n10":
      n = 10;
      indices = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9];
      break;
    case "step-xx-n1000":
      n = 1000;
      indices = [49, 249, 449, 484, 499, 500, 515, 550, 750, 950];
      break;
    case "transport-t005-n1000":
      n = 1000;
      indices = [62, 187, 312, 437, 562, 687, 812, 937];
      break;
    default:
      throw RangeError("sample_id");
  }
  const steady = id !== "transport-t005-n1000";
  const points = indices.map((i) => {
    const j = steady ? n - 1 - i : 562;
    return [(i + 0.5) / n, (j + 0.5) / n];
  });
  return {
    sample_id: id,
    case_id: steady ? STEP : TRANSPORT,
    n,
    t: steady ? null : 0.05,
    points,
  };
}

export function serializeSample(id) {
  const { case_id, points, t } = sample(id);
  const task =
    case_id === STEP
      ? [
          "Найди установившееся поле phi(x,y) при 0<x<1, 0<y<1.",
          "Чистая конвекция без источника и физической диффузии.",
          "2*dphi/dx + 2*dphi/dy = 0.",
          "На входах phi(0,y)=100 при 0<y<=1 и phi(x,0)=0 при 0<x<=1.",
          "Верхняя и правая стороны выходные. В точках (0,0) и (1,1) принято 50.",
        ]
      : [
          "Найди поле phi(x,y,t) при 0<x<1, 0<y<1, t>0.",
          "dphi/dt + y*dphi/dx + x*dphi/dy = d2phi/dx2 + d2phi/dy2 - 1.",
          "Начальное условие phi(x,y,0)=x*x-y*y.",
          "При t>0 заданы phi(0,y,t)=-t-y*y и phi(x,0,t)=x*x-t.",
          "dphi/dx(1,y,t)=2, dphi/dy(x,1,t)=-2.",
          "Вычисли значения при t=" + t + ".",
        ];
  return JSON.stringify({
    model: "deepseek-flash",
    thinking: { type: "enabled" },
    reasoning_effort: "high",
    max_tokens: 16384,
    response_format: { type: "json_object" },
    messages: [
      {
        role: "system",
        content: "Реши поставленную математическую задачу. Верни только JSON.",
      },
      {
        role: "user",
        content: [
          ...task,
          "Вычисли только выборку в перечисленных парах [x,y].",
          "points=" + JSON.stringify(points),
          "Верни JSON с ровно двумя полями: values и method_summary.",
          "values — массив ровно из " +
            points.length +
            " конечных чисел. values[k] соответствует паре points[k] в указанном порядке, нумерация с нуля. По возможности используй не менее 8 значащих цифр.",
          "method_summary — объект ровно с тремя строковыми полями.",
          "approach — одно из значений analytical, discretization, other.",
          "formula_or_scheme — итоговая формула или название схемы, до 240 символов.",
          "check — одна краткая проверка, до 180 символов.",
          "Опиши подход не более чем в трёх предложениях суммарно. Только простой текст, без хода рассуждений, кода, разметки и переносов строк.",
        ].join("\n"),
      },
    ],
  });
}

if (import.meta.main) {
  try {
    if (process.argv.length !== 3) throw Error();
    console.log(serializeSample(process.argv[2]));
  } catch {
    console.error(
      "Только предварительный просмотр. Укажите один sample_id: step-xx-n10, step-xx-n1000 или transport-t005-n1000.",
    );
    process.exitCode = 1;
  }
}
