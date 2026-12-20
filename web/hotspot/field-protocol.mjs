// Full fields only. Import public conditions, never the numerical solver,
// reference, scores, old sample coordinates or any previous responses.
import scenario from "./scenario.json" with { type: "json" };

const { velocity, kappa, center, radius, t } = scenario;
const model = "deepseek-flash";
const limits = new Map([
  [16, 4096],
  [32, 16384],
  [64, 65536],
]);
const problem = [
  "Найди поле phi(x,y,t) на единичном квадрате при t>0.",
  `dphi/dt + ${velocity[0]}*dphi/dx + ${velocity[1]}*dphi/dy = div(kappa(x)*grad(phi)).`,
  `kappa(x)=${kappa[0]}+${kappa[1]}*x. На всех четырёх сторонах phi=0.`,
  `rho=sqrt((x-${center[0]})^2+(y-${center[1]})^2)/${radius}.`,
  "phi(x,y,0)=exp(1-1/(1-rho^2)) при rho<1, иначе 0.",
].join("\n");

function grid(kind, n) {
  if (!limits.has(n) || (kind !== "direct" && kind !== "assisted"))
    throw RangeError("Invalid field experiment");
  return "solve_hotspot_n" + n;
}

export function fieldRequest(kind, n) {
  const name = grid(kind, n);
  const direct = kind === "direct";
  const domain = [
    problem,
    `Вычисли phi при t=${t} во всех ${n * n} центрах ячеек равномерной сетки N×N при N=${n}.`,
    "Координаты центров x=(i+0.5)/N, y=(j+0.5)/N, 0<=i,j<N. Нумерация с нуля.",
    "Порядок p=j*N+i. Внутри каждой строки i растёт слева направо. Строки идут с юга на север в порядке возрастания j.",
  ];
  const task = direct
    ? [
        'Пример синтаксиса JSON для другой задачи с сеткой 2×2 — {"values":[-21,-22,-23,-24]}.',
        `Здесь нужен один объект JSON с единственным ключом "values". Верни плоский массив из ровно ${n * n} конечных чисел без кавычек. values[p] равно phi в соответствующем центре.`,
        "Дай 6–8 значащих цифр. Запиши все строки подряд, включая нули. Без пропусков, многоточий, кода и комментариев.",
      ]
    : [
        `Один раз вызови функцию ${name} с пустым объектом аргументов {}. Числа и пояснения не выводи.`,
      ];
  const request = {
    model,
    thinking: { type: "disabled" },
    max_tokens: direct ? limits.get(n) : 256,
    messages: [
      {
        role: "system",
        content: direct
          ? "Реши математическую задачу. Итоговый ответ только в JSON."
          : "Для указанной задачи выбери единственный доступный численный решатель.",
      },
      { role: "user", content: [...domain, ...task].join("\n") },
    ],
  };
  if (direct) return { ...request, response_format: { type: "json_object" } };
  // The local solver completes the experiment. There is no continuation
  // message, and its values are never sent to the model.
  return {
    ...request,
    tools: [
      {
        type: "function",
        function: {
          name,
          description: `Получить численное поле в центрах всех ячеек сетки ${n}×${n} для фиксированной задачи. Только чтение.`,
          parameters: {
            type: "object",
            properties: {},
            additionalProperties: false,
          },
        },
      },
    ],
    tool_choice: { type: "function", function: { name } },
  };
}

// Only allowlisted codes can enter the call audit. Do not include error text.
const categories = new Set([
  "provider_json",
  "provider_envelope",
  "choices",
  "message_shape",
  "finish_reason",
  "finish_length",
  "unexpected_tool",
  "tool_count",
  "tool_identity",
  "tool_arguments",
  "answer_json",
  "answer_blank",
  "duplicate_key",
  "answer_keys",
  "values_count",
  "values_type",
]);
class FieldError extends Error {
  constructor(category) {
    super("Invalid field reply");
    this.category = category;
  }
}
export function fieldValidationCategory(error) {
  return error instanceof FieldError && categories.has(error.category)
    ? error.category
    : "validation_other";
}
function check(ok, category) {
  if (!ok) throw new FieldError(category);
}

// A 64×64 decimal array can exceed the 64 KiB used for point samples.
// Count member separators outside strings to detect even escaped duplicates
// that would be silently overwritten by JSON.parse.
function parse(text, key, category) {
  check(
    typeof text === "string" && Buffer.byteLength(text) <= 1024 * 1024,
    category,
  );
  let members = 0,
    result;
  try {
    result = JSON.parse(text, (k, v) => {
      if (v && typeof v === "object" && !Array.isArray(v))
        members += Object.keys(v).length;
      if (
        key &&
        (k.includes(key) || (typeof v === "string" && v.includes(key)))
      )
        throw Error();
      return v;
    });
  } catch {
    throw new FieldError(category);
  }
  const structure = text.replace(/"(?:[^"\\]|\\.)*"/gu, "");
  check(members === structure.split(":").length - 1, "duplicate_key");
  return result;
}

function identifier(s) {
  return typeof s === "string" && /^[A-Za-z0-9_.:-]{1,160}$/u.test(s);
}
function absent(items) {
  return items == null || (Array.isArray(items) && items.length === 0);
}

export function readFieldReply(text, call, kind, n, key, mock = false) {
  const name = grid(kind, n);
  const r = parse(text, key, "provider_json");
  check(
    r?.model === (mock ? "mock-only" : model) &&
      identifier(r.id) &&
      !Object.hasOwn(r, "error"),
    "provider_envelope",
  );
  call.model = r.model;
  call.id = r.id;
  call.usage = {};
  for (const k of ["prompt_tokens", "completion_tokens", "total_tokens"]) {
    const value = r.usage?.[k];
    if (Number.isSafeInteger(value) && value >= 0) call.usage[k] = value;
  }
  check(Array.isArray(r.choices) && r.choices.length === 1, "choices");
  const choice = r.choices[0];
  check(choice?.finish_reason !== "length", "finish_length");
  const message = choice?.message;
  check(message?.role === "assistant", "message_shape");
  check(
    absent(message.server_tool_calls) && message.function_call == null,
    "unexpected_tool",
  );
  if (kind === "direct") {
    check(absent(message.tool_calls), "unexpected_tool");
    check(choice.finish_reason === "stop", "finish_reason");
    const content = message.content;
    if (typeof content === "string")
      check(content.trim().length > 0, "answer_blank");
    const data = parse(content, key, "answer_json");
    check(
      data &&
        typeof data === "object" &&
        !Array.isArray(data) &&
        Object.hasOwn(data, "values"),
      "answer_keys",
    );
    check(Array.isArray(data.values), "values_type");
    check(data.values.length === n * n, "values_count");
    check(data.values.every(Number.isFinite), "values_type");
    // Drop every ancillary field, including provider-supplied scores or IDs.
    return { values: data.values };
  }
  check(choice.finish_reason === "tool_calls", "finish_reason");
  check(
    Array.isArray(message.tool_calls) && message.tool_calls.length === 1,
    "tool_count",
  );
  const tool = message.tool_calls[0];
  check(
    tool?.type === "function" &&
      tool.function?.name === name &&
      identifier(tool.id),
    "tool_identity",
  );
  const args = parse(tool.function.arguments, key, "tool_arguments");
  check(
    args &&
      typeof args === "object" &&
      !Array.isArray(args) &&
      Object.keys(args).length === 0,
    "tool_arguments",
  );
  return { tool_call_id: tool.id };
}
