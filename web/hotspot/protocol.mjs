// Only the public problem specification is imported here. No solver/score data
// or user-defined parameters can enter the first message of either arm.
import scenario from "./scenario.json" with { type: "json" };

const { points, velocity, kappa, center, radius, t } = scenario;
const count = points.length;
const name = "read_hotspot_v1";
const model = "deepseek-flash";
const question = [
  "Найди поле phi(x,y,t) на единичном квадрате при t>0.",
  `dphi/dt + ${velocity[0]}*dphi/dx + ${velocity[1]}*dphi/dy = div(kappa(x)*grad(phi)).`,
  `kappa(x)=${kappa[0]}+${kappa[1]}*x. На всех четырёх сторонах phi=0.`,
  `rho=sqrt((x-${center[0]})^2+(y-${center[1]})^2)/${radius}.`,
  "phi(x,y,0)=exp(1-1/(1-rho^2)) при rho<1, иначе 0.",
  `Вычисли phi при t=${t} в следующих точках [x,y].`,
  "points=" + JSON.stringify(points),
  "Верни один JSON-объект с двумя полями values и method_summary.",
  `values — массив из ${count} конечных чисел в порядке points. Сохрани доступную точность, по возможности не менее 8 значащих цифр.`,
  "method_summary — объект с тремя строковыми полями. В approach укажи analytical, discretization или other. В formula_or_scheme укажи формулу или название метода (до 240 символов), в check — одну проверку (до 180 символов).",
  "Только краткое публичное описание в 2–3 предложениях. Без хода рассуждений, кода, разметки и переносов строк.",
].join("\n");

function check(ok) {
  if (!ok) throw Error("Invalid hotspot protocol");
}

export function hotspotRequest(kind) {
  check(kind === "direct" || kind === "assisted");
  const request = {
    model,
    thinking: { type: "disabled" },
    messages: [
      {
        role: "system",
        content: "Реши математическую задачу. Итоговый ответ только в JSON.",
      },
      { role: "user", content: question },
    ],
    max_tokens: 2048,
    response_format: { type: "json_object" },
  };
  if (kind === "direct") return request;

  // https://api-docs.deepseek.com/api/create-chat-completion/ — named
  // tool_choice requires non-thinking mode. No web or second tool allowed.
  delete request.response_format;
  request.max_tokens = 256;
  request.tools = [
    {
      type: "function",
      function: {
        name,
        description:
          "Получить сохранённые значения проверенного численного решателя в порядке points для этой задачи. Используй их в ответе и укажи источник в описании метода.",
        parameters: {
          type: "object",
          properties: {},
          additionalProperties: false,
        },
      },
    },
  ];
  request.tool_choice = { type: "function", function: { name } };
  return request;
}

// JSON.parse alone would silently accept duplicate keys (including escaped keys).
function parse(text, key) {
  check(typeof text === "string" && text.length <= 65536);
  let members = 0;
  let result;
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
    throw Error("Invalid hotspot JSON");
  }
  const structure = text.replace(/"(?:[^"\\]|\\.)*"/gu, "");
  check(members === structure.split(":").length - 1);
  return result;
}

function identifier(s) {
  return typeof s === "string" && /^[A-Za-z0-9_.:-]{1,160}$/u.test(s);
}

function shortText(s, n) {
  return (
    typeof s === "string" &&
    s.length &&
    s.trim() === s &&
    [...s].length <= n &&
    !/[\p{Cc}\p{Cf}\p{Cs}\p{Zl}\p{Zp}\x60]|<\/?[a-z][\w:-]*(?:\s[^<>]*)?\/?>|reasoning_content|sk-[a-z0-9]{16}/iu.test(
      s,
    )
  );
}

export function checkValues(values) {
  check(
    Array.isArray(values) &&
      values.length === count &&
      Array.from(values).every(
        (v) => Number.isFinite(v) && Number.isFinite(v * v),
      ),
  );
}

function result(text, key) {
  const r = parse(text, key);
  checkValues(r?.values);
  check(Object.keys(r).length === 2);
  const m = r.method_summary;
  check(
    m &&
      Object.keys(m).length === 3 &&
      ["analytical", "discretization", "other"].includes(m.approach) &&
      shortText(m.formula_or_scheme, 240) &&
      shortText(m.check, 180),
  );
  return { values: r.values, method_summary: m };
}

// The call metadata is retained even for a malformed model answer. Never copy
// arbitrary provider fields, raw model messages, or private reasoning to audit.
export function readReply(text, call, expectTool, key, mock = false) {
  const r = parse(text, key);
  check(
    r?.model === (mock ? "mock-only" : model) &&
      identifier(r.id) &&
      !Object.hasOwn(r, "error"),
  );
  call.model = r.model;
  call.id = r.id;
  for (const k of ["prompt_tokens", "completion_tokens", "total_tokens"]) {
    const value = r.usage?.[k];
    if (Number.isSafeInteger(value) && value >= 0) call.usage[k] = value;
  }
  check(Array.isArray(r.choices) && r.choices.length === 1);
  const choice = r.choices[0];
  const message = choice?.message;
  check(
    message?.role === "assistant" &&
      !message.server_tool_calls?.length &&
      !message.function_call,
  );
  if (!expectTool) {
    check(
      choice.finish_reason === "stop" &&
        (message.tool_calls == null ||
          (Array.isArray(message.tool_calls) && !message.tool_calls.length)),
    );
    return result(message.content, key);
  }
  check(
    choice.finish_reason === "tool_calls" &&
      Array.isArray(message.tool_calls) &&
      message.tool_calls.length === 1,
  );
  const tool = message.tool_calls[0];
  check(
    tool?.type === "function" &&
      tool.function?.name === name &&
      identifier(tool.id),
  );
  const args = parse(tool.function.arguments, key);
  check(
    args &&
      typeof args === "object" &&
      !Array.isArray(args) &&
      Object.keys(args).length === 0,
  );
  return tool.id;
}

// Fixed lookup only. No model-supplied parameters, code, paths or other tools.
// Rebuild the preceding assistant turn from a validated ID and constants.
export function withToolResult(id, values) {
  check(identifier(id));
  checkValues(values);
  const request = hotspotRequest("direct");
  request.messages.push(
    {
      role: "assistant",
      content: null,
      tool_calls: [
        { id, type: "function", function: { name, arguments: "{}" } },
      ],
    },
    {
      role: "tool",
      tool_call_id: id,
      content: JSON.stringify({ source: "numerical_solver", values }),
    },
  );
  return request;
}

export function scoreHotspot(values, reference) {
  checkValues(values);
  checkValues(reference);
  const errors = values.map((v, i) => Math.abs(v - reference[i]));
  const rmse = Math.hypot(...errors) / Math.sqrt(count);
  check(Number.isFinite(rmse));
  return { rmse, max: Math.max(...errors) };
}
