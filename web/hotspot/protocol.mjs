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
  'Пример формата JSON с условными числами — {"values":[-21,-22,-23,-24,-25,-26,-27,-28,-29,-30,-31,-32,-33,-34,-35,-36]}.',
  `Для данной задачи верни один объект JSON с единственным ключом "values". Его значение — массив из ровно ${count} конечных чисел без кавычек в порядке points.`,
  "Сохрани по возможности не менее 8 значащих цифр. Только JSON без комментариев, описания метода и разметки.",
].join("\n");

// Only constant categories may cross into persistent audit. Neither an error
// message nor an object supplied by the provider is a source of category names.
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

class ValidationError extends Error {
  constructor(category) {
    super("Invalid hotspot protocol");
    this.category = category;
  }
}

export function validationCategory(error) {
  return error instanceof ValidationError && categories.has(error.category)
    ? error.category
    : "validation_other";
}

function check(ok, category) {
  if (!ok) throw new ValidationError(category);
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
          "Получить сохранённые значения проверенного численного решателя в порядке points для этой задачи. Передай их в массиве values без изменения порядка и округления.",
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
function parse(text, key, category) {
  check(typeof text === "string" && text.length <= 65536, category);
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
    throw new ValidationError(category);
  }
  const structure = text.replace(/"(?:[^"\\]|\\.)*"/gu, "");
  check(members === structure.split(":").length - 1, "duplicate_key");
  return result;
}

function identifier(s) {
  return typeof s === "string" && /^[A-Za-z0-9_.:-]{1,160}$/u.test(s);
}

export function checkValues(values) {
  check(Array.isArray(values), "values_type");
  check(values.length === count, "values_count");
  check(Array.from(values).every(Number.isFinite), "values_type");
}

function result(text, key) {
  if (typeof text === "string") check(text.trim().length > 0, "answer_blank");
  const r = parse(text, key, "answer_json");
  check(
    r &&
      typeof r === "object" &&
      !Array.isArray(r) &&
      Object.hasOwn(r, "values"),
    "answer_keys",
  );
  checkValues(r.values);
  // Ignore ancillary fields. Never copy a provider-supplied description, ID,
  // reference, or score into the result.
  return { values: r.values };
}

// The call metadata is retained even for a malformed model answer. Never copy
// arbitrary provider fields, raw model messages, or private reasoning to audit.
export function readReply(text, call, expectTool, key, mock = false) {
  const r = parse(text, key, "provider_json");
  check(
    r?.model === (mock ? "mock-only" : model) &&
      identifier(r.id) &&
      !Object.hasOwn(r, "error"),
    "provider_envelope",
  );
  call.model = r.model;
  call.id = r.id;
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
    !message.server_tool_calls?.length && !message.function_call,
    "unexpected_tool",
  );
  if (!expectTool) {
    check(
      message.tool_calls == null ||
        (Array.isArray(message.tool_calls) && !message.tool_calls.length),
      "unexpected_tool",
    );
    check(choice.finish_reason === "stop", "finish_reason");
    return result(message.content, key);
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
  // Even the unscaled norm can overflow before division by sqrt(count).
  const max = Math.max(...errors);
  check(Number.isFinite(max));
  if (max === 0) return { rmse: 0, max };
  const scaled = errors.map((e) => e / max);
  return { rmse: max * (Math.hypot(...scaled) / Math.sqrt(count)), max };
}
