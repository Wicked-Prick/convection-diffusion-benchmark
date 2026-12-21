// Offline only. The request builder has no input for fields, scores, model
// history, grid coordinates from other experiments or execution settings.
const grids = [10, 20, 50, 100, 200, 500, 1000];
const model = "deepseek-flash";
const reasons = new Set([
  "invalid_plan",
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
  "answer_blank",
  "answer_json",
  "duplicate_key",
  "answer_keys",
  "values_type",
  "values_count",
]);

class StepError extends Error {
  constructor(category) {
    super(category);
    this.category = category;
  }
}
export function stepValidationCategory(error) {
  return error instanceof StepError && reasons.has(error.category)
    ? error.category
    : "validation_other";
}
function check(ok, category) {
  if (!ok) throw new StepError(category);
}
function toolName(n, kind) {
  check(
    grids.includes(n) && (kind === "direct" || kind === "assisted"),
    "invalid_plan",
  );
  return "solve_step_xx_n" + n;
}

export function stepRequest(n, kind) {
  const name = toolName(n, kind);
  const direct = kind === "direct";
  const content = [
    "Найди установившееся скалярное поле phi на единичном квадрате.",
    "Чистая конвекция со скоростью (2,2), без источника и физической диффузии. 2*dphi/dx + 2*dphi/dy = 0.",
    "На входах phi(0,y)=100 при 0<y<=1 и phi(x,0)=0 при 0<x<=1. Верхняя и правая стороны — выходы.",
    "В угловых точках (0,0) и (1,1) принято значение 50.",
    `Для равномерной сетки N×N при N=${n} нужен только полный профиль по сечению X–X из ${n} центров ячеек.`,
    "Координаты x=(i+0.5)/N, y=1-x. Порядок точек по возрастанию i от 0 до N-1, из верхнего левого угла к нижнему правому.",
    direct
      ? `Верни только один объект JSON с единственным ключом "values". Нужен плоский массив ровно из ${n} конечных чисел без кавычек. values[i] соответствует phi(x,y) в указанном центре. Запиши все числа без сокращений, комментариев и разметки.`
      : `Один раз вызови функцию ${name} с пустым объектом аргументов {}. Числа и пояснения не выводи.`,
  ].join("\n");
  const request = {
    model,
    thinking: { type: "disabled" },
    messages: [{ role: "user", content }],
    max_tokens: direct ? Math.max(512, 16 * n) : 256,
  };
  if (direct) return { ...request, response_format: { type: "json_object" } };
  // The single validated function call is terminal. There is no second
  // assistant request and no place to insert a solver result into the prompt.
  return {
    ...request,
    tools: [
      {
        type: "function",
        function: {
          name,
          description: `Получить численный профиль X–X из ${n} значений для заданной задачи. Только чтение.`,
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

// Count member separators outside JSON strings. Comparing with parsed object
// keys also catches duplicate names written using different escape sequences.
function parse(text, category) {
  check(typeof text === "string" && text.length <= 1_048_576, category);
  let members = 0,
    parsed;
  try {
    parsed = JSON.parse(text, (_, v) => {
      if (v && typeof v === "object" && !Array.isArray(v))
        members += Object.keys(v).length;
      return v;
    });
  } catch {
    // A native SyntaxError can include excerpts of the provider response.
    throw new StepError(category);
  }
  const structure = text.replace(/"(?:[^"\\]|\\.)*"/gu, "");
  check(members === structure.split(":").length - 1, "duplicate_key");
  return parsed;
}
function identifier(s) {
  return (
    typeof s === "string" &&
    /^[A-Za-z0-9_.:-]{1,160}$/u.test(s) &&
    !/^sk-/i.test(s)
  );
}
function absent(value) {
  return value == null || (Array.isArray(value) && value.length === 0);
}

export function readStepReply(text, n, kind) {
  const name = toolName(n, kind);
  const r = parse(text, "provider_json");
  check(
    r?.model === model && identifier(r.id) && !Object.hasOwn(r, "error"),
    "provider_envelope",
  );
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
    const data = parse(content, "answer_json");
    check(
      data &&
        typeof data === "object" &&
        !Array.isArray(data) &&
        Object.hasOwn(data, "values"),
      "answer_keys",
    );
    check(Array.isArray(data.values), "values_type");
    if (data.values.length !== n) {
      const error = new StepError("values_count");
      // Keep the observed length, never the rejected array.
      error.observed = data.values.length;
      throw error;
    }
    check(data.values.every(Number.isFinite), "values_type");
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
  const args = parse(tool.function.arguments, "tool_arguments");
  check(
    args &&
      typeof args === "object" &&
      !Array.isArray(args) &&
      Object.keys(args).length === 0,
    "tool_arguments",
  );
  return { tool_call_id: tool.id };
}
