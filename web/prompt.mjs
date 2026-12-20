// The transport accepts only the number of a planned attempt.
export function timeFor(slot) {
  if (!Number.isInteger(slot) || slot < 1 || slot > 9) throw RangeError("slot");
  return [0.05, 0.1, 0.25][Math.floor((slot - 1) / 3)];
}
export function serializeRequest(slot) {
  const t = timeFor(slot);
  const points = Array.from({ length: 8 }, (_, i) => (i + 0.5) / 8).join(", ");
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
          "Найди безразмерное поле phi(x,y,t) на 0<x<1, 0<y<1, t>0.",
          "dphi/dt + y*dphi/dx + x*dphi/dy = d2phi/dx2 + d2phi/dy2 - 1.",
          "Начальное условие phi(x,y,0)=x*x-y*y.",
          "Граничные условия для любого t>0",
          "phi(0,y,t)=-t-y*y",
          "phi(x,0,t)=x*x-t",
          "dphi/dx(1,y,t)=2",
          "dphi/dy(x,1,t)=-2",
          "Нужны значения при t=" + t + " для всех пар координат.",
          "x=[" + points + "]",
          "y=[" + points + "]",
          "Верни JSON с единственным полем values, массивом ровно из 64 конечных чисел. values[iy*8+ix] соответствует phi(x[ix],y[iy]," +
            t +
            "). Индексы от 0 до 7, x меняется быстрее y. По возможности используй не менее 8 значащих цифр.",
        ].join("\n"),
      },
    ],
  });
}
