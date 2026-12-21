export function stepRequest(
  n: number,
  kind: "direct" | "assisted",
): {
  model: "deepseek-flash";
  messages: { role: "user"; content: string }[];
  max_tokens: number;
  tools?: { function: { name: string } }[];
};
