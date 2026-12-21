export const ids: readonly string[],
  slots: readonly string[],
  sizes: readonly number[];
export const version: string, inputReserve: number;
export function plan(id: string): {
  id: string;
  task: string;
  n: number;
  request: { max_tokens: number; model: string };
  archived: boolean;
};
