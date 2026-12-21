import { randomBytes } from "node:crypto";

// A single web process behind one private Codespaces port. The cookie is
// host-only and unreadable to JS. Tokens never enter URLs, the DB or exports.
const cookieName = "__Host-hydro-session";
const lifetime = 900_000;
const ticketLifetime = 60_000;
const baseActions = [
  "/api",
  "/api/origin-check",
  "/api/runs",
  "/api/samples",
  ...[16, 32, 64].flatMap((n) =>
    ["direct", "assisted"].map(
      (kind) => "/api/hotspot/fields-v3/" + n + "/" + kind,
    ),
  ),
];
const fresh = () => randomBytes(32).toString("hex");
const loopback = new Set();
for (const scheme of ["http:", "https:"])
  for (const host of ["localhost", "127.0.0.1", "[::1]"])
    for (const port of ["", ":3000"]) loopback.add(scheme + "//" + host + port);

function sessionId(cookie = "") {
  const parts = cookie
    .split(";")
    .map((part) => part.trim())
    .filter((part) => part.startsWith(cookieName + "="));
  if (parts.length !== 1) return;
  const value = parts[0].slice(cookieName.length + 1);
  if (/^[a-f0-9]{64}$/.test(value)) return value;
}

export function createProtection(
  origin,
  privateTunnel,
  now = Date.now,
  pairedSlots = [],
) {
  const actions = new Set([
    ...baseActions,
    ...pairedSlots.map((id) => "/api/paired/" + id),
  ]);
  const sessions = new Map();
  // Fetch Metadata is set by the browser. Never use Forwarded headers as proof.
  // Loopback is a possible tunnel rewrite, never sufficient to authorize a POST.
  function sameSite(headers) {
    return (
      headers["sec-fetch-site"] === "same-origin" &&
      (headers.origin === origin ||
        (privateTunnel && loopback.has(headers.origin)))
    );
  }
  return {
    sameSite,
    issue(cookie, action) {
      if (!actions.has(action)) return;
      const time = now();
      for (const [id, s] of sessions)
        if (s.expires <= time) sessions.delete(id);
      let session = sessions.get(sessionId(cookie));
      let setCookie;
      if (!session) {
        if (sessions.size >= 256) return;
        const id = fresh();
        session = { expires: time + lifetime, tickets: new Map() };
        sessions.set(id, session);
        setCookie =
          cookieName +
          "=" +
          id +
          "; Path=/; Secure; HttpOnly; SameSite=Strict; Max-Age=" +
          lifetime / 1000;
      }
      const tickets = session.tickets;
      for (const [token, ticket] of tickets)
        if (ticket.expires <= time) tickets.delete(token);
      if (tickets.size >= 16) return;
      const token = fresh();
      tickets.set(token, { action, expires: time + ticketLifetime });
      return { token, setCookie };
    },
    consume(headers, action) {
      const session = sessions.get(sessionId(headers.cookie));
      const time = now();
      if (!session || session.expires <= time) return false;
      const token = headers["x-hydro-csrf"];
      const ticket = session.tickets.get(token);
      if (!ticket || ticket.action !== action || ticket.expires <= time)
        return false;
      // Consume synchronously before reading a body, reserving a slot or awaiting a provider.
      session.tickets.delete(token);
      return true;
    },
  };
}
