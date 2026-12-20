import { configuredProvider } from "./series.mjs";
import { connect, migrate } from "./db.mjs";
import { createApp } from "./api.mjs";
const db = connect(process.env.DATABASE_URL);
await migrate(db);
const server = createApp(db, configuredProvider());
server.listen(3000, process.env.HOST || "127.0.0.1");
for (const signal of ["SIGTERM", "SIGINT"])
  process.once(signal, () => {
    server.close(() => db.destroy());
  });
