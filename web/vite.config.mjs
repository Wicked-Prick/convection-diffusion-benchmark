import { viteSingleFile } from "vite-plugin-singlefile";
export default ({ mode }) => ({
  build: mode === "demo" ? { modulePreload: false } : {},
  plugins: [
    viteSingleFile(),
    mode === "demo" && {
      name: "offline-demo",
      transformIndexHtml(html) {
        return html.replace(
          '<meta charset="utf-8" />',
          `<meta charset="utf-8" /><meta http-equiv="Content-Security-Policy" content="connect-src 'none'; object-src 'none'; base-uri 'none'; form-action 'none'"><link rel="icon" href="data:,">`,
        );
      },
    },
  ],
});
