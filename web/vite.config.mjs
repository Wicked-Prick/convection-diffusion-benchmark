import { viteSingleFile } from "vite-plugin-singlefile";
export default ({ mode }) => ({
  plugins: [viteSingleFile()],
  define: { __STATIC_DEMO__: mode === "static" },
  build: { outDir: mode === "static" ? "dist-static" : "dist" },
});
