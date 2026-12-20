import { useState } from "react";

function download(blob: Blob, name: string) {
  const a = document.createElement("a");
  a.href = URL.createObjectURL(blob);
  a.download = name;
  a.click();
  setTimeout(() => URL.revokeObjectURL(a.href), 5000);
}

// Reuse the very same SVG shown by React, including the axes and legend.
export function ChartDownloads({ id, csv }: { id: string; csv: string }) {
  const [error, setError] = useState(false);
  async function save(type: "svg" | "png" | "csv") {
    setError(false);
    try {
      const name = id + "." + type;
      if (type === "csv")
        return download(
          new Blob([csv], { type: "text/csv;charset=utf-8" }),
          name,
        );
      const element = document.getElementById(id);
      if (!(element instanceof SVGSVGElement)) throw Error("Missing chart");
      const svg = element.cloneNode(true) as SVGSVGElement;
      const { width, height } = element.viewBox.baseVal;
      const pixelWidth = 2400,
        pixelHeight = Math.round((pixelWidth * height) / width);
      svg.setAttribute("width", String(pixelWidth));
      svg.setAttribute("height", String(pixelHeight));
      const blob = new Blob([new XMLSerializer().serializeToString(svg)], {
        type: "image/svg+xml;charset=utf-8",
      });
      if (type === "svg") return download(blob, name);
      const image = new Image();
      image.src = URL.createObjectURL(blob);
      try {
        await image.decode();
        const canvas = document.createElement("canvas");
        canvas.width = pixelWidth;
        canvas.height = pixelHeight;
        const ctx = canvas.getContext("2d");
        if (!ctx) throw Error("Canvas unavailable");
        ctx.drawImage(image, 0, 0);
        const png = await new Promise<Blob | null>((resolve) =>
          canvas.toBlob(resolve, "image/png"),
        );
        if (!png) throw Error("PNG unavailable");
        download(png, name);
      } finally {
        URL.revokeObjectURL(image.src);
      }
    } catch {
      setError(true);
    }
  }
  return (
    <div className="downloads">
      <small>Скачать</small>
      {(["svg", "png", "csv"] as const).map((type) => (
        <button
          type="button"
          key={type}
          className="link"
          onClick={() => void save(type)}
        >
          {type.toUpperCase()}
        </button>
      ))}
      {error && (
        <small role="alert">Не удалось сохранить файл. Попробуйте SVG.</small>
      )}
    </div>
  );
}
