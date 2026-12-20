"""Render the three saved §3.2 fields locally. Run: python refinement/fields.py OUTPUT_DIR"""
import argparse
import base64
import math
from pathlib import Path
import shutil

import numpy as np
from playwright.sync_api import sync_playwright


DRAW = r"""
({n, data, t, dt, peak, rms}) => {
  const u = new Float64Array(Uint8Array.from(atob(data), c => c.charCodeAt(0)).buffer);
  const canvas = document.createElement("canvas");
  canvas.width = 1480;
  canvas.height = 4220;
  const ctx = canvas.getContext("2d", {alpha:false});
  const ink = "#172e43", teal = "#006d62";
  const size = 1000, left = 165, bar = 1220, barWidth = 46;
  const cell = size / n;
  if (!Number.isInteger(cell) || u.length !== n*n) throw Error("Grid");
  const paint = (x,y,w,h,color) => {
    ctx.fillStyle=color;
    ctx.fillRect(x,y,w,h);
  };
  function label(s,x,y,px=46,align="center",bold=false,color=ink) {
    ctx.font = (bold ? "bold " : "") + px + "px Arial, sans-serif";
    const w=ctx.measureText(s).width;
    const start = x - (align==="center" ? w/2 : align==="right" ? w : 0);
    if (start<0 || start+w>canvas.width) throw Error("Label outside canvas: "+s);
    ctx.textAlign=align;
    ctx.textBaseline="middle";
    ctx.fillStyle=color;
    ctx.fillText(s,x,y);
  }
  const num = x => String(x).replace(".",",").replace("-","−");
  const power = k => "10" + String(k).split("").map(c => c==="-" ? "⁻" : "⁰¹²³⁴⁵⁶⁷⁸⁹"[c]).join("");
  const sci = x => {
    const [v,k]=x.toExponential(4).split("e");
    return num(v)+"·"+power(+k);
  };
  const field = [[23,65,124],[76,151,207],[250,247,226],[239,145,67],[170,42,18]];
  const error = [[249,250,239],[145,221,193],[30,160,153],[19,96,132],[46,28,93]];
  function rgb(palette,v) {
    const pos = 4*v, i=Math.min(3,Math.floor(pos));
    return palette[i].map((c,k) => Math.round(c+(palette[i+1][k]-c)*(pos-i)));
  }
  paint(0,0,canvas.width,canvas.height,"white");
  label("Конвекция и диффузия",740,68,71,"center",true);
  label("N = "+n+"   ·   t = "+num(t)+"   ·   Δt = "+num(dt),740,156,55,"center",true,teal);
  const exponent=Math.floor(Math.log10(peak));
  const titles = ["Аналитическое решение", "МКО, степенная схема Патанкара (Power Law)",
                  "Модуль ошибки  |Δφ|"];
  const top = [317,1640,2963];
  const squares = Array.from({length:n},(_,i) => ((i+0.5)/n)**2);
  let max = 0, sum = 0;
  for (let panel=0;panel<3;panel++) {
    const y=top[panel], abs=panel===2, palette=abs ? error : field;
    label(titles[panel],740,y-(panel ? 122 : 77),54,"center",true);
    // Fill one integral pixel block per centre. Row zero is at the bottom.
    const img = ctx.createImageData(size,size);
    for (let j=0;j<n;j++) {
      const line = (n-1-j)*cell*size*4;
      for (let i=0;i<n;i++) {
        const exact = squares[i]-squares[j]-t, fvm=u[j*n+i];
        const e=Math.abs(fvm-exact);
        if (abs) { max=Math.max(max,e); sum+=e*e; }
        const fraction = abs ? e/peak : 0.5+(panel===0 ? exact : fvm)/2.1;
        if (!(fraction>=0 && fraction<=1)) throw Error("Scale");
        const [r,g,b] = rgb(palette,fraction);
        for(let k=0;k<cell;k++) {
          const p=line+4*(cell*i+k);
          img.data[p]=r;img.data[p+1]=g;img.data[p+2]=b;img.data[p+3]=255;
        }
      }
      for (let k=1;k<cell;k++)
        img.data.copyWithin(line+4*k*size,line,line+4*size);
    }
    paint(left-2,y-2,size+4,size+4,ink);
    ctx.putImageData(img,left,y);
    label("y",53,y-25,49,"center",true);
    label("x",left+size+85,y+size+56,49,"center",true);
    for (const v of [0,.25,.5,.75,1]) {
      const xx=left+v*size, yy=y+(1-v)*size;
      paint(left-18,yy-1,18,3,ink);
      paint(xx-1,y+size,3,18,ink);
      label(num(v),left-32,yy,46,"right");
      label(num(v),xx,y+size+57);
    }
    for(let k=0;k<size;k++) {
      const color = rgb(palette,1-k/(size-1));
      paint(bar,y+k,barWidth,1,"rgb("+color.join(",")+")");
    }
    label(abs ? "×"+power(exponent) : "φ",bar+105,y-52,46,"center",true);
    for(const v of [0,.25,.5,.75,1]) {
      const yy = y+(1-v)*size;
      const value = abs ? Number((v*peak/10**exponent).toPrecision(4)) :
                          Number(((v-.5)*2.1).toFixed(3));
      paint(bar+barWidth,yy-1,16,3,ink);
      label(num(value),bar+barWidth+28,yy,44,"left");
    }
    if (!abs) paint(60,y+size+129,1360,3,"#d6e2e3");
  }
  if (max!==peak || Math.abs(Math.sqrt(sum/(n*n))-rms)>rms*1e-11)
    throw Error("Inconsistent reference");
  paint(60,4096,1360,3,"#d6e2e3");
  label("RMSE = "+sci(rms)+"     ·     max |Δφ| = "+sci(peak),740,4156,50,"center",true,teal);
  return canvas.toDataURL("image/png").split(",")[1];
}
"""


def render(page, folder, n):
    u = np.load(folder / f"convection_diffusion-{n}.npy", allow_pickle=False)
    if u.shape != (n, n) or u.dtype != np.float64 or not np.isfinite(u).all():
        raise ValueError(f"Invalid field N={n}")
    t, dt = 0.05, 0.005
    squares = ((np.arange(n) + 0.5) / n) ** 2
    error = np.abs(u - (squares[None, :] - squares[:, None] - t))
    peak = float(error.max())
    rms = math.sqrt(float(np.mean(error * error)))
    payload = base64.b64encode(u.astype("<f8", copy=False).tobytes()).decode("ascii")
    png = page.evaluate(DRAW, dict(n=n, data=payload, t=t, dt=dt, peak=peak, rms=rms))
    target = folder / f"field-{n}.png"
    target.write_bytes(base64.b64decode(png, validate=True))
    print(f"{target.name}: N={n}, t={t}, RMSE={rms:.10g}, max={peak:.10g}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    root = parser.parse_args().folder
    with sync_playwright() as pw:
        browser = pw.chromium.launch(executable_path=shutil.which("chromium"), headless=True)
        page = browser.new_page(offline=True)
        page.route("**/*", lambda route: route.abort())
        for grid in (8, 100, 1000):
            render(page, root, grid)
        browser.close()
