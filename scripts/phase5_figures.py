"""Regenerate both language versions of the Phase 5 figures using the saved timing grid."""
import argparse
import json
import math
from pathlib import Path
from xml.sax.saxutils import escape

ROOT = Path(__file__).resolve().parents[1]


def figure(grid, ja):
    title = "M4 Pro・2D画像畳み込み" if ja else "2D image convolution on M4 Pro"
    subtitle = ("1,024² 画像・63² カーネル・256² タイル・単一スレッド・汎用 release" if ja else
                "1,024² image · 63² kernel · 256² tiles · one thread · portable release")
    classic = "通常" if ja else "Classical"
    labels = [(v+"-"+alg, v.upper()+"  "+name) for v in ["v0","v1","v2","v3","v4"]
              for alg,name in [("radix2",classic),("newton8","Newton8")]]
    labels += [("rustfft","RustFFT"),("realfft","realfft"),("fftw","FFTW R2C"),("vdsp","vDSP R2C")]
    coords = [(name, grid["image "+m+" 1024 63 256"], m) for m,name in labels]
    end = 5*math.ceil(max(r["p99_ns"]/1e6 for _,r,_ in coords)/5)
    x0,w,dy,y0=170,580,32,123
    height=y0+dy*len(coords)+50
    pieces=[f'<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 920 {height}" role="img" aria-labelledby="title desc">',
            '<title id="title">'+escape(title)+'</title>',
            '<desc id="desc">'+escape(("棒が中央値、縦線がp99。小さいほど短時間。" if ja else
                                        "Horizontal bars show median time. Vertical ticks show p99. Shorter is faster."))+'</desc>',
            '<style>text{font-family:system-ui,sans-serif;fill:#182a37}.small{font-size:14px}.row{font-size:15px}.num{font:14px ui-monospace,monospace}</style>',
            f'<rect width="920" height="{height}" fill="#fafaf7"/>',
            f'<text x="26" y="42" font-size="28" font-weight="700">{title}</text>',
            f'<text x="26" y="73" class="row">{subtitle}</text>',
            f'<text x="775" y="98" class="small">{"中央値 / p99" if ja else "Median / p99"} (ms)</text>']
    for tick in range(0,end+1,5):
        x=x0+w*tick/end
        pieces.extend([f'<line x1="{x:.2f}" x2="{x:.2f}" y1="{y0-15}" y2="{y0+dy*(len(coords)-1)+13}" stroke="#dcdedc"/>',
                       f'<text x="{x:.2f}" y="{height-34}" text-anchor="middle" class="small">{tick}</text>'])
    for i,(label,r,m) in enumerate(coords):
        y=y0+dy*i
        med,p99 = r["median_ns"]/1e6,r["p99_ns"]/1e6
        color = "#007d77" if "radix2" in m else "#a8522e" if "newton8" in m else "#5a679a"
        bar,mark=w*med/end,x0+w*p99/end
        pieces.extend([f'<text x="24" y="{y+5}" class="row">{escape(label)}</text>',
                       f'<rect x="{x0}" y="{y-8}" width="{bar:.2f}" height="16" rx="2" fill="{color}"/>',
                       f'<line x1="{mark:.2f}" x2="{mark:.2f}" y1="{y-9}" y2="{y+9}" stroke="#172837" stroke-width="2"/>',
                       f'<text x="778" y="{y+5}" class="num">{med:.2f} / {p99:.2f}</text>'])
    pieces.append(f'<text x="{x0}" y="{height-9}" class="small">{"準備済みカーネルでの処理時間 (ms)" if ja else "Processing time per image with a prepared kernel (ms)"}</text>')
    return "\n".join([*pieces,"</svg>",""])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--check", action="store_true")
    args=parser.parse_args()
    source=json.loads((ROOT/"results/derived/phase5-study.json").read_text(encoding="utf8"))
    if source["platform"]!="macos":
        raise ValueError("the published chart describes M4 Pro")
    for ja in (False,True):
        path=ROOT/"docs/figures"/("phase5-image.ja.svg" if ja else "phase5-image.svg")
        content=figure(source["results"]["release"],ja)
        if args.check:
            if path.read_text(encoding="utf8")!=content:
                raise ValueError(f"regenerate {path.name}")
        else:
            path.write_text(content,encoding="utf8")
    print("Verified Phase 5 charts." if args.check else "Generated Phase 5 charts.")

if __name__=="__main__":
    main()
