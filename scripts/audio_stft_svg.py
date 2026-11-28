"""Render the hybrid STFT CSV into a deterministic, dependency-free SVG."""
import csv
from pathlib import Path
import sys

PALETTE = ("#121a2c", "#182844", "#233963", "#334582", "#4f51a1", "#7256af",
           "#9c5bb6", "#c26aac", "#e188a2", "#f1a890", "#fac97e", "#fff191")
WIDTH, HEIGHT = 720, 300
LEFT, TOP = 73, 36
LIMIT_HZ = 2400.0
STEP_HZ = 48000 / 2048
STEP_S = 512 / 48000


def render(source):
    shapes = [[] for _ in PALETTE]
    with source.open(newline="") as stream:
        for row in csv.DictReader(stream):
            center, hz, db = (float(row[key]) for key in ("center_s", "hz", "amplitude_dbfs"))
            x = LEFT + (center - STEP_S / 2) * WIDTH
            top_hz = min(hz + STEP_HZ / 2, LIMIT_HZ)
            low_hz = max(hz - STEP_HZ / 2, 0)
            y = TOP + (1 - top_hz / LIMIT_HZ) * HEIGHT
            h = (top_hz - low_hz) * HEIGHT / LIMIT_HZ
            index = min(len(PALETTE) - 1, max(0, int((db + 80) * len(PALETTE) / 80)))
            shapes[index].append(f"M{x:.2f} {y:.2f}h{STEP_S * WIDTH + .02:.2f}v{h + .02:.2f}h{-STEP_S * WIDTH - .02:.2f}z")

    parts = [
        '<svg xmlns="http://www.w3.org/2000/svg" viewBox="0 0 820 428" role="img" aria-labelledby="title desc">',
        '<title id="title">Synthetic audio spectrogram</title>',
        '<desc id="desc">A continuous 375 Hz tone and a second tone that changes from 1000 to 1500 Hz at half a second.</desc>',
        '<rect width="820" height="428" fill="#fff"/>',
        '<g font-family="system-ui, sans-serif" fill="#182844">',
        '<text x="73" y="24" font-size="17" font-weight="600">Synthetic audio · 8-point Newton leaves in a 2048-point FFT</text>',
        f'<rect x="{LEFT}" y="{TOP}" width="{WIDTH}" height="{HEIGHT}" fill="{PALETTE[0]}"/>',
    ]
    for color, path in zip(PALETTE[1:], shapes[1:]):
        parts.append(f'<path fill="{color}" d="{"".join(path)}"/>')
    for hz in (0, 375, 1000, 1500, 2000, 2400):
        y = TOP + (1 - hz / LIMIT_HZ) * HEIGHT
        parts.append(f'<text x="66" y="{y + 4:.2f}" text-anchor="end" font-size="12">{hz}</text>')
    for tick in (0, .25, .5, .75, 1):
        x = LEFT + tick * WIDTH
        parts.append(f'<text x="{x}" y="357" text-anchor="middle" font-size="12">{tick:g}</text>')
    parts.extend((
        '<text x="433" y="376" text-anchor="middle" font-size="13">Time (s)</text>',
        '<text x="18" y="186" transform="rotate(-90 18 186)" text-anchor="middle" font-size="13">Frequency (Hz)</text>',
    ))
    for i, color in enumerate(PALETTE):
        parts.append(f'<rect x="{312 + 15*i}" y="393" width="15" height="11" fill="{color}"/>')
    parts.extend((
        '<text x="303" y="403" text-anchor="end" font-size="12">−80 dBFS</text>',
        '<text x="501" y="403" font-size="12">0 dBFS</text>',
        '</g></svg>',
    ))
    return "\n".join(parts) + "\n"


if __name__ == "__main__":
    if len(sys.argv) != 3:
        raise SystemExit("usage: audio_stft_svg.py INPUT_CSV OUTPUT_SVG")
    Path(sys.argv[2]).write_text(render(Path(sys.argv[1])), encoding="utf-8")
