"""Collect the unmodified Phase 5.0 kernels at the base revision, one worker at a time."""
import json
import os
from pathlib import Path
import random
import subprocess
import sys
from datetime import datetime, timezone

ROOT = Path(__file__).resolve().parents[1]

def main():
    dst = ROOT / "target/phase5"
    dst.mkdir(parents=True, exist_ok=True)
    manifest = dict(kind="manifest", started=datetime.now(timezone.utc).isoformat(),
                    commit=subprocess.check_output(["git","rev-parse","HEAD"], text=True).strip(),
                    rustc=subprocess.check_output(["rustc","-Vv"], text=True),
                    samples="independent process blocks; copy of immutable input precedes FFT-only timer",
                    trials=3, seed=5419)
    rows=[manifest]
    jobs=[]
    for profile, flags in [("release",""),("native","-C target-cpu=native")]:
        build = dst / profile
        env={**os.environ,"RUSTFLAGS":flags,"CARGO_TARGET_DIR":str(build),"CARGO_BUILD_JOBS":"1"}
        subprocess.run(["cargo","build","--offline","--locked","--release","--example","phase5_reference",
                        "--example","image_hybrid"],env=env,check=True,timeout=60)
        for bits in [32,64]:
            for alg in ["radix2","newton8"]:
                for n in [8,256,1024,2048]:
                    jobs.append((profile,"fft",str(bits),alg,str(n)))
        for method in ["radix2","newton8","vdsp_real"]:
            for tile in [256,2048]:
                jobs.append((profile,"image",method,"1024","63",str(tile)))
    for trial in range(3):
        order=jobs.copy()
        random.Random(5419+trial).shuffle(order)
        for profile,kind,*args in order:
            binary="image_hybrid" if kind=="image" else "phase5_reference"
            exe=dst/profile/"release/examples"/binary
            p=subprocess.run([sys.executable,"-B","scripts/bounded.py","--seconds","60","--",exe,*args],
                             capture_output=True,check=True,text=True,timeout=68)
            rows.append(dict(profile=profile,kind=kind,args=args,trial=trial,sample=json.loads(p.stdout)))
        print("completed baseline repetition", trial+1, flush=True)
    (dst/"baseline.jsonl").write_text("".join(json.dumps(r,separators=(",",":"))+"\n" for r in rows))

if __name__=="__main__":
    main()
