"""Compare interleaved, whole-batch split planes and SIMD-tiled storage for 256 DFT8s."""
import argparse
from collections import defaultdict
import json
import os
from pathlib import Path
import random
from statistics import median
import subprocess
import sys

from phase5_study import ROOT, PROFILES, TRIALS, SEED, TOL, bounded, cmd, formatted, require, sha
from source_evidence import verify_sources

RAW=ROOT/"results/raw/phase5-layouts.json"
JOBS=[(p,b,a,l) for p in PROFILES for b in ("32","64") for a in ("radix2","newton8") for l in ("aos","soa","packed")]


def collect(out):
    system={"darwin":"macos","win32":"windows"}[sys.platform]
    bins={}
    out=out.resolve()
    out.mkdir(exist_ok=True,parents=True)
    sources=["Cargo.toml","Cargo.lock","examples/phase5.rs","examples/support/allocations.rs","examples/support/rss.rs",
             "scripts/phase5_layouts.py","scripts/phase5_study.py","scripts/bounded.py","scripts/bounded_windows.py",
             *cmd("git","ls-files","--","src").splitlines()]
    head=cmd("git","rev-parse","HEAD")
    for profile,flags in PROFILES.items():
        target=out/("build-"+profile)
        env={**os.environ,"CARGO_TARGET_DIR":str(target),"CARGO_BUILD_JOBS":"1","RUSTFLAGS":flags,
             "CARGO_PROFILE_RELEASE_OPT_LEVEL":"3","CARGO_PROFILE_RELEASE_LTO":"false"}
        env.pop("CARGO_ENCODED_RUSTFLAGS",None)
        subprocess.run(["cargo","build","--release","--locked","--offline","--example","phase5"],
                       env=env,cwd=ROOT,check=True,timeout=60)
        bins[profile]=target/"release/examples"/("phase5.exe" if system=="windows" else "phase5")
    measurements=[]
    for trial in range(TRIALS):
        order=JOBS.copy()
        random.Random(SEED+trial).shuffle(order)
        for profile,bits,alg,layout in order:
            records,peak=bounded(bins[profile],["fft",bits,"8","v4",alg,layout],os.environ,system)
            sample,=records
            measurements.append(dict(key=[profile,bits,alg,layout],trial=trial,peak_kib=peak,data=sample))
    return dict(commit=head,platform=system,rustc=cmd("rustc","-Vv"),trials=TRIALS,seed=SEED,
                source_sha256={s:sha(ROOT/s) for s in sources},measurements=measurements)


def summarize(doc):
    verify_sources(ROOT,doc["commit"],doc["source_sha256"])
    groups=defaultdict(dict)
    for r in doc["measurements"]:
        p,b,a,l=key=tuple(r["key"])
        d=r["data"]
        require(r["trial"] not in groups[key] and (0<=r["peak_kib"]<900*1024),"duplicate or RSS")
        require(d["rows"]==256 and d["rel_l2"]<=TOL[int(b)] and d["alloc_calls"]==0,"numerical or allocation gate")
        require(len(d["samples_ns"])==101 and min(d["samples_ns"])>0,"wrong sample count")
        require(0<d["rss_bytes"]<1024**3,"process limit")
        if l!="aos":
            # At most two ns of rounding when the platform clock converts intervals separately.
            require(all(abs(t-u-m-v)<=2 for t,u,m,v in zip(d["samples_ns"],d["pack_ns"],d["kernel_ns"],d["unpack_ns"],strict=True)),
                    "layouts timing partition")
        groups[key][r["trial"]]=d
    require(set(groups)==set(JOBS),"missing layout")
    out={}
    for k,entries in sorted(groups.items()):
        require(set(entries)==set(range(TRIALS)),"missing independent process")
        fields=["samples_ns"] if k[3]=="aos" else ["samples_ns","pack_ns","kernel_ns","unpack_ns"]
        out[" ".join(k)]={f:median(v/256 for d in entries.values() for v in d[f]) for f in fields}
    return out


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    mode=ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--run",action="store_true")
    mode.add_argument("--check",action="store_true")
    ap.add_argument("--out",type=Path,default=ROOT/"target/phase5/layouts")
    args=ap.parse_args()
    if args.run:
        doc=collect(args.out)
        data=summarize(doc)
        with (args.out/"phase5-layouts.json").open("x",encoding="utf8") as f:
            f.write(formatted(doc))
        print(formatted(data))
    else:
        data=summarize(json.loads(RAW.read_text(encoding="utf8")))
        print(f"Verified {len(data)} layout configurations and timer partitions.")

if __name__=="__main__":
    main()
