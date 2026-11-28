"""Run both optimized image transforms through every geometry of the earlier tiled study."""
import argparse
from collections import Counter
import json
import os
from pathlib import Path

from image_hybrid_study import SHAPES, sides
from phase5_study import ROOT, bounded, cmd, formatted, native_lib, require, sha, valid_check
from source_evidence import verify_sources

RAW = ROOT/"results/raw/phase5-coverage.json"
FIXTURES = {"results/raw/python-input.u32le":"c0a172d86bab16265f0fe92e32d55a006de788d0bb71dc177950cb8390ef81ad",
            "results/raw/python-output.u32le":"ce35435a0a4b7dcbfaf418ac965607678000d12e903d0fa3e0d64a876673c574"}


def jobs():
    for method in ("v4-radix2","v4-newton8"):
        for n,k in [(33,5),*SHAPES]:
            for tile in ([16] if n==33 else sides(n,k)):
                yield ("image",method,str(n),str(k),str(tile))


def audit_baseline():
    raw=ROOT/"results/raw/phase5-baseline.jsonl"
    manifest,*rows=[json.loads(s) for s in raw.read_text().splitlines()]
    require(manifest["commit"]=="325b713ad60fde1194ea8fc5555a25cd23f3e549" and manifest["trials"]==3,"baseline manifest")
    combos = {("fft",bits,alg,str(n)) for bits in ("32","64") for alg in ("radix2","newton8") for n in (8,256,1024,2048)}
    combos.update(("image",m,"1024","63",str(tile)) for m in ("radix2","newton8","vdsp_real") for tile in (256,2048))
    require(Counter((r["profile"],r["trial"],(r["kind"],*r["args"])) for r in rows)==
            Counter((p,t,j) for p in ("release","native") for t in range(3) for j in combos),"baseline grid")
    for r in rows:
        times=r["sample"]["samples_ns" if r["kind"]=="fft" else "reuse_ns"]
        require(len(times)==(101 if r["kind"]=="fft" else 5) and min(times)>0,"baseline timing count")
    verify_sources(ROOT,manifest["commit"],FIXTURES)
    return len(rows)


def record(study_out, fftw):
    with (study_out/"phase5-study.jsonl").open(encoding="utf8") as f:
        manifest=json.loads(next(f))
    system=manifest["platform"]
    env=os.environ.copy()
    if system=="windows":
        require(fftw is not None, "Windows image executable needs --fftw pointing at its UCRT64 prefix")
        env["PATH"]=str(native_lib(fftw).parent/"bin")+os.pathsep+env["PATH"]
    for name,digest in manifest["sources"].items():
        require(sha(ROOT/name)==digest, "built study and current sources differ: "+name)
    exe=study_out/"build-release/release/examples"/("image_hybrid.exe" if system=="windows" else "image_hybrid")
    rows=[]
    for job in jobs():
        _,m,*shape=job
        data,peak=bounded(exe,["p5-check-"+m,*shape],env,system)
        valid_check(job,data)
        rows.append(dict(job=job,data=data,peak_kib=peak))
    return dict(kernel_commit=manifest["commit"],runner_commit=cmd("git","rev-parse","HEAD"),
                sources={p:sha(ROOT/p) for p in ("scripts/phase5_coverage.py","scripts/image_hybrid_study.py")},
                binary_sha256=sha(exe), platform=system,profile="release",rows=rows)


def verify(doc):
    verify_sources(ROOT,doc["runner_commit"],doc["sources"])
    require(doc["profile"]=="release" and len(doc["rows"])==130,"missing image cases")
    require(Counter(tuple(r["job"]) for r in doc["rows"])==Counter(jobs()),"geometry differs")
    exact={}
    for r in doc["rows"]:
        valid_check(r["job"],r["data"])
        require(0<=r["peak_kib"]<900*1024,"RSS limit")
        for m in r["data"]:
            key=(*r["job"][2:],m["case"])
            v=m["reference_sum_units"]
            require(exact.setdefault(key,v)==v,"different image oracle across methods")
    return max(m["relative_l2"] for r in doc["rows"] for m in r["data"])


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    mode=ap.add_mutually_exclusive_group(required=True)
    mode.add_argument("--check",action="store_true")
    mode.add_argument("--run",action="store_true")
    ap.add_argument("--study-out",type=Path,default=ROOT/"target/phase5/study")
    ap.add_argument("--fftw",type=Path,help="FFTW prefix when rerunning on Windows")
    args=ap.parse_args()
    if args.run:
        out=args.study_out.resolve()
        doc=record(out,args.fftw)
        dest=out/"phase5-coverage.json"
        with dest.open("x",encoding="utf8") as f:
            f.write(formatted(doc))
    else:
        doc=json.loads(RAW.read_text(encoding="utf8"))
        trials=audit_baseline()
        print(f"Verified {trials} frozen baseline processes and both exact WHT fixture digests.")
    print(f"Verified 65 image geometries per method, maximum relative L2 {verify(doc):.3g}.")

if __name__=="__main__":
    main()
