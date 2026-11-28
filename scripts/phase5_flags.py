"""Time byte-event ingestion through exact XOR counts for one or more independent cohorts."""
import argparse
import json
import os
import random
import subprocess
import sys
from pathlib import Path
from statistics import median

from phase5_study import ROOT, SEED, TRIALS, bounded, cmd, formatted, require, sha
from source_evidence import verify_sources

JOBS=[(m,c) for m in ("reference","classical","contracted") for c in (1,4,32)]
RAW=ROOT/"results/raw/phase5-flags.json"

def collect(out):
    system={"darwin":"macos","win32":"windows"}[sys.platform]
    target=out.resolve()/"build"
    env={**os.environ,"RUSTFLAGS":"","CARGO_BUILD_JOBS":"1","CARGO_TARGET_DIR":str(target),
         "CARGO_PROFILE_RELEASE_OPT_LEVEL":"3","CARGO_PROFILE_RELEASE_LTO":"false"}
    env.pop("CARGO_ENCODED_RUSTFLAGS",None)
    subprocess.run(["cargo","build","--release","--locked","--offline","--example","flag_xor"],
                   cwd=ROOT,env=env,check=True,timeout=60)
    exe=target/"release/examples"/("flag_xor.exe" if system=="windows" else "flag_xor")
    names=cmd("git","ls-files","--","src","examples/flag_xor.rs","examples/flag_xor","examples/support/allocations.rs",
              "Cargo.toml","Cargo.lock","scripts/phase5_study.py","scripts/phase5_flags.py","scripts/bounded.py","scripts/bounded_windows.py").splitlines()
    source_commit=cmd("git","rev-parse","HEAD")
    require(not subprocess.run(["git","diff","--quiet",source_commit,"--",*names],cwd=ROOT).returncode,
            "commit measured sources before timing")
    records=[]
    for trial in range(TRIALS):
        order=JOBS.copy()
        random.Random(SEED+trial).shuffle(order)
        for m,c in order:
            data,peak=bounded(exe,["--phase5",m,str(c)],env,system)
            row,=data
            records.append(dict(method=m,trial=trial,peak_kib=peak,**row))
    return dict(commit=source_commit,source_sha256={p:sha(ROOT/p) for p in names},
                platform=system,profile="release",records=records)

def summarize(d):
    verify_sources(ROOT,d["commit"],d["source_sha256"])
    seen={}
    for r in d["records"]:
        m,c,t=r["method"],r["cohorts"],r["trial"]
        require((m,c,t) not in seen and r["verified_cells"]==256*c and r["alloc_calls"]==0 and
                0<=r["peak_kib"]<900*1024 and len(r["samples_ns"])==101 and min(r["samples_ns"])>0,"invalid flag record")
        seen[m,c,t]=r
    require(set(seen)=={(m,c,t) for m,c in JOBS for t in range(TRIALS)},"incomplete flag grid")
    return {f"{m} {c}":median(v for t in range(TRIALS) for v in seen[m,c,t]["samples_ns"]) for m,c in JOBS}

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    group=ap.add_mutually_exclusive_group(required=True)
    group.add_argument("--run",action="store_true")
    group.add_argument("--check",action="store_true")
    ap.add_argument("--out",type=Path,default=ROOT/"target/phase5/flags")
    a=ap.parse_args()
    if a.run:
        a.out.mkdir(exist_ok=True,parents=True)
        d=collect(a.out);print(summarize(d))
        with (a.out/"phase5-flags.json").open("x",encoding="utf8") as f:
            f.write(formatted(d))
    else:
        print(f"Verified {len(summarize(json.loads(RAW.read_text(encoding='utf8'))))} byte-to-XOR configurations.")

if __name__=="__main__":
    main()
