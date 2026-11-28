"""Capture actual AArch64 instructions in named release/native leaf and fused-stage probes."""
import argparse
import json
import os
from pathlib import Path
import re
import subprocess

ROOT = Path(__file__).resolve().parents[1]
NAMES = [f"p5_probe_f{bits}_{name}" for bits in (32,64)
         for name in ("reference_classical","reference_newton","classical","newton","within","across","fused","fused_classical")]

def counts(lines):
    ops = [s.split()[0] for s in lines]
    def memory(op):
        return sum(m.startswith(op) for m in ops)
    return dict(instructions=len(ops), code_bytes=4*len(ops), loads=memory("ld"), stores=memory("st"),
                vector_arithmetic=sum(bool(re.search(r"(?:\.([24][sd])\b|\bv\d+\.[24][sd]\b)", s))
                                      and s.startswith(("f","add","sub","mul")) for s in lines),
                fma=sum(m.startswith(("fmadd","fmsub","fnmadd","fnmsub","fmla","fmls")) for m in ops),
                stack_accesses=sum(bool(re.search(r"\[(sp|x29)\b",s)) and s.startswith(("ld","st")) for s in lines),
                branches=sum(m.startswith(("b.","cb","tb")) or m in ("b","br","bl","blr") for m in ops))

def record():
    result={}
    for profile,flags in [("release",""),("native","-C target-cpu=native")]:
        target=ROOT/"target/phase5"/("asm-"+profile)
        env={**os.environ,"RUSTFLAGS":flags,"CARGO_TARGET_DIR":str(target),"CARGO_BUILD_JOBS":"1"}
        target.mkdir(parents=True,exist_ok=True)
        output=target/"audit.s"
        subprocess.run(["cargo","rustc","--offline","--locked","--release","--lib","--features","assembly-audit",
                        "--",f"--emit=asm={output}"],cwd=ROOT,env=env,timeout=60,check=True)
        asm=output.read_text()
        results={}
        for name in NAMES:
            block=asm.split("\n_"+name+":\n",1)[1].split(".cfi_endproc",1)[0]
            lines=[]
            for s in block.splitlines():
                s=s.strip().split(";",1)[0].strip()
                if s and re.match(r"^[a-z][a-z0-9.]*\s",s+" "):
                    lines.append(s)
            assert lines,(name,lines)
            results[name]={"counts":counts(lines),"asm":lines}
        result[profile]=results
    return result

def verify(data):
    for profile in ("release","native"):
        assert set(data[profile])==set(NAMES)
        for v in data[profile].values():
            assert v["counts"]==counts(v["asm"])
        assert data[profile]["p5_probe_f32_across"]["counts"]["fma"]>0

if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--run",action="store_true");group.add_argument("--check",action="store_true")
    args=parser.parse_args()
    if args.run:
        data=record();verify(data)
        (ROOT/"target/phase5/assembly.json").write_text(json.dumps(data,indent=1)+"\n")
    else:
        verify(json.loads((ROOT/"results/raw/phase5-assembly.json").read_text()))
        print("Verified 32 AArch64 instruction bodies.")
