"""Verify the source bytes named in a benchmark's recorded manifest."""
from hashlib import sha256
import subprocess


def verify_sources(root, commit, digests):
    for name, expected in digests.items():
        path = root / name
        if path.is_file() and sha256(path.read_bytes()).hexdigest() == expected:
            continue
        # A benchmark stays auditable when its implementation evolves.
        source = subprocess.run(["git", "show", f"{commit}:{name}"], cwd=root,
                                capture_output=True, timeout=10)
        if source.returncode or sha256(source.stdout).hexdigest() != expected:
            raise ValueError(f"Recorded source digest mismatch: {commit}:{name}")
