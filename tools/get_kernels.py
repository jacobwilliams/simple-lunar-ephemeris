#!/usr/bin/env python3
"""Download the SPICE kernels this project needs from NAIF (standard library only)."""
import argparse, hashlib, sys, urllib.request
from pathlib import Path

BASE = "https://naif.jpl.nasa.gov/pub/naif/generic_kernels/"
KERNELS = {"spk/planets/de440s.bsp": (32726016, "c1c7feeab882263fc493a9d5a5b2ddd71b54826cdf65d8d17a76126b260a49f2")}  # path: (bytes, sha256)

def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()

def valid(path, size, digest):
    return path.is_file() and path.stat().st_size == size and digest in (None, sha256(path))

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--dir", type=Path, default=Path(__file__).resolve().parent.parent / "data")
    p.add_argument("--force", action="store_true", help="download again even if present")
    a = p.parse_args()
    a.dir.mkdir(parents=True, exist_ok=True)
    for rel, (size, digest) in KERNELS.items():
        dest = a.dir / Path(rel).name
        if not a.force and valid(dest, size, digest):
            print(f"{dest}: already present"); continue
        part = dest.with_name(dest.name + ".part")
        try:
            with urllib.request.urlopen(BASE + rel, timeout=60) as r, open(part, "wb") as f:
                while block := r.read(1 << 20):
                    f.write(block)
            if not valid(part, size, digest):
                sys.exit(f"{rel}: size or SHA-256 does not match")
            part.replace(dest)
        finally:
            part.unlink(missing_ok=True)
        print(f"{dest}: downloaded, sha256 {sha256(dest)}")

if __name__ == "__main__":
    main()
