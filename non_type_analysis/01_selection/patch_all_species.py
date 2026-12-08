#!/usr/bin/env python3
"""Patch only the verified December 3 selector's species-sampling block."""
import argparse
import hashlib
from pathlib import Path

EXPECTED_SHA = "5bab9fd976fa4fdd14dd13e5a91c6124e36ed12b4e75a301f90b2719d90afadd"

def patch(text):
    lines = text.splitlines(keepends=True)
    start = [i for i, line in enumerate(lines) if line.strip() == "# Two species per genus guarantees a within-genus negative comparison. At most four per genus."]
    end = [i for i, line in enumerate(lines) if line.strip() == "out=[]; bs=set();"]
    if len(start) != 1 or len(end) != 1 or start[0] >= end[0]:
        raise ValueError("Unexpected sampling block; inspect source instead of guessing")
    i, j = start[0], end[0]
    old = "".join(lines[i:j])
    if "if len(tids)<2:continue" not in old or "rest[:2]" not in old:
        raise ValueError("Expected genus restrictions not found")
    new = (
        "    if a.species == len(panels):\n"
        "        # Exhaustive eligible panel: do not cap species per genus.\n"
        "        chosen=sorted(panels, key=lambda t: (good[t], t))\n"
        "    elif a.species > len(panels):\n"
        "        raise RuntimeError('Requested species exceed eligible species')\n"
        "    else:\n"
        + "".join("    " + line if line.strip() else line for line in lines[i:j])
    )
    result = "".join(lines[:i]) + new + "".join(lines[j:])
    compile(result, "select_all_species.py", "exec")
    return result

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    data = a.source.read_bytes()
    digest = hashlib.sha256(data).hexdigest()
    if digest != EXPECTED_SHA:
        raise SystemExit(f"Unexpected source SHA256: {digest}; do not patch a different version")
    result = patch(data.decode("utf-8"))
    with a.output.open("x", encoding="utf-8", newline="") as f:
        f.write(result)
    print("Verified source SHA256:", digest)
    print("Patched source SHA256:", hashlib.sha256(a.output.read_bytes()).hexdigest())

if __name__ == "__main__":
    main()
