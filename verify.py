"""Check a plain-text pair covering and report exactly which pairs are absent."""
import argparse
from itertools import combinations
from pathlib import Path

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument("v", type=int)
parser.add_argument("k", type=int)
parser.add_argument("file", type=Path)
args = parser.parse_args()
points = set(range(1, args.v + 1))
blocks = set()
covered = set()
for line in args.file.read_text().splitlines():
    if not line.strip():
        continue
    block = tuple(sorted(map(int, line.split())))
    if len(block) != args.k or len(set(block)) != args.k or not set(block) <= points:
        raise SystemExit(f"Invalid block: {line}")
    if block in blocks:
        raise SystemExit(f"Duplicate block: {line}")
    blocks.add(block)
    covered.update(combinations(block, 2))

missing = sorted(set(combinations(sorted(points), 2)) - covered)
print(f"{len(blocks)} blocks, {len(covered)} pairs covered, {len(missing)} missing")
if missing:
    print("Missing pairs:", " ".join(f"{a}-{b}" for a, b in missing))
    raise SystemExit(1)
