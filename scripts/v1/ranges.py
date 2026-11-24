"""Compress comma-separated integers from stdin into a Slurm array spec of ranges (a-b,c,...)."""
import sys

ix = sorted({int(x) for x in sys.stdin.read().replace("\n", ",").split(",") if x.strip()})
out, i = [], 0
while i < len(ix):
    j = i
    while j + 1 < len(ix) and ix[j + 1] == ix[j] + 1:
        j += 1
    out.append(str(ix[i]) if i == j else f"{ix[i]}-{ix[j]}")
    i = j + 1
print(",".join(out))
