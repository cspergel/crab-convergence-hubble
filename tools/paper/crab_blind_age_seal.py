"""Draw the sealed blinding values for the Crab blind age analysis (docs/research/2026-12-01-crab-blind-age-protocol.md).

    python -I tools/paper/crab_blind_age_seal.py <sealed json path> [--followup-a]

Writes f1, f2, f3 (uniform in [0.85, 1.15]) and o2 (uniform in [-60, 60] yr) from the operating system's random source,
and prints nothing about them. With --followup-a it instead draws Follow-up A's hidden proper-motion offset
dmux, dmuy (each uniform in [-1.5, 1.5] mas/yr; crab_blind_age_pulsar.py). It refuses to overwrite an existing file, so the draw happens once. The analysis
(crab_blind_age.py) reads the file; with CRAB_UNBLIND=1 it ignores it (factors 1, offset 0).
"""
import json
import secrets
import sys
from pathlib import Path


def draw():
    u = lambda: secrets.randbelow(10 ** 9) / 10 ** 9
    return {"f1": 0.85 + 0.30 * u(), "f2": 0.85 + 0.30 * u(), "f3": 0.85 + 0.30 * u(), "o2": -60 + 120 * u()}


if __name__ == "__main__":
    p = Path(sys.argv[1])
    if p.exists():
        sys.exit(f"{p} exists: the draw is made once")
    p.parent.mkdir(parents=True, exist_ok=True)
    if "--followup-a" in sys.argv[2:]:
        u = lambda: secrets.randbelow(10 ** 9) / 10 ** 9
        p.write_text(json.dumps({"dmux": -1.5 + 3.0 * u(), "dmuy": -1.5 + 3.0 * u()}))
    else:
        p.write_text(json.dumps(draw()))
    print(f"sealed values written to {p} (not shown)")
