#!/usr/bin/env python3
"""Independent stdlib-only verifier for all QOP-2FBA exact rational Farkas certificates (t=1..5)."""
import json
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "QOP-A727"))
from verify_farkas import verify_certificate


def main() -> int:
    here = Path(__file__).resolve().parent
    data = json.loads((here / "farkas_t1_to_t5.json").read_text(encoding="utf-8"))
    certs = data["certificates"]
    for cert in certs:
        ok, msg = verify_certificate(cert)
        if not ok:
            print(f"FAIL: {msg}", file=sys.stderr)
            return 1
    print(f"ALL PASSED: {len(certs)} exact rational Farkas certificates verified across t=1..5.")
    for row in data["summary"]:
        print(f"  t={row['t']} (d={row['d']}): LP lower bound n >= {row['lp_lower_bound']} (conjectured {row['conjectured']})")
    return 0


if __name__ == "__main__":
    sys.exit(main())
