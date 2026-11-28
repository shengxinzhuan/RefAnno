"""Regenerate golden fingerprints: python -m tests.update_golden"""
import json
import tempfile
from pathlib import Path

from tests.golden import SCENARIOS, fingerprint, run_scenario

GOLDEN = Path(__file__).resolve().parent / "golden"


def main():
    GOLDEN.mkdir(exist_ok=True)
    for name in SCENARIOS:
        with tempfile.TemporaryDirectory(prefix="refanno-golden-") as temp:
            outdir = run_scenario(Path(temp), name)
            data = fingerprint(outdir)
        (GOLDEN / f"{name}.json").write_text(json.dumps(data, ensure_ascii=False, indent=2, sort_keys=True) + "\n")
        print(f"wrote {GOLDEN / f'{name}.json'}")


if __name__ == "__main__":
    main()
