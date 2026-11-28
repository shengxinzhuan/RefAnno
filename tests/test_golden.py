import json
import tempfile
import unittest
from pathlib import Path

from tests.golden import SCENARIOS, compare, fingerprint, run_scenario

GOLDEN_DIR = Path(__file__).resolve().parent / "golden"


class GoldenTests(unittest.TestCase):
    def test_default_outputs_match_golden(self):
        for name in SCENARIOS:
            with self.subTest(scenario=name):
                expected = json.loads((GOLDEN_DIR / f"{name}.json").read_text())
                with tempfile.TemporaryDirectory(prefix="refanno-golden-") as temp:
                    outdir = run_scenario(Path(temp), name)
                    actual = fingerprint(outdir, expected["report_columns"])
                problems = compare(expected, actual)
                self.assertEqual(problems, [], "\n".join(problems) +
                                 "\n\n若为有意变更，运行 python -m tests.update_golden 更新基线并在提交中说明。")


if __name__ == "__main__":
    unittest.main()
