import json
import tempfile
import unittest
from pathlib import Path

from refanno.audit import PHASES
from tests.golden import run_scenario


class ManifestTests(unittest.TestCase):
    def test_manifest_records_resources_and_phases(self):
        with tempfile.TemporaryDirectory(prefix="refanno-manifest-") as temp:
            outdir = run_scenario(Path(temp), "single_exon")
            manifest = json.loads((outdir / "run_manifest.json").read_text())
        resources = manifest["resources"]
        for key in ("peak_rss_mb", "children_peak_rss_mb", "cpu_user_s", "cpu_sys_s", "nproc", "platform"):
            self.assertIn(key, resources)
        if resources["peak_rss_mb"] is not None:
            self.assertGreater(resources["peak_rss_mb"], 0)
        phases = manifest["phases_seconds"]
        self.assertEqual(list(phases), list(PHASES))
        self.assertTrue(all(value >= 0 for value in phases.values()))
        self.assertLessEqual(sum(phases.values()), manifest["duration_seconds"] + 1.0)
        self.assertGreater(phases["load_inputs"] + phases["bam_scan"], 0)


if __name__ == "__main__":
    unittest.main()
