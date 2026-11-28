import json
import tempfile
import unittest
from pathlib import Path

from bench.fetch_lib import download, load_config, sha256_file


class FetchLibTests(unittest.TestCase):
    def test_download_caches_by_sha256(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / "source.txt"
            source.write_text("hello bench\n")
            config = {"files": [{"name": "genome.fa.gz", "role": "genome", "url": f"file://{source}"},
                                {"name": "todo.txt", "role": "x", "status": "todo", "url": "file:///nonexistent"}]}
            config_path = root / "config.json"
            config_path.write_text(json.dumps(config))
            outdir = root / "data"
            manifest = download(load_config(config_path), outdir)
            self.assertEqual(list(manifest), ["genome.fa.gz"])
            self.assertEqual(manifest["genome.fa.gz"]["sha256"], sha256_file(source))
            self.assertTrue((outdir / "genome.fa.gz").is_file())
            cached = download(config, outdir)
            self.assertEqual(cached, manifest)
            source.write_text("changed\n")
            pinned = {"files": [{"name": "genome.fa.gz", "role": "genome", "url": f"file://{source}",
                                 "sha256": sha256_file(source)}]}
            refreshed = download(pinned, outdir)
            self.assertEqual(refreshed["genome.fa.gz"]["sha256"], sha256_file(source))
            self.assertNotEqual(refreshed["genome.fa.gz"]["sha256"], manifest["genome.fa.gz"]["sha256"])

    def test_mirror_selection_and_fallback(self):
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp)
            source = root / "source.txt"
            source.write_text("source\n")
            mirror = root / "mirror.txt"
            mirror.write_text("mirror\n")
            config = {"files": [{"name": "x.txt", "role": "x", "url": f"file://{source}",
                                 "mirror_url": f"file://{mirror}"}]}
            auto = download(config, root / "auto")
            self.assertEqual((root / "auto" / "x.txt").read_text(), "mirror\n")
            self.assertTrue(auto["x.txt"]["mirror"])
            self.assertEqual(auto["x.txt"]["source_url"], f"file://{source}")
            forced = download(config, root / "source", mirror="source")
            self.assertEqual((root / "source" / "x.txt").read_text(), "source\n")
            self.assertFalse(forced["x.txt"]["mirror"])
            with self.assertRaises(ValueError):
                download({"files": [{"name": "y.txt", "url": f"file://{source}"}]}, root / "ngdc", mirror="ngdc")
            broken = {"files": [{"name": "z.txt", "role": "x", "url": f"file://{source}",
                                 "mirror_url": "file:///nonexistent/mirror.txt"}]}
            fallback = download(broken, root / "fallback")
            self.assertEqual((root / "fallback" / "z.txt").read_text(), "source\n")
            self.assertFalse(fallback["z.txt"]["mirror"])


if __name__ == "__main__":
    unittest.main()
