"""Run with python3 -B tools/test_release_sidecars.py."""

import hashlib
import json
from pathlib import Path
import tempfile
import unittest

import release_sidecars as metadata


class Sidecars(unittest.TestCase):
    def setUp(self):
        scratch = tempfile.TemporaryDirectory()
        self.addCleanup(scratch.cleanup)
        self.root = Path(scratch.name)
        self.bin = self.root / "bin"
        self.bin.mkdir()
        self.manifest = self.root / "release.json"
        commit, lock, package = metadata.source_identity()
        self.records = {}
        for name in metadata.FEATURES:
            path = self.bin / name
            path.write_bytes(name.encode())
            path.chmod(0o755)
            self.records[name] = {
                "version": f"peridot {package['version']} (built 2026-12-31T00:00:00Z)",
                "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
            }
        self.release = {
            "source_repository": metadata.REPOSITORY,
            "cargo_lock_sha256": lock,
            "source_commit": commit,
            "rustc": "rustc test",
            "binaries": self.records,
        }
        self.manifest.write_bytes(metadata.encode(self.release))
        self.wbt = self.bin / "wbt_abstract_watershed.json"

    def test_repeatable_complete_set(self):
        metadata.process(self.root, stage=True)
        metadata.process(self.root)
        snapshot = self.manifest.read_bytes()
        self.assertEqual(len(list(self.bin.glob("*.json"))), 4)
        wbt = json.loads(self.wbt.read_bytes())["features"]
        topaz = json.loads((self.bin / "abstract_watershed.json").read_bytes())["features"]
        self.assertEqual(topaz["channel_order"], "topaz_d8_v1")
        self.assertNotIn("channel_order", wbt)
        self.assertTrue(wbt["representative_flowpath_supported"])
        self.assertIs(wbt["variable_width_mofe_supported"], False)
        self.assertEqual(wbt["variable_width_mofe_profiles"], [])
        metadata.process(self.root, stage=True)
        self.assertEqual(self.manifest.read_bytes(), snapshot)

    def test_bad_input_leaves_stage_untouched(self):
        (self.bin / "subfield_channel_connectivity").write_bytes(b"stale")
        with self.assertRaisesRegex(ValueError, "binary hash"):
            metadata.process(self.root, stage=True)
        self.assertFalse(any(self.bin.glob("*.json")))
        self.assertEqual(json.loads(self.manifest.read_bytes()), self.release)

    def test_wrong_source_and_duplicate_keys(self):
        self.release["source_commit"] = "0" * 40
        self.manifest.write_bytes(metadata.encode(self.release))
        with self.assertRaisesRegex(ValueError, "checkout"):
            metadata.process(self.root, stage=True)
        self.manifest.write_text('{"binaries": {}, "binaries": {}}')
        with self.assertRaisesRegex(ValueError, "duplicate"):
            metadata.process(self.root, stage=True)

    def test_missing_swapped_and_falsely_advertised(self):
        metadata.process(self.root, stage=True)
        original = self.wbt.read_bytes()
        self.wbt.unlink()
        with self.assertRaisesRegex(ValueError, "metadata"):
            metadata.process(self.root)
        self.wbt.write_bytes((self.bin / "abstract_watershed.json").read_bytes())
        with self.assertRaisesRegex(ValueError, "metadata"):
            metadata.process(self.root)
        forged = json.loads(original)
        forged["features"]["variable_width_mofe_supported"] = True
        self.wbt.write_bytes(metadata.encode(forged))
        release = json.loads(self.manifest.read_bytes())
        release["binaries"]["wbt_abstract_watershed"]["sidecar_sha256"] = hashlib.sha256(
            self.wbt.read_bytes()
        ).hexdigest()
        self.manifest.write_bytes(metadata.encode(release))
        with self.assertRaisesRegex(ValueError, "metadata"):
            metadata.process(self.root)


if __name__ == "__main__":
    unittest.main()
