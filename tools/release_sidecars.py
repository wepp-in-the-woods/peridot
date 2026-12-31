"""Attach or verify executable metadata in a staged WEPPpy Peridot release."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import tempfile
import tomllib

SOURCE = Path(__file__).resolve().parents[1]
REPOSITORY = "https://github.com/wepp-in-the-woods/peridot"
SCHEMA = "peridot-binary-release-metadata-v1"
TARGETS = ("x86_64-unknown-linux-gnu", "aarch64-apple-darwin", "x86_64-pc-windows-msvc")

# Capabilities of the four distributed programs, independent of run settings.
WATERSHED = {
    "hillslope_slope_format": "2023.3",
    "watershed_parquet_supported": True,
    "bieger2015_widths_supported": True,
    "skip_flowpaths_supported": True,
    "variable_width_mofe_supported": False,
    "variable_width_mofe_profiles": [],
}
FEATURES = {
    "abstract_watershed": {
        **WATERSHED,
        "terrain_backend": "topaz",
        "channel_order": "topaz_d8_v1",
        "representative_flowpath_supported": False,
    },
    "wbt_abstract_watershed": {
        **WATERSHED,
        "terrain_backend": "wbt",
        "representative_flowpath_supported": True,
    },
    "sub_fields_abstraction": {
        "terrain_backend": "wbt",
        "field_csv_supported": True,
        "field_id_raster_supported": True,
    },
    "subfield_channel_connectivity": {
        "terrain_backend": "wbt",
        "connectivity_report_version": 1,
        "subfield_detail_version": 1,
    },
}


def encode(value):
    return (json.dumps(value, indent=2, sort_keys=True, allow_nan=False) + "\n").encode()


def unique_keys(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate release manifest key")
    return obj


def replace(path, data):
    with tempfile.NamedTemporaryFile(dir=path.parent, delete=False) as tmp:
        tmp.write(data)
    pending = Path(tmp.name)
    try:
        pending.chmod(0o644)
        pending.replace(path)
    finally:
        pending.unlink(missing_ok=True)


def source_identity():
    commit = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=SOURCE, text=True).strip()
    lock = hashlib.sha256((SOURCE / "Cargo.lock").read_bytes()).hexdigest()
    package = tomllib.loads((SOURCE / "Cargo.toml").read_text(encoding="utf-8"))["package"]
    return commit, lock, package


def process(root, *, stage=False):
    manifest = root / "release.json"
    folder = root / "bin"
    if manifest.is_symlink() or folder.is_symlink():
        raise ValueError("use a real staging directory and manifest")
    release = json.loads(manifest.read_text(encoding="utf-8"), object_pairs_hook=unique_keys)
    commit, lock, package = source_identity()
    if (release["source_repository"], release["source_commit"], release["cargo_lock_sha256"]) != (
        REPOSITORY, commit, lock
    ):
        raise ValueError("release does not match this Peridot checkout or Cargo.lock")
    if not isinstance(release["rustc"], str) or not release["rustc"].startswith("rustc "):
        raise ValueError("missing compiler identity")
    records = release["binaries"]
    if not isinstance(records, dict) or set(records) != set(FEATURES):
        raise ValueError("expected all four Peridot executables")
    extra = {}
    if "target" in release:
        if release["target"] not in TARGETS:
            raise ValueError("unknown native target")
        extra["target"] = release["target"]
    if "source_sha256" in release:
        if not re.fullmatch("[0-9a-f]{64}", release["source_sha256"]):
            raise ValueError("invalid source archive digest")
        extra["source_sha256"] = release["source_sha256"]
    suffix = ".exe" if release.get("target") == "x86_64-pc-windows-msvc" else ""
    outputs = {}
    for name, features in FEATURES.items():
        binary = folder / (name + suffix)
        sidecar = folder / (binary.name + ".json")
        if binary.is_symlink() or not binary.is_file() or not os.access(binary, os.X_OK):
            raise ValueError(f"invalid executable {binary}")
        record = records[name]
        with binary.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if digest != record["sha256"]:
            raise ValueError(f"binary hash mismatch for {name}")
        version = record["version"]
        if not re.fullmatch(r"peridot " + re.escape(package["version"]) + r" \(built [^)]+\)", version):
            raise ValueError(f"unexpected version for {name}")
        data = encode({
            "schema": SCHEMA,
            "binary_name": binary.name,
            "binary_role": name,
            "package_version": package["version"],
            "version": version,
            "license": package["license"],
            "source_repo": REPOSITORY.removeprefix("https://github.com/"),
            "source_commit": commit,
            "cargo_lock_sha256": lock,
            "rustc": release["rustc"],
            "size_bytes": binary.stat().st_size,
            "sha256": digest,
            "features": features,
            **extra,
        })
        expected = hashlib.sha256(data).hexdigest()
        if stage:
            outputs[sidecar] = data
            record["sidecar_sha256"] = expected
        elif (sidecar.is_symlink() or not sidecar.is_file()
              or record.get("sidecar_sha256") != expected or sidecar.read_bytes() != data):
            raise ValueError(f"missing or inconsistent metadata for {name}")
    if stage:
        # Validate the entire input before writing. Publish the inventory last.
        for path, data in outputs.items():
            replace(path, data)
        replace(manifest, encode(release))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("command", choices=("stage", "check"))
    parser.add_argument("root", type=Path, help="release directory containing release.json and bin/")
    args = parser.parse_args()
    try:
        process(args.root, stage=args.command == "stage")
    except (OSError, KeyError, TypeError, ValueError, subprocess.CalledProcessError) as error:
        raise SystemExit(f"Peridot metadata {args.command} failed: {error}") from error
