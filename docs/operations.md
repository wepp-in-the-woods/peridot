# Peridot Operations Runbook
> Operational checks for running Peridot watershed and sub-field abstraction safely.

## Scope

This runbook covers local or WEPPpy-hosted execution of Peridot binaries. It is documentation-only and does not change runtime behavior.

## Preflight Checklist

Before running watershed abstraction:

- Confirm the run directory is writable.
- Confirm the expected input layout exists under `dem/topaz/` or `dem/wbt/`.
- Confirm `dem/wbt/discha.tif` or `dem/wbt/discha.vrt` exists before using `--representative-flowpath`.
- Confirm the caller is prepared for Peridot to delete and recreate `watershed/`.
- Decide whether full flowpath export is required; use `--skip-flowpaths` or `--representative-flowpath` for workflows that do not consume per-pixel flowpaths.

Before running sub-field abstraction:

- Confirm WBT watershed inputs exist.
- Confirm the field-boundary raster exists, defaulting to `ag_fields/field_boundaries.tif`.
- Confirm the caller is prepared for Peridot to delete and recreate the configured output directory, defaulting to `ag_fields/sub_fields/`.

## Standard Commands

TOPAZ input mode:

```bash
RUST_LOG=info ./target/release/abstract_watershed /path/to/run \
  --ncpu 8 --max-points 30 --clip-hillslopes --clip-hillslope-length 300
```

WBT input mode:

```bash
RUST_LOG=info ./target/release/wbt_abstract_watershed /path/to/run \
  --ncpu 8 --max-points 30 --bieger2015-widths
```

WBT representative-flowpath mode:

```bash
RUST_LOG=info ./target/release/wbt_abstract_watershed /path/to/run \
  --ncpu 8 --max-points 30 --representative-flowpath
```

Sub-field mode:

```bash
RUST_LOG=info ./target/release/sub_fields_abstraction /path/to/run \
  --ncpu 8 --max-points 30 \
  --sub-field-min-area-threshold-m2 500 \
  --field-raster ag_fields/field_boundaries.tif \
  --output-dir ag_fields/sub_fields
```

## Post-Run Validation

Treat non-zero process status as a failed abstraction. Still validate required outputs after a zero exit status so deployment-specific expectations and downstream post-processing assumptions are checked explicitly.

Minimum watershed validation:

```bash
run=/path/to/run

test -s "$run/watershed/README.md"
test -s "$run/watershed/channels.parquet"
test -s "$run/watershed/hillslopes.parquet"
test -s "$run/watershed/slope_files/channels.slp"
test -s "$run/watershed/channels.geojson"
test -s "$run/watershed/network.txt"
find "$run/watershed/slope_files/hillslopes" -type f -name 'hill_*.slp' -print -quit | grep -q .
```

If full flowpaths were requested, also validate:

```bash
test -s "$run/watershed/flowpaths.parquet"
find "$run/watershed/slope_files/flowpaths" -type f -name 'fps_*.slps' -print -quit | grep -q .
```

If `--skip-flowpaths` or `--representative-flowpath` was used, `flowpaths.parquet` and `fps_*.slps` are expected to be absent.

Minimum sub-field validation:

```bash
run=/path/to/run
out="$run/ag_fields/sub_fields"

test -s "$out/sub_field_id_map.tif"
test -s "$out/fields.csv"
test -s "$out/field_flowpaths.csv"
find "$out/slope_files" -maxdepth 1 -type f -name 'field_*_*.slp' -print -quit | grep -q .
find "$out/slope_files/flowpaths" -type f -name 'field_*_*.slps' -print -quit | grep -q .
```

## Failure Signatures

| Symptom | Likely cause | Operator action |
| --- | --- | --- |
| Panic mentioning missing raster or `unwrap()` | Required input is missing or unreadable. | Check input layout and file permissions. |
| Panic or failure when representative mode starts | `dem/wbt/discha` is missing or incompatible. | Regenerate WBT distance-to-channel output or run without `--representative-flowpath`. |
| `watershed/README.md` missing after command exits | Abstraction did not complete successfully or output validation found an incomplete run. | Treat the run as failed; inspect logs and required inputs. |
| `flowpaths.parquet` missing | Flowpaths were skipped or representative mode was used, or full export failed. | Check generated manifest flags; require flowpath output only when `skip_flowpaths=false` and `representative_flowpath=false`. |
| Process killed by the OS or container runtime | Peak memory exceeded available limits, often during full flowpath expansion/export. | Re-run with `--skip-flowpaths` if consumers do not require flowpaths, or evaluate `--representative-flowpath` for WBT workflows. |
| Empty or implausible channels/hillslopes | Upstream delineation or network table mismatch. | Revalidate `subwta`, `flovec`, and network inputs before rerunning Peridot. |
| Sub-field CSVs missing | Field raster missing, no retained intersections, or output write failure. | Check `--field-raster`, threshold, and output directory permissions. |

## Current Error Boundary

The watershed CLI entrypoints return the underlying abstraction `io::Result<()>`. Propagated write-stage errors therefore return non-zero. Many missing-input cases still fail by panic because raster and network reads use explicit `unwrap()` calls; those failures also normally return non-zero.

Operational automation should combine process status with the post-run validation checks above. Missing required outputs remain authoritative failure evidence even if a caller did not capture process status.

## Deployment Notes for WEPPpy

Every commit requires a paired WEPPpy release, including documentation, tests and merge commits. The author owns this step. The crate version can stay the same across many changes, so matching behavior or version numbers cannot establish provenance.

From a clean, committed Peridot checkout with the committed Cargo.lock, set WEPPPY to the WEPPpy task worktree and run the following commands.

```bash
cargo test --target-dir target/release-check --release --locked --test wbt_bieger_width
python3 "$WEPPPY/tools/peridot_release.py" install "$PWD"
python3 "$WEPPPY/tools/peridot_release.py" check --source "$PWD"
```

Use a separate test target because this repository tracks two historical binaries in target/release. Never copy them into WEPPpy. The installer builds all four from source in a fresh target and records the Cargo.lock digest.

Follow WEPPpy docs/dev-notes/peridot-release.md for container and generated-output checks. Commit all four executables and release.json together in WEPPpy. Include both commit IDs and validation evidence in the handoff. Repeat for the final main SHA after a merge. Report blocked publication explicitly.

The read-only WEPPpy sync workflow checks the published WEPPpy master manifest on every main push. A failed check leaves the release open. After the paired update reaches master, rerun the check on current main. This workflow never writes to either repository.

## Escalation Boundaries

Escalate to a runtime package, not a docs-only patch, when any of these are required:

- changing CLI exit-code behavior,
- renaming or removing output columns,
- changing representative-flowpath selection,
- adding new required outputs,
- changing deletion/mutation behavior for output directories,
- altering WEPPpy orchestration or queue behavior.

## Centroid projection release and existing runs

The 2026-09-09 centroid correction replaces two-corner geographic interpolation in all metadata exports with per-point PROJ conversion. Use the complete WEPPpy release procedure above. The integer pixel/corner convention and schemas are unchanged. Reuse the existing PROJ/GDAL runtime dependencies.

Saved run tables are not migrated by installing binaries. Before repairing a run, preserve the previous metadata and generated inputs, regenerate abstraction through the normal workflow, and rebuild dependent location-based inputs (including WEPP soil preparation). Compare exported longitude/latitude against the source raster affine transform plus an independent CRS transformation. A successful binary invocation alone does not repair existing model inputs.

For the Portland incident, the raster sampler's separate corner-rounding behavior is not changed by this release. Never compensate for centroid displacement by changing bedrock raster classes.

## TOPAZ channel order and release provenance

The TOPAZ watershed reader follows the FLOVEC directions within each SUBWTA
channel from its only head to its tail. A disconnected or cyclic channel
fails with its ID. Single-cell channels retain one cell length. The WBT
backend has a separate ordering policy.

On the mdobre-scarce-belch fixture, sorting by relief gave channel 134
lengths from 619.706 to 771.443 m in 16 separate runs of the 27f4e19
release. Equal Float32 elevations inherited randomized hash iteration order.
The 20 cells form 15 axial and four diagonal 30 m steps, giving 619.706 m.
The channel length also affects adjacent hillslope geometry. Regenerate
the abstraction and dependent inputs to correct a saved run.

Run `cargo test --release --locked --test topaz_channel_order` with an isolated
target. To check repeatability, copy each mdobre fixture's dem directory into
fresh run directories and invoke `abstract_watershed RUN --skip-flowpaths
--ncpu N` with N of 1 and 4. Compare the entire watershed output directories.
Repeat without the skip flag on mdobre-scarce-belch.

The WEPPpy installer invokes `python3 tools/release_sidecars.py stage ROOT`
on the complete staged release, then `check ROOT` to verify exact metadata.
Each bin/NAME.json uses peridot-binary-release-metadata-v1 and binds the
program role, features, version, byte count and SHA-256 to the source
commit, Cargo.lock digest and compiler recorded in release.json.
The manifest includes each sidecar SHA-256. Only abstract_watershed
advertises channel_order = topaz_d8_v1. Run
`python3 -B tools/test_release_sidecars.py` for rejection and replay checks.
