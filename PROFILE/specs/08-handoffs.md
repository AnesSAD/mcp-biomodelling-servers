# 08 — Handoffs

Status: Accepted (2026-12-09)

## Purpose

Defines how models move between PROFILE and the other servers, with the
same integrity and provenance guarantees as the existing handoffs.

## Background

- `mcp_biomodelling_servers/handoff.py` defines versioned handoff manifests
  (`mcp-biomodelling-handoff`, schema version `1.0`). Artifacts have SHA-256
  checksums, and there is a provenance chain (`parent_manifest`).
  - `ServerName = Literal["NeKo", "MaBoSS", "PhysiCell"]`
  - `HandoffType = Literal["neko-to-maboss", "maboss-to-physicell"]`
  - Artifact roles include `maboss_bnd`, `maboss_cfg`, `maboss_result`.
- `mcp_biomodelling_servers/handoff_bundle.py` packs a manifest and its blobs
  into one transferable bundle, for hosts that sandbox each server. Release
  2.5.2 made this work: "make typed handoffs work on hosts that sandbox each
  server".
- MaBoSS exports only `maboss-to-physicell`, which requires a
  `target_cell_type` (`MaBoSS/server.py::export_maboss_handoff`). There is no
  handoff from MaBoSS to MaBoSS, or to anything other than PhysiCell.
- BioMASS uses a separate ODE handoff (`ode_handoff.py`).

## Proposal

### Into PROFILE: generic model from MaBoSS

- A new handoff type, `maboss-to-profile`: the MaBoSS `.bnd`/`.cfg` plus
  provenance (NeKo ancestry if present). It needs no PhysiCell-specific
  fields.
- A new MaBoSS tool or option to export it. Either `export_maboss_handoff`
  gains a target, or there is a new `export_maboss_profile_handoff` (see
  decision 1).
- PROFILE verifies checksums and keeps the manifest as the model's parent.

### Out of PROFILE: a patient-specific model

Two targets:

1. **To PhysiCell** (`profile-to-physicell`, or the existing
   `maboss-to-physicell` type produced by PROFILE). It carries the
   personalized `.bnd`/`.cfg`. Its provenance records the generic model's
   manifest, the patient ID, the profile names and hashes, the personalization
   parameters, and the treatment, if any. The patient ID is a cohort
   identifier (e.g. a TCGA barcode), not personal data. Still, the export
   says so explicitly, and it can be replaced with a pseudonym (decision 3).
2. **To MaBoSS** (`profile-to-maboss`): to inspect or edit one patient's model
   with the MaBoSS tools.

### Code changes outside `PROFILE/`

- `handoff.py`: add `"PROFILE"` to `ServerName` and the new types to
  `HandoffType`. Add a manifest class for each new type, plus an artifact role
  for the profile CSV if profiles are shipped (decision 2).
- `handoff_bundle.py`: a bundle class for each new type.
- `MaBoSS/server.py`: the export to PROFILE, and the import of
  `profile-to-maboss`.
- `PhysiCell`: accept the PROFILE-produced type, unless decision 4 reuses
  `maboss-to-physicell`.
- Cross-server tests: `tests/test_handoff_contracts.py`,
  `tests/test_handoff_bundles.py`.

## Implementation notes

### The check of decision 4: the fallback applies

The `maboss-to-physicell` schema cannot carry PROFILE's provenance: it rejects
unknown fields and requires MaBoSS as the producer of the manifest and of its
files. Declaring PROFILE's files as MaBoSS's would be false provenance. So the
fallback of decision 4 is implemented: a **`profile-to-physicell`** type, which
PhysiCell's `import_maboss_handoff` accepts next to `maboss-to-physicell`.

### Manifest types

| Type | Producer -> consumer | Content |
|---|---|---|
| `maboss-to-profile` | MaBoSS `export_maboss_profile_handoff` -> PROFILE `import_maboss_handoff` | BND/CFG, readouts, NeKo parent and ancestry |
| `profile-to-maboss` | PROFILE `export_patient_model` -> MaBoSS `import_profile_handoff` | BND/CFG, `personalization`, `maboss-to-profile` parent |
| `profile-to-physicell` | PROFILE `export_patient_model` -> PhysiCell `import_maboss_handoff` | as above, plus `target` and `simulation` parameters |

* `PersonalizationRecord`: patient ID and its kind (`cohort_identifier` or
  `pseudonym`), generic model revision, profile names/kinds/hashes,
  `rate_factor`, `reset_inputs_to`, treatment, applied changes, skipped values.
* The parent of a patient model is the generic model's `maboss-to-profile`
  manifest, if it had one. Lineage is NeKo, then MaBoSS. A model loaded with
  `load_model` gives a manifest without a parent.
* All three use schema `2.1` (model revision, readouts, source ancestry). The
  model revision is computed from the written files, as a consumer computes it.
* PhysiCell copies the patient manifest, BND and CFG. It does not copy the
  parent manifests; their lineage and ancestry are embedded in the copy.

### Beyond the proposal

* `export_patient_model(format="bnd_cfg")` writes a `.provenance.json` with the
  same personalization record.
* A MaBoSS re-export of an imported patient model records `patient_model`
  (personalization, PROFILE session, manifest digest, whether the model changed)
  in the `maboss-to-physicell` manifest. That manifest does not carry the NeKo
  or MaBoSS lineage that preceded PROFILE; the digest points to the manifest
  that does.
* `export_maboss_profile_handoff` refuses an imported patient model, which
  would otherwise be personalized twice.
* A pseudonym is random (a hash of a known barcode is reversible) and stable for
  a patient within a session. The export is refused if the original ID appears
  in the artifact prefix, biological context or treatment name.
* PROFILE has its own `export_handoff_bundle`.
* Readout definitions of a MaBoSS model are carried into patient models; the
  load report warns that personalization treats readout nodes like other nodes.

### Limits

* Written `.cfg` files keep the generic model's simulation settings, not those
  of a cohort run or screen. The same settings and seed reproduce its results.
* A model converted from BNET without `$u_X`/`$d_X` parameters can only receive
  initial states; mutants and rates are listed as skipped.

## Decisions

1. **Export from MaBoSS to PROFILE.** **Decided (2026-12-09):** a new MaBoSS tool,
   `export_maboss_profile_handoff`; `export_maboss_handoff` is unchanged.
2. **Profile data in patient exports.** **Decided (2026-12-09):** no. Exports carry
   only profile hashes and the list of changes applied to the patient.
3. **Patient identifiers.** **Decided (2026-12-09):** the original ID is kept by
   default; a `pseudonymize=true` option replaces it.
4. **PhysiCell target type.** **Decided (2026-12-09):** PROFILE produces a standard
   `maboss-to-physicell` manifest with extra provenance fields, so PhysiCell
   needs no change. If the schema cannot carry the extra provenance, fall back
   to a new `profile-to-physicell` type; this is checked at the start of
   development.
5. **`profile-to-maboss` in V1.** **Decided (2026-12-09):** yes.

## Out of scope

Handoffs with NeKo or BioMASS.
