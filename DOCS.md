Please see [sage.lazear.org/docs](sage.lazear.org) for up-to-date documentation!

---

# Sage-Glycoproteomics — Comprehensive Technical Reference

**Engine:** `sage-glycoproteomics` (**`v0.1.13` in progress**, Cargo version still `0.1.12` until release)  
**Author:** Richard David Shipman III ([ORCID: 0000-0003-4731-5563](https://orcid.org/0000-0003-4731-5563), ArborPath Software LLC)  
**AI-Assisted Engineering:** Google Antigravity (`Gemini 4 Hydrogen (Medium)`, `Gemini Helium (Medium)`), Google Orchestrator (`Gemini Neon High`)  
**Upstream Base:** [`lazear/sage`](https://github.com/lazear/sage) (`v0.15.0-beta.2`, commit `4a051b2`, Lazear, *J. Proteome Res.* 2023, DOI `10.1021/acs.jproteome.3c00486`)  
**License:** MIT (preserves upstream `Copyright (c) 2022 Michael Lazear` alongside `Copyright (c) 2026 Richard David Shipman III`)  
**Branch Model:** `main` mirrors upstream `lazear/sage` (`4a051b2`); `glycoproteomics` carries all intact glycoproteomics extensions.  

> **Upstream Documentation Note:** For standard unmodified proteomics search parameters (`database`, `quant`, `lfq_settings`, `tmt_settings`, cloud URLs `s3://`/`gs://`/`az://`, and baseline scoring), consult [sage.lazear.org/docs](https://sage.lazear.org/docs) linked at the top of this file. Everything below documents the **Sage-Glycoproteomics** architecture, CLI, configuration contract, glycan libraries, dissociation models, error control, unassigned spectra auditing, output schemas, pre-flight memory budgeting, and operational constraints in full technical detail.

---

## Table of Contents

1. [Architecture & Module Map](#1-architecture--module-map)
2. [Build Instructions & Test Suite](#2-build-instructions--test-suite)
3. [Command-Line Interface (CLI) Reference](#3-command-line-interface-cli-reference)
4. [Configuration Reference (`config.json`) & Validation Rules](#4-configuration-reference-configjson--validation-rules)
5. [Static Glycan Databases, Presets & Substituent Registry](#5-static-glycan-databases-presets--substituent-registry)
6. [Dissociation Modes, Oxonium Ions & Scoring Engine](#6-dissociation-modes-oxonium-ions--scoring-engine)
7. [Error Control: 10-Feature Fisher LDA & 2D Target-Decoy FDR](#7-error-control-10-feature-fisher-lda--2d-target-decoy-fdr)
8. [Unassigned Spectra List (`EXPERIMENTAL`)](#8-unassigned-spectra-list-experimental)
9. [Complete Output File Inventory & Schemas](#9-complete-output-file-inventory--schemas)
10. [Pre-Flight Memory Budgeting, Sequential Execution & Checkpointing](#10-pre-flight-memory-budgeting-sequential-execution--checkpointing)
11. [Experimental Governance & Promotion Criteria](#11-experimental-governance--promotion-criteria)
12. [Known Limitations, Empirical Notes & AI Usage Disclosure](#12-known-limitations-empirical-notes--ai-usage-disclosure)

---

## 1. Architecture & Module Map

**Sage-Glycoproteomics** extends upstream **Sage** strictly within additive modules under `crates/sage/src/glycan*` and `crates/sage-cli/src/*`. **Zero new external crate dependencies** are introduced beyond upstream Sage, and upstream `crates/sage/src/database.rs` remains untouched.

### 1.1 High-Level Search Pipeline

```text
mzML / MGF / Bruker .d
        │
        ▼
  [Preflight Budget]   ──► Estimate peptides, N/O pools, peak RSS vs SAGE_GLYCO_MEMORY_BUDGET_MB
        │                  (refuses predicted-OOM and semi_enzymatic explosions before allocation)
        ▼
  [Static Glycan DB]   ──► resolve_library(): built-in 647-row N+O+M6P DB, preset, or custom TSV
        │                  (SHA-256 checksum, GlyTouCan accessions, target vs NeuGc entrapment)
        ▼
  [Split Indexing]     ──► N-sequon peptides (N-X-[ST], N-X-C, cross-cleavage N-[KR]-[STC])
        │                  and O-site peptides (S/T) indexed separately with pool provenance
        ▼
  [Per-MS2 Triage]     ──► Dissociation mode dispatch (hcd/sce_hcd/cid/etd/ai_etd/ethcd/etcid/
        │                  timstof_pasef/auto) + 18-plex oxonium triage + N-core bleed gate
        ▼
  [Vectorized Lookup]  ──► M_target = M_neutral - M_glycan (with monoisotope_offset >= 0)
        │                  + Y-ion complementary pre-filter (bypassed when c/z evidence exists)
        ▼
  [Scoring & Localiz.] ──► Backbone b/y and/or c/z• + Y-ion ladder + neutral losses + MS1 envelope
        │                  + oxonium isomer ratios (138/144) + site localization (Level1-Level3)
        ▼
  [2-Pass LDA & 2D FDR]──► 10-feature diagonal Fisher LDA (neutral median missing-MS1 imputation)
        │                  + empirical D/T 2D FDR (deterministic tie-breaking) + [FDR_DIAG]
        ▼
  [Writers & Provenance]─► results.sage_glycoproteomics.tsv (50 cols)
                           matched_ions.tsv | open_pass2.tsv | glycan_composition_summary.csv
                           unassigned_spectra.tsv (29 cols) + unassigned_summary.json (opt-in)
                           results.sage.tsv + site_occupancy_summary.csv (opt-in)
                           glyco_checkpoint.json | run_metadata.json
```

### 1.2 Core Crate Modules (`crates/sage/src/`)

| Path | Primary Responsibility |
| :--- | :--- |
| `crates/sage/src/glycan.rs` | Top-level intact glycopeptide search orchestrator: `GlycanMode`, `GlycanSearchParameters`, `GlycanPSMRecord`, `search_spectrum_with_ms1`, N/O candidate evaluation, and matched-ion reporting. |
| `crates/sage/src/glycan/triage.rs` | `DissociationMode` (9 modes + `as_str()` / `from_str_mode()`), 18-plex `DIAGNOSTIC_OXONIUM_IONS_18PLEX`, `OXONIUM_PHOSPHO_HEX` (`243.0269`), and `resolve_dissociation_mode()` for `auto` dispatch. |
| `crates/sage/src/glycan/substituents.rs` | Table-driven `REGISTRY` (`8` entries: `Hex`, `HexNAc`, `Fuc`, `NeuAc`, `NeuGc`, `Xyl`, `Pho`, `Sulf`), aliases (`Ph`/`P` → `Pho`), concise single-letter parser, canonical formatter, and `CompositionParseError`. |
| `crates/sage/src/glycan/composition.rs` | `GlycanComposition` representation, monoisotopic mass bookkeeping, N/O/truncated/entrapment checks, N-core bleed gating (`Hex >= 3 && HexNAc >= 4`), and offset-anchored `ElementalFormula::isotope_envelope_shifted()` (`M + iso_rung`). |
| `crates/sage/src/glycan/library.rs` | `GlycanLibraryConfig`, `resolve_library()`, built-in `default_glycan_database.tsv` (`647` rows), `human_serum` (`344`), and `11` curated Tree-of-Life static TSV presets (`mammalian_nonhuman`, `fish_amphibian`, `avian`, `viral`, `plant`, `bacterial`, `archaeal`, `insect`, `nematode`, `protist_algal`, `fungal`) with `tree_of_life_manifest.json`, custom 2-col and 8-col TSV loader, strict role/linkage validation, deterministic sorting with stable `entry_id`, and SHA-256 verification. |
| `crates/sage/src/glycan/candidates.rs` | `YComplementaryIndex` and vectorized precursor mass-offset candidate lookup (`M_neutral - M_glycan`). |
| `crates/sage/src/glycan/scoring.rs` | Windowed peak filtering, core `Y`-ion ladder scoring, complementary `b_i + y_{n-i}` cleavage-pair scoring, `c`/`z•` normalization, and MS1 composition-aware isotope envelope cosine scoring. |
| `crates/sage/src/glycan/localization.rs` | Site-level localization scoring (`localization_prob`, `Level1`–`Level3`), pool-constrained Core-1 O-site selection, `N+O` non-sequon S/T preference over sequon `ni+2`, pairwise di-O gating (`glycan_count >= 2 && OLinked`), and explicit `"Decoy"` / `"JunctionUnlocalized"` labels. |
| `crates/sage/src/glycan/fdr.rs` | 2-pass standardized 10-feature diagonal Fisher LDA (`decoy_p98` Pass-1 initialization, neutral median imputation for missing MS1 cosines), per-scan randomized `C13`-safe `+[5.5, 30.0) Da` decoy `Y`-ion shifting support, deterministic tie-breaking (`scan` → `peptide` → `glycan_composition`), occupancy-stratified pooling, standard empirical `D/T` 2D peptide/glycan q-values, `[FDR_DIAG]` debug tracing, and `FdrAuditReport`. |
| `crates/sage/src/glycan/open_search.rs` | Pass-2 open-delta search for unidentified oxonium-positive spectra, preserving real `dissociation_mode` and disambiguating the `0.0095 Da` `Pho` (`79.9663 Da`) vs `Sulf` (`79.9568 Da`) mass split. |
| `crates/sage/src/glycan/preflight.rs` | `ProteomeStats`, `PreflightVerdict`, `PreflightEstimate`, `estimate_search_budget()`, memory ceiling resolution (`SAGE_GLYCO_MEMORY_BUDGET_MB` or 75% host RAM via `sysinfo 0.29`), and unsupported-modification warnings. |
| `crates/sage/src/glycan/unassigned.rs` | `EarlyGateOutcome`, `UnassignedCategory` (`8` mutually exclusive variants), `GlycanTier` (`G0–G3`), `PeptideTier` (`P0–P3`), `SignalObservability`, `FragmentFamilies::resolve_for_regime`, `AttachmentClass`, `KillingGate`, `CauseCode`, `NearMissCandidate`, `UnassignedEvidence`, pure `classify()`, `UnassignedRow::from_evidence`, `FalseEvidenceControl`, `jeffreys_rate_ceil_5dp()`, and `DenominatorSummary`. |

### 1.3 CLI Crate Modules (`crates/sage-cli/src/`)

| Path | Primary Responsibility |
| :--- | :--- |
| `crates/sage-cli/src/main.rs` | `clap` CLI definition, Rayon thread pool stack-size setup (`--stack-size`, default `2 MiB`), `--batch-size` default (`num_cpus / 2`), `--resume`, telemetry opt-out flag, and runner dispatch. |
| `crates/sage-cli/src/input.rs` | `Input`, `GlycanOptions`, strict `#[serde(deny_unknown_fields)]` and recursive `validate_unknown_keys()`, `validate_glycan_options()`, incompatible base-Sage flag checks, and `From<GlycanOptions> for GlycanSearchParameters`. |
| `crates/sage-cli/src/runner.rs` | End-to-end execution, FASTA/contaminant merging, split N/O database preparation, progress logging (every `2,000` spectra), throughput timing, optional unoccupied base-Sage pass, TSV/CSV/JSON writers, and `run_metadata.json` provenance serialization. |
| `crates/sage-cli/src/unassigned_writer.rs` | Streaming, scan-sorted, per-`(file, regime)` writer for `results.sage_glycoproteomics.unassigned_spectra.tsv` (`29` columns) and `results.sage_glycoproteomics.unassigned_summary.json`. |
| `crates/sage-cli/src/checkpoint.rs` | Atomic multi-file progress checkpointing (`glyco_checkpoint.json`) backing `--resume`. |
| `crates/sage-cli/src/output.rs` | Upstream Sage TSV/Parquet writer utilities. |
| `crates/sage-cli/src/telemetry.rs` | Upstream Sage telemetry module (**disabled by default** in `Sage-Glycoproteomics`; `--disable-telemetry-i-dont-want-to-improve-sage` retained as a compatibility no-op). |

---

## 2. Build Instructions & Test Suite

Requires a stable Rust toolchain (with `cargo`).

```bash
# Run full unit + integration test suite (228 tests across workspace)
cargo test --release -j 4

# Build optimized release binaries
cargo build --release -j 4
```

Compiled binaries:
- `target/release/sage-glycoproteomics` — primary intact glycoproteomics + proteomics binary
- `target/release/sage` — upstream-compatible binary alias

For memory- or CPU-constrained hosts, cap Rayon threads at runtime:

```bash
RAYON_NUM_THREADS=2 target/release/sage-glycoproteomics config.json sample.mzML --glycan --batch-size 1 --disable-telemetry-i-dont-want-to-improve-sage -o output_dir/
```

---

## 3. Command-Line Interface (CLI) Reference

Usage:

```text
sage-glycoproteomics [OPTIONS] <PARAMETERS> [MZML_PATHS]...
```

### 3.1 Positional Arguments

| Argument | Description |
| :--- | :--- |
| `<PARAMETERS>` | Required path to JSON configuration file (`config.json`). |
| `[MZML_PATHS]...` | One or more `.mzML`, `.mgf`, or Bruker `.d` paths; overrides `mzml_paths` in `config.json`. |

### 3.2 Core & Glycoproteomics Flags

| Flag | Value / Default | Description |
| :--- | :--- | :--- |
| `-f, --fasta <PATH>` | optional | Overrides `database.fasta` in `config.json`. |
| `-o, --output_directory <DIR>` | optional | Overrides `output_directory` in `config.json`. |
| `--batch-size <N>` | integer `>= 1` (`cpus / 2`) | Number of raw files processed concurrently. Use `--batch-size 1` for sequential low-RAM runs. |
| `--stack-size <MIB>` | integer `>= 1` (`2`) | Rayon worker thread stack size in MiB. |
| `--glycan` | flag | Enables intact glycopeptide search and diagnostic oxonium triage. |
| `--fragmentation <MODE>` | string | Overrides `glycan.fragmentation_mode`. Accepted: `hcd`, `sce_hcd`, `cid`, `etd`, `ethcd`, `etcid`, or `[EXPERIMENTAL]` `ai_etd`, `timstof_pasef`, `auto`. |
| `--tolerance-1-k0 <F64>` | float (`0.05`) | `[EXPERIMENTAL]` Ion mobility `1/K0` tolerance window (`V*s/cm^2`) for `timstof_pasef` 4D de-chimerization. |
| `--glycan-db <PATH>` | file path | Overrides built-in glycan database with a custom static TSV (2-column or 8-column format). |
| `--contaminant-fasta <PATH>` | file path | Merges a contaminant FASTA (e.g., `cRAP.fasta`) prior to decoy generation. |
| `--max-glycans <1\|2>` | integer (`1`) | Maximum glycans per peptide. `2` enables `[EXPERIMENTAL]` multi-glycosite pairing. `3` is rejected as a hard error. |
| `--write-matched-ions` | flag | Writes `results.sage_glycoproteomics.matched_ions.tsv` (conflicts with `--no-write-matched-ions`). |
| `--no-write-matched-ions` | flag | Disables writing `matched_ions.tsv` to save disk space and I/O. |
| `--include-unoccupied` | flag | `[EXPERIMENTAL]` Runs base Sage on oxonium-negative / unmatched spectra to emit `results.sage.tsv` and `site_occupancy_summary.csv` (default: off). |
| `--no-include-unoccupied` | flag | Explicitly disables base Sage unoccupied-peptide search (already off by default in `--glycan` mode). |
| `--unassigned-spectra` | flag | `[EXPERIMENTAL]` Emits `results.sage_glycoproteomics.unassigned_spectra.tsv` and `results.sage_glycoproteomics.unassigned_summary.json` (default: off; hard error without `--glycan` or a `glycan` JSON section). |
| `--no-unassigned-spectra` | flag | Explicitly disables unassigned spectra output (default). |
| `--resume` | flag | Resumes a multi-file `--glycan` run from `glyco_checkpoint.json` in the output directory. |
| `--disable-telemetry-i-dont-want-to-improve-sage` | flag | Disables anonymous run telemetry (enabled by default; sends version, counts, runtime, OS, RAM, CPU count to `telemetry.lazear.org` — never sequences, identifications, or files). |

### 3.3 Base-Sage Flags Incompatible with `--glycan`

Passing any of the following together with `--glycan` fails loudly prior to search execution:
- `--parquet`
- `--write-pin`
- LFQ quantification enabled in `config.json` (`quant.lfq: true`)
- TMT/iTRAQ reporter-ion quantification enabled in `config.json` (`quant.tmt`)

---

## 4. Configuration Reference (`config.json`) & Validation Rules

### 4.1 Strict Validation Guarantees

1. **Unknown Key Rejection:** `#[serde(deny_unknown_fields)]` plus recursive `validate_unknown_keys()` rejects misspelled or unknown keys at every nesting level (e.g., `"unassigned_specta"` fails immediately with an explicit error) without modifying upstream `crates/sage/src/database.rs`.
2. **Tolerance Propagation:** Both `ppm` and `da` / `pct` tolerances (`precursor_tol_da`, `fragment_tol`) propagate cleanly without silent clamping.
3. **Hard Option Errors (`validate_glycan_options`):**
   - `max_glycans` must be `1` or `2` (`0` or `>= 3` fails loudly).
   - `unassigned_min_tier` must parse as one of `G0`, `G1`, `G2`, `G3` (case-insensitive).
   - `--unassigned-spectra` without `--glycan` or a `"glycan"` config block fails loudly.
   - Invalid `role` or `linkage_class` tokens in a custom glycan TSV raise `InvalidRole` / `InvalidLinkageClass`.
   - Unknown monosaccharide/substituent tokens in a composition string raise `CompositionParseError::UnknownToken` naming the token and byte offset.

### 4.2 Complete `"glycan"` Section Keys

| JSON Key | Type | Default | Status | Description |
| :--- | :--- | :--- | :--- | :--- |
| `mode` | string | `"n_linked"` | stable | Target linkage modality: `"n_linked"`, `"o_linked"`, or `"both"`. |
| `fragmentation_mode` | string | `"hcd"` | stable (except below) | `"hcd"`, `"sce_hcd"`, `"cid"`, `"etd"`, `"ethcd"`, `"etcid"`, or `[EXPERIMENTAL]` `"ai_etd"`, `"timstof_pasef"`, `"auto"`. |
| `min_oxonium_intensity` | f64 | `0.02` | stable | Minimum relative oxonium intensity as a fraction of spectrum base peak. |
| `require_core_fragments` | bool | `true` | stable | Require core peptide fragment evidence (`Y0`/`Y1` unless bypassed by `c`/`z` backbone evidence). |
| `min_fragment_score` | f64 | `5.0` | stable | Minimum intact peptide core fragment score. |
| `min_total_score` | f64 | `12.0` | stable | Minimum total spectral match hyperscore threshold. |
| `oxonium_triage` | bool | `true` | stable | Enable diagnostic oxonium ion pre-screening before candidate scoring. Set `false` for pure ETD or low-cutoff ion-trap CID. |
| `fdr_threshold` | f64 | `0.01` | stable | Joint peptide/glycan false discovery rate cutoff (`q_value <= fdr_threshold` and `glycan_q_value <= fdr_threshold`). |
| `tolerance_1_k0` | f64 | `0.05` | `EXPERIMENTAL` | Ion mobility `1/K0` window (`V*s/cm^2`) for `timstof_pasef` 4D precursor de-chimerization. |
| `library` | string | `"default"` | stable | Preset name (`"default"`, `"human_serum"`, `"plant"`, `"fungal"`, `"viral"`) or static TSV path. |
| `database` | string | `null` | stable | Alias for custom static glycan database TSV path (JSON alias: `glycan_database`). |
| `glycan_library` | object | `null` | stable | Structured library object: `preset`, `path`, optional `sha256`, `include_entrapment`. |
| `allow_sialic_loss` | bool | `false` | `EXPERIMENTAL` | Enable sialic-acid loss hypotheses (`composition - k * NeuAc`, `k = 1, 2`). |
| `allow_truncated_n_core` | bool | `false` | `EXPERIMENTAL` | Allow truncated N-glycan stubs (`Hex < 3` or `HexNAc < 2`) in `n_linked` mode. |
| `open_delta_search` | bool | `false` | `EXPERIMENTAL` | Run Pass-2 open-delta discovery on unidentified oxonium-positive spectra (output isolated to `open_pass2.tsv`). |
| `open_delta_window_da` | f64 | `300.0` | `EXPERIMENTAL` | Mass window (`Da`) for Pass-2 open-delta search. |
| `allow_neugc` | bool | `true` | stable | Treat `Neu5Gc`-containing compositions as biological targets where allowed by library role (`NeuGc` entrapment decoys remain separate when `role == "entrapment"`). |
| `max_glycans` | u8 | `1` | `EXPERIMENTAL` for `2` | Maximum glycans per peptide (`1` or `2`; `3` rejected). |
| `include_unoccupied` | bool | `false` | `EXPERIMENTAL` | Search oxonium-negative / unmatched spectra with base Sage to emit `results.sage.tsv` and `site_occupancy_summary.csv`. |
| `unassigned_spectra` | bool | `false` | `EXPERIMENTAL` | Emit `results.sage_glycoproteomics.unassigned_spectra.tsv` and `results.sage_glycoproteomics.unassigned_summary.json`. |
| `unassigned_min_tier` | string | `"G1"` | `EXPERIMENTAL` | Minimum `GlycanTier` included in the unassigned spectra TSV (`"G0"`, `"G1"`, `"G2"`, or `"G3"`). |
| `unassigned_decoy_control` | bool | `true` | `EXPERIMENTAL` | Enable `+11.0 Da` shifted-oxonium null control alongside entrapment/decoy reuse counting in `unassigned_summary.json`. |

### 4.3 Complete Minimal Example (`config.json`)

```json
{
  "database": {
    "fasta": "human_reviewed.fasta",
    "enzyme": { "cleave_at": "KR", "restrict": "P", "missed_cleavages": 2, "min_len": 5, "max_len": 50 },
    "static_mods": { "C": 57.021464 },
    "variable_mods": { "M": [15.994915] },
    "max_variable_mods": 1,
    "generate_decoys": true
  },
  "precursor_tol": { "ppm": [-10.0, 10.0] },
  "fragment_tol": { "ppm": [-20.0, 20.0] },
  "isotope_errors": [-1, 1],
  "deisotope": true,
  "glycan": {
    "mode": "n_linked",
    "library": "default",
    "fragmentation_mode": "sce_hcd",
    "oxonium_triage": true,
    "min_oxonium_intensity": 0.02,
    "require_core_fragments": true,
    "min_fragment_score": 5.0,
    "min_total_score": 12.0,
    "fdr_threshold": 0.01,
    "tolerance_1_k0": 0.05,
    "include_unoccupied": false,
    "unassigned_spectra": false,
    "unassigned_min_tier": "G1",
    "unassigned_decoy_control": true
  }
}
```

### 4.4 Environment Variables

| Variable | Effect |
| :--- | :--- |
| `SAGE_LOG` | Controls `env_logger` verbosity (default: `error,sage=info`). Use `SAGE_LOG=trace` for deep diagnostics. |
| `RAYON_NUM_THREADS` | Caps Rayon worker threads for CPU-guarded execution. |
| `SAGE_GLYCO_MEMORY_BUDGET_MB` | Overrides the automatic pre-flight memory ceiling (default: 75% of host physical RAM detected via `sysinfo 0.29`). |

---

## 5. Static Glycan Databases, Presets & Substituent Registry

Rather than generating unconstrained combinatorial grids at runtime, **Sage-Glycoproteomics** loads a static, versioned glycan database analogous to a proteome FASTA.

### 5.1 Built-In Default Database & Presets

- **Default (`"library": "default"`):** Embeds `crates/sage/data/default_glycan_database.tsv` (**`647` rows**):
  - **`551` biological targets**, including N-linked, O-linked, and **`12` M6P compositions** (`Man3–8 HexNAc2 Pho1/Pho2`; `4` verified composition-level GlyTouCan accessions, `8` blank).
  - **`96` `NeuGc` entrapment decoys** (`role = entrapment`), counted honestly in `run_metadata.json` (`entrapment_hits`) and never silently dropped.
- **Additional Built-In Presets:**
  - `"human_serum"` (`344` composition-level GlyTouCan-annotated entries)
  - `"plant"` (xylose/core-α1,3-fucose plant N-glycans)
  - `"fungal"` (high-mannose / mannan-enriched fungi)
  - `"viral"` (viral envelope glycoprotein shield compositions)
- **Single-Call Provenance (`resolve_library`):** Computes SHA-256 checksum, `glycan_library_rows`, `glycan_library_tokens_present`, and `glycan_library_warnings` and records them directly in `run_metadata.json`. Entries are deterministically sorted with stable `entry_id` assignment and 1:1 preservation (no silent N/O collapse).

### 5.2 Custom Static TSV Formats (`--glycan-db <PATH>`)

Both **2-column minimal** and **8-column MIRAGE/GlyTouCan provenance** TSV schemas are supported:

```tsv
# 2-column minimal
composition	role
Hex(5)HexNAc(4)NeuAc(2)	target
Hex(5)HexNAc(4)NeuGc(1)	entrapment
```

```tsv
# 8-column MIRAGE / GlyTouCan provenance
composition	glytoucan	definition_level	linkage_class	role	tier	species	source
Hex(8)HexNAc(2)	G62765YT	composition	N	target	default	Homo sapiens	GNOme_GlyTouCan
Hex(5)HexNAc(4)NeuAc(2)	G09427KT	composition	N	target	human_serum	Homo sapiens	GNOme_GlyTouCan
Hex(5)HexNAc(2)Pho(1)		composition	N	target	default	Homo sapiens	M6P_Reference
```

### 5.3 Table-Driven Substituent & Monosaccharide Registry (`substituents.rs`)

A single `REGISTRY` array drives the verbose parser, concise parser, canonical formatter, and mass calculator so formatting and parsing can never diverge:

| Canonical Token | Verbose Aliases | Concise Code | Residue / Substituent |
| :--- | :--- | :--- | :--- |
| `Hex` | `H` | `H` | Hexose (Man/Gal/Glc) |
| `HexNAc` | `N` | `N` | N-acetylhexosamine (GlcNAc/GalNAc) |
| `Fuc` | `dHex`, `F` | `F` | Deoxyhexose / Fucose |
| `NeuAc` | `Neu5Ac`, `S`, `A` | `S` | N-acetylneuraminic acid |
| `NeuGc` | `G` | `G` | N-glycolylneuraminic acid |
| `Xyl` | `X`, `Pent` | `X` | Xylose / Pentose |
| `Pho` | `Ph`, `P` | `P` | Phosphate (monoisotopic `PHO_MASS`) |
| `Sulf` | *(none)* | *(verbose-only)* | Sulfate (`SULF_MASS`; no concise char since `S` is `NeuAc`) |

- **Canonical Output:** Input alias `Ph(1)` is accepted for convenience and **always** formatted canonically as `Pho(1)`.
- **Strict Errors:** Unrecognized tokens abort with `CompositionParseError::UnknownToken { token, position }`; malformed counts or missing core (`Hex == 0 && HexNAc == 0`) fail explicitly.
- **Mass Split Disambiguation:** In Pass-2 `open_search.rs`, `Pho` (`+79.9663 Da`) and `Sulf` (`+79.9568 Da`) are disambiguated across their `0.0095 Da` mass difference.

### 5.4 N-Core Bleed Gate

To prevent complex N-glycan compositions from contaminating O-linked identifications, compositions with `Hex >= 3 && HexNAc >= 4` are gated out of `o_linked` mode and out of the `O` candidate pool in `both` mode.

---

## 6. Dissociation Modes, Oxonium Ions & Scoring Engine

### 6.1 Supported Dissociation Modes (`DissociationMode`)

| CLI / JSON Name | Aliases | Primary Fragment Families | Notes |
| :--- | :--- | :--- | :--- |
| `hcd` | — | Oxonium, `Y` ladder, `b`/`y` | Beam-type Orbitrap HCD / Q-TOF. |
| `sce_hcd` | `scehcd`, `stepped_hcd` | Oxonium, `Y` ladder, `b`/`y` | Stepped-energy HCD (e.g., 20–30–40% NCE). |
| `cid` | — | `Y` ladder, neutral loss, `b`/`y` | Resonant ion-trap CID. Use `"fragment_tol": {"da": [-0.5, 0.5]}` and `"oxonium_triage": false` if low-mass cutoff excludes `m/z 204`. |
| `etd` | — | `c`/`z•`, intact glyco-`c`/`z•` | Pure ETD. Set `"oxonium_triage": false`; `oxonium_b` is `not_observable`. |
| `ethcd` | `etd_hcd` | Oxonium, `Y`, `b`/`y`, `c`/`z•` | Hybrid EThcD; optimal for site localization. |
| `etcid` | `et_cid`, `etd_cid`, `et-cid` | `Y`/NL, `b`/`y`, `c`/`z•` | First-class native hybrid ETciD; `oxonium_b` is `not_observable` when low-mass ions are absent. |
| `ai_etd` | `aietd`, `ai-etd` | `c`/`z•`, intact glyco-`c`/`z•` | `[EXPERIMENTAL]` Activated-ion ETD. |
| `timstof_pasef` | `timstof`, `pasef` | Oxonium, `Y`, `b`/`y`, `1/K0` | `[EXPERIMENTAL]` 4D Bruker `timsTOF-PASEF` with `1/K0` windowing and Mason-Schamp `Ω_N2` CCS. |
| `auto` | — | Spectral heuristic dispatch | `[EXPERIMENTAL]` Checks `has_mobility` (`timstof_pasef`), `frag_tol_da >= 0.15` or `min_mz >= 180` (`cid`), oxonium counts (`>= 4` → `sce_hcd`, `>= 2` → `hcd`, `0` → `etd`, else `cid`). Cannot distinguish `ethcd`, `etcid`, or `ai_etd` from peak lists alone. |

### 6.2 18-Plex Diagnostic Oxonium Ions (`triage.rs`)

| Constant | `m/z` [Da] | Ion Assignment |
| :--- | :--- | :--- |
| `OXONIUM_HEXNAC_C6H7O2N` | `127.0500` | HexNAc ring fragment (`C6H7O2N`) |
| `OXONIUM_HEXNAC_FRAG` | `138.0550` | HexNAc (`C7H8NO2+`; GlcNAc/GalNAc isomer ratio `138/144`) |
| `OXONIUM_HEX_FRAG` | `145.0495` | Hexose fragment |
| `OXONIUM_DHEX` | `147.0652` | Deoxyhexose / Fucose |
| `OXONIUM_HEX` | `163.0601` | Hexose |
| `OXONIUM_HEXNAC_2H2O` | `168.0655` | HexNAc `- 2 H2O` |
| `OXONIUM_HEXA` | `175.0243` | Hexuronic acid |
| `OXONIUM_HEXNAC_H2O` | `186.0761` | HexNAc `- H2O` |
| `OXONIUM_HEXNAC` | `204.0867` | HexNAc |
| `OXONIUM_PHOSPHO_HEXNAC` | `243.0264` | Phospho-HexNAc |
| `OXONIUM_NEUAC_H2O` | `274.0921` | NeuAc `- H2O` |
| `OXONIUM_SULF_HEXNAC` | `284.0435` | Sulfo-HexNAc |
| `OXONIUM_NEUGC_H2O` | `290.0870` | NeuGc `- H2O` |
| `OXONIUM_NEUAC` | `292.1027` | NeuAc |
| `OXONIUM_NEUGC` | `308.0976` | NeuGc |
| `OXONIUM_HEX_HEXNAC` | `366.1395` | Hex1HexNAc1 |
| `OXONIUM_ANTENNA_LEWIS` | `512.1974` | Hex1HexNAc1Fuc1 (antenna Lewis fucose) |
| `OXONIUM_HEX_HEXNAC_NEUAC` | `657.2349` | Hex1HexNAc1NeuAc1 |

- **Phospho-Hexose Bonus (`OXONIUM_PHOSPHO_HEX = 243.0269`):** Kept deliberately **outside** `DIAGNOSTIC_OXONIUM_IONS_18PLEX` so neutral-glycan triage remains byte-identical to `v0.1.11`. Applied as a `Pho`-only bonus when evaluating phosphorylated compositions (e.g., M6P).
- **Sialic-Acid Consistency Gate:** Checks `NeuAc` (`292.103` / `274.092`) vs `NeuGc` (`308.098` / `290.087`) diagnostic oxonium ions to prevent cross-assignment.

### 6.3 Scoring Highlights & Site Localization

- **Core `Y`-Ion Ladder & Cleavage Pairs:** Rewards `Y0`, `Y1`, `Y1+Fuc`, `Y2`, `Y3`, `Y_core`, `Y_core+Fuc` with `Y0+Y1` co-occurrence bonus, top-10-per-100-Da windowed peak filtering, and complementary `b_i + y_{n-i}` cleavage pairs.
- **Standalone `o_linked` Isomer Specificity:** Evaluates `138/144` oxonium ratio once per spectrum; skips strongly GlcNAc-dominant (`ratio >= 3.0`) spectra on oxonium-diagnostic regimes and applies GalNAc bonuses (`+20.0` for `ratio <= 1.0`, `+10.0` for `ratio <= 1.5`).
- **CID Scoring (`v0.1.11`+):** Preserves full `da` backbone tolerance without the earlier `0.25 Da` clamp, uses `mode_backbone_scale = 0.75` (`0.85` EThcD, `1.0` otherwise), and applies precursor ppm weighting (`2.5` for `<= 15.0 ppm`, `0.5` wider, `0.15` `timsTOF`).
- **ETD / EThcD / ETciD:** Excludes unfragmented and charge-reduced precursors from `c`/`z•` normalization, bypasses `Y0`/`Y1`-only pre-screening when `c`/`z•` backbone evidence is present, and credits glycan-retaining `c`/`z•` ions to both peptide localization and `glycan_score`.
- **Monoisotope Offset Safety:** Enforces `monoisotope_offset >= 0` across regimes (`eff_lo = 0`), eliminating systematic `Fuc(2)` vs `NeuAc(1)` swaps in `EThcD`.
- **Localization Levels:** Site assignments emit `localization_prob` and categorical `localization_level` (`Level1`–`Level3`), plus explicit `"Decoy"` and `"JunctionUnlocalized"` (`prob = 0.0`) labels.

---

## 7. Error Control: 10-Feature Fisher LDA & 2D Target-Decoy FDR

Implemented in `crates/sage/src/glycan/fdr.rs` (`compute_q_values_with_audit`):

### 7.1 Standardized 10-Feature Diagonal Fisher LDA

When `n_targets >= 10` and `n_decoys >= 5`, PSMs are rescored using a 2-pass Percolator-style standardized 10-feature diagonal Fisher LDA (`score`, `peptide_score`, `glycan_score`, `ppm_gaussian_4ppm`, `delta_score`, `y_vote_count`, `matched_fraction`, `by_matched_fraction`, `cz_matched_fraction`, `ms1_envelope_cosine`):

- **Run-Level Mass Calibration:** Estimates `ppm_offset` (applied if `|median| >= 1.5`, clamped to `[-5.0, 5.0] ppm`) and empirical `ppm_sigma` (`MAD * 1.4826`, clamped to `[2.5, 6.0] ppm`) from the top 10% of targets (minimum 10).
- **Positive Set Initialization:** Uses targets scoring above the 98th percentile of decoys (`decoy_p98`), capped at the top 12.5% (floor at top 20) when `n_targets >= 80`.
- **Diagonal L2 Regularization:** `w_i = max(0, (mu_t[i] - mu_d[i]) / (var_t[i] + var_d[i] + 1.0))`, L2-normalized.

### 7.2 Occupancy Stratification & 2D q-Values

- **Occupancy Stratification:** Multi-glycan PSMs (`glycan_count >= 2`) are FDR-gated separately from single-glycan PSMs (`glycan_count < 2`) only when `n_multi_t >= 100` and `n_multi_d >= 5`; otherwise pooled.
- **2D Target-Decoy Gating:** Independently computes peptide-level `q_value` and glycan-level `glycan_q_value`.
- **Adaptive Continuity Correction (`v0.1.11` retained in `d4403a4`):**
  - Uses Jeffreys `(D + 0.5) / (T + 0.5)` on non-CID, non-O-only strata with `total_targets >= 50`.
  - Uses empirical `D / T` on `cid`, standalone `o_linked`, and small strata (`< 50` targets) so decoy-free top hits are not blocked from clearing `q <= 0.01`.
- **Audit Output:** Records `lda_used`, `lda_features`, `n_targets`, `n_decoys`, `pass_joint_1pct`, `q0_target_fraction`, `neugc_entrapment_count`, `neugc_entrapment_rate`, `hypothesis_class_counts`, and `localization_level_counts` in `run_metadata.json` (`fdr_audit`).

---

## 8. Unassigned Spectra List (`EXPERIMENTAL`)

Opt-in diagnostic output explaining **why** MS2 spectra did not become FDR-passing glycopeptide PSMs. Enabled via `--unassigned-spectra` or `"unassigned_spectra": true`.

### 8.1 Zero-Feedback & Determinism Guarantees

- When disabled (`default`), `SpectrumOutcome::evidence` is always `None` (zero allocation).
- When enabled, classification is a **pure post-hoc function** (`classify(evidence, regime)`) that never alters candidate scoring, LDA weights, or FDR q-values. Verified byte-identically on HUPO HGI `A_hcd`: list-on PSMs and matched ions share identical SHA-256 checksums with list-off, and repeated list-on runs produce byte-identical unassigned outputs.

### 8.2 Outcomes, Categories, Tiers & Observability

- **`EarlyGateOutcome`:** `not_ms2`, `too_few_peaks`, `missing_precursor`, `zero_base_intensity`, `oxonium_triage_failed`, `o_linked_glcnac_dominant_skip`, `candidate_exhausted`, `accepted`.
- **`UnassignedCategory` (8 mutually exclusive compiler-enforced variants):**
  1. `glycan_evidence_peptide_missing`
  2. `composition_solved_peptide_missing`
  3. `peptide_evidence_glycan_unsolved`
  4. `both_partial_near_miss`
  5. `localisation_only_ambiguous`
  6. `no_peptide_physics`
  7. `gate_removed_or_skipped`
  8. `low_quality_unjudgeable`
- **Tiers:** `GlycanTier` (`G0`–`G3`; default filter `unassigned_min_tier = "G1"`) and `PeptideTier` (`P0`–`P3`).
- **`SignalObservability`:** `observed` (`"1"`), `absent` (`"0"`), or `not_observable` (`""` empty TSV field). `FragmentFamilies::resolve_for_regime()` enforces physical observability:
  - `oxonium_b` is `not_observable` in `etd`, `ai_etd`, `etcid`, and low-mass-cutoff `cid`.
  - `peptide_by` is `not_observable` in `etd` and `ai_etd`.
  - `peptide_cz` is `not_observable` in `hcd`, `sce_hcd`, `cid`, and `timstof_pasef`.
- **`AttachmentClass`:** `n`, `o`, `gpi`, `lipid`, `other`, `unknown`.
- **`KillingGate`:** `none`, `not_ms2`, `too_few_peaks`, `missing_precursor`, `zero_base_intensity`, `oxonium_triage`, `o_linked_glcnac_dominant`, `no_mass_match`, `y_core_prefilter`, `backbone_gate`, `min_fragment_score`, `min_total_score`, `fdr_cut`, `localization_ambiguous`.
- **`CauseCode`:** `unresolved`, `insufficient_spectral_quality`, `regime_blind_to_deciding_ions`, `gate_filtered`, `peptide_not_in_database`, `glycan_not_in_library`, `score_below_threshold`, `failed_fdr`, `site_or_linkage_ambiguous`, `non_peptide_glycoconjugate_candidate`.

### 8.3 `results.sage_glycoproteomics.unassigned_spectra.tsv` (`29` Columns)

Leading 9 columns mirror `results.sage_glycoproteomics.tsv` for direct joins. **Empty string = `not_observable`**, never `"0"` / `absent`.

| # | Column | Description |
| :--- | :--- | :--- |
| 1–9 | `scan`, `file`, `rt_min`, `precursor_mz`, `charge`, `neutral_mass`, `inverse_k0`, `ccs_angstrom2`, `oxonium_count` | MS2 scan & precursor descriptors matching the primary PSM table. |
| 10 | `regime` | Canonical `DissociationMode::as_str()` value. |
| 11 | `primary_category` | Exactly one of the 8 `UnassignedCategory` values. |
| 12–13 | `glycan_tier`, `peptide_tier` | `G0–G3` and `P0–P3` evidence tiers. |
| 14–19 | `oxonium_b`, `y0_y1_ladder`, `neutral_losses`, `peptide_by`, `peptide_cz`, `precursor_arithmetic` | Observability flags (`"1"` observed, `"0"` absent, `""` `not_observable`). |
| 20–22 | `killing_gate`, `cause_code`, `attachment_class` | Gate where the spectrum stopped, primary cause, and attachment class. |
| 23–26 | `near_miss_peptide`, `near_miss_composition`, `near_miss_score`, `near_miss_delta_da` | Top sub-threshold near-miss candidate context (if any). |
| 27–29 | `glytoucan_accession`, `definition_level`, `site_claim` | Accession/provenance and sanitized site claim (never overclaims localization). |

### 8.4 `results.sage_glycoproteomics.unassigned_summary.json` & False-Evidence Control

Groups strictly by `(file, regime)` so dissociation regimes are never merged.

- **Exact Denominator Balance Equation:**
  ```text
  identified + listed + no_evidence + unjudgeable == total_ms2
  ```
  Reported with explicit boolean `balanced` plus `below_min_tier_excluded` and `category_counts`.
- **`FalseEvidenceControl` (`false_evidence_control`):**
  - Uses `jeffreys_rate_ceil_5dp(hits, denom)`: `(k + 0.5) / (n + 0.5)` rounded **up** at 5 decimal places (clamped `[0.00001, 1.0]`, never exact `0.0`).
  - When `unassigned_decoy_control = true`: `method = "shifted_oxonium_plus_entrapment_decoy_reuse"`, combining decoy near-misses, entrapment near-misses, and `+11.0 Da` shifted-oxonium null hits (`shifted_oxonium_null_rate` populated).
  - When `unassigned_decoy_control = false`: `method = "entrapment_decoy_reuse_only"` (`shifted_oxonium_null_rate = null`).

---

## 9. Complete Output File Inventory & Schemas

### 9.1 Primary Table — `results.sage_glycoproteomics.tsv` (`50` Columns)

| Group | Count | Columns |
| :--- | :--- | :--- |
| Spectrum & Precursor | 8 | `scan`, `file`, `rt_min`, `precursor_mz`, `charge`, `neutral_mass`, `inverse_k0`, `ccs_angstrom2` |
| Peptide & Glycan | 10 | `peptide`, `proteins`, `glycan_composition`, `glytoucan_accession`, `glycan_class`, `glycan_role`, `glycan_mass`, `pep_mass`, `delta_mass_da`, `ppm_error` |
| Scoring & Localization | 14 | `oxonium_count`, `peptide_score`, `glycan_score`, `frag_score`, `score`, `delta_score`, `discriminant_score`, `dissociation_mode`, `fucosylation_isomer`, `oxonium_isomer_ratio`, `hexnac_isomer`, `glycosite_pos`, `localization_prob`, `localization_level` |
| Quant, 2D FDR & Provenance | 12 | `ms1_intensity`, `q_value`, `glycan_q_value`, `monoisotope_offset`, `sialic_loss_count`, `y_vote_count`, `fragment_tol_used`, `hypothesis_class`, `definition_level`, `ms1_envelope_available`, `ms1_envelope_cosine`, `is_contaminant` |
| Multi-Glycan & Pool Origin | 6 | `glycan_count`, `site_glycan_assignments`, `site_pair_localization_prob`, `site_pair_localization_level`, `linkage_class`, `pool_origin` |

### 9.2 Supporting Files

| File | When Emitted | Description |
| :--- | :--- | :--- |
| `results.sage_glycoproteomics.matched_ions.tsv` | Default (skip with `--no-write-matched-ions`) | Per-ion matched fragment annotations for every retained PSM. |
| `results.sage_glycoproteomics.open_pass2.tsv` | When `open_delta_search = true` yields hits | Isolated Pass-2 open-delta PSMs preserving real `dissociation_mode` and `0.0095 Da` `Pho`/`Sulf` disambiguation. |
| `glycan_composition_summary.csv` | Always in `--glycan` mode | Per-composition spectral/peptide summary counts. |
| `results.sage_glycoproteomics.unassigned_spectra.tsv` | Opt-in (`--unassigned-spectra`) | 29-column unassigned MS2 diagnostics (empty = `not_observable`). |
| `results.sage_glycoproteomics.unassigned_summary.json` | Opt-in (`--unassigned-spectra`) | Per-`(file, regime)` balanced denominators and `false_evidence_control`. |
| `results.sage.tsv` | Opt-in (`--include-unoccupied`) | Independent base-Sage unoccupied peptide search under 1% spectrum FDR. Empty file skipped when `include_unoccupied = false`. |
| `site_occupancy_summary.csv` | Opt-in (`--include-unoccupied`) | Keyed by `(file, peptide)` reporting `occupied_ms1_xic`, `unoccupied_ms2_tic`, and `NA_cross_domain`. |
| `glyco_checkpoint.json` | Multi-file `--glycan` runs | Atomic checkpoint backing `--resume`. |
| `run_metadata.json` | Always | MIRAGE/provenance audit (`effective_config`, `preflight_estimate`, `peak_rss_mb`, `forced_overrides`, `output_layers_emitted`, `regime_throughput`, `fdr_audit`, `entrapment_hits`, `glycan_library_sha256`, `glycan_library_rows`, `glycan_library_tokens_present`, `glycan_library_warnings`, `unsupported_modification_warnings`, `experimental_features_active`, `experimental_columns_advisory`). |

---

## 10. Pre-Flight Memory Budgeting, Sequential Execution & Checkpointing

- **Pre-Flight Estimator (`crates/sage/src/glycan/preflight.rs`):** Computes `ProteomeStats`, `estimated_digested_peptides`, `estimated_glyco_peptides_n`, `estimated_glyco_peptides_o`, and `estimated_peak_rss_mb` **before** digesting or allocating fragment indices. Compares against `SAGE_GLYCO_MEMORY_BUDGET_MB` (or 75% of detected host RAM via `sysinfo 0.29`). Refuses predicted-OOM runs and `semi_enzymatic` explosions upfront rather than triggering the OS OOM killer.
- **Hot-Loop Efficiency:** Uses stack-allocated `[bool; 64]` arrays and zero-allocation theoretical `Y`/neutral-loss iteration, logging progress every `2,000` spectra and recording `regime_throughput` inside `run_metadata.json`.
- **Atomic Checkpointing (`checkpoint.rs`):** Multi-file `--glycan` batches atomically update `glyco_checkpoint.json` after each completed file; passing `--resume` skips completed files and continues cleanly after interruption.
- **Best Practice for Low-RAM Hosts:** Run one file at a time with `--batch-size 1`, `RAYON_NUM_THREADS=2`, `--no-write-matched-ions` when not inspecting individual ion ladders, and `--disable-telemetry-i-dont-want-to-improve-sage`.

---

## 11. Experimental Governance & Promotion Criteria

Every `[EXPERIMENTAL]` feature defaults to **off** and emits warnings in logs and `run_metadata.json` (`experimental_features_active` / `experimental_columns_advisory`):

- `unassigned_spectra` (`--unassigned-spectra`, `unassigned_min_tier`, `unassigned_decoy_control`)
- `max_glycans == 2`
- `open_delta_search` (`open_delta_window_da`)
- `allow_sialic_loss` / `allow_truncated_n_core`
- `include_unoccupied` (`--include-unoccupied`)
- `fragmentation_mode`: `timstof_pasef`, `ai_etd`, `auto`

**Promotion out of `EXPERIMENTAL` requires all four:**
1. Passing acceptance checks across both local and off-laptop `PXD` benchmark cohorts.
2. Calibrated false-evidence / FDR control without unexplained entrapment bleed.
3. Empirical PI review of `Pho` `m/z 243.0269` evidence and `unassigned_decoy_control` null rates.
4. Explicit sign-off from Principal Investigator **Richard David Shipman III**.

---

## 12. Known Limitations, Empirical Notes & AI Usage Disclosure

### 12.1 Known Limitations

- **Small-n O-Linked FDR (`v0.1.11` revert):** During `v0.1.12-rc` development, unconditional Jeffreys continuity correction (`rc1`) collapsed small-n O-linked recovery to `0`, a Gumbel-tail experiment (`rc2`) reduced `timsTOF_1691_both` (`78 → 31`), and a sparse-O discriminant + shifted decoy window (`rc3`) regressed `HGI_A_hcd_n_linked` (`224 → 198`) and `HGI_B_hcd_both` (`256 → 236`). `crates/sage/src/glycan/fdr.rs` was reverted cleanly to `v0.1.11` (`ffbb063`) in commit `d4403a4` to preserve O-linked recovery; a non-regressing small-n O-linked FDR redesign is deferred past `v0.1.12`. Note that empirical `D / T` can emit `q = 0` on small strata before the first decoy.
- **`decoy_shift_da` `2×C13` Proximity:** In `v0.1.11` decoy `Y`-ion shifting (`+[1, 30) Da`), shifts near `2.0067 Da` (`2×C13`) can occasionally collide with isotopic peaks of real target ions on dense spectra.
- **ETciD `ox = 0` Isobar Handling:** Purely electron-based or low-mass-cutoff ETciD spectra lack oxonium ions to separate certain isobaric compositions; verify `oxonium_b` observability (`""` = `not_observable`) when interpreting unassigned lists.
- **Pure ETD & Ion-Trap CID:** Pure ETD requires `"oxonium_triage": false`; low-resolution ion-trap CID requires `"fragment_tol": {"da": [-0.5, 0.5]}` (and `"oxonium_triage": false` if low-`m/z` cutoff removes `m/z 204`).
- **Combined N+O Search Cost:** `mode = "both"` indexes Ser/Thr peptides in addition to N-sequons (~6.6× larger candidate space relative to `n_linked`).
- **Composition-Level Identifiers:** Outputs report monosaccharide compositions and composition-level GlyTouCan accessions (`G[0-9]{5}[A-Z]{2}`); linkage/anomeric topology resolution requires orthogonal exoglycosidase or MSn evidence.
- **Pending Off-Laptop Benchmarks:** External `PXD` verification runs (`PXD010333` for `Pho` `m/z 243.0269`, `PXD025859`, `PXD028484`, `PXD037755`, `PXD044641`, `PXD047517`, `PXD041642`) remain pending outside this laptop release candidate.

### 12.2 AI Usage Disclosure

Portions of the Rust glycoproteomics module (`crates/sage/src/glycan.rs` and `crates/sage/src/glycan/`), CLI wiring, documentation, and benchmark scripts were developed with AI-assisted software engineering using **Google Antigravity** (`Gemini 4 Hydrogen (Medium)`, `Gemini Helium (Medium)`) and **Google Orchestrator (`Gemini Neon High`)**. All architecture decisions, parameter choices, unit/integration test validation, and benchmark evaluations were reviewed, edited, and verified by the human author (**Richard David Shipman III**).
