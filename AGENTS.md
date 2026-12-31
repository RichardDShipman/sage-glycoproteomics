---
title: "Sage-Glycoproteomics — Agent Operational Guide (AGENTS.md)"
author: "Richard David Shipman III"
organization: "ArborPath Software LLC"
target_version: "0.1.13 (in progress)"
status: "Active"
---

# Sage-Glycoproteomics — Agent Operational Guide (`AGENTS.md`)

> Operational rules and quick-reference contract for AI coding and bioinformatics agents building, running, benchmarking, and modifying **`sage-glycoproteomics`**.

---

## 1. Safety & Release Rules

1. **Never bump versions, create git tags, or push to remotes** (`origin` / `forgejo` / `upstream`) unless explicitly directed by the Principal Investigator.
2. **Verify every code change with BOTH unit tests AND real-data benchmarks.** Synthetic unit tests alone do not catch real-world FDR cliffs, decoy asymmetry, or MS1 offset anomalies.
3. **One file at a time sequentially:** always pass `--batch-size 1` and run under low priority (`nice -n 19`) when processing mass spectrometry cohorts to keep host memory predictable.
4. **Never re-enable upstream telemetry:** telemetry (`crates/sage-cli/src/telemetry.rs`) is strictly **disabled by default** in `Sage-Glycoproteomics` so experimental runs never phone home to `telemetry.lazear.org`. `--disable-telemetry-i-dont-want-to-improve-sage` is retained as a no-op for CLI compatibility.
5. **Do not modify `crates/sage/src/database.rs`** (upstream Sage core indexing) unless specifically tasked; keep glycoproteomics extensions inside `crates/sage/src/glycan*` and `crates/sage-cli/src/*`.

---

## 2. Build & Test Commands

```bash
# Run full workspace test suite (228 tests)
cargo test --workspace --offline -j 2

# Targeted test examples
cargo test -p sage-core --lib glycan::library --offline -j 2
cargo test -p sage-core --lib glycan::composition --offline -j 2
cargo test -p sage-core --lib glycan::fdr --offline -j 2

# Static analysis
cargo clippy --workspace --all-targets --offline -j 2

# Optimized release build
cargo build --release --offline -j 2
```

Primary binary: `target/release/sage-glycoproteomics` (alias: `target/release/sage`).

---

## 3. Running Searches (CLI & Config Contract)

```bash
# Standard intact glycoproteomics search (one file at a time)
target/release/sage-glycoproteomics config.json --batch-size 1 --glycan

# Custom static glycan TSV override
target/release/sage-glycoproteomics config.json --batch-size 1 --glycan --glycan-db path/to/custom.tsv

# With optional unassigned spectra audit and/or unoccupied-peptide macro-occupancy
target/release/sage-glycoproteomics config.json --batch-size 1 --glycan --unassigned-spectra --include-unoccupied

# Resume multi-file run from glyco_checkpoint.json
target/release/sage-glycoproteomics config.json --batch-size 1 --glycan --resume
```

### Strict Config Validation (`#[serde(deny_unknown_fields)]`)
- Use `database.decoy_tag` (NOT legacy `database.decoy_prefix`).
- Do NOT include removed upstream keys `database.fragment_min_mz` or `database.fragment_max_mz`.
- Do NOT pass derived keys (`fragment_tol_da`, `fragment_tol_ppm`, `precursor_tol_da`, `precursor_tol_ppm`) from `run_metadata.json`'s `effective_config` back into `config.json`.

### Flags That Fail Loud in `--glycan` Mode (Unsupported)
- `--parquet` → only supported in base-Sage mode (without `--glycan`).
- `--write-pin` / `write_pin` → only supported in base-Sage mode.
- LFQ and TMT quantification → incompatible with `--glycan`.

### Supported Dissociation Modes (`glycan.fragmentation_mode` / `--fragmentation`)
- Production: `hcd`, `sce_hcd`, `cid`, `etd`, `ethcd`, `etcid`
- Experimental: `ai_etd`, `timstof_pasef`, `auto`

---

## 4. Curated Glycan Database Presets (`glycan.library`)

Always prefer the smallest biologically accurate preset for the sample's clade to reduce search space and decoy collisions (`crates/sage/data/tree_of_life_manifest.json`):

| Preset (aliases) | Rows | Clade / Notes |
| :--- | ---: | :--- |
| `default` (`static_default`) | `647` | Broad human N+O + 12 M6P (`Pho`) + 96 NeuGc entrapment |
| `human_serum` (`human`) | `344` | Compact human serum/plasma + 96 NeuGc entrapment |
| `mammalian_nonhuman` (`mammalian`, `mouse`, `bovine`, `porcine`, `cho`) | `501` | Non-human mammals (`NeuAc` + `NeuGc` targets) |
| `fish_amphibian` (`fish`, `zebrafish`, `amphibian`, `xenopus`) | `175` | Teleost fish & amphibians (`NeuAc` + `NeuGc`, high fucose) |
| `avian` (`bird`, `chicken`) | `172` | Birds (`NeuAc` only; `5` NeuGc entrapment) |
| `viral` (`viral_human`) | `130` | Human-host enveloped viruses (`4` NeuGc entrapment) |
| `plant` (`viridiplantae`) | `78` | Land plants (`β1,2-Xyl`, `α1,3-Fuc`, Lewis-a; `5` sialic entrapment; no mammalian sialyl-mucin O-glycans) |
| `bacterial` (`bacteria`, `prokaryote`) | `76` | Bacteria (`76/76` GlyTouCan, `30` O-linked cores, zero sialic acids) |
| `archaeal` (`archaea`) | `62` | Archaea S-layer (compact + selective `Sulf`) |
| `insect` (`invertebrate`, `drosophila`, `sf9`) | `60` | Insects (`5` sialic entrapment) |
| `nematode` (`celegans`) | `53` | Nematodes (`3` sialic entrapment) |
| `protist_algal` (`protist`, `algal`, `algae`, `chlamydomonas`) | `49` | Protists & microalgae |
| `fungal` (`yeast`, `fungi`, `saccharomyces`, `candida`, `aspergillus`) | `31` | Fungi (`Man3..20` + O-mannose `Hex1..8`; `5` sialic/fucose entrapment) |

---

## 5. Key `v0.1.13` Statistical & Scoring Invariants

- **Empirical `D / T` 2D FDR (`crates/sage/src/glycan/fdr.rs`):** Uses standard empirical `D / T` (no Jeffreys `+0.5` pseudocount) across all strata, with deterministic tie-breaking (`scan` → `peptide` → `glycan_composition`). Always inspect `q0_target_fraction` and `entrapment_hits` in `run_metadata.json`.
- **1:1 reversed-sequon decoy symmetry (`crates/sage/src/glycan.rs`):** Decoy peptides use `has_reversed_sequon()` only (never `has_consensus_or_reversed_sequon()`).
- **`C13`-safe decoy glycan shift:** `decoy_shift_da` samples `[5.5, 30.0)` Da deterministically from FNV-1a `scan_hash` to avoid `1×C13..5×C13` isotope ladder collisions.
- **MS1 isotope envelope (`crates/sage/src/glycan/composition.rs`):** `isotope_envelope_shifted(iso_rung)` aligns theoretical rungs with precursor-picked `M+k` spectra; missing MS1 cosines are neutrally imputed with the stratum median inside LDA (never `0.0`).
- **Matched ions (`results.sage_glycoproteomics.matched_ions.tsv`):** Emits `oxonium`, `Y`, `b`, `y`, and (for `etd`, `ethcd`, `etcid`, `ai_etd`) `c`/`c+G` and `z`/`z+G`.
- **Oxonium gating:** Oxonium ions never enter `frag_score` or `score_backbone_by_ions()`; `require_core_fragments` and `min_fragment_score` run before any additive oxonium bonus.

---

## 6. Debugging & Diagnostics

```bash
# Emit [FDR_DIAG] top-10 candidate trace when pass_joint_1pct == 0 && n_t >= 50
SAGE_LOG=info,sage_core::glycan::fdr=debug \
  target/release/sage-glycoproteomics config.json --batch-size 1 --glycan
```

- Override pre-flight RSS budget when needed: `SAGE_GLYCO_MEMORY_BUDGET_MB=8192`.
- Output files written per run: `results.sage_glycoproteomics.tsv` (50 cols), `results.sage_glycoproteomics.matched_ions.tsv`, `glycan_composition_summary.csv`, `run_metadata.json`, `glyco_checkpoint.json`, plus optional `results.sage_glycoproteomics.unassigned_spectra.tsv` / `unassigned_summary.json` (`--unassigned-spectra`) and `results.sage.tsv` / `site_occupancy_summary.csv` (`--include-unoccupied`).
- For full architecture and schema reference, see [`DOCS.md`](DOCS.md) and [`CHANGELOG.md`](CHANGELOG.md).
