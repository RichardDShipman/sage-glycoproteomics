# Sage-Glycoproteomics: Indexed Intact Glycoproteomics Search Engine

[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)

**Author:** Richard David Shipman III ([ORCID: 0000-0003-4731-5563](https://orcid.org/0000-0003-4731-5563))  
**AI-Assisted Engineering:** Google Antigravity (`Gemini 4 Hydrogen (Medium)`, `Gemini Helium (Medium)`), Google Orchestrator (`Gemini Neon High`)  
**Upstream Engine:** [Sage](https://github.com/lazear/sage) (`v0.15.0-beta.2` base `4a051b2`, Lazear, *J. Proteome Res.* 2023, DOI `10.1021/acs.jproteome.3c00486`)

> **Attribution & Non-Affiliation:** **Sage-Glycoproteomics** is an independent, open-source (MIT-licensed) glycoproteomics fork of Michael Lazear's [lazear/sage](https://github.com/lazear/sage) search engine. It is **not affiliated with, endorsed by, or derived from Chaparral Labs or Nextra** (nor their commercial SageGlyco product).

---

## Overview

**Sage-Glycoproteomics** extends the open-source proteomics search engine **Sage** to identify intact N- and O-linked glycopeptides across `HCD`/`sceHCD`, `CID`, `ETD`/`AI-ETD`/`EThcD`/`ETciD`, and `timsTOF-PASEF` data. Written in Rust, it combines inverted fragment indexing with mass-offset glycan lookup ($\vec{M}_{\text{target}} = M_{\text{neutral}} - \vec{M}_{\text{glycan}}$), diagnostic oxonium ion triage, static target/entrapment glycan libraries (with `Pho`/`Sulf` support), dissociation-specific scoring, and an optional unassigned spectra report (`EXPERIMENTAL`).

---

## Core Capabilities

- **Static Built-In Glycan Database & 11 Tree-of-Life Presets:** Ships with `crates/sage/data/default_glycan_database.tsv` (`647` rows: `551` N-linked, O-linked, and phosphorylated mannose targets + `96` `NeuGc` entrapment decoys) and `human_serum` (`344` entries), plus **11 compact curated Tree-of-Life static TSV presets** (`mammalian_nonhuman` 501, `fish_amphibian` 175, `avian` 172, `viral` 130, `plant` 78, `bacterial` 76, `archaeal` 62, `insect` 60, `nematode` 53, `protist_algal` 49, `fungal` 31; see `crates/sage/data/tree_of_life_manifest.json`). Supports custom 2-column or 8-column TSV databases via `--glycan-db <PATH>` or `"glycan": { "database": "<PATH>" }`. Parses `Pho`/`Sulf` substituents (`Ph` alias accepted for `Pho`), rejects unknown tokens, and scores `m/z 243.0269` for phosphorylated hexoses.
- **18-Plex & Composition-Conditional Oxonium Gating:** Filters MS2 spectra prior to candidate scoring using 18 diagnostic carbohydrate oxonium ions ($m/z$ 127.0500–657.2349), enforces sialic-acid oxonium consistency (`NeuAc` `292.103`/`274.092` vs. `NeuGc` `308.098`/`290.087`), gates `Hex>=3 && HexNAc>=4` N-core bleed out of `o_linked` and the `O` pool in `both`, and reports `entrapment_hits` honestly in `run_metadata.json`.
- **Multi-Dissociation Fragmentation & Analyzer-Aware Tolerance:**
  - `hcd` / `sce_hcd`: Intact core $Y$-ion ladder ($Y_0, Y_1, Y_{1+\text{Fuc}}, Y_2, Y_3, Y_{\text{core}}, Y_{\text{core+Fuc}}$) with $Y_0+Y_1$ co-occurrence bonus, top-10-per-100-Da windowed peak filtering, complementary $b_i + y_{n-i}$ cleavage-pair scoring, and bounded hyperscore factorial weighting.
  - `cid`: Honors absolute `Da` fragment tolerances (e.g., `±0.5 Da` ion-trap CID) with $Y$-ion-anchored neutral-loss scoring and trimannosyl $Y$-ladders.
  - `etd` / `ai_etd` / `ethcd` / `etcid`: First-class native `etcid` mode (`et_cid`/`etd_cid`/`et-cid`) with `c/z` + neutral-loss scoring and `not_observable` oxonium tracking. Excludes unfragmented/charge-reduced precursors from $c/z^\bullet$ intensity normalization, bypasses $Y_0/Y_1$-only pre-screening when $c/z$ backbone evidence is present, and credits glycan-retaining $c$ and $z^\bullet$ radical ions toward both peptide localization (`localization_prob`, `Level1`–`Level3`) and `glycan_score`.
  - `timstof_pasef`: 4D trapped ion mobility ($1/K_0$) precursor de-chimerization, Mason-Schamp $\text{N}_2$ collision cross section ($\Omega_{\text{N2}}$) calculation, and stepped collision energy scoring.
  - `auto`: Per-spectrum modality dispatch from $1/K_0$ metadata, fragment tolerance / low-mass cutoff, and oxonium ion density.
- **2D Target-Decoy FDR & 2-Pass 10-Feature Diagonal Fisher LDA:** Percolator-style 2-pass standardized 10-feature diagonal Fisher LDA (`score`, `peptide_score`, `glycan_score`, run-calibrated Gaussian `ppm_error`, `delta_score`, `y_vote_count`, `matched_fraction`, `by_matched_fraction`, `cz_matched_fraction`, offset-anchored `ms1_envelope_cosine` with neutral median imputation for missing MS1), paired with 1:1 reversed-sequon decoy symmetry, per-scan deterministic `C13`-safe `+[5.5, 30.0) Da` decoy $Y$-ion shifting, deterministic tie-breaking, and standard empirical **`D / T`** 2D FDR gating (`q_value`, `glycan_q_value`) matching upstream `lazear/sage`, `pGlyco3`, and `MetaMorpheus`. Emits `fdr_audit` (incl. `q0_target_fraction` and `entrapment_hits`) inside `run_metadata.json`, plus `[FDR_DIAG]` debug tracing when `pass_joint_1pct == 0 && n_t >= 50`.
- **Telemetry Disabled by Default:** Upstream telemetry is strictly disabled by default (`--disable-telemetry-i-dont-want-to-improve-sage` is retained as a compatibility no-op).
- **`c` / `z` Matched-Ion Output:** Emits `c`/`c+G` and `z`/`z+G` matched ions in `results.sage_glycoproteomics.matched_ions.tsv` for `etd`, `ethcd`, `etcid`, and `ai_etd` modes.
- **Unassigned Spectra List (`EXPERIMENTAL`, opt-in):** Enabled via `--unassigned-spectra` (or `"unassigned_spectra": true`), emitting scan-sorted `results.sage_glycoproteomics.unassigned_spectra.tsv` (29 columns matching the leading MS scan fields of the primary TSV) and `results.sage_glycoproteomics.unassigned_summary.json` with balanced denominators (`identified + listed + no_evidence + unjudgeable == total_ms2`), 8 mutually exclusive categories, empty-field `not_observable` encoding, `+11.0 Da` shifted-oxonium null control (`unassigned_decoy_control`, default `true`), and no feedback into scoring or FDR.
- **Config Validation, Pre-Flight Memory Check & Checkpointing:** Rejects unknown config keys, estimates memory usage before allocation (`SAGE_GLYCO_MEMORY_BUDGET_MB`), supports atomic checkpointing (`glyco_checkpoint.json` + `--resume`), adds `--include-unoccupied` / `--no-write-matched-ions` flags, skips empty `results.sage.tsv`, and writes Pass-2 open-delta hits to `results.sage_glycoproteomics.open_pass2.tsv`.

---

## Build Instructions

```bash
cargo test --release -j 4
cargo build --release -j 4
```

Compiled binaries are generated at `target/release/sage` and `target/release/sage-glycoproteomics`.

---

## Command-Line Usage

```bash
# Stepped-HCD intact N-glycopeptide search (built-in 647-row glycan database)
sage-glycoproteomics config.json sample.mzML --glycan --fragmentation sce_hcd -o output_dir/

# Export unassigned spectra list + denominator summary (EXPERIMENTAL, opt-in)
sage-glycoproteomics config.json sample.mzML --glycan --unassigned-spectra -o output_dir/

# Using a custom static glycan database TSV (analogous to database.fasta)
sage-glycoproteomics config.json sample.mzML --glycan --glycan-db custom_glycans.tsv -o output_dir/

# Hybrid EThcD or ETciD search for N/O-linked site localization
sage-glycoproteomics config.json sample_ethcd.mzML --glycan --fragmentation ethcd -o output_dir/
sage-glycoproteomics config.json sample_etcid.mzML --glycan --fragmentation etcid -o output_dir/

# Bruker timsTOF-PASEF 4D glycopeptide search with 1/K0 mobility window
sage-glycoproteomics config.json sample_timstof.d --glycan --fragmentation timstof_pasef --tolerance-1-k0 0.05 -o output_dir/

# Opt-in unoccupied site macro-occupancy search (emits results.sage.tsv + site_occupancy_summary.csv)
sage-glycoproteomics config.json sample.mzML --glycan --include-unoccupied -o output_dir/

# Memory-guarded sequential execution with checkpoint resume and matched-ions skipped (telemetry is off by default)
RAYON_NUM_THREADS=2 sage-glycoproteomics config.json sample.mzML --glycan --batch-size 1 --no-write-matched-ions --resume -o output_dir/
```

### Example `config.json`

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
    "min_total_score": 10.0,
    "fdr_threshold": 0.01,
    "tolerance_1_k0": 0.05,
    "include_unoccupied": false,
    "unassigned_spectra": false,
    "unassigned_min_tier": "G1",
    "unassigned_decoy_control": true
  }
}
```

---

## Static Glycan Database & Custom Databases

Like a proteome FASTA file, **Sage-Glycoproteomics** uses a static, versioned glycan database rather than generating unconstrained combinatorial grids at runtime:

- **Built-In Default (`"library": "default"`):** Embeds `crates/sage/data/default_glycan_database.tsv` (`647` rows: `551` N-linked, O-linked, and phosphorylated mannose targets + `96` `NeuGc` entrapment decoys).
- **Additional Built-In Presets:** `"human_serum"` (`344` entries), `"plant"`, `"fungal"`, and `"viral"`.
- **Substituent Tokens:** Canonical `Pho()` and `Sulf()` tokens (input alias `Ph` accepted for `Pho`; unknown tokens fail loud).
- **Custom Static TSV (`--glycan-db <PATH>` or `"database": "<PATH>"`):** Supports both **2-column minimal** (`composition`, optional `role`/`decoy` flag) and **8-column MIRAGE/GlyTouCan provenance** (`composition`, `glytoucan`, `definition_level`, `linkage_class`, `role`, `tier`, `species`, `source`) formats, with optional `sha256` checksum verification.

```tsv
composition	glytoucan	definition_level	linkage_class	role	tier	species	source
Hex(8)HexNAc(2)	G62765YT	composition	N	target	default	Homo sapiens	GNOme_GlyTouCan
Hex(5)HexNAc(4)NeuAc(2)	G09427KT	composition	N	target	human_serum	Homo sapiens	GNOme_GlyTouCan
Hex(5)HexNAc(2)Pho(1)		composition	N	target	default	Homo sapiens	M6P_Reference
```

---

## Output Files & Schemas

### 1. Primary Glycopeptide Table — `results.sage_glycoproteomics.tsv` (`50` columns)
- **Spectrum & Precursor (8):** `scan`, `file`, `rt_min`, `precursor_mz`, `charge`, `neutral_mass`, `inverse_k0`, `ccs_angstrom2`
- **Peptide & Glycan (10):** `peptide`, `proteins`, `glycan_composition`, `glytoucan_accession`, `glycan_class`, `glycan_role`, `glycan_mass`, `pep_mass`, `delta_mass_da`, `ppm_error`
- **Scoring & Localization (14):** `oxonium_count`, `peptide_score`, `glycan_score`, `frag_score`, `score`, `delta_score`, `discriminant_score`, `dissociation_mode`, `fucosylation_isomer`, `oxonium_isomer_ratio`, `hexnac_isomer`, `glycosite_pos`, `localization_prob`, `localization_level`
- **Quantification, 2D FDR & Provenance (12):** `ms1_intensity`, `q_value` (peptide-level), `glycan_q_value` (glycan-level), `monoisotope_offset`, `sialic_loss_count`, `y_vote_count`, `fragment_tol_used`, `hypothesis_class`, `definition_level`, `ms1_envelope_available`, `ms1_envelope_cosine`, `is_contaminant`
- **Multi-Glycan & Linkage Origin (6):** `glycan_count`, `site_glycan_assignments`, `site_pair_localization_prob`, `site_pair_localization_level`, `linkage_class`, `pool_origin`

### 2. Unassigned Spectra List (`EXPERIMENTAL`, opt-in) — `results.sage_glycoproteomics.unassigned_spectra.tsv` (`29` columns)
Empty field = `not_observable` (never conflated with `absent` / `"0"`).
- **Spectrum, Precursor & Oxonium (9):** `scan`, `file`, `rt_min`, `precursor_mz`, `charge`, `neutral_mass`, `inverse_k0`, `ccs_angstrom2`, `oxonium_count`
- **Classification & Evidence Observability (13):** `regime`, `primary_category`, `glycan_tier`, `peptide_tier`, `oxonium_b`, `y0_y1_ladder`, `neutral_losses`, `peptide_by`, `peptide_cz`, `precursor_arithmetic`, `killing_gate`, `cause_code`, `attachment_class`
- **Near-Miss & Provenance (7):** `near_miss_peptide`, `near_miss_composition`, `near_miss_score`, `near_miss_delta_da`, `glytoucan_accession`, `definition_level`, `site_claim`

### 3. Supporting Output Layers
- `results.sage_glycoproteomics.unassigned_summary.json` *(opt-in `--unassigned-spectra`)*: Per-file/regime denominator balance (`identified + listed + no_evidence + unjudgeable == total_ms2`), category counts, `false_evidence_control` (Jeffreys rate + `+11.0 Da` shifted-oxonium null when enabled), and `summary_line`.
- `results.sage_glycoproteomics.matched_ions.tsv` *(disable with `--no-write-matched-ions`)*: Matched fragment ion table per PSM.
- `results.sage_glycoproteomics.open_pass2.tsv` *(when `open_delta_search` yields hits)*: Isolated Pass-2 open-delta identifications with `0.0095 Da` `Pho`/`Sulf` disambiguation.
- `glycan_composition_summary.csv`: Per-composition summary counts.
- `results.sage.tsv` & `site_occupancy_summary.csv` *(only when `include_unoccupied = true`)*: Independent base-Sage unoccupied peptide search and `(file, peptide)`-keyed occupancy table (`occupied_ms1_xic`, `unoccupied_ms2_tic`, `NA_cross_domain`).
- `run_metadata.json`: Full MIRAGE/provenance audit including `effective_config`, `preflight_estimate`, `peak_rss_mb`, `forced_overrides`, `output_layers_emitted`, `regime_throughput`, `fdr_audit`, `entrapment_hits`, `glycan_library_sha256`, `glycan_library_tokens_present`, `glycan_library_warnings`, `unsupported_modification_warnings`, `experimental_features_active`, and `experimental_columns_advisory`.
- `glyco_checkpoint.json`: Atomic multi-file batch progress checkpoint for `--resume`.

---

## Experimental Features & Promotion Criteria

All `[EXPERIMENTAL]` features default to **off** and emit warnings in logs and `run_metadata.json`:
- `unassigned_spectra` (`--unassigned-spectra`, `unassigned_min_tier`, `unassigned_decoy_control`)
- `max_glycans >= 2` (currently restricted to `1..=2`; `3` fails loud)
- `open_delta_search`
- `allow_sialic_loss` / `allow_truncated_n_core`
- `include_unoccupied` (`--include-unoccupied`)
- `fragmentation_mode: timstof_pasef`, `ai_etd`, `auto`

Leaving `EXPERIMENTAL` requires (1) passing acceptance checks across local and off-laptop benchmark cohorts, (2) verified calibrated false-evidence / FDR control without unexplained entrapment bleed, (3) empirical PI review of `Pho` `m/z 243.0269` and `unassigned_decoy_control`, and (4) explicit approval from Principal Investigator **Richard David Shipman III**.

---

## Limitations

- **Pure ETD (`etd`):** Pure ETD spectra lack low-$m/z$ carbohydrate oxonium ions; set `"oxonium_triage": false` when searching pure ETD peak lists.
- **Ion-Trap CID (`cid`):** Low-resolution ion-trap CID spectra require `"fragment_tol": {"da": [-0.5, 0.5]}` (and `"oxonium_triage": false` if low-$m/z$ cutoff excludes `m/z 204`) rather than `±20 ppm`.
- **Empirical `D / T` FDR Reporting:** Standard empirical `D / T` q-values can emit `q = 0` before the first decoy on small strata; always inspect `q0_target_fraction` and `entrapment_hits` in `run_metadata.json`.
- **Combined N+O Search (`mode: "both"`):** Indexing all Ser/Thr peptides expands the candidate space ~6.6× relative to `n_linked`, increasing runtime proportionally.
- **Glycan Identifiers:** Output reports monosaccharide compositions (`Hex(5)HexNAc(4)...`), composition-level GlyTouCan accessions (`G[0-9]{5}[A-Z]{2}`), structural classes, and `definition_level` (`composition`/`topology`/`structure`); linkage-level topology/structure resolution requires orthogonal exoglycosidase or MSn evidence.

---

## AI Usage Disclosure

Portions of the Rust glycoproteomics module (`crates/sage/src/glycan.rs` and `crates/sage/src/glycan/`), CLI wiring, documentation, and benchmark scripts were developed with AI-assisted software engineering using **Google Antigravity** (`Gemini 4 Hydrogen (Medium)`, `Gemini Helium (Medium)`) and **Google Orchestrator (`Gemini Neon High`)**. All architecture decisions, parameter choices, unit/integration test validation, and benchmark evaluations were reviewed, edited, and verified by the human author (**Richard David Shipman III**).

---

## Branch & Maintenance Model

- `main`: Clean mirror of upstream [`lazear/sage`](https://github.com/lazear/sage) (`4a051b2`).
- `glycoproteomics`: Sage-Glycoproteomics intact glycoproteomics extensions, maintained as a clean branch above `main`.

---

## Citation

If you use Sage-Glycoproteomics, please cite both this repository (see [`CITATION.cff`](CITATION.cff)) and the foundational Sage paper:

```bibtex
@article{Lazear2023Sage,
  author    = {Lazear, Michael R.},
  title     = {Sage: An Open-Source Tool for Fast Proteomics Searching and Quantification at Scale},
  journal   = {Journal of Proteome Research},
  volume    = {22},
  number    = {11},
  pages     = {3652--3659},
  year      = {2023},
  doi       = {10.1021/acs.jproteome.3c00486}
}
```

## License

MIT License — see [`LICENSE`](LICENSE). Preserves upstream Sage copyright (`Copyright (c) 2022 Michael Lazear`) alongside Sage-Glycoproteomics extensions (`Copyright (c) 2026 Richard David Shipman III`).

---

## Project History

This project was previously developed under the working name `sage-glyco`. It was renamed to **Sage-Glycoproteomics** to avoid confusion with unrelated commercial products and to maintain clear attribution to the upstream open-source [`lazear/sage`](https://github.com/lazear/sage) engine. Development continues solely under **Sage-Glycoproteomics**.
