# Changelog
All notable changes to this project will be documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.0.0/),
and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

**Sage-Glycoproteomics** is an independent, open-source (MIT-licensed) intact N- and O-glycoproteomics fork of upstream [`lazear/sage`](https://github.com/lazear/sage) (`v0.15.0-beta.2`, commit `4a051b2`). Releases `v0.1.1`–`v0.1.9` were originally published under the prior working name `sage-glyco`.

## [v0.1.13] - 2026-12-31

### Added
- **11 curated Tree-of-Life static glycan databases:** Replaced oversized combinatorial taxonomic grids with compact, biologically curated, GlyTouCan-stamped TSVs embedded via `include_str!` (`crates/sage/data/tree_of_life_manifest.json`): `mammalian_nonhuman` (`501`), `fish_amphibian` (`175`), `avian` (`172`, `5` NeuGc entrapment), `viral` (`130`, `4` NeuGc entrapment), `plant` (`78`, `5` sialic entrapment, zero mammalian sialyl-mucin O-glycans), `bacterial` (`76`, `76/76` GlyTouCan, `30` O-linked cores), `archaeal` (`62`), `insect` (`60`, `5` sialic entrapment), `nematode` (`53`, `3` sialic entrapment), `protist_algal` (`49`), and `fungal` (`31`, `5` sialic/fucose entrapment). `default` (`647`) and `human_serum` (`344`) remain unchanged for backward compatibility.
- **`c` / `z` matched-ion series output:** `extract_matched_ions_for_psm()` now emits `ion_series: "c"` (`c{i}`, `c{i}+G`) and `ion_series: "z"` (`z{j}`, `z{j}+G`) rows in `results.sage_glycoproteomics.matched_ions.tsv` for `etd`, `ethcd`, `etcid`, and `ai_etd` modes (verified on `HGI_B_ethcd_n_linked`: `1,838 c` + `1,867 z`).
- **`[FDR_DIAG]` debug tracing:** Logs top-10 ranked candidates when `pass_joint_1pct == 0 && n_t >= 50`.
- **New regression tests (`223 → 228` workspace tests passing):** Tree-of-Life clade/isobaric invariants, FDR permutation invariance, oxonium-only negative control, `c`/`z` matched-ion emission, and offset-shifted MS1 isotope envelope recovery.

### Changed
- **Upstream telemetry disabled by default:** `sage-cli` no longer phones home to `telemetry.lazear.org` (`--disable-telemetry-i-dont-want-to-improve-sage` retained as a compatibility no-op).
- **Standard empirical `D / T` FDR across all strata:** Replaced `v0.1.11` Jeffreys `(D + 0.5) / (T + 0.5)` continuity correction to match upstream `lazear/sage`, `pGlyco3`, and `MetaMorpheus` (recovers `timsTOF_1691_both` `0 → 38` and `HGI_B_ethcd_n_linked` `75 → 102`, with `0` entrapment across all 13 benchmark runs; `q0_target_fraction` and `entrapment_hits` reported honestly in `run_metadata.json`).

### Fixed
- **1:1 reversed-sequon decoy symmetry:** Decoy peptides now use `has_reversed_sequon()` only (not `has_consensus_or_reversed_sequon()`), eliminating ~2× decoy database inflation.
- **Single-energy `HCD` oxonium triage:** Relaxed `DissociationMode::Hcd` to `ox_count >= 1 || ox_quiet_count >= 2 || ox_int_frac >= 0.005` (`SceHcd` unchanged at `>= 2`).
- **MS1 isotope-envelope anchoring & neutral LDA imputation:** Added stack-only `ElementalFormula::isotope_envelope_shifted(&self, offset: i32)` anchored at `M + iso_rung` (offset-stratified cosine medians within `< 0.02` across `aAGP_tryp` `0.0147`, `aAGP_chymo` `0.0010` on offsets `0–2`, and `timsTOF_1002` `0.0171`), and replaced missing-MS1 `0.0` LDA encoding with the stratum median of available cosines.
- **`C13`-safe decoy glycan Y-ladder shift:** Moved `decoy_shift_da` from `[1.0, 30.0)` to `[5.5, 30.0)` Da to avoid `1×C13..5×C13` isotope ladder collisions.
- **Deterministic FDR tie-breaking:** Added `scan` → `peptide` → `glycan_composition` tie-breakers to all three `fdr.rs` sorts.
- Updated stale `tests/config-cli.json` (`decoy_prefix` → `decoy_tag`; removed legacy `fragment_min_mz` / `fragment_max_mz`).

## [v0.1.12] - 2026-12-30

### Added
- **Unassigned spectra list (`EXPERIMENTAL`, opt-in):** New `--unassigned-spectra` / `--no-unassigned-spectra` CLI flags and config keys (`unassigned_spectra`, `unassigned_min_tier`, `unassigned_decoy_control`) emitting scan-sorted `results.sage_glycoproteomics.unassigned_spectra.tsv` (29 columns; empty field = `not_observable`) and per-file/regime `results.sage_glycoproteomics.unassigned_summary.json` with balanced denominators (`identified + listed + no_evidence + unjudgeable == total_ms2`), 8 mutually exclusive categories, `+11.0 Da` shifted-oxonium null control, and verified zero scoring/FDR feedback.
- **Substituent registry & default M6P glycans:** Added table-driven `Pho`/`Sulf` parsing (`Ph` accepted as an input alias for `Pho`; canonical output `Pho()`/`Sulf()`) with strict unknown-token errors and `m/z 243.0269` phospho-hexose scoring. Expanded the built-in glycan database (`default_glycan_database.tsv`) from `635` to `647` rows (`551` targets including `12` M6P `Man3–8 HexNAc2 Pho1/Pho2` compositions + `96` `NeuGc` entrapment decoys) with SHA-256 provenance recorded in `run_metadata.json`.
- **Native `etcid` dissociation mode:** First-class `DissociationMode::Etcid` (aliases `et_cid`, `etd_cid`, `et-cid`) with `c`/`z` + neutral-loss scoring and explicit `not_observable` oxonium tracking.
- **Pre-flight memory budgeting:** Estimates peptide pools and peak RSS prior to allocation (`SAGE_GLYCO_MEMORY_BUDGET_MB` or 75% of host RAM), refuses predicted-OOM and `semi_enzymatic` explosions upfront, and records `preflight_estimate` and `peak_rss_mb` in `run_metadata.json`.
- **Progress logging & batch checkpointing:** Periodic progress logs (every 2,000 spectra), `regime_throughput` timing metadata, hot-loop memory optimizations, and atomic `glyco_checkpoint.json` with `--resume` for multi-file `--glycan` runs.
- **`EXPERIMENTAL` labeling & promotion criteria:** Clear `[EXPERIMENTAL]` tags across CLI `--help`, config, and `run_metadata.json`.
- **Attribution:** Added `Google Orchestrator (Gemini Neon High)` to AI-assisted engineering credits in `README.md`, `CITATION.cff`, and `run_metadata.json`.

### Changed
- Expanded `results.sage_glycoproteomics.tsv` from `48` to `50` columns by adding `linkage_class` and `pool_origin`.
- Isolated Pass-2 open-delta identifications into `results.sage_glycoproteomics.open_pass2.tsv`, preserving `dissociation_mode` and disambiguating the `0.0095 Da` `Pho`/`Sulf` mass split.
- Added `--include-unoccupied` and `--no-write-matched-ions` CLI flags; stopped emitting empty `results.sage.tsv` when `include_unoccupied` is `false`; enriched `run_metadata.json` with `output_layers_emitted`, `forced_overrides`, `effective_config`, and `unsupported_modification_warnings`.

### Fixed
- **Strict config validation:** Added `#[serde(deny_unknown_fields)]` and recursive unknown-key rejection across all config nesting levels, propagated `Da`/`Pct` tolerances, enforced `max_glycans` in `1..=2`, and rejected incompatible flags (`--parquet`, `--write-pin`, LFQ, TMT) when `--glycan` is enabled.
- **N/O pool isolation & localization:** Gated `Hex >= 3 && HexNAc >= 4` N-core compositions out of `o_linked` and the `O` pool in `both`, refined Core-1 and `N+O` site selection, gated pairwise di-O on `glycan_count >= 2`, preserved `FucosylationIsomer::Unassigned` in closed search, and keyed `site_occupancy_summary.csv` by `(file, peptide)`.
- **Library provenance & decoy labeling:** Enforced strict `role`/`linkage_class` parsing, deterministic sorting with stable `entry_id`, SHA-256 verification for presets, preserved `definition_level`, merged protein lists on deduplication, and labeled `"Decoy"` / `"JunctionUnlocalized"` explicitly.
- **O-glycan FDR stability:** Kept the `v0.1.11` adaptive Jeffreys / empirical `D/T` implementation in `crates/sage/src/glycan/fdr.rs` to preserve O-linked recovery (`223/223` tests passing). A redesigned small-n O-linked FDR method is planned for a future release.

### Documentation
- Expanded `DOCS.md` with a complete technical reference below the upstream Sage link, and updated `README.md`, `examples/tutorial.md`, and `CITATION.cff` for `v0.1.12`.

## [v0.1.11] - 2026-12-24
### Changed
- Made unoccupied base-Sage peptide search (`include_unoccupied`) opt-in (`false` by default in `GlycanSearchParameters` and `GlycanOptions`) to keep peak RSS low (`~1.9–2.6 GB`); set `"include_unoccupied": true` inside `"glycan"` to emit `results.sage.tsv` and `site_occupancy_summary.csv`.
- Revised CID scoring (`crates/sage/src/glycan.rs`): removed the `da.min(0.25)` `backbone_frag_ppm` clamp and the stacked `0.60` `matched_y < 2` penalty; raised CID `mode_backbone_scale` from `0.15` to `0.75` (`0.85` EThcD, `1.0` otherwise); restored precursor mass-accuracy weighting for high-resolution Orbitrap CID (`ppm_pen_w = 2.5` when `prec_ppm <= 15.0`, `0.5` for wider precursors, `0.15` for `timsTOF`).
- Updated version metadata (`Cargo.toml` for `sage-core` and `sage-cli`, `Cargo.lock`, `CITATION.cff`, `README.md`, `examples/tutorial.md`, `run_metadata.json`) to `0.1.11` and added `Gemini Helium (Medium)` alongside `Gemini 4 Hydrogen (Medium)` in AI-assisted engineering attribution.

### Fixed
- Standalone `o_linked` GlcNAc/GalNAc specificity (`crates/sage/src/glycan.rs`): pre-computes spectrum-level oxonium isomer ratio (`138/144`) once per spectrum, skips strongly GlcNAc-dominant (`ratio >= 3.0`) N-glycopeptide spectra on oxonium-diagnostic regimes, and applies GalNAc-enriched oxonium bonuses (`+20.0` for `ratio <= 1.0`, `+10.0` for `ratio <= 1.5`).
- Adaptive FDR continuity correction (`crates/sage/src/glycan/fdr.rs`): uses Jeffreys `(D + 0.5) / (T + 0.5)` continuity correction only when `total_targets >= 50` on non-CID, non-O-only strata; uses plain empirical `D / T` for `CID`, standalone `o_linked`, and small cohorts (`< 50` targets) so decoy-free top hits are not blocked from clearing `q <= 0.01`.

## [v0.1.10] - 2026-12-24
### Changed
- Renamed project and CLI binary from `sage-glyco` to **Sage-Glycoproteomics** (`sage-glycoproteomics`, output `results.sage_glycoproteomics.tsv`), establishing clean `main` (`lazear/sage` `4a051b2`) + `glycoproteomics` branches and updated CLI help/log output.

### Added
- Site macro-occupancy workflow (`include_unoccupied` / `--no-include-unoccupied`): routes oxonium-negative and unmatched spectra through base Sage under independent 1% spectrum FDR (`results.sage.tsv`) and writes `site_occupancy_summary.csv`.
- User-supplied contaminant FASTA merging (`--contaminant-fasta`, `contaminant_tag`), optional matched-ion export (`--write-matched-ions`), `allow_neugc` target/decoy reform, and experimental multi-glycosite pairing (`max_glycans` up to `3`, default `1`).
- Split-index `mode = "both"` acceleration and MS1 composition-aware isotope envelope scoring.
- Jeffreys `(D + 0.5) / (T + 0.5)` continuity correction for peptide and glycan FDR estimation (replacing `(D + 1) / T`).
- Paired HCD/EThcD-to-CID best-practice guidance in `examples/tutorial.md` and project history note in `README.md`.

### Fixed
- Enforced `monoisotope_offset >= 0` across all dissociation regimes (`eff_lo = 0`), eliminating systematic `Fuc(2)` vs. `NeuAc(1)` swaps in `EThcD`.
- Counted cross-cleavage junction N-sequons via `glycosite_pos` in `site_occupancy_summary.csv` and auto-enabled `c`/`z` fragment ions for base-Sage unoccupied searches in `EThcD`/`ETD`/`AI-ETD` modes.
- Fixed Docker release CI (`Dockerfile`, `.github/workflows/docker.yml`).

## [v0.1.9] - 2026-12-20
*(released under prior name `sage-glyco`)*
### Added
- Cross-platform GitHub Actions release packaging for Linux, macOS, and Windows (`build.yml` with `contents:write`), and real open-search evaluation metrics in `open_search.rs`.

### Fixed
- Resolved `lfq` and `runner` TODOs and purged dataset-specific test strings.

## [v0.1.8] - 2026-12-20
*(released under prior name `sage-glyco`)*
### Added
- Static built-in N+O glycan database (`crates/sage/data/default_glycan_database.tsv`, 635 GlyTouCan-annotated entries covering N-linked, O-linked, and `NeuGc` entrapment decoys) and custom static TSV override (`--glycan-db <PATH>` / `"glycan": { "database": "<PATH>" }`) supporting 1/2-column minimal and 8-column MIRAGE/GlyTouCan provenance schemas; updated `README.md` and `examples/tutorial.md` with custom TSV examples and `5..50` peptide length defaults.

## [v0.1.7] - 2026-12-20
*(released under prior name `sage-glyco`)*
### Added
- Modularized `crates/sage/src/glycan/` (`scoring.rs`, `localization.rs`, `triage.rs`, `candidates.rs`, `composition.rs`, `fdr.rs`, `library.rs`, `open_search.rs`).
- GlyTouCan accession and `definition_level` TSV columns (`preset_tier_glytoucan.tsv` and 344/344 composition-level GlyTouCan accessions in `human_serum_glycans.tsv`).
- 9-feature LDA with `decoy_p98` Pass-1 initialization, Pass-2 open-delta discovery, windowed hyperscore, adaptive `ppm_sigma`, timsTOF O-oxonium bonus, CID 80-peak Y-voting (`matched_y >= 2` anchor), and ETD `cz_norm_adj` / `base_intensity` normalization.

## [v0.1.6] - 2026-12-20
*(released under prior name `sage-glyco`)*
### Added
- Cross-cleavage C-terminal `N-[KR]-[STC]` sequon indexing; bare `c`/`z` and `3+` glyco-`c`/`z` ions, length normalization, consecutive run bonus, `Y0+Y1` co-occurrence bonus, and `Hex >= 1` N-core check.

### Fixed
- 2-pass LDA and runner-up `delta_score` calculation, 2.5 ppm LDA calibration, and CID neutral-loss scoring.

## [v0.1.5] - 2026-12-19
*(released under prior name `sage-glyco`)*
### Added
- Structured glycan library module (`library.rs`), `YComplementaryIndex` pre-screening, isotope envelope handling, regime triage, sialic-acid loss hypotheses (`allow_sialic_loss`), `timsTOF` `tolerance_1_k0` ion mobility windowing, 6-feature LDA + FLR audit, Pass-2 open-delta search foundation, and additive TSV schema.

### Fixed
- Bypassed `YComplementaryIndex` pre-filter for `c`/`z`-dominated `EThcD` spectra.

## [v0.1.4] - 2026-12-18
*(prior name `sage-glyco`)*
### Added
- Expanded `ETD`/`EThcD` coverage, hard `m/z 308/290` `NeuGc` oxonium gate, CID noise suppression, and initial `README.md`.

## [v0.1.3] - 2026-12-18
*(prior name `sage-glyco`)*
### Added
- Absolute `Da` fragment tolerance for ion-trap `CID`, extended `auto` dissociation dispatch, `NeuAc`/`NeuGc` oxonium gating, and Rust CI workflow.

## [v0.1.2] - 2026-12-18
*(prior name `sage-glyco`)*
### Added
- Context-aware glycan libraries (`human_serum`, `plant`, `fungal`, `viral`), `NeuGc` entrapment decoys, `delta_score` LDA feature, and non-canonical `N-X-C` sequon support.

## [v0.1.1] - 2026-12-18
*(prior name `sage-glyco`)*
### Added
- Initial intact N/O-glycoproteomics search engine forked from `lazear/sage` (`v0.15.0-beta.2`, commit `4a051b2`): 18-plex oxonium ion triage, vectorized precursor mass-offset lookup, `Y`-ion ladder and backbone scoring, and 2D target-decoy FDR.

---

## Upstream Sage History (lazear/sage)

## [v0.15.0]
### Added
- Support for named modifications using `{"mass": 15.9949, "name": "UniMod:35"}`
- Radical z ions for ETD/ECD: set `database.ion_kinds` to `["c", "z_radical"]`. The existing `"z"` option retains the non-radical ion type.
- IDPicker-based protein grouping with picked group FDR control (`protein_grouping` setting, enabled by default). Proteins are grouped using a bipartite graph greedy set cover approach, and protein group-level q-values are reported via target-decoy competition. New output columns: `protein_groups`, `num_protein_groups`, `protein_group_q`.
- `protein_grouping_peptide_fdr` parameter to control the peptide FDR threshold used for confident peptides during protein grouping (default: 0.01)
- Initial support for LFQ on data with ion mobility.
- Speedup on the generation of databases when large number of peptides are redundant.
- Database splitting and prefiltering to reduce memory usage (`database.prefilter`, `database.prefilter_chunk_size`, and `database.prefilter_low_memory` settings)
- Per-modification occurrence limits using `{"mass": <mass>, "max_count": <limit>}` entries in `database.variable_mods`; existing bare-mass entries remain supported.
- `database.max_combinations` to cap the number of peptide variants (including the unmodified form) generated from variable modifications, preferring variants with fewer modifications.
- Initial support for searching diaPASEF data
- `override_precursor_charge` setting that forces multiple charge states to be searched
- Cross-cloud storage support: Replaced AWS SDK with the `object_store` crate. Sage now natively supports reading/writing from Amazon S3, Google Cloud Storage, and Azure Blob Storage using `s3://`, `gs://`, and `az://` URL schemes.
- HTML QC report generation (`--write-report`)
- `lfq_settings.peptide_q_value` parameter for controlling which peptides are quantified
- Stack size configuration for Rayon threads
- Allow zero or multiple amino-acids as cleavage restrictions
- CITATION.cff file

### Fixed
- Use neutral NH3 mass in c, x, and non-radical z fragment calculations.
- Handle negative mass errors for .pin files
- Extract precursor m/z from 'isolation window target m/z' if missing
- Selected ion m/z of 0.0 was overwriting precursor.mz
- C/N-term mixup in modification handling
- Bruker `.tdf` filename handling (use parent directory name)
- Performance optimizations on prefiltering
- Picked protein FDR now correctly uses only proteotypic peptides for competition
- Fixed bug in MS1 picked-precursor FDR where target and decoy q-values were not distinguished when assigning them to peaks
- Fixed bug in candidate score ordering that could retain lower-scoring peptide matches during prefiltering
- Track charges on deisotoped ions to correctly report fragment charges and m/z in matched fragment annotations

### Breaking Changes
- Variable modifications must be specified as lists (e.g. `[15.9949]`), rather than single values (e.g. `15.9949`)
- `precursor_ppm` field reports the non-absoluted average mass error, rather than the absoluted average mass error.
- Don't deisotope reporter ion regions if MS2-based TMT/iTRAQ is used
- Removed `fragment_min_mz` and `fragment_max_mz` parameters. These were decreasing the accuracy of preliminary scoring estimation when attempting to annotate multiply-charged, high-m/z ions.
- `sage-cloudpath` no longer exposes the `CloudPath` type. All paths are represented as URLs (`url::Url`). Local paths are converted to `file://` URLs internally.

## [v0.14.7]
### Added
- Added columns missing from parquet output: `semi_enzymatic` and `missed_cleavages`
### Changed
- Fixed ion mobility parsing from some mzMLs
- MGF paths were being lowercased prior to parsing

## [v0.14.6]
### Added
- Support for MGF files
- Support for writing ion mobility measurements to output files: `ion_mobility`, `predicted_mobility`, `delta_mobility` added to primary tsv and parquet reports. Ion mobility is predicted in a similar manner to RT, using a linear model trained on the data from the search.

## [v0.14.5]
### Added
- Support for semi-enzymatic digests (`database.enzyme.semi_enzymatic` parameter)
- Ability to directly export matched fragment ions (e.g. for spectral library or rescoring) with the `--annotate-matches` CLI option. This is compatible with the `--parquet` CLI option as well. Annotations will be written to `matched_fragments.sage.tsv` or `matched_fragments.sage.parquet`
- Sage sends basic telemetry data (version of Sage, run time, OS, # of CPU cores, # of peptides in database, whether LFQ is used) to a remote server. No information about your actual data is sent - e.g. identifications, quantities, organism, or modifications are NOT tracked or reported.  This data will be used to help focus efforts on improving Sage and figuring which features are most used. Please take a look at `crates/sage-cli/src/telemetry.rs` to see exactly what is sent! You can disable sending telemetry data  by using the `--disable-telemetry-i-dont-want-to-improve-sage` CLI flag.
### Changed
- Modified visibility on some crate internals to support the [sagepy project](https://github.com/theGreatHerrLebert/sagepy)
- Added `psm_id` field to various output files to match the new `--annotate-matches` option.
### Removed
- Removed the `ms1_intensity` field from CSV output, since it is essentially useless


## [v0.14.4]
### Added
- **Unstable feature**: Preliminary support for reading Bruker .d folders (ddaPASEF; no MS1/LFQ support yet)
### Changed
- Retention times are converted to minutes
### Fixed
- Fixed bug where charge state 1 would never be searched

## [v0.14.3]
### Fixed
- Hotfix for bug in parquet LFQ writer

## [v0.14.2]
### Added
- `quant.lfq_settings.combine_charge_state` boolean option. By default this is set to `true`, and LFQ is performed on the peptide-level, where all charge states are treated as the same precursor. Setting this to `false` performs LFQ on the peptide-charge-level, where each charge state will be treated separately.
### Changed
- Percolator output format now contains the integer-valued charge state encoded in the `z=other` column, if the charge state is outside the range 2-6 (e.g. a value of 7 will appear in the `z=other` column, rather than it being one-hot encoded)
- LFQ uses the the charge state range from the `precursor_charge` configuration option for tracing MS1 peaks

## [v0.14.1]
### Added
- Added additional output showing search progress if `SAGE_LOG=trace` environment variable is set
- Added additional warnings about precursor tolerances
- Added configuration option `precursor_charge` to make it explicit what charge states are being searched in the case where the mzML does not contain charge state information, or where `wide_window` is turned on.
### Changed
- Added a warning message if variable modifications are specified as single values (e.g. `15.9949`) instead of lists of values (e.g. `[15.9949]`). By v0.15 this will become a hard error and will not parse, to simply some of the internal logic.

## [v0.14.0]
### Added
- Support for parquet file format output. Search results and reporter ion quantification will be written to one file (`results.sage.parquet`) and label-free quant will be written to another (`lfq.parquet`). Parquet files tend to be significantly smaller than TSV files, faster to parse, and are compatible with a variety of distributed SQL engines.
### Changed
- Implement heapselect algorithm for faster sorting of candidate matches (#80). This is a backwards-incompatible change with respect to output - small changes in PSM ranks will be present between v0.13.4 and v0.14.0

## [v0.13.4]
### Fixed
- Bug in mzML parser, where some older specification-compliant mzMLs would not parse. If your mzMLs previously parsed, then there will be no change in behavior. Added a test case

## [v0.13.3]
### Fixed
- Bug in `database.enzyme.restrict` parameter, where `null` values were being overriden with "P" (causing Trypsin/P to behave like Trypsin)

## [v0.13.2]
### Changed
- Subtle change to TMT integration tolerance, and selection of which ion to quantify (most intense). As a result, TMT integration should be more in agreement (if not 100% so) with ProteomeDiscover/FragPipe/etc
- Remove `delta_mass` (precursor ppm) LDA feature - instead, build a delta mass (or ppm) profile using KDE/posterior error calculation code, and use the P(decoy) as a feature for LDA.

## [v0.13.1]
### Changed
- Internal performance and stability improvements for RT prediction & LDA

## [v0.13.0]
### Added
- Better error reporting thanks to @Elendol
- Added support for multiple variable mods for the same amino acid
- Added support for N/C-terminal modifications specific to an individual amino acid

New syntax:
```json
"variable_mods": {
    "M": [15.9949],
    "^Q": -17.026549,
    "^E": -18.010565,
    "[": 42.010565
}
```

Either a single floating point number (-18.0) or a list of floating point numbers ([-18.0, -15.2]) can be supplied as modifications. Support for single values may eventually be phased out to simplify the parser.

### Changed
- Changed "_fdr" columns to "_q" (e.g. "spectrum_q") in "results.sage.tsv" file
- Changed internal data representation of `Peptide` struct to allow for sharing of sequences (using `Arc`) among modified peptides
- Fragment index creation should now be faster

## [0.12.0]
### Added
- Add `wide_window` option to configuration file. This option turns off `precursor_tol`, instead using the isolation window written in the mzML file.
### Changed
- Changed internal calculation of precursor tolerances when searching with `isotope_errors`. The new version should be more accurate. This change also enables a significant boost to search speed for open searches.

## [0.11.2]
### Added
- Add rank & charge features to LDA
### Changed
- One-hot encode charge state information for percolator `.pin` files
- Change PSMId -> SpecId for Mokapot compatibility with `.pin` files

## [0.11.1]
### Added
- Support for additional fragment ion types, via the "database.ion_kinds" configuration option. Valid values are "a", "b", "c", "x", "y", "z"
### Changed
- Sort protein names alphanumerically for each peptide entry. This should enhance stability across runs, and fixes a bug with picked-protein group FDR
- Fix another bug where picked-FDR approaches assume internal decoy generation

### Changed
- Modify order of operations during deisotoping. Deisotoped peaks can contribute intensity to only 1 parent peak now, rather than potentially multiple parent peaks

## [0.11.0]
### Added
- Support for percolator output files (`--write-pin` CLI flag)
- Support for modifying file batch size (`--batch-size N` CLI flag)
- Add `delta_best` feature, which reports the delta hyperscore from the best match to current ranked PSM
- Add Sage version to `results.json` files

### Changed
- Breaking changes to `quant` section of the configuration file format
- Rename `delta_hyperscore` to `delta_next`
- Altered internal scoring algorithm. Rather than consider all MS2 peaks within a m/z tolerance window to be matches to a theoretical spectrum, consider only the closest peak. This should increase the accuracy of # of matched peaks, and subsequent scores
- Overhaul of chimeric scoring, `report_psms` can now be used to search for multiple chimeric spectra
- Completely overhauled the LFQ algorithm: added match-between runs, peak scoring using normalized spectral angle relative to theoretical isotopic envelope, target decoy scoring of MS1 integration
- Fixed bug in picked-peptide FDR that could lead to liberal FDR
- Fixed bug in picked-protein FDR that could lead to conservative FDR
- Fixed bug where using variable protein terminal (e.g. protein N-terminal acetylation) modifications could cause some determinism. This also improves the accuracy of peptide => protein assignment. Unfortunately this fix has performance implications, causing creation of the fragment index to take up to ~2x as long.

### Removed
- Remove `no-parallel` CLI flag, and `parallel` configuration file entry

## [0.10.0]
### Added
- Retention times are now globally aligned across files
- RT prediction is then performed on all files at once (on aligned RTs), rather than one file at a time - previously, there were many instances where some files in a search could not have RTs predicted, decreasing the effectiveness of delta_rt as a feature for LDA.

### Changed
- Peptide sequences within a protein are now deduplicated - previously, repeated peptides would be called multiple times for the same protein (e.g. num_proteins > 1 even if the peptide was unique)

## [0.9.4]
### Changed
- Fix issues with RT prediction (and occasionally LDA) that arise from 0's being present on the diagonals of the covariance matrix (small amount of regularization added)

## [0.9.3]
### Added
- Allow users to set minimum number of matched b+y ions for reporting PSMs (`min_matched_peaks`)

### Changed
- Internal code for calculating factorials

## [0.9.2]
### Added
- Added option for TMT signal/noise quantification, if noise values are present in mzML

## [0.9.1]
### Changed
- FASTA file path, JSON configuration file can now be specified as "s3://" paths, allowing Sage to run completely disk-free

## [0.9.0]
### Added
- Support for non-specific digests, N-terminal enzymatic digestion

## [0.8.1]
### Added
- `quant.tmt_level` configuration option to enable MS2 (or MSn) isobaric quantification

## [0.8.0]
### Added
- Support for protein N-terminal ('['), C-terminal (']') as well as peptide C-terminal ('$') modifications
- Support for k-combinations of variable modifications. This can be specified with the `database.max_variable_mods` parameter

## [0.7.1] - 2022-11-04
### Changed
- Fix bug with in silico digest: Logic around overwriting decoys with target sequences was incorrect peptides shared between targets/decoys were being annotated as decoy peptides but assigned to non-decoy proteins. We now make sure that they are assigned to non-decoy proteins and also annotated as target sequences.

## [0.7.0] - 2022-11-03
### Added
- Add support for user-specified enzymes to JSON file.  `database.enzyme.sites` and `database.enzyme.restrict` are limited to valid amino acids
- Sage can now search MS2 spectra without annotated precursor charge states. Default behavior is to search with z=2, z=3, z=4, and then merge the PSMs for scoring

### Changed
- Configuration file schema changed. `peptide_min_len`, `peptide_max_len`, `missed_cleavages` are now specified under `database.enzyme` in the JSON file
- Internal behavior of Sage was changed to enable deterministic searching
- Docker file changed from Alpine to Debian


## [0.6.0] - 2022-11-01
### Added
- Changelog
- `rank` column added to output file
- `database.generate_decoys` parameter, which turns off internal decoy generation. This enables the use of FASTA databases for SearchGUI/PeptideShaker

### Changed
- Base ProForma v2 notation is used for peptide modifications, i.e. "\[+304.2071\]-PEPTIDEM\[+15.9949\]AAC\[+57.0214\]H"
- `scannr` column now contains the full nativeID/spectrum title from the mzML file, i.e. "controllerType=0 controllerNumber=1 scan=30069"
- `discriminant_score` column renamed to `sage_discriminant_score` for PeptideShaker recognition
- `database.decoy_prefix` JSON option changed to `database.decoy_tag`. This allows decoy tagging to occur anywhere within the accession: "sp|P01234_REVERSED|HUMAN"
- Output file renamed:  `results.pin` to `results.sage.tsv`
- Output file renamed: `quant.csv` to `quant.tsv`
- Rename `pin_paths` to `output_paths` in results.json file


## [0.5.1] - 2022-10-31
### Added
- Support for selenocysteine and pyrrolysine amino acids

## [0.5.0] - 2022-10-28
### Added
- Ability to directly read/write files from AWS S3

### Changed
- Processing files in parallel processes them in batches of `num_cpus / 2` to avoid memory issues
- Fixed bug where `protein_fdr` was erroneously assigned to `peptide_fdr` output field
- Additional parallelization for assignment of PEP, FDR, writing output files

## [0.4.0] - 2022-10-18
### Added
- Label free quantification can be enabled by turning on `quant.lfq` JSON parameter 
- Commmand line arguments can be used to override configuration file

## [0.3.1] - 2022-10-06
### Added
- Workflow contributions from [@wfondrie](https://github.com/wfondrie).

### Changed
- Don't parse empty MS2 spectra

## [0.3.0] - 2015-09-15
### Added
- Retention time prediction
- Ability to filter low-number b/y-ions for faster preliminary scoring (`database.min_ion_index` option)
- Ability to toggle retention time prediction (`predict_rt`)
