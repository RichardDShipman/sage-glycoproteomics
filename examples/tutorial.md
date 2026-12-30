# Sage-Glycoproteomics Tutorial & Walkthrough

This tutorial demonstrates how to run intact N-linked and O-linked glycopeptide identification using **Sage-Glycoproteomics** across HCD/sceHCD, EThcD/ETciD/ETD, ion-trap CID, and Bruker `timsTOF-PASEF` datasets.

---

## 1. Prerequisites

Compile and test the release binaries:
```bash
cargo test --release -j 4
cargo build --release -j 4
```
Compiled binaries are placed at `target/release/sage` and `target/release/sage-glycoproteomics`.

---

## 2. Running an Intact N-Linked Glycoproteomics Search (HCD / sceHCD)

Create a `config.json` with `"glycan"` options:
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
    "fdr_threshold": 0.01
  }
}
```

Run the search:
```bash
sage-glycoproteomics config.json sample.mzML --glycan --fragmentation sce_hcd -o results/
```

### What Happens Behind the Scenes:
1. **In-Silico Digest & Sequon Indexing:** The FASTA database is digested and filtered for consensus `N-[!P]-[S|T|C]` sequons (including cross-cleavage C-terminal `N-[KR]-[STC]` sequons) with symmetric target/decoy indexing.
2. **18-Plex Oxonium Triage:** Each MS2 spectrum is scanned for 18 diagnostic carbohydrate oxonium ions (`m/z` 127.0500–657.2349), including `NeuAc` (`292.103`/`274.092`) vs. `NeuGc` (`308.098`/`290.087`) consistency.
3. **Precursor Deconvolution & $Y$-Ion Screening:** Target peptide masses are computed via $\vec{M}_{\text{target}} = M_{\text{neutral}} - \vec{M}_{\text{glycan}}$ across monoisotopic and isotopologue offsets and queried via $O(\log N)$ binary search.
4. **Regime-Aware Fragment Scoring:** Core $Y$-ions ($Y_0, Y_1, Y_{1+\text{Fuc}}, Y_2, Y_{\text{core}}$), windowed $b/y$ peptide backbone ions, complementary $b_i + y_{n-i}$ cleavage pairs, and (for `EThcD`/`ETD`) glycan-retaining $c/z^\bullet$ ions are scored.
5. **2-Pass 10-Feature Diagonal Fisher LDA & Joint 2D FDR:** A 2-pass standardized 10-feature Fisher-style discriminant rescores PSMs alongside per-scan randomized decoy $Y$-ion shifting using `v0.1.11` adaptive Jeffreys `(D + 0.5) / (T + 0.5)` for `>= 50` non-CID non-O-only strata and empirical `D / T` for `o_linked`, `cid`, and small `< 50`-target cohorts (`q_value <= 0.01`, `glycan_q_value <= 0.01`), with `fdr_audit` written to `run_metadata.json`. *(Small-n O-linked FDR redesign `T08` is deferred past `v0.1.12`.)*
6. **Output:** `results/results.sage_glycoproteomics.tsv` (**50 columns**, including `glytoucan_accession`, `definition_level`, `linkage_class`, and `pool_origin`), `glycan_composition_summary.csv`, `run_metadata.json` (with `effective_config`, `preflight_estimate`, `peak_rss_mb`, `forced_overrides`, `output_layers_emitted`, `regime_throughput`, and `fdr_audit`), and—when requested—`results.sage_glycoproteomics.open_pass2.tsv`, `results.sage_glycoproteomics.matched_ions.tsv` (disable with `--no-write-matched-ions`), or `results.sage_glycoproteomics.unassigned_spectra.tsv` + `results.sage_glycoproteomics.unassigned_summary.json` (`EXPERIMENTAL`).

---

## 3. Regime-Specific Configurations

### Hybrid EThcD (`ethcd`), ETciD (`etcid`) & Pure ETD (`etd`)
- Set `"fragmentation_mode": "ethcd"`, `"etcid"` (native first-class mode in `v0.1.12-rc`; aliases `et_cid`, `etd_cid`, `et-cid`), or `"etd"` (with `"oxonium_triage": false` when low-$m/z$ cutoff excludes `m/z 204`).
- `c`/`z•` ions and glycan-retaining `c/z + glycan` fragments drive both peptide identification and glycosite localization (`localization_prob`, `Level1`–`Level3`). In `etcid`, unobservable `oxonium_b` evidence in the unassigned spectra list is encoded as empty (`not_observable`), never `"0"` (`absent`).

### Ion-Trap CID (`cid`)
- Set `"fragment_tol": { "da": [-0.5, 0.5] }` and `"fragmentation_mode": "cid"` (and `"oxonium_triage": false` if low-$m/z$ cutoff excludes `m/z 204`).
- **Best practice for resonant `CID` (`CIDpd2`):** Ion-trap `CID` primarily cleaves glycosidic bonds (`Y`-ion ladders) rather than peptide `b`/`y` backbones. Because a target peptide and its mass-matched `rev_` decoy share identical `Y`-ion masses, standalone `CID` cannot reliably separate target vs. decoy peptides at `1%` 2D FDR (`glycan_q_value <= 0.01` passes on `90.3%` of `HGI_A` candidates, while peptide `q_value` plateaus near `0.33`). Pair `CID` scans with their sibling **`HCD` or `EThcD`** precursor scan for peptide identification and use `CID` for glycan composition/topology confirmation.

### Bruker `timsTOF-PASEF` (`timstof_pasef`)
```bash
sage-glycoproteomics config.json sample_timstof.d --glycan --fragmentation timstof_pasef --tolerance-1-k0 0.05 -o results_timstof/
```
Reports `inverse_k0` ($1/K_0$) and Mason-Schamp $\text{N}_2$ collision cross section (`ccs_angstrom2`).

---

## 4. Static Glycan Database, O-Linked Search & Custom Databases

Set `"mode": "o_linked"` (or `"both"`) to search Ser/Thr-linked mucin-type glycopeptides using the built-in static N+O glycan database (`crates/sage/data/default_glycan_database.tsv`, **`647` entries** in `v0.1.12-rc`: `551` target incl. `12` M6P `Man3–8 HexNAc2 Pho1/Pho2` compositions + `96` `NeuGc` entrapment decoys). `Hex>=3 && HexNAc>=4` compositions are gated out of `o_linked` evaluation and the `O` pool in `both` mode. Substituent tokens use canonical `Pho()`/`Sulf()` (input alias `Ph` accepted for `Pho`; unknown tokens fail loud). This static database behaves analogously to a proteome FASTA file:

- **Built-in presets:** `"default"` (`647` N+O+M6P entries, used automatically when `"library"` is omitted), `"human_serum"` (`344` entries), `"plant"`, `"fungal"`, and `"viral"`.
- **Custom static TSV database:** Pass `--glycan-db /path/to/custom_glycans.tsv` on the command line or set `"database"` in `config.json` (which overrides `"library"`):

```json
"glycan": {
  "mode": "both",
  "database": "/path/to/custom_glycans.tsv"
}
```

Custom TSV files support both **minimal 1/2-column** (`composition` plus optional `decoy`/`entrapment` flag) and **8-column MIRAGE/GlyTouCan provenance** (`composition`, `glytoucan`, `definition_level`, `linkage_class`, `role`, `tier`, `species`, `source`) headers, with `#`/`%` comment lines ignored.

**Example 1 — Minimal 1/2-Column Format (Byonic / FragPipe compatible):**
```tsv
# Custom N/O glycan list (comments starting with '#' or '%' are ignored)
Hex(8)HexNAc(2)
Hex(5)HexNAc(4)NeuAc(2)
Hex(1)HexNAc(1)NeuAc(1)
Hex(5)HexNAc(4)NeuAc(1)NeuGc(1)	entrapment
```

**Example 2 — Full 8-Column MIRAGE / GlyTouCan Provenance Format:**
```tsv
composition	glytoucan	definition_level	linkage_class	role	tier	species	source
Hex(8)HexNAc(2)	G62765YT	composition	N	target	default	Homo sapiens	GNOme_GlyTouCan
Hex(5)HexNAc(4)NeuAc(2)	G09427KT	composition	N	target	human_serum	Homo sapiens	GNOme_GlyTouCan
Hex(1)HexNAc(1)NeuAc(1)	G43417JG	composition	O	target	human_serum	Homo sapiens	GNOme_GlyTouCan
Hex(5)HexNAc(4)NeuAc(1)NeuGc(1)	G15517QG	composition	N	entrapment	human_serum	Non-human	GNOme_GlyTouCan
```

---

## 5. Site Macro-Occupancy (`site_occupancy_summary.csv`, Opt-In)

Set `"include_unoccupied": true` inside `"glycan"` (or pass `--include-unoccupied`) when running `--glycan` to route oxonium-negative and unmatched spectra through base **Sage** under an independent `1%` spectrum FDR (`results.sage.tsv`), keeping the intact glycopeptide 2D-FDR pool (`results.sage_glycoproteomics.tsv`) untouched. When `include_unoccupied` is `false` (default), empty `results.sage.tsv` files are not emitted. `site_occupancy_summary.csv` is keyed by `(file, peptide)` and reports `occupied_ms1_xic`, `unoccupied_ms2_tic`, and `NA_cross_domain` explicitly so MS1 XIC and MS2 TIC quantities are never conflated.

---

## 6. Unassigned Spectra List (`EXPERIMENTAL`, Opt-In)

Add `--unassigned-spectra` (requires `--glycan` or a `glycan` config section) or set these keys inside `"glycan"`:

```json
"glycan": {
  "unassigned_spectra": true,
  "unassigned_min_tier": "G1",
  "unassigned_decoy_control": true
}
```

- Outputs scan-sorted `results.sage_glycoproteomics.unassigned_spectra.tsv` (`29` columns; empty field = `not_observable`) and per-file/regime `results.sage_glycoproteomics.unassigned_summary.json` balancing `identified + listed + no_evidence + unjudgeable == total_ms2`:
  - **Spectrum, Precursor & Oxonium (9):** `scan`, `file`, `rt_min`, `precursor_mz`, `charge`, `neutral_mass`, `inverse_k0`, `ccs_angstrom2`, `oxonium_count`
  - **Classification & Evidence Observability (13):** `regime`, `primary_category`, `glycan_tier`, `peptide_tier`, `oxonium_b`, `y0_y1_ladder`, `neutral_losses`, `peptide_by`, `peptide_cz`, `precursor_arithmetic`, `killing_gate`, `cause_code`, `attachment_class`
  - **Near-Miss & Provenance (7):** `near_miss_peptide`, `near_miss_composition`, `near_miss_score`, `near_miss_delta_da`, `glytoucan_accession`, `definition_level`, `site_claim`
- `unassigned_min_tier` defaults to `"G1"`; `unassigned_decoy_control` defaults to `true` (adds `+11.0 Da` shifted-oxonium null rate alongside entrapment/decoy reuse; both `true` and `false` produce zero-feedback PSM parity and Jeffreys rates that are never exact `0.0`).
- **Pass-2 Open-Delta Search:** Writes separately to `results.sage_glycoproteomics.open_pass2.tsv` (preserving true `dissociation_mode` and disambiguating `Pho` vs `Sulf` within `0.0095 Da`).
- **Pre-Flight Budgeting & Checkpointing:** `preflight.rs` estimates peak RSS before allocation and refuses predicted OOMs (override budget with `SAGE_GLYCO_MEMORY_BUDGET_MB`). Use `--resume` to resume from atomic `glyco_checkpoint.json` across multi-file batches.
- **Promotion Criteria (`EXPERIMENTAL` → stable):** Leaving `EXPERIMENTAL` requires (1) passing `T13` acceptance checks across local and off-laptop benchmark cohorts (incl. `PXD010333`, `PXD025859`, `PXD028484`, `PXD037755`, `PXD044641`, `PXD047517`, `PXD041642`), (2) verified calibrated false-evidence / FDR control with zero unexplained entrapment bleed, (3) empirical PI review of `Pho` `m/z 243.0269` (`D6`) and `unassigned_decoy_control` (`D2`), and (4) explicit sign-off from Principal Investigator Richard David Shipman III.

---

## 7. Multi-File Sequential Execution

For memory-constrained workstations (e.g., 16–24 GB RAM), run files sequentially with bounded threads:
```bash
RAYON_NUM_THREADS=2 sage-glycoproteomics config.json sample.mzML --batch-size 1 --no-write-matched-ions --disable-telemetry-i-dont-want-to-improve-sage -o results/
```
