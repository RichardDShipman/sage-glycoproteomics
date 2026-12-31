# Sage-Glycoproteomics — Agent Usage Guide (`AGENTS.md`)

> Operational rules for AI agents **running and using** `sage-glycoproteomics` for intact N- and O-glycoproteomics searches.

---

## 1. Execution & Resource Rules

1. **Process one file at a time sequentially:** always pass `--batch-size 1` and run under low priority (`nice -n 19`) to keep host memory predictable.
2. **Pre-flight memory budget:** `sage-glycoproteomics` estimates peptide pools and peak RSS before allocation and refuses predicted-OOM runs. Override the budget with `SAGE_GLYCO_MEMORY_BUDGET_MB=<MB>` when needed.
3. **Telemetry:** disabled by default in `sage-glycoproteomics` (`--disable-telemetry-i-dont-want-to-improve-sage` is accepted as a no-op for CLI compatibility).
4. **Input formats:** prefer `.mzML` (preserves MS1 spectra for isotope-envelope scoring) over `.mgf` (MS2-only; `ms1_envelope_available=false`). Bruker `.d` directories are also supported.

---

## 2. Standard CLI Commands

```bash
# Intact glycopeptide search (one file at a time)
sage-glycoproteomics config.json --batch-size 1 --glycan

# Override glycan database with a custom TSV file
sage-glycoproteomics config.json --batch-size 1 --glycan --glycan-db path/to/custom.tsv

# Override dissociation mode from the CLI
sage-glycoproteomics config.json --batch-size 1 --glycan --fragmentation ethcd

# Merge contaminant FASTA prior to decoy generation
sage-glycoproteomics config.json --batch-size 1 --glycan --contaminant-fasta cRAP.fasta

# Opt-in unassigned spectra audit and unoccupied-peptide site occupancy
sage-glycoproteomics config.json --batch-size 1 --glycan --unassigned-spectra --include-unoccupied

# Resume a multi-file run from glyco_checkpoint.json
sage-glycoproteomics config.json --batch-size 1 --glycan --resume

# Emit [FDR_DIAG] debug trace when pass_joint_1pct == 0 && n_t >= 50
SAGE_LOG=info,sage_core::glycan::fdr=debug sage-glycoproteomics config.json --batch-size 1 --glycan
```

---

## 3. Configuration Rules (`config.json`)

The config parser enforces strict unknown-key rejection (`deny_unknown_fields`):
- Use `database.decoy_tag` (do **not** use legacy `database.decoy_prefix`).
- Do **not** include `database.fragment_min_mz` or `database.fragment_max_mz`.
- Do **not** copy derived keys (`precursor_tol_da`, `precursor_tol_ppm`, `fragment_tol_da`, `fragment_tol_ppm`) from `run_metadata.json` `effective_config` back into `config.json`.
- For non-canonical/bacterial/archaeal glycomes where oxonium triage or core Y-ions may be absent, explicitly configure `"oxonium_triage": false` and `"require_core_fragments": false`.
- **Unsupported flags with `--glycan`:** `--parquet`, `--write-pin`, LFQ, and TMT fail loudly and are only supported in base-Sage mode (without `--glycan`).

### Dissociation Modes (`glycan.fragmentation_mode` / `--fragmentation`)
- Standard: `hcd`, `sce_hcd`, `cid`, `etd`, `ethcd`, `etcid`
- Experimental: `ai_etd`, `timstof_pasef`, `auto`

---

## 4. Choosing the Right Glycan Database (`glycan.library`)

Always select the smallest biologically appropriate preset for the sample's clade to minimize decoy collisions and runtime:

| Preset (aliases) | Rows | Best For |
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

## 5. Interpreting Outputs & Quality Control

Per-run outputs written to `output_directory`:
- `results.sage_glycoproteomics.tsv` (`50` columns) — accepted intact glycopeptide PSMs at 1% empirical 2D `D/T` FDR (`q_value <= 0.01 && glycan_q_value <= 0.01`).
- `results.sage_glycoproteomics.matched_ions.tsv` — matched `oxonium`, `Y`, `b`, `y`, plus `c`/`c+G` and `z`/`z+G` for `etd`, `ethcd`, `etcid`, and `ai_etd` (disable with `--no-write-matched-ions`).
- `glycan_composition_summary.csv` — per-composition identification counts.
- `run_metadata.json` — provenance, SHA-256 library digest, `effective_config`, `n_targets`/`n_decoys`, `entrapment_hits`, `q0_target_fraction`, `preflight_estimate`, and `peak_rss_mb`.
- `glyco_checkpoint.json` — progress checkpoint for `--resume`.
- Optional: `results.sage_glycoproteomics.unassigned_spectra.tsv` + `results.sage_glycoproteomics.unassigned_summary.json` (`--unassigned-spectra`), `results.sage.tsv` + `site_occupancy_summary.csv` (`--include-unoccupied`).

### Mandatory QC Checks After Every Run
1. Check `entrapment_hits` and `entrapment_rate_pct` in `run_metadata.json` (target: near `0%`, `<= 1%`).
2. Check target/decoy balance (`n_decoys / n_targets`) and `q0_target_fraction` in `fdr_audit`.
3. On `.mzML` runs, inspect `ms1_envelope_available` and offset-stratified `ms1_envelope_cosine` medians (on `.mgf` runs, `ms1_envelope_available=false` is expected and `NA` is not zero).
4. Never double-count calibrated (`-calib.mzML`) and uncalibrated versions of the same injection.
5. For full CLI, schema, and parameter documentation, see [`DOCS.md`](DOCS.md) and [`examples/tutorial.md`](examples/tutorial.md).
