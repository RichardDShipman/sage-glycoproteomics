//! Atomic batch checkpoint/resume support for slow electron/CID glycopeptide searches (`T12`).
//!
//! Persists partial file completion and denominator counts after every batch chunk so interrupted
//! runs retain their partial denominators and can resume completed files cleanly with `--resume`.

use std::time::{SystemTime, UNIX_EPOCH};

use sage_cloudpath::Url;
use serde::{Deserialize, Serialize};

pub const CHECKPOINT_FILENAME: &str = "glyco_checkpoint.json";

/// Persistent batch progress checkpoint stored in the run output directory.
#[derive(Clone, Debug, Default, PartialEq, Eq, Serialize, Deserialize)]
pub struct GlycoCheckpoint {
    pub schema: String,
    pub completed_files: Vec<String>,
    pub partial_total_ms2: usize,
    pub partial_oxonium_positive: usize,
    pub partial_psms: usize,
    pub last_updated_unix_s: u64,
}

impl GlycoCheckpoint {
    pub fn new(
        completed_files: Vec<String>,
        partial_total_ms2: usize,
        partial_oxonium_positive: usize,
        partial_psms: usize,
    ) -> Self {
        let now = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .map(|d| d.as_secs())
            .unwrap_or(0);
        Self {
            schema: "sage_glycoproteomics.checkpoint.v1".to_string(),
            completed_files,
            partial_total_ms2,
            partial_oxonium_positive,
            partial_psms,
            last_updated_unix_s: now,
        }
    }
}

/// Atomically persist `glyco_checkpoint.json` (temp write + rename for local `file://` URLs).
pub fn save_checkpoint(output_directory: &Url, ckpt: &GlycoCheckpoint) -> anyhow::Result<Url> {
    let url = output_directory.join(CHECKPOINT_FILENAME)?;
    let bytes = serde_json::to_vec_pretty(ckpt)?;
    if url.scheme() == "file" {
        let target = url
            .to_file_path()
            .map_err(|_| anyhow::anyhow!("Invalid local path for {CHECKPOINT_FILENAME}"))?;
        let tmp = target.with_extension("json.tmp");
        std::fs::write(&tmp, &bytes)?;
        std::fs::rename(&tmp, &target)?;
    } else {
        sage_cloudpath::write_bytes_sync(&url, bytes)?;
    }
    Ok(url)
}

/// Load an existing `glyco_checkpoint.json` if present.
pub fn load_checkpoint(output_directory: &Url) -> anyhow::Result<Option<GlycoCheckpoint>> {
    let url = output_directory.join(CHECKPOINT_FILENAME)?;
    if url.scheme() == "file" {
        let target = url
            .to_file_path()
            .map_err(|_| anyhow::anyhow!("Invalid local path for {CHECKPOINT_FILENAME}"))?;
        if !target.exists() {
            return Ok(None);
        }
        let bytes = std::fs::read(&target)?;
        let ckpt: GlycoCheckpoint = serde_json::from_slice(&bytes)?;
        return Ok(Some(ckpt));
    }
    Ok(None)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn test_checkpoint_round_trip_preserves_partial_denominators() {
        let dir = std::env::temp_dir().join(format!(
            "sage_t12_ckpt_{}",
            std::process::id()
        ));
        let _ = std::fs::create_dir_all(&dir);
        let url = Url::from_directory_path(&dir).unwrap();

        assert!(load_checkpoint(&url).unwrap().is_none());

        let ckpt = GlycoCheckpoint::new(
            vec!["file_a.mgf".to_string()],
            12_923,
            10_847,
            42,
        );
        save_checkpoint(&url, &ckpt).unwrap();

        let loaded = load_checkpoint(&url).unwrap().expect("checkpoint must exist");
        assert_eq!(loaded.schema, "sage_glycoproteomics.checkpoint.v1");
        assert_eq!(loaded.completed_files, vec!["file_a.mgf"]);
        assert_eq!(loaded.partial_total_ms2, 12_923);
        assert_eq!(loaded.partial_oxonium_positive, 10_847);
        assert_eq!(loaded.partial_psms, 42);

        let _ = std::fs::remove_dir_all(&dir);
    }
}
