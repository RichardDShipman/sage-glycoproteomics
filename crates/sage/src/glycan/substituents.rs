//! Table-driven residue and substituent registry for glycan compositions.
//!
//! A single table feeds the composition parser, the canonical formatter, and mass
//! bookkeeping, so a residue that exists in [`GlycanComposition`] cannot be accepted by the
//! formatter but rejected by the parser (the `Pho`/`Sulf` round-trip defect in v0.1.11).
//! Unknown tokens are hard errors naming the token and its byte position; nothing is dropped.

use std::fmt;

use super::{
    DHEX_MASS, GlycanComposition, HEX_MASS, HEXNAC_MASS, NEUAC_MASS, NEUGC_MASS, PHO_MASS,
    SULF_MASS, XYL_MASS,
};

/// Residues and substituents representable in a [`GlycanComposition`].
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum Residue {
    Hex,
    HexNAc,
    Dhex,
    NeuAc,
    NeuGc,
    Xyl,
    Pho,
    Sulf,
}

/// One registry row: canonical token, accepted aliases, concise letter, and monoisotopic mass.
#[derive(Debug)]
pub struct ResidueSpec {
    pub residue: Residue,
    /// Canonical token used by the formatter, e.g. `Pho`.
    pub token: &'static str,
    /// Additional tokens accepted by the verbose parser.
    pub aliases: &'static [&'static str],
    /// Single-letter code for the concise form (`N4H5F1S1`); `None` when verbose-only.
    pub concise: Option<char>,
    pub mass: f64,
}

/// Registry in canonical output order. `Sulf` has no concise letter because `S` is `NeuAc`.
pub const REGISTRY: [ResidueSpec; 8] = [
    ResidueSpec { residue: Residue::Hex, token: "Hex", aliases: &["H"], concise: Some('H'), mass: HEX_MASS },
    ResidueSpec { residue: Residue::HexNAc, token: "HexNAc", aliases: &["N"], concise: Some('N'), mass: HEXNAC_MASS },
    ResidueSpec { residue: Residue::Dhex, token: "Fuc", aliases: &["dHex", "F"], concise: Some('F'), mass: DHEX_MASS },
    ResidueSpec { residue: Residue::NeuAc, token: "NeuAc", aliases: &["Neu5Ac", "S", "A"], concise: Some('S'), mass: NEUAC_MASS },
    ResidueSpec { residue: Residue::NeuGc, token: "NeuGc", aliases: &["G"], concise: Some('G'), mass: NEUGC_MASS },
    ResidueSpec { residue: Residue::Xyl, token: "Xyl", aliases: &["X", "Pent"], concise: Some('X'), mass: XYL_MASS },
    ResidueSpec { residue: Residue::Pho, token: "Pho", aliases: &["Ph", "P"], concise: Some('P'), mass: PHO_MASS },
    ResidueSpec { residue: Residue::Sulf, token: "Sulf", aliases: &[], concise: None, mass: SULF_MASS },
];

impl Residue {
    /// Count of this residue in `comp`.
    pub fn get(self, comp: &GlycanComposition) -> u8 {
        match self {
            Residue::Hex => comp.hex,
            Residue::HexNAc => comp.hexnac,
            Residue::Dhex => comp.dhex,
            Residue::NeuAc => comp.neuac,
            Residue::NeuGc => comp.neugc,
            Residue::Xyl => comp.xyl,
            Residue::Pho => comp.pho,
            Residue::Sulf => comp.sulf,
        }
    }

    /// Set the count of this residue in `comp`.
    pub fn set(self, comp: &mut GlycanComposition, count: u8) {
        match self {
            Residue::Hex => comp.hex = count,
            Residue::HexNAc => comp.hexnac = count,
            Residue::Dhex => comp.dhex = count,
            Residue::NeuAc => comp.neuac = count,
            Residue::NeuGc => comp.neugc = count,
            Residue::Xyl => comp.xyl = count,
            Residue::Pho => comp.pho = count,
            Residue::Sulf => comp.sulf = count,
        }
    }
}

/// Look up a verbose token or alias (case-sensitive).
pub fn lookup_verbose(name: &str) -> Option<&'static ResidueSpec> {
    REGISTRY
        .iter()
        .find(|s| s.token == name || s.aliases.contains(&name))
}

/// Look up a concise single-letter code.
pub fn lookup_concise(c: char) -> Option<&'static ResidueSpec> {
    let mut buf = [0u8; 4];
    let one = c.encode_utf8(&mut buf);
    REGISTRY
        .iter()
        .find(|s| s.concise == Some(c) || s.aliases.contains(&&*one))
}

/// Why a composition string could not be parsed.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CompositionParseError {
    /// Token is not in the registry; `position` is a byte offset into the input.
    UnknownToken { token: String, position: usize },
    /// Count is missing, non-numeric, or exceeds `u8`.
    BadCount { token: String, position: usize },
    /// Unexpected character (including an unterminated parenthesis).
    Malformed { position: usize },
    /// Composition has neither `Hex` nor `HexNAc`.
    NoCore,
    Empty,
}

impl fmt::Display for CompositionParseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::UnknownToken { token, position } => {
                write!(f, "unknown monosaccharide/substituent token '{token}' at byte {position}")
            }
            Self::BadCount { token, position } => {
                write!(f, "invalid count for '{token}' at byte {position}")
            }
            Self::Malformed { position } => write!(f, "malformed composition at byte {position}"),
            Self::NoCore => write!(f, "composition has no Hex or HexNAc"),
            Self::Empty => write!(f, "empty composition"),
        }
    }
}

impl std::error::Error for CompositionParseError {}

/// Parse verbose (`Hex(5)HexNAc(2)Pho(1)`) or concise (`N4H5F1S1`) composition text.
pub fn parse_composition(input: &str) -> Result<GlycanComposition, CompositionParseError> {
    let s = input.trim();
    if s.is_empty() {
        return Err(CompositionParseError::Empty);
    }
    let mut comp = GlycanComposition::default();
    if s.contains('(') {
        parse_verbose(s, &mut comp)?;
    } else {
        parse_concise(s, &mut comp)?;
    }
    if comp.hex == 0 && comp.hexnac == 0 {
        return Err(CompositionParseError::NoCore);
    }
    Ok(comp)
}

fn parse_verbose(s: &str, comp: &mut GlycanComposition) -> Result<(), CompositionParseError> {
    let bytes = s.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        let c = bytes[i];
        if c == b',' || c.is_ascii_whitespace() {
            i += 1;
            continue;
        }
        let name_start = i;
        while i < bytes.len() && bytes[i].is_ascii_alphanumeric() {
            i += 1;
        }
        if i == name_start || i >= bytes.len() || bytes[i] != b'(' {
            return Err(CompositionParseError::Malformed { position: i.min(bytes.len()) });
        }
        let name = &s[name_start..i];
        let spec = lookup_verbose(name).ok_or_else(|| CompositionParseError::UnknownToken {
            token: name.to_string(),
            position: name_start,
        })?;
        i += 1;
        let num_start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        let count = s[num_start..i].parse::<u8>().ok();
        if i >= bytes.len() || bytes[i] != b')' {
            return Err(CompositionParseError::Malformed { position: i.min(bytes.len()) });
        }
        let count = count.ok_or_else(|| CompositionParseError::BadCount {
            token: name.to_string(),
            position: name_start,
        })?;
        i += 1;
        spec.residue.set(comp, count);
    }
    Ok(())
}

fn parse_concise(s: &str, comp: &mut GlycanComposition) -> Result<(), CompositionParseError> {
    let bytes = s.as_bytes();
    let mut i = 0;
    while i < bytes.len() {
        let letter_pos = i;
        let ch = s[i..].chars().next().unwrap_or('\0');
        if !ch.is_ascii_alphabetic() {
            return Err(CompositionParseError::Malformed { position: i });
        }
        let spec = lookup_concise(ch).ok_or_else(|| CompositionParseError::UnknownToken {
            token: ch.to_string(),
            position: letter_pos,
        })?;
        i += 1;
        let num_start = i;
        while i < bytes.len() && bytes[i].is_ascii_digit() {
            i += 1;
        }
        let count = if i == num_start {
            1
        } else {
            s[num_start..i].parse::<u8>().map_err(|_| CompositionParseError::BadCount {
                token: ch.to_string(),
                position: letter_pos,
            })?
        };
        spec.residue.set(comp, count);
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn full() -> GlycanComposition {
        GlycanComposition {
            hex: 7,
            hexnac: 2,
            dhex: 1,
            neuac: 2,
            neugc: 1,
            xyl: 1,
            pho: 2,
            sulf: 1,
        }
    }

    #[test]
    fn pho_and_sulf_parse() {
        let c = parse_composition("Hex(7)HexNAc(2)Pho(2)").unwrap();
        assert_eq!((c.hex, c.hexnac, c.pho, c.sulf), (7, 2, 2, 0));
        let s = parse_composition("Hex(5)HexNAc(4)Sulf(1)").unwrap();
        assert_eq!(s.sulf, 1);
    }

    #[test]
    fn ph_alias_parses_to_canonical_pho() {
        let c = parse_composition("Hex(7)HexNAc(2)Ph(2)").unwrap();
        assert_eq!(c.pho, 2);
        assert!(c.to_verbose_string().contains("Pho(2)"));
        assert!(!c.to_verbose_string().contains("Ph("));
    }

    #[test]
    fn concise_pho_parses_and_sulf_is_verbose_only() {
        let c = parse_composition("N2H7P2").unwrap();
        assert_eq!((c.hexnac, c.hex, c.pho), (2, 7, 2));
        assert!(matches!(
            parse_composition("N2H5Q1"),
            Err(CompositionParseError::UnknownToken { .. })
        ));
    }

    #[test]
    fn unknown_tokens_are_hard_errors_naming_token() {
        let e = parse_composition("Hex(3)HexNAc(2)Bor(1)").unwrap_err();
        assert_eq!(
            e,
            CompositionParseError::UnknownToken { token: "Bor".into(), position: 15 }
        );
        assert!(e.to_string().contains("Bor"));
        // Concise unknown letters must no longer be silently dropped.
        assert!(matches!(
            parse_composition("N4H5Z1"),
            Err(CompositionParseError::UnknownToken { .. })
        ));
    }

    #[test]
    fn malformed_and_bad_counts_error() {
        assert!(matches!(parse_composition("Hex(x)"), Err(CompositionParseError::Malformed { .. })));
        assert!(matches!(parse_composition("Hex()"), Err(CompositionParseError::BadCount { .. })));
        assert!(matches!(parse_composition("Hex(5"), Err(CompositionParseError::Malformed { .. })));
        assert!(matches!(parse_composition("Hex(300)"), Err(CompositionParseError::BadCount { .. })));
        assert!(matches!(parse_composition(""), Err(CompositionParseError::Empty)));
        assert!(matches!(parse_composition("Pho(1)"), Err(CompositionParseError::NoCore)));
    }

    #[test]
    fn verbose_round_trip_every_residue() {
        let c = full();
        assert_eq!(parse_composition(&c.to_verbose_string()).unwrap(), c);
    }

    #[test]
    fn round_trip_property_over_grid() {
        for hex in 0..=3u8 {
            for hexnac in 1..=2u8 {
                for pho in 0..=2u8 {
                    for sulf in 0..=2u8 {
                        for neugc in 0..=1u8 {
                            let c = GlycanComposition {
                                hex,
                                hexnac,
                                dhex: hex % 2,
                                neuac: pho,
                                neugc,
                                xyl: sulf % 2,
                                pho,
                                sulf,
                            };
                            assert_eq!(parse_composition(&c.to_verbose_string()).unwrap(), c);
                        }
                    }
                }
            }
        }
    }

    #[test]
    fn registry_masses_match_composition_mass() {
        let c = full();
        let from_registry: f64 = REGISTRY
            .iter()
            .map(|s| s.residue.get(&c) as f64 * s.mass)
            .sum();
        assert!((from_registry - c.monoisotopic_mass()).abs() < 1e-9);
    }

    #[test]
    fn pho_mass_and_man7pp_mass_pinned() {
        assert!((PHO_MASS - 79.966331).abs() < 1e-9);
        let man7pp = parse_composition("Hex(7)HexNAc(2)Pho(2)").unwrap();
        let expected = 7.0 * HEX_MASS + 2.0 * HEXNAC_MASS + 2.0 * 79.966331;
        assert!((man7pp.monoisotopic_mass() - expected).abs() < 1e-9);
    }

    #[test]
    fn registry_tokens_and_aliases_are_unambiguous() {
        let mut seen = std::collections::HashSet::new();
        for s in REGISTRY.iter() {
            assert!(seen.insert(s.token), "duplicate token {}", s.token);
            for a in s.aliases {
                assert!(seen.insert(*a), "duplicate alias {a}");
            }
        }
    }

    #[test]
    fn serde_defaults_accept_composition_without_pho_sulf() {
        let c: GlycanComposition =
            serde_json::from_str(r#"{"hex":5,"hexnac":2,"dhex":0,"neuac":0,"neugc":0}"#).unwrap();
        assert_eq!((c.pho, c.sulf, c.xyl), (0, 0, 0));
    }
}
