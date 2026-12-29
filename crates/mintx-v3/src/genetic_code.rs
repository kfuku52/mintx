//! NCBI translation tables shared by representative ORFs and six-frame sketches.
//! Data: https://ftp.ncbi.nlm.nih.gov/entrez/misc/data/gc.prt version 4.6.
//! Rows are ncbieaa (internal translation) and sncbieaa (start/stop signals).
//! Keep them separate: tables 27, 28 and 31 have dual-use codons.

pub(crate) struct Table {
    pub amino: &'static [u8; 64],
    pub signals: &'static [u8; 64],
}

macro_rules! genetic_codes {
    ($($(#[$attr:meta])* $name:ident = $id:literal, $amino:literal, $signals:literal;)*) => {
        /// A current NCBI transl_table ID. Numbers are sparse.
        #[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
        #[repr(u8)]
        pub enum GeneticCode {
            $($(#[$attr])* $name = $id,)*
        }

        impl std::str::FromStr for GeneticCode {
            type Err = &'static str;

            fn from_str(s: &str) -> Result<Self, Self::Err> {
                match s {
                    $(stringify!($id) => Ok(Self::$name),)*
                    _ => Err("expected an NCBI genetic code ID (1-6, 9-16 or 21-33)"),
                }
            }
        }

        impl GeneticCode {
            pub(crate) fn table(self) -> &'static Table {
                match self {
                    $(Self::$name => &Table { amino: $amino, signals: $signals },)*
                }
            }
        }
    };
}

genetic_codes! {
    #[default]
    Standard = 1,
        b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"---M------**--*----M---------------M----------------------------";
    VertebrateMitochondrial = 2,
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSS**VVVVAAAADDEEGGGG",
        b"----------**--------------------MMMM----------**---M------------";
    YeastMitochondrial = 3,
        b"FFLLSSSSYY**CCWWTTTTPPPPHHQQRRRRIIMMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"----------**----------------------MM---------------M------------";
    MoldMitochondrial = 4,
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"--MM------**-------M------------MMMM---------------M------------";
    InvertebrateMitochondrial = 5,
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG",
        b"---M------**--------------------MMMM---------------M------------";
    Ciliate = 6,
        b"FFLLSSSSYYQQCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"--------------*--------------------M----------------------------";
    EchinodermMitochondrial = 9,
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        b"----------**-----------------------M---------------M------------";
    Euplotid = 10,
        b"FFLLSSSSYY**CCCWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"----------**-----------------------M----------------------------";
    Bacterial = 11,
        b"FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"---M------**--*----M------------MMMM---------------M------------";
    AlternativeYeast = 12,
        b"FFLLSSSSYY**CC*WLLLSPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"----------**--*----M---------------M----------------------------";
    AscidianMitochondrial = 13,
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSGGVVVVAAAADDEEGGGG",
        b"---M------**----------------------MM---------------M------------";
    AlternativeFlatwormMitochondrial = 14,
        b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        b"-----------*-----------------------M----------------------------";
    Blepharisma = 15,
        b"FFLLSSSSYY*QCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"----------*---*--------------------M----------------------------";
    ChlorophyceanMitochondrial = 16,
        b"FFLLSSSSYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"----------*---*--------------------M----------------------------";
    TrematodeMitochondrial = 21,
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNNKSSSSVVVVAAAADDEEGGGG",
        b"----------**-----------------------M---------------M------------";
    ScenedesmusMitochondrial = 22,
        b"FFLLSS*SYY*LCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"------*---*---*--------------------M----------------------------";
    ThraustochytriumMitochondrial = 23,
        b"FF*LSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"--*-------**--*-----------------M--M---------------M------------";
    RhabdopleuridaeMitochondrial = 24,
        b"FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
        b"---M------**-------M---------------M---------------M------------";
    Sr1 = 25,
        b"FFLLSSSSYY**CCGWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"---M------**-----------------------M---------------M------------";
    Pachysolen = 26,
        b"FFLLSSSSYY**CC*WLLLAPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"----------**--*----M---------------M----------------------------";
    Karyorelict = 27,
        b"FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"--------------*--------------------M----------------------------";
    Condylostoma = 28,
        b"FFLLSSSSYYQQCCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"----------**--*--------------------M----------------------------";
    Mesodinium = 29,
        b"FFLLSSSSYYYYCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"--------------*--------------------M----------------------------";
    Peritrich = 30,
        b"FFLLSSSSYYEECC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"--------------*--------------------M----------------------------";
    Blastocrithidia = 31,
        b"FFLLSSSSYYEECCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"----------**-----------------------M----------------------------";
    BalanophoraceaePlastid = 32,
        b"FFLLSSSSYY*WCC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG",
        b"---M------*---*----M------------MMMM---------------M------------";
    CephalodiscidaeMitochondrial = 33,
        b"FFLLSSSSYYY*CCWWLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSSKVVVVAAAADDEEGGGG",
        b"---M-------*-------M---------------M---------------M------------";
}

impl GeneticCode {
    pub fn number(self) -> u8 {
        self as u8
    }

    /// Whether the selected translation table marks this triplet as a start.
    pub fn is_start(self, codon: &[u8]) -> bool {
        index(codon).is_some_and(|i| self.table().signals[i] == b'M')
    }

    /// Translate one internal codon. Ambiguous or incomplete codons return None.
    /// A definite stop returns '*'. A dual-use codon returns its amino acid.
    pub fn translate(self, codon: &[u8]) -> Option<u8> {
        Some(self.table().amino[index(codon)?])
    }
}

/// NCBI lists triplets in TCAG order, with the third base changing fastest.
#[inline]
pub(crate) fn index(codon: &[u8]) -> Option<usize> {
    // A value outside the two-bit alphabet sets a bit above the six
    // index bits in any of the three positions. Check ambiguity once.
    const DIGIT: [u8; 256] = {
        let mut table = [u8::MAX; 256];
        let mut i = 0;
        while i < 256 {
            table[i] = match i as u8 {
                b'T' | b't' | b'U' | b'u' => 0,
                b'C' | b'c' => 1,
                b'A' | b'a' => 2,
                b'G' | b'g' => 3,
                _ => u8::MAX,
            };
            i += 1;
        }
        table
    };
    let &[a, b, c] = codon else { return None };
    let digit = |base: u8| usize::from(DIGIT[base as usize]);
    let idx = (digit(a) << 4) | (digit(b) << 2) | digit(c);
    (idx < 64).then_some(idx)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn all_and_only_assigned_ncbi_numbers_round_trip() {
        for id in 0..=u8::MAX {
            let code = id.to_string().parse::<GeneticCode>();
            if matches!(id, 1..=6 | 9..=16 | 21..=33) {
                assert_eq!(code.unwrap().number(), id);
            } else {
                assert!(code.is_err());
            }
        }
        for invalid in ["", "-1", "01", "11a", " 6", "256", "2.0"] {
            assert!(invalid.parse::<GeneticCode>().is_err());
        }
    }

    #[test]
    fn triplets_use_tcag_order_and_allow_rna() {
        for pos in 0..3 {
            for raw in 0..=u8::MAX {
                let mut codon = *b"TCG";
                codon[pos] = raw;
                assert_eq!(index(&codon).is_some(), b"TCAGUtcagu".contains(&raw));
            }
        }
        let mut expected = 0;
        for &a in b"TCAG" {
            for &b in b"TCAG" {
                for &c in b"TCAG" {
                    assert_eq!(index(&[a, b, c]), Some(expected));
                    expected += 1;
                }
            }
        }
        assert_eq!(GeneticCode::Standard.translate(b"aug"), Some(b'M'));
        assert_eq!(GeneticCode::Standard.translate(b"UGA"), Some(b'*'));
        for bad in [b"".as_slice(), b"AA", b"ATGT", b"NGA", b"A-X"] {
            assert_eq!(GeneticCode::Standard.translate(bad), None);
        }
    }

    #[test]
    fn reassigned_internal_codons_and_dual_stops_are_independent() {
        for (id, codon, amino, stop) in [
            ("2", b"AGA", b'*', true),
            ("3", b"CTG", b'T', false),
            ("6", b"TAG", b'Q', false),
            ("12", b"CTG", b'S', false),
            ("22", b"TCA", b'*', true),
            ("23", b"TTA", b'*', true),
            ("25", b"TGA", b'G', false),
            ("26", b"CTG", b'A', false),
            ("27", b"TGA", b'W', true),
            ("28", b"TAG", b'Q', true),
            ("31", b"TAA", b'E', true),
            ("31", b"TGA", b'W', false),
            ("32", b"TAG", b'W', false),
            ("33", b"TAA", b'Y', false),
        ] {
            let code = id.parse::<GeneticCode>().unwrap();
            assert_eq!(code.translate(codon), Some(amino));
            assert_eq!(code.table().signals[index(codon).unwrap()] == b'*', stop);
        }
    }
}
