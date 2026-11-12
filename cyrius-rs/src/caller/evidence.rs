//! Evidence table, pure core: frozen D43 constants, FNV-1a hash thinning, per-cell
//! voter counts, z score and the judged rule. No BAM is read here.

use std::collections::{HashMap, HashSet};
use std::ops::RangeInclusive;

/// Cells as 0-based inclusive row ranges of `CYP2D6_SNP_38.txt`.
pub const CELLS: &[(&str, RangeInclusive<usize>)] = &[
    ("A", 3..=8),
    ("B", 9..=39),
    ("C", 40..=73),
    ("D43", 74..=116),
    ("A1", 3..=6),
    ("A2", 7..=8),
    ("E", 83..=96),
];

const FNV_OFFSET: u64 = 0xcbf29ce484222325;
const FNV_PRIME: u64 = 0x100000001b3;
const DEPTH_TARGET: f64 = 30.0;

/// FNV-1a, 64 bit.
pub fn fnv1a64(data: &[u8]) -> u64 {
    let mut h = FNV_OFFSET;
    for &c in data {
        h = (h ^ c as u64).wrapping_mul(FNV_PRIME);
    }
    h
}

/// A name is kept iff (fnv1a64(name) >> 32) / 2^32 < q.
pub fn keep(name: &str, q: f64) -> bool {
    ((fnv1a64(name.as_bytes()) >> 32) as f64) / 4294967296.0 < q
}

/// q = min(1, 30 / depth); Err unless depth is finite and above 0.
pub fn thinning_q(depth: f64) -> Result<f64, String> {
    if !(depth > 0.0 && depth.is_finite()) {
        return Err(format!("control depth {depth:?}: need a finite value above 0"));
    }
    Ok((DEPTH_TARGET / depth).min(1.0))
}

/// (k, n) of one cell: k = CYP2D6 voters, n = CYP2D6 + CYP2D7 voters. Thinning is
/// decided per name before the vote; a == b is dropped.
pub fn cell_votes(
    d6: &[HashSet<String>],
    d7: &[HashSet<String>],
    sites: RangeInclusive<usize>,
    q: f64,
) -> (usize, usize) {
    let mut a: HashMap<&str, usize> = HashMap::new();
    let mut b: HashMap<&str, usize> = HashMap::new();
    for i in sites {
        for s in &d6[i] {
            *a.entry(s.as_str()).or_insert(0) += 1;
        }
        for s in &d7[i] {
            *b.entry(s.as_str()).or_insert(0) += 1;
        }
    }
    let names: HashSet<&str> = a.keys().chain(b.keys()).copied().collect();
    let (mut k, mut n) = (0usize, 0usize);
    for name in names {
        if !keep(name, q) {
            continue;
        }
        let ca = a.get(name).copied().unwrap_or(0);
        let cb = b.get(name).copied().unwrap_or(0);
        if ca > cb {
            k += 1;
            n += 1;
        } else if cb > ca {
            n += 1;
        }
    }
    (k, n)
}

/// z = (2k - n) / sqrt(n); None if n == 0 (a cell without voters has no z).
pub fn z_score(k: usize, n: usize) -> Option<f64> {
    if n == 0 {
        return None;
    }
    Some((2.0 * k as f64 - n as f64) / (n as f64).sqrt())
}

/// Frozen constants of cell D43, direction 1, parsed from the embedded file.
#[derive(Debug, Clone)]
pub struct Frozen {
    pub source_sha256: String,
    pub b_ref: f64,
    pub s_star: f64,
    pub cut: f64,
    pub n_gb_min: usize,
    pub n_gb_max: usize,
    pub voter_share_min: f64,
    pub depth_target: f64,
}

pub fn frozen() -> Frozen {
    const FILE: &str = "evidence_frozen_d43.json";
    let v: serde_json::Value = serde_json::from_str(crate::data::EVIDENCE_FROZEN_D43)
        .unwrap_or_else(|e| panic!("{FILE}: bad JSON: {e}"));
    // Floats are stored as strings and parsed with std (correctly rounded), so no
    // crate-wide serde_json feature is needed for bit-exact values.
    let f = |k: &str| {
        v[k].as_str()
            .unwrap_or_else(|| panic!("{FILE}: {k} must be a string"))
            .parse::<f64>()
            .unwrap_or_else(|e| panic!("{FILE}: bad float {k}: {e}"))
    };
    let u = |k: &str| {
        v[k].as_u64()
            .unwrap_or_else(|| panic!("{FILE}: missing integer {k}")) as usize
    };
    Frozen {
        source_sha256: v["source_sha256"]
            .as_str()
            .unwrap_or_else(|| panic!("{FILE}: missing source_sha256"))
            .to_string(),
        b_ref: f("b_ref"),
        s_star: f("s_star"),
        cut: f("cut"),
        n_gb_min: u("n_gb_min"),
        n_gb_max: u("n_gb_max"),
        voter_share_min: f("voter_share_min"),
        depth_target: f("depth_target"),
    }
}

/// (z', does_not_fit) with z' = (z - b_ref) / s_star and does_not_fit = |z'| > cut.
/// Returns None for n == 0 (no z).
pub fn judged_rule(k: usize, n: usize, f: &Frozen) -> Option<(f64, bool)> {
    let z = z_score(k, n)?;
    let zp = (z - f.b_ref) / f.s_star;
    Some((zp, zp.abs() > f.cut))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn set(v: &[&str]) -> HashSet<String> {
        v.iter().map(|s| s.to_string()).collect()
    }

    #[test]
    fn fnv_known_values() {
        assert_eq!(fnv1a64(b""), 0xcbf29ce484222325);
        assert_eq!(fnv1a64(b"a"), 0xaf63dc4c8601ec8c);
        assert_eq!(fnv1a64(b"foobar"), 0x85944171f73967e8);
    }

    #[test]
    fn keep_q1_keeps_all() {
        for i in 0..1000 {
            assert!(keep(&format!("read{i}"), 1.0));
        }
    }

    #[test]
    fn keep_monotone() {
        for i in 0..2000 {
            let n = format!("m{i}");
            if keep(&n, 0.5) {
                assert!(keep(&n, 0.73));
            }
        }
    }

    #[test]
    fn keep_uses_high_32_bits() {
        let half = 0.5 * 4294967296.0;
        let name = (0..100000)
            .map(|i| format!("n{i}"))
            .find(|n| {
                let h = fnv1a64(n.as_bytes());
                (h >> 32) as f64 >= half && ((h & 0xffff_ffff) as f64) < half
            })
            .expect("a name with high bits >= half and low bits < half");
        assert!(!keep(&name, 0.5));
    }

    #[test]
    fn thinning() {
        assert_eq!(thinning_q(60.0).unwrap(), 0.5);
        assert_eq!(thinning_q(20.0).unwrap(), 1.0);
        assert!(thinning_q(0.0).is_err());
        assert!(thinning_q(f64::NAN).is_err());
        assert!(thinning_q(f64::INFINITY).is_err());
        assert!(thinning_q(-5.0).is_err());
    }

    #[test]
    fn cell_votes_hand_table() {
        let mut d6 = vec![HashSet::new(); 9];
        let mut d7 = vec![HashSet::new(); 9];
        d6[3] = set(&["x", "y"]);
        d6[4] = set(&["x"]);
        d7[5] = set(&["x", "y", "z"]);
        d7[6] = set(&["z"]);
        // x: a=2,b=1 D6 voter; y: 1,1 dropped; z: 0,2 D7 voter
        assert_eq!(cell_votes(&d6, &d7, 3..=8, 1.0), (1, 2));
    }

    #[test]
    fn cells_ranges() {
        let got: Vec<(&str, usize, usize, usize)> = CELLS
            .iter()
            .map(|(n, r)| (*n, *r.start(), *r.end(), r.clone().count()))
            .collect();
        assert_eq!(
            got,
            vec![
                ("A", 3, 8, 6),
                ("B", 9, 39, 31),
                ("C", 40, 73, 34),
                ("D43", 74, 116, 43),
                ("A1", 3, 6, 4),
                ("A2", 7, 8, 2),
                ("E", 83, 96, 14),
            ]
        );
    }

    #[test]
    fn frozen_values() {
        let f = frozen();
        assert_eq!(
            f.source_sha256,
            "094e5e4d1217afbbe7ef323a4a3404aed10f452170425c2116ac909b166e889a"
        );
        assert_eq!(f.b_ref.to_bits(), 0.24845199749997662f64.to_bits());
        assert_eq!(f.s_star.to_bits(), 1.0f64.to_bits());
        assert_eq!(f.cut.to_bits(), 3.3306364207858916f64.to_bits());
        assert_eq!((f.n_gb_min, f.n_gb_max), (323, 438));
        assert_eq!(f.voter_share_min.to_bits(), 0.88f64.to_bits());
        assert_eq!(f.depth_target.to_bits(), 30.0f64.to_bits());
    }

    #[test]
    fn z_none_for_zero_n() {
        assert!(z_score(0, 0).is_none());
        assert!(judged_rule(0, 0, &frozen()).is_none());
    }

    #[test]
    fn judged_centre() {
        let (zp, bad) = judged_rule(200, 400, &frozen()).unwrap();
        assert_eq!(zp, -0.24845199749997662);
        assert!(!bad);
    }

    #[test]
    fn judged_at_cut() {
        let f = frozen();
        // smallest |z'| - cut > 0 over a grid of (k, n)
        let mut best: Option<(f64, usize, usize)> = None;
        let mut below: Option<(f64, usize, usize)> = None;
        for n in 400..=2000usize {
            for k in 0..=n {
                let (zp, bad) = judged_rule(k, n, &f).unwrap();
                let d = zp.abs() - f.cut;
                if bad && best.map_or(true, |b| d < b.0) {
                    best = Some((d, k, n));
                }
                if !bad && below.map_or(true, |b| -d < b.0) && d < 0.0 {
                    below = Some((-d, k, n));
                }
            }
        }
        let (d, k, n) = best.unwrap();
        assert!(d > 0.0 && d < 1e-3, "margin above cut {d}");
        assert!(judged_rule(k, n, &f).unwrap().1);
        let (d2, k2, n2) = below.unwrap();
        assert!(d2 > 0.0 && d2 < 1e-3, "margin below cut {d2}");
        assert!(!judged_rule(k2, n2, &f).unwrap().1);
    }
}
