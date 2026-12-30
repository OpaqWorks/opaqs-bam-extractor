//! Paths, genome constants and samtools process helpers.
//!
//! No path of the build machine is compiled into the program. Every default comes, in this
//! order, from
//!  1. an environment variable (`BAMX_BAM`, `BAMX_REF`, ...; the Python edition reads the
//!     same names);
//!  2. `OpaqsBamExtractor.defaults.json`, looked for in the program's folder and the three
//!     folders above it, and in an `OpaqsBamExtractor` folder inside each of them. Keep that
//!     file OUTSIDE the folder that is handed to others;
//!  3. nothing: the field starts empty and the command says what is missing.
use anyhow::{Result, bail};
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};
use std::sync::OnceLock;

pub const VERSION: &str = env!("CARGO_PKG_VERSION");
pub const DEFAULTS_FILE: &str = "OpaqsBamExtractor.defaults.json";
const PRODUCT_DIR: &str = "OpaqsBamExtractor";

type Defaults = serde_json::Map<String, serde_json::Value>;

/// The program's folder, then up to three folders above it.
fn program_dirs() -> Vec<PathBuf> {
    std::env::current_exe().map_or_else(
        |_| Vec::new(),
        |exe| {
            exe.ancestors()
                .skip(1)
                .take(4)
                .map(Path::to_path_buf)
                .collect()
        },
    )
}

/// A defaults file's content; `None` unless it is a JSON object (a UTF-8 BOM is accepted).
fn parse_defaults(bytes: &[u8]) -> Option<Defaults> {
    let bytes = bytes.strip_prefix(&[0xEF, 0xBB, 0xBF]).unwrap_or(bytes);
    match serde_json::from_slice(bytes) {
        Ok(serde_json::Value::Object(m)) => Some(m),
        _ => None,
    }
}

/// The nearest usable defaults file: in each folder the file itself, then the one inside its
/// `OpaqsBamExtractor` folder. Empty when there is none.
fn find_defaults(dirs: &[PathBuf]) -> Defaults {
    dirs.iter()
        .flat_map(|d| {
            [
                d.join(DEFAULTS_FILE),
                d.join(PRODUCT_DIR).join(DEFAULTS_FILE),
            ]
        })
        .find_map(|p| std::fs::read(p).ok().and_then(|b| parse_defaults(&b)))
        .unwrap_or_default()
}

fn file_defaults() -> &'static Defaults {
    static CELL: OnceLock<Defaults> = OnceLock::new();
    CELL.get_or_init(|| find_defaults(&program_dirs()))
}

/// The environment value first (blank counts as unset), then the defaults file, then empty.
fn pick(env_value: Option<String>, file: &Defaults, key: &str) -> String {
    env_value
        .filter(|v| !v.trim().is_empty())
        .or_else(|| {
            file.get(key)
                .and_then(serde_json::Value::as_str)
                .map(str::to_owned)
        })
        .unwrap_or_default()
}

fn setting(env: &str, key: &str) -> String {
    pick(std::env::var(env).ok(), file_defaults(), key)
}

pub fn bam_default() -> String {
    setting("BAMX_BAM", "bam")
}
pub fn ref_default() -> String {
    setting("BAMX_REF", "reference")
}
/// The default sites template (a 23andMe-format list).
pub fn ck_default() -> String {
    setting("BAMX_TEMPLATE", "template")
}
pub fn dbsnp_default() -> String {
    setting("BAMX_DBSNP", "dbsnp")
}
/// DRAGEN SNV VCF used by `doublecheck`.
pub fn dragen_default() -> String {
    setting("BAMX_DRAGEN", "dragen")
}
pub fn father_default() -> String {
    setting("BAMX_FATHER", "father")
}
pub fn mother_default() -> String {
    setting("BAMX_MOTHER", "mother")
}

/// An argument, else its default; when both are empty, an error naming every way to supply it.
pub fn need(arg: Option<String>, default: String, flag: &str, env: &str) -> Result<String> {
    let given = arg.filter(|v| !v.trim().is_empty());
    match given.or_else(|| Some(default).filter(|v| !v.trim().is_empty())) {
        Some(v) => Ok(v),
        None => bail!(
            "{flag} is missing: pass it, set {env}, or put it in {DEFAULTS_FILE} \
             (in the program's folder or a folder above it)"
        ),
    }
}

/// `tools\samtools\<exe>.exe` in the first of `dirs` that has it.
fn find_tool(dirs: &[PathBuf], exe: &str) -> Option<String> {
    dirs.iter()
        .map(|d| d.join("tools").join("samtools").join(format!("{exe}.exe")))
        .find(|p| p.exists())
        .map(|p| p.to_string_lossy().into_owned())
}

/// The setting, then a `tools\samtools` folder beside or above the program, then the bare name
/// (looked up on PATH).
fn tool(env: &str, exe: &str) -> String {
    let set = setting(env, exe);
    if !set.is_empty() {
        return set;
    }
    find_tool(&program_dirs(), exe).unwrap_or_else(|| exe.into())
}
pub fn samtools_default() -> String {
    tool("BAMX_SAMTOOLS", "samtools")
}
pub fn bcftools_default() -> String {
    tool("BAMX_BCFTOOLS", "bcftools")
}

pub const CHROMS: [(&str, u64); 25] = [
    ("1", 249_250_621),
    ("2", 243_199_373),
    ("3", 198_022_430),
    ("4", 191_154_276),
    ("5", 180_915_260),
    ("6", 171_115_067),
    ("7", 159_138_663),
    ("8", 146_364_022),
    ("9", 141_213_431),
    ("10", 135_534_747),
    ("11", 135_006_516),
    ("12", 133_851_895),
    ("13", 115_169_878),
    ("14", 107_349_540),
    ("15", 102_531_392),
    ("16", 90_354_753),
    ("17", 81_195_210),
    ("18", 78_077_248),
    ("19", 59_128_983),
    ("20", 63_025_520),
    ("21", 48_129_895),
    ("22", 51_304_566),
    ("X", 155_270_560),
    ("Y", 59_373_566),
    ("MT", 16_569),
];
/// The pseudoautosomal regions of X on GRCh37 (GRC, GRCh37.p13).
pub const PAR_X: [(u64, u64); 2] = [(60_001, 2_699_520), (154_931_044, 155_260_560)];

/// The lengths of 1..22, X, Y, MT on GRCh38 (hg38), in the order of [`CHROMS`].
pub const GRCH38_LENS: [u64; 25] = [
    248_956_422,
    242_193_529,
    198_295_559,
    190_214_555,
    181_538_259,
    170_805_979,
    159_345_973,
    145_138_636,
    138_394_717,
    133_797_422,
    135_086_622,
    133_275_309,
    114_364_328,
    107_043_718,
    101_991_189,
    90_338_345,
    83_257_441,
    80_373_285,
    58_617_616,
    64_444_167,
    46_709_983,
    50_818_468,
    156_040_895,
    57_227_415,
    16_569,
];
/// The pseudoautosomal regions of X on GRCh38 (GRC, GRCh38.p14).
pub const PAR_X_38: [(u64, u64); 2] = [(10_001, 2_781_479), (155_701_383, 156_030_895)];
/// The mitochondrial sequence of hg19 (`chrM`), two bases longer than the one of GRCh37 (`MT`).
const HG19_CHRM: u64 = 16_571;

/// The reference build of a BAM or FASTA, told from the lengths of its primary chromosomes.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Build {
    /// For the log, the header of the output and the provenance file.
    pub name: String,
    /// The pseudoautosomal regions of X; empty when the build is not known.
    pub par_x: Vec<(u64, u64)>,
    pub known: bool,
}

/// Which build the sequences `(name, length)` of a header belong to. Names may carry `chr`
/// (`chr1`, `chrM`); only 1..22, X, Y and MT are looked at, and a header that holds some of
/// them (a BAM cut down to two chromosomes) is told by those.
pub fn detect_build<'a>(refs: impl IntoIterator<Item = (&'a str, u64)>) -> Build {
    let mut len: [Option<u64>; 25] = [None; 25];
    for (name, l) in refs {
        if let Some(i) = chrom_index(&norm_chrom(name))
            && len[i].is_none()
        {
            len[i] = Some(l);
        }
    }
    let present = len.iter().flatten().count();
    let same = |want: &dyn Fn(usize) -> u64| {
        len.iter()
            .enumerate()
            .filter(|(i, l)| **l == Some(want(*i)))
            .count()
    };
    let (m37, m38) = (same(&|i| CHROMS[i].1), same(&|i| GRCH38_LENS[i]));
    let known = |name: &str, par: &[(u64, u64)]| Build {
        name: format!(
            "{name} ({present} primary chromosome{} in the header, all of that length)",
            if present == 1 { "" } else { "s" }
        ),
        par_x: par.to_vec(),
        known: true,
    };
    // MT has the same length in both: a header with MT alone is no evidence for either
    let only_mt = present == 1 && len[24].is_some();
    if present == 0 || only_mt {
        Build {
            name: "UNKNOWN (the header names none of the chromosomes 1..22, X, Y)".into(),
            par_x: Vec::new(),
            known: false,
        }
    } else if m37 == present {
        known("GRCh37", &PAR_X)
    } else if m38 == present {
        known("GRCh38", &PAR_X_38)
    } else if m37 + 1 == present && len[24] == Some(HG19_CHRM) {
        let mut b = known("GRCh37 / hg19", &PAR_X);
        b.name.push_str(
            "; its chrM is the older 16,571-base sequence, so positions on MT differ from \
             lists made for the usual one",
        );
        b
    } else {
        Build {
            name: format!(
                "UNKNOWN ({m37} of {present} primary chromosome lengths match GRCh37, {m38} GRCh38)"
            ),
            par_x: Vec::new(),
            known: false,
        }
    }
}

pub fn chrom_index(c: &str) -> Option<usize> {
    CHROMS.iter().position(|(n, _)| *n == c)
}
pub fn is_autosome(c: &str) -> bool {
    chrom_index(c).is_some_and(|i| i < 22)
}
/// One copy at this place? `par_x` are the pseudoautosomal regions of X in this build: without
/// them (a build that is not known) all of a male's X counts as one copy.
pub fn is_haploid(chrom: &str, pos: u64, sex: &str, par_x: &[(u64, u64)]) -> bool {
    match chrom {
        "MT" => true,
        "Y" => sex == "male",
        "X" => sex == "male" && !par_x.iter().any(|&(a, b)| (a..=b).contains(&pos)),
        _ => false,
    }
}
/// `chr1`, `CHR1`, `x`, `chrM`, `mt` -> `1`, `1`, `X`, `MT`, `MT`. Other names keep their spelling.
pub fn norm_chrom(c: &str) -> String {
    let short = match c.get(..3) {
        Some(p) if p.eq_ignore_ascii_case("chr") => &c[3..],
        _ => c,
    };
    let up = short.to_ascii_uppercase();
    match up.as_str() {
        "M" => "MT".into(),
        "X" | "Y" | "MT" => up,
        _ => short.into(),
    }
}

/// A chromosome list as people type it: `21,22,X`, `1 2`, `chr1; chrX`. Every name must be one
/// of 1..22, X, Y, MT; `1 2` must never be read as chromosome 12.
pub fn chrom_list(text: &str) -> Result<Vec<String>> {
    let mut v: Vec<String> = Vec::new();
    for t in text.split([',', ';', ' ', '\t']).filter(|t| !t.is_empty()) {
        let c = norm_chrom(t);
        if chrom_index(&c).is_none() {
            bail!("chromosome list: \"{t}\" is not one of 1..22, X, Y, MT");
        }
        if !v.contains(&c) {
            v.push(c);
        }
    }
    if v.is_empty() {
        bail!("chromosome list: no chromosome in \"{text}\"");
    }
    Ok(v)
}

/// A Command that never pops a console window when launched from the GUI.
pub fn cmd(exe: &str) -> Command {
    let mut c = Command::new(exe);
    #[cfg(windows)]
    {
        use std::os::windows::process::CommandExt;
        c.creation_flags(0x0800_0000);
    }
    c
}

/// Run to completion; error (with stderr tail) on non-zero exit.
pub fn run(exe: &str, args: &[&str]) -> Result<String> {
    let out = cmd(exe).args(args).stdin(Stdio::null()).output()?;
    if !out.status.success() {
        let e = String::from_utf8_lossy(&out.stderr);
        bail!(
            "{exe} {} failed ({}): {}",
            args.first().unwrap_or(&""),
            out.status,
            tail(&e)
        );
    }
    Ok(String::from_utf8_lossy(&out.stdout).into_owned())
}
pub fn tail(s: &str) -> String {
    let s = s.trim();
    s.chars()
        .rev()
        .take(1500)
        .collect::<Vec<_>>()
        .into_iter()
        .rev()
        .collect()
}
pub fn tool_version(exe: &str) -> String {
    cmd(exe)
        .arg("--version")
        .output()
        .ok()
        .and_then(|o| {
            String::from_utf8_lossy(&o.stdout)
                .lines()
                .next()
                .map(str::to_owned)
        })
        .unwrap_or_else(|| "(not found)".into())
}
pub fn read_stderr(mut f: std::fs::File) -> String {
    use std::io::Seek;
    let mut s = String::new();
    let _ = f.seek(std::io::SeekFrom::Start(0));
    let _ = f.read_to_string(&mut s);
    tail(&s)
}

/// Refuse to write a report over a file that is not an earlier report of the same kind. `ours`
/// sees the start of the existing file (up to 64 KB); a new or empty file is always fine.
pub fn free_to_write(path: &str, ours: impl Fn(&str) -> bool) -> Result<()> {
    let Ok(f) = std::fs::File::open(path) else {
        return Ok(());
    };
    let mut head = Vec::new();
    f.take(65536).read_to_end(&mut head)?;
    if head.is_empty() || ours(&String::from_utf8_lossy(&head)) {
        return Ok(());
    }
    bail!(
        "{path} already exists and is not an earlier result of this command: it is left alone. Choose another name."
    )
}
/// The three kinds of report file, as `free_to_write` recognises them.
pub fn is_our_json(t: &str) -> bool {
    t.starts_with('{')
        && (t.contains("\"engine_version\"") || t.contains("\"ours\"") || t.contains("\"geneext\""))
}
pub fn is_our_bam_report(t: &str) -> bool {
    t.starts_with("====") && t.contains("BAM CHARACTERIZATION REPORT")
}
pub fn is_pileup_text(t: &str) -> bool {
    let f: Vec<&str> = t.lines().next().unwrap_or("").split('\t').collect();
    f.len() >= 5 && f[1].parse::<u64>().is_ok() && f[2].len() == 1 && f[3].parse::<u64>().is_ok()
}

pub fn commas(n: u64) -> String {
    let s = n.to_string();
    let mut o = String::new();
    for (i, ch) in s.chars().enumerate() {
        if i > 0 && (s.len() - i) % 3 == 0 {
            o.push(',');
        }
        o.push(ch);
    }
    o
}
pub fn pct(a: u64, b: u64) -> f64 {
    if b == 0 {
        0.0
    } else {
        100.0 * a as f64 / b as f64
    }
}
/// Stable 64-bit FNV-1a (manifest hashing must not change between Rust versions).
pub fn fnv64(s: &str) -> String {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for b in s.bytes() {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    format!("{h:016x}")
}
pub fn stat(p: &str) -> serde_json::Value {
    let m = std::fs::metadata(p).ok();
    let mt = m.as_ref().and_then(|m| m.modified().ok()).map(|t| {
        chrono::DateTime::<chrono::Local>::from(t)
            .format("%Y-%m-%d %H:%M:%S")
            .to_string()
    });
    serde_json::json!({"path": p, "size": m.map(|m| m.len()), "mtime": mt})
}

#[cfg(test)]
mod tests {
    use super::*;

    fn obj(text: &str) -> Defaults {
        parse_defaults(text.as_bytes()).expect("a JSON object")
    }

    /// The build is told from the lengths, whatever the chromosomes are called, also when the
    /// BAM holds only some of them; a build that is not known is read, without X/Y regions.
    #[test]
    fn the_build_is_told_from_the_lengths() {
        let named = |prefix: &str, mt: &str, lens: &dyn Fn(usize) -> u64| -> Vec<(String, u64)> {
            (0..25)
                .map(|i| {
                    let n = if i == 24 { mt } else { CHROMS[i].0 };
                    (format!("{}{n}", if i == 24 { "" } else { prefix }), lens(i))
                })
                .collect()
        };
        let of = |v: &[(String, u64)]| detect_build(v.iter().map(|(n, l)| (n.as_str(), *l)));
        let b37 = of(&named("", "MT", &|i| CHROMS[i].1));
        assert!(
            b37.known && b37.name.starts_with("GRCh37 (25 "),
            "{}",
            b37.name
        );
        assert_eq!(b37.par_x, PAR_X);
        let hg19 = of(&named("chr", "chrM", &|i| {
            if i == 24 { 16_571 } else { CHROMS[i].1 }
        }));
        assert!(
            hg19.known && hg19.name.starts_with("GRCh37 / hg19"),
            "{}",
            hg19.name
        );
        assert_eq!(hg19.par_x, PAR_X);
        let hg38 = of(&named("chr", "chrM", &|i| GRCH38_LENS[i]));
        assert!(
            hg38.known && hg38.name.starts_with("GRCh38 (25 "),
            "{}",
            hg38.name
        );
        assert_eq!(hg38.par_x, PAR_X_38);
        // alt contigs and decoys do not count; a BAM cut to two chromosomes is told by those
        let cut = [
            ("chr21".to_string(), GRCH38_LENS[20]),
            ("chr22".to_string(), GRCH38_LENS[21]),
            ("chr22_KI270731v1_random".to_string(), 150_754),
        ];
        let b = of(&cut);
        assert!(b.known && b.name.starts_with("GRCh38 (2 "), "{}", b.name);
        // one chromosome of each build, a build nobody knows, MT alone, no chromosome at all
        let mixed = [
            ("1".to_string(), CHROMS[0].1),
            ("2".to_string(), GRCH38_LENS[1]),
        ];
        let t2t = [
            ("chr1".to_string(), 248_387_328),
            ("chrX".to_string(), 154_259_566),
        ];
        let mt = [("MT".to_string(), 16_569)];
        for v in [&mixed[..], &t2t[..], &mt[..], &[][..]] {
            let b = of(v);
            assert!(
                !b.known && b.par_x.is_empty() && b.name.starts_with("UNKNOWN"),
                "{}",
                b.name
            );
        }
        // the regions of X decide what is one copy in a male
        assert!(is_haploid("X", 2_700_000, "male", &PAR_X));
        assert!(!is_haploid("X", 2_700_000, "male", &PAR_X_38));
        assert!(!is_haploid("X", 2_700_000, "female", &PAR_X));
        assert!(is_haploid("X", 100_000, "male", &[]));
        assert!(!is_haploid("X", 100_000, "male", &PAR_X_38));
        assert!(is_haploid("MT", 1, "female", &[]) && is_haploid("Y", 1, "male", &PAR_X));
    }

    #[test]
    fn chromosome_names_and_lists() {
        for (given, want) in [
            ("chr1", "1"),
            ("CHR7", "7"),
            ("x", "X"),
            ("chrM", "MT"),
            ("m", "MT"),
            ("mt", "MT"),
            ("GL000192.1", "GL000192.1"),
            ("chrUn_gl000220", "Un_gl000220"),
            ("c", "c"),
        ] {
            assert_eq!(norm_chrom(given), want, "{given}");
        }
        let l = |t: &str| chrom_list(t).map(|v| v.join(",")).ok();
        assert_eq!(l("21,22,X").as_deref(), Some("21,22,X"));
        assert_eq!(l("1 2").as_deref(), Some("1,2"), "not chromosome 12");
        assert_eq!(l(" chr1; x ,mt,1").as_deref(), Some("1,X,MT"));
        for bad in ["", " , ", "23", "1-5", "1,Z", "all"] {
            assert_eq!(l(bad), None, "{bad}");
        }
    }

    #[test]
    fn reports_replace_only_earlier_reports_of_their_kind() {
        let dir = tempfile::tempdir().expect("dir");
        let at = |n: &str, text: &str| {
            let p = dir.path().join(n).to_string_lossy().into_owned();
            std::fs::write(&p, text).expect("write");
            p
        };
        let kit = at("kit.txt", "# rsid\tchromosome\nrs1\t1\t5\tAA\n");
        let bam = at("a.bam", "\u{1f}\u{8b}\u{8}\u{4}");
        let conf = at("defaults.json", r#"{"bam": "x.bam"}"#);
        for p in [&kit, &bam, &conf] {
            assert!(free_to_write(p, is_our_json).is_err(), "{p}");
            assert!(free_to_write(p, is_our_bam_report).is_err(), "{p}");
            assert!(free_to_write(p, is_pileup_text).is_err(), "{p}");
        }
        let json = at("v.json", "{\n  \"ours\": \"out.txt\"\n}");
        free_to_write(&json, is_our_json).expect("an earlier check");
        let rep = at(
            "r.txt",
            "=====\n  OpaqsBamExtractor BAM CHARACTERIZATION REPORT\n",
        );
        free_to_write(&rep, is_our_bam_report).expect("an earlier report");
        let pile = at("p.txt", "1\t100\tA\t2\t.,\n");
        free_to_write(&pile, is_pileup_text).expect("an earlier pileup");
        free_to_write(&at("empty", ""), is_our_json).expect("empty");
        let new = dir.path().join("new.txt");
        free_to_write(&new.to_string_lossy(), is_our_json).expect("new");
    }

    #[test]
    fn environment_beats_the_file_and_blank_counts_as_unset() {
        let file = obj(r#"{"bam": "from-file.bam"}"#);
        assert_eq!(
            pick(Some("from-env.bam".into()), &file, "bam"),
            "from-env.bam"
        );
        assert_eq!(pick(Some("   ".into()), &file, "bam"), "from-file.bam");
        assert_eq!(pick(None, &file, "bam"), "from-file.bam");
        assert_eq!(pick(None, &file, "reference"), "");
        assert_eq!(pick(None, &obj(r#"{"bam": 7}"#), "bam"), "");
    }

    #[test]
    fn defaults_file_must_be_a_json_object() {
        let mut with_bom = vec![0xEF, 0xBB, 0xBF];
        with_bom.extend_from_slice(br#"{"bam": "x"}"#);
        let parsed = parse_defaults(&with_bom).expect("a BOM is accepted");
        assert_eq!(pick(None, &parsed, "bam"), "x");
        assert!(parse_defaults(b"[1, 2]").is_none());
        assert!(parse_defaults(b"not json").is_none());
    }

    #[test]
    fn nearest_usable_defaults_file_wins() {
        let tmp = tempfile::tempdir().expect("temp dir");
        let root = tmp.path().join("root");
        let program = root.join("rust").join("target");
        std::fs::create_dir_all(&program).expect("program folder");
        let dirs: Vec<PathBuf> = program.ancestors().take(3).map(Path::to_path_buf).collect();
        assert!(find_defaults(&dirs).is_empty(), "no file yet");

        // two folders up, inside the product folder
        let product = root.join(PRODUCT_DIR);
        std::fs::create_dir_all(&product).expect("product folder");
        std::fs::write(product.join(DEFAULTS_FILE), r#"{"bam": "far"}"#).expect("far file");
        assert_eq!(pick(None, &find_defaults(&dirs), "bam"), "far");

        // one folder up: nearer, so it wins
        std::fs::write(root.join("rust").join(DEFAULTS_FILE), r#"{"bam": "near"}"#)
            .expect("near file");
        assert_eq!(pick(None, &find_defaults(&dirs), "bam"), "near");

        // a broken file right beside the program is skipped, not obeyed
        std::fs::write(program.join(DEFAULTS_FILE), "not json").expect("broken file");
        assert_eq!(pick(None, &find_defaults(&dirs), "bam"), "near");
    }

    #[test]
    fn tool_is_found_in_a_tools_folder_beside_or_above_the_program() {
        let tmp = tempfile::tempdir().expect("temp dir");
        let program = tmp.path().join("a").join("b");
        std::fs::create_dir_all(&program).expect("program folder");
        let dirs: Vec<PathBuf> = program.ancestors().take(3).map(Path::to_path_buf).collect();
        assert_eq!(find_tool(&dirs, "samtools"), None);

        let tools = tmp.path().join("tools").join("samtools");
        std::fs::create_dir_all(&tools).expect("tools folder");
        std::fs::write(tools.join("samtools.exe"), b"").expect("stand-in tool");
        assert_eq!(
            find_tool(&dirs, "samtools"),
            Some(tools.join("samtools.exe").to_string_lossy().into_owned())
        );
        assert_eq!(find_tool(&dirs, "bcftools"), None);
    }

    #[test]
    fn a_missing_argument_names_every_way_to_supply_it() {
        let got = |arg: Option<&str>, default: &str| {
            need(arg.map(String::from), default.into(), "--bam", "BAMX_BAM")
        };
        assert_eq!(got(Some("x.bam"), "d.bam").expect("given"), "x.bam");
        assert_eq!(got(Some(" "), "d.bam").expect("blank -> default"), "d.bam");
        assert_eq!(got(None, "d.bam").expect("default"), "d.bam");
        let err = got(None, "").expect_err("nothing given").to_string();
        assert!(
            err.contains("--bam") && err.contains("BAMX_BAM") && err.contains(DEFAULTS_FILE),
            "{err}"
        );
    }

    /// A string literal that opens with a drive letter, a colon and a slash or backslash.
    fn has_drive_path(line: &str) -> bool {
        line.as_bytes().windows(4).any(|w| {
            w[0] == b'"'
                && w[1].is_ascii_alphabetic()
                && w[2] == b':'
                && matches!(w[3], b'\\' | b'/')
        })
    }

    /// What this module exists for: no source file may carry a path of the build machine, so a
    /// shipped EXE cannot name the builder's folders or files.
    #[test]
    fn no_source_file_compiles_in_a_drive_path() {
        let sample: String = ['"', 'B', ':', '\\', 'x'].iter().collect();
        assert!(has_drive_path(&sample), "the detector itself must fire");

        let src = Path::new(env!("CARGO_MANIFEST_DIR")).join("src");
        let mut seen = 0;
        for entry in std::fs::read_dir(&src).expect("src folder") {
            let path = entry.expect("entry").path();
            if path.extension().is_some_and(|e| e == "rs") {
                seen += 1;
                let text = std::fs::read_to_string(&path).expect("source text");
                for (n, line) in text.lines().enumerate() {
                    assert!(
                        !has_drive_path(line),
                        "{}:{}: a drive path is compiled in: {line}",
                        path.display(),
                        n + 1
                    );
                }
            }
        }
        assert!(seen >= 8, "the scan read only {seen} source files");
    }
}
