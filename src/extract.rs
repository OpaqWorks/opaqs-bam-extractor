//! BAM -> 23andMe re-genotyping at known sites (template = 23andMe-format list or VCF[.gz]).
use crate::call::{
    self, AnchorRead, Counts, HAP_MIN_FRAC, HET_HI, HET_LO, INDEL_FLANK, IndelRow, Ploidy,
    SPIKE_AF, SPIKE_FOLD,
};
use crate::pileup::Column;
use crate::qc;
use crate::util::{
    CHROMS, VERSION, chrom_index, cmd, commas, fnv64, is_haploid, norm_chrom, read_stderr, stat,
    tool_version,
};
use anyhow::{Context, Result, bail};
use serde_json::json;
use std::cell::{Cell, RefCell};
use std::collections::{BTreeMap, HashMap, HashSet};
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Read, Write};
use std::path::{Path, PathBuf};
use std::process::Stdio;
use std::sync::Mutex;
use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering};
use std::time::Instant;

pub static CANCEL: AtomicBool = AtomicBool::new(false);
/// Why a site has no genotype, as written in the evidence file's `status` column, with the
/// words the summary uses. `nocall` (too few reads) is the remainder and not listed.
const NO_CALL_REASONS: [(&str, &str); 12] = [
    ("uncovered", "no usable read"),
    ("ambiguous", "allele shares fit no genotype"),
    ("multi-allele", "three alleles at one site"),
    ("deletion", "the base is deleted in some or all reads"),
    ("other-allele", "carries an allele the row cannot express"),
    ("nearby-indel", "an unlisted indel right beside the row"),
    ("paralog-suspect", "paralog suspect"),
    ("no-Y", "chrY site in a female"),
    ("ref-N", "reference base unknown"),
    ("ref-mismatch", "template REF differs from the reference"),
    ("unsupported-allele", "symbolic or block-substitution row"),
    ("indel-probe", "I/D probe without alleles in the template"),
];
/// Raise this whenever a change can turn the same reads into another genotype or no-call:
/// `--resume` must never mix chromosomes called by different rules.
const CALL_RULES: i64 = 4;

/// Evidence columns (after `kind`) of a site that no read was looked at for.
fn no_evidence(status: &str) -> String {
    format!("N\t0\t0\t0\t0\t0\t0\t0\t0\t0.000\t{status}\t")
}
const SITES_HEADER: &str = "chrom\tpos\trsid\tkind\tref\tdepth\tA\tC\tG\tT\tref_reads\tdel_reads\tins_reads\talt_frac\tstatus\tflags\n";

macro_rules! log { ($($a:tt)*) => { eprintln!("[OpaqsBamExtractor] {}", format!($($a)*)) } }

/// Which pileup produces the base columns.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Engine {
    /// Built-in Rust pileup (samtools/htslib 1.24 mpileup rules, no BAQ).
    Native,
    /// `samtools mpileup` as a child process (needed for BAQ).
    Samtools,
}

#[derive(Debug, Clone)]
pub struct Params {
    pub engine: Engine,
    pub samtools: String,
    pub reference: String,
    pub bam: String,
    pub template: String,
    pub out: String,
    pub sex: Option<String>,
    pub chroms: Option<Vec<String>>,
    pub limit: Option<u64>,
    pub min_bq: u32,
    pub min_mq: u32,
    pub min_dp: u32,
    pub min_dp_hap: u32,
    pub max_depth: u32,
    pub het_lo: f64,
    pub het_hi: f64,
    pub hap_min_frac: f64,
    pub spike_guard: bool,
    pub hemizygous_style: String,
    pub snv_only: bool,
    pub threads: usize,
    pub resume: bool,
    pub emit_sites: bool,
    pub force_build: bool,
    pub baq: bool,
    pub work_dir: Option<String>,
}
impl Default for Params {
    fn default() -> Self {
        Self {
            engine: Engine::Native,
            samtools: crate::util::samtools_default(),
            reference: crate::util::ref_default(),
            bam: String::new(),
            template: String::new(),
            out: String::new(),
            sex: None,
            chroms: None,
            limit: None,
            min_bq: 20,
            min_mq: 20,
            min_dp: 8,
            min_dp_hap: 5,
            max_depth: 8000,
            het_lo: HET_LO,
            het_hi: HET_HI,
            hap_min_frac: HAP_MIN_FRAC,
            spike_guard: true,
            hemizygous_style: "single".into(),
            snv_only: true,
            threads: 4,
            resume: false,
            emit_sites: true,
            force_build: false,
            baq: false,
            work_dir: None,
        }
    }
}

impl Params {
    /// Refuse settings that cannot give a meaningful genotype. A band typed in percent
    /// (`--het-hi 85`) used to turn every homozygote into a heterozygote without a word.
    pub fn check(&self) -> Result<()> {
        let ok = |good: bool, what: &str| {
            if good {
                Ok(())
            } else {
                bail!("{what}");
            }
        };
        ok(
            (0.0..0.5).contains(&self.het_lo),
            "--het-lo must be a fraction from 0 to below 0.5 (15 % is 0.15)",
        )?;
        ok(
            self.het_hi > 0.5 && self.het_hi <= 1.0,
            "--het-hi must be a fraction above 0.5 and up to 1 (85 % is 0.85)",
        )?;
        ok(
            self.hap_min_frac > 0.5 && self.hap_min_frac <= 1.0,
            "--hap-min-frac must be a fraction above 0.5 and up to 1 (80 % is 0.8)",
        )?;
        ok(
            self.min_dp >= 1 && self.min_dp_hap >= 1,
            "--min-depth and --min-depth-hap must be at least 1",
        )?;
        ok(
            self.min_bq <= 93 && self.min_mq <= 254,
            "--min-bq goes up to 93 and --min-mq up to 254",
        )?;
        ok(
            self.max_depth == 0 || self.max_depth >= self.min_dp.max(self.min_dp_hap),
            "--max-depth is below the depth a call needs (0 = no limit)",
        )?;
        ok(self.limit != Some(0), "--limit must be at least 1")?;
        if let Some(c) = &self.chroms {
            ok(!c.is_empty(), "--chroms names no chromosome")?;
            for x in c {
                ok(
                    chrom_index(x).is_some(),
                    &format!("--chroms: \"{x}\" is not one of 1..22, X, Y, MT"),
                )?;
            }
        }
        Ok(())
    }
}

fn open_any(p: &str) -> Result<Box<dyn BufRead>> {
    let f = File::open(p).with_context(|| format!("cannot open {p}"))?;
    Ok(if p.ends_with(".gz") {
        Box::new(BufReader::with_capacity(
            1 << 20,
            flate2::read::MultiGzDecoder::new(f),
        ))
    } else {
        Box::new(BufReader::with_capacity(1 << 20, f))
    })
}

/// True when the file is BGZF (bgzip), which can be inflated in parallel and seeked by index.
fn is_bgzf(path: &Path) -> bool {
    let mut head = [0u8; 18];
    File::open(path)
        .and_then(|mut f| f.read_exact(&mut head))
        .is_ok()
        && crate::bgzf::block_len(&head).is_ok_and(|l| l.is_some())
}

/// Feed every line (no line ending) to `f` until it returns `false`. A bgzip file is read
/// from the virtual offset `start` with parallel inflate; plain gzip and text are streamed.
fn for_each_line(path: &Path, start: u64, f: &mut dyn FnMut(&[u8]) -> Result<bool>) -> Result<()> {
    let trim = |l: &[u8]| -> usize {
        let mut n = l.len();
        while n > 0 && (l[n - 1] == b'\n' || l[n - 1] == b'\r') {
            n -= 1;
        }
        n
    };
    if is_bgzf(path) {
        let mut st = crate::bgzf::Stream::open(path, start >> 16)?;
        let mut carry: Vec<u8> = Vec::new();
        let mut skip = (start & 0xffff) as usize;
        while let Some(batch) = st.next_batch()? {
            let data = &batch[skip.min(batch.len())..];
            skip = 0;
            let mut from = 0;
            while let Some(nl) = data[from..].iter().position(|&b| b == b'\n') {
                let end = from + nl;
                let keep_going = if carry.is_empty() {
                    f(&data[from..from + trim(&data[from..end])])?
                } else {
                    carry.extend_from_slice(&data[from..end]);
                    let n = trim(&carry);
                    let r = f(&carry[..n])?;
                    carry.clear();
                    r
                };
                if !keep_going {
                    return Ok(());
                }
                from = end + 1;
            }
            carry.extend_from_slice(&data[from..]);
            st.recycle(batch);
        }
        if !carry.is_empty() {
            let n = trim(&carry);
            f(&carry[..n])?;
        }
        return Ok(());
    }
    let mut rd = open_any(&path.to_string_lossy())?;
    let mut buf = Vec::new();
    loop {
        buf.clear();
        if rd.read_until(b'\n', &mut buf)? == 0 {
            return Ok(());
        }
        let n = trim(&buf);
        if !f(&buf[..n])? {
            return Ok(());
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Flow {
    Go,
    OtherChrom,
    Limit,
}

/// What `prepare_template` found: sites per chromosome, total, skipped by reason, and how the
/// file was read.
type Prepared = (BTreeMap<String, u64>, u64, BTreeMap<String, u64>);

/// What a template row asks for.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Kind {
    /// The base at the position.
    Snv,
    /// A VCF row listing a base change AND an indel: the base is reported, unless the reads
    /// carry an indel there, which the row's letters could not express.
    Mixed,
    /// `REF<TAB>ALT[,ALT...]`: how many copies carry a listed insertion or deletion.
    Indel(String),
    /// A VCF row no pileup column can decide: symbolic alleles, block substitutions.
    Unsupported,
    /// An insertion/deletion probe of a 23andMe list (genotype `I`/`D`). The list does not say
    /// which bases, so there is nothing to compare reads with; its base is not a genotype.
    Probe,
}

/// Read a VCF row's alleles; every ALT counts, not only the first.
fn classify(refa: &str, alts: &str) -> Kind {
    let refa = refa.to_ascii_uppercase();
    let alts = alts.to_ascii_uppercase();
    // `*` (deleted by another row), `.` and `<*>` name no allele of their own
    let named: Vec<&str> = alts
        .split(',')
        .filter(|a| !matches!(*a, "" | "." | "*" | "<*>" | "<NON_REF>"))
        .collect();
    let found: Vec<Option<call::Allele>> = named.iter().map(|a| call::allele(&refa, a)).collect();
    let snv = found
        .iter()
        .filter(|a| **a == Some(call::Allele::Snv))
        .count();
    if named.is_empty() {
        // a site without a listed change: its base can still be read
        return if refa.len() == 1 {
            Kind::Snv
        } else {
            Kind::Unsupported
        };
    }
    if snv == named.len() {
        Kind::Snv
    } else if snv > 0 {
        Kind::Mixed
    } else if found.iter().any(Option::is_none) {
        Kind::Unsupported
    } else {
        Kind::Indel(format!("{refa}\t{}", named.join(",")))
    }
}

/// Stream the template into `<tpl>/chrN.tsv`: `pos\trsid`, then for a VCF the row's kind and
/// alleles (`\tS\tREF`, `\tM\tREF`, `\tU\tREF` or `\tI\tREF\tALTS`), for a 23andMe
/// insertion/deletion probe `\tP`, and `\tN` when the template itself has no genotype there. With
/// `--chroms` and a bgzip VCF that has a current `.tbi`, only those chromosomes are read; an
/// index older than the VCF, or one whose offsets do not land on the chromosome it names, is
/// not trusted and the whole file is scanned instead.
pub fn prepare_template(p: &Params, tpl: &Path) -> Result<Prepared> {
    let tbi = PathBuf::from(format!("{}.tbi", p.template));
    let is_vcf = p.template.ends_with(".vcf") || p.template.ends_with(".vcf.gz");
    let path = Path::new(&p.template);
    if is_bgzf(path) {
        crate::bgzf::need_eof_block(path)?;
    }
    let mut seek = is_vcf && p.chroms.is_some() && tbi.exists() && is_bgzf(path);
    if seek {
        let mtime = |q: &Path| fs::metadata(q).and_then(|m| m.modified()).ok();
        if let (Some(v), Some(t)) = (mtime(path), mtime(&tbi))
            && t < v
        {
            log!(
                "The tabix index {} is older than the VCF: not trusted, reading the whole file.",
                tbi.display()
            );
            seek = false;
        }
    }
    if seek {
        match prepare_template_pass(p, tpl, true)? {
            Some(r) => return Ok(r),
            None => log!(
                "The tabix index {} does not match the VCF (stale?): reading the whole file.",
                tbi.display()
            ),
        }
    }
    Ok(prepare_template_pass(p, tpl, false)?.expect("a full scan always completes"))
}

/// One pass over the template; `None` when a tabix seek landed somewhere it should not.
fn prepare_template_pass(p: &Params, tpl: &Path, seek: bool) -> Result<Option<Prepared>> {
    let _ = fs::remove_dir_all(tpl);
    fs::create_dir_all(tpl)?;
    let path = Path::new(&p.template);
    let is_vcf = p.template.ends_with(".vcf") || p.template.ends_with(".vcf.gz");
    let mut hs: HashMap<String, BufWriter<File>> = HashMap::new();
    let (mut counts, mut skipped) = (BTreeMap::new(), BTreeMap::new());
    let mut n = 0u64;
    // `want`: when set, stop at the first line of any other chromosome (tabix-seeked run).
    let mut on_line = |line: &[u8], want: Option<&str>| -> Result<Flow> {
        if line.is_empty() || line[0] == b'#' {
            return Ok(Flow::Go);
        }
        let s = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
        let (rsid, chrom, pos, extra);
        if is_vcf {
            let f: Vec<&[u8]> = line.splitn(6, |&b| b == b'\t').collect();
            if f.len() < 5 {
                return Ok(Flow::Go);
            }
            chrom = norm_chrom(&s(f[0]));
            if want.is_some_and(|w| w != chrom) {
                return Ok(Flow::OtherChrom);
            }
            // the REF lets the run check that the template matches the reference build
            // nine rows of ten are one base for another: decided without building strings
            let plain = f[3].len() == 1
                && f[4].len() == 1
                && b"ACGT".contains(&f[4][0])
                && f[3][0].to_ascii_uppercase() != f[4][0];
            let kind = if plain {
                Kind::Snv
            } else {
                classify(&s(f[3]), &s(f[4]))
            };
            extra = match kind {
                Kind::Snv => format!("\tS\t{}", s(f[3])),
                Kind::Mixed => format!("\tM\t{}", s(f[3])),
                _ if p.snv_only => {
                    *skipped.entry("non-SNV".to_string()).or_insert(0u64) += 1;
                    return Ok(Flow::Go);
                }
                Kind::Indel(alleles) => format!("\tI\t{alleles}"),
                Kind::Unsupported | Kind::Probe => format!("\tU\t{}", s(f[3])),
            };
            pos = s(f[1]);
            rsid = if f[2] == b"." || f[2].is_empty() {
                format!("{chrom}:{pos}")
            } else {
                s(f[2])
            };
        } else {
            let f: Vec<&[u8]> = line.splitn(4, |&b| b == b'\t').collect();
            if f.len() < 3 {
                return Ok(Flow::Go);
            }
            let g = f.get(3).map_or(&b""[..], |g| g.trim_ascii());
            extra = if !g.is_empty() && g.iter().all(|b| b"IDid".contains(b)) {
                "\tP"
            } else if g == b"--" || g == b"-" {
                "\tN"
            } else {
                ""
            }
            .to_string();
            (rsid, chrom, pos) = (s(f[0]), norm_chrom(&s(f[1])), s(f[2]));
        }
        if chrom_index(&chrom).is_none() {
            *skipped.entry(chrom).or_insert(0) += 1;
            return Ok(Flow::Go);
        }
        if p.chroms.as_ref().is_some_and(|c| !c.contains(&chrom)) {
            return Ok(Flow::Go);
        }
        let Ok(ipos) = pos.trim().parse::<u64>() else {
            *skipped.entry("unreadable position".into()).or_insert(0) += 1;
            return Ok(Flow::Go);
        };
        let h = match hs.get_mut(&chrom) {
            Some(h) => h,
            None => {
                let w = BufWriter::with_capacity(
                    1 << 20,
                    File::create(tpl.join(format!("chr{chrom}.tsv")))?,
                );
                hs.entry(chrom.clone()).or_insert(w)
            }
        };
        writeln!(h, "{ipos}\t{rsid}{extra}")?;
        *counts.entry(chrom).or_insert(0) += 1;
        n += 1;
        Ok(if p.limit.is_some_and(|l| n >= l) {
            Flow::Limit
        } else {
            Flow::Go
        })
    };
    let tbi = PathBuf::from(format!("{}.tbi", p.template));
    if seek {
        let idx = crate::bam::read_tbi(&tbi)?;
        let wanted = p.chroms.clone().unwrap_or_default();
        for (i, name) in idx.names.iter().enumerate() {
            let c = norm_chrom(name);
            if !wanted.contains(&c) {
                continue;
            }
            let Some(start) = idx.refs.get(i).and_then(|r| r.beg) else {
                continue;
            };
            let (mut hit_limit, mut first, mut landed) = (false, true, true);
            for_each_line(path, start, &mut |l| {
                // the first line at the index offset must be a record of this chromosome
                if first {
                    first = false;
                    let chrom = l.split(|&b| b == b'\t').next().unwrap_or(b"");
                    if l.is_empty()
                        || l[0] == b'#'
                        || norm_chrom(&String::from_utf8_lossy(chrom)) != c
                    {
                        landed = false;
                        return Ok(false);
                    }
                }
                match on_line(l, Some(&c))? {
                    Flow::Go => Ok(true),
                    Flow::OtherChrom => Ok(false),
                    Flow::Limit => {
                        hit_limit = true;
                        Ok(false)
                    }
                }
            })?;
            if !landed {
                return Ok(None);
            }
            if hit_limit {
                break;
            }
        }
    } else {
        for_each_line(path, 0, &mut |l| Ok(on_line(l, None)? == Flow::Go))?;
    }
    for (_, mut h) in hs {
        h.flush()?;
    }
    Ok(Some((counts, n, skipped)))
}

#[derive(Debug)]
pub struct Target {
    pub pos: u64,
    pub rsid: String,
    pub kind: Kind,
    /// The template's REF allele (VCF templates; `None` for a 23andMe-format list).
    pub ref_allele: Option<String>,
    /// The reference FASTA has other bases here: the row belongs to another build, or its
    /// position is wrong. Whatever the reads show is not this rsID's genotype.
    pub bad_ref: bool,
    /// The template's own genotype is `--`, so an array's insertion/deletion probe cannot be
    /// told from a SNP here: the row gets a base call and the flag `template-nocall`.
    pub own_nocall: bool,
}

impl Target {
    /// Why this row is a no-call before any read is looked at.
    fn refused(&self) -> Option<&'static str> {
        match self.kind {
            _ if self.bad_ref => Some("ref-mismatch"),
            Kind::Unsupported => Some("unsupported-allele"),
            Kind::Probe => Some("indel-probe"),
            Kind::Snv | Kind::Mixed | Kind::Indel(_) => None,
        }
    }
    fn is_base(&self) -> bool {
        matches!(self.kind, Kind::Snv | Kind::Mixed)
    }
}

/// Does the reference have other bases than `refa` at `pos` (1-based)? Unknown bases (`N`, IUPAC
/// codes) on either side differ from nothing; past the contig's end everything differs.
fn ref_differs(refseq: &[u8], pos: u64, refa: &str) -> bool {
    let Some(p) = pos.checked_sub(1).and_then(|p| usize::try_from(p).ok()) else {
        return true;
    };
    refa.bytes().enumerate().any(|(i, r)| {
        refseq.get(p + i).is_none_or(|b| {
            let (r, b) = (r.to_ascii_uppercase(), b.to_ascii_uppercase());
            r != b && b"ACGT".contains(&r) && b"ACGT".contains(&b)
        })
    })
}

/// Mark the rows whose REF is not what the reference has.
fn flag_bad_refs(targets: &mut [Target], refseq: &[u8]) {
    for t in targets {
        t.bad_ref = t
            .ref_allele
            .as_deref()
            .is_some_and(|r| ref_differs(refseq, t.pos, r));
    }
}

fn read_targets(f: &Path) -> Result<Vec<Target>> {
    let mut v = Vec::new();
    for l in BufReader::new(File::open(f)?).lines() {
        let l = l?;
        let p: Vec<&str> = l.split('\t').collect();
        if p.len() < 2 {
            continue;
        }
        let Ok(pos) = p[0].parse() else { continue };
        let kind = match (p.get(2), p.len()) {
            (Some(&"I"), 5..) => Kind::Indel(format!("{}\t{}", p[3], p[4])),
            (Some(&"M"), _) => Kind::Mixed,
            (Some(&"U"), _) => Kind::Unsupported,
            (Some(&"P"), _) => Kind::Probe,
            _ => Kind::Snv,
        };
        v.push(Target {
            pos,
            rsid: p[1].to_string(),
            kind,
            ref_allele: p.get(3).map(|r| (*r).to_string()),
            bad_ref: false,
            own_nocall: p.get(2) == Some(&"N"),
        });
    }
    Ok(v)
}

/// How many template REF alleles were compared with the reference FASTA, and how many differ.
#[derive(Debug, Clone)]
pub struct RefCheck {
    /// The chromosomes whose rows were compared, e.g. `1` or `1, 2, 3`.
    pub chrom: String,
    pub checked: u64,
    pub mismatched: u64,
}

/// Rows compared before the run starts: enough to tell a wrong build from a few odd rows.
const REF_CHECK_ROWS: u64 = 100;

impl RefCheck {
    fn text(&self) -> String {
        format!(
            "{} of {} template REF alleles on chr{} match the reference ({:.2}%)",
            commas(self.checked - self.mismatched),
            commas(self.checked),
            self.chrom,
            100.0 * (self.checked - self.mismatched) as f64 / self.checked.max(1) as f64
        )
    }

    /// At wrong positions about 7 of 10 REF bases differ (one in four fits by chance). In a long
    /// template more than 1 in 10 is already far from a few odd rows; a small panel gets more
    /// room, because two bad rows of twelve are not a wrong build. Below 10 rows nothing can be
    /// told. Each differing row is a no-call in any case.
    fn wrong_build(&self) -> bool {
        let tenths = if self.checked < REF_CHECK_ROWS { 3 } else { 1 };
        self.checked >= 10 && self.mismatched * 10 > self.checked * tenths
    }
}

/// Compare the template's REF alleles with the reference FASTA, chromosome by chromosome until
/// `REF_CHECK_ROWS` rows have been seen. A template made for another build (a GRCh38 dbSNP
/// against a GRCh37 BAM) would otherwise be genotyped at the wrong coordinates and labelled with
/// the wrong rsIDs. Single rows that differ are no-calls later on (`Target::bad_ref`), on every
/// chromosome. `None` when the template carries no REF alleles (23andMe-format lists).
pub fn check_template_ref(p: &Params, tpl: &Path, chroms: &[String]) -> Result<Option<RefCheck>> {
    let mut fa: Option<crate::fasta::Fasta> = None;
    let mut r = RefCheck {
        chrom: String::new(),
        checked: 0,
        mismatched: 0,
    };
    for c in chroms {
        let mut targets = read_targets(&tpl.join(format!("chr{c}.tsv")))?;
        targets.retain(|t| t.ref_allele.is_some());
        if targets.is_empty() {
            continue;
        }
        let f = match &mut fa {
            Some(f) => f,
            None => fa.insert(crate::fasta::Fasta::open(Path::new(&p.reference))?),
        };
        let seq = f.fetch_all(c)?.with_context(|| {
            format!(
                "chromosome {c} is not in the reference FASTA {}",
                p.reference
            )
        })?;
        flag_bad_refs(&mut targets, &seq);
        if !r.chrom.is_empty() {
            r.chrom.push_str(", ");
        }
        r.chrom.push_str(c);
        r.checked += targets.len() as u64;
        r.mismatched += targets.iter().filter(|t| t.bad_ref).count() as u64;
        if r.checked >= REF_CHECK_ROWS {
            break;
        }
    }
    Ok((r.checked > 0).then_some(r))
}

/// The reference FASTA must be the one the BAM was aligned to: with another build, every
/// "reference" base a genotype is compared with would be wrong, and only the BAM would look
/// right. The lengths of the chromosomes tell one build from another; the names may differ
/// (`1` and `chr1`). With `--chroms` only those are compared: a FASTA that holds nothing else is
/// enough for them. `sq` is keyed by the names 1..22, X, Y, MT.
fn check_reference(p: &Params, sq: &HashMap<String, u64>) -> Result<()> {
    let fa = crate::fasta::Fasta::open(Path::new(&p.reference))?;
    let wrong: Vec<String> = CHROMS
        .iter()
        .filter(|(c, _)| {
            p.chroms
                .as_ref()
                .is_none_or(|want| want.iter().any(|w| w == c))
        })
        .filter_map(|(c, _)| {
            let bam = sq.get(*c)?;
            match fa.entry(c) {
                Some(e) if e.len == *bam => None,
                Some(e) => Some(format!("{c} ({} vs {bam} bases)", e.len)),
                None => Some(format!("{c} (missing)")),
            }
        })
        .collect();
    if wrong.is_empty() {
        return Ok(());
    }
    let text = format!(
        "the reference FASTA {} is not the one this BAM was aligned to: {} of its chromosomes differ, e.g. {}. Use the reference of the same build as the BAM (GRCh37 or GRCh38).",
        p.reference,
        wrong.len(),
        wrong.iter().take(3).cloned().collect::<Vec<_>>().join(", ")
    );
    if p.force_build {
        log!("WARNING: {text} Continuing because of --force-build.");
        return Ok(());
    }
    bail!("{text}")
}

const OWN_HEADERS: [&str; 2] = [
    "# This data file generated by OpaqsBamExtractor",
    "# This data file generated by GeneEXT",
];

/// Never write over an input, nor over a file this program did not write: the parents' arrays
/// and a 23andMe-format template are text files just like the output, and a wrong pick in the file dialog
/// would replace them for good.
fn guard_output(p: &Params) -> Result<()> {
    let real = |f: &str| fs::canonicalize(f).ok();
    let outs = [
        p.out.clone(),
        format!("{}.sites.tsv.gz", p.out),
        format!("{}.provenance.json", p.out),
    ];
    for i in [&p.bam, &p.reference, &p.template] {
        if let Some(i) = real(i)
            && outs.iter().any(|o| real(o).is_some_and(|o| o == i))
        {
            bail!(
                "the output {} is one of the input files: choose another name",
                p.out
            );
        }
    }
    let path = Path::new(&p.out);
    if path.is_dir() {
        bail!("the output {} is a folder: give a file name", p.out);
    }
    if fs::metadata(path).is_ok_and(|m| m.len() > 0) {
        let mut head = Vec::new();
        File::open(path)?.take(64).read_to_end(&mut head)?;
        if !OWN_HEADERS.iter().any(|h| head.starts_with(h.as_bytes())) {
            bail!(
                "{} already exists and was not written by OpaqsBamExtractor: it is left alone. Choose another output name.",
                p.out
            );
        }
        if let Some(lost) = lost_by_replacing(p, path)? {
            bail!(
                "{} is an earlier result with {lost}, which this run would not write again: it is left alone. Choose another output name, or move that file away.",
                p.out
            );
        }
        log!("{} is an earlier result: it will be replaced.", p.out);
    }
    Ok(())
}

/// What an earlier result holds that a run with `--chroms` or `--limit` would throw away,
/// according to that result's own header.
fn lost_by_replacing(p: &Params, old: &Path) -> Result<Option<String>> {
    if p.chroms.is_none() && p.limit.is_none() {
        return Ok(None);
    }
    let mut had: Vec<String> = Vec::new();
    for l in BufReader::new(File::open(old)?).lines() {
        let l = l?;
        if !l.starts_with('#') {
            break;
        }
        if let Some(list) = l.strip_prefix("# Chromosomes in template: ") {
            // `21:504789, 22:485092  [no MT sites in template]`
            had = list
                .split("  [")
                .next()
                .unwrap_or("")
                .split(", ")
                .filter_map(|x| x.split_once(':'))
                .map(|(c, _)| c.to_string())
                .collect();
        }
        if p.limit.is_some() && l.starts_with("# Parameters: ") && l.ends_with(" limit=none") {
            return Ok(Some("all sites of its template (no --limit)".into()));
        }
    }
    let lost: Vec<String> = had
        .into_iter()
        .filter(|c| p.chroms.as_ref().is_some_and(|want| !want.contains(c)))
        .collect();
    Ok((!lost.is_empty()).then(|| format!("chromosome {}", lost.join(", "))))
}

/// One extraction per work folder: two of them would delete and overwrite each other's
/// chromosome files, and the finished result of one BAM would contain the genotypes of the
/// other. The lock goes away with the process, however it ends.
fn lock_folder(parts: &Path) -> Result<File> {
    let path = parts.join("in_use.lock");
    let f = File::create(&path).with_context(|| format!("cannot write {}", path.display()))?;
    match f.try_lock() {
        Ok(()) => Ok(f),
        Err(fs::TryLockError::WouldBlock) => bail!(
            "another extraction is running in {}: wait for it, or write this result to another folder",
            parts.parent().unwrap_or(parts).display()
        ),
        Err(fs::TryLockError::Error(e)) => {
            Err(e).with_context(|| format!("cannot lock {}", path.display()))
        }
    }
}

#[derive(Debug)]
pub struct BamInfo {
    pub n_contigs: usize,
    pub build: String,
    /// The pseudoautosomal regions of X in this build; empty when the build is not known.
    pub par_x: Vec<(u64, u64)>,
}

/// The build of a BAM, from its header.
fn build_of(header: &crate::bam::Header) -> crate::util::Build {
    crate::util::detect_build(header.refs.iter().map(|(n, l)| (n.as_str(), *l)))
}

pub fn preflight(p: &Params) -> Result<BamInfo> {
    let bam = Path::new(&p.bam);
    let mut probs = Vec::new();
    if !(Path::new(&format!("{}.bai", p.bam)).exists() || bam.with_extension("bai").exists()) {
        probs.push(format!(
            "BAM index not found next to {} (need .bai; run `samtools index`).",
            p.bam
        ));
    }
    if !Path::new(&format!("{}.fai", p.reference)).exists() {
        probs.push(format!(
            "Reference index not found: {}.fai (run `samtools faidx`).",
            p.reference
        ));
    }
    if !probs.is_empty() {
        bail!(probs.join(" "));
    }
    let hdr = crate::bam::read_header(bam).context("could not read the BAM header")?;
    if hdr.refs.is_empty() {
        bail!("BAM header has no @SQ lines.");
    }
    // by the names 1..22, X, Y, MT, whatever the BAM calls them (`chr1`, `chrM`); the first of
    // two spellings of one chromosome counts, as in `Header::tid`
    let mut sq: HashMap<String, u64> = HashMap::new();
    for (n, l) in &hdr.refs {
        sq.entry(norm_chrom(n)).or_insert(*l);
    }
    let build = build_of(&hdr);
    if !build.known {
        log!(
            "WARNING: the build of this BAM is {}. It is read all the same, with a SNP list and a reference of its own build; where chromosome X pairs with Y is not known for it, so in a male every X site is read as one copy.",
            build.name
        );
    }
    check_reference(p, &sq)?;
    if !crate::bgzf::has_eof_block(bam)? {
        log!(
            "WARNING: {} has no end-of-file block: it may have been cut while it was copied. The run stops if any chromosome holds fewer reads than the index lists.",
            p.bam
        );
    }
    Ok(BamInfo {
        n_contigs: hdr.refs.len(),
        build: build.name,
        par_x: build.par_x,
    })
}

pub fn depth_model(p: &Params) -> Result<qc::Coverage> {
    let (header, bai) = qc::open_index(&p.bam)?;
    let idx = qc::idxstats(&header, &bai);
    let s = qc::sample_reads(&p.bam, &header, &bai, &qc::QC_REGIONS[..3], 6000, 2000)?;
    let avg = if s.lens.is_empty() {
        150.0
    } else {
        s.lens.iter().map(|&x| f64::from(x)).sum::<f64>() / s.lens.len() as f64
    };
    Ok(qc::coverage(&idx, avg))
}

/// A genotype and its evidence columns.
type Called = (String, String);

/// One position's calls: the base call when a base row sits there, and one call per indel row's
/// allele list. dbSNP often has an SNV and an indel (or several indels) at one coordinate; each
/// row gets the call for its own kind and alleles.
#[derive(Debug, Default)]
struct PosCalls {
    snv: Option<Called>,
    /// The base call for a row that also lists an indel.
    mixed: Option<Called>,
    indels: Vec<(String, Called)>,
}

impl PosCalls {
    fn for_target(&self, t: &Target) -> Option<&Called> {
        match &t.kind {
            Kind::Snv => self.snv.as_ref(),
            Kind::Mixed => self.mixed.as_ref(),
            Kind::Indel(a) => self.indels.iter().find(|(k, _)| k == a).map(|(_, r)| r),
            Kind::Unsupported | Kind::Probe => None,
        }
    }
}

/// Turns one pileup column into genotypes and their evidence (both engines use it).
#[derive(Debug)]
struct SiteCaller<'a> {
    p: &'a Params,
    chrom: &'a str,
    sex: &'a str,
    /// Where X pairs with Y in the build of this BAM.
    par_x: &'a [(u64, u64)],
    mean: Option<f64>,
    /// Position -> (allele list as in `Kind::Indel`, the row made ready for the reads).
    indel: HashMap<u64, Vec<(String, IndelRow)>>,
    snv: HashSet<u64>,
    mixed: HashSet<u64>,
}

fn evidence(rc: char, dp: u32, bases: [u32; 4], refn: u32, del: u32, ins: u32, af: f64) -> String {
    let [a, c, g, t] = bases;
    format!("{rc}\t{dp}\t{a}\t{c}\t{g}\t{t}\t{refn}\t{del}\t{ins}\t{af:.3}")
}

impl<'a> SiteCaller<'a> {
    fn new(
        p: &'a Params,
        chrom: &'a str,
        sex: &'a str,
        mean: Option<f64>,
        targets: &[Target],
        refseq: &[u8],
        par_x: &'a [(u64, u64)],
    ) -> Self {
        let mut indel: HashMap<u64, Vec<(String, IndelRow)>> = HashMap::new();
        let (mut snv, mut mixed) = (HashSet::new(), HashSet::new());
        for t in targets.iter().filter(|t| t.refused().is_none()) {
            match &t.kind {
                Kind::Indel(a) => {
                    let v = indel.entry(t.pos).or_default();
                    if !v.iter().any(|(k, _)| k == a)
                        && let Some((r, alts)) = a.split_once('\t')
                        && let Some(row) = IndelRow::new(r, alts, t.pos.max(1) - 1, refseq)
                    {
                        v.push((a.clone(), row));
                    }
                }
                Kind::Mixed => {
                    mixed.insert(t.pos);
                }
                _ => {
                    snv.insert(t.pos);
                }
            }
        }
        // every listed indel, by place: each row learns those inside its own stretch
        let mut all: Vec<call::Change> = indel
            .values()
            .flatten()
            .flat_map(|(_, r)| r.changes())
            .collect();
        all.sort_by(|a, b| (a.at, &a.ins, a.del).cmp(&(b.at, &b.ins, b.del)));
        all.dedup();
        for (_, row) in indel.values_mut().flatten() {
            let (s, e) = row.stretch();
            let from = all.partition_point(|c| c.at < s);
            let to = all.partition_point(|c| c.at <= e);
            row.learn_neighbours(&all[from..to]);
        }
        Self {
            p,
            chrom,
            sex,
            par_x,
            mean,
            indel,
            snv,
            mixed,
        }
    }

    /// The base calls the rows at this column need.
    fn call_bases(&self, c: &Column<'_>, out: &mut PosCalls) {
        let pos = c.pos + 1;
        let (snv, mixed) = (self.snv.contains(&pos), self.mixed.contains(&pos));
        if snv || mixed {
            let (counts, called) = self.call_snv(pos, c);
            if mixed {
                // reads with an indel right after this base
                let indels = counts.ins + (counts.del - counts.star);
                let dp = counts.depth();
                let hidden = dp > 0 && f64::from(indels) / f64::from(dp) > self.p.het_lo;
                out.mixed = Some(if hidden && called.0 != "--" {
                    let ev = called
                        .1
                        .replace("\thom-ref\t", "\tother-allele\t")
                        .replace("\thom-alt\t", "\tother-allele\t")
                        .replace("\thet\t", "\tother-allele\t");
                    ("--".into(), ev)
                } else {
                    called.clone()
                });
            }
            if snv {
                out.snv = Some(called);
            }
        }
    }

    /// The indel calls the rows at this column need. Only the built-in engine can feed them:
    /// they depend on how far each read is aligned.
    fn call_indels(&self, c: &Column<'_>, out: &mut PosCalls) {
        let Some(rows) = self.indel.get(&(c.pos + 1)) else {
            return;
        };
        let reads = if c.depth == 0 {
            Vec::new()
        } else {
            call::parse_anchor(c.bases)
        };
        for (key, row) in rows {
            out.indels
                .push((key.clone(), self.call_indel(row, c, &reads)));
        }
    }

    /// One letter per copy: hemizygous genotypes are single unless the doubled style is asked.
    fn letters(&self, g: String) -> String {
        if g == "-" {
            "--".into()
        } else if self.p.hemizygous_style == "double" {
            g.repeat(2)
        } else {
            g
        }
    }

    /// A female has no Y: reads placed there come from X or from repeats.
    fn no_such_copy(&self) -> bool {
        self.chrom == "Y" && self.sex == "female"
    }

    fn call_indel(&self, row: &IndelRow, c: &Column<'_>, reads: &[AnchorRead]) -> Called {
        let p = self.p;
        let haploid = is_haploid(self.chrom, c.pos + 1, self.sex, self.par_x);
        let n = call::count_indel(row, reads, c.spans, c.near, c.near_seq);
        let ploidy = if haploid {
            Ploidy::One {
                min_dp: p.min_dp_hap,
                min_frac: p.hap_min_frac,
            }
        } else {
            Ploidy::Two {
                min_dp: p.min_dp,
                lo: p.het_lo,
                hi: p.het_hi,
            }
        };
        let (mut g, dp, mut st) = call::call_indel(row, &n, ploidy);
        if haploid {
            g = self.letters(g);
        }
        if self.no_such_copy() {
            (g, st) = ("--".into(), "no-Y");
        }
        let of = |x: u32| f64::from(x) / f64::from(dp.max(1));
        let mut flags = vec!["indel"];
        if haploid {
            flags.push("haploid");
        }
        if of(n.other + n.opposite) > p.het_lo {
            flags.push("other-indel");
        }
        if n.shifted > 0 {
            flags.push("shifted");
        }
        if c.capped {
            flags.push("capped");
        }
        let with = |f: fn(&AnchorRead) -> bool| reads.iter().filter(|r| f(r)).count() as u32;
        let ev = evidence(
            c.ref_char.to_ascii_uppercase() as char,
            dp,
            [0; 4],
            n.refn,
            with(|r| matches!(r, AnchorRead::Del(_))),
            with(|r| matches!(r, AnchorRead::Ins(_))),
            of(n.support),
        );
        (g, format!("{ev}\t{st}\t{}", flags.join(",")))
    }

    fn call_snv(&self, pos: u64, col: &Column<'_>) -> (Counts, Called) {
        let p = self.p;
        let refb = col.ref_char.to_ascii_uppercase();
        let rc = refb as char;
        // samtools prints a lone `*` when no base passes the quality limit: that is no read,
        // not a deletion
        let c = if col.depth == 0 {
            Counts::default()
        } else {
            call::parse_bases(col.bases)
        };
        if !b"ACGT".contains(&refb) {
            let ev = evidence(rc, 0, [0; 4], 0, 0, 0, 0.0);
            return (c, ("--".into(), format!("{ev}\tref-N\t")));
        }
        let mut flags: Vec<&str> = Vec::new();
        let (mut g, dp, mut st) = if is_haploid(self.chrom, pos, self.sex, self.par_x) {
            let (a, dp, st) = call::call_haploid(refb, &c, p.min_dp_hap, p.hap_min_frac);
            flags.push("haploid");
            (self.letters(a), dp, st)
        } else {
            call::call_diploid(refb, &c, p.min_dp, p.het_lo, p.het_hi, self.mean)
        };
        if self.no_such_copy() {
            (g, st) = ("--".into(), "no-Y");
        }
        if col.capped {
            flags.push("capped");
        }
        let ev = evidence(
            rc,
            dp,
            [c.a, c.c, c.g, c.t],
            c.r,
            c.del,
            c.ins,
            call::alt_fraction(refb, &c),
        );
        (c, (g, format!("{ev}\t{st}\t{}", flags.join(","))))
    }
}

/// What the built-in engine reads from: opened once per run.
struct Source {
    header: crate::bam::Header,
    bai: crate::bam::Bai,
    fasta: crate::fasta::Fasta,
    /// Where X pairs with Y in the build of this BAM; empty when the build is not known.
    par_x: Vec<(u64, u64)>,
}

impl Source {
    fn open(p: &Params) -> Result<Self> {
        let (header, bai) = qc::open_index(&p.bam)?;
        let fasta = crate::fasta::Fasta::open(Path::new(&p.reference))?;
        let par_x = build_of(&header).par_x;
        Ok(Self {
            header,
            bai,
            fasta,
            par_x,
        })
    }

    /// A chromosome's template rows, checked against its reference bases.
    fn targets(&self, tpl: &Path, chrom: &str) -> Result<(Vec<Target>, Vec<u8>)> {
        let mut targets = read_targets(tpl)?;
        let refseq = self
            .fasta
            .fetch_all(chrom)?
            .with_context(|| format!("chromosome {chrom} is not in the reference FASTA"))?;
        flag_bad_refs(&mut targets, &refseq);
        Ok((targets, refseq))
    }
}

fn native_opts(p: &Params) -> Result<crate::pileup::Opts> {
    Ok(crate::pileup::Opts {
        min_mq: u8::try_from(p.min_mq)?,
        min_bq: u8::try_from(p.min_bq)?,
        max_depth: p.max_depth as usize,
        baq: if p.baq {
            crate::pileup::Baq::Both
        } else {
            crate::pileup::Baq::Off
        },
    })
}

/// 0-based positions of the rows `want` accepts, sorted and unique.
fn site_list(targets: &[Target], want: impl Fn(&Target) -> bool) -> Vec<u64> {
    let mut v: Vec<u64> = targets
        .iter()
        .filter(|t| t.pos > 0 && t.refused().is_none() && want(t))
        .map(|t| t.pos - 1)
        .collect();
    v.sort_unstable();
    v.dedup();
    v
}

/// For each place with an indel row: the stretch of the reference in which the pileup lists the
/// other indels of the reads (the widest stretch of the rows there). Sorted by place, 0-based.
fn near_windows(targets: &[Target], refseq: &[u8]) -> Vec<(u64, i64, i64)> {
    let mut at: BTreeMap<u64, (i64, i64)> = BTreeMap::new();
    for t in targets
        .iter()
        .filter(|t| t.pos > 0 && t.refused().is_none())
    {
        if let Kind::Indel(a) = &t.kind
            && let Some((r, alts)) = a.split_once('\t')
            && let Some(row) = IndelRow::new(r, alts, t.pos - 1, refseq)
        {
            let (s, e) = row.stretch();
            let w = at.entry(t.pos - 1).or_insert((s, e));
            *w = (w.0.min(s), w.1.max(e));
        }
    }
    at.into_iter().map(|(p, (s, e))| (p, s, e)).collect()
}

/// Genotype one chromosome with `samtools mpileup` (the BAQ path). Indel rows always go through
/// the built-in pileup: samtools' text does not say how far a read is aligned, and BAQ lowers
/// base qualities exactly around indels.
#[allow(clippy::too_many_arguments)]
fn genotype_chrom_samtools(
    p: &Params,
    src: &Source,
    chrom: &str,
    tpl: &Path,
    part: &Path,
    spart: &Path,
    sex: &str,
    mean: Option<f64>,
) -> Result<BTreeMap<&'static str, u64>> {
    let (targets, refseq) = src.targets(tpl, chrom)?;
    let caller = SiteCaller::new(p, chrom, sex, mean, &targets, &refseq, &src.par_x);
    let mut calls: HashMap<u64, PosCalls> = HashMap::with_capacity(targets.len());
    // With BAQ the reads that carry a deletion can fall under the quality limit, and the base
    // next to them would pass for a homozygote: those no-calls come from the built-in pileup too.
    let mut hidden: HashMap<u64, PosCalls> = HashMap::new();
    let sites = site_list(&targets, |t| p.baq || matches!(t.kind, Kind::Indel(_)));
    if !sites.is_empty() {
        let job = crate::native::Job {
            chrom: chrom.to_string(),
            sites,
            near: near_windows(&targets, &refseq),
            refseq: Some(refseq),
            extra: (),
        };
        crate::native::run(
            Path::new(&p.bam),
            &src.header,
            &src.bai,
            crate::pileup::Opts {
                baq: crate::pileup::Baq::Off,
                ..native_opts(p)?
            },
            [Ok(job)],
            &CANCEL,
            &mut |_, c| {
                caller.call_indels(c, calls.entry(c.pos + 1).or_default());
                if p.baq {
                    let mut b = PosCalls::default();
                    caller.call_bases(c, &mut b);
                    if [&b.snv, &b.mixed].into_iter().flatten().any(under_indel) {
                        hidden.insert(c.pos + 1, b);
                    }
                }
            },
            &mut |_, _| Ok(()),
        )?;
    }
    let bases = site_list(&targets, Target::is_base);
    if !bases.is_empty() {
        // samtools wants the name the BAM itself uses (`chr1` for `1`)
        let bam_chrom = src
            .header
            .tid(chrom)
            .map_or(chrom, |t| src.header.refs[t].0.as_str());
        base_calls_samtools(p, chrom, bam_chrom, part, &bases, &caller, &mut calls)?;
    }
    keep_hidden(&mut calls, hidden);
    write_parts(chrom, &targets, &calls, part, spart)
}

/// The base no-calls the plain pileup made because of an indel replace what the BAQ pileup
/// says at the same rows.
fn keep_hidden(calls: &mut HashMap<u64, PosCalls>, hidden: HashMap<u64, PosCalls>) {
    for (pos, b) in hidden {
        let e = calls.entry(pos).or_default();
        for (to, from) in [(&mut e.snv, b.snv), (&mut e.mixed, b.mixed)] {
            if from.as_ref().is_some_and(under_indel) {
                *to = from;
            }
        }
    }
}

/// Is this base call a no-call because of an indel at the site?
fn under_indel(c: &Called) -> bool {
    matches!(c.1.split('\t').nth(10), Some("deletion" | "other-allele"))
}

/// `samtools mpileup` over the listed 0-based positions of one chromosome.
fn base_calls_samtools(
    p: &Params,
    chrom: &str,
    bam_chrom: &str,
    part: &Path,
    sites: &[u64],
    caller: &SiteCaller<'_>,
    calls: &mut HashMap<u64, PosCalls>,
) -> Result<()> {
    let tfile = part.with_extension("targets");
    {
        let mut w = BufWriter::new(File::create(&tfile)?);
        for s in sites {
            writeln!(w, "{bam_chrom}\t{}", s + 1)?;
        }
        w.flush()?;
    }
    let (mq, bq, md) = (
        p.min_mq.to_string(),
        p.min_bq.to_string(),
        p.max_depth.to_string(),
    );
    let tf = tfile.to_string_lossy().into_owned();
    let mut args = vec![
        "mpileup",
        "-f",
        &p.reference,
        "-l",
        &tf,
        "-r",
        bam_chrom,
        "-q",
        &mq,
        "-Q",
        &bq,
        "-d",
        &md,
    ];
    if !p.baq {
        args.push("-B");
    }
    args.push(&p.bam);
    let errf = tempfile_in(
        part.parent().unwrap_or(Path::new(".")),
        &format!("_err_{chrom}"),
    )?;
    let mut child = cmd(&p.samtools)
        .args(&args)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(errf.try_clone()?)
        .spawn()
        .with_context(|| format!("cannot start {}", p.samtools))?;
    let mut rd = BufReader::with_capacity(1 << 20, child.stdout.take().expect("stdout"));
    let mut line = Vec::new();
    loop {
        if CANCEL.load(Ordering::Relaxed) {
            let _ = child.kill();
            let _ = child.wait();
            bail!("cancelled");
        }
        line.clear();
        if rd.read_until(b'\n', &mut line)? == 0 {
            break;
        }
        let l = line.strip_suffix(b"\n").unwrap_or(&line);
        let mut it = l.split(|&b| b == b'\t');
        let num = |b: &[u8]| std::str::from_utf8(b).ok()?.parse::<u64>().ok();
        let (Some(_), Some(ps), Some(rb), Some(dp), Some(bases)) =
            (it.next(), it.next(), it.next(), it.next(), it.next())
        else {
            continue;
        };
        let (Some(pos @ 1..), Some(depth)) = (num(ps), num(dp)) else {
            continue;
        };
        let depth = depth as usize;
        let col = Column {
            pos: pos - 1,
            ref_char: rb.first().copied().unwrap_or(b'N'),
            depth,
            bases,
            spans: &[],
            // samtools does not report the reads its cap drops: a full column is the only sign
            capped: p.max_depth > 0 && depth >= p.max_depth as usize,
            baq: p.baq,
            near: &[],
            near_seq: &[],
        };
        caller.call_bases(&col, calls.entry(pos).or_default());
    }
    let status = child.wait()?;
    let _ = fs::remove_file(&tfile);
    if !status.success() {
        bail!(
            "samtools mpileup failed on chr{chrom} ({status}): {}",
            read_stderr(errf)
        );
    }
    drop(errf);
    let _ = fs::remove_file(
        part.parent()
            .unwrap_or(Path::new("."))
            .join(format!("_err_{chrom}")),
    );
    Ok(())
}

/// Write one chromosome's genotype and evidence parts atomically; returns status counts.
fn write_parts(
    chrom: &str,
    targets: &[Target],
    calls: &HashMap<u64, PosCalls>,
    part: &Path,
    spart: &Path,
) -> Result<BTreeMap<&'static str, u64>> {
    let mut grand: BTreeMap<&'static str, u64> = BTreeMap::new();
    let (tmp, stmp) = (
        part.with_extension("tsv.part"),
        spart.with_extension("tsv.part"),
    );
    {
        let mut fh = BufWriter::with_capacity(1 << 20, File::create(&tmp)?);
        let mut sh = BufWriter::with_capacity(1 << 20, File::create(&stmp)?);
        let none = |st: &str| ("--".to_string(), no_evidence(st));
        for t in targets {
            let fixed;
            let (g, ev) = if let Some(why) = t.refused() {
                fixed = none(why);
                &fixed
            } else if let Some(c) = calls.get(&t.pos).and_then(|c| c.for_target(t)) {
                c
            } else {
                fixed = none("uncovered");
                &fixed
            };
            let mut tail = ev.split('\t').skip(10);
            let (st, flags) = (tail.next().unwrap_or(""), tail.next().unwrap_or(""));
            let reason = NO_CALL_REASONS.iter().find(|(k, _)| *k == st).map(|r| r.0);
            let called = match st {
                "hom-ref" => Some("hom-ref"),
                "het" => Some("het"),
                "hom-alt" => Some("hom-alt"),
                _ => None,
            };
            debug_assert_eq!(called.is_none(), g == "--", "{ev}");
            *grand.entry(called.unwrap_or("nocall")).or_default() += 1;
            if let Some(r) = reason {
                *grand.entry(r).or_default() += 1;
            }
            if flags.split(',').any(|f| f == "capped") {
                *grand.entry("capped").or_default() += 1;
            }
            writeln!(fh, "{}\t{chrom}\t{}\t{g}", t.rsid, t.pos)?;
            let own = match (t.own_nocall, flags.is_empty()) {
                (false, _) => "",
                (true, true) => "template-nocall",
                (true, false) => ",template-nocall",
            };
            if t.own_nocall {
                *grand.entry("template-nocall").or_default() += 1;
            }
            writeln!(
                sh,
                "{chrom}\t{}\t{}\t{}\t{ev}{own}",
                t.pos,
                t.rsid,
                if t.is_base() { "S" } else { "I" }
            )?;
        }
        fh.flush()?;
        sh.flush()?;
    }
    fs::rename(&tmp, part)?;
    fs::rename(&stmp, spart)?;
    *grand.entry("_sites").or_default() += targets.len() as u64;
    Ok(grand)
}

/// Genotype every chromosome in `todo` with the native engine in one pass over the BAM.
/// `done` is told about each finished chromosome (name, status counts, seconds).
#[allow(clippy::too_many_arguments)]
fn genotype_native(
    p: &Params,
    src: &Source,
    todo: &[String],
    tpl: &Path,
    parts: &Path,
    sex: &str,
    cov: &qc::Coverage,
    done: &mut dyn FnMut(&str, BTreeMap<&'static str, u64>, f64),
) -> Result<()> {
    let bam = Path::new(&p.bam);
    let (header, bai) = (&src.header, &src.bai);
    // BAM order, so the pass never seeks backwards.
    let mut order: Vec<(usize, String)> = todo
        .iter()
        .map(|c| {
            header
                .tid(c)
                .map(|t| (t, c.clone()))
                .with_context(|| format!("chromosome {c} is not in the BAM header"))
        })
        .collect::<Result<_>>()?;
    order.sort();
    let opts = native_opts(p)?;
    // Prepare the next chromosome (targets + reference) while this one is piled up.
    let (tx, rx) = std::sync::mpsc::sync_channel::<Result<crate::native::Job<Vec<Target>>>>(1);
    let tpl_dir = tpl.to_path_buf();
    let names: Vec<String> = order.into_iter().map(|(_, c)| c).collect();
    std::thread::scope(|scope| -> Result<()> {
        // Owned by this closure, so it is dropped when an error leaves it: only then does a
        // waiting `send` in the preparing thread fail and let the scope end. Kept outside, it
        // turned every engine error into a program that hangs for ever.
        let rx = rx;
        scope.spawn(move || {
            for c in names {
                let job = src.targets(&tpl_dir.join(format!("chr{c}.tsv")), &c).map(
                    |(targets, refseq)| crate::native::Job {
                        chrom: c,
                        sites: site_list(&targets, |_| true),
                        near: near_windows(&targets, &refseq),
                        refseq: Some(refseq),
                        extra: targets,
                    },
                );
                let stop = job.is_err();
                if tx.send(job).is_err() || stop {
                    return;
                }
            }
        });
        let calls: RefCell<HashMap<u64, PosCalls>> = RefCell::new(HashMap::new());
        let hidden: RefCell<HashMap<u64, PosCalls>> = RefCell::new(HashMap::new());
        let caller: RefCell<Option<SiteCaller<'_>>> = RefCell::new(None);
        let t0 = Cell::new(Instant::now());
        crate::native::run(
            bam,
            header,
            bai,
            opts,
            rx.iter().inspect(|_| t0.set(Instant::now())),
            &CANCEL,
            &mut |job, col| {
                let mut c = caller.borrow_mut();
                let c = c.get_or_insert_with(|| {
                    let mean = if p.spike_guard {
                        cov.depth(&job.chrom)
                    } else {
                        None
                    };
                    let refseq = job.refseq.as_deref().unwrap_or_default();
                    SiteCaller::new(
                        p,
                        chrom_static(&job.chrom),
                        sex,
                        mean,
                        &job.extra,
                        refseq,
                        &src.par_x,
                    )
                });
                let mut calls = calls.borrow_mut();
                let out = calls.entry(col.pos + 1).or_default();
                if !p.baq {
                    c.call_bases(col, out);
                    c.call_indels(col, out);
                } else if col.baq {
                    c.call_bases(col, out);
                } else {
                    // Indel rows are read without BAQ, which lowers the qualities right
                    // around indels. For the same reason a base that the plain pileup
                    // refuses because of an indel stays refused: with BAQ the reads that
                    // carry the indel can fall under the quality limit, and the base next
                    // to them would pass for a homozygote.
                    c.call_indels(col, out);
                    let mut b = PosCalls::default();
                    c.call_bases(col, &mut b);
                    if [&b.snv, &b.mixed].into_iter().flatten().any(under_indel) {
                        hidden.borrow_mut().insert(col.pos + 1, b);
                    }
                }
            },
            &mut |job, _stats| {
                *caller.borrow_mut() = None;
                keep_hidden(&mut calls.borrow_mut(), hidden.take());
                let g = write_parts(
                    &job.chrom,
                    &job.extra,
                    &calls.borrow(),
                    &parts.join(format!("chr{}.tsv", job.chrom)),
                    &parts.join(format!("chr{}.sites.tsv", job.chrom)),
                )?;
                calls.borrow_mut().clear();
                done(&job.chrom, g, t0.get().elapsed().as_secs_f64());
                Ok(())
            },
        )
    })
}

/// Chromosome names live for the whole run; `CHROMS` gives a `'static` copy.
fn chrom_static(c: &str) -> &'static str {
    CHROMS.iter().find(|(n, _)| *n == c).map_or("?", |(n, _)| n)
}

fn tempfile_in(dir: &Path, name: &str) -> Result<File> {
    Ok(fs::OpenOptions::new()
        .read(true)
        .write(true)
        .create(true)
        .truncate(true)
        .open(dir.join(name))?)
}

#[derive(Debug)]
pub struct Summary {
    pub n_targets: u64,
    pub written: u64,
    pub nocall: u64,
    pub grand: BTreeMap<&'static str, u64>,
    pub reused: usize,
    pub sex: String,
    pub sex_source: String,
    pub build: String,
    pub secs: f64,
    pub out: String,
    pub sites: Option<String>,
}

#[allow(clippy::too_many_lines)]
pub fn run_extract(p: &Params) -> Result<Summary> {
    let t0 = Instant::now();
    CANCEL.store(false, Ordering::Relaxed);
    p.check()?;
    guard_output(p)?;
    let work: PathBuf = p.work_dir.clone().map_or_else(
        || {
            std::path::absolute(&p.out)
                .ok()
                .and_then(|a| a.parent().map(Path::to_path_buf))
                .unwrap_or_else(|| ".".into())
        },
        PathBuf::from,
    );
    let (parts, tpl) = (work.join("_parts"), work.join("_tpl"));
    fs::create_dir_all(&parts)?;
    let _lock = lock_folder(&parts)?;
    log!("Pre-flight: indexes, BAM build, reference ...");
    let info = preflight(p)?;
    log!("BAM build: {}", info.build);
    let params = json!({
        "min_bq": p.min_bq, "min_mq": p.min_mq, "min_dp": p.min_dp, "min_dp_hap": p.min_dp_hap,
        "max_depth": p.max_depth, "het_lo": p.het_lo, "het_hi": p.het_hi, "hap_min_frac": p.hap_min_frac,
        "spike_guard": p.spike_guard, "spike_fold": SPIKE_FOLD, "spike_af": [SPIKE_AF.0, SPIKE_AF.1],
        "hemizygous_style": p.hemizygous_style, "snv_only": p.snv_only, "baq": p.baq,
        "chroms": p.chroms.as_ref().map(|c| c.join(",")), "limit": p.limit,
        "call_rules": [CALL_RULES, INDEL_FLANK], "indel_gap": call::INDEL_GAP,
    });
    let st_ver = match p.engine {
        Engine::Native => format!("native pileup (samtools/htslib 1.24 mpileup rules) {VERSION}"),
        Engine::Samtools => tool_version(&p.samtools),
    };
    let key = json!({"engine": VERSION, "pileup": st_ver, "bam": stat(&p.bam), "ref": stat(&p.reference),
        "template": stat(&p.template), "params": params, "sex_override": p.sex});
    let mhash = fnv64(&key.to_string());
    let mpath = parts.join("run_manifest.json");
    let prev: Option<serde_json::Value> = fs::read_to_string(&mpath)
        .ok()
        .and_then(|s| serde_json::from_str(&s).ok());
    let reuse = p.resume && prev.as_ref().is_some_and(|v| v["hash"] == mhash);
    if p.resume && !reuse {
        log!(
            "--resume: existing parts cannot be reused ({}); re-genotyping everything.",
            if prev.is_none() {
                "no run manifest from a previous run"
            } else {
                "parameters/template/tools differ from the previous run"
            }
        );
    }
    if !reuse {
        // The manifest vouches for the files in `_parts` and `_tpl`, so it goes first: if this
        // run is stopped half-way, a later --resume of the previous settings must not take the
        // files left here for its own.
        if mpath.exists() {
            fs::remove_file(&mpath)
                .with_context(|| format!("cannot replace {}", mpath.display()))?;
        }
        for e in fs::read_dir(&parts)?.flatten() {
            if e.file_name().to_string_lossy().starts_with("chr") {
                fs::remove_file(e.path())
                    .with_context(|| format!("cannot remove {}", e.path().display()))?;
            }
        }
    }
    // Sex first: it needs only the index, and an ambiguous call must stop the run before a
    // long template pass, not after it. It matters only when X or Y sites are genotyped.
    log!("Depth model + sex (idxstats + read sample) ...");
    let cov = depth_model(p)?;
    let needs_sex = p
        .chroms
        .as_ref()
        .is_none_or(|c| c.iter().any(|x| x == "X" || x == "Y"));
    let (sex, sex_source) = if let Some(s) = &p.sex {
        (s.clone(), "user-specified".to_string())
    } else if cov.sex == "ambiguous" && needs_sex {
        bail!(
            "Genetic sex is ambiguous from coverage (X={:.2}, Y={:.2}); pass --sex male|female explicitly.",
            cov.x_ratio,
            cov.y_ratio
        );
    } else if cov.sex == "ambiguous" {
        (
            "unknown".to_string(),
            format!(
                "ambiguous from coverage (X={:.2}x, Y={:.2}x), not needed: no X/Y sites requested",
                cov.x_ratio, cov.y_ratio
            ),
        )
    } else {
        (
            cov.sex.clone(),
            format!(
                "auto-detected from idxstats: X={:.2}x, Y={:.2}x autosomal depth, confidence {}",
                cov.x_ratio, cov.y_ratio, cov.sex_conf
            ),
        )
    };
    log!("Sex for hemizygous calling: {sex} ({sex_source})");
    let prev_counts: Option<BTreeMap<String, u64>> = prev
        .as_ref()
        .filter(|_| reuse)
        .and_then(|v| serde_json::from_value(v["template_counts"].clone()).ok());
    let counts = if let Some(c) = prev_counts
        .filter(|c| !c.is_empty() && c.keys().all(|k| tpl.join(format!("chr{k}.tsv")).exists()))
    {
        log!(
            "Template unchanged since last run: reusing prepared {} sites across {} chromosomes.",
            commas(c.values().sum()),
            c.len()
        );
        c
    } else {
        log!("Preparing template (streaming to disk): {}", p.template);
        let _ = fs::remove_dir_all(&tpl);
        let (c, n, skipped) = prepare_template(p, &tpl)?;
        log!("{} target sites across {} chromosomes.", commas(n), c.len());
        if !skipped.is_empty() {
            let mut v: Vec<_> = skipped.iter().collect();
            v.sort_by(|a, b| b.1.cmp(a.1));
            let shown: Vec<String> = v
                .iter()
                .take(6)
                .map(|(k, n)| format!("{k}={}", commas(**n)))
                .collect();
            log!(
                "Skipped {} sites (non-SNV / non-primary contigs: {}).",
                commas(skipped.values().sum()),
                shown.join(", ")
            );
        }
        c
    };
    let n_targets: u64 = counts.values().sum();
    if n_targets == 0 {
        bail!(
            "Template produced 0 target sites on primary contigs (wrong file, wrong chromosome names, or --chroms filter?)."
        );
    }
    let ordered: Vec<String> = CHROMS
        .iter()
        .map(|c| c.0.to_string())
        .filter(|c| counts.contains_key(c))
        .collect();
    let missing_chroms: Vec<String> = p
        .chroms
        .as_ref()
        .map(|cs| {
            cs.iter()
                .filter(|c| !counts.contains_key(*c))
                .cloned()
                .collect()
        })
        .unwrap_or_default();
    if !missing_chroms.is_empty() {
        log!(
            "WARNING: requested chromosome(s) {} have no sites in the template: they are not in the output.",
            missing_chroms.join(",")
        );
    }
    let ref_check = check_template_ref(p, &tpl, &ordered)?;
    match &ref_check {
        Some(r) => {
            log!("Template REF check: {}", r.text());
            if r.mismatched > 0 && !r.wrong_build() {
                log!(
                    "WARNING: {} of {} template rows name a REF base the reference does not have there: wrong build or wrong position? They will be no-calls.",
                    r.mismatched,
                    r.checked
                );
            }
            if r.wrong_build() {
                if p.force_build {
                    log!(
                        "WARNING: the template does not match the reference build; continuing because of --force-build."
                    );
                } else {
                    bail!(
                        "The template's REF alleles disagree with the reference FASTA ({}): the template is for another genome build (e.g. a GRCh38 dbSNP with a GRCh37 BAM), so every genotype would sit at the wrong place and carry the wrong rsID. Use the template that matches the reference, or --force-build to proceed anyway.",
                        r.text()
                    );
                }
            }
        }
        None => log!("Template REF check: not possible (the template carries no REF alleles)."),
    }
    let mut todo = Vec::new();
    for c in &ordered {
        if reuse
            && parts.join(format!("chr{c}.tsv")).exists()
            && parts.join(format!("chr{c}.sites.tsv")).exists()
        {
            log!("chr{c}: finished part matches manifest: reusing.");
        } else {
            todo.push(c.clone());
        }
    }
    fs::write(
        &mpath,
        serde_json::to_string_pretty(
            &json!({"hash": mhash, "key": key, "template_counts": counts, "engine": VERSION}),
        )?,
    )?;
    let src = Source::open(p)?;
    let done = AtomicUsize::new(0);
    let grand = Mutex::new(BTreeMap::<&'static str, u64>::new());
    let record = |c: &str, g: BTreeMap<&'static str, u64>, secs: f64| {
        let n = done.fetch_add(1, Ordering::Relaxed) + 1;
        let nc = g.get("nocall").copied().unwrap_or(0);
        let mut extra = Vec::new();
        for k in NO_CALL_REASONS.iter().map(|r| r.0).chain(["capped"]) {
            if let Some(v) = g.get(k).filter(|v| **v > 0) {
                extra.push(format!("{} {k}", commas(*v)));
            }
        }
        log!(
            "({n}/{}) chr{c} done: {} called, {} no-call{} ({secs:.0}s)",
            todo.len(),
            commas(g.get("_sites").copied().unwrap_or(0) - nc),
            commas(nc),
            if extra.is_empty() {
                String::new()
            } else {
                format!(" ({})", extra.join(", "))
            },
        );
        let mut gm = grand.lock().expect("lock");
        for (k, v) in g {
            *gm.entry(k).or_default() += v;
        }
    };
    // the threads that actually ran, for the header and provenance
    let (threads_used, threads_kind) = match p.engine {
        Engine::Native => (
            rayon::current_num_threads(),
            "native engine inflate threads",
        ),
        Engine::Samtools => (
            p.threads.max(1).min(todo.len().max(1)),
            "parallel samtools workers",
        ),
    };
    if p.engine == Engine::Native {
        log!(
            "Genotyping {} chromosomes in one pass over the BAM (native engine, {} inflate threads)...",
            todo.len(),
            threads_used
        );
        genotype_native(
            p,
            &src,
            &todo,
            &tpl,
            &parts,
            &sex,
            &cov,
            &mut |c, g, secs| {
                record(c, g, secs);
            },
        )?;
    } else {
        let threads = p.threads.max(1).min(todo.len().max(1));
        log!(
            "Genotyping {} chromosomes, {threads} parallel samtools workers...",
            todo.len()
        );
        // biggest chromosomes first so the tail is short
        let mut sched = todo.clone();
        sched.sort_by_key(|c| std::cmp::Reverse(counts[c]));
        // Plain threads, not rayon workers: the built-in engine inflates on the rayon pool, and
        // a pool whose every worker waits for that inflate would wait for ever.
        let next = AtomicUsize::new(0);
        let failed: Mutex<Option<anyhow::Error>> = Mutex::new(None);
        std::thread::scope(|scope| {
            for _ in 0..threads {
                scope.spawn(|| {
                    while !CANCEL.load(Ordering::Relaxed)
                        && let Some(c) = sched.get(next.fetch_add(1, Ordering::Relaxed))
                    {
                        let t = Instant::now();
                        let mean = if p.spike_guard { cov.depth(c) } else { None };
                        match genotype_chrom_samtools(
                            p,
                            &src,
                            c,
                            &tpl.join(format!("chr{c}.tsv")),
                            &parts.join(format!("chr{c}.tsv")),
                            &parts.join(format!("chr{c}.sites.tsv")),
                            &sex,
                            mean,
                        ) {
                            Ok(g) => record(c, g, t.elapsed().as_secs_f64()),
                            Err(e) => {
                                // the first error is the cause; the others are its echo
                                failed.lock().expect("lock").get_or_insert(e);
                                CANCEL.store(true, Ordering::Relaxed);
                            }
                        }
                    }
                });
            }
        });
        if let Some(e) = failed.into_inner().expect("lock") {
            return Err(e);
        }
    }
    if CANCEL.load(Ordering::Relaxed) {
        bail!("cancelled");
    }
    let mut grand = grand.into_inner().expect("lock");
    grand.remove("_sites");
    let sites = p.emit_sites.then(|| format!("{}.sites.tsv.gz", p.out));
    let fai = fs::read(format!("{}.fai", p.reference))
        .map(|b| fnv64(&String::from_utf8_lossy(&b)))
        .unwrap_or_default();
    let spc: Vec<String> = ordered
        .iter()
        .map(|c| format!("{c}:{}", counts[c]))
        .collect();
    let date = chrono::Local::now()
        .format("%Y-%m-%d %H:%M:%S %z")
        .to_string();
    let bs = stat(&p.bam);
    let rs = stat(&p.reference);
    let ts = stat(&p.template);
    let sz = |v: &serde_json::Value| commas(v["size"].as_u64().unwrap_or(0));
    let spike = if p.spike_guard {
        format!(
            ">={SPIKE_FOLD}x chrom mean depth & AF {}-{} -> no-call",
            SPIKE_AF.0, SPIKE_AF.1
        )
    } else {
        "off".into()
    };
    let hdr = [
        format!("# This data file generated by OpaqsBamExtractor {VERSION} at: {date}"),
        "#".into(),
        "# Raw genotype data re-called directly from aligned reads (plus-strand).".into(),
        format!(
            "# BAM: {} ({} bytes, {} contigs)",
            p.bam,
            sz(&bs),
            info.n_contigs
        ),
        format!("# Reference build: {}", info.build),
        format!(
            "# Reference FASTA: {} ({} bytes; .fai fnv64 {fai})",
            p.reference,
            sz(&rs)
        ),
        format!(
            "# Template: {} ({} bytes, mtime {}); {} sites{}",
            p.template,
            sz(&ts),
            ts["mtime"].as_str().unwrap_or("?"),
            commas(n_targets),
            if p.snv_only {
                " (SNV only)"
            } else {
                " (indels included)"
            }
        ),
        format!(
            "# Chromosomes in template: {}{}",
            spc.join(", "),
            if counts.contains_key("MT") {
                ""
            } else {
                "  [no MT sites in template]"
            }
        ) + &if missing_chroms.is_empty() {
            String::new()
        } else {
            format!(
                "  [requested but absent from the template: {}]",
                missing_chroms.join(",")
            )
        },
        match p.engine {
            Engine::Native => format!("# Tools: {st_ver}; OpaqsBamExtractor {VERSION} (Rust)"),
            Engine::Samtools => format!(
                "# Tools: {st_ver} ({}); OpaqsBamExtractor {VERSION} (Rust)",
                p.samtools
            ),
        },
        format!(
            "# Parameters: min_base_q={} min_mapq={} min_depth={} min_depth_hemizygous={} max_depth={} het_alt_fraction_band={}-{} hemizygous_min_fraction={} spike_guard={spike} baq={} hemizygous_style={} threads={threads_used} ({threads_kind}) chroms={} limit={}",
            p.min_bq,
            p.min_mq,
            p.min_dp,
            p.min_dp_hap,
            p.max_depth,
            p.het_lo,
            p.het_hi,
            p.hap_min_frac,
            if p.baq { "on" } else { "off" },
            p.hemizygous_style,
            p.chroms.as_ref().map_or("all".into(), |c| c.join(",")),
            p.limit.map_or("none".into(), |l| l.to_string())
        ),
        format!(
            "# Template REF check: {}",
            ref_check.as_ref().map_or(
                "not possible (the template carries no REF alleles)".to_string(),
                RefCheck::text
            )
        ),
        format!(
            "# Sex used for ploidy: {sex} ({sex_source}); PAR of X: {}",
            if info.par_x.is_empty() {
                "not known for this build (in a male all of X is read as one copy)".to_string()
            } else {
                info.par_x
                    .iter()
                    .map(|(a, b)| format!("X:{a}-{b}"))
                    .collect::<Vec<_>>()
                    .join(", ")
            }
        ),
        format!(
            "# Per-site evidence (depth, allele counts, AF, status, flags): {}",
            sites
                .as_ref()
                .map_or("not written (--no-sites)".to_string(), |s| file_name(s))
        ),
        format!(
            "# Genotype conventions: diploid = two letters, alphabetical; hemizygous (MT, male Y, male non-PAR X) = single letter{}; '--' = no-call, with the reason in the evidence file's status column.",
            if p.hemizygous_style == "double" {
                " doubled"
            } else {
                ""
            }
        ),
        if p.snv_only {
            "# Indel rows: not requested.".to_string()
        } else {
            format!(
                "# Indel rows: I = a copy with one of the row's listed insertions (D = without); for a row whose first ALT is a deletion, D = a copy with a listed deletion (I = without). A read without an indel counts only when it is aligned {INDEL_FLANK} bases beyond the repeat on both sides. A share just below the two-copy limit that one copy would hardly ever show is a no-call (ambiguous)."
            )
        },
        format!(
            "# Limitations: SNV genotypes come from allele-fraction thresholds on filtered pileup counts, not a likelihood model; indel (I/D) calls come from the alignment as it is, without local realignment. Measured on GIAB HG002 chr22 (60x, high-confidence regions, not used for tuning): 0.07 % of SNV calls wrong; indel calls wrong: 0.06 % where none is carried, about 1 % where one or two copies are carried. Outside such regions and at lower depth expect more. Not for clinical use. {}; The regions where X pairs with Y are known for GRCh37 and GRCh38 only; the accuracy figures were measured on GRCh37 data.",
            if p.max_depth == 0 {
                "Pileup depth is not capped (--max-depth 0)".to_string()
            } else {
                format!(
                    "Pileup depth is capped at {} reads/site (capped sites are flagged in the evidence file)",
                    p.max_depth
                )
            }
        ),
        "#".into(),
        "# rsid\tchromosome\tposition\tgenotype".into(),
    ];
    // Each output goes to a `.part` file and is renamed only when complete, so a crash, a
    // full disk or a Stop never leaves a cut file that looks like a finished result.
    let part = |f: &str| format!("{f}.part");
    log!("Writing {} ...", p.out);
    let (mut written, mut nocall) = (0u64, 0u64);
    {
        let mut out = BufWriter::with_capacity(
            1 << 20,
            File::create(part(&p.out)).with_context(|| format!("cannot write {}", part(&p.out)))?,
        );
        for l in &hdr {
            writeln!(out, "{l}")?;
        }
        let mut buf = Vec::new();
        for c in &ordered {
            let mut rd =
                BufReader::with_capacity(1 << 20, File::open(parts.join(format!("chr{c}.tsv")))?);
            loop {
                buf.clear();
                if rd.read_until(b'\n', &mut buf)? == 0 {
                    break;
                }
                written += 1;
                nocall += u64::from(buf.trim_ascii_end().ends_with(b"--"));
                out.write_all(&buf)?;
            }
        }
        out.flush()?;
    }
    if written != n_targets {
        bail!(
            "internal check failed: {written} rows were assembled for {n_targets} template rows. Nothing was replaced; run again without --resume."
        );
    }
    if let Some(s) = &sites {
        log!("Writing {s} ...");
        let mut gz = flate2::write::GzEncoder::new(
            BufWriter::with_capacity(
                1 << 20,
                File::create(part(s)).with_context(|| format!("cannot write {}", part(s)))?,
            ),
            flate2::Compression::new(6),
        );
        gz.write_all(
            b"# OpaqsBamExtractor per-site evidence; joins the 23andMe file on chrom+pos\n",
        )?;
        gz.write_all(SITES_HEADER.as_bytes())?;
        for c in &ordered {
            let mut f = File::open(parts.join(format!("chr{c}.sites.tsv")))?;
            let mut b = Vec::new();
            f.read_to_end(&mut b)?;
            gz.write_all(&b)?;
        }
        gz.finish()?.flush()?;
    }
    let prov = json!({
        "engine_version": VERSION, "engine": "rust", "date": date,
        "bam": {"stat": bs, "n_contigs": info.n_contigs},
        "reference": {"stat": rs, "build": info.build, "fai_fnv64": fai},
        "template": {"stat": ts, "n_sites": n_targets, "sites_per_chrom": counts},
        "tools": {"pileup": st_ver, "samtools_path": (p.engine == Engine::Samtools).then_some(&p.samtools)}, "parameters": params,
        "threads": threads_used, "threads_kind": threads_kind,
        "template_ref_check": ref_check.as_ref().map(|r| json!({"chrom": r.chrom, "checked": r.checked, "mismatched": r.mismatched})),
        "chroms_requested_without_sites": missing_chroms,
        "sex": {"value": sex, "source": sex_source, "x_ratio": cov.x_ratio, "y_ratio": cov.y_ratio},
        "depth_model": cov.per_chrom.iter().map(|(c, d)| (c.clone(), json!((d * 10.0).round() / 10.0))).collect::<serde_json::Map<_, _>>(),
        "sites_file": sites.as_deref().map(file_name),
        "resume_reused_chroms": ordered.iter().filter(|c| !todo.contains(c)).collect::<Vec<_>>(),
        "run_manifest_hash": mhash,
        "output": {"path": p.out, "genotype_lines": written, "no_calls": nocall, "status_counts_this_run": grand},
    });
    let prov_path = format!("{}.provenance.json", p.out);
    fs::write(part(&prov_path), serde_json::to_string_pretty(&prov)?)?;
    // evidence first, provenance last: the set is complete once the provenance is in place
    if let Some(s) = &sites {
        fs::rename(part(s), s).with_context(|| format!("cannot write {s}"))?;
    } else {
        let stale = format!("{}.sites.tsv.gz", p.out);
        if Path::new(&stale).exists() {
            log!("Removing {stale} from an earlier run (this run writes no evidence file).");
            let _ = fs::remove_file(&stale);
        }
    }
    fs::rename(part(&p.out), &p.out).with_context(|| format!("cannot write {}", p.out))?;
    fs::rename(part(&prov_path), &prov_path)
        .with_context(|| format!("cannot write {prov_path}"))?;
    Ok(Summary {
        n_targets,
        written,
        nocall,
        grand,
        reused: ordered.len() - todo.len(),
        sex,
        sex_source,
        build: info.build,
        secs: t0.elapsed().as_secs_f64(),
        out: p.out.clone(),
        sites,
    })
}

fn file_name(s: &str) -> String {
    Path::new(s)
        .file_name()
        .map_or_else(|| s.to_string(), |f| f.to_string_lossy().into_owned())
}

pub fn format_summary(s: &Summary) -> String {
    let b = |k: &str| s.grand.get(k).copied().unwrap_or(0);
    let base = (b("hom-ref") + b("het") + b("hom-alt") + b("nocall")).max(1) as f64;
    let called = s.written - s.nocall;
    let pc = |k: &str| 100.0 * b(k) as f64 / base;
    let mut l = vec![
        "=".repeat(70),
        "  OpaqsBamExtractor EXTRACTION SUMMARY".into(),
        "=".repeat(70),
        format!("  Output            : {}", s.out),
        format!(
            "  Evidence / prov.  : {}  /  {}.provenance.json",
            s.sites.as_deref().map_or("(sites off)".into(), file_name),
            file_name(&s.out)
        ),
        format!("  BAM build         : {}", s.build),
        format!("  Template rows     : {}", commas(s.n_targets)),
        format!("  Genotypes written : {}", commas(s.written)),
        format!(
            "  Call rate         : {:.2}%  ({} called, {} no-call)",
            100.0 * called as f64 / s.written.max(1) as f64,
            commas(called),
            commas(s.nocall)
        ),
        format!("  Sex (hemizygous)  : {} ({})", s.sex, s.sex_source),
        format!(
            "  Call breakdown{}:",
            if s.reused > 0 {
                " (chromosomes genotyped this run)"
            } else {
                ""
            }
        ),
        format!(
            "    hom-ref : {:>12}  ({:5.1}%)",
            commas(b("hom-ref")),
            pc("hom-ref")
        ),
        format!(
            "    het     : {:>12}  ({:5.1}%)",
            commas(b("het")),
            pc("het")
        ),
        format!(
            "    hom-alt : {:>12}  ({:5.1}%)",
            commas(b("hom-alt")),
            pc("hom-alt")
        ),
        format!(
            "    no-call : {:>12}  ({:5.1}%)",
            commas(b("nocall")),
            pc("nocall")
        ),
    ];
    // every no-call by its reason; what is left had reads, but too few
    let mut few = b("nocall");
    for (k, text) in NO_CALL_REASONS {
        if b(k) > 0 {
            l.push(format!("      {:>14}  {text} ({k})", commas(b(k))));
            few = few.saturating_sub(b(k));
        }
    }
    if few > 0 {
        l.push(format!(
            "      {:>14}  too few reads that can decide (nocall)",
            commas(few)
        ));
    }
    l.push(format!("    depth-capped sites: {}", commas(b("capped"))));
    if b("indel-probe") > 0 && b("template-nocall") > 0 {
        l.push(format!(
            "    {} rows are '--' in the template too (flag template-nocall): a few can be insertion/deletion probes, and then a base call says nothing about them",
            commas(b("template-nocall"))
        ));
    }
    if s.reused > 0 {
        l.push(format!(
            "    (+{} chromosome(s) reused via --resume, in the file but not re-counted above)",
            s.reused
        ));
    }
    l.push(format!("  Elapsed           : {:.0} s", s.secs));
    l.push("=".repeat(70));
    l.join("\n")
}

#[cfg(test)]
mod tests {
    use super::*;
    use std::fmt::Write as _;

    fn target(pos: u64, rsid: &str, kind: Kind, r: &str) -> Target {
        Target {
            pos,
            rsid: rsid.into(),
            kind,
            ref_allele: Some(r.into()),
            bad_ref: false,
            own_nocall: false,
        }
    }
    fn indel(alleles: &str) -> Kind {
        Kind::Indel(alleles.replace('>', "\t"))
    }

    /// 200 bases: `AT` at positions 100-101 (1-based), G and C in turn everywhere else.
    fn refseq() -> Vec<u8> {
        let mut s: Vec<u8> = (0..200).map(|i| b"GC"[i % 2]).collect();
        s[99] = b'A';
        s[100] = b'T';
        s
    }

    fn column<'a>(bases: &'a [u8], spans: &'a [(i64, i64)], capped: bool) -> Column<'a> {
        Column {
            pos: 99,
            ref_char: b'A',
            depth: spans.len(),
            bases,
            spans,
            capped,
            baq: false,
            near: &[],
            near_seq: &[],
        }
    }

    /// (genotype, evidence) of each row at a column.
    fn calls(p: &Params, chrom: &str, sex: &str, ts: &[Target], c: &Column<'_>) -> Vec<Called> {
        let caller = SiteCaller::new(p, chrom, sex, None, ts, &refseq(), &crate::util::PAR_X);
        let mut out = PosCalls::default();
        caller.call_bases(c, &mut out);
        caller.call_indels(c, &mut out);
        ts.iter()
            .map(|t| out.for_target(t).cloned().unwrap_or_default())
            .collect()
    }
    fn status(c: &Called) -> &str {
        c.1.split('\t').nth(10).unwrap_or("")
    }

    /// dbSNP lists an SNV and indels at one coordinate; before 2.1.1 every row there got the
    /// call of one indel allele (the SNV's rsID read "DD").
    #[test]
    fn snv_and_indels_at_one_position_each_get_their_own_call() {
        let ts = [
            target(100, "rsSNV", Kind::Snv, "A"),
            target(100, "rsDEL", indel("AT>A"), "AT"),
            target(100, "rsINS", indel("A>AG"), "A"),
        ];
        // 10 reads carry a 1-base deletion after the site, 10 do not
        let col = [b".-1T".repeat(10), b".".repeat(10)].concat();
        let spans = [(50, 150); 20];
        let got = calls(
            &Params::default(),
            "1",
            "male",
            &ts,
            &column(&col, &spans, false),
        );
        let g: Vec<&str> = got.iter().map(|c| c.0.as_str()).collect();
        assert_eq!(g, ["AA", "DI", "DD"]);
        assert!(!got[0].1.contains("indel"));
        assert!(got[2].1.ends_with("indel,other-indel"), "{}", got[2].1);
        // reads that end right after the site cannot tell: no indel genotype from them
        let short = [(50, 101); 20];
        let col = b".".repeat(20);
        let got = calls(
            &Params::default(),
            "1",
            "male",
            &ts,
            &column(&col, &short, false),
        );
        assert_eq!((got[0].0.as_str(), got[1].0.as_str()), ("AA", "--"));
    }

    /// The flag comes from the engine, which knows the reads its cap left out; the depth after
    /// the quality filter says nothing about that.
    #[test]
    fn capped_flag_follows_the_engine() {
        let ts = [
            target(100, "rsS", Kind::Snv, "A"),
            target(100, "rsD", indel("AT>A"), "AT"),
        ];
        let (col, spans) = (b".".repeat(20), [(50, 150); 20]);
        for capped in [false, true] {
            for c in calls(
                &Params::default(),
                "1",
                "male",
                &ts,
                &column(&col, &spans, capped),
            ) {
                assert_eq!(c.1.ends_with("capped"), capped, "{}", c.1);
            }
        }
    }

    #[test]
    fn hemizygous_rows_have_one_letter_and_a_female_has_no_y() {
        let ts = [
            target(100, "rsS", Kind::Snv, "A"),
            target(100, "rsD", indel("AT>A"), "AT"),
        ];
        let (col, spans) = (b".-1T".repeat(20), [(50, 150); 20]);
        let c = column(&col, &spans, false);
        let p = Params::default();
        let g = |chrom: &str, sex: &str, p: &Params| -> Vec<String> {
            calls(p, chrom, sex, &ts, &c)
                .into_iter()
                .map(|c| c.0)
                .collect()
        };
        assert_eq!(g("Y", "male", &p), ["A", "D"]);
        assert_eq!(g("MT", "female", &p), ["A", "D"]);
        assert_eq!(g("X", "female", &p), ["AA", "DD"]);
        assert_eq!(g("Y", "female", &p), ["--", "--"]);
        assert_eq!(status(&calls(&p, "Y", "female", &ts, &c)[0]), "no-Y");
        let double = Params {
            hemizygous_style: "double".into(),
            ..Params::default()
        };
        assert_eq!(g("Y", "male", &double), ["AA", "DD"]);
    }

    /// samtools prints a lone `*` for a column whose bases all fail the quality limit.
    #[test]
    fn a_column_without_usable_bases_is_not_a_deletion() {
        let ts = [
            target(100, "rsS", Kind::Snv, "A"),
            target(100, "rsD", indel("AT>A"), "AT"),
        ];
        let c = column(b"*", &[], false);
        for r in calls(&Params::default(), "1", "male", &ts, &c) {
            assert_eq!((r.0.as_str(), status(&r)), ("--", "nocall"));
        }
        let p = Params {
            min_dp: 1,
            ..Params::default()
        };
        assert_eq!(status(&calls(&p, "1", "male", &ts, &c)[0]), "nocall");
    }

    #[test]
    fn a_row_with_a_base_and_an_indel_alt_never_hides_the_indel() {
        let ts = [
            target(100, "rsM", Kind::Mixed, "A"),
            target(100, "rsS", Kind::Snv, "A"),
        ];
        let p = Params::default();
        let spans = [(50, 150); 20];
        let col = [b".+1T".repeat(10), b".".repeat(10)].concat();
        let got = calls(&p, "1", "male", &ts, &column(&col, &spans, false));
        assert_eq!((got[0].0.as_str(), status(&got[0])), ("--", "other-allele"));
        assert_eq!(got[1].0, "AA", "the plain base row is not concerned");
        let col = [b"G".repeat(10), b".".repeat(10)].concat();
        let got = calls(&p, "1", "male", &ts, &column(&col, &spans, false));
        assert_eq!((got[0].0.as_str(), got[1].0.as_str()), ("AG", "AG"));
    }

    #[test]
    fn vcf_rows_are_read_with_all_their_alts() {
        for (r, a, want) in [
            ("C", "T", Kind::Snv),
            ("C", "T,G", Kind::Snv),
            ("c", "t", Kind::Snv),
            ("C", "T,*", Kind::Snv),
            ("C", ".", Kind::Snv),
            ("CA", "TA", Kind::Snv),
            ("A", "AT,G", Kind::Mixed),
            ("A", "G,AT", Kind::Mixed),
            ("C", "CA,CAA", indel("C>CA,CAA")),
            ("CTT", "CT,C", indel("CTT>CT,C")),
            ("C", "CA,*", indel("C>CA")),
            ("C", "<DEL>", Kind::Unsupported),
            ("C", "CA,<DEL>", Kind::Unsupported),
            ("AC", "GT", Kind::Unsupported),
            ("AC", ".", Kind::Unsupported),
        ] {
            assert_eq!(classify(r, a), want, "{r} {a}");
        }
    }

    fn prepare(text: &str, name: &str, p: &mut Params) -> (Vec<Target>, u64) {
        let dir = tempfile::tempdir().expect("dir");
        let f = dir.path().join(name);
        fs::write(&f, text).expect("template");
        p.template = f.to_string_lossy().into_owned();
        let tpl = dir.path().join("tpl");
        let (counts, n, _) = prepare_template(p, &tpl).expect("prepare");
        assert_eq!(counts.values().sum::<u64>(), n);
        (read_targets(&tpl.join("chr1.tsv")).expect("targets"), n)
    }

    #[test]
    fn template_rows_keep_their_kind_on_disk() {
        let vcf = "##x\n#CHROM\tPOS\tID\tREF\tALT\n1\t100\trs1\tA\tG,T\t.\n1\t100\trs2\tAT\tA,ATT\t.\n\
                   chr1\t100\trs3\tA\tAT,G\t.\n1\t100\trs4\tA\t<DEL>\t.\n1\tx\trs5\tA\tG\t.\n";
        let mut p = Params {
            snv_only: false,
            ..Params::default()
        };
        let (t, n) = prepare(vcf, "a.vcf", &mut p);
        assert_eq!(n, 4);
        let kinds: Vec<&Kind> = t.iter().map(|t| &t.kind).collect();
        assert_eq!(
            kinds,
            [
                &Kind::Snv,
                &indel("AT>A,ATT"),
                &Kind::Mixed,
                &Kind::Unsupported
            ]
        );
        assert_eq!(t[1].ref_allele.as_deref(), Some("AT"));
        // SNV-only run: the base of a mixed row is still wanted, the others are left out
        p.snv_only = true;
        let (t, _) = prepare(vcf, "a.vcf", &mut p);
        let ids: Vec<&str> = t.iter().map(|t| t.rsid.as_str()).collect();
        assert_eq!(ids, ["rs1", "rs3"]);
        // a 23andMe list: an I/D probe is not a base row
        let (t, _) = prepare(
            "# rsid\nrs1\t1\t100\tAG\ni2\t1\t100\tDI\r\ni3\t1\t100\tD\nrs4\t1\t100\t--\nrs5\tchr1\t100\n",
            "a.txt",
            &mut p,
        );
        let got: Vec<bool> = t.iter().map(|t| t.refused().is_some()).collect();
        assert_eq!(got, [false, true, true, false, false]);
    }

    #[test]
    fn rows_that_name_another_reference_base_are_no_calls() {
        let mut ts = [
            target(100, "ok", Kind::Snv, "a"),
            target(100, "long", indel("AT>A"), "AT"),
            target(100, "iupac", Kind::Snv, "N"),
            target(100, "other", Kind::Snv, "C"),
            target(100, "tail", indel("AG>A"), "AG"),
            target(201, "past", Kind::Snv, "A"),
            target(0, "zero", Kind::Snv, "A"),
        ];
        flag_bad_refs(&mut ts, &refseq());
        let bad: Vec<bool> = ts.iter().map(|t| t.bad_ref).collect();
        assert_eq!(bad, [false, false, false, true, true, true, true]);
        assert_eq!(ts[3].refused(), Some("ref-mismatch"));
        assert_eq!(
            site_list(&ts, |_| true),
            [99],
            "no read is looked at for them"
        );
    }

    #[test]
    fn meaningless_settings_are_refused() {
        let bad = |f: &dyn Fn(&mut Params)| {
            let mut p = Params::default();
            f(&mut p);
            p.check().is_err()
        };
        assert!(!bad(&|_| {}));
        assert!(!bad(&|p| p.max_depth = 0));
        assert!(bad(&|p| p.het_hi = 85.0));
        assert!(bad(&|p| p.het_lo = 15.0));
        assert!(bad(&|p| p.het_lo = 0.6));
        assert!(bad(&|p| p.het_lo = f64::NAN));
        assert!(bad(&|p| p.het_hi = f64::NAN));
        assert!(bad(&|p| p.hap_min_frac = 0.0));
        assert!(bad(&|p| p.min_dp = 0));
        assert!(bad(&|p| p.min_dp_hap = 0));
        assert!(bad(&|p| p.min_bq = 300));
        assert!(bad(&|p| p.max_depth = 5));
        assert!(bad(&|p| p.limit = Some(0)));
        assert!(bad(&|p| p.chroms = Some(vec!["23".into()])));
        assert!(bad(&|p| p.chroms = Some(vec![])));
    }

    #[test]
    fn inputs_and_foreign_files_are_never_overwritten() {
        let dir = tempfile::tempdir().expect("dir");
        let at = |n: &str| dir.path().join(n).to_string_lossy().into_owned();
        let kit = "# This data file generated by another tool at: x\nrs1\t1\t1\tAA\n";
        for n in ["a.bam", "ref.fa", "kit.txt", "dad.txt"] {
            fs::write(at(n), kit).expect("write");
        }
        let p = |out: &str| Params {
            bam: at("a.bam"),
            reference: at("ref.fa"),
            template: at("kit.txt"),
            out: at(out),
            ..Params::default()
        };
        guard_output(&p("new.txt")).expect("a new name");
        for n in ["a.bam", "ref.fa", "kit.txt"] {
            let e = guard_output(&p(n)).expect_err("an input");
            assert!(e.to_string().contains("input"), "{e}");
        }
        let e = guard_output(&p("dad.txt")).expect_err("somebody else's file");
        assert!(e.to_string().contains("not written by"), "{e}");
        assert!(guard_output(&p(".")).is_err(), "a folder");
        for h in OWN_HEADERS {
            fs::write(at("mine.txt"), format!("{h} 2.1.1 at: x\n")).expect("write");
            guard_output(&p("mine.txt")).expect("our own earlier result");
        }
        // the evidence file's name can hit an input too
        fs::write(at("o.txt.sites.tsv.gz"), kit).expect("write");
        let mut q = p("o.txt");
        q.template = at("o.txt.sites.tsv.gz");
        assert!(guard_output(&q).is_err());
    }

    /// A one-chromosome (or `--limit`) run under the name of a fuller result would throw the
    /// rest of it away.
    #[test]
    fn a_smaller_run_does_not_replace_a_fuller_result() {
        let dir = tempfile::tempdir().expect("dir");
        let out = dir.path().join("whole.txt").to_string_lossy().into_owned();
        let old = |limit: &str| {
            let h = OWN_HEADERS[0];
            fs::write(
                &out,
                format!(
                    "{h} 2.2.0 at: x\n# Chromosomes in template: 1:10, 21:5, X:2  [no MT sites in template]\n# Parameters: min_base_q=20 chroms=all limit={limit}\n# rsid\nrs1\t1\t1\tAA\n"
                ),
            )
            .expect("write");
        };
        let p = |chroms: Option<&str>, limit: Option<u64>| Params {
            bam: "none.bam".into(),
            reference: "none.fa".into(),
            template: "none.txt".into(),
            out: out.clone(),
            chroms: chroms.map(|c| c.split(',').map(String::from).collect()),
            limit,
            ..Params::default()
        };
        old("none");
        let e = guard_output(&p(Some("21"), None)).expect_err("loses 1 and X");
        assert!(e.to_string().contains("chromosome 1, X"), "{e}");
        let e = guard_output(&p(None, Some(100))).expect_err("loses rows");
        assert!(e.to_string().contains("limit"), "{e}");
        guard_output(&p(None, None)).expect("a whole run replaces it");
        guard_output(&p(Some("1,21,22,X"), None)).expect("nothing is lost");
        old("100");
        guard_output(&p(None, Some(500))).expect("a test run replaces a test run");
    }

    #[test]
    fn a_few_odd_rows_are_not_a_wrong_build() {
        let wrong = |checked, mismatched| {
            RefCheck {
                chrom: "1".into(),
                checked,
                mismatched,
            }
            .wrong_build()
        };
        assert!(!wrong(12, 2), "two bad rows in a small panel");
        assert!(wrong(12, 8), "a small panel of another build");
        assert!(wrong(10, 4) && !wrong(10, 3));
        assert!(wrong(1000, 101) && !wrong(1000, 100));
        assert!(wrong(100, 11), "a long list keeps the strict limit");
        assert!(!wrong(9, 9), "too few rows to tell");
    }

    #[test]
    fn a_reference_with_only_the_asked_chromosome_is_enough() {
        let dir = tempfile::tempdir().expect("dir");
        let fa = dir.path().join("chr21.fa");
        fs::write(&fa, ">21\nACGTACGT\n").expect("fa");
        crate::fasta::build_index(&fa, None).expect("index");
        let sq: HashMap<String, u64> = [("20".to_string(), 9), ("21".to_string(), 8)].into();
        let p = |c: Option<&str>| Params {
            reference: fa.to_string_lossy().into_owned(),
            chroms: c.map(|c| vec![c.to_string()]),
            ..Params::default()
        };
        check_reference(&p(Some("21")), &sq).expect("chromosome 21 is there");
        let e = check_reference(&p(None), &sq).expect_err("20 is missing");
        assert!(e.to_string().contains("20 (missing)"), "{e}");
        assert!(check_reference(&p(Some("20")), &sq).is_err());
        let sq = [("21".to_string(), 7)].into();
        assert!(
            check_reference(&p(Some("21")), &sq).is_err(),
            "other length"
        );
    }

    /// An array writes `--` for a failed insertion/deletion probe as for a failed SNP.
    #[test]
    fn rows_without_a_genotype_in_the_template_are_flagged() {
        let dir = tempfile::tempdir().expect("dir");
        let list = dir.path().join("array.txt");
        fs::write(
            &list,
            "# x\nrs1\t1\t100\t--\r\nrs2\t1\t101\tAG\r\ni3\t1\t102\tDI\r\nrs4\t1\t103\n",
        )
        .expect("list");
        let p = Params {
            template: list.to_string_lossy().into_owned(),
            ..Params::default()
        };
        let tpl = dir.path().join("tpl");
        prepare_template(&p, &tpl).expect("template");
        let ts = read_targets(&tpl.join("chr1.tsv")).expect("rows");
        let own: Vec<bool> = ts.iter().map(|t| t.own_nocall).collect();
        assert_eq!(own, [true, false, false, false]);
        assert_eq!(ts[0].kind, Kind::Snv);
        assert_eq!(ts[2].kind, Kind::Probe);
        let (part, spart) = (dir.path().join("c.tsv"), dir.path().join("c.sites.tsv"));
        let call = |flags: &str| {
            (
                "AA".to_string(),
                format!("A\t9\t0\t0\t0\t0\t9\t0\t0\t0.000\thom-ref\t{flags}"),
            )
        };
        let calls: HashMap<u64, PosCalls> = [(100, "capped"), (101, "")]
            .into_iter()
            .map(|(pos, f)| {
                let c = PosCalls {
                    snv: Some(call(f)),
                    ..PosCalls::default()
                };
                (pos, c)
            })
            .collect();
        let g = write_parts("1", &ts, &calls, &part, &spart).expect("parts");
        assert_eq!(g.get("template-nocall"), Some(&1));
        let ev = fs::read_to_string(&spart).expect("evidence");
        let last: Vec<&str> = ev
            .lines()
            .map(|l| l.rsplit('\t').next().unwrap_or(""))
            .collect();
        assert_eq!(last, ["capped,template-nocall", "", "", ""]);
    }

    #[test]
    fn one_extraction_per_folder() {
        let dir = tempfile::tempdir().expect("dir");
        let first = lock_folder(dir.path()).expect("first");
        let e = lock_folder(dir.path()).expect_err("second");
        assert!(e.to_string().contains("another extraction"), "{e}");
        drop(first);
        lock_folder(dir.path()).expect("free again");
    }

    #[test]
    fn template_ref_check_catches_a_template_of_another_build() {
        let dir = tempfile::tempdir().expect("dir");
        let seq: Vec<u8> = (0..2000u32)
            .map(|i| b"ACGT"[(i * 7 % 4) as usize])
            .collect();
        let fa = dir.path().join("ref.fa");
        let mut text = b">1\n".to_vec();
        for l in seq.chunks(60) {
            text.extend_from_slice(l);
            text.push(b'\n');
        }
        fs::write(&fa, text).expect("fa");
        crate::fasta::build_index(&fa, None).expect("index");
        let tpl = dir.path().join("tpl");
        fs::create_dir_all(&tpl).expect("tpl");
        let p = Params {
            reference: fa.to_string_lossy().into_owned(),
            ..Params::default()
        };
        let write = |shift: usize| {
            let mut t = String::new();
            for pos in (10..1900).step_by(5) {
                let r = seq[pos - 1 + shift] as char;
                let _ = writeln!(t, "{pos}\trs{pos}\tS\t{r}");
            }
            fs::write(tpl.join("chr1.tsv"), t).expect("tsv");
        };
        write(0);
        let r = check_template_ref(&p, &tpl, &["1".into()])
            .expect("check")
            .expect("some");
        assert_eq!((r.checked, r.mismatched), (378, 0));
        write(1); // coordinates one base off, as with another build
        let r = check_template_ref(&p, &tpl, &["1".into()])
            .expect("check")
            .expect("some");
        assert!(r.wrong_build(), "{r:?}");
        // a 23andMe-style list has no REF to check
        fs::write(tpl.join("chr1.tsv"), "10\trs1\n").expect("tsv");
        assert!(
            check_template_ref(&p, &tpl, &["1".into()])
                .expect("check")
                .is_none()
        );
    }
}
