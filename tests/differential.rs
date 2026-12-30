//! Differential tests: the built-in engine against samtools/htslib 1.24 and 1.25 on inputs a normal WGS
//! BAM never contains, so the whole-genome identity run on a real BAM cannot vouch for them.
//!
//! * `pileup_matches_samtools_on_random_bams`: random small BAMs with `N`/`P`/`=`/`X` ops,
//!   `*` SEQ and QUAL, unmapped-but-placed, secondary/QC-fail/duplicate/supplementary reads,
//!   orphans, mates overlapping with indels, mates on another contig, odd TLEN/mate positions,
//!   reads running past the contig end, stacks of reads at one position against tiny `-d` caps,
//!   MAPQ 255, lowercase / `N` / CRLF / bgzip references, sites past the end and on contigs the
//!   BAM lacks. Column 1-5 of `samtools mpileup -B -f -l -q -Q -d` must match byte for byte.
//! * `long_cigar_in_cg_tag_matches_samtools`: a 70,000-op CIGAR, which BAM stores in a `CG` tag.
//! * `faidx_matches_samtools_on_odd_fastas`: `.fai`/`.gzi` bytes, or both refusing.
//!
//! Run (needs samtools + bgzip from one htslib 1.24 or 1.25 build):
//!   set `OPAQS_SAMTOOLS` to the folder holding samtools.exe and bgzip.exe, then
//!   `cargo t -p opaqs-bam-extractor --test differential -- --ignored --nocapture`
//! `OPAQS_DIFF_ITERS` (default 400) and `OPAQS_DIFF_SEED` (default: from the clock) repeat a
//! run; `OPAQS_DIFF_CASE=n` runs only case n of that seed. A failing case is kept on disk.

#![allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_possible_wrap,
    clippy::too_many_lines,
    clippy::many_single_char_names,
    clippy::doc_markdown,
    clippy::assigning_clones
)]

use std::collections::BTreeMap;
use std::fmt::Write as _;
use std::path::{Path, PathBuf};
use std::process::Command;

use opaqs_bam_extractor::{bam, fasta, native, pileup::Opts};

// ---------------------------------------------------------------- tools and randomness

/// The reference is samtools 1.25, whose pileup differs from 1.24 (the rules this engine follows) in
/// ways no aligner's BAM shows (three seen so far): a CIGAR of a lone `D` or `N` prints `*` (1.24 reads the word
/// before the CIGAR); positions past the contig's end are not printed; an insertion followed by
/// several deletions prints their sum. The tests on fixed inputs leave the first two out against 1.25;
/// the random-BAM test needs 1.24.
static V125: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
fn v125() -> bool {
    V125.load(std::sync::atomic::Ordering::Relaxed)
}

struct Tools {
    samtools: PathBuf,
    bgzip: PathBuf,
}

fn tools() -> Tools {
    let dir = std::env::var_os("OPAQS_SAMTOOLS")
        .map(PathBuf::from)
        .expect(
            "set OPAQS_SAMTOOLS to the folder holding samtools.exe and bgzip.exe (htslib 1.24 or 1.25)",
        );
    let exe = |n: &str| {
        let p = dir.join(format!("{n}{}", std::env::consts::EXE_SUFFIX));
        assert!(p.is_file(), "{} not found", p.display());
        p
    };
    let t = Tools {
        samtools: exe("samtools"),
        bgzip: exe("bgzip"),
    };
    let v = run_ok(
        Command::new(&t.samtools).arg("--version"),
        "samtools --version",
    );
    let v = String::from_utf8_lossy(&v);
    assert!(
        v.lines()
            .next()
            .is_some_and(|l| matches!(l.trim(), "samtools 1.24" | "samtools 1.25")),
        "the reference is samtools 1.24 or 1.25, found: {}",
        v.lines().next().unwrap_or("")
    );
    V125.store(
        v.starts_with("samtools 1.25"),
        std::sync::atomic::Ordering::Relaxed,
    );
    t
}

fn run_ok(cmd: &mut Command, what: &str) -> Vec<u8> {
    let o = cmd.output().unwrap_or_else(|e| panic!("{what}: {e}"));
    assert!(
        o.status.success(),
        "{what} failed: {}",
        String::from_utf8_lossy(&o.stderr)
    );
    o.stdout
}

/// SplitMix64: tiny, seedable, good enough to drive a generator.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    /// Inclusive range.
    fn range(&mut self, lo: i64, hi: i64) -> i64 {
        lo + self.below((hi - lo + 1) as u64) as i64
    }
    /// True with probability `per_mille` / 1000.
    fn chance(&mut self, per_mille: u64) -> bool {
        self.below(1000) < per_mille
    }
    fn pick<T: Copy>(&mut self, xs: &[T]) -> T {
        xs[self.below(xs.len() as u64) as usize]
    }
}

fn seed_from_env() -> u64 {
    std::env::var("OPAQS_DIFF_SEED")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or_else(|| {
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_or(1, |d| d.as_nanos() as u64)
        })
}

fn env_usize(name: &str, default: usize) -> usize {
    std::env::var(name)
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or(default)
}

// ---------------------------------------------------------------- reference

struct Contig {
    name: String,
    seq: Vec<u8>,
}

fn gen_contigs(rng: &mut Rng) -> Vec<Contig> {
    let prefix = if rng.chance(500) { "chr" } else { "c" };
    (0..rng.range(1, 3))
        .map(|i| {
            let len = rng.range(30, 400) as usize;
            let seq = (0..len)
                .map(|_| {
                    let b = rng.pick(b"ACGT");
                    if rng.chance(30) {
                        b'N'
                    } else if rng.chance(100) {
                        b.to_ascii_lowercase()
                    } else {
                        b
                    }
                })
                .collect();
            Contig {
                name: format!("{prefix}{}", i + 1),
                seq,
            }
        })
        .collect()
}

/// FASTA text with a per-sequence line width; `crlf` ends lines with CR LF.
fn fasta_text(contigs: &[Contig], rng: &mut Rng, crlf: bool) -> Vec<u8> {
    let nl: &[u8] = if crlf { b"\r\n" } else { b"\n" };
    let mut s = Vec::new();
    for c in contigs {
        s.push(b'>');
        s.extend_from_slice(c.name.as_bytes());
        if rng.chance(200) {
            s.extend_from_slice(b" a description\twith a tab");
        }
        s.extend_from_slice(nl);
        let w = rng.range(10, 80) as usize;
        for line in c.seq.chunks(w) {
            s.extend_from_slice(line);
            s.extend_from_slice(nl);
        }
    }
    s
}

// ---------------------------------------------------------------- reads

#[derive(Default)]
struct Features {
    reads: usize,
    pairs: usize,
    stacks: usize,
    ops: BTreeMap<char, usize>,
    star_seq: usize,
    star_qual: usize,
    mapq255: usize,
    noisy_flags: usize,
    other_contig_mate: usize,
    past_end: usize,
    no_ref_ops: usize,
    zero_ops: usize,
    gz_refs: usize,
    crlf_refs: usize,
    with_aux: usize,
    /// cases where htslib reads memory outside a record (no SEQ, no aux): ours must refuse
    undefined_refusals: usize,
    // what came back from samtools
    lines: usize,
    out_chars: BTreeMap<char, usize>,
}

struct Cigar {
    text: String,
    qlen: usize,
    rlen: i64,
}

fn gen_cigar(rng: &mut Rng, f: &mut Features) -> Cigar {
    let mut ops: Vec<(i64, char)> = Vec::new();
    if rng.chance(80) {
        ops.push((rng.range(1, 5), 'H'));
    }
    if rng.chance(200) {
        ops.push((rng.range(1, 10), 'S'));
    }
    for _ in 0..rng.range(1, 6) {
        let op = rng.pick(&[
            'M', 'M', 'M', 'M', 'M', 'M', 'I', 'I', 'D', 'D', 'N', 'P', '=', '=', 'X', 'X',
        ]);
        let len = match op {
            // zero-length operations are legal in the format and hold htslib's walk
            _ if rng.chance(25) => {
                f.zero_ops += 1;
                0
            }
            'M' | 'N' | '=' => rng.range(1, 40),
            _ => rng.range(1, 6),
        };
        ops.push((len, op));
    }
    if rng.chance(200) {
        ops.push((rng.range(1, 10), 'S'));
    }
    if rng.chance(80) {
        ops.push((rng.range(1, 5), 'H'));
    }
    if v125() && matches!(ops[..], [(_, 'D' | 'N')]) {
        ops.push((5, 'M'));
    }
    let mut c = Cigar {
        text: String::new(),
        qlen: 0,
        rlen: 0,
    };
    for &(n, op) in &ops {
        let _ = write!(c.text, "{n}{op}");
        *f.ops.entry(op).or_default() += 1;
        if matches!(op, 'M' | 'I' | 'S' | '=' | 'X') {
            c.qlen += n as usize;
        }
        if matches!(op, 'M' | 'D' | 'N' | '=' | 'X') {
            c.rlen += n;
        }
    }
    if c.rlen == 0 {
        f.no_ref_ops += 1;
    }
    c
}

fn gen_seq_qual(rng: &mut Rng, qlen: usize, f: &mut Features) -> (String, String) {
    if qlen == 0 || rng.chance(40) {
        f.star_seq += 1;
        f.star_qual += 1;
        return ("*".into(), "*".into());
    }
    let seq: String = (0..qlen)
        .map(|_| {
            if rng.chance(30) {
                rng.pick(&['a', 'c', 'g', 't', 'R', 'Y', 'K', 'M', '='])
            } else {
                rng.pick(&['A', 'C', 'G', 'T', 'A', 'C', 'G', 'T', 'N'])
            }
        })
        .collect();
    let qual = if rng.chance(40) {
        f.star_qual += 1;
        "*".into()
    } else {
        (0..qlen)
            .map(|_| char::from(33 + rng.below(45) as u8))
            .collect()
    };
    (seq, qual)
}

fn noise(rng: &mut Rng, f: &mut Features) -> u16 {
    let mut flag = 0;
    for bit in [4u16, 256, 512, 1024, 2048] {
        if rng.chance(30) {
            flag |= bit;
        }
    }
    if flag != 0 {
        f.noisy_flags += 1;
    }
    flag
}

fn mapq(rng: &mut Rng, f: &mut Features) -> u8 {
    if rng.chance(50) {
        f.mapq255 += 1;
        255
    } else {
        rng.range(0, 60) as u8
    }
}

struct SamRec {
    name: String,
    flag: u16,
    contig: usize,
    pos: i64,
    mapq: u8,
    cigar: Cigar,
    rnext: String,
    pnext: i64,
    tlen: i64,
    seq: String,
    qual: String,
    aux: String,
}

impl SamRec {
    fn line(&self, contigs: &[Contig]) -> String {
        format!(
            "{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}{}\n",
            self.name,
            self.flag,
            contigs[self.contig].name,
            self.pos,
            self.mapq,
            if self.cigar.text.is_empty() {
                "*"
            } else {
                &self.cigar.text
            },
            self.rnext,
            self.pnext,
            self.tlen,
            self.seq,
            self.qual,
            self.aux
        )
    }
}

fn read_at(rng: &mut Rng, f: &mut Features, name: String, contig: usize, pos: i64) -> SamRec {
    let cigar = gen_cigar(rng, f);
    let (seq, qual) = gen_seq_qual(rng, cigar.qlen, f);
    let mut flag = noise(rng, f);
    if rng.chance(500) {
        flag |= 16;
    }
    f.reads += 1;
    // real aligners write tags; htslib's overlap code reads them for a read without SEQ
    let aux = match rng.below(5) {
        0 => String::new(),
        1 => format!("\tNM:i:{}", rng.below(9)),
        2 => format!("\tRG:Z:grp{}\tAS:i:{}", rng.below(3), rng.below(150)),
        3 => format!("\tMD:Z:{}\tNM:i:0", rng.range(5, 90)),
        _ => format!("\tXS:i:{}\tMQ:i:{}", rng.below(99), rng.below(61)),
    };
    if !aux.is_empty() {
        f.with_aux += 1;
    }
    SamRec {
        name,
        flag,
        contig,
        pos,
        mapq: mapq(rng, f),
        cigar,
        rnext: "*".into(),
        pnext: 0,
        tlen: 0,
        seq,
        qual,
        aux,
    }
}

fn gen_reads(rng: &mut Rng, contigs: &[Contig], f: &mut Features) -> Vec<SamRec> {
    let mut out = Vec::new();
    let mut id = 0usize;
    let mut name = |p: &str| {
        id += 1;
        format!("{p}{id}")
    };
    for (ci, c) in contigs.iter().enumerate() {
        let len = c.seq.len() as i64;
        for _ in 0..rng.range(0, 40) {
            let pos = if rng.chance(50) {
                f.past_end += 1;
                rng.range(len.max(2) - 1, len + 3)
            } else {
                rng.range(1, len)
            };
            match rng.below(10) {
                // a single read, sometimes flagged paired without a proper mate (an orphan)
                0..=3 => {
                    let mut r = read_at(rng, f, name("s"), ci, pos);
                    if rng.chance(150) {
                        r.flag |= 1 | if rng.chance(500) { 8 } else { 0 };
                    }
                    out.push(r);
                }
                // a mate pair, usually proper and overlapping
                4..=7 => {
                    f.pairs += 1;
                    let n = name("p");
                    let mut a = read_at(rng, f, n.clone(), ci, pos);
                    let pos2 = (pos + rng.range(-10, 60)).max(1);
                    let mut b = read_at(rng, f, n, ci, pos2);
                    let proper = if rng.chance(850) { 2 } else { 0 };
                    a.flag |= 1 | proper | 64;
                    b.flag |= 1 | proper | 128;
                    if a.flag & 16 != 0 {
                        b.flag |= 32;
                    }
                    if b.flag & 16 != 0 {
                        a.flag |= 32;
                    }
                    if rng.chance(100) {
                        f.other_contig_mate += 1;
                        a.rnext = contigs[rng.below(contigs.len() as u64) as usize]
                            .name
                            .clone();
                        a.pnext = pos2;
                        b.rnext = a.rnext.clone();
                        b.pnext = pos;
                    } else {
                        a.rnext = "=".into();
                        a.pnext = pos2;
                        b.rnext = "=".into();
                        b.pnext = pos;
                    }
                    if rng.chance(700) {
                        let span = (pos2 + b.cigar.rlen).max(pos + a.cigar.rlen) - pos.min(pos2);
                        a.tlen = if pos <= pos2 { span } else { -span };
                        b.tlen = -a.tlen;
                    } else {
                        a.tlen = rng.range(-500, 500);
                        b.tlen = rng.range(-500, 500);
                        if rng.chance(300) {
                            a.pnext = rng.range(1, len);
                        }
                    }
                    if rng.chance(50) {
                        // a third record with the same name (secondary / supplementary)
                        let mut c3 = read_at(rng, f, a.name.clone(), ci, pos);
                        c3.flag |= 1 | proper | 64 | if rng.chance(500) { 256 } else { 2048 };
                        c3.rnext = "=".into();
                        c3.pnext = pos2;
                        out.push(c3);
                    }
                    out.push(a);
                    out.push(b);
                }
                // a stack of reads starting at one position (depth-cap ties)
                _ => {
                    f.stacks += 1;
                    for k in 0..rng.range(3, 14) {
                        let mut r = read_at(rng, f, name("k"), ci, pos + i64::from(k % 3 == 2));
                        if rng.chance(500) {
                            let n = rng.range(5, 30);
                            r.cigar = Cigar {
                                text: format!("{n}M"),
                                qlen: n as usize,
                                rlen: n,
                            };
                            (r.seq, r.qual) = gen_seq_qual(rng, n as usize, f);
                        }
                        out.push(r);
                    }
                }
            }
        }
    }
    out
}

fn sam_text(contigs: &[Contig], reads: &[SamRec]) -> String {
    let mut s = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    for c in contigs {
        let _ = writeln!(s, "@SQ\tSN:{}\tLN:{}", c.name, c.seq.len());
    }
    for r in reads {
        s.push_str(&r.line(contigs));
    }
    s
}

fn sites_text(rng: &mut Rng, contigs: &[Contig]) -> String {
    let mut s = String::new();
    for c in contigs {
        let len = c.seq.len() as i64;
        let density = rng.pick(&[150u64, 400, 1000]);
        for p in 1..=len {
            if rng.chance(density) {
                let _ = writeln!(s, "{}\t{p}", c.name);
                if rng.chance(30) {
                    let _ = writeln!(s, "{}\t{p}", c.name);
                }
            }
        }
        for p in [1, len, len + 1, len + 3] {
            let _ = writeln!(s, "{}\t{p}", c.name);
        }
    }
    s.push_str("absent_contig\t5\n");
    s
}

// ---------------------------------------------------------------- one comparison

fn first5(text: &str) -> String {
    let mut out = String::with_capacity(text.len());
    for l in text.lines() {
        let cols: Vec<&str> = l.splitn(6, '\t').take(5).collect();
        out.push_str(&cols.join("\t"));
        out.push('\n');
    }
    out
}

/// The pileup lines whose position lies on the contig.
fn inside(text: &str, contigs: &[Contig]) -> String {
    let on_contig = |l: &&str| {
        let mut f = l.split('\t');
        let (name, pos) = (f.next(), f.next().and_then(|p| p.parse::<usize>().ok()));
        contigs
            .iter()
            .any(|c| Some(c.name.as_str()) == name && pos.is_some_and(|p| p <= c.seq.len()))
    };
    text.lines()
        .filter(on_contig)
        .flat_map(|l| [l, "\n"])
        .collect()
}

fn diff_report(want: &str, got: &str) -> String {
    let (w, g): (Vec<&str>, Vec<&str>) = (want.lines().collect(), got.lines().collect());
    let i = w
        .iter()
        .zip(&g)
        .position(|(a, b)| a != b)
        .unwrap_or(w.len().min(g.len()));
    format!(
        "samtools {} lines, ours {} lines; first difference at line {}:\n  samtools: {}\n  ours    : {}",
        w.len(),
        g.len(),
        i + 1,
        w.get(i).unwrap_or(&"<none>"),
        g.get(i).unwrap_or(&"<none>")
    )
}

/// Build one random case in `dir`, run both engines, compare. Returns the lines compared.
fn one_case(t: &Tools, dir: &Path, rng: &mut Rng, f: &mut Features) -> Result<usize, String> {
    let contigs = gen_contigs(rng);
    let crlf = rng.chance(100);
    let gz = rng.chance(250);
    f.crlf_refs += usize::from(crlf);
    f.gz_refs += usize::from(gz);
    let fa_plain = dir.join("ref.fa");
    std::fs::write(&fa_plain, fasta_text(&contigs, rng, crlf)).map_err(|e| e.to_string())?;
    let fa = if gz {
        let o = run_ok(Command::new(&t.bgzip).arg("-c").arg(&fa_plain), "bgzip");
        let p = dir.join("ref.fa.gz");
        std::fs::write(&p, o).map_err(|e| e.to_string())?;
        p
    } else {
        fa_plain
    };
    run_ok(
        Command::new(&t.samtools).arg("faidx").arg(&fa),
        "samtools faidx",
    );
    // our index builder must write the same index
    let ours = dir.join("our_index");
    std::fs::create_dir_all(&ours).map_err(|e| e.to_string())?;
    fasta::build_index(&fa, Some(&ours)).map_err(|e| format!("our faidx refused: {e:#}"))?;
    let fname = fa.file_name().unwrap().to_string_lossy().into_owned();
    for ext in if gz {
        &["fai", "gzi"][..]
    } else {
        &["fai"][..]
    } {
        let a = std::fs::read(dir.join(format!("{fname}.{ext}"))).map_err(|e| e.to_string())?;
        let b = std::fs::read(ours.join(format!("{fname}.{ext}"))).map_err(|e| e.to_string())?;
        if a != b {
            return Err(format!("our .{ext} differs from samtools faidx's"));
        }
    }

    let reads = gen_reads(rng, &contigs, f);
    let sam = dir.join("in.sam");
    std::fs::write(&sam, sam_text(&contigs, &reads)).map_err(|e| e.to_string())?;
    let bam_path = dir.join("in.bam");
    run_ok(
        Command::new(&t.samtools)
            .args(["sort", "--no-PG", "-o"])
            .arg(&bam_path)
            .arg(&sam),
        "samtools sort",
    );
    run_ok(
        Command::new(&t.samtools).arg("index").arg(&bam_path),
        "samtools index",
    );
    let sites = dir.join("sites.txt");
    std::fs::write(&sites, sites_text(rng, &contigs)).map_err(|e| e.to_string())?;

    let q = rng.pick(&[0u8, 0, 1, 20, 30]);
    let bq = rng.pick(&[0u8, 0, 13, 20, 30]);
    let d = rng.pick(&[0usize, 1, 2, 3, 4, 8, 8000]);
    let params = format!(
        "-q {q} -Q {bq} -d {d}{}{}",
        if gz { " bgzip-ref" } else { "" },
        if crlf { " crlf-ref" } else { "" }
    );
    let o = Command::new(&t.samtools)
        .args(["mpileup", "-B", "-f"])
        .arg(&fa)
        .arg("-l")
        .arg(&sites)
        .args([
            "-q",
            &q.to_string(),
            "-Q",
            &bq.to_string(),
            "-d",
            &d.to_string(),
        ])
        .arg(&bam_path)
        .output()
        .map_err(|e| e.to_string())?;
    let mut ours_out = Vec::new();
    let ours_res = native::dump(
        &bam_path,
        &fa,
        &sites,
        None,
        Opts {
            min_mq: q,
            min_bq: bq,
            max_depth: d,
            baq: opaqs_bam_extractor::pileup::Baq::Off,
        },
        &mut ours_out,
    );
    if !o.status.success() {
        return match ours_res {
            Err(_) => Ok(0),
            Ok(()) => Err(format!(
                "[{params}] samtools refused ({}) but ours produced {} bytes",
                String::from_utf8_lossy(&o.stderr).trim(),
                ours_out.len()
            )),
        };
    }
    if let Err(e) = ours_res {
        let msg = format!("{e:#}");
        if msg.contains("cannot be reproduced") {
            // htslib read heap memory outside a record: there is no defined output to match
            f.undefined_refusals += 1;
            return Ok(0);
        }
        return Err(format!(
            "[{params}] samtools succeeded but ours failed: {msg}"
        ));
    }
    let want = first5(&String::from_utf8_lossy(&o.stdout));
    let got = String::from_utf8_lossy(&ours_out).into_owned();
    let (want, got) = if v125() {
        (inside(&want, &contigs), inside(&got, &contigs))
    } else {
        (want, got)
    };
    if want != got {
        return Err(format!("[{params}] {}", diff_report(&want, &got)));
    }
    let n = want.lines().count();
    f.lines += n;
    for l in want.lines() {
        if let Some(b) = l.split('\t').nth(4) {
            for ch in b.chars().filter(|c| "^$*<>+-".contains(*c)) {
                *f.out_chars.entry(ch).or_default() += 1;
            }
        }
    }
    Ok(n)
}

// ---------------------------------------------------------------- tests

#[test]
#[ignore = "needs samtools 1.24 or 1.25: set OPAQS_SAMTOOLS (see the file header)"]
fn pileup_matches_samtools_on_random_bams() {
    let t = tools();
    assert!(!v125(), "this test needs samtools 1.24 (see `V125`)");
    let seed = seed_from_env();
    let iters = env_usize("OPAQS_DIFF_ITERS", 400);
    let only = std::env::var("OPAQS_DIFF_CASE")
        .ok()
        .and_then(|s| s.parse::<usize>().ok());
    println!("seed {seed}, {iters} cases");
    let mut f = Features::default();
    let mut failures = Vec::new();
    for i in 0..iters {
        if only.is_some_and(|o| o != i) {
            continue;
        }
        let mut rng = Rng(seed ^ (i as u64 + 1).wrapping_mul(0x2545_F491_4F6C_DD1D));
        let dir = tempfile::tempdir().expect("temp dir");
        if let Err(msg) = one_case(&t, dir.path(), &mut rng, &mut f) {
            let kept = dir.keep();
            failures.push(format!(
                "case {i}: {msg}\n  case files kept in {}",
                kept.display()
            ));
            if failures.len() >= 5 {
                break;
            }
        }
    }
    println!(
        "compared {} lines from {} reads ({} pairs, {} stacks); ops {:?}; *SEQ {}, *QUAL {}, \
         MAPQ255 {}, filtered-flag reads {}, mate on other contig {}, past contig end {}, \
         no-ref-op CIGARs {}, zero-length ops {}, bgzip refs {}, CRLF refs {}, reads with aux {}; refused as \
         undefined in samtools {}; output marks {:?}",
        f.lines,
        f.reads,
        f.pairs,
        f.stacks,
        f.ops,
        f.star_seq,
        f.star_qual,
        f.mapq255,
        f.noisy_flags,
        f.other_contig_mate,
        f.past_end,
        f.no_ref_ops,
        f.zero_ops,
        f.gz_refs,
        f.crlf_refs,
        f.with_aux,
        f.undefined_refusals,
        f.out_chars
    );
    assert!(
        failures.is_empty(),
        "{} of the cases differ from samtools (seed {seed}):\n{}",
        failures.len(),
        failures.join("\n")
    );
    if only.is_none() && iters >= 100 {
        // the generator must actually reach the rare paths, or a green run proves nothing
        for ch in ['^', '$', '*', '<', '>', '+', '-'] {
            assert!(
                f.out_chars.get(&ch).copied().unwrap_or(0) > 0,
                "no '{ch}' in any output"
            );
        }
        assert!(f.lines > iters * 5, "only {} lines compared", f.lines);
    }
}

#[test]
#[ignore = "needs samtools 1.24 or 1.25: set OPAQS_SAMTOOLS (see the file header)"]
fn long_cigar_in_cg_tag_matches_samtools() {
    let t = tools();
    let dir = tempfile::tempdir().expect("temp dir");
    let mut rng = Rng(7);
    let len = 40_000usize;
    let contigs = vec![Contig {
        name: "c1".into(),
        seq: (0..len).map(|_| rng.pick(b"ACGT")).collect(),
    }];
    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, fasta_text(&contigs, &mut rng, false)).unwrap();
    run_ok(
        Command::new(&t.samtools).arg("faidx").arg(&fa),
        "samtools faidx",
    );
    let mut f = Features::default();
    let mut reads = Vec::new();
    // 1M1I x 35,000 = 70,000 ops: more than the 65,535 a BAM record's n_cigar can hold
    let ops = 35_000usize;
    let mut text = String::with_capacity(ops * 4);
    for _ in 0..ops {
        text.push_str("1M1I");
    }
    let qlen = ops * 2;
    let seq: String = (0..qlen).map(|_| rng.pick(&['A', 'C', 'G', 'T'])).collect();
    let qual: String = (0..qlen)
        .map(|_| char::from(33 + rng.below(41) as u8))
        .collect();
    reads.push(SamRec {
        name: "long".into(),
        flag: 0,
        contig: 0,
        pos: 100,
        mapq: 60,
        cigar: Cigar {
            text,
            qlen,
            rlen: ops as i64,
        },
        rnext: "*".into(),
        pnext: 0,
        tlen: 0,
        seq,
        qual,
        aux: String::new(),
    });
    for k in 0..200 {
        let pos = rng.range(1, 36_000);
        let mut r = read_at(&mut rng, &mut f, format!("n{k}"), 0, pos);
        r.flag &= !0xf04;
        reads.push(r);
    }
    let sam = dir.path().join("in.sam");
    std::fs::write(&sam, sam_text(&contigs, &reads)).unwrap();
    let bam_path = dir.path().join("in.bam");
    run_ok(
        Command::new(&t.samtools)
            .args(["sort", "--no-PG", "-o"])
            .arg(&bam_path)
            .arg(&sam),
        "samtools sort",
    );
    run_ok(
        Command::new(&t.samtools).arg("index").arg(&bam_path),
        "samtools index",
    );

    // the BAM really stores it as a placeholder + CG tag
    let bai = bam::read_bai(&bam::find_bai(&bam_path).unwrap()).unwrap();
    let first = bai.refs[0]
        .ioffsets
        .iter()
        .copied()
        .find(|&o| o != 0)
        .unwrap_or(0);
    let mut rr = bam::RecordReader::open(&bam_path, first).unwrap();
    let mut found = false;
    while let Some(b) = rr.next_record().unwrap() {
        let r = bam::Rec::parse(b).unwrap();
        if r.name() == b"long" {
            assert_eq!(u16::from_le_bytes([b[12], b[13]]), 2, "placeholder n_cigar");
            assert_eq!(r.cigar().len(), 2 * ops, "CG tag CIGAR");
            found = true;
        }
    }
    assert!(found, "the long read is not in the BAM");

    let sites = dir.path().join("sites.txt");
    let mut s = String::new();
    for p in (90..36_200).step_by(7) {
        let _ = writeln!(s, "c1\t{p}");
    }
    std::fs::write(&sites, s).unwrap();
    let want = first5(&String::from_utf8_lossy(&run_ok(
        Command::new(&t.samtools)
            .args(["mpileup", "-B", "-f"])
            .arg(&fa)
            .arg("-l")
            .arg(&sites)
            .args(["-q", "0", "-Q", "0", "-d", "8000"])
            .arg(&bam_path),
        "samtools mpileup",
    )));
    let mut got = Vec::new();
    native::dump(
        &bam_path,
        &fa,
        &sites,
        None,
        Opts {
            min_mq: 0,
            min_bq: 0,
            max_depth: 8000,
            baq: opaqs_bam_extractor::pileup::Baq::Off,
        },
        &mut got,
    )
    .unwrap();
    let got = String::from_utf8_lossy(&got).into_owned();
    assert!(want.lines().count() > 4000, "too few covered sites");
    assert!(want == got, "{}", diff_report(&want, &got));
}

/// One proper pair per slot whose second mate has no SEQ and starts on the first mate's last
/// base: htslib's overlap code then reads (and rewrites) that mate's aux bytes as SEQ/QUAL.
fn no_seq_pairs(rng: &mut Rng, slots: i64, with_aux: bool) -> Vec<SamRec> {
    let mut f = Features::default();
    let mut out = Vec::new();
    for k in 0..slots {
        let len = rng.range(5, 30);
        let pos1 = 10 + k * 60;
        let pos2 = pos1 + len - 1;
        let seq: String = (0..len).map(|_| rng.pick(&['A', 'C', 'G', 'T'])).collect();
        let qual: String = (0..len)
            .map(|_| char::from(33 + rng.below(45) as u8))
            .collect();
        let name = format!("q{}x{k}", rng.below(1000));
        let aux = if with_aux {
            // the first tag's bytes are what htslib reads as the missing base and quality
            rng.pick(&[
                "\tNM:i:1", "\tRG:Z:a", "\tAS:i:7", "\tMD:Z:3", "\tXS:i:9", "\tOQ:Z:I",
            ])
            .to_string()
        } else {
            String::new()
        };
        let mut a = read_at(rng, &mut f, name.clone(), 0, pos1);
        a.flag = 99;
        a.mapq = 60;
        a.cigar = Cigar {
            text: format!("{len}M"),
            qlen: len as usize,
            rlen: len,
        };
        (a.seq, a.qual) = (seq, qual);
        a.rnext = "=".into();
        a.pnext = pos2;
        a.tlen = len + 4;
        let mut b = read_at(rng, &mut f, name, 0, pos2);
        b.flag = 147;
        b.mapq = 60;
        let l2 = rng.range(1, 20);
        b.cigar = Cigar {
            text: format!("{l2}M"),
            qlen: l2 as usize,
            rlen: l2,
        };
        (b.seq, b.qual) = ("*".into(), "*".into());
        b.aux = aux;
        b.rnext = "=".into();
        b.pnext = pos1;
        b.tlen = -(len + 4);
        out.push(a);
        out.push(b);
    }
    out
}

#[test]
#[ignore = "needs samtools 1.24 or 1.25: set OPAQS_SAMTOOLS (see the file header)"]
fn mate_without_seq_overlap_matches_samtools() {
    let t = tools();
    let seed = seed_from_env();
    println!("seed {seed}");
    let mut rng = Rng(seed);
    let len = 30 * 60 + 100;
    let contigs = vec![Contig {
        name: "c1".into(),
        seq: (0..len).map(|_| rng.pick(b"ACGT")).collect(),
    }];
    let mut compared = 0;
    for round in 0..24 {
        let dir = tempfile::tempdir().expect("temp dir");
        let fa = dir.path().join("ref.fa");
        std::fs::write(&fa, fasta_text(&contigs, &mut rng, false)).unwrap();
        run_ok(
            Command::new(&t.samtools).arg("faidx").arg(&fa),
            "samtools faidx",
        );
        // the last round has no aux at all: htslib then reads heap memory and ours must refuse
        let with_aux = round < 23;
        let reads = no_seq_pairs(&mut rng, 30, with_aux);
        let sam = dir.path().join("in.sam");
        std::fs::write(&sam, sam_text(&contigs, &reads)).unwrap();
        let bam_path = dir.path().join("in.bam");
        run_ok(
            Command::new(&t.samtools)
                .args(["sort", "--no-PG", "-o"])
                .arg(&bam_path)
                .arg(&sam),
            "samtools sort",
        );
        run_ok(
            Command::new(&t.samtools).arg("index").arg(&bam_path),
            "samtools index",
        );
        let sites = dir.path().join("sites.txt");
        let mut s = String::new();
        for p in 1..=len {
            let _ = writeln!(s, "c1\t{p}");
        }
        std::fs::write(&sites, s).unwrap();
        let bq = rng.pick(&[0u8, 10, 20, 25, 30, 40]);
        let mut got = Vec::new();
        let ours = native::dump(
            &bam_path,
            &fa,
            &sites,
            None,
            Opts {
                min_mq: 0,
                min_bq: bq,
                max_depth: 8000,
                baq: opaqs_bam_extractor::pileup::Baq::Off,
            },
            &mut got,
        );
        if !with_aux {
            let e = ours.expect_err("a read without SEQ or aux in a mate overlap must be refused");
            assert!(format!("{e:#}").contains("cannot be reproduced"), "{e:#}");
            continue;
        }
        ours.unwrap_or_else(|e| panic!("round {round}: ours failed: {e:#}"));
        let want = first5(&String::from_utf8_lossy(&run_ok(
            Command::new(&t.samtools)
                .args(["mpileup", "-B", "-f"])
                .arg(&fa)
                .arg("-l")
                .arg(&sites)
                .args(["-q", "0", "-Q", &bq.to_string(), "-d", "8000"])
                .arg(&bam_path),
            "samtools mpileup",
        )));
        let got = String::from_utf8_lossy(&got).into_owned();
        if want != got {
            let kept = dir.keep();
            panic!(
                "round {round} (-Q {bq}): {}\n  case files kept in {}",
                diff_report(&want, &got),
                kept.display()
            );
        }
        compared += want.lines().count();
    }
    println!("compared {compared} lines");
    assert!(compared > 1000);
}

#[test]
#[ignore = "needs samtools 1.24 or 1.25: set OPAQS_SAMTOOLS (see the file header)"]
fn a_stale_index_is_refused() {
    let t = tools();
    let dir = tempfile::tempdir().expect("temp dir");
    let mut rng = Rng(11);
    let contigs = vec![
        Contig {
            name: "c1".into(),
            seq: (0..300).map(|_| rng.pick(b"ACGT")).collect(),
        },
        Contig {
            name: "c2".into(),
            seq: (0..300).map(|_| rng.pick(b"ACGT")).collect(),
        },
    ];
    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, fasta_text(&contigs, &mut rng, false)).unwrap();
    run_ok(
        Command::new(&t.samtools).arg("faidx").arg(&fa),
        "samtools faidx",
    );
    let mut f = Features::default();
    let mut simple = |n: &str, ci: usize, pos: i64| {
        let mut r = read_at(&mut rng, &mut f, n.into(), ci, pos);
        r.flag = 0;
        r.cigar = Cigar {
            text: "20M".into(),
            qlen: 20,
            rlen: 20,
        };
        r.seq = "A".repeat(20);
        r.qual = "I".repeat(20);
        r
    };
    let first: Vec<SamRec> = (0..30usize)
        .map(|k| simple(&format!("a{k}"), k % 2, 10 + k as i64 * 5))
        .collect();
    let mut second: Vec<SamRec> = (0..30usize)
        .map(|k| simple(&format!("a{k}"), k % 2, 10 + k as i64 * 5))
        .collect();
    second.push(simple("extra", 0, 200));
    let build = |name: &str, reads: &[SamRec]| {
        let sam = dir.path().join(format!("{name}.sam"));
        std::fs::write(&sam, sam_text(&contigs, reads)).unwrap();
        let bam = dir.path().join(format!("{name}.bam"));
        run_ok(
            Command::new(&t.samtools)
                .args(["sort", "--no-PG", "-o"])
                .arg(&bam)
                .arg(&sam),
            "samtools sort",
        );
        run_ok(
            Command::new(&t.samtools).arg("index").arg(&bam),
            "samtools index",
        );
        bam
    };
    let a = build("a", &first);
    let b = build("b", &second);
    let sites = dir.path().join("sites.txt");
    std::fs::write(&sites, "c1\t15\nc2\t250\n").unwrap();
    let opts = Opts {
        min_mq: 0,
        min_bq: 0,
        max_depth: 8000,
        baq: opaqs_bam_extractor::pileup::Baq::Off,
    };
    let mut out = Vec::new();
    native::dump(&b, &fa, &sites, None, opts, &mut out).expect("its own index is fine");
    // b's records with a's index
    std::fs::copy(dir.path().join("a.bam.bai"), dir.path().join("b.bam.bai")).unwrap();
    let refused = |what: &str| {
        let e = native::dump(&b, &fa, &sites, None, opts, &mut Vec::new()).expect_err(what);
        assert!(format!("{e:#}").contains("does not belong"), "{e:#}");
    };
    refused("a .bai of another BAM must be refused");
    // An index that knows nothing of a contig: every site there would be a silent no-call.
    let mut only = |ci: usize, name: &str| {
        let part: Vec<SamRec> = (0..30usize)
            .map(|k| k * 2 + ci)
            .filter(|k| *k < 30)
            .map(|k| {
                let mut r = simple(&format!("a{k}"), ci, 10 + k as i64 * 5);
                r.contig = ci;
                r
            })
            .collect();
        build(name, &part);
        std::fs::copy(
            dir.path().join(format!("{name}.bam.bai")),
            dir.path().join("b.bam.bai"),
        )
        .unwrap();
    };
    only(0, "c1only");
    refused("an index without contig 2");
    only(1, "c2only");
    refused("an index without contig 1");
    // and one written for another header
    let bai = std::fs::read(dir.path().join("a.bam.bai")).unwrap();
    let mut short = bai[..4].to_vec();
    short.extend_from_slice(&1u32.to_le_bytes());
    short.extend_from_slice(&bai[8..]);
    std::fs::write(dir.path().join("b.bam.bai"), short).unwrap();
    refused("an index with fewer reference sequences");
    let _ = a;
}

#[test]
#[ignore = "needs samtools 1.24 or 1.25: set OPAQS_SAMTOOLS (see the file header)"]
fn faidx_matches_samtools_on_odd_fastas() {
    let t = tools();
    let seed = seed_from_env();
    println!("seed {seed}");
    let mut rng = Rng(seed);
    let mut failures = Vec::new();
    let mut agreed_refusals = 0;
    for i in 0..120 {
        let dir = tempfile::tempdir().expect("temp dir");
        let big = i % 10 == 0;
        // build the text by hand so odd layouts are possible
        let crlf = rng.chance(250);
        let nl: &[u8] = if crlf { b"\r\n" } else { b"\n" };
        let mut s: Vec<u8> = Vec::new();
        let mut what = Vec::new();
        for k in 0..rng.range(1, 4) {
            s.push(b'>');
            s.extend_from_slice(format!("s{k}").as_bytes());
            if rng.chance(300) {
                s.extend_from_slice(b" desc");
            }
            s.extend_from_slice(nl);
            let len = if big {
                rng.range(70_000, 200_000)
            } else {
                rng.range(0, 300)
            } as usize;
            if len == 0 {
                what.push("empty sequence");
            }
            let w = rng.range(1, 90) as usize;
            let seq: Vec<u8> = (0..len)
                .map(|_| {
                    let b = rng.pick(b"ACGTN");
                    if rng.chance(200) {
                        b.to_ascii_lowercase()
                    } else {
                        b
                    }
                })
                .collect();
            let chunks: Vec<&[u8]> = seq.chunks(w).collect();
            for (ci, line) in chunks.iter().enumerate() {
                let mut line = line.to_vec();
                // a short line in the middle: samtools must refuse, and so must we
                if ci + 2 < chunks.len() && rng.chance(15) {
                    line.pop();
                    what.push("short inner line");
                }
                s.extend_from_slice(&line);
                s.extend_from_slice(nl);
            }
            if rng.chance(60) {
                s.extend_from_slice(nl);
                what.push("blank line");
            }
        }
        if rng.chance(150) {
            while matches!(s.last(), Some(b'\n' | b'\r')) {
                s.pop();
            }
            what.push("no final newline");
        }
        let gz = big || rng.chance(200);
        let fa_plain = dir.path().join("x.fa");
        std::fs::write(&fa_plain, &s).unwrap();
        let fa = if gz {
            let o = run_ok(Command::new(&t.bgzip).arg("-c").arg(&fa_plain), "bgzip");
            let p = dir.path().join("x.fa.gz");
            std::fs::write(&p, o).unwrap();
            p
        } else {
            fa_plain
        };
        let theirs = Command::new(&t.samtools)
            .arg("faidx")
            .arg(&fa)
            .output()
            .unwrap();
        let ours_dir = dir.path().join("ours");
        std::fs::create_dir_all(&ours_dir).unwrap();
        let ours = fasta::build_index(&fa, Some(&ours_dir));
        let name = fa.file_name().unwrap().to_string_lossy().into_owned();
        let label = format!("case {i} (crlf {crlf}, bgzip {gz}, {what:?})");
        // samtools writes a .fai even when it then reports an error for some inputs; compare
        // the outcome, and the bytes when both succeed
        let theirs_ok = theirs.status.success();
        match (theirs_ok, ours.is_ok()) {
            (true, true) => {
                for ext in if gz {
                    &["fai", "gzi"][..]
                } else {
                    &["fai"][..]
                } {
                    let a = std::fs::read(dir.path().join(format!("{name}.{ext}"))).unwrap();
                    let b = std::fs::read(ours_dir.join(format!("{name}.{ext}"))).unwrap();
                    if a != b {
                        failures.push(format!(
                            "{label}: .{ext} differs\n  samtools: {:?}\n  ours    : {:?}",
                            String::from_utf8_lossy(&a),
                            String::from_utf8_lossy(&b)
                        ));
                    }
                }
                // and every sequence reads back as samtools reads it
                let ours_fa = fasta::Fasta::open(&fa).expect("open");
                let mut names: Vec<&String> =
                    ours_fa.index.keys().filter(|n| !n.is_empty()).collect();
                names.sort();
                for n in names {
                    let o = run_ok(
                        Command::new(&t.samtools).arg("faidx").arg(&fa).arg(n),
                        "faidx fetch",
                    );
                    let want: Vec<u8> = o
                        .split(|&b| b == b'\n')
                        .skip(1)
                        .flat_map(|l| l.iter().copied())
                        .collect();
                    let got = ours_fa.fetch_all(n).expect("fetch").unwrap_or_default();
                    if want != got {
                        failures.push(format!(
                            "{label}: sequence {n} reads back differently ({} vs {} bases)",
                            want.len(),
                            got.len()
                        ));
                    }
                }
            }
            (false, false) => agreed_refusals += 1,
            (true, false) => failures.push(format!(
                "{label}: samtools indexed it, ours refused: {:#}",
                ours.unwrap_err()
            )),
            (false, true) => failures.push(format!(
                "{label}: samtools refused ({}), ours indexed it",
                String::from_utf8_lossy(&theirs.stderr).trim()
            )),
        }
        if !failures.is_empty() {
            let kept = dir.keep();
            failures.push(format!("  case files kept in {}", kept.display()));
            break;
        }
    }
    println!("faidx: {agreed_refusals} inputs refused by both");
    assert!(failures.is_empty(), "{}", failures.join("\n"));
}

// ---------------------------------------------------------------- whole extraction

/// The genotype lines of an output (header comments dropped: they carry the date and engine).
fn genotype_lines(path: &Path) -> Vec<String> {
    std::fs::read_to_string(path)
        .expect("output")
        .lines()
        .filter(|l| !l.starts_with('#'))
        .map(str::to_string)
        .collect()
}

fn gz_text(path: &Path) -> String {
    use std::io::Read as _;
    let mut s = String::new();
    flate2::read::MultiGzDecoder::new(std::fs::File::open(path).expect("gz"))
        .read_to_string(&mut s)
        .expect("gunzip");
    s
}

#[test]
#[ignore = "needs samtools 1.24 or 1.25: set OPAQS_SAMTOOLS (see the file header)"]
fn extract_native_and_samtools_engines_agree_end_to_end() {
    use opaqs_bam_extractor::extract::{self, Engine, Params};
    let t = tools();
    let dir = tempfile::tempdir().expect("temp dir");
    let mut rng = Rng(2026);
    let len = 3000usize;
    let mut contigs: Vec<Contig> = ["1", "2"]
        .iter()
        .map(|n| Contig {
            name: (*n).into(),
            seq: (0..len).map(|_| rng.pick(b"ACGT")).collect(),
        })
        .collect();
    // C at 1000, then seven A: the deletion after 1000 sits in a homopolymer, where BAQ lowers
    // the quality of exactly the reads that carry it
    contigs[0].seq[999..1008].copy_from_slice(b"CAAAAAAAG");
    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, fasta_text(&contigs, &mut rng, false)).unwrap();
    run_ok(
        Command::new(&t.samtools).arg("faidx").arg(&fa),
        "samtools faidx",
    );

    // reads copy the reference; contig 1 has a het SNV at 500 and a het 1-base deletion after
    // 1000 (the deleted base is 1001), contig 2 a hom-alt SNV at 700
    let (snv1, del_at, snv2) = (500usize, 1000usize, 700usize);
    let alt = |b: u8| if b == b'A' { b'C' } else { b'A' };
    let mut reads = Vec::new();
    let mut f = Features::default();
    for (ci, c) in contigs.iter().enumerate() {
        let r0 = &c.seq;
        for (k, start) in (1..=len - 100).step_by(4).enumerate() {
            let mut seq: Vec<u8> = r0[start - 1..start - 1 + 100].to_vec();
            let mut cigar = Cigar {
                text: "100M".into(),
                qlen: 100,
                rlen: 100,
            };
            if ci == 0 && k % 2 == 0 && start + 5 <= del_at && start + 100 > del_at + 6 {
                let a = del_at - start + 1;
                let b = 100 - a;
                seq = r0[start - 1..del_at].to_vec();
                seq.extend_from_slice(&r0[del_at + 1..del_at + 1 + b]);
                cigar = Cigar {
                    text: format!("{a}M1D{b}M"),
                    qlen: 100,
                    rlen: 101,
                };
            }
            let site = if ci == 0 { snv1 } else { snv2 };
            if (start..start + 100).contains(&site) && (ci == 1 || k % 2 == 1) {
                let i = site - start;
                if i < seq.len() {
                    seq[i] = alt(r0[site - 1]);
                }
            }
            let mut r = read_at(&mut rng, &mut f, format!("r{ci}_{k}"), ci, start as i64);
            r.flag = if k % 3 == 0 { 16 } else { 0 };
            r.mapq = 60;
            r.cigar = cigar;
            r.seq = String::from_utf8(seq).unwrap();
            r.qual = "I".repeat(100);
            r.aux = String::new();
            reads.push(r);
        }
    }
    let sam = dir.path().join("in.sam");
    std::fs::write(&sam, sam_text(&contigs, &reads)).unwrap();
    let bam_path = dir.path().join("in.bam");
    run_ok(
        Command::new(&t.samtools)
            .args(["sort", "--no-PG", "-o"])
            .arg(&bam_path)
            .arg(&sam),
        "samtools sort",
    );
    run_ok(
        Command::new(&t.samtools).arg("index").arg(&bam_path),
        "samtools index",
    );

    // a dbSNP-like template: an SNV, a deletion and an insertion share position 1000
    let base = |ci: usize, pos: usize| contigs[ci].seq[pos - 1] as char;
    let vcf_text = |extra_c1: usize| {
        let mut v =
            String::from("##fileformat=VCFv4.2\n#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n");
        let mut rows: Vec<(usize, usize, String)> = Vec::new();
        for ci in 0..2 {
            for pos in (20..len - 20).step_by(37) {
                let r = base(ci, pos);
                rows.push((
                    ci,
                    pos,
                    format!(
                        "{}\t{pos}\trs{ci}{pos}\t{r}\t{}\t.\t.\t.",
                        ci + 1,
                        alt(r as u8) as char
                    ),
                ));
            }
        }
        for (ci, pos) in [(0, snv1), (1, snv2)] {
            let r = base(ci, pos);
            rows.push((
                ci,
                pos,
                format!(
                    "{}\t{pos}\trsSNV{ci}\t{r}\t{}\t.\t.\t.",
                    ci + 1,
                    alt(r as u8) as char
                ),
            ));
        }
        let (a, b) = (base(0, del_at), base(0, del_at + 1));
        rows.push((
            0,
            del_at,
            format!(
                "1\t{del_at}\trsSHARED_SNV\t{a}\t{}\t.\t.\t.",
                alt(a as u8) as char
            ),
        ));
        rows.push((
            0,
            del_at,
            format!("1\t{del_at}\trsSHARED_DEL\t{a}{b}\t{a}\t.\t.\t."),
        ));
        rows.push((
            0,
            del_at,
            format!("1\t{del_at}\trsSHARED_INS\t{a}\t{a}G\t.\t.\t."),
        ));
        // the deleted base itself
        rows.push((
            0,
            del_at + 1,
            format!("1\t{}\trsDELETED_BASE\t{b}\tG\t.\t.\t.", del_at + 1),
        ));
        // padding rows that move contig 2 further into the file (for the stale-index case)
        for k in 0..extra_c1 {
            rows.push((
                0,
                2900,
                format!("1\t2900\trsPAD{k}\t{}\tT\t.\t.\t.", base(0, 2900)),
            ));
        }
        rows.sort_by_key(|r| (r.0, r.1));
        for r in rows {
            v.push_str(&r.2);
            v.push('\n');
        }
        v
    };
    let vcf = dir.path().join("tpl.vcf");
    let vcf_gz = dir.path().join("tpl.vcf.gz");
    let write_vcf = |extra: usize| {
        std::fs::write(&vcf, vcf_text(extra)).unwrap();
        let o = run_ok(Command::new(&t.bgzip).arg("-c").arg(&vcf), "bgzip");
        std::fs::write(&vcf_gz, o).unwrap();
    };
    write_vcf(0);
    let tabix = t
        .samtools
        .with_file_name(format!("tabix{}", std::env::consts::EXE_SUFFIX));
    run_ok(
        Command::new(&tabix).args(["-f", "-p", "vcf"]).arg(&vcf_gz),
        "tabix",
    );

    let run = |engine: Engine, name: &str, chroms: Option<Vec<String>>, baq: bool| {
        let out = dir.path().join(name).join("out.txt");
        std::fs::create_dir_all(out.parent().unwrap()).unwrap();
        let p = Params {
            engine,
            samtools: t.samtools.to_string_lossy().into_owned(),
            reference: fa.to_string_lossy().into_owned(),
            bam: bam_path.to_string_lossy().into_owned(),
            template: vcf_gz.to_string_lossy().into_owned(),
            out: out.to_string_lossy().into_owned(),
            sex: Some("male".into()),
            chroms,
            baq,
            snv_only: false,
            force_build: true,
            ..Params::default()
        };
        extract::run_extract(&p).unwrap_or_else(|e| panic!("{name}: {e:#}"));
        out
    };
    let a = run(Engine::Native, "native", None, false);
    let b = run(Engine::Samtools, "samtools", None, false);
    let (ga, gb) = (genotype_lines(&a), genotype_lines(&b));
    assert!(ga.len() > 150, "{} genotype lines", ga.len());
    assert_eq!(ga, gb, "genotypes differ between the engines");
    let ev = |o: &Path| gz_text(Path::new(&format!("{}.sites.tsv.gz", o.display())));
    assert_eq!(ev(&a), ev(&b), "evidence differs between the engines");

    let g = |rsid: &str| {
        ga.iter()
            .find(|l| l.starts_with(&format!("{rsid}\t")))
            .and_then(|l| l.split('\t').nth(3))
            .unwrap_or_else(|| panic!("{rsid} missing"))
            .to_string()
    };
    // each row at the shared position gets the call of its own kind and alleles
    let ref_snv = base(0, del_at);
    assert_eq!(g("rsSHARED_SNV"), format!("{ref_snv}{ref_snv}"));
    assert_eq!(g("rsSHARED_DEL"), "DI");
    assert_eq!(g("rsSHARED_INS"), "DD");
    assert_eq!(g("rsDELETED_BASE"), "--");
    // with BAQ too, although it hides most of the reads that show the deletion
    let q = run(Engine::Samtools, "baq", None, true);
    let (gq, evq) = (genotype_lines(&q), ev(&q));
    let row = |t: &str| {
        gq.iter()
            .find(|l| l.starts_with(t))
            .cloned()
            .unwrap_or_default()
    };
    assert!(row("rsDELETED_BASE\t").ends_with("\t--"), "{evq}");
    assert!(row("rsSHARED_DEL\t").ends_with("\tDI"), "{evq}");
    // the built-in BAQ gives the genotypes samtools' BAQ gives
    let qn = run(Engine::Native, "baq_native", None, true);
    assert_eq!(genotype_lines(&qn), gq, "built-in BAQ against samtools BAQ");
    assert!(
        std::fs::read_to_string(&qn).unwrap().contains(" baq=on "),
        "the header does not say BAQ was on"
    );
    let het = {
        let (r, x) = (base(0, snv1) as u8, alt(base(0, snv1) as u8));
        let mut v = [r, x];
        v.sort_unstable();
        String::from_utf8(v.to_vec()).unwrap()
    };
    assert_eq!(g("rsSNV0"), het);
    let x2 = alt(base(1, snv2) as u8) as char;
    assert_eq!(g("rsSNV1"), format!("{x2}{x2}"));

    // The same reads in a BAM and a reference that call the chromosomes `chr1` and `chr2`, with
    // the template as it is (`1`, `2`): the genotypes are the same, through both engines and
    // with BAQ.
    let chr: Vec<Contig> = contigs
        .iter()
        .map(|c| Contig {
            name: format!("chr{}", c.name),
            seq: c.seq.clone(),
        })
        .collect();
    let renamed_fa = dir.path().join("chr.fa");
    std::fs::write(&renamed_fa, fasta_text(&chr, &mut rng, false)).unwrap();
    run_ok(
        Command::new(&t.samtools).arg("faidx").arg(&renamed_fa),
        "samtools faidx",
    );
    let chr_text = dir.path().join("chr.sam");
    std::fs::write(&chr_text, sam_text(&chr, &reads)).unwrap();
    let renamed_bam = dir.path().join("chr.bam");
    run_ok(
        Command::new(&t.samtools)
            .args(["sort", "--no-PG", "-o"])
            .arg(&renamed_bam)
            .arg(&chr_text),
        "samtools sort",
    );
    run_ok(
        Command::new(&t.samtools).arg("index").arg(&renamed_bam),
        "samtools index",
    );
    let run_chr = |engine: Engine, name: &str, baq: bool| {
        let out = dir.path().join(name).join("out.txt");
        std::fs::create_dir_all(out.parent().unwrap()).unwrap();
        let p = Params {
            engine,
            samtools: t.samtools.to_string_lossy().into_owned(),
            reference: renamed_fa.to_string_lossy().into_owned(),
            bam: renamed_bam.to_string_lossy().into_owned(),
            template: vcf_gz.to_string_lossy().into_owned(),
            out: out.to_string_lossy().into_owned(),
            sex: Some("male".into()),
            baq,
            snv_only: false,
            ..Params::default()
        };
        extract::run_extract(&p).unwrap_or_else(|e| panic!("{name}: {e:#}"));
        genotype_lines(&out)
    };
    assert_eq!(
        run_chr(Engine::Native, "chr_native", false),
        ga,
        "chr names"
    );
    assert_eq!(
        run_chr(Engine::Samtools, "chr_samtools", false),
        ga,
        "chr names, samtools engine"
    );
    assert_eq!(
        run_chr(Engine::Native, "chr_baq", true),
        gq,
        "chr names, BAQ"
    );

    // the header says the template matched the reference; nothing half-written is left
    let head = std::fs::read_to_string(&a).unwrap();
    assert!(
        head.contains("# Template REF check:") && head.contains("(100.00%)"),
        "{head}"
    );
    for d in ["native", "samtools"] {
        for e in std::fs::read_dir(dir.path().join(d)).unwrap().flatten() {
            assert!(
                !e.file_name().to_string_lossy().ends_with(".part"),
                "{:?}",
                e.path()
            );
        }
    }

    // --chroms 2 through the tabix index: exactly the contig-2 rows of the full run
    let want2: Vec<String> = ga
        .iter()
        .filter(|l| l.split('\t').nth(1) == Some("2"))
        .cloned()
        .collect();
    let c2 = run(Engine::Native, "chr2", Some(vec!["2".into()]), false);
    assert_eq!(genotype_lines(&c2), want2);

    // the VCF rewritten under an old .tbi (contig 2 has moved): the index is not trusted
    let old_tbi = std::fs::read(format!("{}.tbi", vcf_gz.display())).unwrap();
    write_vcf(4000);
    std::fs::write(format!("{}.tbi", vcf_gz.display()), old_tbi).unwrap();
    let c2b = run(Engine::Native, "chr2_stale", Some(vec!["2".into()]), false);
    assert_eq!(
        genotype_lines(&c2b),
        want2,
        "a stale .tbi changed the result"
    );
}

/// An engine error in the middle of a run must come back as an error. Until 2.2.0 the thread
/// that prepares the next chromosome kept waiting for a receiver that never went away, so the
/// program hung for ever with two or more chromosomes still to do.
#[test]
#[ignore = "needs samtools 1.24 or 1.25: set OPAQS_SAMTOOLS (see the file header)"]
fn an_engine_error_ends_the_run() {
    use opaqs_bam_extractor::extract::{self, Params};
    let t = tools();
    let dir = tempfile::tempdir().expect("temp dir");
    let mut rng = Rng(5);
    let contigs: Vec<Contig> = (1..=6)
        .map(|n| Contig {
            name: n.to_string(),
            seq: (0..20_000).map(|_| rng.pick(b"ACGT")).collect(),
        })
        .collect();
    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, fasta_text(&contigs, &mut rng, false)).unwrap();
    run_ok(
        Command::new(&t.samtools).arg("faidx").arg(&fa),
        "samtools faidx",
    );
    let mut f = Features::default();
    let mut reads = Vec::new();
    // enough reads on contig 1 for a dozen BGZF blocks
    for k in 0..6000usize {
        let ci = if k < 5900 { 0 } else { 1 + k % 5 };
        let start = 1 + (k * 3) % 19_000;
        let mut r = read_at(&mut rng, &mut f, format!("r{k}"), ci, start as i64);
        r.flag = 0;
        r.mapq = 60;
        r.cigar = Cigar {
            text: "100M".into(),
            qlen: 100,
            rlen: 100,
        };
        r.seq = (0..100).map(|_| rng.pick(b"ACGT") as char).collect();
        r.qual = (0..100).map(|_| rng.pick(b"5678IJ") as char).collect();
        r.aux = String::new();
        reads.push(r);
    }
    let sam = dir.path().join("in.sam");
    std::fs::write(&sam, sam_text(&contigs, &reads)).unwrap();
    let bam_path = dir.path().join("in.bam");
    run_ok(
        Command::new(&t.samtools)
            .args(["sort", "--no-PG", "-o"])
            .arg(&bam_path)
            .arg(&sam),
        "samtools sort",
    );
    run_ok(
        Command::new(&t.samtools).arg("index").arg(&bam_path),
        "samtools index",
    );
    let mut tpl = String::new();
    for c in &contigs {
        for pos in (50..19_000).step_by(500) {
            let _ = writeln!(tpl, "rs{}_{pos}\t{}\t{pos}\tAA", c.name, c.name);
        }
    }
    let template = dir.path().join("tpl.txt");
    std::fs::write(&template, tpl).unwrap();
    let run = |name: &str| {
        let out = dir.path().join(name).join("out.txt");
        std::fs::create_dir_all(out.parent().unwrap()).unwrap();
        let p = Params {
            reference: fa.to_string_lossy().into_owned(),
            bam: bam_path.to_string_lossy().into_owned(),
            template: template.to_string_lossy().into_owned(),
            out: out.to_string_lossy().into_owned(),
            sex: Some("male".into()),
            force_build: true,
            ..Params::default()
        };
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let r = extract::run_extract(&p)
                .map(|_| ())
                .map_err(|e| format!("{e:#}"));
            let _ = tx.send(r);
        });
        let r = rx
            .recv_timeout(std::time::Duration::from_secs(120))
            .expect("the run hangs");
        (r, out)
    };
    run("whole").0.expect("the undamaged BAM");

    // one flipped byte in the middle of contig 1's data (its first and last block stay whole)
    let mut raw = std::fs::read(&bam_path).unwrap();
    let mid = raw.len() / 2;
    raw[mid] ^= 0xff;
    std::fs::write(&bam_path, &raw).unwrap();
    let (r, out) = run("damaged");
    let e = r.expect_err("damaged data must be refused");
    assert!(e.contains("BGZF"), "{e}");
    assert!(!out.exists(), "no result may be left by a failed run");
}

/// Rewrite a `.bai` the way other writers produce it: without htslib's metadata pseudo-bin
/// (`keep_meta = false`), or with the pseudo-bin present but its counts zeroed.
fn rewrite_bai(bai: &[u8], keep_meta: bool) -> Vec<u8> {
    let u32_at = |i: usize| u32::from_le_bytes(bai[i..i + 4].try_into().unwrap());
    let mut out = bai[..8].to_vec();
    let n_ref = u32_at(4) as usize;
    let mut i = 8;
    for _ in 0..n_ref {
        let n_bin = u32_at(i) as usize;
        i += 4;
        let mut bins: Vec<u8> = Vec::new();
        let mut kept = 0u32;
        for _ in 0..n_bin {
            let bin = u32_at(i);
            let n_chunk = u32_at(i + 4) as usize;
            let len = 8 + 16 * n_chunk;
            let mut body = bai[i..i + len].to_vec();
            i += len;
            if bin == 37450 {
                if !keep_meta {
                    continue;
                }
                body[8 + 16..8 + 32].fill(0); // mapped, unmapped = 0
            }
            bins.extend_from_slice(&body);
            kept += 1;
        }
        out.extend_from_slice(&kept.to_le_bytes());
        out.extend_from_slice(&bins);
        let n_intv = u32_at(i) as usize;
        out.extend_from_slice(&bai[i..i + 4 + 8 * n_intv]);
        i += 4 + 8 * n_intv;
    }
    out.extend_from_slice(&bai[i..]);
    out
}

/// Indexes from other writers: no pseudo-bin (older samtools, some aligners), or a pseudo-bin
/// with zero counts. Sites on c1 and c3 only, so c2 must be skipped by reopening at c3, not by
/// streaming through it.
#[test]
#[ignore = "needs samtools 1.24 or 1.25: set OPAQS_SAMTOOLS (see the file header)"]
fn indexes_without_record_counts_still_match_samtools() {
    let t = tools();
    let dir = tempfile::tempdir().expect("temp dir");
    let mut rng = Rng(5);
    let contigs: Vec<Contig> = ["c1", "c2", "c3"]
        .iter()
        .map(|n| Contig {
            name: (*n).into(),
            seq: (0..400).map(|_| rng.pick(b"ACGT")).collect(),
        })
        .collect();
    let fa = dir.path().join("ref.fa");
    std::fs::write(&fa, fasta_text(&contigs, &mut rng, false)).unwrap();
    run_ok(
        Command::new(&t.samtools).arg("faidx").arg(&fa),
        "samtools faidx",
    );
    let mut f = Features::default();
    let mut reads = Vec::new();
    for ci in 0..3 {
        for k in 0..60i64 {
            let mut r = read_at(&mut rng, &mut f, format!("r{ci}_{k}"), ci, 1 + k * 5);
            r.flag = 0;
            r.mapq = 60;
            r.cigar = Cigar {
                text: "50M".into(),
                qlen: 50,
                rlen: 50,
            };
            r.seq = (0..50).map(|_| rng.pick(&['A', 'C', 'G', 'T'])).collect();
            r.qual = "I".repeat(50);
            reads.push(r);
        }
    }
    let sam = dir.path().join("in.sam");
    std::fs::write(&sam, sam_text(&contigs, &reads)).unwrap();
    let bam_path = dir.path().join("in.bam");
    run_ok(
        Command::new(&t.samtools)
            .args(["sort", "--no-PG", "-o"])
            .arg(&bam_path)
            .arg(&sam),
        "samtools sort",
    );
    run_ok(
        Command::new(&t.samtools).arg("index").arg(&bam_path),
        "samtools index",
    );
    let sites = dir.path().join("sites.txt");
    let mut s = String::new();
    for p in (1..=330).step_by(3) {
        let _ = writeln!(s, "c1\t{p}");
        let _ = writeln!(s, "c3\t{p}");
    }
    std::fs::write(&sites, s).unwrap();
    let want = first5(&String::from_utf8_lossy(&run_ok(
        Command::new(&t.samtools)
            .args(["mpileup", "-B", "-f"])
            .arg(&fa)
            .arg("-l")
            .arg(&sites)
            .args(["-q", "0", "-Q", "13", "-d", "8000"])
            .arg(&bam_path),
        "samtools mpileup",
    )));
    assert!(want.lines().count() > 150);
    let bai_path = dir.path().join("in.bam.bai");
    let original = std::fs::read(&bai_path).unwrap();
    for keep_meta in [false, true] {
        std::fs::write(&bai_path, rewrite_bai(&original, keep_meta)).unwrap();
        let parsed = bam::read_bai(&bai_path).unwrap();
        assert!(
            parsed
                .refs
                .iter()
                .all(|r| r.has_meta == keep_meta && r.mapped == 0)
        );
        let mut got = Vec::new();
        native::dump(
            &bam_path,
            &fa,
            &sites,
            None,
            Opts {
                min_mq: 0,
                min_bq: 13,
                max_depth: 8000,
                baq: opaqs_bam_extractor::pileup::Baq::Off,
            },
            &mut got,
        )
        .unwrap_or_else(|e| panic!("pseudo-bin kept={keep_meta}: {e:#}"));
        let got = String::from_utf8_lossy(&got).into_owned();
        assert!(
            want == got,
            "pseudo-bin kept={keep_meta}: {}",
            diff_report(&want, &got)
        );
    }
}

// ---------------------------------------------------------------- BAQ

/// A read as an aligner writes it: taken from the reference at `pos` (1-based), with mismatches,
/// insertions, deletions, skips and clipped ends.
fn aligned_read(rng: &mut Rng, contigs: &[Contig], ci: usize, name: String, pos: i64) -> SamRec {
    let c = &contigs[ci].seq;
    let want = rng.range(25, 150) as usize;
    let (mut text, mut seq) = (String::new(), String::new());
    let (mut qlen, mut rlen) = (0usize, 0i64);
    let mut r = (pos - 1) as usize;
    let random = |rng: &mut Rng, n: usize, seq: &mut String| {
        for _ in 0..n {
            seq.push(rng.pick(b"ACGT") as char);
        }
    };
    if rng.chance(150) {
        let n = rng.range(1, 12) as usize;
        let _ = write!(text, "{n}S");
        random(rng, n, &mut seq);
        qlen += n;
    }
    loop {
        let n = (rng.range(5, 60) as usize).min(c.len() - r);
        let op = match rng.below(20) {
            0 => '=',
            1 => 'X',
            _ => 'M',
        };
        let _ = write!(text, "{n}{op}");
        for k in 0..n {
            if rng.chance(30) {
                random(rng, 1, &mut seq);
            } else {
                seq.push(c[r + k].to_ascii_uppercase() as char);
            }
        }
        r += n;
        qlen += n;
        rlen += n as i64;
        // an indel is always followed by aligned bases
        if qlen >= want || r + 1 >= c.len() {
            break;
        }
        match rng.below(12) {
            0..=2 => {
                let n = rng.range(1, 6) as usize;
                let _ = write!(text, "{n}I");
                random(rng, n, &mut seq);
                qlen += n;
            }
            3..=5 => {
                let n = (rng.range(1, 8) as usize).min(c.len() - r - 1);
                let _ = write!(text, "{n}D");
                r += n;
                rlen += n as i64;
            }
            6 => {
                let n = (rng.range(5, 40) as usize).min(c.len() - r - 1);
                let _ = write!(text, "{n}N");
                r += n;
                rlen += n as i64;
            }
            _ => {}
        }
    }
    if rng.chance(150) {
        let n = rng.range(1, 12) as usize;
        let _ = write!(text, "{n}S");
        random(rng, n, &mut seq);
        qlen += n;
    }
    let qual = if rng.chance(30) {
        "*".to_string()
    } else {
        (0..qlen)
            .map(|_| {
                let q = if rng.chance(100) {
                    rng.range(0, 10)
                } else {
                    rng.range(11, 41)
                };
                (33 + q as u8) as char
            })
            .collect()
    };
    SamRec {
        name,
        flag: if rng.chance(500) { 16 } else { 0 },
        contig: ci,
        pos,
        mapq: rng.pick(&[0u8, 5, 20, 37, 60]),
        cigar: Cigar { text, qlen, rlen },
        rnext: "*".into(),
        pnext: 0,
        tlen: 0,
        seq,
        qual,
        aux: if rng.chance(500) {
            format!("\tNM:i:{}", rng.below(9))
        } else {
            String::new()
        },
    }
}

/// The built-in BAQ (`pileup --baq`, `extract --baq`) against `samtools mpileup` without `-B`:
/// columns 1 to 5 must match byte for byte on reads with indels, clips, skips, low qualities and
/// overlapping mates, over references with `N` and lowercase letters.
#[test]
#[ignore = "needs samtools 1.24 or 1.25: set OPAQS_SAMTOOLS (see the file header)"]
fn baq_pileup_matches_samtools() {
    let t = tools();
    let seed = seed_from_env();
    let rounds = env_usize("OPAQS_DIFF_ITERS", 400).div_ceil(8);
    println!("seed {seed}, {rounds} cases");
    let (mut compared, mut changed_by_baq) = (0usize, 0usize);
    for round in 0..rounds {
        let mut rng = Rng(seed ^ (round as u64 + 1).wrapping_mul(0x2545_F491_4F6C_DD1D));
        let dir = tempfile::tempdir().expect("temp dir");
        let contigs: Vec<Contig> = (1..=2)
            .map(|i| {
                let len = rng.range(200, 1500) as usize;
                let mut seq: Vec<u8> = (0..len).map(|_| rng.pick(b"ACGT")).collect();
                // a stretch of N, a lowercase stretch, and a repeat (where BAQ bites)
                for (what, n) in [(0, 6), (1, 40), (2, 30)] {
                    let at = rng.below((len - 60) as u64) as usize;
                    for k in 0..n {
                        seq[at + k] = match what {
                            0 => b'N',
                            1 => seq[at + k].to_ascii_lowercase(),
                            _ => b"CA"[k % 2],
                        };
                    }
                }
                Contig {
                    name: format!("c{i}"),
                    seq,
                }
            })
            .collect();
        let fa = dir.path().join("ref.fa");
        std::fs::write(&fa, fasta_text(&contigs, &mut rng, false)).unwrap();
        run_ok(
            Command::new(&t.samtools).arg("faidx").arg(&fa),
            "samtools faidx",
        );
        let mut reads = Vec::new();
        for (ci, c) in contigs.iter().enumerate() {
            let len = c.seq.len() as i64;
            for k in 0..len / 3 {
                let pos = rng.range(1, len - 20);
                let mut a = aligned_read(&mut rng, &contigs, ci, format!("r{ci}_{k}"), pos);
                if rng.chance(400) {
                    // a proper pair whose mate starts inside or near this read
                    let mpos = (pos + rng.range(0, 120)).min(len - 20);
                    let mut b = aligned_read(&mut rng, &contigs, ci, a.name.clone(), mpos);
                    let end = (pos + a.cigar.rlen).max(mpos + b.cigar.rlen);
                    (a.flag, b.flag) = (99, 147);
                    (a.rnext, b.rnext) = ("=".into(), "=".into());
                    (a.pnext, b.pnext) = (mpos, pos);
                    (a.tlen, b.tlen) = (end - pos, pos - end);
                    reads.push(b);
                }
                reads.push(a);
            }
        }
        let sam = dir.path().join("in.sam");
        std::fs::write(&sam, sam_text(&contigs, &reads)).unwrap();
        let bam_path = dir.path().join("in.bam");
        run_ok(
            Command::new(&t.samtools)
                .args(["sort", "--no-PG", "-o"])
                .arg(&bam_path)
                .arg(&sam),
            "samtools sort",
        );
        run_ok(
            Command::new(&t.samtools).arg("index").arg(&bam_path),
            "samtools index",
        );
        let sites = dir.path().join("sites.txt");
        let mut s = String::new();
        for c in &contigs {
            for p in 1..=c.seq.len() {
                let _ = writeln!(s, "{}\t{p}", c.name);
            }
        }
        std::fs::write(&sites, s).unwrap();
        let (mq, bq) = (rng.pick(&[0u8, 20]), rng.pick(&[0u8, 13, 20, 30]));
        let samtools = |baq: bool| {
            let mut c = Command::new(&t.samtools);
            c.arg("mpileup");
            if !baq {
                c.arg("-B");
            }
            c.arg("-f").arg(&fa).arg("-l").arg(&sites);
            c.args(["-q", &mq.to_string(), "-Q", &bq.to_string(), "-d", "8000"]);
            c.arg(&bam_path);
            first5(&String::from_utf8_lossy(&run_ok(
                &mut c,
                "samtools mpileup",
            )))
        };
        let want = samtools(true);
        let mut got = Vec::new();
        native::dump(
            &bam_path,
            &fa,
            &sites,
            None,
            Opts {
                min_mq: mq,
                min_bq: bq,
                max_depth: 8000,
                baq: opaqs_bam_extractor::pileup::Baq::On,
            },
            &mut got,
        )
        .unwrap_or_else(|e| panic!("round {round}: ours failed: {e:#}"));
        let got = String::from_utf8_lossy(&got).into_owned();
        if want != got {
            let kept = dir.keep();
            panic!(
                "round {round} (-q {mq} -Q {bq}): {}\n  case files kept in {}",
                diff_report(&want, &got),
                kept.display()
            );
        }
        compared += want.lines().count();
        let plain = samtools(false);
        changed_by_baq += want
            .lines()
            .zip(plain.lines())
            .filter(|(a, b)| a != b)
            .count();
    }
    println!("compared {compared} lines with BAQ; BAQ changed {changed_by_baq} of them");
    assert!(compared > 5000, "too little was compared");
    // a test in which BAQ changes nothing would pass with BAQ switched off
    assert!(changed_by_baq * 20 > compared, "BAQ changed too little");
}
