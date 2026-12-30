//! BAM characterization: provenance, technology, read geometry, quality, coverage, sex.
use crate::bam::{self, Bai, Header, Rec, RecordReader};
use crate::util::{CHROMS, commas, is_autosome, pct};
use anyhow::{Context, Result};
use std::collections::BTreeMap;
use std::path::Path;

pub const QC_REGIONS: [(&str, u64, u64); 8] = [
    ("1", 50_000_000, 51_000_000),
    ("1", 150_000_000, 151_000_000),
    ("6", 30_000_000, 31_000_000),
    ("11", 65_000_000, 66_000_000),
    ("17", 40_000_000, 41_000_000),
    ("X", 70_000_000, 71_000_000),
    ("Y", 14_000_000, 15_000_000),
    ("MT", 1, 16_569),
];

#[derive(Debug, Default)]
pub struct Sample {
    pub n: u64,
    pub mapped: u64,
    pub paired: u64,
    pub proper: u64,
    pub dup: u64,
    pub secondary: u64,
    pub supplementary: u64,
    pub mate_other: u64,
    pub clipped: u64,
    pub lens: Vec<u32>,
    pub mapq: Vec<u8>,
    pub tlens: Vec<u32>,
    pub fr: u64,
    pub rf: u64,
    pub tandem: u64,
    pub gc: u64,
    pub at: u64,
    pub q_sum: u64,
    pub q_n: u64,
    pub q30: u64,
    pub cig: BTreeMap<char, u64>,
}

/// The BAM header and its `.bai`.
pub fn open_index(bam: &str) -> Result<(Header, Bai)> {
    let p = Path::new(bam);
    let header = bam::read_header(p)?;
    let bai_path = bam::find_bai(p).with_context(|| {
        format!("BAM index not found next to {bam} (need .bai; run `samtools index`).")
    })?;
    let bai = bam::read_bai(&bai_path)?;
    bam::verify_index(p, &header, &bai)?;
    Ok((header, bai))
}

/// The reads `samtools view BAM REGION` would print, in file order, fed to `f` until it says stop.
/// `region` is (chrom, 1-based start, end); `MT` means the whole of MT, as in `QC_REGIONS`.
fn view_region(
    bam: &str,
    header: &Header,
    bai: &Bai,
    (chrom, a, b): (&str, u64, u64),
    f: &mut dyn FnMut(&Rec<'_>, &[u32]) -> bool,
) -> Result<()> {
    let Some(tid) = header.tid(chrom) else {
        return Ok(());
    };
    let Some((ri, first)) = bai.refs.get(tid).and_then(|r| Some((r, r.beg?))) else {
        return Ok(());
    };
    let (beg, end) = if chrom == "MT" {
        (0i64, i64::MAX)
    } else {
        (a as i64 - 1, b as i64)
    };
    // The linear index gives the smallest offset of any read overlapping the window.
    let w = (beg.max(0) >> 14) as usize;
    if w >= ri.ioffsets.len() && !ri.ioffsets.is_empty() {
        return Ok(());
    }
    let start = ri
        .ioffsets
        .get(w)
        .copied()
        .filter(|&v| v != 0)
        .map_or(first, |v| v.max(first));
    let mut rr = RecordReader::open(Path::new(bam), start)?;
    while let Some(bytes) = rr.next_record()? {
        let r = Rec::parse(bytes)?;
        if r.tid() != tid as i32 || r.pos() >= end {
            break;
        }
        let cigar = r.cigar();
        if r.endpos(&cigar) <= beg {
            continue;
        }
        if !f(&r, &cigar) {
            break;
        }
    }
    Ok(())
}

/// Read statistics over `regions` (`samtools view` order), capped per region and in total.
pub fn sample_reads(
    bam: &str,
    header: &Header,
    bai: &Bai,
    regions: &[(&str, u64, u64)],
    max_reads: u64,
    per_region: u64,
) -> Result<Sample> {
    let mut s = Sample::default();
    for &region in regions {
        let mut got = 0;
        view_region(bam, header, bai, region, &mut |r, cigar| {
            if s.n >= max_reads || got >= per_region {
                return false;
            }
            let flag = u32::from(r.flag());
            s.n += 1;
            got += 1;
            if flag & 4 != 0 {
                return true;
            }
            s.mapped += 1;
            s.secondary += u64::from(flag & 0x100 != 0);
            s.supplementary += u64::from(flag & 0x800 != 0);
            s.dup += u64::from(flag & 0x400 != 0);
            // SAM RNEXT is "=" exactly when the mate is on this reference
            let mate_here = r.mtid() == r.tid();
            if flag & 1 != 0 {
                s.paired += 1;
                s.proper += u64::from(flag & 2 != 0);
                s.mate_other += u64::from(!mate_here);
            }
            s.mapq.push(r.mapq());
            let l = r.l_seq();
            if l > 0 {
                s.lens.push(l as u32);
                let (mut gc, mut nn) = (0u64, 0u64);
                for i in 0..l {
                    match bam::NT16_STR[bam::seqi(r.seq(), i) as usize] {
                        b'G' | b'C' => gc += 1,
                        b'N' => nn += 1,
                        _ => {}
                    }
                }
                s.gc += gc;
                s.at += l as u64 - gc - nn;
                let q = r.qual();
                if q[0] != 0xff {
                    for &x in q {
                        let x = u64::from(x.wrapping_add(33).saturating_sub(33));
                        s.q_sum += x;
                        s.q_n += 1;
                        s.q30 += u64::from(x >= 30);
                    }
                }
            }
            if !cigar.is_empty() {
                let mut clip = false;
                for &c in cigar {
                    let ch = bam::cigar_char(c & 0xf);
                    *s.cig.entry(ch).or_default() += u64::from(c >> 4);
                    clip |= ch == 'S' || ch == 'H';
                }
                s.clipped += u64::from(clip);
            }
            if flag & 1 != 0 && flag & 2 != 0 && flag & 0x8 == 0 && flag & 0x900 == 0 && mate_here {
                let tl = r.isize();
                if tl > 0 && tl < 100_000 {
                    s.tlens.push(tl as u32);
                    let (rr, mr) = (flag & 0x10 != 0, flag & 0x20 != 0);
                    if rr == mr {
                        s.tandem += 1;
                    } else if !rr {
                        s.fr += 1;
                    } else {
                        s.rf += 1;
                    }
                }
            }
            true
        })?;
        if s.n >= max_reads {
            break;
        }
    }
    Ok(s)
}

/// `samtools idxstats`: name -> (length, mapped reads), from the index.
pub fn idxstats(header: &Header, bai: &Bai) -> BTreeMap<String, (u64, u64)> {
    header
        .refs
        .iter()
        .enumerate()
        .map(|(i, (n, l))| (n.clone(), (*l, bai.refs.get(i).map_or(0, |r| r.mapped))))
        .collect()
}

#[derive(Debug, Clone, Default)]
pub struct Coverage {
    pub per_chrom: Vec<(String, f64)>,
    pub auto_mean: f64,
    pub x_ratio: f64,
    pub y_ratio: f64,
    pub mt_ratio: f64,
    pub sex: String,
    pub sex_conf: String,
}
impl Coverage {
    pub fn depth(&self, c: &str) -> Option<f64> {
        self.per_chrom.iter().find(|(n, _)| n == c).map(|x| x.1)
    }
}

pub fn coverage(idx: &BTreeMap<String, (u64, u64)>, avg_len: f64) -> Coverage {
    let mut cv = Coverage::default();
    for (c, _) in CHROMS {
        // `1` is `chr1` in many BAMs, `MT` is `chrM`
        let named = idx.get(c).or_else(|| {
            idx.iter()
                .find(|(n, _)| crate::util::norm_chrom(n) == c)
                .map(|x| x.1)
        });
        if let Some(&(len, mapped)) = named
            && len > 0
        {
            cv.per_chrom
                .push((c.to_string(), mapped as f64 * avg_len / len as f64));
        }
    }
    let auto: Vec<f64> = cv
        .per_chrom
        .iter()
        .filter(|(c, _)| is_autosome(c))
        .map(|x| x.1)
        .collect();
    cv.auto_mean = if auto.is_empty() {
        0.0
    } else {
        auto.iter().sum::<f64>() / auto.len() as f64
    };
    let r = |c: &str| {
        if cv.auto_mean > 0.0 {
            cv.depth(c).unwrap_or(0.0) / cv.auto_mean
        } else {
            0.0
        }
    };
    (cv.x_ratio, cv.y_ratio, cv.mt_ratio) = (r("X"), r("Y"), r("MT"));
    (cv.sex, cv.sex_conf) = if cv.x_ratio < 0.75 && cv.y_ratio > 0.10 {
        (
            "male".into(),
            if cv.y_ratio > 0.25 { "high" } else { "medium" }.into(),
        )
    } else if cv.x_ratio >= 0.80 && cv.y_ratio < 0.08 {
        ("female".into(), "high".into())
    } else {
        ("ambiguous".into(), "low".into())
    };
    cv
}

fn median(v: &[u32]) -> f64 {
    if v.is_empty() {
        return 0.0;
    }
    let mut s = v.to_vec();
    s.sort_unstable();
    let m = s.len() / 2;
    if s.len() % 2 == 1 {
        f64::from(s[m])
    } else {
        f64::from(s[m - 1] + s[m]) / 2.0
    }
}
fn mean(v: &[u32]) -> f64 {
    if v.is_empty() {
        0.0
    } else {
        v.iter().map(|&x| f64::from(x)).sum::<f64>() / v.len() as f64
    }
}
fn sd(v: &[u32]) -> f64 {
    if v.len() < 2 {
        return 0.0;
    }
    let m = mean(v);
    (v.iter().map(|&x| (f64::from(x) - m).powi(2)).sum::<f64>() / (v.len() - 1) as f64).sqrt()
}

/// Full text report.
pub fn report(bam: &str, max_reads: u64) -> Result<String> {
    let (header, bai) = open_index(bam)?;
    let hdr = header.text.clone();
    let mut pgs: Vec<BTreeMap<String, String>> = Vec::new();
    let (mut n_sq, mut so, mut rgs) = (0, String::from("?"), Vec::new());
    for l in hdr.lines() {
        let mut it = l.split('\t');
        let tag = it.next().unwrap_or("");
        let kv: BTreeMap<String, String> = it
            .filter_map(|f| f.split_once(':'))
            .map(|(a, b)| (a.into(), b.into()))
            .collect();
        match tag {
            "@SQ" => n_sq += 1,
            "@HD" => so = kv.get("SO").cloned().unwrap_or_default(),
            "@PG" => pgs.push(kv),
            "@RG" => rgs.push(kv),
            _ => {}
        }
    }
    let aligners = [
        "bwa",
        "bowtie",
        "minimap2",
        "pbmm2",
        "dragen",
        "novoalign",
        "isaac",
        "hisat",
    ];
    let alg = pgs
        .iter()
        .find(|p| {
            let n = p
                .get("PN")
                .or(p.get("ID"))
                .map(|s| s.to_lowercase())
                .unwrap_or_default();
            aligners.iter().any(|a| n.contains(a))
        })
        .or(pgs.first());
    let s = sample_reads(bam, &header, &bai, &QC_REGIONS, max_reads, 12_000)?;
    let idx = idxstats(&header, &bai);
    let avg = if s.lens.is_empty() {
        150.0
    } else {
        mean(&s.lens)
    };
    let cv = coverage(&idx, avg);
    let (md, mx) = (median(&s.lens), s.lens.iter().max().copied().unwrap_or(0));
    let cvl = if avg > 0.0 { sd(&s.lens) / avg } else { 0.0 };
    let qmean = if s.q_n > 0 {
        s.q_sum as f64 / s.q_n as f64
    } else {
        0.0
    };
    let cl: String = pgs
        .iter()
        .map(|p| {
            format!(
                "{} {} ",
                p.get("CL").map_or("", |x| x),
                p.get("PN").map_or("", |x| x)
            )
        })
        .collect::<String>()
        .to_lowercase();
    let plat: String = rgs
        .iter()
        .map(|r| format!("{} ", r.get("PL").map_or("", |x| x)))
        .collect::<String>()
        .to_lowercase();
    let (cat, pf) = if plat.contains("pacbio") || cl.contains("pbmm2") || cl.contains("map-pb") {
        ("LONG-READ", "PacBio (declared in header)")
    } else if plat.contains("nanopore") || plat.contains("ont") || cl.contains("map-ont") {
        ("LONG-READ", "Oxford Nanopore (declared in header)")
    } else if md <= 260.0 && cvl < 0.25 {
        (
            "SHORT-READ",
            if cl.contains("bwa") || cl.contains("dragen") {
                "Illumina (or MGI/BGI) short-read"
            } else {
                "Illumina-class short-read"
            },
        )
    } else if md >= 1000.0 {
        (
            "LONG-READ",
            if qmean >= 25.0 && cvl < 0.6 {
                "PacBio HiFi/CCS"
            } else {
                "Oxford Nanopore / PacBio CLR"
            },
        )
    } else {
        (
            "INTERMEDIATE",
            "unusual (linked-read, amplicon, merged pairs?)",
        )
    };
    let mut o = String::new();
    let mut w = |x: String| {
        o.push_str(&x);
        o.push('\n');
    };
    w("=".repeat(78));
    w("  OpaqsBamExtractor BAM CHARACTERIZATION REPORT".into());
    w("=".repeat(78));
    let size = std::fs::metadata(bam).map(|m| m.len()).unwrap_or(0);
    w(format!("  File         : {bam}"));
    w(format!(
        "  Size         : {:.1} GB   contigs: {n_sq}   sort order: {so}",
        size as f64 / 1e9
    ));
    if let Some(a) = alg {
        w(format!(
            "  Aligner      : {} {}",
            a.get("PN").or(a.get("ID")).map_or("?", |x| x),
            a.get("VN").map_or("", |x| x)
        ));
        if let Some(c) = a.get("CL") {
            w(format!(
                "  Align cmd    : {}",
                c.chars().take(120).collect::<String>()
            ));
        }
    }
    if rgs.is_empty() {
        w("  @RG          : (none)".into())
    }
    for r in &rgs {
        w(format!(
            "  @RG          : ID={} SM={} PL={}",
            r.get("ID").map_or("?", |x| x),
            r.get("SM").map_or("-", |x| x),
            r.get("PL").map_or("-", |x| x)
        ));
    }
    w(String::new());
    w(format!("  Category     : {cat}"));
    w(format!("  Platform     : {pf}"));
    w(format!(
        "     • median read length {md:.0} bp, max {mx} bp, length CV {cvl:.2}, mean base quality Q{qmean:.1}"
    ));
    w(String::new());
    w(format!(
        "  Layout       : {}",
        if s.paired * 2 > s.mapped.max(1) {
            "PAIRED-END"
        } else {
            "SINGLE-END"
        }
    ));
    w(format!(
        "  Read length  : mean {avg:.1}  median {md:.0}  min {}  max {mx}",
        s.lens.iter().min().copied().unwrap_or(0)
    ));
    w(format!(
        "  Orientation  : FR (innie)={}  RF (outie)={}  tandem={}",
        commas(s.fr),
        commas(s.rf),
        commas(s.tandem)
    ));
    if !s.tlens.is_empty() {
        w(format!(
            "  Insert size  : mean {:.0}  median {:.0}  SD {:.0} bp  (n={})",
            mean(&s.tlens),
            median(&s.tlens),
            sd(&s.tlens),
            commas(s.tlens.len() as u64)
        ));
    }
    w(String::new());
    w(format!(
        "  Sampled reads: {}   mapped {:.2}%   paired {:.1}%   proper {:.1}%",
        commas(s.n),
        pct(s.mapped, s.n),
        pct(s.paired, s.n),
        pct(s.proper, s.paired)
    ));
    w(format!(
        "  Duplicates   : {:.1}%   clipped {:.1}%   secondary/suppl {}/{}   mate-other-chrom {}",
        pct(s.dup, s.mapped),
        pct(s.clipped, s.mapped),
        s.secondary,
        s.supplementary,
        s.mate_other
    ));
    let mq_ge30 = s.mapq.iter().filter(|&&q| q >= 30).count() as u64;
    let mq0 = s.mapq.iter().filter(|&&q| q == 0).count() as u64;
    w(format!(
        "  MAPQ         : mean {:.1}   ≥30 {:.1}%   =0 {:.1}%",
        s.mapq.iter().map(|&x| f64::from(x)).sum::<f64>() / s.mapq.len().max(1) as f64,
        pct(mq_ge30, s.mapq.len() as u64),
        pct(mq0, s.mapq.len() as u64)
    ));
    w(format!(
        "  Base quality : mean Q{qmean:.1}   ≥Q30 {:.1}%   GC {:.1}%",
        pct(s.q30, s.q_n),
        pct(s.gc, s.gc + s.at)
    ));
    w(format!(
        "  CIGAR bases  : {}",
        s.cig
            .iter()
            .map(|(k, v)| format!("{k}={}", commas(*v)))
            .collect::<Vec<_>>()
            .join(" ")
    ));
    w(String::new());
    let mapped: u64 = idx.values().map(|v| v.1).sum();
    w(format!("  Mapped reads (index): {}", commas(mapped)));
    w(format!(
        "  Genome mean depth  : {:.1}× (raw)   {:.1}× (dedup-adj)",
        cv.auto_mean,
        cv.auto_mean * (1.0 - pct(s.dup, s.mapped) / 100.0)
    ));
    w(format!(
        "  X / Y depth ratio  : X={:.2}×auto  Y={:.2}×auto",
        cv.x_ratio, cv.y_ratio
    ));
    w(format!(
        "  → Genetic sex      : {} (confidence: {})",
        cv.sex.to_uppercase(),
        cv.sex_conf
    ));
    w(format!(
        "  mtDNA depth ratio  : {:.0}×auto (≈{:.0} copies/cell proxy)",
        cv.mt_ratio,
        cv.mt_ratio * 2.0
    ));
    for (c, d) in &cv.per_chrom {
        let bar = ((d / (cv.auto_mean * 1.5).max(1e-9)) * 36.0)
            .round()
            .clamp(0.0, 36.0) as usize;
        w(format!(
            "    {c:<3} {d:8.1}×  {}{}",
            "#".repeat(bar),
            "-".repeat(36 - bar)
        ));
    }
    w("=".repeat(78));
    Ok(o)
}
