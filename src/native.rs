//! Drives the native pileup over a BAM: one sequential pass, chromosome by chromosome.
use crate::bam::{Bai, Header, Rec, RecordReader};
use crate::pileup::{Baq, Column, Opts, Pileup};
use anyhow::{Context, Result, bail};
use std::io::Write;
use std::path::Path;
use std::sync::atomic::{AtomicBool, Ordering};

/// Per-site callback.
pub type OnSite<'a, T> = dyn FnMut(&Job<T>, &Column<'_>) + 'a;

/// One reference sequence to pile up.
#[derive(Debug)]
pub struct Job<T> {
    pub chrom: String,
    /// 0-based sites, sorted and unique.
    pub sites: Vec<u64>,
    pub refseq: Option<Vec<u8>>,
    /// Sites of `sites` at which the column also lists the other indels of its reads between
    /// the two positions given (see `Pileup::with_near`); sorted by site.
    pub near: Vec<(u64, i64, i64)>,
    /// Whatever the caller needs back with the job (its targets, ...).
    pub extra: T,
}

#[derive(Debug, Default, Clone, Copy)]
pub struct JobStats {
    pub records: u64,
    pub emitted: u64,
    pub dropped_by_cap: u64,
}

/// Pile up every job (jobs must come in BAM header order). `on_site` gets
/// each covered site; `on_done` gets each finished job. The caller has checked the index with
/// `bam::verify_index`.
pub fn run<T>(
    bam: &Path,
    header: &Header,
    bai: &Bai,
    opts: Opts,
    jobs: impl IntoIterator<Item = Result<Job<T>>>,
    cancel: &AtomicBool,
    on_site: &mut OnSite<'_, T>,
    on_done: &mut dyn FnMut(Job<T>, JobStats) -> Result<()>,
) -> Result<()> {
    let mut reader: Option<(RecordReader, usize)> = None;
    for job in jobs {
        let job = job?;
        let tid = header
            .tid(&job.chrom)
            .with_context(|| format!("chromosome {} is not in the BAM header", job.chrom))?;
        let mut stats = JobStats::default();
        let start = bai.refs.get(tid).and_then(|r| r.beg);
        // Keep streaming when nothing lies between the last reference read and this one. A
        // reference without any index chunk holds no records; the pseudo-bin counts are not
        // used here because older or foreign indexes do not carry them.
        let contiguous = reader.as_ref().is_some_and(|&(_, last)| {
            last < tid && (last + 1..tid).all(|t| bai.refs.get(t).is_none_or(|r| r.beg.is_none()))
        });
        if !contiguous {
            reader = None;
        }
        if reader.is_none()
            && let Some(v) = start
        {
            reader = Some((RecordReader::open(bam, v)?, tid));
        }
        let ref_len = job.refseq.as_ref().map_or(0, |s| s.len() as i64);
        {
            let new = |baq| -> Result<Pileup<'_>> {
                Ok(Pileup::new(
                    i32::try_from(tid)?,
                    job.refseq.as_deref(),
                    ref_len,
                    &job.sites,
                    Opts { baq, ..opts },
                ))
            };
            // `Baq::Both`: the plain pileup and, beside it, the one with BAQ
            let (mut pl, mut twin) = match opts.baq {
                Baq::Both => (new(Baq::Off)?.with_near(&job.near), Some(new(Baq::On)?)),
                one => (new(one)?.with_near(&job.near), None),
            };
            let mut emit = |c: &Column<'_>| {
                stats.emitted += 1;
                on_site(&job, c);
            };
            let (mut at_eof, mut last_pos) = (false, i64::MIN);
            if start.is_some()
                && let Some((rr, _)) = reader.as_mut()
            {
                let mut n = 0u64;
                loop {
                    n += 1;
                    if n.trailing_zeros() >= 16 && cancel.load(Ordering::Relaxed) {
                        bail!("cancelled");
                    }
                    let Some(bytes) = rr.next_record()? else {
                        at_eof = true;
                        break;
                    };
                    let r = Rec::parse(bytes)?;
                    let rt = r.tid();
                    if rt >= 0 && (rt as usize) < tid {
                        bail!(
                            "the BAM is not sorted by coordinate, or its .bai belongs to another version of it: a {} record follows {} records",
                            header.refs.get(rt as usize).map_or("?", |r| r.0.as_str()),
                            job.chrom
                        );
                    }
                    if rt < 0 || rt as usize != tid {
                        rr.hold();
                        break;
                    }
                    // checked on every record, before any filter can hide a misplaced one
                    if r.pos() < last_pos {
                        bail!(
                            "the BAM is not sorted by coordinate: on {} a read at {} follows one at {}",
                            job.chrom,
                            r.pos() + 1,
                            last_pos + 1
                        );
                    }
                    last_pos = r.pos();
                    stats.records += 1;
                    pl.push(&r, &mut emit)?;
                    if let Some(t) = twin.as_mut() {
                        t.push(&r, &mut emit)?;
                    }
                }
            }
            if at_eof {
                reader = None;
            }
            // htslib's index counts every record of each reference; one pass that read a
            // different number lost or invented records (stale .bai, unsorted or cut BAM).
            if let Some(ix) = bai.refs.get(tid)
                && ix.has_meta
                && ix.mapped + ix.unmapped > 0
                && start.is_some()
                && stats.records != ix.mapped + ix.unmapped
            {
                bail!(
                    "{}: the .bai lists {} records but the BAM holds {} (is the index stale?)",
                    job.chrom,
                    ix.mapped + ix.unmapped,
                    stats.records
                );
            }
            pl.finish(&mut emit)?;
            if let Some(t) = twin.as_mut() {
                t.finish(&mut emit)?;
            }
            stats.dropped_by_cap = pl.dropped_by_cap;
        }
        if let Some((_, last)) = reader.as_mut() {
            *last = tid;
        }
        on_done(job, stats)?;
    }
    Ok(())
}

/// `pileup` debug command: columns 1-5 of `samtools mpileup -f REF -l SITES -r CHROM -B`.
pub fn dump(
    bam: &Path,
    reference: &Path,
    sites_file: &Path,
    chroms: Option<&[String]>,
    opts: Opts,
    out: &mut dyn Write,
) -> Result<()> {
    let header = crate::bam::read_header(bam)?;
    let bai =
        crate::bam::read_bai(&crate::bam::find_bai(bam).context("BAM index (.bai) not found")?)?;
    crate::bam::verify_index(bam, &header, &bai)?;
    let fa = crate::fasta::Fasta::open(reference)?;
    let text = std::fs::read_to_string(sites_file)
        .with_context(|| format!("cannot read {}", sites_file.display()))?;
    let mut per: std::collections::BTreeMap<usize, Vec<u64>> =
        std::collections::BTreeMap::default();
    for l in text.lines() {
        let mut f = l.split('\t');
        let (Some(c), Some(p)) = (f.next(), f.next()) else {
            continue;
        };
        let Ok(p) = p.trim().parse::<u64>() else {
            continue;
        };
        if p == 0 || chroms.is_some_and(|cs| !cs.iter().any(|x| x == c)) {
            continue;
        }
        if let Some(t) = header.tid(c) {
            per.entry(t).or_default().push(p - 1);
        }
    }
    let jobs = per.into_iter().map(|(t, mut s)| {
        s.sort_unstable();
        s.dedup();
        let chrom = header.refs[t].0.clone();
        let refseq = fa.fetch_all(&chrom)?;
        Ok(Job {
            chrom,
            sites: s,
            refseq,
            near: Vec::new(),
            extra: (),
        })
    });
    let mut err: Option<std::io::Error> = None;
    run(
        bam,
        &header,
        &bai,
        opts,
        jobs,
        &AtomicBool::new(false),
        &mut |j, c| {
            if err.is_none() {
                let r = out
                    .write_all(
                        format!(
                            "{}\t{}\t{}\t{}\t",
                            j.chrom,
                            c.pos + 1,
                            c.ref_char as char,
                            c.depth
                        )
                        .as_bytes(),
                    )
                    .and_then(|()| out.write_all(c.bases))
                    .and_then(|()| out.write_all(b"\n"));
                if let Err(e) = r {
                    err = Some(e);
                }
            }
        },
        &mut |_, _| Ok(()),
    )?;
    if let Some(e) = err {
        return Err(e.into());
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::RefIndex;
    use crate::bgzf::tests::bgzf_block;

    /// A one-contig BAM whose 10M reads start at `starts` (0-based), in this order.
    fn bam(dir: &Path, starts: &[i32]) -> std::path::PathBuf {
        let mut b = b"BAM\x01".to_vec();
        for n in [0u32, 1, 2] {
            b.extend_from_slice(&n.to_le_bytes()); // l_text, n_ref, l_name
        }
        b.extend_from_slice(b"1\0");
        b.extend_from_slice(&300u32.to_le_bytes());
        for (k, pos) in starts.iter().enumerate() {
            let name = format!("r{k}\0");
            let mut r = Vec::new();
            r.extend_from_slice(&0i32.to_le_bytes());
            r.extend_from_slice(&pos.to_le_bytes());
            r.extend_from_slice(&[u8::try_from(name.len()).expect("name"), 60, 0, 0]);
            r.extend_from_slice(&1u16.to_le_bytes()); // one CIGAR op
            r.extend_from_slice(&0u16.to_le_bytes()); // flag
            r.extend_from_slice(&10i32.to_le_bytes());
            r.extend_from_slice(&(-1i32).to_le_bytes());
            r.extend_from_slice(&(-1i32).to_le_bytes());
            r.extend_from_slice(&0i32.to_le_bytes());
            r.extend_from_slice(name.as_bytes());
            r.extend_from_slice(&(10u32 << 4).to_le_bytes());
            r.extend_from_slice(&[0x11; 5]); // AAAAAAAAAA
            r.extend_from_slice(&[30; 10]);
            b.extend_from_slice(&u32::try_from(r.len()).expect("len").to_le_bytes());
            b.extend_from_slice(&r);
        }
        let mut raw = bgzf_block(&b);
        raw.extend(bgzf_block(b""));
        let p = dir.join("x.bam");
        std::fs::write(&p, raw).expect("bam");
        p
    }

    fn pile(p: &Path, sites: &[u64], max_depth: usize) -> Result<Vec<(u64, usize, bool)>> {
        let header = crate::bam::read_header(p)?;
        let bai = Bai {
            refs: vec![RefIndex {
                beg: Some(header.end),
                ..RefIndex::default()
            }],
            no_coor: 0,
        };
        let mut got = Vec::new();
        run(
            p,
            &header,
            &bai,
            Opts {
                min_mq: 0,
                min_bq: 0,
                max_depth,
                baq: crate::pileup::Baq::Off,
            },
            [Ok(Job {
                chrom: "1".into(),
                sites: sites.to_vec(),
                refseq: Some(vec![b'A'; 300]),
                near: Vec::new(),
                extra: (),
            })],
            &AtomicBool::new(false),
            &mut |_, c| got.push((c.pos, c.depth, c.capped)),
            &mut |_, _| Ok(()),
        )?;
        Ok(got)
    }

    /// A read out of order that covers no wanted site was dropped before the pileup could see
    /// that the file is not sorted.
    #[test]
    fn a_misplaced_read_is_noticed_even_away_from_the_sites() {
        let dir = tempfile::tempdir().expect("dir");
        let p = bam(dir.path(), &[10, 20, 150]);
        assert_eq!(
            pile(&p, &[15, 200], 8000).expect("sorted"),
            [(15, 1, false)]
        );
        let p = bam(dir.path(), &[10, 150, 90]);
        let e = pile(&p, &[15, 200], 8000).expect_err("not sorted");
        assert!(format!("{e:#}").contains("not sorted"), "{e:#}");
    }

    /// The flag marks exactly the sites a dropped read would have covered.
    #[test]
    fn depth_cap_flags_the_sites_it_touched() {
        let dir = tempfile::tempdir().expect("dir");
        let p = bam(dir.path(), &[0, 50, 50, 50, 55, 100]);
        assert_eq!(
            pile(&p, &[5, 52, 59, 62, 105], 2).expect("pile"),
            [
                (5, 1, false),
                (52, 2, true),
                (59, 3, true),
                (62, 1, false),
                (105, 1, false)
            ]
        );
        assert!(pile(&p, &[52, 59], 0).expect("no cap").iter().all(|c| !c.2));
    }
}
