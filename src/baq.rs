//! BAQ (base alignment quality) without samtools: `sam_prob_realn` of the `opaqs-hts` port of
//! htslib, called on each read the way `samtools mpileup` without `-B` does (flag 3: apply and
//! extend). Only the qualities of the read change.
use crate::bam::Rec;
use anyhow::{Result, bail};
use opaqs_hts::log::Log;
use opaqs_hts::realn::{BAQ_APPLY, BAQ_EXTEND, sam_prob_realn};
use opaqs_hts::record::{Bam1, Core};

/// The record as htslib's `bam_read1` holds it in memory: the name padded with NULs to a
/// multiple of four, and a `CG` tag's long CIGAR in place of its placeholder.
fn bam1(raw: &[u8], log: &mut Log<'_>) -> Option<Bam1> {
    let (x, body) = raw.split_first_chunk::<32>()?;
    let u = |o: usize| u32::from_le_bytes([x[o], x[o + 1], x[o + 2], x[o + 3]]);
    let i = |o: usize| u(o).cast_signed();
    let (x2, x3) = (u(8), u(12));
    let mut l_qname = (x2 & 0xff) as usize;
    let name = body.get(..l_qname)?;
    let rest = &body[l_qname..];
    let mut l_extranul = l_qname.wrapping_neg() & 3;
    let mut data = Vec::with_capacity(raw.len() + 4);
    data.extend_from_slice(name);
    if name.last() != Some(&0) {
        // fixup_missing_qname_nul
        data.push(0);
        l_qname += 1;
        l_extranul = if l_extranul > 0 { l_extranul - 1 } else { 3 };
    }
    data.resize(l_qname + l_extranul, 0);
    data.extend_from_slice(rest);
    let mut b = Bam1 {
        core: Core {
            pos: i64::from(i(4)),
            tid: i(0),
            bin: (x2 >> 16) as u16,
            qual: (x2 >> 8) as u8,
            l_extranul: l_extranul as u8,
            flag: (x3 >> 16) as u16,
            l_qname: (l_qname + l_extranul) as u16,
            n_cigar: x3 & 0xffff,
            l_qseq: i(16),
            mtid: i(20),
            mpos: i64::from(i(24)),
            isize: i64::from(i(28)),
        },
        data,
    };
    (b.tag2cigar(false, false, log) >= 0).then_some(b)
}

/// Lower the qualities in `qual` (the read's QUAL as the pileup holds it) as BAQ does.
/// `refseq` is the whole reference sequence of the read's chromosome.
pub fn apply(r: &Rec<'_>, refseq: &[u8], ref_len: i64, qual: &mut [u8]) -> Result<()> {
    let mut sink = std::io::sink();
    let mut log = Log::new(&mut sink);
    let Some(mut b) = bam1(r.raw(), &mut log) else {
        return Ok(());
    };
    if let Err(e) = sam_prob_realn(&mut b, refseq, ref_len, BAQ_APPLY | BAQ_EXTEND, &mut log) {
        bail!(
            "BAQ on read {}: {}",
            String::from_utf8_lossy(r.name()),
            e.text()
        );
    }
    let o = b.qual_offset();
    if let Some(q) = b.data.get(o..o + qual.len()) {
        qual.copy_from_slice(q);
    }
    Ok(())
}
