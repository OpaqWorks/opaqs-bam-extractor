//! Native replacement for `samtools mpileup -f REF -l SITES -r CHROM -q MQ -Q BQ -d MAXDEPTH -B`.
//!
//! It produces, at every listed site that has at least one read, the same reference character
//! and the same base column (column 5) as samtools/htslib 1.24, byte for byte, so the existing
//! parsers and callers are reused unchanged. The rules ported from the C sources:
//! * read filters (`mplp_func`): unmapped, secondary, QC-fail and duplicate reads are dropped;
//!   reads that overlap no listed site; reads starting past the reference end; MAPQ < `-q`;
//!   paired reads that are not properly paired (no-orphan).
//! * the depth cap (`bam_plp_push`): a read is dropped when it starts at the iterator position
//!   and the buffer already holds more than `-d` reads.
//! * mate overlap (`overlap_push` / `tweak_overlap_quality`): where both reads of a proper pair
//!   cover a base, one copy gets the summed quality and the other zero (or 0.8x on mismatch);
//!   which mate keeps it is chosen from a hash of the read name, as in htslib >= 1.13.
//! * the per-read state at a site (`resolve_cigar2`) and its text (`pileup_seq`), including
//!   `^`+MAPQ, `$`, `*`, `>`/`<`, `+N`/`-N` with their bases, and `*` for an all-filtered column.
//!
//! Only listed sites are resolved: positions in between are never touched, which is where the
//! speed comes from. The iterator's position and buffer count are tracked exactly, because the
//! depth cap and the overlap table depend on them.
use crate::bam::{
    CDEL, CDIFF, CEQUAL, CHARD_CLIP, CINS, CMATCH, CPAD, CREF_SKIP, CSOFT_CLIP, FDUP, FMUNMAP,
    FPAIRED, FPROPER, FQCFAIL, FREVERSE, FSECONDARY, FUNMAP, NT16_STR, Rec, seqi,
};
use anyhow::{Result, bail};
use std::cmp::Reverse;
use std::collections::{BinaryHeap, HashMap, VecDeque};
use std::hash::{BuildHasherDefault, Hasher};

/// htslib `seq_nt16_table`: ASCII -> 4-bit base code.
pub const NT16_TABLE: [u8; 256] = {
    let mut t = [15u8; 256];
    let pairs: [(u8, u8); 17] = [
        (b'=', 0),
        (b'A', 1),
        (b'C', 2),
        (b'M', 3),
        (b'G', 4),
        (b'R', 5),
        (b'S', 6),
        (b'V', 7),
        (b'T', 8),
        (b'U', 8),
        (b'W', 9),
        (b'Y', 10),
        (b'H', 11),
        (b'K', 12),
        (b'D', 13),
        (b'B', 14),
        (b'N', 15),
    ];
    let mut i = 0;
    while i < pairs.len() {
        let (c, v) = pairs[i];
        t[c as usize] = v;
        if c != b'=' {
            t[(c + 32) as usize] = v;
        }
        i += 1;
    }
    // htslib maps the digits 0-3 to A, C, G, T as well.
    t[b'0' as usize] = 1;
    t[b'1' as usize] = 2;
    t[b'2' as usize] = 4;
    t[b'3' as usize] = 8;
    t
};
const UC: &[u8; 16] = b".ACMGRSVTWYHKDBN";
const LC: &[u8; 16] = b",acmgrsvtwyhkdbn";

/// What to do about BAQ (base alignment quality, `samtools mpileup` without `-B`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum Baq {
    /// As `mpileup -B`: qualities as they are in the BAM.
    #[default]
    Off,
    /// As `mpileup` without `-B`.
    On,
    /// Both pileups in one pass over the BAM; [`Column::baq`] says which one a column is from.
    Both,
}

#[derive(Debug, Clone, Copy)]
pub struct Opts {
    pub min_mq: u8,
    pub min_bq: u8,
    pub max_depth: usize,
    pub baq: Baq,
}

/// One read held in the pileup buffer (an htslib `lbnode_t`).
#[derive(Debug, Default)]
struct Node {
    beg: i64,
    end: i64,
    flag: u16,
    mapq: u8,
    name: Vec<u8>,
    name_key: u64,
    cigar: Vec<u32>,
    seq: Vec<u8>,
    l_qseq: usize,
    qual: Vec<u8>,
    /// For a read without SEQ only: the aux bytes htslib keeps right after QUAL, which its
    /// overlap code reads and writes as if they were QUAL (see `Mem`).
    after: Vec<u8>,
    // resolve_cigar2 cursor: k = cigar index (-1 = never resolved), x/y = ref/query start of k
    k: isize,
    x: i64,
    y: i64,
    /// Position at which the cursor reached `k`.
    at: i64,
    /// For a one-op CIGAR that is not M/=/X: the word htslib reads as `cigar[-1]` (see
    /// `resolve`).
    phantom: u32,
    removed: bool,
}

/// What `resolve_cigar2` reports for one read at one position.
#[derive(Debug, Clone, Copy)]
struct Site {
    qpos: usize,
    is_del: bool,
    is_refskip: bool,
    indel: i64,
    is_head: bool,
    is_tail: bool,
    /// Index of the CIGAR op after the current one (`cigar_ind + 1`).
    next: usize,
}

/// The pileup of one reference sequence.
#[derive(Debug)]
pub struct Pileup<'a> {
    tid: i32,
    refseq: Option<&'a [u8]>,
    ref_len: i64,
    /// 0-based listed sites, sorted, unique.
    sites: &'a [u64],
    bed_i: usize,
    emit_i: usize,
    opts: Opts,
    slab: Vec<Node>,
    free: Vec<usize>,
    list: VecDeque<usize>,
    live: usize,
    ends: BinaryHeap<Reverse<(i64, usize)>>,
    olap: Olap,
    /// The htslib iterator's (tid, pos) between reads.
    iter_tid: i32,
    iter_pos: i64,
    pub dropped_by_cap: u64,
    /// Where the furthest read left out by the depth cap would have ended.
    cap_end: i64,
    line: Vec<u8>,
    spans: Vec<(i64, i64)>,
    /// Sites (0-based, sorted) whose column also lists the other indels of its reads between
    /// the two positions given with the site.
    near_sites: &'a [(u64, i64, i64)],
    near_i: usize,
    near: Vec<NearIndel>,
    near_seq: Vec<u8>,
}

/// An indel in the alignment of one read of a column, other than the one right after the
/// column's own base (which the base column shows).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct NearIndel {
    /// Index of the read in the column (as in `Column::spans`).
    pub read: u32,
    /// 0-based position of the base before the indel.
    pub anchor: i64,
    /// Bases inserted (above zero) or deleted (below zero).
    pub len: i32,
    /// For an insertion: where its bases start in `Column::near_seq`.
    pub seq: u32,
}

/// One emitted site.
#[derive(Debug, Clone, Copy)]
pub struct Column<'c> {
    /// 0-based position.
    pub pos: u64,
    pub ref_char: u8,
    /// Bases passing `-Q`.
    pub depth: usize,
    /// The base column exactly as samtools prints it.
    pub bases: &'c [u8],
    /// First and last reference position (0-based) of each read in `bases`, in the same order.
    /// Empty when the column comes from samtools, whose text does not say.
    pub spans: &'c [(i64, i64)],
    /// The depth cap left out at least one read that covers this site.
    pub capped: bool,
    /// The qualities behind this column went through BAQ.
    pub baq: bool,
    /// For a site given to `Pileup::with_near`: the other indels of the column's reads near
    /// it, in the order of the reads. Empty otherwise.
    pub near: &'c [NearIndel],
    /// The inserted bases of `near` (upper case).
    pub near_seq: &'c [u8],
}
pub type Emit<'e> = dyn FnMut(&Column<'_>) + 'e;

/// The indels of one read with the base before them between `ws` and `we`, except the one at `t`.
fn near_indels(
    n: &Node,
    read: u32,
    t: i64,
    (ws, we): (i64, i64),
    out: &mut Vec<NearIndel>,
    seq: &mut Vec<u8>,
) {
    let (mut x, mut y) = (n.beg, 0usize);
    for &c in &n.cigar {
        let (o, l) = (op(c), oplen(c));
        if x - 1 > we {
            break;
        }
        let here = x > ws && x - 1 != t && l > 0 && l <= i64::from(i32::MAX);
        match o {
            CINS => {
                if here {
                    out.push(NearIndel {
                        read,
                        anchor: x - 1,
                        len: l as i32,
                        seq: seq.len() as u32,
                    });
                    seq.extend((y..y + l as usize).map(|i| {
                        if i < n.l_qseq {
                            NT16_STR[seqi(&n.seq, i) as usize]
                        } else {
                            b'N'
                        }
                    }));
                }
                y += l as usize;
            }
            CDEL => {
                if here {
                    out.push(NearIndel {
                        read,
                        anchor: x - 1,
                        len: -(l as i32),
                        seq: 0,
                    });
                }
                x += l;
            }
            CREF_SKIP => x += l,
            CSOFT_CLIP => y += l as usize,
            o if is_match(o) => {
                x += l;
                y += l as usize;
            }
            _ => {}
        }
    }
}

impl<'a> Pileup<'a> {
    pub fn new(
        tid: i32,
        refseq: Option<&'a [u8]>,
        ref_len: i64,
        sites: &'a [u64],
        opts: Opts,
    ) -> Self {
        // samtools mpileup: `-d 0` means no limit (INT_MAX)
        let mut opts = opts;
        if opts.max_depth == 0 {
            opts.max_depth = i32::MAX as usize;
        }
        Self {
            tid,
            refseq,
            ref_len,
            sites,
            bed_i: 0,
            emit_i: 0,
            opts,
            slab: Vec::new(),
            free: Vec::new(),
            list: VecDeque::new(),
            live: 0,
            ends: BinaryHeap::new(),
            olap: Olap::default(),
            iter_tid: 0,
            iter_pos: 0,
            dropped_by_cap: 0,
            cap_end: 0,
            line: Vec::with_capacity(4096),
            spans: Vec::with_capacity(256),
            near_sites: &[],
            near_i: 0,
            near: Vec::new(),
            near_seq: Vec::new(),
        }
    }

    /// At each of these sites (0-based, sorted, with the first and last position to look at),
    /// the column also lists the other indels of its reads: see `Column::near`.
    #[must_use]
    pub fn with_near(mut self, sites: &'a [(u64, i64, i64)]) -> Self {
        self.near_sites = sites;
        self
    }

    /// Feed the next record of this reference (records must arrive in file order).
    pub fn push(&mut self, r: &Rec<'_>, emit: &mut Emit<'_>) -> Result<()> {
        let flag = r.flag();
        // mplp_func filters
        if r.tid() != self.tid || flag & (FUNMAP | FSECONDARY | FQCFAIL | FDUP) != 0 {
            return Ok(());
        }
        let pos = r.pos();
        let raw_rlen = r.rlen();
        let endpos = pos + raw_rlen.max(1);
        if !self.overlaps_a_site(pos, endpos) {
            return Ok(());
        }
        if self.refseq.is_some() && self.ref_len <= pos {
            return Ok(());
        }
        if r.mapq() < self.opts.min_mq || (flag & FPAIRED != 0 && flag & FPROPER == 0) {
            return Ok(());
        }
        // bam_plp_push: depth cap
        if self.iter_tid == self.tid && self.iter_pos == pos && self.live + 1 > self.opts.max_depth
        {
            self.dropped_by_cap += 1;
            self.cap_end = self.cap_end.max(endpos);
            self.overlap_remove(flag, r.name());
            return Ok(());
        }
        if self.iter_tid == self.tid && pos < self.iter_pos {
            bail!(
                "the BAM is not coordinate-sorted (a read at {pos} follows one at {})",
                self.iter_pos
            );
        }
        let end = pos + raw_rlen;
        let keep = end > self.iter_pos || self.tid > self.iter_tid;
        let prev_pos = if self.iter_tid == self.tid {
            self.iter_pos
        } else {
            pos
        };
        if keep {
            let idx = self.alloc();
            let n = &mut self.slab[idx];
            n.beg = pos;
            n.end = end;
            n.flag = flag;
            n.mapq = r.mapq();
            n.name.clear();
            n.name.extend_from_slice(r.name());
            n.name_key = name_key(r.name());
            r.cigar_into(&mut n.cigar);
            n.seq.clear();
            n.seq.extend_from_slice(r.seq());
            n.l_qseq = r.l_seq();
            n.qual.clear();
            n.qual.extend_from_slice(r.qual());
            if self.opts.baq == Baq::On
                && let Some(refseq) = self.refseq
            {
                crate::baq::apply(r, refseq, self.ref_len, &mut n.qual)?;
            }
            if r.l_seq() == 0 {
                r.aux_in_memory(&mut n.after);
            } else {
                n.after.clear();
            }
            n.k = -1;
            n.x = 0;
            n.y = 0;
            n.phantom = if n.cigar.len() == 1 && !is_match(op(n.cigar[0])) {
                phantom_word(r.raw_qname())
            } else {
                0
            };
            n.removed = false;
            self.list.push_back(idx);
            self.live += 1;
            self.ends.push(Reverse((end, idx)));
            self.overlap_push(idx, r)?;
        }
        // bam_plp64_next then walks every position up to the new read's start.
        self.iter_tid = self.tid;
        self.iter_pos = pos;
        if pos > prev_pos {
            self.emit_before(pos, emit)?;
            self.remove_ended(pos - 1);
        }
        Ok(())
    }

    /// End of this reference: emit every remaining site.
    pub fn finish(&mut self, emit: &mut Emit<'_>) -> Result<()> {
        self.emit_before(i64::MAX, emit)?;
        self.remove_ended(i64::MAX);
        Ok(())
    }

    /// `bed_overlap(pos, endpos)` against the listed sites; reads arrive sorted by `pos`.
    fn overlaps_a_site(&mut self, pos: i64, endpos: i64) -> bool {
        while self.bed_i < self.sites.len() && (self.sites[self.bed_i] as i64) < pos {
            self.bed_i += 1;
        }
        self.bed_i < self.sites.len() && (self.sites[self.bed_i] as i64) < endpos
    }

    fn alloc(&mut self) -> usize {
        if let Some(i) = self.free.pop() {
            i
        } else {
            self.slab.push(Node::default());
            self.slab.len() - 1
        }
    }

    /// Reads with end <= `upto` leave the buffer (and the overlap table), as htslib does when
    /// it reaches position `upto`.
    fn remove_ended(&mut self, upto: i64) {
        while let Some(&Reverse((end, idx))) = self.ends.peek() {
            if end > upto {
                break;
            }
            self.ends.pop();
            let n = &mut self.slab[idx];
            if !n.removed {
                n.removed = true;
                self.live -= 1;
                if n.flag & FUNMAP == 0 && n.flag & FPROPER != 0 && !self.olap.is_empty() {
                    let n = &self.slab[idx];
                    self.olap.remove(n.name_key, &n.name, &self.slab);
                }
            }
        }
        while let Some(&front) = self.list.front() {
            if !self.slab[front].removed {
                break;
            }
            self.list.pop_front();
            self.free.push(front);
        }
    }

    fn emit_before(&mut self, limit: i64, emit: &mut Emit<'_>) -> Result<()> {
        while self.emit_i < self.sites.len() && (self.sites[self.emit_i] as i64) < limit {
            let t = self.sites[self.emit_i] as i64;
            self.emit_i += 1;
            self.emit_site(t, emit)?;
        }
        Ok(())
    }

    fn emit_site(&mut self, t: i64, emit: &mut Emit<'_>) -> Result<()> {
        let mut line = std::mem::take(&mut self.line);
        line.clear();
        self.spans.clear();
        let mut near = std::mem::take(&mut self.near);
        let mut near_seq = std::mem::take(&mut self.near_seq);
        near.clear();
        near_seq.clear();
        while self
            .near_sites
            .get(self.near_i)
            .is_some_and(|s| (s.0 as i64) < t)
        {
            self.near_i += 1;
        }
        let window = self
            .near_sites
            .get(self.near_i)
            .filter(|s| s.0 as i64 == t)
            .map(|s| (s.1, s.2));
        let (mut covered, mut depth) = (0usize, 0usize);
        for li in 0..self.list.len() {
            let idx = self.list[li];
            let n = &self.slab[idx];
            if n.removed || n.beg > t || n.end <= t {
                continue;
            }
            covered += 1;
            let site = resolve(&mut self.slab[idx], t)?;
            let n = &self.slab[idx];
            let q = if site.qpos < n.l_qseq {
                n.qual[site.qpos]
            } else {
                0
            };
            if q < self.opts.min_bq {
                continue;
            }
            depth += 1;
            self.spans.push((n.beg, n.end - 1));
            if let Some(w) = window {
                near_indels(n, (depth - 1) as u32, t, w, &mut near, &mut near_seq);
            }
            self.pileup_seq(n, &site, t, &mut line);
        }
        if covered > 0 {
            if line.is_empty() {
                line.push(b'*');
            }
            let rc = match self.refseq {
                Some(s) if t < self.ref_len => s[t as usize],
                _ => b'N',
            };
            emit(&Column {
                pos: t as u64,
                ref_char: rc,
                depth,
                bases: &line,
                spans: &self.spans,
                // reads are dropped at their start, which no site emitted later can precede
                capped: t < self.cap_end,
                baq: self.opts.baq == Baq::On,
                near: &near,
                near_seq: &near_seq,
            });
        }
        self.near = near;
        self.near_seq = near_seq;
        self.line = line;
        Ok(())
    }

    fn ref_at(&self, p: i64) -> Option<u8> {
        self.refseq.map(|s| {
            if p < self.ref_len {
                s[p as usize]
            } else {
                b'N'
            }
        })
    }

    /// samtools `pileup_seq` (no base modifications, `--reverse-del` off, ends and indels on).
    fn pileup_seq(&self, n: &Node, s: &Site, pos: i64, out: &mut Vec<u8>) {
        let rev = n.flag & FREVERSE != 0;
        if s.is_head {
            out.push(b'^');
            out.push(if n.mapq > 93 { 126 } else { n.mapq + 33 });
        }
        if s.is_del {
            out.push(if s.is_refskip {
                if rev { b'<' } else { b'>' }
            } else {
                b'*'
            });
        } else {
            let mut c = if s.qpos < n.l_qseq {
                seqi(&n.seq, s.qpos)
            } else {
                15
            };
            if let Some(rb) = self.ref_at(pos)
                && c == NT16_TABLE[rb as usize]
            {
                c = 0;
            }
            out.push(if rev { LC[c as usize] } else { UC[c as usize] });
        }
        let mut del_len = -s.indel;
        if s.indel > 0 {
            let (nb, text, d) = insertion(n, s);
            del_len = d;
            out.push(b'+');
            out.extend_from_slice(nb.to_string().as_bytes());
            for &c in &text {
                out.push(if rev {
                    if c == b'*' {
                        b'*'
                    } else {
                        c.to_ascii_lowercase()
                    }
                } else {
                    c.to_ascii_uppercase()
                });
            }
        }
        if del_len > 0 {
            out.extend_from_slice((-del_len).to_string().as_bytes());
            for j in 1..=del_len {
                let c = self.ref_at(pos + j).unwrap_or(b'N');
                out.push(if rev {
                    c.to_ascii_lowercase()
                } else {
                    c.to_ascii_uppercase()
                });
            }
        }
        if s.is_tail {
            out.push(b'$');
        }
    }

    /// htslib `overlap_push` for the read just stored at `idx`.
    fn overlap_push(&mut self, idx: usize, r: &Rec<'_>) -> Result<()> {
        let n = &self.slab[idx];
        if n.flag & FMUNMAP != 0 || n.flag & FPROPER == 0 {
            return Ok(());
        }
        if (r.mtid() >= 0 && r.tid() != r.mtid())
            || (r.isize().abs() >= 2 * n.l_qseq as i64 && r.mpos() >= n.end)
        {
            return Ok(());
        }
        match self.olap.get(n.name_key, &n.name, &self.slab) {
            None => {
                if r.mpos() >= r.pos() || (n.flag & FPAIRED != 0 && r.mpos() == -1) {
                    self.olap.insert(n.name_key, idx, &self.slab);
                }
            }
            Some(a) => {
                tweak_overlap(&mut self.slab, a, idx)?;
                let n = &self.slab[idx];
                self.olap.remove(n.name_key, &n.name, &self.slab);
            }
        }
        Ok(())
    }

    /// htslib `overlap_remove`.
    fn overlap_remove(&mut self, flag: u16, name: &[u8]) {
        if flag & FUNMAP != 0 || flag & FPROPER == 0 {
            return;
        }
        self.olap.remove(name_key(name), name, &self.slab);
    }
}

/// khash `__ac_X31_hash_string` (signed chars, as on x86) then `__ac_Wang_hash`.
fn x31_wang(name: &[u8]) -> u32 {
    let mut h: u32 = 0;
    if let Some((&first, rest)) = name.split_first() {
        h = i32::from(first as i8) as u32;
        for &c in rest {
            h = (h << 5)
                .wrapping_sub(h)
                .wrapping_add(i32::from(c as i8) as u32);
        }
    }
    let mut k = h;
    k = k.wrapping_add(!(k << 15));
    k ^= k >> 10;
    k = k.wrapping_add(k << 3);
    k ^= k >> 6;
    k = k.wrapping_add(!(k << 11));
    k ^= k >> 16;
    k
}

/// 64-bit key for the overlap table (exactness is restored by comparing the names).
fn name_key(name: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf2_9ce4_8422_2325;
    for &b in name {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x0100_0000_01b3);
    }
    h
}

/// The overlap dictionary (qname -> waiting mate), keyed by a hash with an exact-name fallback.
#[derive(Debug, Default)]
struct Olap {
    by_key: HashMap<u64, usize, BuildHasherDefault<PassThrough>>,
    clash: HashMap<Vec<u8>, usize>,
}

/// The overlap keys are already FNV hashes: hash them as themselves.
#[derive(Debug, Default)]
struct PassThrough(u64);
impl Hasher for PassThrough {
    fn finish(&self) -> u64 {
        self.0
    }
    fn write(&mut self, bytes: &[u8]) {
        for &b in bytes {
            self.0 = (self.0 << 8) | u64::from(b);
        }
    }
    fn write_u64(&mut self, v: u64) {
        self.0 = v;
    }
}
impl Olap {
    fn is_empty(&self) -> bool {
        self.by_key.is_empty() && self.clash.is_empty()
    }
    fn get(&self, key: u64, name: &[u8], slab: &[Node]) -> Option<usize> {
        if let Some(&i) = self.by_key.get(&key)
            && slab[i].name == name
        {
            return Some(i);
        }
        self.clash.get(name).copied()
    }
    fn insert(&mut self, key: u64, idx: usize, slab: &[Node]) {
        match self.by_key.get(&key) {
            Some(&i) if slab[i].name != slab[idx].name => {
                self.clash.insert(slab[idx].name.clone(), idx);
            }
            _ => {
                self.by_key.insert(key, idx);
            }
        }
    }
    fn remove(&mut self, key: u64, name: &[u8], slab: &[Node]) {
        if let Some(&i) = self.by_key.get(&key)
            && slab[i].name == name
        {
            self.by_key.remove(&key);
            return;
        }
        self.clash.remove(name);
    }
}

fn op(c: u32) -> u32 {
    c & 0xf
}
fn oplen(c: u32) -> i64 {
    i64::from(c >> 4)
}
fn is_match(o: u32) -> bool {
    matches!(o, CMATCH | CEQUAL | CDIFF)
}
fn is_ref_anchor(o: u32) -> bool {
    matches!(o, CMATCH | CDEL | CREF_SKIP | CEQUAL | CDIFF)
}

/// The 32-bit word just before the CIGAR in an htslib `bam1_t`: the last four bytes of the read
/// name as htslib stores it (NUL-terminated, then NUL-padded to a multiple of 4; a name stored
/// without its NUL gets one, plus three more bytes when it already filled a multiple of 4).
fn phantom_word(qname: &[u8]) -> u32 {
    let l = qname.len();
    let padded = if qname.last() == Some(&0) || l % 4 != 0 {
        l.div_ceil(4) * 4
    } else {
        l + 4
    };
    let mut w = [0u8; 4];
    for (i, b) in w.iter_mut().enumerate() {
        *b = qname.get(padded - 4 + i).copied().unwrap_or(0);
    }
    u32::from_le_bytes(w)
}

/// htslib `resolve_cigar2`, generalised to jump over unvisited positions (the per-position
/// jump is repeated, which is what visiting each position would have done).
fn resolve(n: &mut Node, pos: i64) -> Result<Site> {
    let c = &n.cigar;
    let nc = c.len();
    if nc == 1 && !is_match(op(c[0])) {
        // htslib quirk, kept for byte identity: for a one-op CIGAR that is not M/=/X (in a
        // pileup that means a lone D or N), `resolve_cigar2` never sets its cursor (k stays -1,
        // x = y = 0 from `g_cstate_null`) and reads the op as `cigar[-1]`, i.e. from the end
        // of the read name. Each position resolves the same way, so nothing is carried over.
        let (o, l) = (op(n.phantom), oplen(n.phantom));
        let mut indel = 0;
        if l - 1 == pos && op(c[0]) == CDEL && o != CDEL {
            indel = -oplen(c[0]);
        }
        let (qpos, is_del, is_refskip) = if is_match(o) {
            (usize::try_from(pos).unwrap_or(usize::MAX), false, false)
        } else if o == CDEL || o == CREF_SKIP {
            (0, true, o == CREF_SKIP)
        } else {
            (0, false, false)
        };
        return Ok(Site {
            qpos,
            is_del,
            is_refskip,
            indel,
            is_head: pos == n.beg,
            is_tail: pos == n.end - 1,
            next: 0,
        });
    }
    if n.k == -1 {
        if nc == 1 {
            n.k = 0;
            n.x = n.beg;
            n.y = 0;
        } else {
            let (mut k, mut y) = (0usize, 0i64);
            while k < nc {
                let o = op(c[k]);
                if is_ref_anchor(o) {
                    break;
                } else if o == CINS || o == CSOFT_CLIP {
                    y += oplen(c[k]);
                }
                k += 1;
            }
            if k >= nc {
                bail!("read without an aligned base in its CIGAR");
            }
            n.k = k as isize;
            n.x = n.beg;
            n.y = y;
        }
        n.at = n.beg;
    }
    loop {
        let k = n.k as usize;
        let l = oplen(c[k]);
        // htslib steps position by position and moves on by at most one operation per position,
        // never at the read's first one. That only shows with zero-length operations (`5M0D5M`):
        // the walk rests on the `0D` for one position.
        let leave = (n.at + 1).max(n.x + l);
        if pos < leave {
            break;
        }
        n.at = leave;
        if k + 1 >= nc {
            bail!("CIGAR walk ran off the read (corrupt record)");
        }
        let cur = op(c[k]);
        if is_match(cur) {
            n.y += l;
        }
        n.x += l;
        if is_ref_anchor(op(c[k + 1])) {
            n.k += 1;
        } else {
            let mut k2 = k + 1;
            while k2 < nc {
                let o = op(c[k2]);
                if is_ref_anchor(o) {
                    break;
                } else if o == CINS || o == CSOFT_CLIP {
                    n.y += oplen(c[k2]);
                }
                k2 += 1;
            }
            if k2 >= nc {
                bail!("CIGAR walk ran off the read (corrupt record)");
            }
            n.k = k2 as isize;
        }
    }
    let k = n.k as usize;
    let (o, l) = (op(c[k]), oplen(c[k]));
    let mut indel = 0i64;
    if n.x + l - 1 == pos && k + 1 < nc {
        let (o2, l2) = (op(c[k + 1]), oplen(c[k + 1]));
        if o2 == CDEL && o != CDEL {
            indel = -l2;
            for &cc in &c[k + 2..] {
                if op(cc) == CDEL {
                    indel -= oplen(cc);
                } else {
                    break;
                }
            }
        } else if o2 == CINS {
            indel = l2;
            for &cc in &c[k + 2..] {
                match op(cc) {
                    CINS => indel += oplen(cc),
                    CPAD => {}
                    _ => break,
                }
            }
        } else if o2 == CPAD && k + 2 < nc {
            let mut l3 = 0;
            for &cc in &c[k + 2..] {
                let o3 = op(cc);
                if o3 == CINS {
                    l3 += oplen(cc);
                } else if is_ref_anchor(o3) {
                    break;
                }
            }
            if l3 > 0 {
                indel = l3;
            }
        }
    }
    let (qpos, is_del, is_refskip) = if is_match(o) {
        (n.y + (pos - n.x), false, false)
    } else {
        (n.y, true, o == CREF_SKIP)
    };
    Ok(Site {
        qpos: usize::try_from(qpos).unwrap_or(usize::MAX),
        is_del,
        is_refskip,
        indel,
        is_head: pos == n.beg,
        is_tail: pos == n.end - 1,
        next: k + 1,
    })
}

/// htslib `bam_plp_insertion_mod` without modifications: (base count incl. pads, text, del_len).
fn insertion(n: &Node, s: &Site) -> (i64, Vec<u8>, i64) {
    let c = &n.cigar;
    let mut nb = 0i64;
    for &cc in &c[s.next..] {
        match op(cc) {
            CPAD | CINS => nb += oplen(cc),
            _ => break,
        }
    }
    let mut text = Vec::with_capacity(nb as usize);
    let mut del_len = 0i64;
    let mut j = 1usize;
    for &cc in &c[s.next..] {
        match op(cc) {
            CPAD => text.extend(std::iter::repeat_n(b'*', oplen(cc) as usize)),
            CINS => {
                for _ in 0..oplen(cc) {
                    let q = s.qpos + j - usize::from(s.is_del);
                    text.push(if q < n.l_qseq {
                        NT16_STR[seqi(&n.seq, q) as usize]
                    } else {
                        b'N'
                    });
                    j += 1;
                }
            }
            CDEL => {
                del_len = oplen(cc);
                break;
            }
            _ => break,
        }
    }
    (nb, text, del_len)
}

// ---- tweak_overlap_quality (htslib sam.c), ported with the same integer/float rules ----

const MATCH: i32 = 0;

struct Walk<'c> {
    c: &'c [u32],
    ci: usize,
    icig: i64,
    iseq: i64,
    iref: i64,
}

impl Walk<'_> {
    /// `cigar_iref2iseq_set`
    fn set(&mut self) -> i32 {
        let mut pos = self.iref;
        if pos < 0 {
            return -1;
        }
        self.icig = 0;
        self.iseq = 0;
        self.iref = 0;
        while self.ci < self.c.len() {
            let (cig, ncig) = (op(self.c[self.ci]), oplen(self.c[self.ci]));
            match cig {
                CSOFT_CLIP | CINS => {
                    self.ci += 1;
                    self.iseq += ncig;
                    self.icig = 0;
                }
                CHARD_CLIP | CPAD => {
                    self.ci += 1;
                    self.icig = 0;
                }
                CMATCH | CEQUAL | CDIFF => {
                    pos -= ncig;
                    if pos < 0 {
                        self.icig = ncig + pos;
                        self.iseq += self.icig;
                        self.iref += self.icig;
                        return MATCH;
                    }
                    self.ci += 1;
                    self.iseq += ncig;
                    self.icig = 0;
                    self.iref += ncig;
                }
                CDEL | CREF_SKIP => {
                    pos -= ncig;
                    if pos < 0 {
                        pos = 0;
                    }
                    self.ci += 1;
                    self.icig = 0;
                    self.iref += ncig;
                }
                _ => return -2,
            }
        }
        self.iseq = -1;
        -1
    }

    /// `cigar_iref2iseq_next`
    fn next(&mut self) -> i32 {
        while self.ci < self.c.len() {
            let (cig, ncig) = (op(self.c[self.ci]), oplen(self.c[self.ci]));
            match cig {
                CMATCH | CEQUAL | CDIFF => {
                    if self.icig >= ncig - 1 {
                        self.icig = -1;
                        self.ci += 1;
                        continue;
                    }
                    self.iseq += 1;
                    self.icig += 1;
                    self.iref += 1;
                    return MATCH;
                }
                CDEL | CREF_SKIP => {
                    self.ci += 1;
                    self.iref += ncig;
                    self.icig = -1;
                }
                CINS | CSOFT_CLIP => {
                    self.ci += 1;
                    self.iseq += ncig;
                    self.icig = -1;
                }
                CHARD_CLIP | CPAD => {
                    self.ci += 1;
                    self.icig = -1;
                }
                _ => return -2,
            }
        }
        self.iseq = -1;
        self.iref = -1;
        -1
    }

    fn prev_is_del(&self) -> bool {
        self.ci > 0 && op(self.c[self.ci - 1]) == CDEL
    }
}

fn q08(q: u8) -> u8 {
    (f64::from(q) * 0.8) as u8
}

/// Two distinct mutable nodes of the slab.
fn two(slab: &mut [Node], a: usize, b: usize) -> (&mut Node, &mut Node) {
    if a < b {
        let (l, r) = slab.split_at_mut(b);
        (&mut l[a], &mut r[0])
    } else {
        let (l, r) = slab.split_at_mut(a);
        (&mut r[0], &mut l[b])
    }
}

#[allow(clippy::too_many_lines)]
fn tweak_overlap(slab: &mut [Node], ia: usize, ib: usize) -> Result<()> {
    if ia == ib {
        return Ok(());
    }
    let (a, b) = two(slab, ia, ib);
    let mut iref = b.beg;
    let mut wa = Walk {
        c: &a.cigar,
        ci: 0,
        icig: 0,
        iseq: 0,
        iref: iref - a.beg,
    };
    let mut wb = Walk {
        c: &b.cigar,
        ci: 0,
        icig: 0,
        iseq: 0,
        iref: iref - b.beg,
    };
    let mut a_ret = wa.set();
    if a_ret < 0 {
        return if a_ret < -1 {
            bail!("bad CIGAR in overlap")
        } else {
            Ok(())
        };
    }
    let mut b_ret = wb.set();
    if b_ret < 0 {
        return if b_ret < -1 {
            bail!("bad CIGAR in overlap")
        } else {
            Ok(())
        };
    }
    let (amul, bmul) = if x31_wang(&a.name) & 1 != 0 {
        (1u8, 0u8)
    } else {
        (0, 1)
    };
    let (a_len, b_len) = (a.l_qseq as i64, b.l_qseq as i64);
    let (a_beg, b_beg) = (a.beg, b.beg);
    let mut ma = Mem {
        seq: &a.seq,
        qual: &mut a.qual,
        after: &mut a.after,
        name: &a.name,
    };
    let mut mb = Mem {
        seq: &b.seq,
        qual: &mut b.qual,
        after: &mut b.after,
        name: &b.name,
    };
    loop {
        while a_ret >= 0 && wa.iref >= 0 && wa.iref < iref - a_beg {
            a_ret = wa.next();
        }
        if a_ret < 0 {
            return if a_ret < -1 {
                bail!("bad CIGAR in overlap")
            } else {
                Ok(())
            };
        }
        while b_ret >= 0 && wb.iref >= 0 && wb.iref < iref - b_beg {
            b_ret = wb.next();
        }
        if b_ret < 0 {
            return if b_ret < -1 {
                bail!("bad CIGAR in overlap")
            } else {
                Ok(())
            };
        }
        if iref < wa.iref + a_beg {
            iref = wa.iref + a_beg;
        }
        if iref < wb.iref + b_beg {
            iref = wb.iref + b_beg;
        }
        iref += 1;
        if wa.iref + a_beg != wb.iref + b_beg {
            if wa.iref + a_beg < wb.iref + b_beg && wb.ci > 0 && wb.prev_is_del() {
                loop {
                    let q = ma.qual(wa.iseq)?;
                    ma.set_qual(wa.iseq, if amul != 0 { q08(q) } else { 0 })?;
                    a_ret = wa.next();
                    if a_ret < 0 {
                        return if a_ret < -1 {
                            bail!("bad CIGAR in overlap")
                        } else {
                            Ok(())
                        };
                    }
                    if wa.iref + a_beg >= wb.iref + b_beg {
                        break;
                    }
                }
            } else if wa.ci > 0 && wa.prev_is_del() {
                loop {
                    let q = mb.qual(wb.iseq)?;
                    mb.set_qual(wb.iseq, if bmul != 0 { q08(q) } else { 0 })?;
                    b_ret = wb.next();
                    if b_ret < 0 {
                        return if b_ret < -1 {
                            bail!("bad CIGAR in overlap")
                        } else {
                            Ok(())
                        };
                    }
                    if wb.iref + b_beg >= wa.iref + a_beg {
                        break;
                    }
                }
            } else {
                continue;
            }
        }
        if wa.iseq > a_len || wb.iseq > b_len {
            bail!("overlap walk fell off the read (bad CIGAR)");
        }
        let (ia_, ib_) = (wa.iseq, wb.iseq);
        let (qa, qb) = (ma.qual(ia_)?, mb.qual(ib_)?);
        let (na, nb) = if ma.base(ia_)? == mb.base(ib_)? {
            let qual = (u32::from(qa) + u32::from(qb)).min(200) as u8;
            (amul * qual, bmul * qual)
        } else if qa > qb {
            (q08(qa), 0)
        } else if qa < qb {
            (0, q08(qb))
        } else {
            (
                (f64::from(amul) * 0.8 * f64::from(qa)) as u8,
                (f64::from(bmul) * 0.8 * f64::from(qb)) as u8,
            )
        };
        ma.set_qual(ia_, na)?;
        mb.set_qual(ib_, nb)?;
    }
}

/// A read's SEQ and QUAL as htslib's `tweak_overlap_quality` reaches them through raw
/// pointers. For a read with SEQ the walk stays inside them (its CIGAR covers exactly SEQ);
/// for a read without SEQ, htslib's `iseq > l_qseq` guard lets index 0 through, and SEQ and
/// QUAL both point at the aux data that follows, which it then reads and overwrites. That is
/// reproduced byte for byte; past the end of the record htslib reads leftover heap memory, and
/// no program can reproduce that, so it is refused.
struct Mem<'n> {
    seq: &'n [u8],
    qual: &'n mut [u8],
    after: &'n mut [u8],
    name: &'n [u8],
}

impl Mem<'_> {
    fn outside(&self) -> anyhow::Error {
        anyhow::anyhow!(
            "read {} has no SEQ and overlaps its mate: samtools reads memory outside the \
             record there (an undefined result), so it cannot be reproduced; remove or fix \
             that read",
            String::from_utf8_lossy(self.name)
        )
    }
    fn slot(&self, i: i64) -> Result<usize> {
        usize::try_from(i).map_err(|_| self.outside())
    }
    fn qual(&self, i: i64) -> Result<u8> {
        let i = self.slot(i)?;
        if i < self.qual.len() {
            return Ok(self.qual[i]);
        }
        self.after
            .get(i - self.qual.len())
            .copied()
            .ok_or_else(|| self.outside())
    }
    fn set_qual(&mut self, i: i64, v: u8) -> Result<()> {
        let i = self.slot(i)?;
        if i < self.qual.len() {
            self.qual[i] = v;
            return Ok(());
        }
        let j = i - self.qual.len();
        if j < self.after.len() {
            self.after[j] = v;
            Ok(())
        } else {
            Err(self.outside())
        }
    }
    /// `bam_seqi`: the byte at `i / 2` from the start of SEQ, which runs on into QUAL and aux.
    fn base(&self, i: i64) -> Result<u8> {
        let i = self.slot(i)?;
        let b = i >> 1;
        let byte = if b < self.seq.len() {
            self.seq[b]
        } else if b - self.seq.len() < self.qual.len() {
            self.qual[b - self.seq.len()]
        } else {
            *self
                .after
                .get(b - self.seq.len() - self.qual.len())
                .ok_or_else(|| self.outside())?
        };
        Ok(if i & 1 == 0 { byte >> 4 } else { byte & 0xf })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::bam::rlen;

    #[test]
    fn nt16_table_matches_htslib() {
        assert_eq!(NT16_TABLE[b'A' as usize], 1);
        assert_eq!(NT16_TABLE[b'g' as usize], 4);
        assert_eq!(NT16_TABLE[b'u' as usize], 8);
        assert_eq!(NT16_TABLE[b'=' as usize], 0);
        assert_eq!(NT16_TABLE[b'2' as usize], 4);
        assert_eq!(NT16_TABLE[b'X' as usize], 15);
        assert_eq!(NT16_TABLE[b'n' as usize], 15);
    }

    #[test]
    fn x31_wang_matches_khash() {
        // Reference values computed with the khash C functions.
        assert_eq!(x31_wang(b""), {
            let mut k: u32 = 0;
            k = k.wrapping_add(!(k << 15));
            k ^= k >> 10;
            k = k.wrapping_add(k << 3);
            k ^= k >> 6;
            k = k.wrapping_add(!(k << 11));
            k ^= k >> 16;
            k
        });
        let x31 = |s: &[u8]| {
            s.iter().skip(1).fold(u32::from(s[0]), |h, &c| {
                (h << 5).wrapping_sub(h).wrapping_add(u32::from(c))
            })
        };
        assert_eq!(x31(b"ab"), 97 * 31 + 98);
    }

    fn node(beg: i64, cigar: &[u32], l: usize) -> Node {
        Node {
            beg,
            end: beg + rlen(cigar),
            cigar: cigar.to_vec(),
            l_qseq: l,
            seq: vec![0x11; l.div_ceil(2)],
            qual: vec![30; l],
            k: -1,
            ..Node::default()
        }
    }

    #[test]
    fn resolve_walks_deletions_insertions_and_clips() {
        // 2S 3M 2D 2M 1I 3M at beg 100: ref 100-102 M, 103-104 D, 105-106 M, ins, 107-109 M
        let c = [
            2 << 4 | CSOFT_CLIP,
            3 << 4 | CMATCH,
            2 << 4 | CDEL,
            2 << 4 | CMATCH,
            1 << 4 | CINS,
            3 << 4 | CMATCH,
        ];
        let mut n = node(100, &c, 11);
        let s = resolve(&mut n, 100).expect("resolve");
        assert_eq!((s.qpos, s.is_del, s.is_head), (2, false, true));
        let s = resolve(&mut n, 102).expect("resolve");
        assert_eq!((s.qpos, s.indel), (4, -2));
        let s = resolve(&mut n, 104).expect("resolve");
        assert_eq!((s.is_del, s.qpos, s.indel), (true, 5, 0));
        let s = resolve(&mut n, 106).expect("resolve");
        assert_eq!((s.qpos, s.indel), (6, 1));
        let s = resolve(&mut n, 109).expect("resolve");
        assert_eq!((s.qpos, s.is_tail), (10, true));
    }

    #[test]
    fn resolve_jumping_equals_stepping() {
        let c = [
            3 << 4 | CMATCH,
            1 << 4 | CINS,
            2 << 4 | CDEL,
            4 << 4 | CREF_SKIP,
            5 << 4 | CMATCH,
        ];
        let mut step = node(10, &c, 9);
        let all: Vec<_> = (10..24)
            .map(|p| {
                let s = resolve(&mut step, p).expect("step");
                (s.qpos, s.is_del, s.is_refskip, s.indel)
            })
            .collect();
        for p in 10..24 {
            let mut jump = node(10, &c, 9);
            let s = resolve(&mut jump, p).expect("jump");
            assert_eq!(
                (s.qpos, s.is_del, s.is_refskip, s.indel),
                all[(p - 10) as usize],
                "pos {p}"
            );
        }
    }

    /// htslib rests one position on a zero-length operation (compared with samtools in
    /// tests/differential.rs).
    #[test]
    fn zero_length_operations_hold_the_walk_for_one_position() {
        let zero_del = [5 << 4 | CMATCH, CDEL, 5 << 4 | CMATCH];
        let mut n = node(0, &zero_del, 10);
        let got: Vec<_> = (0..10)
            .map(|p| {
                let s = resolve(&mut n, p).expect("resolve");
                (s.is_del, s.qpos)
            })
            .collect();
        assert_eq!(got[4], (false, 4));
        assert_eq!(got[5], (true, 5));
        assert_eq!(got[6], (false, 6));
        assert_eq!(got[9], (false, 9));
        // a jump straight to the later position lands on the same operation
        let mut n = node(0, &zero_del, 10);
        assert!(resolve(&mut n, 5).expect("resolve").is_del);
        // leading 0D: the read's first position rests on it
        let mut n = node(0, &[CDEL, 5 << 4 | CMATCH], 5);
        assert!(resolve(&mut n, 0).expect("resolve").is_del);
        assert_eq!(resolve(&mut n, 1).expect("resolve").qpos, 1);
    }

    /// Raw BAM record bytes (without the length prefix).
    #[allow(clippy::too_many_arguments)]
    fn rec(
        pos: i32,
        flag: u16,
        name: &str,
        cigar: &[u32],
        seq: &str,
        qual: &[u8],
        mpos: i32,
        isize: i32,
    ) -> Vec<u8> {
        let mut b = Vec::new();
        b.extend_from_slice(&0i32.to_le_bytes()); // tid
        b.extend_from_slice(&pos.to_le_bytes());
        b.push(u8::try_from(name.len() + 1).expect("name"));
        b.push(60); // mapq
        b.extend_from_slice(&0u16.to_le_bytes()); // bin
        b.extend_from_slice(&u16::try_from(cigar.len()).expect("cigar").to_le_bytes());
        b.extend_from_slice(&flag.to_le_bytes());
        b.extend_from_slice(&i32::try_from(seq.len()).expect("seq").to_le_bytes());
        b.extend_from_slice(&0i32.to_le_bytes()); // mate tid
        b.extend_from_slice(&mpos.to_le_bytes());
        b.extend_from_slice(&isize.to_le_bytes());
        b.extend_from_slice(name.as_bytes());
        b.push(0);
        for c in cigar {
            b.extend_from_slice(&c.to_le_bytes());
        }
        let codes: Vec<u8> = seq.bytes().map(|c| NT16_TABLE[c as usize]).collect();
        for pair in codes.chunks(2) {
            b.push(pair[0] << 4 | pair.get(1).copied().unwrap_or(0));
        }
        b.extend_from_slice(qual);
        b
    }

    /// Run the pileup over `reads` and return (pos, depth, column) for each emitted site.
    fn pile(
        refseq: &[u8],
        sites: &[u64],
        max_depth: usize,
        reads: &[Vec<u8>],
    ) -> Vec<(u64, usize, String)> {
        let opts = Opts {
            min_mq: 20,
            min_bq: 20,
            max_depth,
            baq: Baq::Off,
        };
        let mut out = Vec::new();
        let mut pl = Pileup::new(0, Some(refseq), refseq.len() as i64, sites, opts);
        let mut emit = |c: &Column<'_>| {
            assert_eq!(c.depth, c.spans.len(), "one span per printed read");
            out.push((
                c.pos,
                c.depth,
                String::from_utf8_lossy(c.bases).into_owned(),
            ));
        };
        for r in reads {
            pl.push(&Rec::parse(r).expect("record"), &mut emit)
                .expect("push");
        }
        pl.finish(&mut emit).expect("finish");
        drop(pl);
        out
    }

    const M: u32 = CMATCH;

    /// A column of a site given to `with_near` lists the other indels of its reads, and only
    /// those inside the stretch asked for; the indel right after the site's own base is in the
    /// base column and not listed again.
    #[test]
    fn a_near_site_lists_the_other_indels_of_its_reads() {
        let refseq = b"ACGTACGTACGTACGTACGTACGTACGTAC";
        // 5M 1I 5M 2D 5M from 0: a G inserted after base 4, bases 10 and 11 deleted
        let cigar = [
            5 << 4 | M,
            1 << 4 | CINS,
            5 << 4 | M,
            2 << 4 | CDEL,
            5 << 4 | M,
        ];
        let with = rec(0, 0, "w", &cigar, "ACGTAGCGTACACGTA", &[30; 16], -1, 0);
        let plain = rec(
            0,
            0,
            "p",
            &[17 << 4 | M],
            "ACGTACGTACGTACGTA",
            &[30; 17],
            -1,
            0,
        );
        let near_of = |site: u64, from: i64, to: i64| {
            let opts = Opts {
                min_mq: 0,
                min_bq: 0,
                max_depth: 8000,
                baq: Baq::Off,
            };
            let (sites, near) = ([site], [(site, from, to)]);
            let mut got = Vec::new();
            let mut pl = Pileup::new(0, Some(refseq), 30, &sites, opts).with_near(&near);
            let mut emit = |c: &Column<'_>| {
                for i in c.near {
                    let s = i.seq as usize;
                    let bases = if i.len > 0 {
                        String::from_utf8_lossy(&c.near_seq[s..s + i.len as usize]).into_owned()
                    } else {
                        String::new()
                    };
                    got.push((i.read, i.anchor, i.len, bases));
                }
            };
            for r in [&plain, &with] {
                pl.push(&Rec::parse(r).expect("record"), &mut emit)
                    .expect("push");
            }
            pl.finish(&mut emit).expect("finish");
            drop(pl);
            got
        };
        // the second read of the column (index 1) carries both
        assert_eq!(
            near_of(7, 2, 12),
            [(1, 4, 1, "G".to_string()), (1, 9, -2, String::new())]
        );
        assert_eq!(near_of(7, 6, 9), [(1, 9, -2, String::new())]);
        assert_eq!(near_of(7, 5, 8), []);
        // at the site of the insertion itself, only the deletion is "other"
        assert_eq!(near_of(4, 0, 12), [(1, 9, -2, String::new())]);
        // a site that was not asked for lists nothing
        let mut seen = 0;
        let mut pl = Pileup::new(
            0,
            Some(refseq),
            30,
            &[7],
            Opts {
                min_mq: 0,
                min_bq: 0,
                max_depth: 8000,
                baq: Baq::Off,
            },
        );
        let mut emit = |c: &Column<'_>| seen += c.near.len() + c.depth;
        pl.push(&Rec::parse(&with).expect("record"), &mut emit)
            .expect("push");
        pl.finish(&mut emit).expect("finish");
        drop(pl);
        assert_eq!(seen, 1);
    }

    #[test]
    fn marks_strands_and_an_all_filtered_column() {
        let refseq = b"ACGTACGTAC";
        let r1 = rec(0, 0, "r1", &[6 << 4 | M], "ACGTAA", &[30; 6], -1, 0);
        let mut q2 = [30u8; 5];
        q2[1] = 10;
        let r2 = rec(1, FREVERSE, "r2", &[5 << 4 | M], "CGTAC", &q2, -1, 0);
        let r3 = rec(4, 0, "r3", &[3 << 4 | M], "ACG", &[5; 3], -1, 0);
        let got = pile(refseq, &[0, 2, 5, 6, 9], 8000, &[r1, r2, r3]);
        assert_eq!(
            got,
            vec![
                (0, 1, "^].".to_string()),
                (2, 1, ".".to_string()),
                (5, 2, "A$,$".to_string()),
                // covered, but every base fails -Q: samtools prints "*"
                (6, 0, "*".to_string()),
            ]
        );
    }

    #[test]
    fn deletion_and_insertion_text() {
        let refseq = b"AAAACCCCGGGG";
        let d = rec(
            0,
            0,
            "d",
            &[3 << 4 | M, 2 << 4 | CDEL, 3 << 4 | M],
            "AAACCC",
            &[30; 6],
            -1,
            0,
        );
        let i = rec(
            8,
            FREVERSE,
            "i",
            &[2 << 4 | M, 2 << 4 | CINS, 2 << 4 | M],
            "GGTTGG",
            &[30; 6],
            -1,
            0,
        );
        let got = pile(refseq, &[2, 3, 7, 9], 8000, &[d, i]);
        assert_eq!(
            got,
            vec![
                (2, 1, ".-2AC".to_string()),
                (3, 1, "*".to_string()),
                (7, 1, ".$".to_string()),
                (9, 1, ",+2tt".to_string()),
            ]
        );
    }

    #[test]
    fn overlapping_mates_count_once() {
        let refseq = b"ACGTACGTACGTACGTACGT";
        let f = FPAIRED | FPROPER;
        let a = rec(
            0,
            f,
            "pair1",
            &[10 << 4 | M],
            "ACGTACGTAC",
            &[30; 10],
            5,
            15,
        );
        let b = rec(
            5,
            f | FREVERSE,
            "pair1",
            &[10 << 4 | M],
            "CGTACGTACG",
            &[30; 10],
            0,
            -15,
        );
        let got = pile(refseq, &[2, 7, 12], 8000, &[a, b]);
        // In the overlap (5-9) one mate keeps the summed quality, the other drops to 0.
        assert_eq!(got.iter().map(|g| g.1).collect::<Vec<_>>(), vec![1, 1, 1]);
        // Mismatch: the higher-quality base wins.
        let a = rec(
            0,
            f,
            "pair2",
            &[10 << 4 | M],
            "ACGTACGTAC",
            &[30; 10],
            5,
            15,
        );
        let mut qb = [30u8; 10];
        qb[2] = 40;
        let b = rec(
            5,
            f | FREVERSE,
            "pair2",
            &[10 << 4 | M],
            "CGAACGTACG",
            &qb,
            0,
            -15,
        );
        let got = pile(refseq, &[7], 8000, &[a, b]);
        assert_eq!(got, vec![(7, 1, "a".to_string())]);
    }

    #[test]
    fn depth_cap_drops_reads_starting_at_a_full_position() {
        let refseq = b"ACGTACGTAC";
        let reads: Vec<_> = (0..4)
            .map(|k| {
                rec(
                    0,
                    0,
                    &format!("r{k}"),
                    &[5 << 4 | M],
                    "ACGTA",
                    &[30; 5],
                    -1,
                    0,
                )
            })
            .collect();
        let got = pile(refseq, &[2], 2, &reads);
        assert_eq!(got, vec![(2, 2, "..".to_string())]);
    }

    #[test]
    fn unsorted_input_is_refused() {
        let refseq = b"ACGTACGTAC";
        let opts = Opts {
            min_mq: 20,
            min_bq: 20,
            max_depth: 8000,
            baq: Baq::Off,
        };
        let mut pl = Pileup::new(0, Some(refseq), 10, &[1, 2, 3], opts);
        let mut emit = |_: &Column<'_>| {};
        let a = rec(3, 0, "a", &[3 << 4 | M], "TAC", &[30; 3], -1, 0);
        let b = rec(1, 0, "b", &[3 << 4 | M], "CGT", &[30; 3], -1, 0);
        pl.push(&Rec::parse(&a).expect("a"), &mut emit)
            .expect("first");
        assert!(pl.push(&Rec::parse(&b).expect("b"), &mut emit).is_err());
    }

    #[test]
    fn depth_zero_means_no_limit_as_in_samtools() {
        let refseq = b"ACGTACGTAC";
        let reads: Vec<_> = (0..12)
            .map(|k| {
                rec(
                    0,
                    0,
                    &format!("r{k}"),
                    &[5 << 4 | M],
                    "ACGTA",
                    &[30; 5],
                    -1,
                    0,
                )
            })
            .collect();
        let got = pile(refseq, &[2], 0, &reads);
        assert_eq!(got, vec![(2, 12, ".".repeat(12))]);
    }

    #[test]
    fn phantom_word_is_the_end_of_the_padded_name() {
        assert_eq!(phantom_word(b"s98\0"), u32::from_le_bytes(*b"s98\0"));
        assert_eq!(phantom_word(b"ab\0"), u32::from_le_bytes(*b"ab\0\0"));
        assert_eq!(phantom_word(b"abcde\0"), u32::from_le_bytes(*b"e\0\0\0"));
        // no NUL stored: htslib adds one (and three pad bytes when the name filled 4 bytes)
        assert_eq!(phantom_word(b"abc"), u32::from_le_bytes(*b"abc\0"));
        assert_eq!(phantom_word(b"abcd"), 0);
    }

    #[test]
    fn a_lone_deletion_or_skip_resolves_like_htslib() {
        // Seen against samtools 1.24: a read "s98", flag 16, CIGAR 2D, no SEQ printed '<',
        // because htslib takes the op from the name bytes "s98\0" = op N (3).
        let refseq = b"ACGTACGTACGTACGTACGT";
        let mut opts = Opts {
            min_mq: 0,
            min_bq: 0,
            max_depth: 8000,
            baq: Baq::Off,
        };
        let r = rec(5, FREVERSE, "s98", &[2 << 4 | CDEL], "", &[], -1, 0);
        let mut out = Vec::new();
        let mut pl = Pileup::new(0, Some(refseq), 20, &[5, 6], opts);
        let mut emit = |&Column {
                            pos: p,
                            depth: d,
                            bases: col,
                            ..
                        }: &Column<'_>| {
            out.push((p, d, String::from_utf8_lossy(col).into_owned()));
        };
        pl.push(&Rec::parse(&r).expect("rec"), &mut emit)
            .expect("push");
        pl.finish(&mut emit).expect("finish");
        drop(pl);
        assert_eq!(
            out,
            vec![(5, 1, "^]<".to_string()), (6, 1, "<$".to_string())]
        );
        // a name whose last word decodes to M: the base at qpos = pos is past SEQ, so 'N'
        opts.min_bq = 0;
        let r = rec(5, 0, "p15", &[5 << 4 | CDEL], "", &[], -1, 0);
        let mut out = Vec::new();
        let mut pl = Pileup::new(0, Some(refseq), 20, &[5], opts);
        let mut emit = |&Column {
                            pos: p,
                            depth: d,
                            bases: col,
                            ..
                        }: &Column<'_>| {
            out.push((p, d, String::from_utf8_lossy(col).into_owned()));
        };
        pl.push(&Rec::parse(&r).expect("rec"), &mut emit)
            .expect("push");
        pl.finish(&mut emit).expect("finish");
        drop(pl);
        assert_eq!(out, vec![(5, 1, "^]N".to_string())]);
    }
}
