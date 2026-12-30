//! Pileup parsing and genotype callers. The allele-fraction thresholds are those of the
//! validated Python 1.3 caller; which alleles are considered, and which reads may vote at an
//! indel, was rebuilt in 2.2.0 against the GIAB HG002 truth set (see README "Methods").

/// Alt-fraction band separating hom-ref / het / hom-alt. A true het's alt fraction is
/// Binomial(depth, 1/2)/depth: at depth 8 the band keeps 93 % of hets, > 99.9 % by depth 30.
pub const HET_LO: f64 = 0.15;
pub const HET_HI: f64 = 0.85;
/// Hemizygous call needs the winning allele on >= this fraction of reads.
pub const HAP_MIN_FRAC: f64 = 0.80;
/// Paralog guard: depth >= FOLD x chromosome mean AND alt fraction inside this band -> no-call.
pub const SPIKE_FOLD: f64 = 3.0;
pub const SPIKE_AF: (f64, f64) = (0.17, 0.35);
/// A read without an indel speaks for "no indel here" only when it is aligned at least this
/// many bases beyond both ends of the stretch where the indel could sit. Tuned on GIAB HG002
/// chr21, confirmed on chr22 (two-copy indels wrong: 43 % in 2.1.1, 1.1 % with this rule and
/// `INDEL_GAP`).
pub const INDEL_FLANK: i64 = 10;
/// Width of the zone below `HET_HI` in which an indel share fits neither one copy nor two: some
/// reads of a two-copy indel always lose it. On GIAB chr21, 58 of the 83 rows this turns into a
/// no-call had been called wrong.
pub const INDEL_GAP: f64 = 0.15;
use crate::pileup::NearIndel;

/// A genotype, the number of reads it rests on, and its status word.
pub type Call = (String, u32, &'static str);

#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct Counts {
    pub a: u32,
    pub c: u32,
    pub g: u32,
    pub t: u32,
    pub r: u32,
    /// Reads with a deletion here: this base is deleted (`*`) or a deletion starts after it.
    pub del: u32,
    pub ins: u32,
    /// Reads in which this very base is deleted (`*`), a subset of `del`.
    pub star: u32,
}

impl Counts {
    pub fn of(&self, b: u8) -> u32 {
        match b {
            b'A' => self.a,
            b'C' => self.c,
            b'G' => self.g,
            b'T' => self.t,
            _ => 0,
        }
    }
    pub fn depth(&self) -> u32 {
        self.r + self.a + self.c + self.g + self.t
    }
    /// The two most frequent non-reference bases; ties resolve in A,C,G,T order.
    pub fn alt_bases(&self, refb: u8) -> [u8; 2] {
        let (mut x, mut y) = ((b'A', -1i64), (b'A', -1i64));
        for b in *b"ACGT" {
            let n = i64::from(self.of(b));
            if b == refb {
            } else if n > x.1 {
                (x, y) = ((b, n), x);
            } else if n > y.1 {
                y = (b, n);
            }
        }
        [x.0, y.0]
    }
    /// Share of the reads here in which the base itself is deleted.
    fn deleted(&self) -> f64 {
        share(self.star, self.depth() + self.star)
    }
}

fn share(n: u32, of: u32) -> f64 {
    if of == 0 {
        0.0
    } else {
        f64::from(n) / f64::from(of)
    }
}

fn read_len(s: &[u8], mut j: usize) -> (usize, usize) {
    let mut n = 0usize;
    while j < s.len() && s[j].is_ascii_digit() {
        n = n * 10 + usize::from(s[j] - b'0');
        j += 1;
    }
    (n, j)
}

/// Parse the mpileup base column. `^` + its mapq byte (any byte, even `+`) is skipped,
/// `$` ignored, `+N..`/`-N..` runs skipped and tallied, `*` counted as a deletion.
pub fn parse_bases(s: &[u8]) -> Counts {
    let mut c = Counts::default();
    let mut i = 0;
    while i < s.len() {
        match s[i] {
            b'^' => {
                i += 2;
                continue;
            }
            b'.' | b',' => c.r += 1,
            b'A' | b'a' => c.a += 1,
            b'C' | b'c' => c.c += 1,
            b'G' | b'g' => c.g += 1,
            b'T' | b't' => c.t += 1,
            b'*' => {
                c.del += 1;
                c.star += 1;
            }
            sign @ (b'+' | b'-') => {
                let (len, j) = read_len(s, i + 1);
                if sign == b'+' {
                    c.ins += 1;
                } else {
                    c.del += 1;
                }
                i = j + len;
                continue;
            }
            _ => {}
        }
        i += 1;
    }
    c
}

/// Diploid SNV call. An allele counts as present when it is on more than the band's low edge
/// of the reads. Exactly one or two present alleles give a genotype, whichever bases they are;
/// anything else is a no-call, never a guess.
pub fn call_diploid(
    refb: u8,
    c: &Counts,
    min_dp: u32,
    lo: f64,
    hi: f64,
    mean_depth: Option<f64>,
) -> Call {
    let dp = c.depth();
    let no = |st| ("--".to_string(), dp, st);
    // One copy (or both) of this base is deleted: two letters would claim two copies.
    if dp + c.star >= min_dp.max(1) && c.deleted() > lo {
        return no("deletion");
    }
    if dp < min_dp.max(1) {
        return no("nocall");
    }
    let [alt, alt2] = c.alt_bases(refb);
    let af = share(c.of(alt), dp);
    if let Some(m) = mean_depth
        && m > 0.0
        && f64::from(dp) >= SPIKE_FOLD * m
        && (SPIKE_AF.0..=SPIKE_AF.1).contains(&af)
    {
        return no("paralog-suspect");
    }
    let two = |a: u8, b: u8| {
        let mut v = [a, b];
        v.sort_unstable();
        String::from_utf8_lossy(&v).into_owned()
    };
    if af <= lo {
        return (two(refb, refb), dp, "hom-ref");
    }
    if af >= hi {
        return (two(alt, alt), dp, "hom-alt");
    }
    let (ref_here, alt2_here) = (share(c.r, dp) > 1.0 - hi, share(c.of(alt2), dp) > lo);
    match (ref_here, alt2_here) {
        (true, false) => (two(refb, alt), dp, "het"),
        (false, true) => (two(alt, alt2), dp, "het"),
        (true, true) => no("multi-allele"),
        (false, false) => no("ambiguous"),
    }
}

pub fn alt_fraction(refb: u8, c: &Counts) -> f64 {
    share(c.of(c.alt_bases(refb)[0]), c.depth())
}

/// Hemizygous SNV call -> (single allele or "-", depth, status).
pub fn call_haploid(refb: u8, c: &Counts, min_dp: u32, min_frac: f64) -> Call {
    let dp = c.depth();
    if dp + c.star >= min_dp.max(1) && c.deleted() > 1.0 - min_frac {
        return ("-".into(), dp, "deletion");
    }
    if dp < min_dp.max(1) {
        return ("-".into(), dp, "nocall");
    }
    let alt = c.alt_bases(refb)[0];
    let (rn, an) = (c.r, c.of(alt));
    if share(rn.max(an), dp) < min_frac {
        return ("-".into(), dp, "ambiguous");
    }
    if rn >= an {
        ((refb as char).to_string(), dp, "hom-ref")
    } else {
        ((alt as char).to_string(), dp, "hom-alt")
    }
}

// ---- indels ----

/// One VCF allele against its REF, at the VCF position.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Allele {
    /// Another base at the position itself.
    Snv,
    /// These bases inserted right after the position.
    Ins(Vec<u8>),
    /// This many bases deleted right after the position.
    Del(usize),
}

/// What `alt` does to `refa` (both upper case) at the VCF position; `None` for anything a
/// pileup column at that position cannot show: symbolic alleles, block substitutions, and
/// alleles whose change starts further right.
pub fn allele(refa: &str, alt: &str) -> Option<Allele> {
    let (mut r, mut a) = (refa.as_bytes(), alt.as_bytes());
    let letters = |s: &[u8]| !s.is_empty() && s.iter().all(|b| b"ACGTN".contains(b));
    if !letters(r) || !letters(a) || r == a {
        return None;
    }
    while r.len() > 1 && a.len() > 1 && r.last() == a.last() {
        r = &r[..r.len() - 1];
        a = &a[..a.len() - 1];
    }
    if r.len() == 1 && a.len() == 1 {
        return Some(Allele::Snv);
    }
    if r[0] != a[0] {
        return None;
    }
    match (r.len(), a.len()) {
        (1, _) => Some(Allele::Ins(a[1..].to_vec())),
        (n, 1) => Some(Allele::Del(n - 1)),
        _ => None,
    }
}

/// An indel row of the template, ready to be compared with reads: every ALT it lists, and how
/// far a read must reach to show that none of them is there.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct IndelRow {
    ins: Vec<Vec<u8>>,
    del: Vec<usize>,
    /// The first ALT is an insertion: `I` = a copy with a listed insertion, `D` = without.
    /// Otherwise `D` = a copy with a listed deletion, `I` = without.
    insertion: bool,
    need_start: i64,
    need_end: i64,
    /// The reference from `need_start` to `need_end` (upper case), and the same stretch as a
    /// copy with each listed allele spells it. An aligner may write the same change at another
    /// place of a repeat than the row does: the stretch it gives is then one of these.
    window: Vec<u8>,
    spellings: Vec<Vec<u8>>,
    pos0: i64,
    /// The stretch as a copy spells it that carries a neighbouring row's allele and none of
    /// this row's (see `learn_neighbours`).
    explained: Vec<Vec<u8>>,
}

impl IndelRow {
    /// `alts` is the VCF's comma list. `None` when an ALT cannot be shown by a pileup column.
    pub fn new(refa: &str, alts: &str, pos0: u64, refseq: &[u8]) -> Option<Self> {
        let (mut ins, mut del, mut first) = (Vec::new(), Vec::new(), None);
        let p = usize::try_from(pos0).ok()?;
        let at = |i: usize| refseq.get(p + 1 + i).map(u8::to_ascii_uppercase);
        // The same indel can be written anywhere along a repeat: `reach` is how many bases
        // after the position still look the same with and without it.
        let mut reach = 0usize;
        for a in alts.split(',') {
            let r = match allele(refa, a)? {
                Allele::Snv => return None,
                Allele::Ins(u) => {
                    first.get_or_insert(true);
                    let n = (0..refseq.len())
                        .take_while(|&i| at(i) == Some(u[i % u.len()]))
                        .count();
                    ins.push(u);
                    n
                }
                Allele::Del(n) => {
                    first.get_or_insert(false);
                    let same = (0..refseq.len())
                        .take_while(|&i| at(i).is_some() && at(i) == at(i + n))
                        .count();
                    del.push(n);
                    same + n
                }
            };
            reach = reach.max(r);
        }
        let last = refseq.len() as i64 - 1;
        let need_start = (pos0 as i64 - INDEL_FLANK).max(0);
        let need_end = (pos0 as i64 + reach as i64 + INDEL_FLANK).min(last);
        let window: Vec<u8> = refseq
            .get(need_start as usize..=need_end.max(need_start) as usize)
            .unwrap_or_default()
            .iter()
            .map(u8::to_ascii_uppercase)
            .collect();
        // the base of the row itself, as an index into the window
        let at = (pos0 as i64 - need_start) as usize;
        let mut spellings = Vec::with_capacity(ins.len() + del.len());
        for u in &ins {
            let mut s = window.get(..=at)?.to_vec();
            s.extend_from_slice(u);
            s.extend_from_slice(&window[at + 1..]);
            spellings.push(s);
        }
        for &n in &del {
            if let Some(rest) = window.get(at + 1 + n..) {
                let mut s = window[..=at].to_vec();
                s.extend_from_slice(rest);
                spellings.push(s);
            }
        }
        Some(Self {
            ins,
            del,
            insertion: first?,
            need_start,
            need_end,
            window,
            spellings,
            pos0: pos0 as i64,
            explained: Vec::new(),
        })
    }

    /// Where a read has to be looked at for other indels: the stretch it must cover anyway.
    pub fn stretch(&self) -> (i64, i64) {
        (self.need_start, self.need_end)
    }

    /// The alleles of this row, each as a change of the reference.
    pub fn changes(&self) -> Vec<Change> {
        let ins = self.ins.iter().map(|u| Change {
            at: self.pos0,
            ins: u.clone(),
            del: 0,
        });
        let del = self.del.iter().map(|&n| Change {
            at: self.pos0,
            ins: Vec::new(),
            del: n,
        });
        ins.chain(del).collect()
    }

    /// Tell the row which other indels the template lists inside its stretch. A read that shows
    /// one of those and nothing of this row does not carry the row's allele, and is no riddle
    /// either. (Counting "this row's allele plus a neighbour's" as carried was tried on GIAB
    /// chr21 and dropped: such a pair often spells a third, single change.)
    pub fn learn_neighbours(&mut self, others: &[Change]) {
        for n in others
            .iter()
            .filter(|n| n.at != self.pos0 && n.at >= self.need_start && n.at <= self.need_end)
            .take(NEIGHBOURS)
        {
            if let Some(s) = self.spell([n.edit()])
                && !self.explained.contains(&s)
            {
                self.explained.push(s);
            }
        }
    }

    /// The row's stretch of the reference with these changes (base before, inserted bases,
    /// number deleted; in the order of the reference); `None` when one leaves the stretch or
    /// lies inside the one before it.
    fn spell<'e>(
        &self,
        edits: impl IntoIterator<Item = (i64, &'e [u8], usize)>,
    ) -> Option<Vec<u8>> {
        let mut out = Vec::with_capacity(self.window.len() + 8);
        let mut cur = 0usize;
        for (at, ins, del) in edits {
            let a = usize::try_from(at - self.need_start).ok()?;
            out.extend_from_slice(self.window.get(cur..=a)?);
            out.extend_from_slice(ins);
            cur = a + 1 + del;
        }
        out.extend_from_slice(self.window.get(cur..)?);
        Some(out)
    }

    /// The stretch as a read with these indels spells it (the indels in the read's order).
    fn spelled(&self, indels: &[NearIndel], seq: &[u8]) -> Option<Vec<u8>> {
        let mut edits = Vec::with_capacity(indels.len());
        for i in indels {
            edits.push(if i.len > 0 {
                let s = i.seq as usize;
                (i.anchor, seq.get(s..s + i.len as usize)?, 0)
            } else {
                (i.anchor, &[][..], i.len.unsigned_abs() as usize)
            });
        }
        self.spell(edits)
    }
}

/// How many listed neighbours of a row are looked at.
const NEIGHBOURS: usize = 12;

/// One listed allele as a change of the reference: after the base at `at` (0-based), `ins`
/// inserted or `del` bases deleted.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Change {
    pub at: i64,
    pub ins: Vec<u8>,
    pub del: usize,
}

impl Change {
    fn edit(&self) -> (i64, &[u8], usize) {
        (self.at, &self.ins, self.del)
    }
}

/// What one read shows right after an indel row's position.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum AnchorRead {
    /// Aligned here, no indel right after this base (whatever the base is).
    Plain,
    /// These bases inserted (upper case).
    Ins(Vec<u8>),
    /// This many bases deleted.
    Del(usize),
    /// The base itself is deleted, or an insertion runs straight into a deletion.
    Other,
    /// Skipped reference (`N` in the CIGAR): says nothing about this place.
    Skip,
}

/// Split a base column into its reads, in the column's order.
pub fn parse_anchor(s: &[u8]) -> Vec<AnchorRead> {
    let mut v = Vec::new();
    let mut i = 0;
    while i < s.len() {
        match s[i] {
            b'^' => i += 2,
            sign @ (b'+' | b'-') => {
                let (len, j) = read_len(s, i + 1);
                let end = (j + len).min(s.len());
                if let Some(last) = v.last_mut() {
                    *last = match (&last, sign) {
                        (AnchorRead::Plain, b'+') => AnchorRead::Ins(
                            // `*` is CIGAR padding, not a base
                            s[j..end]
                                .iter()
                                .filter(|&&b| b != b'*')
                                .map(u8::to_ascii_uppercase)
                                .collect(),
                        ),
                        (AnchorRead::Plain, _) => AnchorRead::Del(len),
                        _ => AnchorRead::Other,
                    };
                }
                i = end;
            }
            b'$' => i += 1,
            b'*' => {
                v.push(AnchorRead::Other);
                i += 1;
            }
            b'<' | b'>' => {
                v.push(AnchorRead::Skip);
                i += 1;
            }
            _ => {
                v.push(AnchorRead::Plain);
                i += 1;
            }
        }
    }
    v
}

/// Reads at one indel row, by what they say about it.
#[derive(Debug, Default, Clone, Copy, PartialEq, Eq)]
pub struct IndelCounts {
    /// No indel, and aligned across the whole stretch where one could sit.
    pub refn: u32,
    /// One of the row's alleles.
    pub support: u32,
    /// An allele the row lists in the opposite direction (deletion in an insertion row).
    pub opposite: u32,
    /// An indel the row does not list.
    pub other: u32,
    /// Ends too early to say: counted for neither side.
    pub short: u32,
    /// Of `support`: the change is written at another place of the repeat than in the row.
    pub shifted: u32,
    /// Of `other`: nothing at the row's own place, but an indel the row does not list close by.
    pub near: u32,
}

impl IndelCounts {
    pub fn depth(&self) -> u32 {
        self.refn + self.support + self.opposite + self.other
    }
}

/// The inserted bases are the listed ones. An `N` in the read matches anything; a long
/// insertion may differ in one base of ten (a sequencing error, not another allele).
fn same_insertion(read: &[u8], listed: &[u8]) -> bool {
    read.len() == listed.len()
        && read
            .iter()
            .zip(listed)
            .filter(|&(&r, &l)| r != l && r != b'N')
            .count()
            <= listed.len() / 10
}

/// `spans` holds the first and last reference position of each read of the column, in order.
/// `near` lists the other indels of those reads around the row (by read, in the read's order)
/// and `near_seq` their inserted bases; both are empty when the engine cannot tell.
pub fn count_indel(
    row: &IndelRow,
    reads: &[AnchorRead],
    spans: &[(i64, i64)],
    near: &[NearIndel],
    near_seq: &[u8],
) -> IndelCounts {
    let mut c = IndelCounts::default();
    let mut ni = 0usize;
    for (k, (r, &(start, end))) in reads.iter().zip(spans).enumerate() {
        let listed = |insertion: bool| insertion == row.insertion;
        while near.get(ni).is_some_and(|i| (i.read as usize) < k) {
            ni += 1;
        }
        let from = ni;
        while near.get(ni).is_some_and(|i| i.read as usize == k) {
            ni += 1;
        }
        match r {
            AnchorRead::Skip => {}
            AnchorRead::Plain => {
                // this read's other indels inside the stretch the row is judged on
                let mine: Vec<NearIndel> = near[from..ni]
                    .iter()
                    .filter(|i| i.anchor >= row.need_start && i.anchor <= row.need_end)
                    .copied()
                    .collect();
                if start > row.need_start || end < row.need_end {
                    c.short += 1;
                } else if mine.is_empty() {
                    c.refn += 1;
                } else if let Some(s) = row.spelled(&mine, near_seq)
                    && row.spellings.contains(&s)
                {
                    // the row's change, written elsewhere along the repeat or together with
                    // a neighbouring row's
                    c.support += 1;
                    c.shifted += 1;
                } else if row
                    .spelled(&mine, near_seq)
                    .is_some_and(|s| row.explained.contains(&s))
                {
                    // a neighbouring row's change and nothing of this row
                    c.refn += 1;
                } else {
                    // an indel inside the stretch that no listed row explains
                    c.other += 1;
                    c.near += 1;
                }
            }
            AnchorRead::Ins(u) if row.ins.iter().any(|l| same_insertion(u, l)) => {
                *(if listed(true) {
                    &mut c.support
                } else {
                    &mut c.opposite
                }) += 1;
            }
            AnchorRead::Del(n) if row.del.contains(n) => {
                *(if listed(false) {
                    &mut c.support
                } else {
                    &mut c.opposite
                }) += 1;
            }
            _ => c.other += 1,
        }
    }
    c
}

/// How many letters an indel genotype has, and when it is trusted.
#[derive(Debug, Clone, Copy)]
pub enum Ploidy {
    Two { min_dp: u32, lo: f64, hi: f64 },
    One { min_dp: u32, min_frac: f64 },
}

/// Would a true het show `support` or more of `dp` reads less than 2 % of the time?
/// (Upper tail of Binomial(dp, 1/2); exact up to 200 reads, the normal curve beyond.)
fn unlikely_for_one_copy(support: u32, dp: u32) -> bool {
    let n = f64::from(dp);
    if dp > 200 {
        return (f64::from(support) - 0.5 - n / 2.0) / (n.sqrt() / 2.0) > 2.054;
    }
    let mut term = (0..dp).fold(1.0f64, |t, _| t / 2.0);
    let mut tail = 0.0;
    for i in (support..=dp).rev() {
        tail += term;
        term *= f64::from(i) / f64::from(dp - i + 1);
    }
    tail < 0.02
}

/// 23andMe I/D call from the number of copies that carry one of the row's alleles.
pub fn call_indel(row: &IndelRow, c: &IndelCounts, ploidy: Ploidy) -> Call {
    let dp = c.depth();
    let f = share(c.support, dp);
    // with a listed allele / without one
    let (with, without) = if row.insertion {
        ("I", "D")
    } else {
        ("D", "I")
    };
    match ploidy {
        Ploidy::Two { min_dp, lo, hi } => {
            let no = |st| ("--".to_string(), dp, st);
            if dp < min_dp.max(1) {
                no("nocall")
            } else if share(c.opposite, dp) > lo {
                // I/D cannot say "carries the row's other kind of allele"
                no("other-allele")
            } else if f <= lo && share(c.refn, dp) <= lo {
                // both copies carry an indel, but none this row lists: "not carried" would read
                // as "nothing here"
                no("other-allele")
            } else if f <= lo && share(c.near, dp) > lo {
                // A copy has an indel right beside the row that the row does not list. It may
                // be the row's change in another spelling: "not carried" is not known.
                no("nearby-indel")
            } else if f <= lo {
                (without.repeat(2), dp, "hom-ref")
            } else if f >= hi {
                (with.repeat(2), dp, "hom-alt")
            } else if f > hi - INDEL_GAP && unlikely_for_one_copy(c.support, dp) {
                no("ambiguous")
            } else {
                ("DI".into(), dp, "het")
            }
        }
        Ploidy::One { min_dp, min_frac } => {
            let no = |st| ("-".to_string(), dp, st);
            if dp < min_dp.max(1) {
                no("nocall")
            } else if share(c.opposite, dp) > 1.0 - min_frac {
                no("other-allele")
            } else if f >= min_frac {
                (with.into(), dp, "hom-alt")
            } else if 1.0 - f >= min_frac && share(c.refn, dp) <= 1.0 - min_frac {
                no("other-allele")
            } else if 1.0 - f >= min_frac && share(c.near, dp) > 1.0 - min_frac {
                no("nearby-indel")
            } else if 1.0 - f >= min_frac {
                (without.into(), dp, "hom-ref")
            } else {
                no("ambiguous")
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    fn n(r: u32, g: u32) -> Counts {
        Counts {
            r,
            g,
            ..Default::default()
        }
    }

    #[test]
    fn parser_handles_carets_indels_and_mapq_plus() {
        let c = parse_bases(b"^+.^-,,.A,a.G^Fg+2TTx");
        assert_eq!((c.r, c.a, c.g, c.c, c.t), (6, 2, 2, 0, 0));
        let c = parse_bases(b".+10ACGTACGTAC,-3ACG.");
        assert_eq!((c.r, c.ins, c.del, c.a, c.star), (3, 1, 1, 0, 0));
        let c = parse_bases(b".*-1A*");
        assert_eq!((c.r, c.del, c.star), (1, 3, 2));
    }
    #[test]
    fn diploid_edges() {
        let d = |c: Counts| call_diploid(b'A', &c, 8, HET_LO, HET_HI, None);
        assert_eq!(d(n(7, 0)).2, "nocall");
        assert_eq!(d(n(17, 3)).0, "AA");
        assert_eq!(d(n(16, 4)).0, "AG");
        assert_eq!(d(n(3, 17)).0, "GG");
        assert_eq!(d(n(4, 16)).0, "AG");
    }
    /// GIAB HG002 chr21: all 22 such sites were reported as REF + one ALT before 2.2.0.
    #[test]
    fn two_different_alts_are_not_called_with_the_reference_base() {
        let c = |r, a, g, t| Counts {
            r,
            a,
            g,
            t,
            ..Default::default()
        };
        let d = |x: Counts| call_diploid(b'C', &x, 8, HET_LO, HET_HI, None);
        assert_eq!(d(c(0, 15, 15, 0)), ("AG".into(), 30, "het"));
        assert_eq!(d(c(0, 12, 0, 18)), ("AT".into(), 30, "het"));
        assert_eq!(
            d(c(2, 12, 0, 16)).0,
            "AT",
            "a stray reference read changes nothing"
        );
        // three alleles, or a leading allele that is neither one copy nor two: no guess
        assert_eq!(d(c(10, 10, 10, 0)), ("--".into(), 30, "multi-allele"));
        assert_eq!(d(c(4, 22, 4, 0)), ("--".into(), 30, "ambiguous"));
        // third-base noise under the band leaves an ordinary het alone
        assert_eq!(d(c(14, 13, 3, 0)).0, "AC");
    }
    #[test]
    fn a_deleted_copy_is_not_called_as_two_bases() {
        let c = |r, g, star| Counts {
            r,
            g,
            del: star,
            star,
            ..Default::default()
        };
        let d = |x: Counts| call_diploid(b'A', &x, 8, HET_LO, HET_HI, None).2;
        assert_eq!(d(c(0, 15, 15)), "deletion");
        assert_eq!(d(c(8, 0, 30)), "deletion");
        assert_eq!(d(c(0, 0, 30)), "deletion");
        assert_eq!(d(c(27, 0, 3)), "hom-ref", "10 % is alignment noise");
        assert_eq!(d(c(1, 0, 1)), "nocall", "too few reads to say anything");
        assert_eq!(
            call_haploid(b'A', &c(6, 0, 4), 5, HAP_MIN_FRAC).2,
            "deletion"
        );
        assert_eq!(call_haploid(b'A', &c(9, 0, 1), 5, HAP_MIN_FRAC).0, "A");
    }
    #[test]
    fn zero_reads_are_never_a_genotype() {
        let z = Counts::default();
        assert_eq!(call_diploid(b'A', &z, 0, HET_LO, HET_HI, None).2, "nocall");
        assert_eq!(call_haploid(b'A', &z, 0, HAP_MIN_FRAC).2, "nocall");
    }
    #[test]
    fn spike_guard() {
        let c = n(225, 75);
        assert_eq!(
            call_diploid(b'A', &c, 8, HET_LO, HET_HI, Some(75.0)).2,
            "paralog-suspect"
        );
        assert_eq!(
            call_diploid(b'A', &c, 8, HET_LO, HET_HI, Some(150.0)).2,
            "het"
        );
        assert_eq!(
            call_diploid(b'A', &n(150, 150), 8, HET_LO, HET_HI, Some(75.0)).2,
            "het"
        );
    }
    #[test]
    fn haploid_floor() {
        assert_eq!(call_haploid(b'A', &n(3, 2), 5, HAP_MIN_FRAC).2, "ambiguous");
        assert_eq!(call_haploid(b'A', &n(8, 2), 5, HAP_MIN_FRAC).0, "A");
        assert_eq!(call_haploid(b'A', &n(1, 9), 5, HAP_MIN_FRAC).0, "G");
    }

    #[test]
    fn vcf_alleles_are_read_at_their_position() {
        assert_eq!(allele("C", "T"), Some(Allele::Snv));
        assert_eq!(allele("C", "CTT"), Some(Allele::Ins(b"TT".to_vec())));
        assert_eq!(allele("CAT", "C"), Some(Allele::Del(2)));
        // shared trailing bases, as multi-allelic rows write them
        assert_eq!(allele("CTT", "CT"), Some(Allele::Del(1)));
        assert_eq!(allele("TA", "TATA"), Some(Allele::Ins(b"AT".to_vec())));
        assert_eq!(allele("CA", "TA"), Some(Allele::Snv));
        for (r, a) in [
            ("C", "<DEL>"),
            ("AC", "GT"),
            ("TTG", "TGT"),
            ("AC", "ACA"),
            ("C", "*"),
            ("C", "C"),
            ("C", ""),
        ] {
            assert_eq!(allele(r, a), None, "{r} -> {a}");
        }
    }

    #[test]
    fn anchor_reads_keep_order_and_sequence() {
        assert_eq!(
            parse_anchor(b"^+.,+2ag$G-1T*>.+1C-2AA"),
            vec![
                AnchorRead::Plain,
                AnchorRead::Ins(b"AG".to_vec()),
                AnchorRead::Del(1),
                AnchorRead::Other,
                AnchorRead::Skip,
                AnchorRead::Other,
            ]
        );
    }

    /// 0-based:       0         1         2         3
    ///                0123456789012345678901234567890123456789
    const REF: &[u8] = b"ACGTACGTACGTACCTTTTTTGACGTACGTACGTACGTAC";

    const D2: Ploidy = Ploidy::Two {
        min_dp: 8,
        lo: HET_LO,
        hi: HET_HI,
    };
    const D1: Ploidy = Ploidy::One {
        min_dp: 5,
        min_frac: HAP_MIN_FRAC,
    };

    /// Reads as (count, column text of one read, span).
    fn call(row: &IndelRow, reads: &[(usize, &str, (i64, i64))], p: Ploidy) -> Call {
        let (mut col, mut spans) = (String::new(), Vec::new());
        for &(k, text, span) in reads {
            col.push_str(&text.repeat(k));
            spans.extend(std::iter::repeat_n(span, k));
        }
        call_indel(
            row,
            &count_indel(row, &parse_anchor(col.as_bytes()), &spans, &[], &[]),
            p,
        )
    }

    /// GIAB HG002: 28 % of the homozygous indels were reported as DI before 2.2.0 because reads
    /// that end inside the repeat were counted as "no indel".
    #[test]
    fn reads_that_end_inside_the_repeat_do_not_vote() {
        // C at 14, then TTTTTT (15..=20), then G
        let row = IndelRow::new("CT", "C", 14, REF).expect("row");
        assert_eq!((row.need_start, row.need_end), (4, 14 + 6 + 10));
        let (long, short) = ((0, 39), (0, 19));
        assert_eq!(
            call(&row, &[(12, ".-1T", long), (5, ".", short)], D2).0,
            "DD"
        );
        assert_eq!(
            call(&row, &[(12, ".-1T", long), (12, ".", long)], D2).0,
            "DI"
        );
        assert_eq!(call(&row, &[(20, ".", long)], D2).0, "II");
        // only reads that cannot tell: no-call, not "no deletion"
        assert_eq!(call(&row, &[(20, ".", short)], D2).2, "nocall");
        // a read must reach over on the left as well
        assert_eq!(call(&row, &[(20, ".", (5, 39))], D2).2, "nocall");
        // an insertion slides along the same repeat
        let row = IndelRow::new("C", "CT", 14, REF).expect("row");
        assert_eq!(row.need_end, 14 + 6 + 10);
        // near the ends of the contig the contig's end is enough
        let row = IndelRow::new("A", "AG", 36, REF).expect("row");
        assert_eq!(row.need_end, 39);
        let row = IndelRow::new("C", "CA", 1, REF).expect("row");
        assert_eq!(row.need_start, 0);
    }

    #[test]
    fn every_listed_allele_counts_and_other_alleles_are_not_ignored() {
        let long = (0, 39);
        // row C -> CA,CAA with a CAA carrier: only the first ALT was looked at before
        let row = IndelRow::new("C", "CA,CAA", 13, REF).expect("row");
        assert_eq!(
            call(&row, &[(15, ".", long), (15, ".+2AA", long)], D2),
            ("DI".into(), 30, "het")
        );
        assert_eq!(
            call(&row, &[(15, ".+1A", long), (15, ".+2AA", long)], D2).0,
            "II"
        );
        // another inserted base is another allele, not this row's
        let row = IndelRow::new("C", "CG", 13, REF).expect("row");
        assert_eq!(
            call(&row, &[(15, ".", long), (15, ".+1A", long)], D2).0,
            "DD"
        );
        // two deletion lengths: one copy each, not two
        let row = IndelRow::new("CT", "C", 14, REF).expect("row");
        assert_eq!(
            call(&row, &[(10, ".-1T", long), (10, ".-2TT", long)], D2),
            ("DI".into(), 20, "het")
        );
        // an SNV on the position's own base is still a read without the indel
        assert_eq!(
            call(&row, &[(20, "G", long), (20, ".-1T", long)], D2).0,
            "DI"
        );
        // the row's other direction cannot be written as I/D
        let row = IndelRow::new("CT", "C,CTT", 14, REF).expect("row");
        assert_eq!(
            call(&row, &[(15, ".", long), (15, ".+1T", long)], D2).2,
            "other-allele"
        );
        assert!(IndelRow::new("C", "<DEL>", 13, REF).is_none());
        assert!(IndelRow::new("C", "CA,<DEL>", 13, REF).is_none());
    }

    /// Seen on a real genome (rs569722974): 7 plain reads, 30 with a deletion the row does not
    /// list. "Not carried" would read as "nothing here".
    #[test]
    fn an_unlisted_indel_on_every_copy_is_a_no_call() {
        let long = (0, 39);
        let row = IndelRow::new("CT", "C", 14, REF).expect("row");
        let at = |other: &str, n: usize, plain: usize, p: Ploidy| {
            call(&row, &[(n, other, long), (plain, ".", long)], p)
        };
        assert_eq!(at(".-3TTT", 34, 3, D2), ("--".into(), 37, "other-allele"));
        assert_eq!(at(".+1G", 20, 0, D2).2, "other-allele");
        // the anchor base itself is deleted in every read
        assert_eq!(at("*", 20, 0, D2).2, "other-allele");
        // one copy with the unlisted indel, one plain copy: the listed one is not carried
        assert_eq!(at(".-3TTT", 15, 15, D2).0, "II");
        // the listed deletion on one copy, another indel on the other
        let both = [(15, ".-1T", long), (15, ".-3TTT", long)];
        assert_eq!(call(&row, &both, D2).0, "DI");
        // one copy only (MT, male X and Y)
        assert_eq!(at(".-3TTT", 9, 1, D1), ("-".into(), 10, "other-allele"));
        assert_eq!(at(".-3TTT", 3, 7, D1).0, "I");
    }

    /// Between one copy and two the caller says so instead of guessing, but only when a het
    /// would hardly ever look like that: 3 of 4 reads at depth 12 is ordinary chance.
    #[test]
    fn an_indel_share_between_one_copy_and_two_is_a_no_call() {
        let long = (0, 39);
        let row = IndelRow::new("CT", "C", 14, REF).expect("row");
        let at = |del: usize, plain: usize, p: Ploidy| {
            call(&row, &[(del, ".-1T", long), (plain, ".", long)], p)
        };
        assert_eq!(at(31, 7, D2), ("--".into(), 38, "ambiguous")); // 0.82
        assert_eq!(at(34, 4, D2).0, "DD"); // 0.89
        assert_eq!(at(9, 3, D2).0, "DI"); // 0.75 of 12 reads: 7 % of hets
        assert_eq!(at(15, 5, D2).0, "DI"); // 0.75 of 20 reads: 2.07 %, just kept
        assert_eq!(at(16, 4, D2).2, "ambiguous"); // 0.80 of 20 reads: 0.6 %
        assert_eq!(at(41, 19, D2).0, "DI"); // 0.68: outside the zone however deep
        assert_eq!(at(230, 70, D2).2, "ambiguous"); // 0.77 of 300, normal curve
        // the zone moves with --het-hi, and an ordinary het never falls into it
        let low = Ploidy::Two {
            min_dp: 8,
            lo: 0.15,
            hi: 0.60,
        };
        assert_eq!(at(10, 10, low).0, "DI");
        assert_eq!(at(150, 150, low).0, "DI");
    }

    #[test]
    fn the_one_copy_tail_is_the_binomial_one() {
        // P(X >= k), Binomial(n, 1/2): 8 of 8 = 1/256, 7 of 8 = 9/256, 60 of 100 = 0.0284,
        // 61 of 100 = 0.0176
        assert!(unlikely_for_one_copy(8, 8) && !unlikely_for_one_copy(7, 8));
        assert!(unlikely_for_one_copy(61, 100) && !unlikely_for_one_copy(60, 100));
        // the two formulas meet: 200 reads exact, 201 by the normal curve
        assert!(unlikely_for_one_copy(116, 200) && !unlikely_for_one_copy(115, 200));
        assert!(unlikely_for_one_copy(116, 201) && !unlikely_for_one_copy(115, 201));
        assert!(!unlikely_for_one_copy(0, 0));
    }

    #[test]
    fn long_insertions_forgive_a_sequencing_error() {
        assert!(same_insertion(b"ACGTACGTAC", b"ACGTACGTAG"));
        assert!(!same_insertion(b"ACGTACGTTT", b"ACGTACGTAG"));
        assert!(!same_insertion(b"A", b"G"));
        assert!(same_insertion(b"N", b"G"));
    }

    #[test]
    fn hemizygous_indels_are_one_letter() {
        let long = (0, 39);
        let row = IndelRow::new("CT", "C", 14, REF).expect("row");
        assert_eq!(call(&row, &[(9, ".-1T", long), (1, ".", long)], D1).0, "D");
        assert_eq!(call(&row, &[(1, ".-1T", long), (9, ".", long)], D1).0, "I");
        assert_eq!(
            call(&row, &[(5, ".-1T", long), (5, ".", long)], D1),
            ("-".into(), 10, "ambiguous")
        );
        assert_eq!(call(&row, &[(4, ".-1T", long)], D1).2, "nocall");
    }

    /// An aligner may write the row's change at another place of the repeat than the row does:
    /// it is the same copy of the genome. An indel there that no listed row explains is not
    /// "the row's allele is absent".
    #[test]
    fn the_same_change_written_elsewhere_in_the_repeat_counts() {
        // C at 14, then TTTTTT (15..=20), then G: the row deletes one T after the C
        let mut row = IndelRow::new("CT", "C", 14, REF).expect("row");
        let plain = parse_anchor(&b".".repeat(20));
        let spans = vec![(0i64, 39i64); 20];
        let near = |anchor: i64, len: i32, reads: std::ops::Range<u32>| -> Vec<NearIndel> {
            reads
                .map(|read| NearIndel {
                    read,
                    anchor,
                    len,
                    seq: 0,
                })
                .collect()
        };
        let call2 = |row: &IndelRow, near: &[NearIndel], seq: &[u8]| {
            call_indel(row, &count_indel(row, &plain, &spans, near, seq), D2)
        };
        // one T deleted further along the run
        assert_eq!(call2(&row, &near(17, -1, 0..20), b"").0, "DD");
        assert_eq!(call2(&row, &near(17, -1, 0..10), b"").0, "DI");
        // two T deleted there: not the row's change, and not "nothing here" either
        let c = call2(&row, &near(16, -2, 0..10), b"");
        assert_eq!((c.0.as_str(), c.2), ("--", "nearby-indel"));
        assert_eq!(call2(&row, &near(16, -2, 0..20), b"").2, "other-allele");
        // two such reads of twenty do not stop the call
        assert_eq!(call2(&row, &near(16, -2, 0..2), b"").0, "II");
        // an indel outside the stretch the row is judged on says nothing about it
        assert_eq!(call2(&row, &near(35, -2, 0..20), b"").0, "II");
        // once the template lists that other deletion as a row of its own, a read that shows
        // it is a copy without this row's allele
        row.learn_neighbours(&[Change {
            at: 15,
            ins: Vec::new(),
            del: 2,
        }]);
        assert_eq!(call2(&row, &near(16, -2, 0..10), b"").0, "II");
        // an insertion row: a T inserted further along is the row's insertion, a G is not
        let row = IndelRow::new("C", "CT", 14, REF).expect("row");
        assert_eq!(call2(&row, &near(19, 1, 0..20), b"T").0, "II");
        assert_eq!(call2(&row, &near(19, 1, 0..20), b"G").2, "other-allele");
        // on one copy (a male's X) too
        let c1 = call_indel(
            &row,
            &count_indel(&row, &plain, &spans, &near(19, 1, 0..20), b"G"),
            D1,
        );
        assert_eq!(c1.0, "-");
        let c1 = call_indel(
            &row,
            &count_indel(&row, &plain, &spans, &near(19, 1, 0..20), b"T"),
            D1,
        );
        assert_eq!(c1.0, "I");
        // eight of twenty reads with an unexplained insertion beside the row: not "absent";
        // three of twenty: absent
        let one = |n: u32| {
            call_indel(
                &row,
                &count_indel(&row, &plain, &spans, &near(19, 1, 0..n), b"G"),
                D1,
            )
        };
        assert_eq!((one(8).0.as_str(), one(8).2), ("-", "nearby-indel"));
        assert_eq!(one(3).0, "D");
    }
}
