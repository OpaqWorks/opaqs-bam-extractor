//! BGZF (blocked gzip, the BAM / bgzip container): block framing, CRC-checked inflate, and a
//! pipelined stream (reader thread -> parallel inflate -> consumer) for whole-chromosome reads.
use anyhow::{Context, Result, bail};
use flate2::{Decompress, FlushDecompress, Status};
use rayon::prelude::*;
use std::fs::File;
use std::io::{Read, Seek, SeekFrom};
use std::path::Path;
use std::sync::mpsc::{Receiver, sync_channel};
use std::thread::JoinHandle;

/// Compressed bytes the reader thread hands to the inflater in one batch.
const BATCH: usize = 4 << 20;

/// Length of the BGZF block that starts at `b[0]`; `None` when `b` is too short to tell.
pub fn block_len(b: &[u8]) -> Result<Option<usize>> {
    if b.len() < 12 {
        return Ok(None);
    }
    if b[0] != 31 || b[1] != 139 || b[2] != 8 || b[3] & 4 == 0 {
        bail!("not a BGZF block (bad gzip header)");
    }
    let xlen = usize::from(u16::from_le_bytes([b[10], b[11]]));
    if b.len() < 12 + xlen {
        return Ok(None);
    }
    let mut i = 12;
    while i + 4 <= 12 + xlen {
        let slen = usize::from(u16::from_le_bytes([b[i + 2], b[i + 3]]));
        if b[i] == b'B' && b[i + 1] == b'C' && slen == 2 && i + 6 <= 12 + xlen {
            let len = usize::from(u16::from_le_bytes([b[i + 4], b[i + 5]])) + 1;
            // header + extra field + footer: anything shorter is damage, not a block
            if len < 20 + xlen {
                bail!("corrupt BGZF block (its size field says {len} bytes)");
            }
            return Ok(Some(len));
        }
        i += 4 + slen;
    }
    bail!("gzip block without the BGZF 'BC' field (plain gzip, not bgzip?)")
}

/// Largest uncompressed block BGZF allows (htslib `BGZF_MAX_BLOCK_SIZE`).
pub const MAX_BLOCK: usize = 0x10000;

/// Uncompressed size recorded in a complete block's footer (checked before anything is sized
/// from it: a damaged footer must not make us allocate gigabytes).
pub fn block_isize(block: &[u8]) -> Result<usize> {
    let n = block.len();
    if n < 26 {
        bail!("truncated BGZF block");
    }
    let v = u32::from_le_bytes([block[n - 4], block[n - 3], block[n - 2], block[n - 1]]) as usize;
    if v > MAX_BLOCK {
        bail!("corrupt BGZF block (footer claims {v} uncompressed bytes)");
    }
    Ok(v)
}

/// Inflate one complete block into `out` (exactly its ISIZE long) and verify the CRC32.
pub fn inflate_block(block: &[u8], out: &mut [u8], d: &mut Decompress) -> Result<()> {
    let n = block.len();
    if n < 26 {
        bail!("truncated BGZF block");
    }
    let xlen = usize::from(u16::from_le_bytes([block[10], block[11]]));
    let crc = u32::from_le_bytes([block[n - 8], block[n - 7], block[n - 6], block[n - 5]]);
    // A block that claims to be empty is inflated too: with its footer zeroed by damage, a full
    // block would otherwise pass as an empty one and its records would silently vanish.
    let want = out.len();
    let mut spare = [0u8; 1];
    let out: &mut [u8] = if want == 0 { &mut spare } else { out };
    let cdata = block
        .get(12 + xlen..n - 8)
        .context("truncated BGZF block")?;
    d.reset(false);
    let st = d
        .decompress(cdata, out, FlushDecompress::Finish)
        .context("corrupt BGZF block (inflate failed)")?;
    if st != Status::StreamEnd || d.total_out() as usize != want {
        bail!("corrupt BGZF block (size does not match its footer)");
    }
    if crc32fast::hash(&out[..want]) != crc {
        bail!("BGZF block CRC mismatch (file is damaged)");
    }
    Ok(())
}

/// Split `raw` into complete blocks; returns their ranges and the length of the complete part.
pub fn split_blocks(raw: &[u8]) -> Result<(Vec<(usize, usize)>, usize)> {
    let mut v = Vec::new();
    let mut i = 0;
    while let Some(len) = block_len(&raw[i..])? {
        if i + len > raw.len() {
            break;
        }
        v.push((i, i + len));
        i += len;
    }
    Ok((v, i))
}

/// Inflate several complete blocks in parallel into one contiguous buffer.
pub fn inflate_blocks(raw: &[u8], ranges: &[(usize, usize)]) -> Result<Vec<u8>> {
    let sizes: Vec<usize> = ranges
        .iter()
        .map(|&(s, e)| block_isize(&raw[s..e]))
        .collect::<Result<_>>()?;
    let mut out = vec![0u8; sizes.iter().sum()];
    let mut slices = Vec::with_capacity(sizes.len());
    let mut rest = out.as_mut_slice();
    for &s in &sizes {
        let (a, b) = rest.split_at_mut(s);
        slices.push(a);
        rest = b;
    }
    slices
        .into_par_iter()
        .zip(ranges.par_iter())
        .try_for_each_init(
            || Decompress::new(false),
            |d, (o, &(s, e))| inflate_block(&raw[s..e], o, d),
        )?;
    Ok(out)
}

/// Inflate several complete blocks one after another into `out` (a recycled buffer: it is
/// sized once per batch, so its pages are already committed).
pub fn inflate_blocks_into(
    raw: &[u8],
    ranges: &[(usize, usize)],
    d: &mut Decompress,
    out: &mut Vec<u8>,
) -> Result<()> {
    let mut total = 0;
    for &(s, e) in ranges {
        total += block_isize(&raw[s..e])?;
    }
    out.clear();
    out.resize(total, 0);
    let mut at = 0;
    for &(s, e) in ranges {
        let n = block_isize(&raw[s..e])?;
        inflate_block(&raw[s..e], &mut out[at..at + n], d)?;
        at += n;
    }
    Ok(())
}

/// Buffers handed back by the consumer, so batches never go back to the OS (freeing big
/// blocks unmaps pages and interrupts every busy core).
#[derive(Debug, Default)]
pub struct Pool(std::sync::Mutex<Vec<Vec<u8>>>);
impl Pool {
    pub fn get(&self) -> Vec<u8> {
        self.0
            .lock()
            .map(|mut v| v.pop())
            .ok()
            .flatten()
            .unwrap_or_default()
    }
    pub fn put(&self, mut b: Vec<u8>) {
        b.clear();
        if let Ok(mut v) = self.0.lock()
            && v.len() < 64
        {
            v.push(b);
        }
    }
}

type BatchResult = Result<Vec<u8>>;

/// Decompressed bytes from `coffset` onward, delivered in order, batch by batch. A reader
/// thread cuts the file into batches of whole blocks; each batch is inflated as its own task
/// on the rayon pool, so many batches are in flight and no thread waits for a slow sibling.
#[derive(Debug)]
pub struct Stream {
    rx: Option<Receiver<Receiver<BatchResult>>>,
    threads: Vec<JoinHandle<()>>,
    pool: std::sync::Arc<Pool>,
}

impl Stream {
    pub fn open(path: &Path, coffset: u64) -> Result<Self> {
        let mut f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
        f.seek(SeekFrom::Start(coffset))?;
        let in_flight = (rayon::current_num_threads() * 2).max(4);
        let (tx_order, rx_order) = sync_channel::<Receiver<BatchResult>>(in_flight);
        let pool = std::sync::Arc::new(Pool::default());
        let rpool = std::sync::Arc::clone(&pool);
        let reader = std::thread::spawn(move || {
            let mut carry: Vec<u8> = Vec::new();
            loop {
                let mut raw = rpool.get();
                raw.extend_from_slice(&carry);
                let have = raw.len();
                raw.resize(have + BATCH, 0);
                let (tx, rx) = sync_channel::<BatchResult>(1);
                let got = match read_full(&mut f, &mut raw[have..]) {
                    Ok(n) => n,
                    Err(e) => {
                        let _ = tx.send(Err(e.into()));
                        let _ = tx_order.send(rx);
                        return;
                    }
                };
                raw.truncate(have + got);
                if raw.is_empty() {
                    return;
                }
                let (ranges, used) = match split_blocks(&raw) {
                    Ok(x) => x,
                    Err(e) => {
                        let _ = tx.send(Err(e));
                        let _ = tx_order.send(rx);
                        return;
                    }
                };
                if got == 0 && used < raw.len() {
                    let _ = tx.send(Err(anyhow::anyhow!("BGZF file ends inside a block")));
                    let _ = tx_order.send(rx);
                    return;
                }
                carry.clear();
                carry.extend_from_slice(&raw[used..]);
                if tx_order.send(rx).is_err() {
                    return;
                }
                let tpool = std::sync::Arc::clone(&rpool);
                rayon::spawn(move || {
                    thread_local! {
                        static D: std::cell::RefCell<Decompress> = std::cell::RefCell::new(Decompress::new(false));
                    }
                    let mut out = tpool.get();
                    let r = D.with(|d| {
                        inflate_blocks_into(&raw, &ranges, &mut d.borrow_mut(), &mut out)
                    });
                    tpool.put(raw);
                    let _ = tx.send(r.map(|()| out));
                });
                if got == 0 {
                    return;
                }
            }
        });
        Ok(Self {
            rx: Some(rx_order),
            threads: vec![reader],
            pool,
        })
    }

    /// Hand a finished batch back for reuse.
    pub fn recycle(&self, b: Vec<u8>) {
        self.pool.put(b);
    }

    /// Next decompressed batch; `None` at end of file.
    pub fn next_batch(&mut self) -> Result<Option<Vec<u8>>> {
        let Some(order) = self.rx.as_ref() else {
            return Ok(None);
        };
        match order.recv() {
            Ok(one) => match one.recv() {
                Ok(r) => r.map(Some),
                Err(_) => bail!("inflate task ended without a result"),
            },
            Err(_) => Ok(None),
        }
    }
}

impl Drop for Stream {
    fn drop(&mut self) {
        drop(self.rx.take());
        for t in self.threads.drain(..) {
            let _ = t.join();
        }
    }
}

fn read_full(f: &mut File, buf: &mut [u8]) -> std::io::Result<usize> {
    let mut n = 0;
    while n < buf.len() {
        match f.read(&mut buf[n..]) {
            Ok(0) => break,
            Ok(k) => n += k,
            Err(e) if e.kind() == std::io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(n)
}

/// The 28-byte empty block bgzip, samtools and every current writer put at the end of a file.
const EOF_BLOCK: [u8; 28] = [
    31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, 66, 67, 2, 0, 27, 0, 3, 0, 0, 0, 0, 0, 0, 0, 0, 0,
];

/// Does the file end with the BGZF end-of-file block? A file cut exactly between two blocks
/// reads without any other error, so its absence is the only sign that data is missing.
pub fn has_eof_block(path: &Path) -> Result<bool> {
    let mut f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
    let size = f.metadata()?.len();
    let n = EOF_BLOCK.len() as u64;
    if size < n {
        return Ok(false);
    }
    f.seek(SeekFrom::Start(size - n))?;
    let mut tail = [0u8; EOF_BLOCK.len()];
    f.read_exact(&mut tail)?;
    Ok(tail == EOF_BLOCK)
}

/// Refuse a bgzip file without its end-of-file block.
pub fn need_eof_block(path: &Path) -> Result<()> {
    if !has_eof_block(path)? {
        bail!(
            "{} has no BGZF end-of-file block: it was probably cut while it was copied or \
             downloaded, and rows are missing. Fetch it again (if it really is complete, \
             recompress it with bgzip).",
            path.display()
        );
    }
    Ok(())
}

/// Small sequential BGZF reader (headers, small slices): one block at a time, no threads.
#[derive(Debug)]
pub struct SeqReader {
    f: File,
    buf: Vec<u8>,
    pos: usize,
    /// File offsets of the block in `buf` and of the one after it.
    block: u64,
    next: u64,
    d: Decompress,
}

impl SeqReader {
    pub fn open(path: &Path, voffset: u64) -> Result<Self> {
        let mut f = File::open(path).with_context(|| format!("cannot open {}", path.display()))?;
        f.seek(SeekFrom::Start(voffset >> 16))?;
        let mut r = Self {
            f,
            buf: Vec::new(),
            pos: 0,
            block: voffset >> 16,
            next: voffset >> 16,
            d: Decompress::new(false),
        };
        r.fill()?;
        r.pos = (voffset & 0xffff) as usize;
        if r.pos > r.buf.len() {
            bail!("offset {voffset:#x} points past the end of its BGZF block");
        }
        Ok(r)
    }

    /// Virtual offset of the next byte.
    pub fn tell(&self) -> u64 {
        if self.pos >= self.buf.len() {
            self.next << 16
        } else {
            self.block << 16 | self.pos as u64
        }
    }

    /// Nothing is left to read.
    pub fn at_end(&mut self) -> Result<bool> {
        Ok(self.pos >= self.buf.len() && !self.fill()?)
    }

    /// Load the next non-empty block; false at end of file.
    fn fill(&mut self) -> Result<bool> {
        loop {
            let mut head = [0u8; 18];
            let n = read_full(&mut self.f, &mut head)?;
            if n == 0 {
                self.buf.clear();
                self.pos = 0;
                return Ok(false);
            }
            let len = block_len(&head[..n])?.context("truncated BGZF block header")?;
            self.block = self.next;
            self.next += len as u64;
            let mut block = head[..n].to_vec();
            block.resize(len, 0);
            let k = read_full(&mut self.f, &mut block[n..])?;
            if n + k < len {
                bail!("BGZF file ends inside a block");
            }
            let mut out = vec![0u8; block_isize(&block)?];
            inflate_block(&block, &mut out, &mut self.d)?;
            self.buf = out;
            self.pos = 0;
            if !self.buf.is_empty() {
                return Ok(true);
            }
        }
    }

    pub fn read_exact_vec(&mut self, n: usize) -> Result<Vec<u8>> {
        // `n` comes from the file: grow as data arrives instead of trusting it up front
        let mut v = Vec::with_capacity(n.min(MAX_BLOCK));
        while v.len() < n {
            if self.pos >= self.buf.len() && !self.fill()? {
                bail!("unexpected end of BGZF data");
            }
            let take = (n - v.len()).min(self.buf.len() - self.pos);
            v.extend_from_slice(&self.buf[self.pos..self.pos + take]);
            self.pos += take;
        }
        Ok(v)
    }
}

#[cfg(test)]
pub(crate) mod tests {
    use super::*;

    /// A one-block BGZF file written by hand (as bgzip writes it).
    pub fn bgzf_block(data: &[u8]) -> Vec<u8> {
        let mut c = flate2::Compress::new(flate2::Compression::new(6), false);
        let mut out = vec![0u8; data.len() + 1024];
        c.compress(data, &mut out, flate2::FlushCompress::Finish)
            .expect("deflate");
        out.truncate(c.total_out() as usize);
        let bsize = (out.len() + 25) as u16;
        let mut b = vec![31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, b'B', b'C', 2, 0];
        b.extend_from_slice(&bsize.to_le_bytes());
        b.extend_from_slice(&out);
        b.extend_from_slice(&crc32fast::hash(data).to_le_bytes());
        b.extend_from_slice(&(data.len() as u32).to_le_bytes());
        b
    }

    #[test]
    fn blocks_round_trip_and_crc_is_checked() {
        let mut raw = bgzf_block(b"hello ");
        raw.extend(bgzf_block(b"world"));
        let (ranges, used) = split_blocks(&raw).expect("split");
        assert_eq!((ranges.len(), used), (2, raw.len()));
        assert_eq!(
            inflate_blocks(&raw, &ranges).expect("inflate"),
            b"hello world"
        );
        let mut bad = bgzf_block(b"hello");
        let n = bad.len();
        bad[n - 8] ^= 1;
        let (r, _) = split_blocks(&bad).expect("split");
        assert!(inflate_blocks(&bad, &r).is_err());
    }

    #[test]
    fn damaged_size_fields_are_errors_not_panics() {
        // BSIZE = 1 (block length 2): too small to hold a header and a footer
        let mut tiny = bgzf_block(b"abc");
        tiny[16] = 1;
        tiny[17] = 0;
        assert!(split_blocks(&tiny).is_err());
        // footer ISIZE = 0xFFFFFFFF: must be refused before anything is sized from it
        let mut huge = bgzf_block(b"abc");
        let n = huge.len();
        huge[n - 4..].copy_from_slice(&u32::MAX.to_le_bytes());
        let (r, _) = split_blocks(&huge).expect("split");
        assert!(inflate_blocks(&huge, &r).is_err());
        let mut out = Vec::new();
        assert!(inflate_blocks_into(&huge, &r, &mut Decompress::new(false), &mut out).is_err());
        assert!(
            out.capacity() < MAX_BLOCK,
            "a buffer was sized from the damaged footer"
        );
    }

    /// Damage that zeroes a block's footer must not turn the block into an empty one.
    #[test]
    fn a_zeroed_footer_is_not_an_empty_block() {
        let mut b = bgzf_block(b"abc");
        let n = b.len();
        b[n - 8..].fill(0);
        let (r, _) = split_blocks(&b).expect("split");
        assert!(inflate_blocks(&b, &r).is_err());
        // a genuinely empty block still passes
        let (r, _) = split_blocks(&EOF_BLOCK).expect("split");
        assert_eq!(inflate_blocks(&EOF_BLOCK, &r).expect("EOF block"), b"");
        assert_eq!(bgzf_block(b"").len(), EOF_BLOCK.len());
    }

    #[test]
    fn a_file_cut_between_blocks_is_noticed() {
        let dir = tempfile::tempdir().expect("temp dir");
        let p = dir.path().join("x.gz");
        let mut whole = bgzf_block(b"one\n");
        let first = whole.len();
        whole.extend(bgzf_block(b"two\n"));
        whole.extend_from_slice(&EOF_BLOCK);
        std::fs::write(&p, &whole).expect("whole");
        assert!(has_eof_block(&p).expect("read"));
        need_eof_block(&p).expect("complete");
        std::fs::write(&p, &whole[..first]).expect("cut");
        assert!(need_eof_block(&p).is_err());
        std::fs::write(&p, b"").expect("empty");
        assert!(need_eof_block(&p).is_err());
    }

    #[test]
    fn sequential_reader_tells_where_it_is() {
        let dir = tempfile::tempdir().expect("temp dir");
        let p = dir.path().join("x.gz");
        let mut raw = bgzf_block(b"abcdef");
        let second = raw.len() as u64;
        raw.extend(bgzf_block(b"ghi"));
        raw.extend_from_slice(&EOF_BLOCK);
        std::fs::write(&p, &raw).expect("file");
        let mut r = SeqReader::open(&p, 2).expect("open");
        assert_eq!(r.read_exact_vec(3).expect("cde"), b"cde");
        assert_eq!(r.tell(), 5);
        assert_eq!(r.read_exact_vec(1).expect("f"), b"f");
        assert_eq!(r.tell(), second << 16);
        assert!(!r.at_end().expect("more"));
        let at = r.tell();
        let mut again = SeqReader::open(&p, at).expect("reopen");
        assert_eq!(again.read_exact_vec(3).expect("ghi"), b"ghi");
        assert!(again.at_end().expect("end"));
        assert!(SeqReader::open(&p, 7).is_err(), "past the block's end");
    }

    #[test]
    fn partial_block_is_left_for_the_next_read() {
        let raw = bgzf_block(b"abcdef");
        let (ranges, used) = split_blocks(&raw[..raw.len() - 3]).expect("split");
        assert_eq!((ranges.len(), used), (0, 0));
    }
}
