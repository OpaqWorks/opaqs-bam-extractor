#![cfg_attr(not(test), windows_subsystem = "windows")]
//! OpaqsBamExtractor Setup: downloads the large reference files the extractor needs (GRCh37 /
//! GRCh38 references, dbSNP common VCFs + their tabix indexes), then indexes and checks them
//! with the built-in engine. Downloads use Windows' own `curl.exe` (TLS, redirects, resume).
//!
//!   OpaqsBamExtractor_Setup.exe                          -> GUI
//!   OpaqsBamExtractor_Setup.exe list
//!   OpaqsBamExtractor_Setup.exe download --items hs37d5,dbsnp37 [--dest DIR]
#![allow(
    clippy::too_many_lines,
    clippy::cast_possible_wrap,
    clippy::doc_markdown
)]

use anyhow::{Context, Result, bail};
use eframe::egui::{self, Color32, RichText};
use opaqs_bam_extractor::{bgzf, fasta, util};
use std::io::Read;
use std::path::{Path, PathBuf};
use std::process::{Child, Stdio};
use std::sync::atomic::{AtomicBool, Ordering};
use std::sync::{Arc, Mutex};
use std::time::{Duration, Instant};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Kind {
    Fasta,
    Vcf,
}

#[derive(Debug, Clone, Copy)]
struct Item {
    key: &'static str,
    label: &'static str,
    url: &'static str,
    dest: &'static str,
    kind: Kind,
}

const CATALOG: [Item; 4] = [
    Item {
        key: "hs37d5",
        label: "hs37d5 - GRCh37 reference (~851 MB)",
        url: "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/phase2_reference_assembly_sequence/hs37d5.fa.gz",
        dest: "hs37d5.fa.gz",
        kind: Kind::Fasta,
    },
    Item {
        key: "grch38",
        label: "GRCh38 reference, no-alt analysis set (~900 MB)",
        url: "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz",
        dest: "GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz",
        kind: Kind::Fasta,
    },
    Item {
        key: "dbsnp37",
        label: "dbSNP common GRCh37 - ~38M SNPs + indels (~1.6 GB)",
        url: "https://ftp.ncbi.nih.gov/snp/organisms/human_9606_b151_GRCh37p13/VCF/common_all_20180423.vcf.gz",
        dest: "dbsnp_common_grch37.vcf.gz",
        kind: Kind::Vcf,
    },
    Item {
        key: "dbsnp38",
        label: "dbSNP common GRCh38 - SNPs + indels (~1.6 GB)",
        url: "https://ftp.ncbi.nih.gov/snp/organisms/human_9606_b151_GRCh38p7/VCF/common_all_20180418.vcf.gz",
        dest: "dbsnp_common_grch38.vcf.gz",
        kind: Kind::Vcf,
    },
];

fn default_dest() -> PathBuf {
    let db = util::dbsnp_default();
    if let Some(d) = Path::new(&db)
        .parent()
        .filter(|d| !db.is_empty() && d.exists())
    {
        return d.to_path_buf();
    }
    std::env::current_exe()
        .ok()
        .and_then(|e| e.parent().map(|p| p.join("reference")))
        .unwrap_or_else(|| PathBuf::from("reference"))
}

/// `OPAQS_SETUP_MIRROR=<url prefix>` (test hook): fetch each file from the prefix + its file
/// name instead of the catalog server, e.g. a `file:///` folder of local copies.
fn source_url(url: &str) -> String {
    match std::env::var("OPAQS_SETUP_MIRROR") {
        Ok(m) if !m.is_empty() => format!("{m}{}", url.rsplit('/').next().unwrap_or(url)),
        _ => url.to_string(),
    }
}

/// The smallest size to believe for a catalog file; any size when a test mirror is set.
fn floor(bytes: u64) -> u64 {
    match std::env::var("OPAQS_SETUP_MIRROR") {
        Ok(m) if !m.is_empty() => 0,
        _ => bytes,
    }
}

/// Windows' own curl (`%SystemRoot%\System32`), else whatever `curl` is on PATH.
fn curl() -> String {
    std::env::var("SystemRoot")
        .ok()
        .map(|r| Path::new(&r).join("System32").join("curl.exe"))
        .filter(|p| p.exists())
        .map_or_else(|| "curl".into(), |p| p.to_string_lossy().into_owned())
}

/// Total size from a HEAD request (0 when the server will not say). Tried again without the
/// certificate revocation lookup, which Schannel cannot do on this Windows build: without the
/// size a cut file could not be told from a whole one.
fn head_size(url: &str) -> u64 {
    [false, true]
        .into_iter()
        .map(|nr| head_once(url, nr))
        .find(|&n| n > 0)
        .unwrap_or(0)
}

fn head_once(url: &str, no_revoke: bool) -> u64 {
    let mut c = util::cmd(&curl());
    // --fail: the length of an error page says nothing about the file
    c.args(["-sIL", "--fail", "--max-time", "30"]);
    if no_revoke {
        c.arg("--ssl-no-revoke");
    }
    c.arg(url);
    let Ok(out) = c.stdin(Stdio::null()).output() else {
        return 0;
    };
    if !out.status.success() {
        return 0;
    }
    String::from_utf8_lossy(&out.stdout)
        .lines()
        .rev()
        .find_map(|l| {
            let (k, v) = l.split_once(':')?;
            k.trim()
                .eq_ignore_ascii_case("content-length")
                .then(|| v.trim().parse::<u64>().ok())?
        })
        .unwrap_or(0)
}

type Progress<'a> = dyn FnMut(u64, u64, f64) + 'a;

fn part_of(dest: &Path) -> PathBuf {
    PathBuf::from(format!("{}.part", dest.display()))
}

fn size_of(p: &Path) -> Option<u64> {
    std::fs::metadata(p).ok().map(|m| m.len())
}

/// A downloaded file that failed its check (CRC, gzip trailer, FASTA layout, tabix header):
/// it is deleted so the next run fetches it again instead of "resuming" a bad file forever.
#[derive(Debug)]
struct Damaged;
impl std::fmt::Display for Damaged {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        f.write_str("the downloaded file is damaged")
    }
}

/// The error comes from the disk or the system (full disk, no permission, a file held by a
/// scanner), not from the data: such a file is not damaged and must not be deleted. Corrupt
/// data shows up as CRC / format errors, or as `InvalidData` / `InvalidInput` / `UnexpectedEof`
/// from the gzip decoder.
fn io_trouble(e: &anyhow::Error) -> bool {
    use std::io::ErrorKind::{InvalidData, InvalidInput, UnexpectedEof};
    e.chain()
        .filter_map(|c| c.downcast_ref::<std::io::Error>())
        .any(|io| !matches!(io.kind(), InvalidData | InvalidInput | UnexpectedEof))
}

/// The curl that is running, so that closing the window can end it: left alone it would go on
/// writing the same `.part` file as the next download.
static CURL: Mutex<Option<Child>> = Mutex::new(None);

fn kill_curl() {
    if let Ok(mut c) = CURL.lock()
        && let Some(c) = c.as_mut()
    {
        let _ = c.kill();
        let _ = c.wait();
    }
}

/// How the file at the final name got there.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Got {
    /// Downloaded now, or already there with exactly the server's size.
    Whole,
    /// It was there before and its size could not be compared: not ours to delete.
    Unknown,
}

/// A name next to `dest` that no file has yet: `<dest>.earlier`, `<dest>.earlier-2`, ...
fn spare_name(dest: &Path) -> Option<PathBuf> {
    (1..10_000)
        .map(|n| {
            let n = if n == 1 {
                String::new()
            } else {
                format!("-{n}")
            };
            PathBuf::from(format!("{}.earlier{n}", dest.display()))
        })
        .find(|p| !p.exists())
}

/// Give a file that is in the way another name, together with its index files: left behind, they
/// would be taken for the new file's own.
fn put_aside(dest: &Path, log: &mut dyn FnMut(String)) -> Result<()> {
    let aside = spare_name(dest)
        .with_context(|| format!("too many files named {}.earlier", dest.display()))?;
    std::fs::rename(dest, &aside)
        .with_context(|| format!("cannot rename {} (is it in use?)", dest.display()))?;
    for ext in ["fai", "gzi", "tbi"] {
        let side = PathBuf::from(format!("{}.{ext}", dest.display()));
        if side.exists() {
            std::fs::rename(&side, format!("{}.{ext}", aside.display()))
                .with_context(|| format!("cannot rename {}", side.display()))?;
        }
    }
    log(format!("  the earlier file is now {}", aside.display()));
    Ok(())
}

/// Download with curl into `<dest>.part` (resuming a partial one) and rename it to `dest` only
/// when its size equals what the server announced. `at_least` is the smallest size the file can
/// have: less is a login or error page, whatever its status. curl exit 35 is the Schannel
/// revocation-server failure seen on this Windows build: retried once without the lookup.
fn download(
    url: &str,
    dest: &Path,
    at_least: u64,
    stop: &AtomicBool,
    log: &mut dyn FnMut(String),
    progress: &mut Progress<'_>,
) -> Result<Got> {
    if let Some(d) = dest.parent() {
        std::fs::create_dir_all(d)?;
    }
    let part = part_of(dest);
    // two Setups must not write one .part
    let lock_path = PathBuf::from(format!("{}.lock", part.display()));
    let lock = std::fs::File::create(&lock_path)
        .with_context(|| format!("cannot write {}", lock_path.display()))?;
    if lock.try_lock().is_err() {
        bail!("another Setup is downloading {} right now", dest.display());
    }
    let r = download_locked(url, dest, at_least, stop, log, progress);
    drop(lock);
    let _ = std::fs::remove_file(&lock_path);
    r
}

fn download_locked(
    url: &str,
    dest: &Path,
    at_least: u64,
    stop: &AtomicBool,
    log: &mut dyn FnMut(String),
    progress: &mut Progress<'_>,
) -> Result<Got> {
    let part = part_of(dest);
    let total = head_size(url);
    if total > 0 && total < at_least {
        bail!(
            "the server answered with {total} bytes, which cannot be this file: a login page of \
             the network, or an error page. Nothing was changed; try again on another connection."
        );
    }
    for no_revoke in [false, true] {
        if let Some(have) = size_of(dest) {
            if total == 0 || have == total {
                log(format!(
                    "  already here ({:.2} GB){}",
                    have as f64 / 1e9,
                    if total == 0 {
                        " - the server does not say its size, so it is kept as it is"
                    } else {
                        ""
                    }
                ));
                return Ok(if total == 0 { Got::Unknown } else { Got::Whole });
            }
            if have > total {
                bail!(
                    "{} is larger than the server's file ({have} vs {total} bytes): it is not \
                     this release. Move or delete it, then run again.",
                    dest.display()
                );
            }
            // Setup only gives this name to a whole file, so a smaller one is somebody else's
            // (the same reference packed differently) or a very old cut download: never append
            // to it or delete it. It keeps its name until the download is whole (`put_aside`).
            log(format!(
                "  the file already here has another size ({have} instead of {total} bytes): it \
                 stays in use until the download is complete, then it is kept under another name"
            ));
        }
        if total > 0 && size_of(&part).is_some_and(|n| n > total) {
            log("  the partial download is larger than the file: starting over".into());
            std::fs::remove_file(&part)?;
        }
        let mut c = util::cmd(&curl());
        c.args(["-L", "-C", "-", "--fail", "--silent", "--show-error"]);
        if no_revoke {
            c.arg("--ssl-no-revoke");
        }
        c.arg("-o").arg(&part).arg(url);
        let errf = std::env::temp_dir().join(format!("opaqs_setup_{}.err", std::process::id()));
        let child = c
            .stdin(Stdio::null())
            .stdout(Stdio::null())
            .stderr(std::fs::File::create(&errf)?)
            .spawn()
            .context("cannot start curl.exe")?;
        *CURL.lock().expect("curl") = Some(child);
        let (t0, mut last, mut last_t) = (Instant::now(), 0u64, Instant::now());
        let status = loop {
            if stop.load(Ordering::Relaxed) {
                kill_curl();
                *CURL.lock().expect("curl") = None;
                let _ = std::fs::remove_file(&errf);
                bail!("stopped");
            }
            let ended = match CURL.lock().expect("curl").as_mut() {
                Some(c) => c.try_wait()?,
                None => bail!("stopped"),
            };
            if let Some(st) = ended {
                *CURL.lock().expect("curl") = None;
                break st;
            }
            std::thread::sleep(Duration::from_millis(500));
            let cur = size_of(&part).unwrap_or(0);
            let dt = last_t.elapsed().as_secs_f64().max(0.1);
            let speed = if last > 0 {
                (cur.saturating_sub(last)) as f64 / dt
            } else {
                cur as f64 / t0.elapsed().as_secs_f64().max(0.1)
            };
            progress(cur, total, speed);
            last = cur;
            last_t = Instant::now();
        };
        let err = std::fs::read_to_string(&errf).unwrap_or_default();
        let _ = std::fs::remove_file(&errf);
        let cur = size_of(&part).unwrap_or(0);
        progress(cur, total, 0.0);
        // curl 33 = the server cannot resume; fine when the partial file is already whole
        let finished = status.success() || (status.code() == Some(33) && total > 0 && cur == total);
        if finished {
            if total > 0 && cur != total {
                bail!("download incomplete: {cur} of {total} bytes (run again to resume)");
            }
            if cur < at_least {
                // a page instead of the file; kept, it would be "resumed" next time
                std::fs::remove_file(&part)?;
                bail!(
                    "the server sent {cur} bytes, which cannot be this file: a login page of the \
                     network, or an error page"
                );
            }
            if dest.exists() {
                put_aside(dest, log)?;
            }
            std::fs::rename(&part, dest)
                .with_context(|| format!("cannot move the download to {}", dest.display()))?;
            return Ok(Got::Whole);
        }
        if status.code() == Some(35) && !no_revoke {
            log("  TLS revocation check failed (Windows Schannel); retrying without it".into());
            continue;
        }
        bail!("download failed (curl {status}): {}", err.trim());
    }
    bail!("download failed")
}

/// Every block of a bgzip file inflates and passes its CRC, and the end-of-file block is there
/// (a file cut between two blocks has no other sign of it).
fn verify_bgzf(path: &Path, stop: &AtomicBool) -> Result<u64> {
    bgzf::need_eof_block(path)?;
    let mut st = bgzf::Stream::open(path, 0)?;
    let mut n = 0u64;
    while let Some(b) = st.next_batch()? {
        if stop.load(Ordering::Relaxed) {
            bail!("stopped");
        }
        n += b.len() as u64;
        st.recycle(b);
    }
    Ok(n)
}

fn is_bgzf(path: &Path) -> bool {
    let mut head = [0u8; 18];
    std::fs::File::open(path)
        .and_then(|mut f| f.read_exact(&mut head))
        .is_ok()
        && bgzf::block_len(&head).is_ok_and(|l| l.is_some())
}

/// Make a downloaded file usable: index references, fetch + check the VCF's tabix index.
fn prepare(
    it: &Item,
    dest: &Path,
    stop: &AtomicBool,
    log: &mut dyn FnMut(String),
    progress: &mut Progress<'_>,
) -> Result<()> {
    // the download is over: no byte counter for what follows
    progress(0, 0, 0.0);
    match it.kind {
        Kind::Fasta => {
            let mut fresh = false;
            let target = if is_bgzf(dest) {
                dest.to_path_buf()
            } else {
                // plain gzip (NCBI): decompress once to a .fa that can be indexed (written as
                // .part and renamed, so an existing .fa is always a whole one)
                let fa = dest.with_extension("");
                if fa.exists() {
                    log(format!("  already decompressed: {}", fa.display()));
                } else {
                    decompress_once(dest, &fa, stop, log)?;
                    fresh = true;
                }
                fa
            };
            log(format!("  indexing {} ...", target.display()));
            let st = match fasta::build_index_until(&target, None, stop) {
                Ok(st) => st,
                Err(e) if stop.load(Ordering::Relaxed) || io_trouble(&e) => return Err(e),
                Err(e) if target != dest && !fresh => {
                    // it was here before this run, and the download is not to blame for it
                    return Err(e.context(format!(
                        "{} is not a usable FASTA. Move or delete it, then run again: the \
                         download is decompressed anew",
                        target.display()
                    )));
                }
                Err(e) => {
                    if target != dest {
                        // the copy made a moment ago goes with the damaged download
                        let _ = std::fs::remove_file(&target);
                    }
                    return Err(e.context(Damaged));
                }
            };
            log(format!(
                "  -> .fai ready: {} sequences, {} bases{}",
                st.sequences,
                util::commas(st.bases),
                st.gzi_entries
                    .map_or(String::new(), |n| format!(", .gzi {n} blocks"))
            ));
            if st.duplicates > 0 {
                log(format!(
                    "  warning: {} sequence(s) repeat an earlier name and were left out",
                    st.duplicates
                ));
            }
        }
        Kind::Vcf => {
            log("  checking every block (CRC) ...".into());
            let n = verify_bgzf(dest, stop).map_err(|e| {
                if stop.load(Ordering::Relaxed) {
                    e
                } else {
                    e.context(Damaged)
                }
            })?;
            log(format!(
                "  -> intact ({:.2} GB uncompressed)",
                n as f64 / 1e9
            ));
            let tbi = PathBuf::from(format!("{}.tbi", dest.display()));
            log(format!("  tabix index -> {}", tbi.display()));
            let got = download(
                &source_url(&format!("{}.tbi", it.url)),
                &tbi,
                floor(100_000),
                stop,
                log,
                progress,
            )?;
            if let Err(e) = opaqs_bam_extractor::bam::read_tbi(&tbi) {
                if got == Got::Unknown || io_trouble(&e) {
                    return Err(e.context("the .tbi here is not a usable tabix index"));
                }
                let _ = std::fs::remove_file(&tbi);
                return Err(e.context("the downloaded .tbi is not a tabix index (deleted)"));
            }
            log("  -> .tbi ready".into());
        }
    }
    Ok(())
}

/// Decompress a plain-gzip reference to `fa` through `fa.part`. gzip's CRC and length trailer
/// are checked by the decoder; a stopped or failed run leaves no half-written file behind.
fn decompress_once(
    dest: &Path,
    fa: &Path,
    stop: &AtomicBool,
    log: &mut dyn FnMut(String),
) -> Result<()> {
    log(format!(
        "  plain gzip: decompressing to {} (one-time) ...",
        fa.display()
    ));
    let tmp = PathBuf::from(format!("{}.part", fa.display()));
    let r = (|| -> Result<()> {
        let mut rd = flate2::read::MultiGzDecoder::new(std::io::BufReader::with_capacity(
            1 << 20,
            std::fs::File::open(dest)?,
        ));
        let mut w = std::io::BufWriter::with_capacity(1 << 20, std::fs::File::create(&tmp)?);
        let mut buf = vec![0u8; 1 << 20];
        loop {
            if stop.load(Ordering::Relaxed) {
                bail!("stopped");
            }
            let k = rd.read(&mut buf).context(Damaged)?;
            if k == 0 {
                break;
            }
            std::io::Write::write_all(&mut w, &buf[..k])?;
        }
        std::io::Write::flush(&mut w)?;
        Ok(())
    })();
    if let Err(e) = r {
        // never leave gigabytes of half-decompressed FASTA behind
        let _ = std::fs::remove_file(&tmp);
        return Err(e);
    }
    std::fs::rename(&tmp, fa)?;
    Ok(())
}

fn run_items(
    keys: &[&str],
    dest_dir: &Path,
    stop: &AtomicBool,
    log: &mut dyn FnMut(String),
    progress: &mut Progress<'_>,
) -> Result<()> {
    let mut failed = 0;
    for k in keys {
        let Some(it) = CATALOG.iter().find(|i| i.key == *k) else {
            log(format!("unknown item {k}"));
            failed += 1;
            continue;
        };
        let dest = dest_dir.join(it.dest);
        let url = source_url(it.url);
        log(format!(
            "\n> {}\n  {url}\n  -> {}",
            it.label,
            dest.display()
        ));
        let mut got = Got::Whole;
        // every catalog file is far above half a gigabyte
        let at_least = floor(500_000_000);
        let r = download(&url, &dest, at_least, stop, log, progress).and_then(|g| {
            got = g;
            let size = std::fs::metadata(&dest).map_or(0, |m| m.len());
            log(format!("  downloaded ({:.2} GB)", size as f64 / 1e9));
            prepare(it, &dest, stop, log, progress)
        });
        if let Err(e) = r {
            if stop.load(Ordering::Relaxed) {
                log("  stopped (run again to resume)".into());
                return Ok(());
            }
            if e.downcast_ref::<Damaged>().is_some() && !io_trouble(&e) && got == Got::Whole {
                let _ = std::fs::remove_file(&dest);
                log(format!(
                    "  FAILED: {e:#}. It was deleted, so the next run downloads it again."
                ));
            } else {
                log(format!("  FAILED: {e:#}  (run again to resume)"));
            }
            failed += 1;
        }
    }
    log(if failed == 0 {
        "\nAll done.".into()
    } else {
        format!("\nFinished with {failed} failure(s).")
    });
    if failed > 0 {
        bail!("{failed} item(s) failed");
    }
    Ok(())
}

/// What is on disk for a component: ready (downloaded and indexed), downloaded but not yet
/// indexed, or a partial download that the next run resumes.
fn state(it: &Item, dest: &Path) -> Option<String> {
    let side = |p: &Path, ext: &str| PathBuf::from(format!("{}.{ext}", p.display()));
    if dest.exists() {
        let indexed = match it.kind {
            Kind::Vcf => side(dest, "tbi").exists(),
            // bgzip references are indexed in place; plain gzip ones are decompressed first
            Kind::Fasta => {
                side(dest, "fai").exists() || side(&dest.with_extension(""), "fai").exists()
            }
        };
        return Some(if indexed {
            "ready".into()
        } else {
            "downloaded, not indexed yet".into()
        });
    }
    size_of(&part_of(dest)).map(|n| format!("partial, {:.0} MB: resumes", n as f64 / 1e6))
}

// ------------------------------------------------------------------ CLI

fn cli(args: &[String]) -> Result<()> {
    match args.first().map(String::as_str) {
        Some("list") => {
            let dest = default_dest();
            for it in &CATALOG {
                let st =
                    state(it, &dest.join(it.dest)).map_or(String::new(), |s| format!("  [{s}]"));
                println!("  {:8} {}{st}", it.key, it.label);
            }
            Ok(())
        }
        Some("download") => {
            let (mut items, mut dest) = (String::new(), default_dest());
            let mut i = 1;
            while i < args.len() {
                match args[i].as_str() {
                    "--items" if i + 1 < args.len() => {
                        items.clone_from(&args[i + 1]);
                        i += 1;
                    }
                    "--dest" if i + 1 < args.len() => {
                        dest = PathBuf::from(&args[i + 1]);
                        i += 1;
                    }
                    a => bail!("unknown argument {a}"),
                }
                i += 1;
            }
            let keys: Vec<&str> = if items == "all" {
                CATALOG.iter().map(|i| i.key).collect()
            } else {
                items.split(',').filter(|s| !s.is_empty()).collect()
            };
            if keys.is_empty() {
                bail!("--items is required (comma list of: hs37d5,grch38,dbsnp37,dbsnp38, or all)");
            }
            let stop = AtomicBool::new(false);
            let mut last_pct = u64::MAX;
            run_items(
                &keys,
                &dest,
                &stop,
                &mut |m| println!("{m}"),
                &mut |cur, total, _| {
                    if let Some(pct) = (cur * 100).checked_div(total)
                        && pct / 10 != last_pct / 10
                    {
                        println!("  {pct}%");
                        last_pct = pct;
                    }
                },
            )
        }
        Some("version") => {
            println!(
                "OpaqsBamExtractor_Setup {} (curl: {})",
                util::VERSION,
                curl()
            );
            Ok(())
        }
        _ => bail!(
            "usage: OpaqsBamExtractor_Setup [list | download --items a,b [--dest DIR] | version]"
        ),
    }
}

// ------------------------------------------------------------------ GUI

#[derive(Debug, Default)]
struct Shared {
    log: Vec<String>,
    cur: u64,
    total: u64,
    speed: f64,
    running: bool,
}

struct App {
    dest: String,
    picked: [bool; 4],
    shared: Arc<Mutex<Shared>>,
    stop: Arc<AtomicBool>,
}

impl App {
    fn new() -> Self {
        let s = Shared {
            log: vec![
                "Pick components and a download folder, then Download.".into(),
                "Interrupted downloads resume when you run them again.".into(),
                format!("curl: {}", curl()),
            ],
            ..Shared::default()
        };
        Self {
            dest: default_dest().to_string_lossy().into_owned(),
            picked: [false; 4],
            shared: Arc::new(Mutex::new(s)),
            stop: Arc::new(AtomicBool::new(false)),
        }
    }

    fn start(&mut self, ctx: &egui::Context) {
        let keys: Vec<&'static str> = CATALOG
            .iter()
            .zip(self.picked)
            .filter(|(_, p)| *p)
            .map(|(i, _)| i.key)
            .collect();
        if keys.is_empty() {
            return;
        }
        self.stop.store(false, Ordering::Relaxed);
        self.shared.lock().expect("state").running = true;
        let (shared, stop, dest, ctx) = (
            Arc::clone(&self.shared),
            Arc::clone(&self.stop),
            PathBuf::from(&self.dest),
            ctx.clone(),
        );
        std::thread::spawn(move || {
            let (s1, s2, c1, c2) = (
                Arc::clone(&shared),
                Arc::clone(&shared),
                ctx.clone(),
                ctx.clone(),
            );
            let r = run_items(
                &keys,
                &dest,
                &stop,
                &mut |m| {
                    s1.lock().expect("state").log.push(m);
                    c1.request_repaint();
                },
                &mut |cur, total, speed| {
                    let mut s = s2.lock().expect("state");
                    (s.cur, s.total, s.speed) = (cur, total, speed);
                    c2.request_repaint();
                },
            );
            let mut s = shared.lock().expect("state");
            if let Err(e) = r {
                s.log.push(format!("ERROR: {e:#}"));
            }
            // nothing runs any more: the bar must not show the last download's numbers
            (s.cur, s.total, s.speed) = (0, 0, 0.0);
            s.running = false;
            ctx.request_repaint();
        });
    }
}

impl eframe::App for App {
    fn ui(&mut self, ui: &mut egui::Ui, _frame: &mut eframe::Frame) {
        let ctx = ui.ctx().clone();
        let running = self.shared.lock().expect("state").running;
        if !running {
            opaqs_bam_extractor::shot::self_shot(&ctx);
        }
        if running {
            ctx.request_repaint_after(Duration::from_millis(300));
        }
        egui::Panel::top("top").show(ui, |ui| {
            ui.horizontal(|ui| {
                ui.heading(RichText::new("OpaqsBamExtractor Setup").strong());
                ui.label(
                    RichText::new(format!("v{} · reference & dbSNP downloader", util::VERSION))
                        .weak(),
                );
            });
        });
        egui::Panel::bottom("bar").show(ui, |ui| {
            let s = self.shared.lock().expect("state");
            ui.horizontal(|ui| {
                if s.total > 0 {
                    ui.add(
                        egui::ProgressBar::new(s.cur as f32 / s.total as f32)
                            .desired_width(320.0)
                            .text(format!(
                                "{:.0} / {:.0} MB  {:.1} MB/s",
                                s.cur as f64 / 1e6,
                                s.total as f64 / 1e6,
                                s.speed / 1e6
                            )),
                    );
                } else if s.cur > 0 {
                    ui.label(format!(
                        "{:.0} MB  {:.1} MB/s",
                        s.cur as f64 / 1e6,
                        s.speed / 1e6
                    ));
                } else {
                    ui.label(if running { "Working ..." } else { "Idle." });
                }
            });
        });
        egui::Panel::left("opts")
            .resizable(true)
            .default_size(470.0)
            .min_size(400.0)
            .show(ui, |ui| {
                ui.label(RichText::new("Download folder").strong());
                ui.horizontal(|ui| {
                    ui.add(
                        egui::TextEdit::singleline(&mut self.dest)
                            .desired_width(ui.available_width() - 80.0),
                    );
                    if ui.button("Browse…").clicked()
                        && let Some(d) = rfd::FileDialog::new().pick_folder()
                    {
                        self.dest = d.to_string_lossy().into_owned();
                    }
                });
                ui.separator();
                ui.label(RichText::new("Components").strong());
                for (i, it) in CATALOG.iter().enumerate() {
                    let label = match state(it, &Path::new(&self.dest).join(it.dest)) {
                        Some(st) => format!("{}   [{st}]", it.label),
                        None => it.label.to_string(),
                    };
                    ui.checkbox(&mut self.picked[i], label);
                }
                ui.separator();
                ui.horizontal(|ui| {
                    if ui
                        .add_enabled(
                            !running,
                            egui::Button::new(RichText::new("Download").strong()),
                        )
                        .clicked()
                    {
                        self.start(&ctx);
                    }
                    if ui
                        .add_enabled(
                            running,
                            egui::Button::new(RichText::new("Stop").color(Color32::LIGHT_RED)),
                        )
                        .clicked()
                    {
                        self.stop.store(true, Ordering::Relaxed);
                    }
                    if ui.button("Open folder").clicked() {
                        let _ = std::process::Command::new("explorer.exe")
                            .arg(&self.dest)
                            .spawn();
                    }
                });
                ui.label(
                    RichText::new(
                        "References are indexed (.fai/.gzi) and VCFs get their tabix index; \
                         no samtools needed.",
                    )
                    .weak()
                    .small(),
                );
            });
        egui::CentralPanel::default().show(ui, |ui| {
            let s = self.shared.lock().expect("state");
            egui::ScrollArea::both()
                .stick_to_bottom(true)
                .auto_shrink([false, false])
                .show(ui, |ui| {
                    for l in &s.log {
                        let col = if l.starts_with("ERROR") || l.contains("FAILED") {
                            Color32::LIGHT_RED
                        } else if l.contains("->") || l.contains("done") {
                            Color32::from_rgb(110, 200, 120)
                        } else {
                            ui.visuals().text_color()
                        };
                        ui.label(RichText::new(l).monospace().color(col));
                    }
                });
        });
    }
}

impl Drop for App {
    fn drop(&mut self) {
        // the program ends before the worker thread looks at `stop` again
        self.stop.store(true, Ordering::Relaxed);
        kill_curl();
    }
}

fn gui() -> eframe::Result {
    const TITLE: &str = "OpaqsBamExtractor Setup: reference & dbSNP downloader";
    let go = |renderer: eframe::Renderer| {
        let options = eframe::NativeOptions {
            viewport: egui::ViewportBuilder::default()
                .with_title(TITLE)
                .with_icon(egui::IconData {
                    rgba: opaqs_bam_extractor::icon::draw(64)
                        .into_iter()
                        .flatten()
                        .collect(),
                    width: 64,
                    height: 64,
                })
                .with_inner_size([1000.0, 620.0])
                .with_min_inner_size([820.0, 480.0]),
            renderer,
            ..Default::default()
        };
        eframe::run_native(
            TITLE,
            options,
            Box::new(|cc| {
                cc.egui_ctx.set_theme(egui::Theme::Dark);
                Ok(Box::new(App::new()))
            }),
        )
    };
    go(eframe::Renderer::Wgpu).or_else(|_| go(eframe::Renderer::Glow))
}

#[cfg(windows)]
#[allow(unsafe_code)]
fn attach_console() {
    unsafe extern "system" {
        fn GetStdHandle(n: u32) -> isize;
        fn AttachConsole(pid: u32) -> i32;
    }
    // SAFETY: plain Win32 calls with constant arguments.
    unsafe {
        let h = GetStdHandle(0xFFFF_FFF5);
        if h == 0 || h == -1 {
            AttachConsole(0xFFFF_FFFF);
        }
    }
}
#[cfg(not(windows))]
fn attach_console() {}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    if args.is_empty() {
        if let Err(e) = gui() {
            eprintln!("GUI failed: {e}");
        }
        return;
    }
    attach_console();
    if let Err(e) = cli(&args) {
        eprintln!("ERROR: {e:#}");
        std::process::exit(1);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn url_of(p: &Path) -> String {
        format!("file:///{}", p.to_string_lossy().replace('\\', "/"))
    }

    fn fetch(url: &str, dest: &Path) -> Result<()> {
        fetch_min(url, dest, 0).map(|_| ())
    }

    fn fetch_min(url: &str, dest: &Path, at_least: u64) -> Result<Got> {
        fetch_or_stop(url, dest, at_least, false)
    }

    fn fetch_or_stop(url: &str, dest: &Path, at_least: u64, stop: bool) -> Result<Got> {
        let _one = ONE
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        download(
            url,
            dest,
            at_least,
            &AtomicBool::new(stop),
            &mut |_| {},
            &mut |_, _, _| {},
        )
    }

    /// The program downloads one file at a time (`CURL` holds the one curl); so do the tests.
    static ONE: Mutex<()> = Mutex::new(());

    /// A login page instead of the file: small, and served with status 200.
    #[test]
    fn a_page_is_not_taken_for_the_file() {
        let dir = tempfile::tempdir().expect("dir");
        let page = dir.path().join("login.html");
        std::fs::write(&page, "<html>sign in</html>").expect("page");
        let dest = dir.path().join("big.gz");
        std::fs::write(part_of(&dest), vec![7u8; 5000]).expect("part");
        let e = fetch_min(&url_of(&page), &dest, 4000).expect_err("must refuse");
        assert!(format!("{e:#}").contains("cannot be this file"), "{e:#}");
        assert_eq!(size_of(&part_of(&dest)), Some(5000), "the partial is kept");
        assert!(!dest.exists());
    }

    /// The indexer fails on a file that was here before: it is not ours to delete.
    #[test]
    fn a_reference_that_was_here_before_is_never_deleted() {
        let dir = tempfile::tempdir().expect("dir");
        let it = CATALOG.iter().find(|i| i.key == "grch38").expect("item");
        let dest = dir.path().join(it.dest);
        // plain gzip, so Setup looks for the decompressed file next to it
        let mut gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::new(1));
        std::io::Write::write_all(&mut gz, b">a\nACGT\n").expect("gz");
        std::fs::write(&dest, gz.finish().expect("gz")).expect("write");
        let fa = dest.with_extension("");
        let run = || {
            prepare(
                it,
                &dest,
                &AtomicBool::new(false),
                &mut |_| {},
                &mut |_, _, _| {},
            )
        };
        std::fs::write(&fa, b"this is no FASTA\n").expect("fa");
        let e = run().expect_err("not a FASTA");
        assert!(e.downcast_ref::<Damaged>().is_none(), "{e:#}");
        assert!(fa.exists() && dest.exists());
        // without it the download is decompressed and indexed
        std::fs::remove_file(&fa).expect("rm");
        run().expect("prepare");
        assert_eq!(std::fs::read(&fa).expect("fa"), b">a\nACGT\n");
    }

    #[test]
    fn downloads_land_only_when_whole() {
        let dir = tempfile::tempdir().expect("dir");
        let src = dir.path().join("src.bin");
        let data: Vec<u8> = (0..200_000u32).map(|i| (i * 31 % 251) as u8).collect();
        std::fs::write(&src, &data).expect("src");
        let url = url_of(&src);
        let dest = dir.path().join("out").join("file.bin");

        // fresh download: the final name appears, the .part does not stay
        fetch(&url, &dest).expect("fresh");
        assert_eq!(std::fs::read(&dest).expect("dest"), data);
        assert!(!part_of(&dest).exists());

        // a partial download goes on where it stopped
        std::fs::remove_file(&dest).expect("rm");
        std::fs::write(part_of(&dest), &data[..50_000]).expect("part");
        fetch(&url, &dest).expect("resume");
        assert_eq!(std::fs::read(&dest).expect("dest"), data);

        // a smaller file at the final name is not a partial download of ours: put aside whole,
        // never appended to
        let other = vec![9u8; 50_000];
        let fai = |p: &Path| PathBuf::from(format!("{}.fai", p.display()));
        std::fs::write(&dest, &other).expect("other");
        std::fs::write(fai(&dest), b"index").expect("fai");
        // stopped before the download is whole: the user's file is still in its place
        let e = fetch_or_stop(&url, &dest, 1, true).expect_err("stopped");
        assert!(format!("{e:#}").contains("stopped"), "{e:#}");
        assert_eq!(std::fs::read(&dest).expect("dest"), other);
        assert!(fai(&dest).exists());
        fetch(&url, &dest).expect("fresh next to it");
        assert_eq!(std::fs::read(&dest).expect("dest"), data);
        let aside = PathBuf::from(format!("{}.earlier", dest.display()));
        assert_eq!(std::fs::read(&aside).expect("aside"), other);
        // its index went with it, so the new file does not look indexed
        assert!(fai(&aside).exists() && !fai(&dest).exists());

        // a partial .part longer than the file: started over
        std::fs::remove_file(&dest).expect("rm");
        std::fs::write(part_of(&dest), vec![7u8; 300_000]).expect("part");
        fetch(&url, &dest).expect("restart");
        assert_eq!(std::fs::read(&dest).expect("dest"), data);

        // a bigger file at the final name is another release: left alone, and an error
        let mut big = data.clone();
        big.extend_from_slice(b"more");
        std::fs::write(&dest, &big).expect("big");
        let e = fetch(&url, &dest).expect_err("must refuse");
        assert!(format!("{e:#}").contains("larger"), "{e:#}");
        assert_eq!(std::fs::read(&dest).expect("dest"), big);
    }

    #[test]
    fn only_data_errors_count_as_damage() {
        let disk = anyhow::Error::from(std::io::Error::new(
            std::io::ErrorKind::PermissionDenied,
            "held",
        ))
        .context(Damaged);
        assert!(io_trouble(&disk), "a locked or full disk is not damage");
        let gz = anyhow::Error::from(std::io::Error::new(std::io::ErrorKind::InvalidInput, "crc"))
            .context(Damaged);
        assert!(!io_trouble(&gz));
        assert!(!io_trouble(
            &anyhow::anyhow!("BGZF block CRC mismatch").context(Damaged)
        ));
    }

    #[test]
    fn a_damaged_vcf_is_deleted_so_the_next_run_fetches_it_again() {
        let dir = tempfile::tempdir().expect("dir");
        // one BGZF block with a wrong CRC
        let mut c = flate2::Compress::new(flate2::Compression::new(6), false);
        let body = b"##fileformat=VCFv4.2\n";
        let mut out = vec![0u8; 1024];
        c.compress(body, &mut out, flate2::FlushCompress::Finish)
            .expect("deflate");
        out.truncate(c.total_out() as usize);
        let mut b = vec![31, 139, 8, 4, 0, 0, 0, 0, 0, 255, 6, 0, b'B', b'C', 2, 0];
        b.extend_from_slice(&u16::try_from(out.len() + 25).expect("len").to_le_bytes());
        b.extend_from_slice(&out);
        b.extend_from_slice(&(crc32fast::hash(body) ^ 1).to_le_bytes());
        b.extend_from_slice(&u32::try_from(body.len()).expect("len").to_le_bytes());
        let mirror = dir.path().join("mirror");
        std::fs::create_dir_all(&mirror).expect("mirror");
        let it = CATALOG.iter().find(|i| i.key == "dbsnp37").expect("item");
        let name = it.url.rsplit('/').next().expect("name");
        std::fs::write(mirror.join(name), &b).expect("vcf");
        let dest_dir = dir.path().join("dest");
        // run_items through the mirror hook, as the GUI does
        let prefix = format!("{}/", url_of(&mirror));
        let r = with_mirror(&prefix, || {
            run_items(
                &["dbsnp37"],
                &dest_dir,
                &AtomicBool::new(false),
                &mut |_| {},
                &mut |_, _, _| {},
            )
        });
        assert!(r.is_err());
        assert!(
            !dest_dir.join(it.dest).exists(),
            "the damaged file must not stay"
        );
    }

    /// `OPAQS_SETUP_MIRROR` for one call (tests in this binary run one at a time here).
    #[allow(unsafe_code)]
    fn with_mirror<T>(prefix: &str, f: impl FnOnce() -> T) -> T {
        let _one = ONE
            .lock()
            .unwrap_or_else(std::sync::PoisonError::into_inner);
        // SAFETY: test-only; no other thread of this test binary reads the variable meanwhile
        unsafe { std::env::set_var("OPAQS_SETUP_MIRROR", prefix) };
        let r = f();
        unsafe { std::env::remove_var("OPAQS_SETUP_MIRROR") };
        r
    }
}
