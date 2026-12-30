#![cfg_attr(not(test), windows_subsystem = "windows")]
//! CLI (any argument) or GUI (no arguments). The GUI runs every job as a child copy of this
//! exe in CLI mode, so Stop can kill the whole job tree and the GUI never blocks.
#![allow(
    clippy::too_many_lines,
    clippy::many_single_char_names,
    clippy::similar_names,
    clippy::struct_excessive_bools,
    clippy::format_collect,
    clippy::case_sensitive_file_extension_comparisons,
    clippy::naive_bytecount,
    clippy::single_match_else,
    clippy::inconsistent_struct_constructor,
    clippy::doc_markdown,
    clippy::byte_char_slices,
    clippy::map_unwrap_or,
    clippy::semicolon_if_nothing_returned,
    clippy::manual_is_multiple_of,
    // genome positions and read lengths are far below 2^31
    clippy::cast_possible_wrap
)]
mod gui;

use anyhow::Result;
use clap::{Args, Parser, Subcommand};
use opaqs_bam_extractor::{call, check, extract, native, pileup, qc, util};

#[derive(Parser)]
#[command(
    name = "OpaqsBamExtractor",
    version,
    about = "BAM -> 23andMe re-genotyper + BAM analyzer"
)]
struct Cli {
    #[command(subcommand)]
    cmd: Cmd,
}

#[derive(Subcommand)]
enum Cmd {
    /// Characterize a BAM (platform, read geometry, quality, coverage, sex)
    Bamqc {
        /// default: BAMX_BAM, else "bam" in OpaqsBamExtractor.defaults.json
        #[arg(long)]
        bam: Option<String>,
        #[arg(long, default_value_t = 60_000)]
        max_reads: u64,
        /// also write the report here
        #[arg(long)]
        out: Option<String>,
    },
    /// BAM -> 23andMe genotype file at every template site
    Extract(Box<ExtractArgs>),
    /// Concordance of an output file against a reference 23andMe file
    Validate {
        ours: String,
        reference: String,
        #[arg(long)]
        chroms: Option<String>,
        #[arg(long, default_value_t = 15)]
        show_mismatch: usize,
        #[arg(long)]
        json: Option<String>,
    },
    /// Integrity + agreement with a 23andMe-format file and with a variant caller's VCF of the same sample
    Doublecheck {
        ours: String,
        /// default: BAMX_TEMPLATE, else "template" in OpaqsBamExtractor.defaults.json
        #[arg(long)]
        compare: Option<String>,
        /// DRAGEN SNV VCF (default: BAMX_DRAGEN, else "dragen" in the defaults file)
        #[arg(long)]
        dragen: Option<String>,
        #[arg(long)]
        json: Option<String>,
    },
    /// Independent Mendelian check against the parents' arrays
    Trio {
        child: String,
        /// default: BAMX_FATHER, else "father" in OpaqsBamExtractor.defaults.json
        father: Option<String>,
        /// default: BAMX_MOTHER, else "mother" in OpaqsBamExtractor.defaults.json
        mother: Option<String>,
        #[arg(long)]
        chroms: Option<String>,
        #[arg(long)]
        json: Option<String>,
    },
    /// Columns 1-5 of `samtools mpileup -f REF -l SITES -r CHROM -B` from the native engine
    /// (for checking it against samtools)
    Pileup {
        #[arg(long)]
        bam: Option<String>,
        #[arg(long = "ref")]
        reference: Option<String>,
        /// sites file: "chrom<TAB>1-based pos" per line (what `mpileup -l` takes)
        #[arg(long)]
        sites: String,
        #[arg(long)]
        chroms: Option<String>,
        #[arg(long, default_value_t = 20)]
        min_bq: u8,
        #[arg(long, default_value_t = 20)]
        min_mq: u8,
        #[arg(long, default_value_t = 8000)]
        max_depth: usize,
        /// with BAQ, as `samtools mpileup` without `-B`
        #[arg(long)]
        baq: bool,
        /// write here instead of stdout
        #[arg(long)]
        out: Option<String>,
    },
    /// Index a reference FASTA (`samtools faidx` without samtools): writes .fai, and .gzi for bgzip
    Faidx {
        fasta: String,
        /// write the index files here instead of next to the FASTA
        #[arg(long)]
        out_dir: Option<String>,
    },
    /// Print the engine version (and samtools, used only for --engine samtools)
    Version,
}

#[derive(Args)]
struct ExtractArgs {
    /// default: BAMX_BAM, else "bam" in OpaqsBamExtractor.defaults.json
    #[arg(long)]
    bam: Option<String>,
    /// default: BAMX_REF, else "reference" in OpaqsBamExtractor.defaults.json
    #[arg(long = "ref")]
    reference: Option<String>,
    #[arg(long, default_value_t = util::samtools_default())]
    samtools: String,
    /// 23andMe-format text or VCF(.gz) of known sites
    /// (default: BAMX_TEMPLATE, else "template" in OpaqsBamExtractor.defaults.json)
    #[arg(long)]
    template: Option<String>,
    #[arg(long)]
    out: String,
    #[arg(long, value_parser = ["male", "female"])]
    sex: Option<String>,
    /// comma list, e.g. 21,22,X
    #[arg(long)]
    chroms: Option<String>,
    #[arg(long)]
    limit: Option<u64>,
    #[arg(long, default_value_t = 20)]
    min_bq: u32,
    #[arg(long, default_value_t = 20)]
    min_mq: u32,
    #[arg(long, default_value_t = 8)]
    min_depth: u32,
    #[arg(long, default_value_t = 5)]
    min_depth_hap: u32,
    #[arg(long, default_value_t = 8000)]
    max_depth: u32,
    #[arg(long, default_value_t = call::HET_LO)]
    het_lo: f64,
    #[arg(long, default_value_t = call::HET_HI)]
    het_hi: f64,
    #[arg(long, default_value_t = call::HAP_MIN_FRAC)]
    hap_min_frac: f64,
    #[arg(long, default_value = "single", value_parser = ["single", "double"])]
    hemizygous_style: String,
    #[arg(long)]
    include_indels: bool,
    #[arg(long, default_value_t = 4)]
    threads: usize,
    #[arg(long)]
    resume: bool,
    #[arg(long)]
    no_spike_guard: bool,
    #[arg(long)]
    no_sites: bool,
    #[arg(long)]
    force_build: bool,
    /// BAQ on (slower and less concordant; the pre-1.3 default). Built in since 2.3.
    #[arg(long)]
    baq: bool,
    /// pileup engine: native (built in, default) or samtools (child process)
    #[arg(long, default_value = "native", value_parser = ["native", "samtools"])]
    engine: String,
}

fn chroms(s: Option<&String>) -> Result<Option<Vec<String>>> {
    s.map(|c| util::chrom_list(c)).transpose()
}

fn write_json(p: Option<&String>, v: &serde_json::Value) -> Result<()> {
    if let Some(p) = p {
        util::free_to_write(p, util::is_our_json)?;
        std::fs::write(p, serde_json::to_string_pretty(v)?)?;
        println!("  JSON written: {p}");
    }
    Ok(())
}

fn cli(c: Cli) -> Result<()> {
    match c.cmd {
        Cmd::Bamqc {
            bam,
            max_reads,
            out,
        } => {
            let bam = util::need(bam, util::bam_default(), "--bam", "BAMX_BAM")?;
            if let Some(o) = &out {
                util::free_to_write(o, util::is_our_bam_report)?;
            }
            let r = qc::report(&bam, max_reads)?;
            println!("{r}");
            if let Some(o) = out {
                std::fs::write(o, &r)?;
            }
        }
        Cmd::Extract(a) => {
            let engine = if a.engine == "samtools" {
                extract::Engine::Samtools
            } else {
                extract::Engine::Native
            };
            let p = extract::Params {
                engine,
                samtools: a.samtools,
                reference: util::need(a.reference, util::ref_default(), "--ref", "BAMX_REF")?,
                bam: util::need(a.bam, util::bam_default(), "--bam", "BAMX_BAM")?,
                template: util::need(
                    a.template,
                    util::ck_default(),
                    "--template",
                    "BAMX_TEMPLATE",
                )?,
                out: a.out,
                sex: a.sex,
                chroms: chroms(a.chroms.as_ref())?,
                limit: a.limit,
                min_bq: a.min_bq,
                min_mq: a.min_mq,
                min_dp: a.min_depth,
                min_dp_hap: a.min_depth_hap,
                max_depth: a.max_depth,
                het_lo: a.het_lo,
                het_hi: a.het_hi,
                hap_min_frac: a.hap_min_frac,
                spike_guard: !a.no_spike_guard,
                hemizygous_style: a.hemizygous_style,
                snv_only: !a.include_indels,
                threads: a.threads,
                resume: a.resume,
                emit_sites: !a.no_sites,
                force_build: a.force_build,
                baq: a.baq,
                work_dir: None,
            };
            let s = extract::run_extract(&p)?;
            println!("{}", extract::format_summary(&s));
        }
        Cmd::Validate {
            ours,
            reference,
            chroms: ch,
            show_mismatch,
            json,
        } => {
            let (o, j) = check::validate(
                &ours,
                &reference,
                chroms(ch.as_ref())?.as_deref(),
                show_mismatch,
            )?;
            print!("{o}");
            write_json(json.as_ref(), &j)?;
        }
        Cmd::Doublecheck {
            ours,
            compare,
            dragen,
            json,
        } => {
            let ck = util::need(compare, util::ck_default(), "--compare", "BAMX_TEMPLATE")?;
            let dr = util::need(dragen, util::dragen_default(), "--dragen", "BAMX_DRAGEN")?;
            let (o, j) = check::doublecheck(&ours, &ck, &dr, &mut |m| eprintln!("{m}"))?;
            print!("{o}");
            write_json(json.as_ref(), &j)?;
        }
        Cmd::Trio {
            child,
            father,
            mother,
            chroms: ch,
            json,
        } => {
            let father = util::need(
                father,
                util::father_default(),
                "the father's file",
                "BAMX_FATHER",
            )?;
            let mother = util::need(
                mother,
                util::mother_default(),
                "the mother's file",
                "BAMX_MOTHER",
            )?;
            let (o, j) = check::trio(&child, &father, &mother, chroms(ch.as_ref())?.as_deref())?;
            print!("{o}");
            write_json(json.as_ref(), &j)?;
        }
        Cmd::Pileup {
            bam,
            reference,
            sites,
            chroms: ch,
            min_bq,
            min_mq,
            max_depth,
            baq,
            out,
        } => {
            let bam = util::need(bam, util::bam_default(), "--bam", "BAMX_BAM")?;
            let reference = util::need(reference, util::ref_default(), "--ref", "BAMX_REF")?;
            let opts = pileup::Opts {
                min_mq,
                min_bq,
                max_depth,
                baq: if baq {
                    pileup::Baq::On
                } else {
                    pileup::Baq::Off
                },
            };
            let ch = chroms(ch.as_ref())?;
            if let Some(o) = &out {
                util::free_to_write(o, util::is_pileup_text)?;
            }
            let mut w: Box<dyn std::io::Write> = match out {
                Some(o) => Box::new(std::io::BufWriter::with_capacity(
                    1 << 20,
                    std::fs::File::create(o)?,
                )),
                None => Box::new(std::io::BufWriter::new(std::io::stdout().lock())),
            };
            native::dump(
                std::path::Path::new(&bam),
                std::path::Path::new(&reference),
                std::path::Path::new(&sites),
                ch.as_deref(),
                opts,
                &mut w,
            )?;
            w.flush()?;
        }
        Cmd::Faidx { fasta, out_dir } => {
            let t = std::time::Instant::now();
            let st = opaqs_bam_extractor::fasta::build_index(
                std::path::Path::new(&fasta),
                out_dir.as_deref().map(std::path::Path::new),
            )?;
            println!(
                "indexed {}: {} sequences, {} bases{} ({:.1} s)",
                fasta,
                st.sequences,
                util::commas(st.bases),
                st.gzi_entries
                    .map_or(String::new(), |n| format!(", .gzi with {n} blocks")),
                t.elapsed().as_secs_f64()
            );
            if st.duplicates > 0 {
                eprintln!(
                    "warning: {} sequence(s) repeat an earlier name and were left out (samtools keeps the first one too)",
                    st.duplicates
                );
            }
        }
        Cmd::Version => {
            println!(
                "OpaqsBamExtractor {} (Rust, {}) - built-in BAM/BGZF/pileup engine, samtools/htslib 1.24 mpileup rules",
                util::VERSION,
                std::env::consts::ARCH
            );
            let s = util::samtools_default();
            println!(
                "samtools (only for --engine samtools): {}  [{s}]",
                util::tool_version(&s)
            );
        }
    }
    Ok(())
}

/// A windows-subsystem exe started from a terminal has no stdout; borrow the parent console.
/// Pipes (GUI child, `> file`) are left alone.
#[cfg(windows)]
#[allow(unsafe_code)]
fn attach_console() {
    unsafe extern "system" {
        fn GetStdHandle(n: u32) -> isize;
        fn AttachConsole(pid: u32) -> i32;
    }
    // SAFETY: plain Win32 calls with constant arguments.
    unsafe {
        let h = GetStdHandle(0xFFFF_FFF5); // STD_OUTPUT_HANDLE
        if h == 0 || h == -1 {
            AttachConsole(0xFFFF_FFFF); // ATTACH_PARENT_PROCESS
        }
    }
}
#[cfg(not(windows))]
fn attach_console() {}

fn main() {
    if std::env::args_os().len() <= 1 {
        if let Err(e) = gui::run() {
            eprintln!("GUI failed: {e}");
        }
        return;
    }
    attach_console();
    let c = Cli::parse();
    if let Err(e) = cli(c) {
        eprintln!("ERROR: {e:#}");
        std::process::exit(1);
    }
}
