//! OpaqsBamExtractor: BAM -> 23andMe re-genotyper + BAM characterization, with its own BAM and
//! pileup engine (base columns byte-identical to `samtools mpileup -B`).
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
pub mod bam;
pub mod baq;
pub mod bgzf;
pub mod call;
pub mod check;
pub mod extract;
pub mod fasta;
pub mod icon;
pub mod native;
pub mod pileup;
pub mod qc;
pub mod shot;
pub mod util;
