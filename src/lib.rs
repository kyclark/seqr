use anyhow::{anyhow, bail, Context, Result};
use clap::{Parser, Subcommand, ValueEnum};
use kseq::{parse_reader, record::Fastx, Paths};
use regex::bytes::{Regex, RegexBuilder};
use std::{
    collections::{HashMap, HashSet},
    fmt,
    fs::File,
    io::{self, BufRead, BufReader, BufWriter, Write},
    ops::ControlFlow,
};

#[derive(Parser, Debug)]
#[command(arg_required_else_help = true, version, about)]
pub struct Cli {
    #[command(subcommand)]
    pub command: Command,
}

#[derive(Subcommand, Debug)]
pub enum Command {
    /// Search for records matching a pattern
    #[command(alias = "gr")]
    Grep(GrepArgs),

    /// Count records in each file
    #[command(alias = "co")]
    Count(CountArgs),

    /// Show record headers
    #[command(alias = "he")]
    Headers(HeadersArgs),

    /// Show sequence statistics
    #[command(alias = "st")]
    Stats(StatsArgs),

    /// Select records by length and/or ID
    #[command(alias = "fi")]
    Filter(FilterArgs),
}

#[derive(Debug, Parser)]
pub struct CountArgs {
    /// Input file(s)
    #[arg(value_name = "FILE", default_value = "-")]
    files: Vec<String>,
}

#[derive(Debug, Parser)]
pub struct HeadersArgs {
    /// Input file(s)
    #[arg(value_name = "FILE", default_value = "-")]
    files: Vec<String>,

    /// Print ID only
    #[arg(short, long("id"), conflicts_with = "desc_only")]
    id_only: bool,

    /// Print description only
    #[arg(short, long("desc"))]
    desc_only: bool,

    /// Maximum number of records to show from each file
    #[arg(short, long, value_name = "NUM",
          value_parser = clap::value_parser!(u64).range(1..))]
    limit: Option<u64>,
}

#[derive(Debug, Parser)]
pub struct StatsArgs {
    /// Input file(s)
    #[arg(value_name = "FILE", default_value = "-")]
    files: Vec<String>,

    /// Report the length reached by the N longest sequences
    #[arg(short, long("top-n"), value_name = "TOP_N", default_value = "100",
          value_parser = clap::value_parser!(u64).range(1..))]
    top_n: u64,

    /// Also print each sequence's ID and length (tab-separated) before the summary
    #[arg(short, long, conflicts_with = "tabular")]
    all: bool,

    /// Print one tab-separated row per file, after a header line
    #[arg(short('T'), long)]
    tabular: bool,
}

#[derive(Debug, Parser)]
pub struct FilterArgs {
    /// Minimum sequence length (0 = no minimum)
    #[arg(short, long("min-len"), value_name = "LEN", default_value = "0")]
    min_length: usize,

    /// Maximum sequence length (0 = no maximum)
    #[arg(short('x'), long("max-len"), value_name = "LEN", default_value = "0")]
    max_length: usize,

    /// Maximum number of records to output (0 = no limit)
    #[arg(short, long, value_name = "NUM", default_value = "0")]
    number: usize,

    /// Sequence ID or description to keep (repeat for more)
    #[arg(short, long = "id", alias = "ids", value_name = "ID")]
    ids: Vec<String>,

    /// File of sequence IDs/descriptions to keep, one per line
    #[arg(short('f'), long, value_name = "FILE", conflicts_with = "ids")]
    ids_from_file: Option<String>,

    /// Output file
    #[arg(short, long, value_name = "OUT")]
    output: Option<String>,

    /// FASTA sequence line width (0 = no wrapping)
    #[arg(
        short('w'),
        long("line-width"),
        value_name = "WIDTH",
        default_value = "0"
    )]
    line_width: usize,

    /// Input file
    #[arg(value_name = "FILE", default_value = "-")]
    file: String,
}

#[derive(Debug, Parser)]
pub struct GrepArgs {
    /// Output file
    #[arg(short, long, value_name = "OUTPUT")]
    output: Option<String>,

    /// Record part to search [default: head, or seq with -b/-d]
    /// (FASTA records are skipped for "qual")
    #[arg(short, long, value_name = "PART", value_enum)]
    part: Option<GrepRecordPart>,

    /// Also search the reverse complement of each sequence
    #[arg(short('b'), long("both-strands"))]
    both_strands: bool,

    /// PATTERN is a sequence with IUPAC codes (e.g., TNT matches TAT, TCT,
    /// TGT and TTT), not a regular expression
    #[arg(short('d'), long)]
    degenerate: bool,

    /// FASTA sequence line width (0 = no wrapping)
    #[arg(
        short('w'),
        long("line-width"),
        value_name = "WIDTH",
        default_value = "0"
    )]
    line_width: usize,

    /// Invert match
    #[arg(short('v'), long("invert-match"))]
    invert: bool,

    /// Case-insensitive search
    #[arg(short('i'), long)]
    insensitive: bool,

    /// Regular expression
    #[arg(value_name = "PATTERN")]
    pattern: String,

    /// Input file(s)
    #[arg(value_name = "FILE", default_value = "-")]
    files: Vec<String>,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, ValueEnum)]
enum GrepRecordPart {
    Head,
    #[value(name = "seq")]
    Sequence,
    #[value(name = "qual")]
    Quality,
}

/// Returned when one or more inputs could not be read. Each failure has
/// already been reported on STDERR, so callers should exit non-zero
/// without printing anything else.
#[derive(Debug)]
pub struct InputErrors;

impl fmt::Display for InputErrors {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "one or more inputs could not be read")
    }
}

impl std::error::Error for InputErrors {}

// --------------------------------------------------
pub fn run(args: Cli) -> Result<()> {
    match args.command {
        Command::Count(args) => count(args),
        Command::Grep(args) => grep(args),
        Command::Headers(args) => headers(args),
        Command::Filter(args) => filter(args),
        Command::Stats(args) => stats(args),
    }
}

// --------------------------------------------------
fn open(filename: &str) -> Result<Box<dyn BufRead>> {
    match filename {
        "-" => Ok(Box::new(BufReader::new(io::stdin()))),
        _ => Ok(Box::new(BufReader::new(
            File::open(filename).with_context(|| filename.to_string())?,
        ))),
    }
}

// --------------------------------------------------
/// Open a FASTA/FASTQ file (optionally gzipped).
/// Returns `None` for empty input, which has no records.
fn open_fastx(filename: &str) -> Result<Option<Paths<'static>>> {
    let mut reader = open(filename)?;
    let first = reader
        .fill_buf()
        .with_context(|| filename.to_string())?
        .first()
        .copied();

    match first {
        None => Ok(None),
        // '>' FASTA, '@' FASTQ, 0x1f gzip
        Some(b'>' | b'@' | 0x1f) => parse_reader(reader)
            .map(Some)
            .with_context(|| format!("{filename}: invalid or truncated FASTA/FASTQ")),
        // Don't let kseq treat it as a file-of-filenames
        Some(_) => bail!("{filename}: not a FASTA/FASTQ file"),
    }
}

// --------------------------------------------------
/// Call `f` on each record in `filename`.
/// Read errors are reported on STDERR and return `Ok(false)`;
/// errors from `f` (e.g., failed writes) are returned as `Err`.
fn for_each_record<F>(filename: &str, mut f: F) -> Result<bool>
where
    F: FnMut(&Fastx) -> Result<ControlFlow<()>>,
{
    let mut reader = match open_fastx(filename) {
        Ok(Some(reader)) => reader,
        Ok(None) => return Ok(true),
        Err(e) => {
            eprintln!("{e:#}");
            return Ok(false);
        }
    };

    loop {
        match reader.iter_record() {
            Ok(Some(rec)) => {
                if f(&rec)?.is_break() {
                    return Ok(true);
                }
            }
            Ok(None) => return Ok(true),
            Err(e) => {
                eprintln!("{filename}: {e}");
                return Ok(false);
            }
        }
    }
}

// --------------------------------------------------
fn finish(all_ok: bool) -> Result<()> {
    if all_ok {
        Ok(())
    } else {
        Err(InputErrors.into())
    }
}

// --------------------------------------------------
fn create_output(output: &Option<String>) -> Result<Box<dyn Write>> {
    Ok(match output {
        Some(name) => Box::new(BufWriter::new(
            File::create(name).with_context(|| name.to_string())?,
        )),
        None => Box::new(BufWriter::new(io::stdout().lock())),
    })
}

// --------------------------------------------------
fn write_record(
    out: &mut impl Write,
    rec: &Fastx,
    line_width: usize,
) -> io::Result<()> {
    if rec.is_fasta() {
        writeln!(out, ">{}{}", rec.head(), rec.des())?;
        let seq = rec.seq().as_bytes();
        if line_width == 0 || seq.is_empty() {
            out.write_all(seq)?;
            out.write_all(b"\n")
        } else {
            for line in seq.chunks(line_width) {
                out.write_all(line)?;
                out.write_all(b"\n")?;
            }
            Ok(())
        }
    } else {
        writeln!(
            out,
            "@{}{}\n{}\n{}\n{}",
            rec.head(),
            rec.des(),
            rec.seq(),
            rec.sep(),
            rec.qual()
        )
    }
}

// --------------------------------------------------
fn read_lines(path: &str) -> Result<Vec<String>> {
    let mut result = Vec::new();
    for line in open(path)?.lines() {
        let line = line.with_context(|| path.to_string())?;
        let line = line.trim();
        if !line.is_empty() {
            result.push(line.to_string());
        }
    }
    Ok(result)
}

// --------------------------------------------------
fn filter(args: FilterArgs) -> Result<()> {
    if args.min_length > 0 && args.max_length > 0 && args.min_length > args.max_length {
        bail!(
            "--min-len ({}) cannot be greater than --max-len ({})",
            args.min_length,
            args.max_length
        );
    }

    let ids = match &args.ids_from_file {
        Some(filename) => read_lines(filename)?,
        None => args.ids,
    };
    let id_lookup: HashSet<String> = ids.into_iter().collect();

    let keep = |rec: &Fastx| -> bool {
        let len = rec.seq().len();
        (args.min_length == 0 || len >= args.min_length)
            && (args.max_length == 0 || len <= args.max_length)
            && (id_lookup.is_empty()
                || id_lookup.contains(rec.head())
                || id_lookup.contains(rec.des().trim()))
    };

    let mut output = create_output(&args.output)?;
    let mut num_taken = 0;
    let ok = for_each_record(&args.file, |rec| {
        if keep(rec) {
            write_record(&mut output, rec, args.line_width)?;
            num_taken += 1;
            if num_taken == args.number {
                return Ok(ControlFlow::Break(()));
            }
        }
        Ok(ControlFlow::Continue(()))
    })?;
    output.flush()?;

    finish(ok)
}

// --------------------------------------------------
/// Running totals for one input file
struct SeqStats {
    format: &'static str,
    num_by_len: HashMap<usize, u64>,
    total_len: u64,
    /// How many times each byte value appears in the sequences.
    /// Four tables, filled in turn, let the CPU update them in parallel.
    byte_counts: [[u64; 256]; 4],
}

impl Default for SeqStats {
    fn default() -> Self {
        SeqStats {
            format: "",
            num_by_len: HashMap::new(),
            total_len: 0,
            byte_counts: [[0; 256]; 4],
        }
    }
}

impl SeqStats {
    fn add(&mut self, rec: &Fastx) {
        if self.format.is_empty() {
            self.format = if rec.is_fasta() { "FASTA" } else { "FASTQ" };
        }
        let seq = rec.seq().as_bytes();
        self.total_len += seq.len() as u64;
        *self.num_by_len.entry(seq.len()).or_insert(0) += 1;
        let [c0, c1, c2, c3] = &mut self.byte_counts;
        let (chunks, rest) = seq.as_chunks::<4>();
        for &[a, b, c, d] in chunks {
            c0[a as usize] += 1;
            c1[b as usize] += 1;
            c2[c as usize] += 1;
            c3[d as usize] += 1;
        }
        for &b in rest {
            c0[b as usize] += 1;
        }
    }

    /// Total occurrences of any of `bytes`
    fn count_of(&self, bytes: &[u8]) -> u64 {
        bytes
            .iter()
            .map(|&b| self.byte_counts.iter().map(|t| t[b as usize]).sum::<u64>())
            .sum()
    }

    /// `None` when there were no sequences
    fn summarize(&self, top_n: u64) -> Option<Summary> {
        let num_seqs: u64 = self.num_by_len.values().sum();
        if num_seqs == 0 {
            return None;
        }

        // (length, count), shortest first
        let mut counts: Vec<(usize, u64)> =
            self.num_by_len.iter().map(|(&l, &c)| (l, c)).collect();
        counts.sort_unstable();

        // The k-th shortest length (0-based)
        let nth = |k: u64| -> u64 {
            let mut seen = 0;
            for &(len, count) in &counts {
                seen += count;
                if k < seen {
                    return len as u64;
                }
            }
            unreachable!("k < num_seqs")
        };
        // Twice the median of the k-th through (end - 1)-th lengths,
        // doubled so that a half (x.5) stays exact
        let median_x2 = |start: u64, end: u64| -> u64 {
            let size = end - start;
            let mid = start + size / 2;
            if size % 2 == 1 {
                2 * nth(mid)
            } else {
                nth(mid - 1) + nth(mid)
            }
        };

        // Quartiles as seqkit computes them: Q1 and Q3 are the medians
        // of the lower and upper halves, each including the middle
        // value when the count is odd
        let q1_x2 = median_x2(0, num_seqs.div_ceil(2));
        let q2_x2 = median_x2(0, num_seqs);
        let q3_x2 = median_x2(num_seqs / 2, num_seqs);

        // Longest first for N50 and top N
        let mut seen = 0;
        let mut covered = 0;
        let mut n50 = None;
        let mut top_n_len = None;
        for &(len, count) in counts.iter().rev() {
            // N50: the length at which the longest sequences
            // first cover at least half of all residues
            if n50.is_none() && len > 0 {
                let needed = self.total_len.saturating_sub(2 * covered);
                let k = needed.div_ceil(2 * len as u64);
                if k <= count {
                    n50 = Some((len, seen + k.max(1)));
                }
            }
            seen += count;
            covered += len as u64 * count;
            if top_n_len.is_none() && seen >= top_n {
                top_n_len = Some(len);
            }
        }
        let (min_len, max_len) = (counts[0].0, counts[counts.len() - 1].0);
        let (n50, n50_num) = n50.unwrap_or((0, num_seqs));

        Some(Summary {
            format: self.format,
            num_seqs,
            total_len: self.total_len,
            min_len,
            max_len,
            avg_len: self.total_len as f64 / num_seqs as f64,
            quartiles: [q1_x2, q2_x2, q3_x2].map(Half),
            n50,
            n50_num,
            gc_pct: if self.total_len == 0 {
                0.0
            } else {
                100.0 * self.count_of(b"GgCc") as f64 / self.total_len as f64
            },
            n: self.count_of(b"Nn"),
            gaps: self.count_of(b"-. "),
            top_n_len: top_n_len.unwrap_or(min_len),
        })
    }
}

/// A value stored doubled, printed as "7" or "7.5"
#[derive(Debug, Clone, Copy)]
struct Half(u64);

impl fmt::Display for Half {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        if self.0.is_multiple_of(2) {
            write!(f, "{}", self.0 / 2)
        } else {
            write!(f, "{}.5", self.0 / 2)
        }
    }
}

struct Summary {
    format: &'static str,
    num_seqs: u64,
    total_len: u64,
    min_len: usize,
    max_len: usize,
    avg_len: f64,
    quartiles: [Half; 3],
    n50: usize,
    n50_num: u64,
    gc_pct: f64,
    n: u64,
    gaps: u64,
    top_n_len: usize,
}

// --------------------------------------------------
fn stats(args: StatsArgs) -> Result<()> {
    let mut out = BufWriter::new(io::stdout().lock());
    let show_filenames = args.files.len() > 1 && !args.tabular;
    let mut all_ok = true;

    if args.tabular {
        writeln!(
            out,
            "file\tformat\tnum_seqs\tsum_len\tmin_len\tavg_len\tmax_len\t\
             Q1\tQ2\tQ3\tsum_gap\tN50\tN50_num\tGC(%)\tsum_n\ttop_{}",
            args.top_n
        )?;
    }

    for filename in &args.files {
        let mut seq_stats = SeqStats::default();
        let mut banner_shown = false;
        let mut banner = |out: &mut BufWriter<_>| -> io::Result<()> {
            if show_filenames && !banner_shown {
                banner_shown = true;
                writeln!(out, "==> {filename} <==")?;
            }
            Ok(())
        };

        let ok = for_each_record(filename, |rec| {
            seq_stats.add(rec);
            if args.all {
                banner(&mut out)?;
                writeln!(out, "{}\t{}", rec.head(), rec.seq().len())?;
            }
            Ok(ControlFlow::Continue(()))
        })?;
        if !ok {
            all_ok = false;
            continue;
        }

        let Some(sum) = seq_stats.summarize(args.top_n) else {
            eprintln!("{filename}: no sequences found");
            all_ok = false;
            continue;
        };
        let [q1, q2, q3] = sum.quartiles;

        if args.tabular {
            writeln!(
                out,
                "{filename}\t{}\t{}\t{}\t{}\t{:.1}\t{}\t{q1}\t{q2}\t{q3}\t{}\t{}\t{}\t{:.2}\t{}\t{}",
                sum.format,
                sum.num_seqs,
                sum.total_len,
                sum.min_len,
                sum.avg_len,
                sum.max_len,
                sum.gaps,
                sum.n50,
                sum.n50_num,
                sum.gc_pct,
                sum.n,
                sum.top_n_len,
            )?;
        } else {
            banner(&mut out)?;
            writeln!(out, "Num seqs: {}", sum.num_seqs)?;
            writeln!(out, "Total residues: {}", sum.total_len)?;
            writeln!(out, "Smallest: {}", sum.min_len)?;
            writeln!(out, "Largest: {}", sum.max_len)?;
            writeln!(out, "Average: {:.1}", sum.avg_len)?;
            writeln!(out, "Top {}: {}", args.top_n, sum.top_n_len)?;
            writeln!(out, "Q1: {q1}")?;
            writeln!(out, "Q2: {q2}")?;
            writeln!(out, "Q3: {q3}")?;
            writeln!(out, "N50: {}", sum.n50)?;
            writeln!(out, "N50 num: {}", sum.n50_num)?;
            writeln!(out, "GC%: {:.2}", sum.gc_pct)?;
            writeln!(out, "Ns: {}", sum.n)?;
            writeln!(out, "Gaps: {}", sum.gaps)?;
        }
    }
    out.flush()?;

    finish(all_ok)
}

// --------------------------------------------------
fn count(args: CountArgs) -> Result<()> {
    let mut out = BufWriter::new(io::stdout().lock());
    let mut total = 0;
    let mut all_ok = true;

    for filename in &args.files {
        let mut num = 0;
        let ok = for_each_record(filename, |_| {
            num += 1;
            Ok(ControlFlow::Continue(()))
        })?;

        if ok {
            if filename == "-" {
                writeln!(out, "{num:>10}")?;
            } else {
                writeln!(out, "{num:>10} {filename}")?;
            }
            total += num;
        }
        all_ok &= ok;
    }

    if args.files.len() > 1 {
        writeln!(out, "{total:>10} total")?;
    }
    out.flush()?;

    finish(all_ok)
}

// --------------------------------------------------
/// Complement of a nucleotide, including IUPAC codes; case is kept
fn complement(base: u8) -> u8 {
    let comp = match base.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        // S, W, N and anything else are their own complement
        other => other,
    };
    if base.is_ascii_lowercase() {
        comp.to_ascii_lowercase()
    } else {
        comp
    }
}

// --------------------------------------------------
/// Write the reverse complement of `seq` into `buf`
fn reverse_complement(seq: &[u8], buf: &mut Vec<u8>) {
    buf.clear();
    buf.extend(seq.iter().rev().map(|&b| complement(b)));
}

// --------------------------------------------------
/// Turn a sequence with IUPAC codes into a regular expression,
/// e.g., "TNT" becomes "T[ACGT]T"; case is kept
fn iupac_to_regex(pattern: &str) -> Result<String> {
    let mut regex = String::new();
    for c in pattern.chars() {
        let class = match c.to_ascii_uppercase() {
            'A' => "A",
            'C' => "C",
            'G' => "G",
            'T' => "T",
            'U' => "U",
            'R' => "[AG]",
            'Y' => "[CT]",
            'S' => "[CG]",
            'W' => "[AT]",
            'K' => "[GT]",
            'M' => "[AC]",
            'B' => "[CGT]",
            'D' => "[AGT]",
            'H' => "[ACT]",
            'V' => "[ACG]",
            'N' => "[ACGT]",
            _ => bail!(r#"Invalid IUPAC code "{c}" in pattern "{pattern}""#),
        };
        if c.is_ascii_lowercase() {
            regex.push_str(&class.to_ascii_lowercase());
        } else {
            regex.push_str(class);
        }
    }
    Ok(regex)
}

// --------------------------------------------------
fn grep(args: GrepArgs) -> Result<()> {
    let seq_only = args.both_strands || args.degenerate;
    let part = match args.part {
        None if seq_only => GrepRecordPart::Sequence,
        None => GrepRecordPart::Head,
        Some(GrepRecordPart::Sequence) => GrepRecordPart::Sequence,
        Some(_) if seq_only => {
            bail!("--both-strands and --degenerate only work with --part seq")
        }
        Some(part) => part,
    };

    let regex = if args.degenerate {
        iupac_to_regex(&args.pattern)?
    } else {
        args.pattern.clone()
    };
    let pattern: Regex = RegexBuilder::new(&regex)
        .case_insensitive(args.insensitive)
        .build()
        .map_err(|_| anyhow!(r#"Invalid pattern "{}""#, args.pattern))?;

    let mut output = create_output(&args.output)?;
    let mut head = Vec::new();
    let mut rev = Vec::new();
    let mut all_ok = true;

    for filename in &args.files {
        all_ok &= for_each_record(filename, |rec| {
            let is_match = match part {
                GrepRecordPart::Head => {
                    head.clear();
                    head.extend_from_slice(rec.head().as_bytes());
                    head.extend_from_slice(rec.des().as_bytes());
                    pattern.is_match(&head)
                }
                GrepRecordPart::Sequence => {
                    let seq = rec.seq().as_bytes();
                    pattern.is_match(seq)
                        || (args.both_strands && {
                            reverse_complement(seq, &mut rev);
                            pattern.is_match(&rev)
                        })
                }
                GrepRecordPart::Quality if rec.is_fasta() => {
                    return Ok(ControlFlow::Continue(()));
                }
                GrepRecordPart::Quality => pattern.is_match(rec.qual().as_bytes()),
            };

            if is_match ^ args.invert {
                write_record(&mut output, rec, args.line_width)?;
            }
            Ok(ControlFlow::Continue(()))
        })?;
    }
    output.flush()?;

    finish(all_ok)
}

// --------------------------------------------------
fn headers(args: HeadersArgs) -> Result<()> {
    let mut out = BufWriter::new(io::stdout().lock());
    let show_filenames = args.files.len() > 1;
    let mut all_ok = true;

    for filename in &args.files {
        let mut num = 0;
        let ok = for_each_record(filename, |rec| {
            if num == 0 && show_filenames {
                writeln!(out, "==> {filename} <==")?;
            }
            if args.id_only {
                writeln!(out, "{}", rec.head())?;
            } else if args.desc_only {
                writeln!(out, "{}", rec.des().trim())?;
            } else {
                writeln!(out, "{}{}", rec.head(), rec.des())?;
            }
            num += 1;
            Ok(if args.limit == Some(num) {
                ControlFlow::Break(())
            } else {
                ControlFlow::Continue(())
            })
        })?;

        // An empty file still gets a banner
        if ok && num == 0 && show_filenames {
            writeln!(out, "==> {filename} <==")?;
        }
        all_ok &= ok;
    }
    out.flush()?;

    finish(all_ok)
}
