use anyhow::{anyhow, bail, Context, Result};
use clap::{Parser, Subcommand, ValueEnum};
use kseq::{parse_reader, record::Fastx, Paths};
use regex::RegexBuilder;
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

    /// Show sequence length statistics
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
    /// Input file
    #[arg(value_name = "FILE", default_value = "-")]
    file: String,

    /// Report the length reached by the N longest sequences
    #[arg(short, long("top-n"), value_name = "TOP_N", default_value = "100",
          value_parser = clap::value_parser!(u64).range(1..))]
    top_n: u64,

    /// Also print each sequence's ID and length (tab-separated) before the summary
    #[arg(short, long)]
    all: bool,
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

    /// Input file
    #[arg(value_name = "FILE", default_value = "-")]
    file: String,
}

#[derive(Debug, Parser)]
pub struct GrepArgs {
    /// Output file
    #[arg(short, long, value_name = "OUTPUT")]
    output: Option<String>,

    /// Record part to search (FASTA records are skipped for "qual")
    #[arg(short, long, value_name = "PART", value_enum, default_value_t = GrepRecordPart::Head)]
    part: GrepRecordPart,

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
fn write_record(out: &mut impl Write, rec: &Fastx) -> io::Result<()> {
    if rec.is_fasta() {
        writeln!(out, ">{}{}\n{}", rec.head(), rec.des(), rec.seq())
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
            write_record(&mut output, rec)?;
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
fn stats(args: StatsArgs) -> Result<()> {
    let mut out = BufWriter::new(io::stdout().lock());
    let mut num_by_len: HashMap<usize, u64> = HashMap::new();
    let mut total_len: u128 = 0;

    let ok = for_each_record(&args.file, |rec| {
        let len = rec.seq().len();
        total_len += len as u128;
        *num_by_len.entry(len).or_insert(0) += 1;
        if args.all {
            writeln!(out, "{}\t{len}", rec.head())?;
        }
        Ok(ControlFlow::Continue(()))
    })?;
    if !ok {
        out.flush()?;
        return Err(InputErrors.into());
    }

    let num_seqs: u64 = num_by_len.values().sum();
    if num_seqs == 0 {
        bail!("{}: no sequences found", args.file);
    }

    let mut lengths: Vec<usize> = num_by_len.keys().copied().collect();
    lengths.sort_unstable_by(|a, b| b.cmp(a));
    let largest = lengths[0];
    let smallest = lengths[lengths.len() - 1];

    // Walk lengths from longest to shortest until we've seen N sequences.
    // With fewer than N sequences, all of them are in the top N.
    let mut seen = 0;
    let mut top_n_len = smallest;
    for len in &lengths {
        seen += num_by_len[len];
        if seen >= args.top_n {
            top_n_len = *len;
            break;
        }
    }

    writeln!(out, "Num seqs: {num_seqs}")?;
    writeln!(out, "Total residues: {total_len}")?;
    writeln!(out, "Smallest: {smallest}")?;
    writeln!(out, "Largest: {largest}")?;
    writeln!(out, "Average: {:.1}", total_len as f64 / num_seqs as f64)?;
    writeln!(out, "Top {}: {top_n_len}", args.top_n)?;
    out.flush()?;

    Ok(())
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
fn grep(args: GrepArgs) -> Result<()> {
    let pattern = RegexBuilder::new(&args.pattern)
        .case_insensitive(args.insensitive)
        .build()
        .map_err(|_| anyhow!(r#"Invalid pattern "{}""#, args.pattern))?;

    let mut output = create_output(&args.output)?;
    let mut head = String::new();
    let mut all_ok = true;

    for filename in &args.files {
        all_ok &= for_each_record(filename, |rec| {
            let search = match args.part {
                GrepRecordPart::Head => {
                    head.clear();
                    head.push_str(rec.head());
                    head.push_str(rec.des());
                    head.as_str()
                }
                GrepRecordPart::Sequence => rec.seq(),
                GrepRecordPart::Quality if rec.is_fasta() => {
                    return Ok(ControlFlow::Continue(()));
                }
                GrepRecordPart::Quality => rec.qual(),
            };

            if pattern.is_match(search) ^ args.invert {
                write_record(&mut output, rec)?;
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
