# seqr

A FASTX sequence tool written in Rust.

Input may be FASTA or FASTQ, optionally gzipped.
Wherever a file is accepted, `-` (the default) reads from STDIN.
Empty input is treated as having no records.

When a file can't be read, the error is printed to STDERR, the remaining files are still processed, and the program exits with status 1.

## Usage

```
Usage: seqr <COMMAND>

Commands:
  grep     Search for records matching a pattern
  count    Count records in each file
  headers  Show record headers
  stats    Show sequence statistics
  filter   Select records by length and/or ID
  help     Print this message or the help of the given subcommand(s)

Options:
  -h, --help     Print help
  -V, --version  Print version
```

Each command can be shortened to its first two letters, e.g., `seqr co`.

### grep

```
Usage: seqr grep [OPTIONS] <PATTERN> [FILE]...

Arguments:
  <PATTERN>  Regular expression
  [FILE]...  Input file(s) [default: -]

Options:
  -o, --output <OUTPUT>     Output file
  -p, --part <PART>         Record part to search [default: head, or seq with -b/-d] (FASTA records are skipped for "qual") [possible values: head, seq, qual]
  -b, --both-strands        Also search the reverse complement of each sequence
  -d, --degenerate          PATTERN is a sequence with IUPAC codes (e.g., TNT matches TAT, TCT, TGT and TTT), not a regular expression
  -w, --line-width <WIDTH>  FASTA sequence line width (0 = no wrapping) [default: 0]
  -v, --invert-match        Invert match
  -i, --insensitive         Case-insensitive search
  -h, --help                Print help
```

The `head` part is the ID plus the description, e.g., `DF000000002.4 AluY`.

`-b` also searches the reverse complement of each sequence, so a regular expression like `^AAAC` matches a sequence that starts with `AAAC` on either strand.
`-d` treats PATTERN as a sequence with IUPAC codes (`N`, `R`, `Y`, …) instead of a regular expression.
An IUPAC code matches only in the pattern: `TNT` matches `TAT` but not `TNT` in the sequence.
Both options search sequences, so they set `--part seq`.

`-w` wraps FASTA sequence lines at the given width; FASTQ is never wrapped.

### count

```
Usage: seqr count [FILE]...

Arguments:
  [FILE]...  Input file(s) [default: -]

Options:
  -h, --help  Print help
```

### headers

```
Usage: seqr headers [OPTIONS] [FILE]...

Arguments:
  [FILE]...  Input file(s) [default: -]

Options:
  -i, --id           Print ID only
  -d, --desc         Print description only
  -l, --limit <NUM>  Maximum number of records to show from each file
  -h, --help         Print help
```

With more than one file, each file's headers follow a `==> FILE <==` line.

### stats

```
Usage: seqr stats [OPTIONS] [FILE]...

Arguments:
  [FILE]...  Input file(s) [default: -]

Options:
  -t, --top-n <TOP_N>  Report the length reached by the N longest sequences [default: 100]
  -a, --all            Also print each sequence's ID and length (tab-separated) before the summary
  -T, --tabular        Print one tab-separated row per file, after a header line
  -h, --help           Print help
```

```
$ seqr stats tests/inputs/dfam.fa
Num seqs: 1393
Total residues: 1785272
Smallest: 34
Largest: 16306
Average: 1281.6
Top 100: 4996
Q1: 361
Q2: 584
Q3: 1129
N50: 3237
N50 num: 155
GC%: 46.02
Ns: 20205
Gaps: 0
```

With `-a`, the per-sequence lines are the only ones containing a tab, so `awk -F'\t' 'NF==2'` selects them.

With more than one file, each file's statistics follow a `==> FILE <==` line.
`-T` instead prints a header line and one tab-separated row per file:

```
$ seqr stats -T tests/inputs/lens.fa tests/inputs/reads.fq
file	format	num_seqs	sum_len	min_len	avg_len	max_len	Q1	Q2	Q3	sum_gap	N50	N50_num	GC(%)	sum_n	top_100
tests/inputs/lens.fa	FASTA	5	105	5	21.0	40	10	25	25	0	25	2	46.67	0	5
tests/inputs/reads.fq	FASTQ	4	30	4	7.5	12	5	7	10	0	8	2	40.00	2	4
```

The statistics match `seqkit stats -a`:

- Q1 and Q3 are the medians of the lower and upper halves, each including the middle value when the count is odd. Quartiles print exactly, e.g. `7.5`; `seqkit stats -T` rounds them to whole numbers.
- N50 is the length at which the longest sequences first cover half of all residues; `N50 num` is how many sequences that takes.
- GC% is G+C over all residues, including Ns and gaps. Case is ignored.
- Gaps are `-`, `.` and spaces.

For example, `Top 100: 4996` means the 100 longest sequences are all at least 4996 long.
With fewer than N sequences, this is the smallest length.

### filter

```
Usage: seqr filter [OPTIONS] [FILE]

Arguments:
  [FILE]  Input file [default: -]

Options:
  -m, --min-len <LEN>         Minimum sequence length (0 = no minimum) [default: 0]
  -x, --max-len <LEN>         Maximum sequence length (0 = no maximum) [default: 0]
  -n, --number <NUM>          Maximum number of records to output (0 = no limit) [default: 0]
  -i, --id <ID>               Sequence ID or description to keep (repeat for more)
  -f, --ids-from-file <FILE>  File of sequence IDs/descriptions to keep, one per line
  -o, --output <OUT>          Output file
  -w, --line-width <WIDTH>    FASTA sequence line width (0 = no wrapping) [default: 0]
  -h, --help                  Print help
```

An ID matches either the record's ID or its whole description, exactly.
Give several with `-i a -i b`.

## Testing

```
cargo test
```

## Author

Ken Youens-Clark <kyclark@arizona.edu>
