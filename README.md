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
  stats    Show sequence length statistics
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
  -o, --output <OUTPUT>  Output file
  -p, --part <PART>      Record part to search (FASTA records are skipped for "qual") [default: head] [possible values: head, seq, qual]
  -v, --invert-match     Invert match
  -i, --insensitive      Case-insensitive search
  -h, --help             Print help
```

The `head` part is the ID plus the description, e.g., `DF000000002.4 AluY`.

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
Usage: seqr stats [OPTIONS] [FILE]

Arguments:
  [FILE]  Input file [default: -]

Options:
  -t, --top-n <TOP_N>  Report the length reached by the N longest sequences [default: 100]
  -a, --all            Also print each sequence's ID and length (tab-separated) before the summary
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
```

With `-a`, the per-sequence lines are the only ones containing a tab, so `awk -F'\t' 'NF==2'` selects them.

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
