# TODO: seqkit features to consider

This is the backlog of seqkit features that seqr could copy, with an estimate of effort for each.
Every entry was checked against seqkit v2.14.0 (Homebrew) by reading its `--help` output and running it on seqr's test files.

- **Test data:** `tests/inputs/dfam.fa` (1393 sequences), `lens.fa`, `reads.fq`, `one.fa.gz`, plus the small fixtures added in v0.4.0.
- **Where seqr already matches seqkit byte for byte:** `seqkit grep -w0 -n -r -p PAT` = `seqr grep PAT`; `seqkit seq -w0 -m A -M B` = `seqr filter -m A -x B`; `seqkit grep -w0 -f IDS` = `seqr filter -f IDS` (by ID); `seqkit fx2tab -n -i -l` = the per-sequence lines of `seqr stats -a`.
- **Speed:** on a 176 MB FASTA that was already in the OS cache, seqr was as fast or faster: header regex grep took 0.07 s vs 0.19 s, sequence grep 0.13 s vs 0.24 s.

## Done in v0.4.0

Each of these matches seqkit's output on the test files and `dfam.fa`.

| Feature | seqkit equivalent | What seqr does |
| --- | --- | --- |
| More stats: Q1/Q2/Q3, N50, N50 num, GC%, Ns, gaps | `stats -a` | Shown by default. Quartiles include the median in each half and print exactly (7.5), where seqkit `-T` rounds to the nearest even number. GC% is G+C over all residues, ignoring case |
| Several files, tabular output | `stats -T` | `stats` takes several files, with a `==> FILE <==` line before each. `-T` prints a header line and one row per file, plus a `top_N` column. `-T` can't be combined with `-a` |
| FASTA line width | global `-w` (default 60) | `-w N` on `grep` and `filter`, default 0 (no wrapping) |
| Search the reverse strand | `grep -s` (both strands by default) | `grep -b`. A regex is applied to the reverse-complemented sequence, so `^AAAC` matches `TTTGTTT` |
| IUPAC patterns | `grep -s -d` | `grep -d`. Codes expand only in the pattern, so `TNT` doesn't match a literal `TNT` in the sequence |

Speed on the 176 MB FASTA: `stats` 0.14 s (seqkit `stats -a` 0.31 s); `grep -b` 0.40 s (seqkit 0.55 s); `grep -d -b` 0.96 s (seqkit 4.0 s).

## Easy candidates

These fit seqr's existing design of reading each record, maybe transforming it, and writing it out.
Each is about an hour of work, and seqkit's output can serve as the expected result in tests.

| seqkit command | What it does | Notes for seqr |
| --- | --- | --- |
| `fx2tab` | One tab-separated row per record. `-l` length, `-g` GC%, `-s` MD5 of the sequence, `-B`/`-C` base content or count, `-q` average quality, `-H` header line, `-n`/`-i` name or ID only | Builds on `stats -a`. Its GC% is (G+C)/(G+C+A+T), unlike `stats` |
| `fq2fa` | FASTQ to FASTA | Write each record without its quality lines |
| `seq -r -p` | Reverse, complement, or both | `complement()` in `src/lib.rs` already handles IUPAC codes |
| `seq -u -l -g`, `--dna2rna`, `--rna2dna` | Upper/lower case, remove gaps (`-G` sets the gap characters), T to U and back | Changes to the sequence before it is written |
| `seq -n -i -s -q` | Print only names, IDs, sequences or qualities | `headers` already covers names and IDs |
| `seq -Q -R` | Keep reads with average quality at least / below a value | Phred+33. A natural fit for `filter` |
| `rmdup` | Remove duplicates: by ID by default, `-n` by full name, `-s` by sequence. `-D` saves counts, `-d` saves the duplicates | A set of IDs or sequence hashes already seen |
| `head -n` / `head -l` | First N records (default 10), or leading records whose total length is at least L | `filter -n` already does `-n` |
| `range -r` | Records by position, e.g. `1:12` or `-12:-1` | Negative positions need a ring buffer holding the last N records |
| `grep -C`, `grep -f`, `grep -R` | Count only, a file of patterns, search only part of each sequence (`1:12`, `-12:-1`) | Small additions to `seqr grep` |
| `duplicate -n` | Repeat every record N times | A loop around the record writer |
| `sliding -W -s` | Sliding windows, with `-g` (greedy) and `-C` (circular) | Writes new records named `ID_sliding:start-end` |
| `restart -i` | Rotate a circular sequence to a new start | A string rotation |
| `replace -p -r` | Regex search-and-replace on names (`-s` on sequences), with `$1` captures, `{nr}` counters and a key-value file (`-k`) | `regex::replace_all` does the core of it |

## Moderate candidates

Most of these first need an owned record type.
kseq's `Fastx` borrows the reader's buffer, so seqr can't keep records in memory.
A small owned struct, about 20 lines, unlocks this group; each item after that is about half a day.

| seqkit command | What it does | Notes for seqr |
| --- | --- | --- |
| `sample -n` / `-p` | Random sample by count or by proportion | seqkit uses a fixed default seed (`-s`), so results repeat; `-r` makes them random. Proportion sampling streams; sampling a count needs reservoir sampling or two passes (`-2`) |
| `shuffle` | Random order | Fixed default seed (23) |
| `sort` | Sort by ID, full name (`-n`), sequence (`-s`) or length (`-l`), with `-N` natural order and `-r` reverse | Loads every record |
| `common` | Records found in every input file, by ID, name or sequence | One set per file, then intersect |
| `concat` | Join sequences that share an ID across files; `-f` keeps every ID, like an outer join | Group records by ID |
| `rename` | Make duplicate IDs unique by adding `_2`, `_3`, … | A map counting each ID |
| `split` / `split2` | Split into N parts (`-p`) or files of N records (`-s`), or by ID or region | The work is mainly naming the output files |
| `subseq -r` | Subsequence by position, e.g. `1:12`, `-12:-1` | Easy for positions; `--bed` and `--gtf` add file parsing |
| `locate` | Every match position, with `--bed`/`--gtf` output and IUPAC (`-d`) | `regex::find_iter` on both strands; `grep -b`/`-d` already have the pieces |
| `translate` | DNA to protein | The standard codon table is easy; other tables (`-T`), six frames (`-f 6`) and ambiguous codons take more |
| `fa2fq` | Get FASTQ records whose sequences appear in a FASTA file | Not a format converter. A lookup between two files |
| `head-genome` | Records belonging to the first genome, judged by a shared name prefix | Narrow use |

## Not worth doing now

These either need different machinery from seqr's streaming design or serve narrow uses.

| seqkit command | Why skip it |
| --- | --- |
| `sum` | Its digest (`seqkit.v0.1_DLS_k0_<md5>`) is seqkit's own format. Matching it means copying seqkit's algorithm; a plain MD5 per sequence belongs in `fx2tab` instead |
| `faidx` | Needs an index file and random access. kseq can't seek, and gzipped input would need bgzip |
| `grep -m`, `locate -m` | Mismatch search is a different algorithm, and slow unless done carefully. seqkit itself warns about it for large genomes |
| `fish`, `amplicon` | Local alignment and primer matching |
| `mutate`, `sana`, `pair`, `convert` | Narrow uses: editing sequences, repairing broken FASTQ, pairing reads, converting quality encodings |
| `watch`, `bam`, `scat`, `merge-slides` | Live histograms, BAM files, streaming from watched directories, and a companion to `sliding` |

## Differences between seqr and seqkit

Each row is either something to document or a decision to make before copying the seqkit feature.

| Area | seqkit | seqr |
| --- | --- | --- |
| What `grep` matches by default | The exact ID. `-r` makes the pattern a regex; `-n` matches the full name. `grep -r -p Alu dfam.fa` finds 0 records | A regex on the full header (ID plus description). `seqr grep Alu` finds 42 records, the same as `seqkit grep -n -r -p Alu` |
| Sequence search strands | `grep -s` searches both strands unless `-P` is given | Forward strand only unless `-b` is given |
| FASTA output line width | Wraps at 60 by default (`-w 0` turns wrapping off) | No wrapping unless `-w` is given |
| FASTQ output | `-w` wraps FASTQ sequence and quality lines too, despite its help text, and rewrites a `+read2` separator as `+` | FASTQ is never wrapped, and the separator line is kept as it was |
| Quartiles in table output | `stats -T` rounds .5 values to the nearest even number (7.5 becomes 8) | Prints them exactly in every mode |
| Searching quality strings | Not available | `grep -p qual` |
| Missing input file | `stats` printed the error and exited 255 without processing the other, good file | Reports the error, still processes the other files, then exits 1 |
| Empty input | `stats` prints a row of zeros | `stats` reports "no sequences found", skips that file and exits 1 |
| Compressed output | `-o out.gz` compresses based on the file suffix; reads and writes gzip, xz, zstd and bzip2 | Reads gzip only (through kseq) and writes plain text |
| Threads | `-j` (default 4) | Single-threaded. Still as fast or faster in the timings above |
