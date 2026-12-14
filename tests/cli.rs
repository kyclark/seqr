use anyhow::Result;
use assert_cmd::Command;
use predicates::prelude::*;
use pretty_assertions::assert_eq;
use rand::{distr::Alphanumeric, Rng};
use std::{
    fs,
    process::{self, Stdio},
};
use tempfile::NamedTempFile;

const PRG: &str = "seqr";
const DFAM: &str = "tests/inputs/dfam.fa";
const ONE: &str = "tests/inputs/one.fa";
const ONE_GZ: &str = "tests/inputs/one.fa.gz";
const LENS: &str = "tests/inputs/lens.fa";
const READS: &str = "tests/inputs/reads.fq";
const IDS: &str = "tests/inputs/ids.txt";
const EMPTY: &str = "tests/inputs/empty";
const TRUNCATED: &str = "tests/inputs/truncated.fq";
const NOT_FASTX: &str = "tests/inputs/not_fastx.txt";
const OUT_DFAM_ALU_FA: &str = "tests/outputs/dfam.alu.fa";
const OUT_DFAM_ALU_I_FA: &str = "tests/outputs/dfam.alu.insensitive.fa";

// Records in tests/inputs/lens.fa, as seqr writes them (single-line sequences)
const LENS_S1: &str = ">s1 short one\nACGTA\n";
const LENS_S2: &str = ">s2 medium, two lines\nACGTACGTACGTACGTACGTGGGGG\n";
const LENS_S3: &str = ">s3\nTTTTTTTTTT\n";
const LENS_S4: &str = ">s4 long seq\nAAAAAAAAAAAAAAAAAAAACCCCCCCCCCCCCCCCCCCC\n";
const LENS_S5: &str = ">s5 another medium\nACGTACGTACGTACGTACGTACGTA\n";

// Records in tests/inputs/reads.fq
const READ1: &str = "@read1 sample=A lane=1\nACGTACGT\n+\nIIIIIIII\n";
const READ2: &str = "@read2 sample=B\nGGGG\n+read2\n####\n";
const READ3: &str = "@read3\nACGTNNACGTAA\n+\nIIII####IIII\n";
const READ4: &str = "@read4 sample=A\nTTTTTT\n+\n!!!!!!\n";

// ==================================================
// Helpers
// ==================================================

fn gen_nonexistent_file() -> String {
    loop {
        let filename: String = rand::rng()
            .sample_iter(&Alphanumeric)
            .take(7)
            .map(char::from)
            .collect();

        if fs::metadata(&filename).is_err() {
            return filename;
        }
    }
}

fn cmd() -> Command {
    Command::cargo_bin(PRG).expect("binary exists")
}

/// Run with args, assert success and an empty STDERR, return STDOUT
fn stdout_of(args: &[&str]) -> Result<String> {
    let output = cmd().args(args).output()?;
    let stderr = String::from_utf8(output.stderr)?;
    assert!(output.status.success(), "{args:?} failed: {stderr}");
    assert_eq!(stderr, "", "unexpected STDERR for {args:?}");
    Ok(String::from_utf8(output.stdout)?)
}

/// Like `stdout_of`, but feed `input` on STDIN
fn stdout_of_stdin(args: &[&str], input: &str) -> Result<String> {
    let output = cmd().args(args).write_stdin(input).output()?;
    assert!(
        output.status.success(),
        "{args:?} failed: {}",
        String::from_utf8_lossy(&output.stderr)
    );
    Ok(String::from_utf8(output.stdout)?)
}

fn run_stdout(args: &[&str], expected_file: &str) -> Result<()> {
    let expected = fs::read_to_string(expected_file)?;
    assert_eq!(stdout_of(args)?, expected);
    Ok(())
}

fn run_stdin(input_file: &str, args: &[&str], expected_file: &str) -> Result<()> {
    let input = fs::read_to_string(input_file)?;
    let expected = fs::read_to_string(expected_file)?;
    assert_eq!(stdout_of_stdin(args, &input)?, expected);
    Ok(())
}

/// Run with `-o <tmpfile>` appended, assert nothing on STDOUT,
/// and return the contents of the output file
fn outfile_of(args: &[&str]) -> Result<String> {
    let outfile = NamedTempFile::new()?;
    let outpath = outfile.path().to_str().unwrap();
    let mut args: Vec<_> = args.iter().map(|v| v.to_string()).collect();
    args.extend(["-o".to_string(), outpath.to_string()]);

    cmd().args(args).assert().success().stdout("");
    Ok(fs::read_to_string(outpath)?)
}

fn run_outfile(args: &[&str], expected_file: &str) -> Result<()> {
    let expected = fs::read_to_string(expected_file)?;
    assert_eq!(outfile_of(args)?, expected);
    Ok(())
}

/// The single sequence in one.fa, joined onto one line
fn one_fa_record() -> Result<String> {
    let text = fs::read_to_string(ONE)?;
    let mut lines = text.lines();
    let header = lines.next().unwrap();
    let seq: String = lines.collect();
    Ok(format!("{header}\n{seq}\n"))
}

/// Run with STDOUT connected to a pipe that is closed before any reading.
/// The program must notice the broken pipe, exit 0, and print nothing.
fn assert_quiet_on_broken_pipe(args: &[&str]) -> Result<()> {
    let mut child = process::Command::new(env!("CARGO_BIN_EXE_seqr"))
        .args(args)
        .stdin(Stdio::null())
        .stdout(Stdio::piped())
        .stderr(Stdio::piped())
        .spawn()?;
    drop(child.stdout.take()); // close the read end
    let output = child.wait_with_output()?;
    let stderr = String::from_utf8(output.stderr)?;
    assert!(!stderr.contains("panicked"), "panicked: {stderr}");
    assert_eq!(stderr, "");
    assert_eq!(output.status.code(), Some(0));
    Ok(())
}

// ==================================================
// General CLI
// ==================================================

#[test]
fn dies_no_args() -> Result<()> {
    cmd()
        .assert()
        .failure()
        .stderr(predicate::str::contains("Usage"));
    Ok(())
}

#[test]
fn dies_bad_subcommand() -> Result<()> {
    cmd()
        .arg("frobnicate")
        .assert()
        .failure()
        .stderr(predicate::str::contains("unrecognized subcommand"));
    Ok(())
}

#[test]
fn debug_flag_removed() -> Result<()> {
    cmd().args(["-d", "count", ONE]).assert().failure();
    Ok(())
}

#[test]
fn prints_version() -> Result<()> {
    cmd()
        .arg("--version")
        .assert()
        .success()
        .stdout(predicate::str::starts_with("seqr "));
    Ok(())
}

#[test]
fn help_lists_all_subcommands() -> Result<()> {
    let out = stdout_of(&["--help"])?;
    for sub in ["grep", "count", "headers", "stats", "filter"] {
        assert!(out.contains(sub), "help is missing {sub}");
    }
    Ok(())
}

#[test]
fn aliases_work() -> Result<()> {
    assert_eq!(stdout_of(&["co", ONE])?, stdout_of(&["count", ONE])?);
    assert_eq!(stdout_of(&["he", ONE])?, stdout_of(&["headers", ONE])?);
    assert_eq!(stdout_of(&["st", ONE])?, stdout_of(&["stats", ONE])?);
    assert_eq!(stdout_of(&["fi", ONE])?, stdout_of(&["filter", ONE])?);
    assert_eq!(
        stdout_of(&["gr", "MIR", ONE])?,
        stdout_of(&["grep", "MIR", ONE])?
    );
    Ok(())
}

#[test]
fn not_fastx_is_rejected() -> Result<()> {
    for sub in [
        vec!["count", NOT_FASTX],
        vec!["headers", NOT_FASTX],
        vec!["stats", NOT_FASTX],
        vec!["filter", NOT_FASTX],
        vec!["grep", "x", NOT_FASTX],
    ] {
        cmd()
            .args(&sub)
            .assert()
            .failure()
            .stderr(format!("{NOT_FASTX}: not a FASTA/FASTQ file\n"));
    }
    Ok(())
}

#[test]
fn truncated_fastq_is_an_error() -> Result<()> {
    cmd()
        .args(["count", TRUNCATED])
        .assert()
        .failure()
        .stdout("")
        .stderr(
            predicate::str::contains(TRUNCATED)
                .and(predicate::str::contains("Truncate")),
        );
    Ok(())
}

#[test]
fn missing_file_error_names_file_once() -> Result<()> {
    let bad = gen_nonexistent_file();
    let output = cmd().args(["count", &bad]).output()?;
    let stderr = String::from_utf8(output.stderr)?;
    assert_eq!(stderr.matches(&bad).count(), 1, "{stderr}");
    assert!(stderr.contains("os error 2"));
    Ok(())
}

// ==================================================
// count
// ==================================================

#[test]
fn count_one() -> Result<()> {
    assert_eq!(stdout_of(&["count", ONE])?, format!("{:>10} {ONE}\n", 1));
    Ok(())
}

#[test]
fn count_dfam() -> Result<()> {
    assert_eq!(
        stdout_of(&["count", DFAM])?,
        format!("{:>10} {DFAM}\n", 1393)
    );
    Ok(())
}

#[test]
fn count_fastq() -> Result<()> {
    assert_eq!(
        stdout_of(&["count", READS])?,
        format!("{:>10} {READS}\n", 4)
    );
    Ok(())
}

#[test]
fn count_gzip() -> Result<()> {
    assert_eq!(
        stdout_of(&["count", ONE_GZ])?,
        format!("{:>10} {ONE_GZ}\n", 1)
    );
    Ok(())
}

#[test]
fn count_empty_file_is_zero() -> Result<()> {
    assert_eq!(
        stdout_of(&["count", EMPTY])?,
        format!("{:>10} {EMPTY}\n", 0)
    );
    Ok(())
}

#[test]
fn count_empty_file_does_not_stop_others() -> Result<()> {
    let expected = format!("{:>10} {EMPTY}\n{:>10} {ONE}\n{:>10} total\n", 0, 1, 1);
    assert_eq!(stdout_of(&["count", EMPTY, ONE])?, expected);
    Ok(())
}

#[test]
fn count_multiple_files_total() -> Result<()> {
    let expected = format!(
        "{:>10} {ONE}\n{:>10} {LENS}\n{:>10} {READS}\n{:>10} total\n",
        1, 5, 4, 10
    );
    assert_eq!(stdout_of(&["count", ONE, LENS, READS])?, expected);
    Ok(())
}

#[test]
fn count_total_line_has_no_colon() -> Result<()> {
    let out = stdout_of(&["count", ONE, ONE])?;
    assert_eq!(
        out.lines().last(),
        Some(format!("{:>10} total", 2).as_str())
    );
    Ok(())
}

#[test]
fn count_stdin_default() -> Result<()> {
    let input = fs::read_to_string(LENS)?;
    assert_eq!(stdout_of_stdin(&["count"], &input)?, format!("{:>10}\n", 5));
    Ok(())
}

#[test]
fn count_stdin_dash() -> Result<()> {
    let input = fs::read_to_string(READS)?;
    assert_eq!(
        stdout_of_stdin(&["count", "-"], &input)?,
        format!("{:>10}\n", 4)
    );
    Ok(())
}

#[test]
fn count_empty_stdin_is_zero() -> Result<()> {
    assert_eq!(stdout_of_stdin(&["count"], "")?, format!("{:>10}\n", 0));
    Ok(())
}

#[test]
fn count_missing_file_warns_continues_and_fails() -> Result<()> {
    let bad = gen_nonexistent_file();
    let expected = format!("{:>10} {ONE}\n{:>10} total\n", 1, 1);
    cmd()
        .args(["count", &bad, ONE])
        .assert()
        .failure()
        .code(1)
        .stdout(expected)
        .stderr(predicate::str::is_match(format!(
            "^{bad}: .*[(]os error 2[)]\n$"
        ))?);
    Ok(())
}

#[test]
fn count_bad_format_continues_and_fails() -> Result<()> {
    cmd()
        .args(["count", NOT_FASTX, ONE])
        .assert()
        .failure()
        .stdout(format!("{:>10} {ONE}\n{:>10} total\n", 1, 1));
    Ok(())
}

#[test]
fn count_truncated_file_is_not_counted() -> Result<()> {
    cmd()
        .args(["count", TRUNCATED, ONE])
        .assert()
        .failure()
        .stdout(format!("{:>10} {ONE}\n{:>10} total\n", 1, 1));
    Ok(())
}

// ==================================================
// headers
// ==================================================

#[test]
fn headers_full() -> Result<()> {
    assert_eq!(
        stdout_of(&["headers", LENS])?,
        "s1 short one\ns2 medium, two lines\ns3\ns4 long seq\ns5 another medium\n"
    );
    Ok(())
}

#[test]
fn headers_id_only() -> Result<()> {
    assert_eq!(stdout_of(&["headers", "-i", LENS])?, "s1\ns2\ns3\ns4\ns5\n");
    assert_eq!(
        stdout_of(&["headers", "--id", LENS])?,
        "s1\ns2\ns3\ns4\ns5\n"
    );
    Ok(())
}

#[test]
fn headers_desc_only() -> Result<()> {
    let expected = "short one\nmedium, two lines\n\nlong seq\nanother medium\n";
    assert_eq!(stdout_of(&["headers", "-d", LENS])?, expected);
    assert_eq!(stdout_of(&["headers", "--desc", LENS])?, expected);
    Ok(())
}

#[test]
fn headers_id_and_desc_conflict() -> Result<()> {
    cmd()
        .args(["headers", "-i", "-d", LENS])
        .assert()
        .failure()
        .stderr(predicate::str::contains("cannot be used with"));
    Ok(())
}

#[test]
fn headers_fastq() -> Result<()> {
    assert_eq!(
        stdout_of(&["headers", READS])?,
        "read1 sample=A lane=1\nread2 sample=B\nread3\nread4 sample=A\n"
    );
    Ok(())
}

#[test]
fn headers_gzip() -> Result<()> {
    assert_eq!(stdout_of(&["headers", ONE_GZ])?, "DF000000001.4 MIR\n");
    Ok(())
}

#[test]
fn headers_limit() -> Result<()> {
    assert_eq!(
        stdout_of(&["headers", "-l", "2", LENS])?,
        "s1 short one\ns2 medium, two lines\n"
    );
    assert_eq!(stdout_of(&["headers", "--limit", "1", "-i", LENS])?, "s1\n");
    Ok(())
}

#[test]
fn headers_limit_larger_than_file() -> Result<()> {
    assert_eq!(
        stdout_of(&["headers", "-l", "100", "-i", LENS])?,
        "s1\ns2\ns3\ns4\ns5\n"
    );
    Ok(())
}

#[test]
fn headers_limit_zero_rejected() -> Result<()> {
    cmd().args(["headers", "-l", "0", LENS]).assert().failure();
    Ok(())
}

#[test]
fn headers_limit_applies_per_file() -> Result<()> {
    assert_eq!(
        stdout_of(&["headers", "-l", "1", "-i", LENS, READS])?,
        format!("==> {LENS} <==\ns1\n==> {READS} <==\nread1\n")
    );
    Ok(())
}

#[test]
fn headers_dfam_line_count() -> Result<()> {
    assert_eq!(stdout_of(&["headers", DFAM])?.lines().count(), 1393);
    Ok(())
}

#[test]
fn headers_multiple_files_have_banners() -> Result<()> {
    assert_eq!(
        stdout_of(&["headers", "-i", ONE, READS])?,
        format!("==> {ONE} <==\nDF000000001.4\n==> {READS} <==\nread1\nread2\nread3\nread4\n")
    );
    Ok(())
}

#[test]
fn headers_single_file_has_no_banner() -> Result<()> {
    assert!(!stdout_of(&["headers", ONE])?.contains("==>"));
    Ok(())
}

#[test]
fn headers_empty_file_gets_banner() -> Result<()> {
    assert_eq!(
        stdout_of(&["headers", EMPTY, ONE])?,
        format!("==> {EMPTY} <==\n==> {ONE} <==\nDF000000001.4 MIR\n")
    );
    Ok(())
}

#[test]
fn headers_missing_file_no_banner_and_fails() -> Result<()> {
    let bad = gen_nonexistent_file();
    cmd()
        .args(["headers", &bad, ONE])
        .assert()
        .failure()
        .stdout(format!("==> {ONE} <==\nDF000000001.4 MIR\n"))
        .stderr(predicate::str::contains(&bad));
    Ok(())
}

#[test]
fn headers_stdin() -> Result<()> {
    let input = fs::read_to_string(READS)?;
    assert_eq!(
        stdout_of_stdin(&["headers", "-i"], &input)?,
        "read1\nread2\nread3\nread4\n"
    );
    Ok(())
}

#[test]
fn headers_broken_pipe_is_quiet() -> Result<()> {
    // Enough output to overflow the OS pipe buffer
    let mut args = vec!["headers"];
    args.extend([DFAM; 10]);
    assert_quiet_on_broken_pipe(&args)
}

// ==================================================
// stats
// ==================================================

#[test]
fn stats_lens() -> Result<()> {
    // Lengths: 5, 25, 10, 40, 25
    assert_eq!(
        stdout_of(&["stats", LENS])?,
        "Num seqs: 5\nTotal residues: 105\nSmallest: 5\nLargest: 40\nAverage: 21.0\nTop 100: 5\n"
    );
    Ok(())
}

#[test]
fn stats_top_n_values() -> Result<()> {
    // Sorted descending: 40, 25, 25, 10, 5
    for (n, len) in [(1, 40), (2, 25), (3, 25), (4, 10), (5, 5), (6, 5)] {
        let out = stdout_of(&["stats", "-t", &n.to_string(), LENS])?;
        assert_eq!(
            out.lines().last().unwrap(),
            format!("Top {n}: {len}"),
            "top {n}"
        );
    }
    Ok(())
}

#[test]
fn stats_top_n_long_flag() -> Result<()> {
    let out = stdout_of(&["stats", "--top-n", "1", LENS])?;
    assert!(out.ends_with("Top 1: 40\n"));
    Ok(())
}

#[test]
fn stats_top_n_zero_rejected() -> Result<()> {
    cmd().args(["stats", "-t", "0", LENS]).assert().failure();
    Ok(())
}

#[test]
fn stats_small_file_still_reports_top_n() -> Result<()> {
    // Fewer than 100 sequences used to leave the "Top" line out
    assert_eq!(
        stdout_of(&["stats", ONE])?,
        "Num seqs: 1\nTotal residues: 262\nSmallest: 262\nLargest: 262\nAverage: 262.0\nTop 100: 262\n"
    );
    Ok(())
}

#[test]
fn stats_dfam() -> Result<()> {
    // Checked independently with awk
    assert_eq!(
        stdout_of(&["stats", DFAM])?,
        "Num seqs: 1393\nTotal residues: 1785272\nSmallest: 34\nLargest: 16306\nAverage: 1281.6\nTop 100: 4996\n"
    );
    let out = stdout_of(&["stats", "-t", "10", DFAM])?;
    assert!(out.ends_with("Top 10: 8308\n"), "{out}");
    Ok(())
}

#[test]
fn stats_fastq() -> Result<()> {
    // Lengths: 8, 4, 12, 6
    assert_eq!(
        stdout_of(&["stats", READS])?,
        "Num seqs: 4\nTotal residues: 30\nSmallest: 4\nLargest: 12\nAverage: 7.5\nTop 100: 4\n"
    );
    Ok(())
}

#[test]
fn stats_gzip_matches_plain() -> Result<()> {
    assert_eq!(stdout_of(&["stats", ONE_GZ])?, stdout_of(&["stats", ONE])?);
    Ok(())
}

#[test]
fn stats_stdin() -> Result<()> {
    let input = fs::read_to_string(LENS)?;
    assert_eq!(
        stdout_of_stdin(&["stats"], &input)?,
        stdout_of(&["stats", LENS])?
    );
    Ok(())
}

#[test]
fn stats_empty_file_fails() -> Result<()> {
    cmd()
        .args(["stats", EMPTY])
        .assert()
        .failure()
        .stdout("")
        .stderr(format!("{EMPTY}: no sequences found\n"));
    Ok(())
}

#[test]
fn stats_missing_file_fails() -> Result<()> {
    let bad = gen_nonexistent_file();
    cmd()
        .args(["stats", &bad])
        .assert()
        .failure()
        .stdout("")
        .stderr(predicate::str::contains(&bad));
    Ok(())
}

#[test]
fn stats_truncated_file_fails_without_partial_stats() -> Result<()> {
    cmd()
        .args(["stats", TRUNCATED])
        .assert()
        .failure()
        .stdout("");
    Ok(())
}

// ==================================================
// filter
// ==================================================

#[test]
fn filter_no_options_passes_everything() -> Result<()> {
    assert_eq!(
        stdout_of(&["filter", LENS])?,
        [LENS_S1, LENS_S2, LENS_S3, LENS_S4, LENS_S5].concat()
    );
    Ok(())
}

#[test]
fn filter_fastq_roundtrip() -> Result<()> {
    // Separator lines ("+read2") and quality are kept as-is
    assert_eq!(stdout_of(&["filter", READS])?, fs::read_to_string(READS)?);
    Ok(())
}

#[test]
fn filter_min_len() -> Result<()> {
    assert_eq!(
        stdout_of(&["filter", "-m", "25", LENS])?,
        [LENS_S2, LENS_S4, LENS_S5].concat()
    );
    assert_eq!(stdout_of(&["filter", "--min-len", "26", LENS])?, LENS_S4);
    Ok(())
}

#[test]
fn filter_max_len() -> Result<()> {
    assert_eq!(
        stdout_of(&["filter", "-x", "10", LENS])?,
        [LENS_S1, LENS_S3].concat()
    );
    assert_eq!(stdout_of(&["filter", "--max-len", "9", LENS])?, LENS_S1);
    Ok(())
}

#[test]
fn filter_min_and_max_len() -> Result<()> {
    assert_eq!(
        stdout_of(&["filter", "-m", "10", "-x", "25", LENS])?,
        [LENS_S2, LENS_S3, LENS_S5].concat()
    );
    Ok(())
}

#[test]
fn filter_min_equals_max() -> Result<()> {
    assert_eq!(
        stdout_of(&["filter", "-m", "25", "-x", "25", LENS])?,
        [LENS_S2, LENS_S5].concat()
    );
    Ok(())
}

#[test]
fn filter_min_greater_than_max_dies() -> Result<()> {
    cmd()
        .args(["filter", "-m", "30", "-x", "10", LENS])
        .assert()
        .failure()
        .stdout("")
        .stderr(predicate::str::contains(
            "--min-len (30) cannot be greater than --max-len (10)",
        ));
    Ok(())
}

#[test]
fn filter_min_len_with_no_max_is_fine() -> Result<()> {
    // -x 0 means "no maximum", so -m 30 alone is not a conflict
    assert_eq!(
        stdout_of(&["filter", "-m", "30", "-x", "0", LENS])?,
        LENS_S4
    );
    Ok(())
}

#[test]
fn filter_number() -> Result<()> {
    assert_eq!(
        stdout_of(&["filter", "-n", "2", LENS])?,
        [LENS_S1, LENS_S2].concat()
    );
    assert_eq!(stdout_of(&["filter", "--number", "1", LENS])?, LENS_S1);
    Ok(())
}

#[test]
fn filter_number_zero_is_unlimited() -> Result<()> {
    assert_eq!(
        stdout_of(&["filter", "-n", "0", LENS])?
            .matches('>')
            .count(),
        5
    );
    Ok(())
}

#[test]
fn filter_number_counts_only_kept_records() -> Result<()> {
    assert_eq!(
        stdout_of(&["filter", "-m", "25", "-n", "2", LENS])?,
        [LENS_S2, LENS_S4].concat()
    );
    Ok(())
}

#[test]
fn filter_number_dfam() -> Result<()> {
    assert_eq!(
        stdout_of(&["filter", "-n", "7", DFAM])?
            .matches('>')
            .count(),
        7
    );
    Ok(())
}

#[test]
fn filter_length_dfam() -> Result<()> {
    // Checked independently with awk: 311 sequences in [300, 500]
    let out = stdout_of(&["filter", "-m", "300", "-x", "500", DFAM])?;
    assert_eq!(out.matches('>').count(), 311);
    Ok(())
}

#[test]
fn filter_by_id() -> Result<()> {
    assert_eq!(stdout_of(&["filter", "-i", "s3", LENS])?, LENS_S3);
    assert_eq!(stdout_of(&["filter", "--id", "s4", LENS])?, LENS_S4);
    Ok(())
}

#[test]
fn filter_by_id_before_file_does_not_eat_file() -> Result<()> {
    // `-i ID FILE` used to treat FILE as a second ID and read STDIN
    cmd()
        .args(["filter", "-i", "DF000000001.4", ONE])
        .write_stdin("")
        .assert()
        .success()
        .stdout(one_fa_record()?);
    Ok(())
}

#[test]
fn filter_by_repeated_ids() -> Result<()> {
    assert_eq!(
        stdout_of(&["filter", "-i", "s1", "-i", "s5", LENS])?,
        [LENS_S1, LENS_S5].concat()
    );
    Ok(())
}

#[test]
fn filter_by_description() -> Result<()> {
    // Descriptions used to keep their leading space and never match
    assert_eq!(stdout_of(&["filter", "-i", "long seq", LENS])?, LENS_S4);
    assert_eq!(stdout_of(&["filter", "-i", "MIR", ONE])?, one_fa_record()?);
    Ok(())
}

#[test]
fn filter_description_with_comma() -> Result<()> {
    assert_eq!(
        stdout_of(&["filter", "-i", "medium, two lines", LENS])?,
        LENS_S2
    );
    Ok(())
}

#[test]
fn filter_by_id_must_match_exactly() -> Result<()> {
    assert_eq!(stdout_of(&["filter", "-i", "s", LENS])?, "");
    assert_eq!(stdout_of(&["filter", "-i", "long", LENS])?, "");
    assert_eq!(stdout_of(&["filter", "-i", "S1", LENS])?, "");
    Ok(())
}

#[test]
fn filter_by_unknown_id_outputs_nothing() -> Result<()> {
    assert_eq!(stdout_of(&["filter", "-i", "nope", LENS])?, "");
    Ok(())
}

#[test]
fn filter_ids_and_length_combine() -> Result<()> {
    // s1 (5) and s5 (25) requested, only s5 passes -m 10
    assert_eq!(
        stdout_of(&["filter", "-i", "s1", "-i", "s5", "-m", "10", LENS])?,
        LENS_S5
    );
    Ok(())
}

#[test]
fn filter_ids_from_file() -> Result<()> {
    // ids.txt has "s1", a blank line, "  s3  ", and "another medium" (s5)
    assert_eq!(
        stdout_of(&["filter", "-f", IDS, LENS])?,
        [LENS_S1, LENS_S3, LENS_S5].concat()
    );
    assert_eq!(
        stdout_of(&["filter", "--ids-from-file", IDS, LENS])?,
        [LENS_S1, LENS_S3, LENS_S5].concat()
    );
    Ok(())
}

#[test]
fn filter_ids_from_empty_file_passes_everything() -> Result<()> {
    assert_eq!(
        stdout_of(&["filter", "-f", EMPTY, LENS])?
            .matches('>')
            .count(),
        5
    );
    Ok(())
}

#[test]
fn filter_ids_and_ids_file_conflict() -> Result<()> {
    cmd()
        .args(["filter", "-i", "s1", "-f", IDS, LENS])
        .assert()
        .failure()
        .stderr(predicate::str::contains("cannot be used with"));
    Ok(())
}

#[test]
fn filter_ids_from_missing_file_dies() -> Result<()> {
    let bad = gen_nonexistent_file();
    cmd()
        .args(["filter", "-f", &bad, LENS])
        .assert()
        .failure()
        .stdout("")
        .stderr(predicate::str::contains(&bad));
    Ok(())
}

#[test]
fn filter_fastq_by_length_and_id() -> Result<()> {
    assert_eq!(
        stdout_of(&["filter", "-m", "8", READS])?,
        [READ1, READ3].concat()
    );
    assert_eq!(
        stdout_of(&["filter", "-x", "6", READS])?,
        [READ2, READ4].concat()
    );
    assert_eq!(stdout_of(&["filter", "-i", "read2", READS])?, READ2);
    assert_eq!(
        stdout_of(&["filter", "-i", "sample=A lane=1", READS])?,
        READ1
    );
    Ok(())
}

#[test]
fn filter_gzip() -> Result<()> {
    assert_eq!(stdout_of(&["filter", ONE_GZ])?, one_fa_record()?);
    Ok(())
}

#[test]
fn filter_stdin() -> Result<()> {
    let input = fs::read_to_string(LENS)?;
    assert_eq!(stdout_of_stdin(&["filter", "-x", "5"], &input)?, LENS_S1);
    assert_eq!(
        stdout_of_stdin(&["filter", "-x", "5", "-"], &input)?,
        LENS_S1
    );
    Ok(())
}

#[test]
fn filter_empty_input() -> Result<()> {
    assert_eq!(stdout_of(&["filter", EMPTY])?, "");
    Ok(())
}

#[test]
fn filter_outfile() -> Result<()> {
    assert_eq!(
        outfile_of(&["filter", "-m", "25", LENS])?,
        [LENS_S2, LENS_S4, LENS_S5].concat()
    );
    Ok(())
}

#[test]
fn filter_outfile_large() -> Result<()> {
    // Exercises buffered file output past the buffer size
    assert_eq!(
        outfile_of(&["filter", DFAM])?,
        stdout_of(&["filter", DFAM])?
    );
    Ok(())
}

#[test]
fn filter_bad_outfile_dies() -> Result<()> {
    cmd()
        .args(["filter", "-o", "/nonexistent/dir/out.fa", LENS])
        .assert()
        .failure()
        .stderr(predicate::str::contains("/nonexistent/dir/out.fa"));
    Ok(())
}

#[test]
fn filter_missing_input_fails() -> Result<()> {
    let bad = gen_nonexistent_file();
    cmd()
        .args(["filter", &bad])
        .assert()
        .failure()
        .stdout("")
        .stderr(predicate::str::contains(&bad));
    Ok(())
}

#[test]
fn filter_broken_pipe_is_quiet() -> Result<()> {
    assert_quiet_on_broken_pipe(&["filter", DFAM])
}

// ==================================================
// grep
// ==================================================

#[test]
fn grep_dies_bad_pattern() -> Result<()> {
    cmd()
        .args(["grep", "*foo"])
        .assert()
        .failure()
        .stderr(predicate::str::contains(r#"Invalid pattern "*foo""#));
    Ok(())
}

#[test]
fn grep_dies_no_pattern() -> Result<()> {
    cmd().arg("grep").assert().failure();
    Ok(())
}

#[test]
fn grep_warns_bad_file() -> Result<()> {
    let bad = gen_nonexistent_file();
    let expected = format!("{bad}: .* [(]os error 2[)]");
    cmd()
        .args(["grep", "foo", &bad, DFAM])
        .assert()
        .failure()
        .stderr(predicate::str::is_match(expected)?);
    Ok(())
}

#[test]
fn grep_bad_file_still_searches_others() -> Result<()> {
    let bad = gen_nonexistent_file();
    cmd()
        .args(["grep", "Alu", &bad, DFAM])
        .assert()
        .failure()
        .stdout(fs::read_to_string(OUT_DFAM_ALU_FA)?);
    Ok(())
}

#[test]
fn grep_alu_stdout() -> Result<()> {
    run_stdout(&["grep", "Alu", DFAM], OUT_DFAM_ALU_FA)
}

#[test]
fn grep_alu_insensitive_stdout() -> Result<()> {
    run_stdout(&["grep", "-i", "alu", DFAM], OUT_DFAM_ALU_I_FA)
}

#[test]
fn grep_alu_insensitive_long_flag() -> Result<()> {
    run_stdout(&["grep", "--insensitive", "alu", DFAM], OUT_DFAM_ALU_I_FA)
}

#[test]
fn grep_case_sensitive_by_default() -> Result<()> {
    assert_eq!(stdout_of(&["grep", "alu", DFAM])?.matches('>').count(), 1);
    Ok(())
}

#[test]
fn grep_alu_stdin() -> Result<()> {
    run_stdin(DFAM, &["grep", "Alu"], OUT_DFAM_ALU_FA)
}

#[test]
fn grep_alu_outfile() -> Result<()> {
    run_outfile(&["grep", "Alu", DFAM], OUT_DFAM_ALU_FA)
}

#[test]
fn grep_explicit_head_part() -> Result<()> {
    run_stdout(&["grep", "-p", "head", "Alu", DFAM], OUT_DFAM_ALU_FA)
}

#[test]
fn grep_invert() -> Result<()> {
    let out = stdout_of(&["grep", "-v", "Alu", DFAM])?;
    assert_eq!(out.matches('>').count(), 1393 - 42);
    assert!(!out.contains("Alu"));
    Ok(())
}

#[test]
fn grep_invert_long_flag() -> Result<()> {
    assert_eq!(
        stdout_of(&["grep", "--invert-match", "s[12]", LENS])?,
        [LENS_S3, LENS_S4, LENS_S5].concat()
    );
    Ok(())
}

#[test]
fn grep_match_plus_invert_is_everything() -> Result<()> {
    let yes = stdout_of(&["grep", "medium", LENS])?;
    let no = stdout_of(&["grep", "-v", "medium", LENS])?;
    assert_eq!(yes.matches('>').count() + no.matches('>').count(), 5);
    Ok(())
}

#[test]
fn grep_head_includes_description() -> Result<()> {
    assert_eq!(stdout_of(&["grep", "long seq", LENS])?, LENS_S4);
    assert_eq!(stdout_of(&["grep", "^s4 long", LENS])?, LENS_S4);
    Ok(())
}

#[test]
fn grep_head_anchor() -> Result<()> {
    assert_eq!(stdout_of(&["grep", "^s3$", LENS])?, LENS_S3);
    Ok(())
}

#[test]
fn grep_head_does_not_search_sequence() -> Result<()> {
    assert_eq!(stdout_of(&["grep", "CCCCCC", LENS])?, "");
    Ok(())
}

#[test]
fn grep_seq() -> Result<()> {
    assert_eq!(stdout_of(&["grep", "-p", "seq", "CCCCCC", LENS])?, LENS_S4);
    assert_eq!(
        stdout_of(&["grep", "--part", "seq", "^T+$", LENS])?,
        LENS_S3
    );
    Ok(())
}

#[test]
fn grep_seq_spans_line_breaks() -> Result<()> {
    // s2 is wrapped as ...ACGT / GGGGG; the match crosses the line break
    assert_eq!(
        stdout_of(&["grep", "-p", "seq", "ACGTGGGGG", LENS])?,
        LENS_S2
    );
    Ok(())
}

#[test]
fn grep_seq_insensitive() -> Result<()> {
    assert_eq!(stdout_of(&["grep", "-p", "seq", "cccccc", LENS])?, "");
    assert_eq!(
        stdout_of(&["grep", "-i", "-p", "seq", "cccccc", LENS])?,
        LENS_S4
    );
    Ok(())
}

#[test]
fn grep_seq_fastq() -> Result<()> {
    assert_eq!(stdout_of(&["grep", "-p", "seq", "NN", READS])?, READ3);
    Ok(())
}

#[test]
fn grep_qual() -> Result<()> {
    assert_eq!(
        stdout_of(&["grep", "-p", "qual", "#", READS])?,
        [READ2, READ3].concat()
    );
    assert_eq!(stdout_of(&["grep", "-p", "qual", "^!+$", READS])?, READ4);
    Ok(())
}

#[test]
fn grep_qual_invert() -> Result<()> {
    assert_eq!(
        stdout_of(&["grep", "-v", "-p", "qual", "#", READS])?,
        [READ1, READ4].concat()
    );
    Ok(())
}

#[test]
fn grep_qual_skips_fasta() -> Result<()> {
    // FASTA has no quality, so it should match neither way
    assert_eq!(stdout_of(&["grep", "-p", "qual", ".", LENS])?, "");
    assert_eq!(stdout_of(&["grep", "-p", "qual", "-v", ".", LENS])?, "");
    assert_eq!(
        stdout_of(&["grep", "-p", "qual", "-v", "#", LENS, READS])?,
        [READ1, READ4].concat()
    );
    Ok(())
}

#[test]
fn grep_bad_part_dies() -> Result<()> {
    cmd()
        .args(["grep", "-p", "sequence", "x", LENS])
        .assert()
        .failure()
        .stderr(predicate::str::contains("possible values: head, seq, qual"));
    Ok(())
}

#[test]
fn grep_fastq_head() -> Result<()> {
    assert_eq!(
        stdout_of(&["grep", "sample=A", READS])?,
        [READ1, READ4].concat()
    );
    Ok(())
}

#[test]
fn grep_fastq_preserves_separator() -> Result<()> {
    assert_eq!(stdout_of(&["grep", "read2", READS])?, READ2);
    Ok(())
}

#[test]
fn grep_multiple_files() -> Result<()> {
    assert_eq!(
        stdout_of(&["grep", "^(s1|read4) ", LENS, READS])?,
        [LENS_S1, READ4].concat()
    );
    Ok(())
}

#[test]
fn grep_gzip() -> Result<()> {
    assert_eq!(stdout_of(&["grep", "MIR", ONE_GZ])?, one_fa_record()?);
    Ok(())
}

#[test]
fn grep_empty_input() -> Result<()> {
    assert_eq!(stdout_of(&["grep", ".", EMPTY])?, "");
    assert_eq!(stdout_of_stdin(&["grep", "."], "")?, "");
    Ok(())
}

#[test]
fn grep_empty_file_does_not_stop_others() -> Result<()> {
    assert_eq!(stdout_of(&["grep", "MIR", EMPTY, ONE])?, one_fa_record()?);
    Ok(())
}

#[test]
fn grep_no_matches_succeeds() -> Result<()> {
    assert_eq!(stdout_of(&["grep", "zzzzzz", LENS])?, "");
    Ok(())
}

#[test]
fn grep_outfile_large() -> Result<()> {
    assert_eq!(
        outfile_of(&["grep", ".", DFAM])?,
        stdout_of(&["grep", ".", DFAM])?
    );
    Ok(())
}

#[test]
fn grep_bad_outfile_dies() -> Result<()> {
    cmd()
        .args(["grep", "-o", "/nonexistent/dir/out.fa", "x", LENS])
        .assert()
        .failure()
        .stderr(predicate::str::contains("/nonexistent/dir/out.fa"));
    Ok(())
}

#[test]
fn grep_broken_pipe_is_quiet() -> Result<()> {
    assert_quiet_on_broken_pipe(&["grep", ".", DFAM])
}

#[test]
fn grep_output_matches_filter_output() -> Result<()> {
    // Both commands share one record writer
    assert_eq!(
        stdout_of(&["grep", ".", LENS])?,
        stdout_of(&["filter", LENS])?
    );
    assert_eq!(
        stdout_of(&["grep", ".", READS])?,
        stdout_of(&["filter", READS])?
    );
    Ok(())
}

#[test]
fn filter_ids_long_flag_still_works() -> Result<()> {
    // `--ids` was the original long name; kept as an alias
    assert_eq!(stdout_of(&["filter", "--ids", "s3", LENS])?, LENS_S3);
    Ok(())
}

#[test]
fn stats_total_residues_dfam() -> Result<()> {
    // Matches `esl-seqstat`: Total # residues: 1785272
    let out = stdout_of(&["stats", DFAM])?;
    assert!(out.contains("\nTotal residues: 1785272\n"), "{out}");
    Ok(())
}

#[test]
fn stats_all_lens() -> Result<()> {
    let summary = stdout_of(&["stats", LENS])?;
    let expected = format!("s1\t5\ns2\t25\ns3\t10\ns4\t40\ns5\t25\n{summary}");
    assert_eq!(stdout_of(&["stats", "-a", LENS])?, expected);
    assert_eq!(stdout_of(&["stats", "--all", LENS])?, expected);
    Ok(())
}

#[test]
fn stats_all_fastq() -> Result<()> {
    let out = stdout_of(&["stats", "-a", READS])?;
    assert!(
        out.starts_with("read1\t8\nread2\t4\nread3\t12\nread4\t6\nNum seqs: 4\n"),
        "{out}"
    );
    Ok(())
}

#[test]
fn stats_all_with_top_n() -> Result<()> {
    let out = stdout_of(&["stats", "-a", "-t", "1", LENS])?;
    assert!(out.starts_with("s1\t5\n"));
    assert!(out.ends_with("Top 1: 40\n"));
    Ok(())
}

#[test]
fn stats_all_dfam_lengths() -> Result<()> {
    // One tab-separated line per sequence; the lengths sum to the total
    let out = stdout_of(&["stats", "-a", DFAM])?;
    let per_seq: Vec<&str> = out.lines().filter(|l| l.contains('\t')).collect();
    assert_eq!(per_seq.len(), 1393);
    assert_eq!(per_seq[0], "DF000000001.4\t262");
    assert_eq!(per_seq[1], "DF000000002.4\t311");
    let total: usize = per_seq
        .iter()
        .map(|l| l.split('\t').nth(1).unwrap().parse::<usize>().unwrap())
        .sum();
    assert_eq!(total, 1785272);
    Ok(())
}

#[test]
fn stats_all_stdin() -> Result<()> {
    let input = fs::read_to_string(LENS)?;
    assert_eq!(
        stdout_of_stdin(&["stats", "-a"], &input)?,
        stdout_of(&["stats", "-a", LENS])?
    );
    Ok(())
}

#[test]
fn stats_all_empty_file_fails() -> Result<()> {
    cmd()
        .args(["stats", "-a", EMPTY])
        .assert()
        .failure()
        .stdout("")
        .stderr(format!("{EMPTY}: no sequences found\n"));
    Ok(())
}

#[test]
fn stats_all_truncated_shows_no_summary() -> Result<()> {
    // The complete record before the truncation is listed, but no summary
    cmd()
        .args(["stats", "-a", TRUNCATED])
        .assert()
        .failure()
        .stdout("r1\t4\n");
    Ok(())
}

#[test]
fn stats_all_broken_pipe_is_quiet() -> Result<()> {
    let big = NamedTempFile::new()?;
    let dfam = fs::read(DFAM)?;
    let mut data = Vec::new();
    for _ in 0..10 {
        data.extend_from_slice(&dfam);
    }
    fs::write(big.path(), data)?;
    assert_quiet_on_broken_pipe(&["stats", "-a", big.path().to_str().unwrap()])
}
