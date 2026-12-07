use std::io::{self, BufRead, BufWriter, Write};
use std::path::{Path, PathBuf};

use clap::Parser;
use rayon::prelude::*;

use strict_lps::cloud_storage_reading::is_cloud_storage_url;
use strict_lps::output_writing::OutputDestination;
use strict_lps::record_processing::{compute_output_rows_for_record, format_header_line};
use strict_lps::sequence_input::{describe_longest_repeat_in_sequence, parse_nucleotide_sequence};
use strict_lps::vcf_reading::{open_vcf_for_reading, parse_sample_names_from_header_line, parse_trgt_vcf_record};

/// Records are read and processed in batches of at most this many records, to bound memory.
const MAXIMUM_NUMBER_OF_RECORDS_PER_BATCH: usize = 1000;

/// A batch also ends once its record lines add up to this many bytes, to bound memory when records are large.
const MAXIMUM_NUMBER_OF_INPUT_BYTES_PER_BATCH: usize = 64 * 1024 * 1024;

const WRITE_BUFFER_SIZE_IN_BYTES: usize = 1 << 20;

/// Computes the strict longest pure segment (LPS) of each motif in each allele of a TRGT VCF: the largest number of
/// consecutive exact copies of the motif, starting at any position. Writes a table to stdout or to the --output file,
/// with a row for each motif in INFO/MOTIFS, then a row for each repeat unit found in the bases that no copy of those
/// motifs covers. Given a nucleotide sequence instead of a VCF, prints the repeat whose strict run covers the most
/// bases.
#[derive(Parser)]
#[command(name = "strict-lps", version)]
struct CommandLineArguments {
    /// Number of threads
    #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u32).range(1..))]
    threads: u32,

    /// Only look for motifs listed in the MOTIFS field of the VCF's INFO column. Don't search for runs of other novel
    /// motifs within the allele sequences.
    #[arg(long)]
    only_known_motifs: bool,

    /// Write the output to this file instead of stdout. A path ending in .gz gets gzip-compressed output
    #[arg(long)]
    output: Option<PathBuf>,

    /// The path of a TRGT VCF (plain text, gzip or bgzip), or a nucleotide sequence consisting of A's, C's, G's and
    /// T's (lowercase or uppercase). The path can be local, gs://, or s3://.
    trgt_vcf_or_sequence: String,
}

fn main() {
    let command_line_arguments = CommandLineArguments::parse();
    if let Err(error_message) = run(&command_line_arguments) {
        eprintln!("strict-lps: {}", error_message);
        std::process::exit(1);
    }
}

/// Writes bytes to the output. Exits quietly if the reader of stdout closed it early (e.g. `| head`).
fn write_output(output_writer: &mut impl Write, bytes: &[u8]) -> Result<(), String> {
    match output_writer.write_all(bytes) {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == io::ErrorKind::BrokenPipe => std::process::exit(0),
        Err(error) => Err(format!("could not write the output: {}", error)),
    }
}

/// Writes what is left in the buffer and finishes the output (for a gzip file, its last block). A reader of stdout
/// that closed it early is not an error.
fn finish_output(output_writer: BufWriter<OutputDestination>) -> Result<(), String> {
    match output_writer.into_inner().map_err(|error| error.into_error()).and_then(OutputDestination::finish) {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == io::ErrorKind::BrokenPipe => Ok(()),
        Err(error) => Err(format!("could not write the output: {}", error)),
    }
}

/// Computes the output rows of a batch of record lines on the thread pool, then writes them in record order.
fn compute_and_write_output_rows_for_batch(
    thread_pool: &rayon::ThreadPool,
    batch_of_numbered_record_lines: &[(usize, String)],
    number_of_samples: usize,
    only_known_motifs: bool,
    output_writer: &mut impl Write,
) -> Result<(), String> {
    let output_rows_by_record: Vec<Result<String, String>> = thread_pool.install(|| {
        batch_of_numbered_record_lines
            .par_iter()
            .map(|(line_number, line)| {
                parse_trgt_vcf_record(line, number_of_samples)
                    .map(|record| compute_output_rows_for_record(&record, only_known_motifs))
                    .map_err(|error_message| format!("line {}: {}", line_number, error_message))
            })
            .collect()
    });
    for output_rows in output_rows_by_record {
        write_output(output_writer, output_rows?.as_bytes())?;
    }
    Ok(())
}

fn run(command_line_arguments: &CommandLineArguments) -> Result<(), String> {
    let vcf_path_or_sequence = &command_line_arguments.trgt_vcf_or_sequence;
    let output_path = command_line_arguments.output.as_deref();
    // A gs:// or s3:// URL, or any existing path that isn't a directory, is read as a VCF. Paths include named pipes
    // such as <(...) and /dev/stdin.
    if is_cloud_storage_url(vcf_path_or_sequence)
        || std::fs::metadata(vcf_path_or_sequence).is_ok_and(|metadata| !metadata.is_dir())
    {
        return process_vcf(
            vcf_path_or_sequence,
            command_line_arguments.threads,
            command_line_arguments.only_known_motifs,
            output_path,
        );
    }
    let Some(sequence) = parse_nucleotide_sequence(vcf_path_or_sequence) else {
        return Err(describe_argument_that_is_neither_a_file_nor_a_sequence(vcf_path_or_sequence));
    };
    if command_line_arguments.only_known_motifs {
        return Err("--only-known-motifs can't be used with a sequence, which has no catalog motifs".to_string());
    }
    let mut output_writer = BufWriter::new(OutputDestination::open(output_path)?);
    write_output(&mut output_writer, format!("{}\n", describe_longest_repeat_in_sequence(&sequence)).as_bytes())?;
    finish_output(output_writer)
}

/// Returns the error message for an argument that is neither an existing file nor a nucleotide sequence, naming the
/// first character that isn't A, C, G or T.
fn describe_argument_that_is_neither_a_file_nor_a_sequence(argument: &str) -> String {
    const MAXIMUM_NUMBER_OF_CHARACTERS_TO_SHOW: usize = 50;
    let mut argument_to_show: String = argument.chars().take(MAXIMUM_NUMBER_OF_CHARACTERS_TO_SHOW).collect();
    if argument.chars().count() > MAXIMUM_NUMBER_OF_CHARACTERS_TO_SHOW {
        argument_to_show.push_str("...");
    }
    let mut error_message =
        format!("'{}' is neither an existing file nor a sequence of A, C, G and T", argument_to_show);
    if let Some(character) = argument.chars().find(|character| !"ACGTacgt".contains(*character)) {
        error_message.push_str(&format!(" (it contains '{}')", character));
    }
    error_message
}

/// Reads a TRGT VCF and writes the output table. If an output file was given and an error stops the run after the
/// file was created, the file is deleted, so that no partial table is left behind, unless the output path was a
/// device, a named pipe or a symlink before the run.
fn process_vcf(
    vcf_path_or_url: &str,
    threads: u32,
    only_known_motifs: bool,
    output_path: Option<&Path>,
) -> Result<(), String> {
    let thread_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads as usize)
        .build()
        .map_err(|error| format!("could not start {} threads: {}", threads, error))?;
    // Creating the output file truncates it, so an output path that names the input VCF would destroy the input
    if let Some(output_path) = output_path {
        let canonical_output_path = std::fs::canonicalize(output_path).ok();
        if canonical_output_path.is_some() && canonical_output_path == std::fs::canonicalize(vcf_path_or_url).ok() {
            return Err(format!("--output {} is the input VCF", output_path.display()));
        }
    }
    // The VCF is opened before the output file is created, so that a VCF that can't be read leaves an existing
    // output file untouched
    let vcf_reader = open_vcf_for_reading(vcf_path_or_url)?;
    // Only a regular file, or one this run creates, may be deleted on failure. Deleting a device such as /dev/null, a
    // named pipe or a symlink would remove something the run didn't make.
    let output_path_to_delete_on_failure =
        output_path.filter(|output_path| match std::fs::symlink_metadata(output_path) {
            Ok(metadata) => metadata.is_file(),
            Err(error) => error.kind() == io::ErrorKind::NotFound,
        });
    let output_writer = BufWriter::with_capacity(WRITE_BUFFER_SIZE_IN_BYTES, OutputDestination::open(output_path)?);
    let result = write_output_table(vcf_reader, vcf_path_or_url, &thread_pool, only_known_motifs, output_writer);
    if result.is_err() {
        if let Some(output_path) = output_path_to_delete_on_failure {
            // The run already failed, so a failure to delete the partial file adds nothing to report
            let _ = std::fs::remove_file(output_path);
        }
    }
    result
}

/// Reads the VCF's lines, computes the output rows in batches on the thread pool, and writes them in record order.
fn write_output_table(
    vcf_reader: Box<dyn BufRead>,
    vcf_path_or_url: &str,
    thread_pool: &rayon::ThreadPool,
    only_known_motifs: bool,
    mut output_writer: BufWriter<OutputDestination>,
) -> Result<(), String> {
    let mut number_of_samples = None;
    let mut batch_of_numbered_record_lines = Vec::new();
    let mut number_of_input_bytes_in_batch = 0;
    for (line_index, line) in vcf_reader.lines().enumerate() {
        let line_number = line_index + 1;
        let line =
            line.map_err(|error| format!("could not read line {} of {}: {}", line_number, vcf_path_or_url, error))?;
        if line.is_empty() || line.starts_with("##") {
            continue;
        }
        if line.starts_with('#') {
            if number_of_samples.is_some() {
                return Err(format!("line {}: a second #CHROM header line", line_number));
            }
            let sample_names = parse_sample_names_from_header_line(&line);
            write_output(&mut output_writer, format_header_line(&sample_names).as_bytes())?;
            number_of_samples = Some(sample_names.len());
            continue;
        }
        let Some(number_of_samples) = number_of_samples else {
            return Err(format!("line {}: a record before the #CHROM header line", line_number));
        };
        number_of_input_bytes_in_batch += line.len();
        batch_of_numbered_record_lines.push((line_number, line));
        if batch_of_numbered_record_lines.len() >= MAXIMUM_NUMBER_OF_RECORDS_PER_BATCH
            || number_of_input_bytes_in_batch >= MAXIMUM_NUMBER_OF_INPUT_BYTES_PER_BATCH
        {
            compute_and_write_output_rows_for_batch(
                thread_pool,
                &batch_of_numbered_record_lines,
                number_of_samples,
                only_known_motifs,
                &mut output_writer,
            )?;
            batch_of_numbered_record_lines.clear();
            number_of_input_bytes_in_batch = 0;
        }
    }
    let Some(number_of_samples) = number_of_samples else {
        return Err(format!("{} has no #CHROM header line", vcf_path_or_url));
    };
    compute_and_write_output_rows_for_batch(
        thread_pool,
        &batch_of_numbered_record_lines,
        number_of_samples,
        only_known_motifs,
        &mut output_writer,
    )?;
    finish_output(output_writer)
}
