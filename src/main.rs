use std::io::{self, BufRead, BufWriter, Write};
use std::path::Path;

use clap::Parser;
use rayon::prelude::*;

use strict_lps::record_processing::{compute_output_rows_for_record, format_header_line};
use strict_lps::sequence_input::{describe_longest_repeat_in_sequence, parse_nucleotide_sequence};
use strict_lps::vcf_reading::{open_vcf_for_reading, parse_sample_names_from_header_line, parse_trgt_vcf_record};

/// Records are read and processed in batches of at most this many records, to bound memory.
const MAXIMUM_NUMBER_OF_RECORDS_PER_BATCH: usize = 1000;

/// A batch also ends once its record lines add up to this many bytes, to bound memory when records are large.
const MAXIMUM_NUMBER_OF_INPUT_BYTES_PER_BATCH: usize = 64 * 1024 * 1024;

const WRITE_BUFFER_SIZE_IN_BYTES: usize = 1 << 20;

/// Computes the strict longest pure segment (LPS) of each motif in each allele of a TRGT VCF: the largest number of
/// consecutive exact copies of the motif, starting at any position. Writes a table to stdout with a row for each
/// motif in INFO/MOTIFS, then a row for each repeat unit found in the bases that no copy of those motifs covers.
/// Given a nucleotide sequence instead of a VCF, prints the repeat whose strict run covers the most bases.
#[derive(Parser)]
#[command(name = "strict-lps", version)]
struct CommandLineArguments {
    /// Number of threads to use for a VCF (no effect for a sequence)
    #[arg(long, default_value_t = 1, value_parser = clap::value_parser!(u32).range(1..))]
    threads: u32,

    /// Write only a row for each motif in INFO/MOTIFS, skipping the search for other repeat units (faster). Not
    /// allowed with a sequence, which has no catalog motifs
    #[arg(long)]
    only_cataloged_motifs: bool,

    /// A TRGT VCF (plain text, gzip or bgzip), or a nucleotide sequence made of A, C, G and T (lowercase is accepted
    /// and uppercased). For a sequence, prints the repeat whose strict run covers the most bases, as the unit, " x "
    /// and its number of copies (e.g. "CAG x 12"), or "no repeat found"
    trgt_vcf_or_sequence: String,
}

fn main() {
    let command_line_arguments = CommandLineArguments::parse();
    if let Err(error_message) = run(&command_line_arguments) {
        eprintln!("strict-lps: {}", error_message);
        std::process::exit(1);
    }
}

/// Writes bytes to the output. Exits quietly if the reader of the output closed it early (e.g. `| head`).
fn write_output(output_writer: &mut impl Write, bytes: &[u8]) -> Result<(), String> {
    match output_writer.write_all(bytes) {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == io::ErrorKind::BrokenPipe => std::process::exit(0),
        Err(error) => Err(format!("could not write the output: {}", error)),
    }
}

/// Computes the output rows of a batch of record lines on the thread pool, then writes them in record order.
fn compute_and_write_output_rows_for_batch(
    thread_pool: &rayon::ThreadPool,
    batch_of_numbered_record_lines: &[(usize, String)],
    number_of_samples: usize,
    only_cataloged_motifs: bool,
    output_writer: &mut impl Write,
) -> Result<(), String> {
    let output_rows_by_record: Vec<Result<String, String>> = thread_pool.install(|| {
        batch_of_numbered_record_lines
            .par_iter()
            .map(|(line_number, line)| {
                parse_trgt_vcf_record(line, number_of_samples)
                    .map(|record| compute_output_rows_for_record(&record, only_cataloged_motifs))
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
    // Any existing path that isn't a directory is read as a VCF, including named pipes such as <(...) and /dev/stdin
    if std::fs::metadata(vcf_path_or_sequence).is_ok_and(|metadata| !metadata.is_dir()) {
        return process_vcf(
            Path::new(vcf_path_or_sequence),
            command_line_arguments.threads,
            command_line_arguments.only_cataloged_motifs,
        );
    }
    let Some(sequence) = parse_nucleotide_sequence(vcf_path_or_sequence) else {
        return Err(describe_argument_that_is_neither_a_file_nor_a_sequence(vcf_path_or_sequence));
    };
    if command_line_arguments.only_cataloged_motifs {
        return Err("--only-cataloged-motifs can't be used with a sequence, which has no catalog motifs".to_string());
    }
    write_output(&mut io::stdout().lock(), format!("{}\n", describe_longest_repeat_in_sequence(&sequence)).as_bytes())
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

/// Reads a TRGT VCF and writes the output table.
fn process_vcf(vcf_path: &Path, threads: u32, only_cataloged_motifs: bool) -> Result<(), String> {
    let thread_pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads as usize)
        .build()
        .map_err(|error| format!("could not start {} threads: {}", threads, error))?;
    let vcf_reader =
        open_vcf_for_reading(vcf_path).map_err(|error| format!("could not open {}: {}", vcf_path.display(), error))?;
    let mut output_writer = BufWriter::with_capacity(WRITE_BUFFER_SIZE_IN_BYTES, io::stdout().lock());

    let mut number_of_samples = None;
    let mut batch_of_numbered_record_lines = Vec::new();
    let mut number_of_input_bytes_in_batch = 0;
    for (line_index, line) in vcf_reader.lines().enumerate() {
        let line_number = line_index + 1;
        let line =
            line.map_err(|error| format!("could not read line {} of {}: {}", line_number, vcf_path.display(), error))?;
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
                &thread_pool,
                &batch_of_numbered_record_lines,
                number_of_samples,
                only_cataloged_motifs,
                &mut output_writer,
            )?;
            batch_of_numbered_record_lines.clear();
            number_of_input_bytes_in_batch = 0;
        }
    }
    let Some(number_of_samples) = number_of_samples else {
        return Err(format!("{} has no #CHROM header line", vcf_path.display()));
    };
    compute_and_write_output_rows_for_batch(
        &thread_pool,
        &batch_of_numbered_record_lines,
        number_of_samples,
        only_cataloged_motifs,
        &mut output_writer,
    )?;
    match output_writer.flush() {
        Ok(()) => Ok(()),
        Err(error) if error.kind() == io::ErrorKind::BrokenPipe => Ok(()),
        Err(error) => Err(format!("could not write the output: {}", error)),
    }
}
