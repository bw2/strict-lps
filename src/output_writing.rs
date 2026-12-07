//! Writing the output to stdout, a plain text file, or a gzip-compressed file.

use std::fs::File;
use std::io::{self, Write};
use std::path::Path;

use flate2::write::GzEncoder;
use flate2::Compression;

/// Where the output goes.
pub enum OutputDestination {
    Stdout(io::StdoutLock<'static>),
    PlainTextFile(File),
    GzipFile(GzEncoder<File>),
}

impl OutputDestination {
    /// Opens the output: stdout if no path is given, a gzip-compressed file if the path ends in .gz, and a plain text
    /// file otherwise. An existing file is overwritten.
    ///
    /// Args:
    ///     output_path: the output file path, or None for stdout
    ///
    /// Returns:
    ///     the output, or an error message if the file can't be created
    pub fn open(output_path: Option<&Path>) -> Result<Self, String> {
        let Some(output_path) = output_path else {
            return Ok(OutputDestination::Stdout(io::stdout().lock()));
        };
        let file = File::create(output_path)
            .map_err(|error| format!("could not create {}: {}", output_path.display(), error))?;
        if output_path.extension().is_some_and(|extension| extension == "gz") {
            Ok(OutputDestination::GzipFile(GzEncoder::new(file, Compression::default())))
        } else {
            Ok(OutputDestination::PlainTextFile(file))
        }
    }

    /// Flushes the output and, for a gzip-compressed file, writes the end of the gzip stream. Without this, a gzip
    /// file would be incomplete.
    ///
    /// Returns:
    ///     an error if the last bytes can't be written
    pub fn finish(self) -> io::Result<()> {
        match self {
            OutputDestination::Stdout(mut stdout) => stdout.flush(),
            OutputDestination::PlainTextFile(mut file) => file.flush(),
            OutputDestination::GzipFile(gzip_encoder) => gzip_encoder.finish().map(|_| ()),
        }
    }
}

impl Write for OutputDestination {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        match self {
            OutputDestination::Stdout(stdout) => stdout.write(bytes),
            OutputDestination::PlainTextFile(file) => file.write(bytes),
            OutputDestination::GzipFile(gzip_encoder) => gzip_encoder.write(bytes),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            OutputDestination::Stdout(stdout) => stdout.flush(),
            OutputDestination::PlainTextFile(file) => file.flush(),
            OutputDestination::GzipFile(gzip_encoder) => gzip_encoder.flush(),
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use flate2::read::MultiGzDecoder;
    use std::io::Read;

    fn path_in_temporary_directory(file_name: &str) -> std::path::PathBuf {
        std::env::temp_dir().join(format!("strict_lps_output_writing_test_{}_{}", std::process::id(), file_name))
    }

    #[test]
    fn a_path_ending_in_gz_gets_a_complete_gzip_file_and_any_other_path_plain_text() {
        let text = "trid\tmotif\tS1\nx\tCAG\t3,4\n".repeat(1000);
        for file_name in ["table.tsv.gz", "table.tsv", "table.txt"] {
            let output_path = path_in_temporary_directory(file_name);
            let mut output_destination = OutputDestination::open(Some(&output_path)).unwrap();
            output_destination.write_all(text.as_bytes()).unwrap();
            output_destination.finish().unwrap();
            let file_bytes = std::fs::read(&output_path).unwrap();
            std::fs::remove_file(&output_path).unwrap();
            let text_read_back = if file_name.ends_with(".gz") {
                let mut decompressed_text = String::new();
                MultiGzDecoder::new(&file_bytes[..]).read_to_string(&mut decompressed_text).unwrap();
                decompressed_text
            } else {
                String::from_utf8(file_bytes).unwrap()
            };
            assert_eq!(text_read_back, text, "{}", file_name);
        }
    }

    #[test]
    fn a_path_in_a_missing_directory_is_an_error() {
        let output_path = path_in_temporary_directory("missing_directory/table.tsv");
        let error_message = OutputDestination::open(Some(&output_path)).err().unwrap();
        assert!(error_message.starts_with("could not create"), "{}", error_message);
    }
}
