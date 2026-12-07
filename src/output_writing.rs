//! Writing the output to stdout, a plain text file, or a gzip-compressed file (single-threaded or parallel
//! multi-member gzip).

use std::fs::File;
use std::io::{self, BufWriter, Write};
use std::path::Path;
use std::sync::Arc;

use flate2::write::GzEncoder;
use flate2::Compression;
use rayon::prelude::*;

/// Buffer size for compressed bytes written out of a `GzEncoder` to the underlying file.
const COMPRESSED_FILE_WRITE_BUFFER_BYTES: usize = 256 * 1024;

/// Uncompressed chunk size per parallel gzip member (256 KB keeps compression ratio within ~0.2% of single-stream
/// gzip while allowing full multi-core scaling).
const PARALLEL_GZIP_CHUNK_BYTES: usize = 256 * 1024;

/// Flush threshold for accumulating uncompressed output before dispatching a parallel compression batch.
const PARALLEL_GZIP_BATCH_THRESHOLD_BYTES: usize = 2 * 1024 * 1024;

/// Compresses one chunk into a complete RFC 1952 gzip member using `zlib-rs`.
fn compress_gzip_member(uncompressed: &[u8]) -> io::Result<Vec<u8>> {
    let mut encoder = GzEncoder::new(Vec::with_capacity(uncompressed.len() / 4 + 64), Compression::default());
    encoder.write_all(uncompressed)?;
    encoder.finish()
}

/// Writes valid multi-member gzip output (RFC 1952 §2.2) by compressing independent 256 KB chunks in parallel on a
/// Rayon thread pool and writing the resulting members in exact order.
pub struct ParallelGzipWriter {
    file: BufWriter<File>,
    thread_pool: Arc<rayon::ThreadPool>,
    pending_uncompressed: Vec<u8>,
    wrote_any_member: bool,
}

impl ParallelGzipWriter {
    fn new(file: File, thread_pool: Arc<rayon::ThreadPool>) -> Self {
        Self {
            file: BufWriter::with_capacity(COMPRESSED_FILE_WRITE_BUFFER_BYTES, file),
            thread_pool,
            pending_uncompressed: Vec::with_capacity(PARALLEL_GZIP_BATCH_THRESHOLD_BYTES),
            wrote_any_member: false,
        }
    }

    fn flush_pending_chunks(&mut self) -> io::Result<()> {
        if self.pending_uncompressed.is_empty() {
            return Ok(());
        }
        let data = &self.pending_uncompressed;
        if data.len() <= PARALLEL_GZIP_CHUNK_BYTES {
            let compressed = compress_gzip_member(data)?;
            self.file.write_all(&compressed)?;
        } else {
            let compressed_members: Vec<io::Result<Vec<u8>>> = self
                .thread_pool
                .install(|| data.par_chunks(PARALLEL_GZIP_CHUNK_BYTES).map(compress_gzip_member).collect());
            for member in compressed_members {
                self.file.write_all(&member?)?;
            }
        }
        self.wrote_any_member = true;
        self.pending_uncompressed.clear();
        Ok(())
    }

    fn finish(mut self) -> io::Result<()> {
        self.flush_pending_chunks()?;
        if !self.wrote_any_member {
            // Ensure even an empty output file is a valid gzip stream
            let empty_member = compress_gzip_member(&[])?;
            self.file.write_all(&empty_member)?;
        }
        self.file.flush()
    }
}

impl Write for ParallelGzipWriter {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        self.pending_uncompressed.extend_from_slice(bytes);
        if self.pending_uncompressed.len() >= PARALLEL_GZIP_BATCH_THRESHOLD_BYTES {
            self.flush_pending_chunks()?;
        }
        Ok(bytes.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        self.flush_pending_chunks()?;
        self.file.flush()
    }
}

/// Where the output goes.
pub enum OutputDestination {
    Stdout(io::Stdout),
    PlainTextFile(File),
    GzipFile(GzEncoder<BufWriter<File>>),
    ParallelGzipFile(ParallelGzipWriter),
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
        Self::open_with_thread_pool(output_path, None)
    }

    /// Like [`OutputDestination::open`], but when `output_path` ends in `.gz` and `thread_pool` has more than one
    /// thread, compresses 256 KB gzip members in parallel on `thread_pool`.
    pub fn open_with_thread_pool(
        output_path: Option<&Path>,
        thread_pool: Option<Arc<rayon::ThreadPool>>,
    ) -> Result<Self, String> {
        let Some(output_path) = output_path else {
            return Ok(OutputDestination::Stdout(io::stdout()));
        };
        let file = File::create(output_path)
            .map_err(|error| format!("could not create {}: {}", output_path.display(), error))?;
        if output_path.extension().is_some_and(|extension| extension == "gz") {
            if let Some(pool) = thread_pool.filter(|pool| pool.current_num_threads() > 1) {
                Ok(OutputDestination::ParallelGzipFile(ParallelGzipWriter::new(file, pool)))
            } else {
                let buffered_file = BufWriter::with_capacity(COMPRESSED_FILE_WRITE_BUFFER_BYTES, file);
                Ok(OutputDestination::GzipFile(GzEncoder::new(buffered_file, Compression::default())))
            }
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
            OutputDestination::GzipFile(gzip_encoder) => {
                let mut buffered_file = gzip_encoder.finish()?;
                buffered_file.flush()
            }
            OutputDestination::ParallelGzipFile(parallel_writer) => parallel_writer.finish(),
        }
    }
}

impl Write for OutputDestination {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        match self {
            OutputDestination::Stdout(stdout) => stdout.write(bytes),
            OutputDestination::PlainTextFile(file) => file.write(bytes),
            OutputDestination::GzipFile(gzip_encoder) => gzip_encoder.write(bytes),
            OutputDestination::ParallelGzipFile(parallel_writer) => parallel_writer.write(bytes),
        }
    }

    fn flush(&mut self) -> io::Result<()> {
        match self {
            OutputDestination::Stdout(stdout) => stdout.flush(),
            OutputDestination::PlainTextFile(file) => file.flush(),
            OutputDestination::GzipFile(gzip_encoder) => gzip_encoder.flush(),
            OutputDestination::ParallelGzipFile(parallel_writer) => parallel_writer.flush(),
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
    fn parallel_gzip_writer_produces_valid_multi_member_gzip_matching_plain_text() {
        // Large enough (> 2 MB) to exercise multi-chunk parallel compression and batch flushing
        let text = "trid_0001\tCCCTT\t10,25\t12,14\t.,.\t5\n".repeat(100_000);
        let output_path = path_in_temporary_directory("parallel_table.tsv.gz");
        let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap());
        let mut output_destination = OutputDestination::open_with_thread_pool(Some(&output_path), Some(pool)).unwrap();
        output_destination.write_all(text.as_bytes()).unwrap();
        output_destination.finish().unwrap();
        let file_bytes = std::fs::read(&output_path).unwrap();
        std::fs::remove_file(&output_path).unwrap();
        let mut decompressed_text = String::new();
        MultiGzDecoder::new(&file_bytes[..]).read_to_string(&mut decompressed_text).unwrap();
        assert_eq!(decompressed_text, text);
    }

    #[test]
    fn a_path_in_a_missing_directory_is_an_error() {
        let output_path = path_in_temporary_directory("missing_directory/table.tsv");
        let error_message = OutputDestination::open(Some(&output_path)).err().unwrap();
        assert!(error_message.starts_with("could not create"), "{}", error_message);
    }
}
