//! Opening a TRGT VCF (plain text, gzip or bgzip; local, gs:// or s3://) and parsing its header and records.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};
use std::sync::Arc;

use flate2::bufread::MultiGzDecoder;
use flate2::read::GzDecoder;
use rayon::prelude::*;

use crate::cloud_storage_reading::{is_cloud_storage_url, open_cloud_storage_object_for_reading};

/// The first two bytes of every gzip file, bgzip included.
const GZIP_MAGIC_BYTES: [u8; 2] = [0x1f, 0x8b];

/// Number of BGZF blocks framed and decompressed in parallel per batch (~4 MB uncompressed).
const BGZF_BLOCKS_PER_PARALLEL_BATCH: usize = 64;

/// Maximum uncompressed size hint allocated up front from a BGZF block's ISIZE trailer (valid BGZF blocks are <= 64 KB).
const MAXIMUM_BGZF_UNCOMPRESSED_HINT_BYTES: usize = 1 << 20;

pub(crate) const READ_BUFFER_SIZE_IN_BYTES: usize = 1 << 20;

/// Sentinel value for a missing allele (`.`) in [`CompactSampleGenotypes`].
pub const MISSING_ALLELE_INDEX: u32 = u32::MAX;

/// One sample's genotype (the GT FORMAT field): the allele indices in GT order (0 for REF, 1 for the first ALT
/// allele, and so on), None for a missing allele. For example `[Some(0), Some(1)]` for `0/1`, `[Some(1), None]` for
/// `1/.`, `[None, None]` for the diploid no-call `./.` and `[None]` for the haploid no-call `.`.
pub type SampleGenotype = Vec<Option<usize>>;

/// Compact, reusable storage for all sample genotypes of one VCF record without per-sample heap allocations.
#[derive(Default)]
pub struct CompactSampleGenotypes {
    /// Allele indices of every sample concatenated in sample order (`MISSING_ALLELE_INDEX` for `.`).
    pub allele_indices: Vec<u32>,
    /// Number of alleles (ploidy) of each sample, in sample order.
    pub ploidies: Vec<u32>,
    /// True when every sample has ploidy 2, allowing a tight diploid-only formatting loop.
    pub all_diploid: bool,
}

impl CompactSampleGenotypes {
    pub fn clear(&mut self) {
        self.allele_indices.clear();
        self.ploidies.clear();
        self.all_diploid = true;
    }

    pub fn number_of_samples(&self) -> usize {
        self.ploidies.len()
    }
}

/// A zero-copy parsed view of a VCF record line, storing sample genotypes and allele spans inside reusable buffers.
pub struct BorrowedTrgtVcfRecord<'a> {
    pub tandem_repeat_id: &'a str,
    pub catalog_motifs: Vec<&'a str>,
    /// Raw allele slices with their first (padding) base already stripped, not yet uppercased.
    pub raw_alleles: Vec<&'a [u8]>,
    pub is_allele_carried: Vec<bool>,
    pub any_allele_carried: bool,
    pub sample_genotypes: CompactSampleGenotypes,
}

/// Reusable scratch storage for parsing VCF lines into [`BorrowedTrgtVcfRecord`] without per-line allocations.
#[derive(Default)]
pub struct VcfRecordParseScratch {
    pub is_allele_carried: Vec<bool>,
    pub sample_genotypes: CompactSampleGenotypes,
}

/// The fields of a TRGT VCF record that strict-lps uses.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TrgtVcfRecord {
    /// INFO/TRID
    pub tandem_repeat_id: String,
    /// INFO/MOTIFS, as written in the VCF
    pub catalog_motifs: Vec<String>,
    /// REF followed by the ALT alleles, each without its first (padding) base and uppercased
    pub allele_sequences: Vec<Vec<u8>>,
    /// One genotype per sample, in the VCF's sample order
    pub sample_genotypes: Vec<SampleGenotype>,
}

/// Opens a VCF for reading line by line: a local file, or a gs:// or s3:// object. A file that starts with the gzip
/// magic bytes is read with a decoder that reads every gzip member, which bgzip files need; anything else is read as
/// plain text. The file is read only forward, so a named pipe works too.
///
/// Args:
///     path_or_url: the VCF's local path, or its gs:// or s3:// URL
///
/// Returns:
///     a buffered reader of the uncompressed text, or an error message
pub fn open_vcf_for_reading(path_or_url: &str) -> Result<Box<dyn BufRead>, String> {
    open_vcf_for_reading_with_thread_pool(path_or_url, None).map(|reader| reader as Box<dyn BufRead>)
}

/// Like [`open_vcf_for_reading`], returning a `Send` reader and using parallel BGZF block decompression when
/// `thread_pool` has more than one thread and the input is BGZF-compressed.
pub fn open_vcf_for_reading_with_thread_pool(
    path_or_url: &str,
    thread_pool: Option<Arc<rayon::ThreadPool>>,
) -> Result<Box<dyn BufRead + Send>, String> {
    let file: Box<dyn Read + Send> = if is_cloud_storage_url(path_or_url) {
        Box::new(open_cloud_storage_object_for_reading(path_or_url)?)
    } else {
        Box::new(File::open(path_or_url).map_err(|error| format!("could not open {}: {}", path_or_url, error))?)
    };
    decompress_if_gzip(file, thread_pool).map_err(|error| format!("could not read {}: {}", path_or_url, error))
}

/// Parses a BGZF block header (RFC 1952 + SAMv1 BGZF `BC` extra subfield) and returns the total compressed block size
/// (`BSIZE + 1`) if valid, or `None` if `header` is not a BGZF header.
fn parse_bgzf_block_size(header: &[u8]) -> Option<usize> {
    if header.len() < 12 || header[0] != 0x1f || header[1] != 0x8b || header[2] != 0x08 || (header[3] & 0x04) == 0 {
        return None;
    }
    let xlen = u16::from_le_bytes([header[10], header[11]]) as usize;
    let extra_end = 12 + xlen;
    if header.len() < extra_end {
        return None;
    }
    let extra = &header[12..extra_end];
    let mut pos = 0usize;
    while pos + 4 <= extra.len() {
        let si1 = extra[pos];
        let si2 = extra[pos + 1];
        let slen = u16::from_le_bytes([extra[pos + 2], extra[pos + 3]]) as usize;
        pos += 4;
        if pos + slen > extra.len() {
            return None;
        }
        if si1 == b'B' && si2 == b'C' && slen == 2 {
            let bsize = u16::from_le_bytes([extra[pos], extra[pos + 1]]) as usize;
            let block_size = bsize + 1;
            // Must fit the header + extra subfields + 8-byte CRC32/ISIZE trailer
            if block_size >= extra_end + 8 {
                return Some(block_size);
            }
            return None;
        }
        pos += slen;
    }
    None
}

/// Reads up to `buf.len()` bytes from `reader`, looping across short reads until `buf` is full or EOF is reached.
fn read_exact_or_eof(reader: &mut impl Read, buf: &mut [u8]) -> io::Result<usize> {
    let mut total = 0usize;
    while total < buf.len() {
        match reader.read(&mut buf[total..]) {
            Ok(0) => break,
            Ok(n) => total += n,
            Err(error) if error.kind() == io::ErrorKind::Interrupted => continue,
            Err(error) => return Err(error),
        }
    }
    Ok(total)
}

/// Decompresses a single raw BGZF block using `zlib-rs` (verifying gzip header, CRC32, and ISIZE).
fn decompress_single_bgzf_block(raw_block: &[u8]) -> io::Result<Vec<u8>> {
    let isize_hint = if raw_block.len() >= 4 {
        let raw_hint = u32::from_le_bytes([
            raw_block[raw_block.len() - 4],
            raw_block[raw_block.len() - 3],
            raw_block[raw_block.len() - 2],
            raw_block[raw_block.len() - 1],
        ]) as usize;
        raw_hint.min(MAXIMUM_BGZF_UNCOMPRESSED_HINT_BYTES)
    } else {
        0
    };
    let mut decompressed = Vec::with_capacity(isize_hint);
    GzDecoder::new(raw_block).read_to_end(&mut decompressed)?;
    Ok(decompressed)
}

/// Reads BGZF-compressed streams by framing compressed blocks sequentially and decompressing batches of blocks in
/// parallel on a Rayon thread pool. If a non-BGZF gzip member is encountered mid-stream, transparently falls back to
/// `MultiGzDecoder` for the remainder.
struct ParallelBgzfReader {
    inner: Option<Box<dyn BufRead + Send>>,
    fallback: Option<BufReader<MultiGzDecoder<Box<dyn BufRead + Send>>>>,
    thread_pool: Arc<rayon::ThreadPool>,
    decompressed_blocks: Vec<Vec<u8>>,
    current_block_index: usize,
    current_block_offset: usize,
    raw_block_batch: Vec<Vec<u8>>,
}

impl ParallelBgzfReader {
    fn new(inner: Box<dyn BufRead + Send>, thread_pool: Arc<rayon::ThreadPool>) -> Self {
        Self {
            inner: Some(inner),
            fallback: None,
            thread_pool,
            decompressed_blocks: Vec::new(),
            current_block_index: 0,
            current_block_offset: 0,
            raw_block_batch: Vec::with_capacity(BGZF_BLOCKS_PER_PARALLEL_BATCH),
        }
    }

    fn refill_decompressed_batch(&mut self) -> io::Result<()> {
        self.decompressed_blocks.clear();
        self.current_block_index = 0;
        self.current_block_offset = 0;

        let Some(mut inner) = self.inner.take() else {
            return Ok(());
        };

        self.raw_block_batch.clear();
        let mut fallback_prefix: Option<Vec<u8>> = None;
        let mut keep_inner = true;

        for _ in 0..BGZF_BLOCKS_PER_PARALLEL_BATCH {
            let mut fixed_header = [0u8; 12];
            let fixed_read = read_exact_or_eof(&mut inner, &mut fixed_header)?;
            if fixed_read == 0 {
                keep_inner = false;
                break;
            }
            if fixed_read < 12
                || fixed_header[0] != 0x1f
                || fixed_header[1] != 0x8b
                || fixed_header[2] != 0x08
                || (fixed_header[3] & 0x04) == 0
            {
                fallback_prefix = Some(fixed_header[..fixed_read].to_vec());
                keep_inner = false;
                break;
            }
            let xlen = u16::from_le_bytes([fixed_header[10], fixed_header[11]]) as usize;
            let header_end = 12 + xlen;
            let mut block = Vec::with_capacity(header_end);
            block.extend_from_slice(&fixed_header);
            block.resize(header_end, 0);
            let extra_read = read_exact_or_eof(&mut inner, &mut block[12..])?;
            block.truncate(12 + extra_read);

            let Some(block_size) = parse_bgzf_block_size(&block) else {
                fallback_prefix = Some(block);
                keep_inner = false;
                break;
            };

            block.resize(block_size, 0);
            let body_read = read_exact_or_eof(&mut inner, &mut block[header_end..])?;
            block.truncate(header_end + body_read);
            self.raw_block_batch.push(block);
            if header_end + body_read < block_size {
                // Truncated block; decompression will report UnexpectedEof
                keep_inner = false;
                break;
            }
        }

        if let Some(prefix) = fallback_prefix {
            let chained: Box<dyn BufRead + Send> = Box::new(io::Cursor::new(prefix).chain(inner));
            self.fallback = Some(BufReader::with_capacity(READ_BUFFER_SIZE_IN_BYTES, MultiGzDecoder::new(chained)));
        } else if keep_inner {
            self.inner = Some(inner);
        }

        if !self.raw_block_batch.is_empty() {
            let results: Vec<io::Result<Vec<u8>>> = self
                .thread_pool
                .install(|| self.raw_block_batch.par_iter().map(|block| decompress_single_bgzf_block(block)).collect());
            for result in results {
                let decompressed = result?;
                if !decompressed.is_empty() {
                    self.decompressed_blocks.push(decompressed);
                }
            }
        }
        Ok(())
    }
}

impl Read for ParallelBgzfReader {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let available = self.fill_buf()?;
        let count = available.len().min(buf.len());
        buf[..count].copy_from_slice(&available[..count]);
        self.consume(count);
        Ok(count)
    }
}

impl BufRead for ParallelBgzfReader {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        loop {
            while self.current_block_index < self.decompressed_blocks.len()
                && self.current_block_offset >= self.decompressed_blocks[self.current_block_index].len()
            {
                self.current_block_index += 1;
                self.current_block_offset = 0;
            }
            if self.current_block_index < self.decompressed_blocks.len() {
                return Ok(&self.decompressed_blocks[self.current_block_index][self.current_block_offset..]);
            }
            if self.inner.is_some() {
                self.refill_decompressed_batch()?;
                if !self.decompressed_blocks.is_empty() || (self.inner.is_some() && !self.raw_block_batch.is_empty()) {
                    continue;
                }
            }
            if let Some(ref mut fallback) = self.fallback {
                return fallback.fill_buf();
            }
            return Ok(&[]);
        }
    }

    fn consume(&mut self, amount: usize) {
        if self.current_block_index < self.decompressed_blocks.len() {
            self.current_block_offset += amount;
        } else if let Some(ref mut fallback) = self.fallback {
            fallback.consume(amount);
        }
    }
}

/// Returns a buffered reader of a file's uncompressed text, decompressing it if it starts with the gzip magic bytes.
/// Uses parallel BGZF block decompression when `thread_pool` has >1 thread and the stream starts with a BGZF header.
fn decompress_if_gzip(
    file: Box<dyn Read + Send>,
    thread_pool: Option<Arc<rayon::ThreadPool>>,
) -> io::Result<Box<dyn BufRead + Send>> {
    let mut buffered_file = BufReader::with_capacity(READ_BUFFER_SIZE_IN_BYTES, file);
    let mut peek_bytes = Vec::new();
    // Read enough leading bytes (typically available in one fill_buf) to detect gzip and optional BGZF header
    let initial = buffered_file.fill_buf()?;
    if initial.len() >= 18 {
        let is_gzip = initial[..2] == GZIP_MAGIC_BYTES;
        if !is_gzip {
            return Ok(Box::new(buffered_file));
        }
        if let Some(pool) = thread_pool.filter(|pool| pool.current_num_threads() > 1) {
            if parse_bgzf_block_size(initial).is_some() {
                return Ok(Box::new(ParallelBgzfReader::new(Box::new(buffered_file), pool)));
            }
        }
        return Ok(Box::new(BufReader::with_capacity(READ_BUFFER_SIZE_IN_BYTES, MultiGzDecoder::new(buffered_file))));
    }

    // Small file or short initial read (e.g. a pipe delivering a few bytes at a time): read up to 2 bytes safely
    let mut first_two = [0u8; 2];
    let n = read_exact_or_eof(&mut buffered_file, &mut first_two)?;
    peek_bytes.extend_from_slice(&first_two[..n]);
    let is_gzip = peek_bytes == GZIP_MAGIC_BYTES;
    let whole_file: Box<dyn BufRead + Send> = Box::new(io::Cursor::new(peek_bytes).chain(buffered_file));
    if is_gzip {
        if let Some(pool) = thread_pool.filter(|pool| pool.current_num_threads() > 1) {
            Ok(Box::new(ParallelBgzfReader::new(whole_file, pool)))
        } else {
            Ok(Box::new(BufReader::with_capacity(READ_BUFFER_SIZE_IN_BYTES, MultiGzDecoder::new(whole_file))))
        }
    } else {
        Ok(Box::new(BufReader::with_capacity(READ_BUFFER_SIZE_IN_BYTES, whole_file)))
    }
}

/// Returns the sample names from the `#CHROM` header line: the columns after FORMAT.
///
/// Args:
///     header_line: the `#CHROM` line, without its line ending
///
/// Returns:
///     the sample names in order
pub fn parse_sample_names_from_header_line(header_line: &str) -> Vec<String> {
    header_line.split('\t').skip(9).map(String::from).collect()
}

/// Parses a single GT byte slice into `allele_indices`, marking carried alleles in `is_allele_carried`, and returns
/// `(ploidy, any_allele_carried)`.
///
/// Fast-paths 1-byte and 3-byte single-digit/missing genotypes (covering >99% of human VCF samples without iterators
/// or `str::parse`), falling back to the general parser for multi-digit allele indices, polyploid genotypes, or errors.
#[inline]
fn parse_genotype_bytes_into(
    genotype_bytes: &[u8],
    number_of_alleles: usize,
    allele_indices: &mut Vec<u32>,
    is_allele_carried: &mut [bool],
) -> Result<(u32, bool), String> {
    // Fast path: 3-byte diploid single-digit/missing genotype (e.g. `0/1`, `1|2`, `./.`, `1/.`)
    if genotype_bytes.len() == 3 {
        let sep = genotype_bytes[1];
        if sep == b'/' || sep == b'|' {
            let b0 = genotype_bytes[0];
            let b2 = genotype_bytes[2];
            let a0_ok = b0 == b'.' || b0.is_ascii_digit();
            let a1_ok = b2 == b'.' || b2.is_ascii_digit();
            if a0_ok && a1_ok {
                let mut carried = false;
                let a0 = if b0 == b'.' {
                    MISSING_ALLELE_INDEX
                } else {
                    let idx = (b0 - b'0') as usize;
                    if idx >= number_of_alleles {
                        return Err(format!(
                            "the genotype '{}' refers to allele {}, but the record has only {} alleles",
                            String::from_utf8_lossy(genotype_bytes),
                            idx,
                            number_of_alleles
                        ));
                    }
                    is_allele_carried[idx] = true;
                    carried = true;
                    idx as u32
                };
                let a1 = if b2 == b'.' {
                    MISSING_ALLELE_INDEX
                } else {
                    let idx = (b2 - b'0') as usize;
                    if idx >= number_of_alleles {
                        return Err(format!(
                            "the genotype '{}' refers to allele {}, but the record has only {} alleles",
                            String::from_utf8_lossy(genotype_bytes),
                            idx,
                            number_of_alleles
                        ));
                    }
                    is_allele_carried[idx] = true;
                    carried = true;
                    idx as u32
                };
                allele_indices.push(a0);
                allele_indices.push(a1);
                return Ok((2, carried));
            }
        }
    } else if genotype_bytes.len() == 1 {
        // Fast path: 1-byte haploid genotype (`.`, `0`, `1`, ...)
        let b0 = genotype_bytes[0];
        if b0 == b'.' {
            allele_indices.push(MISSING_ALLELE_INDEX);
            return Ok((1, false));
        }
        if b0.is_ascii_digit() {
            let idx = (b0 - b'0') as usize;
            if idx >= number_of_alleles {
                return Err(format!(
                    "the genotype '{}' refers to allele {}, but the record has only {} alleles",
                    String::from_utf8_lossy(genotype_bytes),
                    idx,
                    number_of_alleles
                ));
            }
            is_allele_carried[idx] = true;
            allele_indices.push(idx as u32);
            return Ok((1, true));
        }
    }
    parse_genotype_bytes_general(genotype_bytes, number_of_alleles, allele_indices, is_allele_carried)
}

#[cold]
fn parse_genotype_bytes_general(
    genotype_bytes: &[u8],
    number_of_alleles: usize,
    allele_indices: &mut Vec<u32>,
    is_allele_carried: &mut [bool],
) -> Result<(u32, bool), String> {
    let genotype_text = std::str::from_utf8(genotype_bytes)
        .map_err(|_| format!("could not parse the genotype '{}'", String::from_utf8_lossy(genotype_bytes)))?;
    let mut ploidy = 0u32;
    let mut carried = false;
    for allele_text in genotype_text.split(['/', '|']) {
        ploidy += 1;
        if allele_text == "." {
            allele_indices.push(MISSING_ALLELE_INDEX);
            continue;
        }
        let allele_index: usize =
            allele_text.parse().map_err(|_| format!("could not parse the genotype '{}'", genotype_text))?;
        if allele_index >= number_of_alleles {
            return Err(format!(
                "the genotype '{}' refers to allele {}, but the record has only {} alleles",
                genotype_text, allele_index, number_of_alleles
            ));
        }
        is_allele_carried[allele_index] = true;
        carried = true;
        allele_indices.push(allele_index as u32);
    }
    Ok((ploidy, carried))
}

/// Parses a GT value such as `0/1`, `0|1`, `1`, `1/.`, `./.` or `.`.
///
/// Args:
///     genotype_text: the GT value
///     number_of_alleles: the number of alleles in the record (REF plus ALT), to check the indices
///
/// Returns:
///     the genotype, or an error message if the value isn't a valid genotype for the record
pub fn parse_genotype(genotype_text: &str, number_of_alleles: usize) -> Result<SampleGenotype, String> {
    let mut allele_indices = Vec::new();
    for allele_text in genotype_text.split(['/', '|']) {
        if allele_text == "." {
            allele_indices.push(None);
            continue;
        }
        let allele_index: usize =
            allele_text.parse().map_err(|_| format!("could not parse the genotype '{}'", genotype_text))?;
        if allele_index >= number_of_alleles {
            return Err(format!(
                "the genotype '{}' refers to allele {}, but the record has only {} alleles",
                genotype_text, allele_index, number_of_alleles
            ));
        }
        allele_indices.push(Some(allele_index));
    }
    Ok(allele_indices)
}

/// Returns a column-count mismatch error matching [`parse_trgt_vcf_record`]'s exact message if the line has the wrong
/// number of tab-separated columns.
#[cold]
fn check_column_count_error(line: &str, number_of_samples: usize) -> Option<String> {
    let number_of_columns = 1 + memchr::memchr_iter(b'\t', line.as_bytes()).count();
    let number_of_sample_columns = number_of_columns.saturating_sub(9);
    if number_of_columns < 8 || number_of_sample_columns != number_of_samples {
        Some(format!(
            "expected {} columns ({} samples) but found {}",
            if number_of_samples == 0 { 8 } else { 9 + number_of_samples },
            number_of_samples,
            number_of_columns
        ))
    } else {
        None
    }
}

/// Extracts the next tab-delimited slice from `bytes`, advancing `bytes` past the tab (or emptying it at the end).
#[inline]
fn next_tab_field<'a>(bytes: &mut &'a [u8], done: &mut bool) -> Option<&'a [u8]> {
    if *done {
        return None;
    }
    match memchr::memchr(b'\t', bytes) {
        Some(tab_position) => {
            let field = &bytes[..tab_position];
            *bytes = &bytes[tab_position + 1..];
            Some(field)
        }
        None => {
            *done = true;
            let field = *bytes;
            *bytes = &[];
            Some(field)
        }
    }
}

/// Parses a VCF record line without allocating `String`s, `Vec<&str>`, or per-sample `Vec`s.
///
/// Produces the exact same validation errors (in the exact same precedence order) as [`parse_trgt_vcf_record`].
pub fn parse_trgt_vcf_record_borrowed<'a>(
    line: &'a str,
    number_of_samples: usize,
    raw_alleles_out: &mut Vec<&'a [u8]>,
    catalog_motifs_out: &mut Vec<&'a str>,
    scratch: &mut VcfRecordParseScratch,
) -> Result<(&'a str, bool), String> {
    let mut rest = line.as_bytes();
    let mut done = false;

    // Columns 0..8: CHROM, POS, ID, REF, ALT, QUAL, FILTER, INFO
    let _chrom = match next_tab_field(&mut rest, &mut done) {
        Some(f) => f,
        None => return Err(check_column_count_error(line, number_of_samples).unwrap()),
    };
    let _pos = match next_tab_field(&mut rest, &mut done) {
        Some(f) => f,
        None => return Err(check_column_count_error(line, number_of_samples).unwrap()),
    };
    let _id = match next_tab_field(&mut rest, &mut done) {
        Some(f) => f,
        None => return Err(check_column_count_error(line, number_of_samples).unwrap()),
    };
    let ref_field = match next_tab_field(&mut rest, &mut done) {
        Some(f) => f,
        None => return Err(check_column_count_error(line, number_of_samples).unwrap()),
    };
    let alt_field = match next_tab_field(&mut rest, &mut done) {
        Some(f) => f,
        None => return Err(check_column_count_error(line, number_of_samples).unwrap()),
    };
    let _qual = match next_tab_field(&mut rest, &mut done) {
        Some(f) => f,
        None => return Err(check_column_count_error(line, number_of_samples).unwrap()),
    };
    let _filter = match next_tab_field(&mut rest, &mut done) {
        Some(f) => f,
        None => return Err(check_column_count_error(line, number_of_samples).unwrap()),
    };
    let info_field = match next_tab_field(&mut rest, &mut done) {
        Some(f) => f,
        None => return Err(check_column_count_error(line, number_of_samples).unwrap()),
    };

    // If number_of_samples == 0, an optional FORMAT column (9th column) is allowed, but a 10th column is an error.
    let format_field = if number_of_samples == 0 {
        let _optional_format = next_tab_field(&mut rest, &mut done);
        if next_tab_field(&mut rest, &mut done).is_some() {
            return Err(check_column_count_error(line, number_of_samples).unwrap());
        }
        None
    } else {
        match next_tab_field(&mut rest, &mut done) {
            Some(f) => Some(f),
            None => return Err(check_column_count_error(line, number_of_samples).unwrap()),
        }
    };

    // Collect raw allele slices (without padding base) without copying or uppercasing
    raw_alleles_out.clear();
    raw_alleles_out.push(ref_field.get(1..).unwrap_or(&[]));
    if alt_field != b"." {
        let mut alt_rest = alt_field;
        loop {
            match memchr::memchr(b',', alt_rest) {
                Some(comma) => {
                    raw_alleles_out.push(alt_rest[..comma].get(1..).unwrap_or(&[]));
                    alt_rest = &alt_rest[comma + 1..];
                }
                None => {
                    raw_alleles_out.push(alt_rest.get(1..).unwrap_or(&[]));
                    break;
                }
            }
        }
    }
    let number_of_alleles = raw_alleles_out.len();

    // SAFETY: `info_field` is a subslice of valid UTF-8 `line` bounded by ASCII `\t` delimiters.
    let info_str = unsafe { std::str::from_utf8_unchecked(info_field) };
    let mut tandem_repeat_id = None;
    let mut motifs_str = None;
    for info_entry in info_str.split(';') {
        if let Some(value) = info_entry.strip_prefix("TRID=") {
            tandem_repeat_id = Some(value);
        } else if let Some(value) = info_entry.strip_prefix("MOTIFS=") {
            motifs_str = Some(value);
        }
    }
    let tandem_repeat_id = match tandem_repeat_id {
        Some(id) => id,
        None => {
            if let Some(col_err) = check_column_count_error(line, number_of_samples) {
                return Err(col_err);
            }
            return Err("the INFO column has no TRID".to_string());
        }
    };
    let motifs_str = match motifs_str {
        Some(m) => m,
        None => {
            if let Some(col_err) = check_column_count_error(line, number_of_samples) {
                return Err(col_err);
            }
            return Err("the INFO column has no MOTIFS".to_string());
        }
    };
    catalog_motifs_out.clear();
    catalog_motifs_out.extend(motifs_str.split(','));

    scratch.is_allele_carried.clear();
    scratch.is_allele_carried.resize(number_of_alleles, false);
    scratch.sample_genotypes.clear();
    let mut any_allele_carried = false;

    if let Some(format_bytes) = format_field {
        let genotype_field_index = if format_bytes == b"GT" || format_bytes.starts_with(b"GT:") {
            0usize
        } else {
            // SAFETY: `format_bytes` is a subslice of valid UTF-8 `line` bounded by ASCII `\t`.
            let format_str = unsafe { std::str::from_utf8_unchecked(format_bytes) };
            match format_str.split(':').position(|key| key == "GT") {
                Some(index) => index,
                None => {
                    if let Some(col_err) = check_column_count_error(line, number_of_samples) {
                        return Err(col_err);
                    }
                    return Err("the FORMAT column has no GT field".to_string());
                }
            }
        };

        scratch.sample_genotypes.ploidies.reserve(number_of_samples);
        scratch.sample_genotypes.allele_indices.reserve(number_of_samples * 2);

        let mut sample_index = 0usize;
        if genotype_field_index == 0 {
            while let Some(sample_bytes) = next_tab_field(&mut rest, &mut done) {
                if sample_index >= number_of_samples {
                    return Err(check_column_count_error(line, number_of_samples).unwrap());
                }
                // Fast inline GT extraction for 3-byte diploid (`0/1:...`) and 1-byte haploid (`0:...`, `.:...`)
                let gt_bytes = if sample_bytes.len() >= 3
                    && (sample_bytes.len() == 3 || sample_bytes[3] == b':')
                    && (sample_bytes[1] == b'/' || sample_bytes[1] == b'|')
                    && (sample_bytes[0] == b'.' || sample_bytes[0].is_ascii_digit())
                    && (sample_bytes[2] == b'.' || sample_bytes[2].is_ascii_digit())
                {
                    &sample_bytes[..3]
                } else if !sample_bytes.is_empty()
                    && (sample_bytes.len() == 1 || sample_bytes[1] == b':')
                    && (sample_bytes[0] == b'.' || sample_bytes[0].is_ascii_digit())
                {
                    &sample_bytes[..1]
                } else {
                    match memchr::memchr(b':', sample_bytes) {
                        Some(colon) => &sample_bytes[..colon],
                        None => sample_bytes,
                    }
                };
                let (ploidy, carried) = match parse_genotype_bytes_into(
                    gt_bytes,
                    number_of_alleles,
                    &mut scratch.sample_genotypes.allele_indices,
                    &mut scratch.is_allele_carried,
                ) {
                    Ok(v) => v,
                    Err(error_message) => {
                        if let Some(col_err) = check_column_count_error(line, number_of_samples) {
                            return Err(col_err);
                        }
                        return Err(format!("sample {}: {}", sample_index + 1, error_message));
                    }
                };
                if ploidy != 2 {
                    scratch.sample_genotypes.all_diploid = false;
                }
                scratch.sample_genotypes.ploidies.push(ploidy);
                any_allele_carried |= carried;
                sample_index += 1;
            }
        } else {
            while let Some(sample_bytes) = next_tab_field(&mut rest, &mut done) {
                if sample_index >= number_of_samples {
                    return Err(check_column_count_error(line, number_of_samples).unwrap());
                }
                // Walk to the `genotype_field_index`-th colon-delimited subfield
                let mut subfield_rest = sample_bytes;
                let mut gt_bytes: &[u8] = b".";
                let mut current_field = 0usize;
                loop {
                    match memchr::memchr(b':', subfield_rest) {
                        Some(colon) => {
                            if current_field == genotype_field_index {
                                gt_bytes = &subfield_rest[..colon];
                                break;
                            }
                            subfield_rest = &subfield_rest[colon + 1..];
                            current_field += 1;
                        }
                        None => {
                            if current_field == genotype_field_index {
                                gt_bytes = subfield_rest;
                            }
                            break;
                        }
                    }
                }
                let (ploidy, carried) = match parse_genotype_bytes_into(
                    gt_bytes,
                    number_of_alleles,
                    &mut scratch.sample_genotypes.allele_indices,
                    &mut scratch.is_allele_carried,
                ) {
                    Ok(v) => v,
                    Err(error_message) => {
                        if let Some(col_err) = check_column_count_error(line, number_of_samples) {
                            return Err(col_err);
                        }
                        return Err(format!("sample {}: {}", sample_index + 1, error_message));
                    }
                };
                if ploidy != 2 {
                    scratch.sample_genotypes.all_diploid = false;
                }
                scratch.sample_genotypes.ploidies.push(ploidy);
                any_allele_carried |= carried;
                sample_index += 1;
            }
        }
        if sample_index != number_of_samples {
            return Err(check_column_count_error(line, number_of_samples).unwrap());
        }
    }

    Ok((tandem_repeat_id, any_allele_carried))
}

/// Parses a VCF record line.
///
/// Args:
///     line: the record line, without its line ending
///     number_of_samples: the number of samples in the `#CHROM` header line
///
/// Returns:
///     the record, or an error message saying what is missing or malformed
pub fn parse_trgt_vcf_record(line: &str, number_of_samples: usize) -> Result<TrgtVcfRecord, String> {
    let mut raw_alleles = Vec::new();
    let mut catalog_motifs = Vec::new();
    let mut scratch = VcfRecordParseScratch::default();
    let (tandem_repeat_id, _) =
        parse_trgt_vcf_record_borrowed(line, number_of_samples, &mut raw_alleles, &mut catalog_motifs, &mut scratch)?;
    let allele_sequences = raw_alleles.iter().map(|allele| allele.to_ascii_uppercase()).collect();
    let mut sample_genotypes = Vec::with_capacity(number_of_samples);
    let mut offset = 0usize;
    for &ploidy in &scratch.sample_genotypes.ploidies {
        let end = offset + ploidy as usize;
        let genotype = scratch.sample_genotypes.allele_indices[offset..end]
            .iter()
            .map(|&idx| if idx == MISSING_ALLELE_INDEX { None } else { Some(idx as usize) })
            .collect();
        sample_genotypes.push(genotype);
        offset = end;
    }
    Ok(TrgtVcfRecord {
        tandem_repeat_id: tandem_repeat_id.to_string(),
        catalog_motifs: catalog_motifs.into_iter().map(String::from).collect(),
        allele_sequences,
        sample_genotypes,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn diploid_unphased_and_phased_genotypes() {
        assert_eq!(parse_genotype("0/1", 2), Ok(vec![Some(0), Some(1)]));
        assert_eq!(parse_genotype("1|0", 2), Ok(vec![Some(1), Some(0)]));
        assert_eq!(parse_genotype("12/3", 13), Ok(vec![Some(12), Some(3)]));
    }

    #[test]
    fn haploid_genotype() {
        assert_eq!(parse_genotype("1", 2), Ok(vec![Some(1)]));
    }

    #[test]
    fn partial_genotypes_keep_the_missing_allele_in_its_place() {
        assert_eq!(parse_genotype("1/.", 2), Ok(vec![Some(1), None]));
        assert_eq!(parse_genotype(".|0", 2), Ok(vec![None, Some(0)]));
    }

    #[test]
    fn no_call_genotypes_keep_their_number_of_alleles() {
        assert_eq!(parse_genotype(".", 2), Ok(vec![None]));
        assert_eq!(parse_genotype("./.", 2), Ok(vec![None, None]));
        assert_eq!(parse_genotype(".|.", 2), Ok(vec![None, None]));
        assert_eq!(parse_genotype("././.", 2), Ok(vec![None, None, None]));
    }

    #[test]
    fn malformed_genotypes_and_out_of_range_allele_indices_are_errors() {
        assert!(parse_genotype("", 2).is_err());
        assert!(parse_genotype("A/1", 2).is_err());
        assert!(parse_genotype("0/2", 2).is_err());
    }

    #[test]
    fn record_with_alt_alleles_drops_the_padding_base_uppercases_and_finds_gt_by_name() {
        let line = "chr1\t100\t.\tTcagcag\tTCAG,TCAGCAGCAG\t.\t.\tTRID=1-100-106-CAG;END=106;MOTIFS=CAG;STRUC=x\t\
                    AL:GT\t3,6:0/1\t9:2\t.:.\t3:1/.";
        let record = parse_trgt_vcf_record(line, 4).unwrap();
        assert_eq!(record.tandem_repeat_id, "1-100-106-CAG");
        assert_eq!(record.catalog_motifs, vec!["CAG"]);
        assert_eq!(record.allele_sequences, vec![b"CAGCAG".to_vec(), b"CAG".to_vec(), b"CAGCAGCAG".to_vec()]);
        assert_eq!(
            record.sample_genotypes,
            vec![vec![Some(0), Some(1)], vec![Some(2)], vec![None], vec![Some(1), None]]
        );
    }

    #[test]
    fn record_without_alt_alleles_and_with_several_motifs() {
        let line = "chr1\t100\t.\tACAGCAGTTTT\t.\t.\t.\tTRID=VC1;END=110;MOTIFS=CAG,T\tGT\t0/0\t.";
        let record = parse_trgt_vcf_record(line, 2).unwrap();
        assert_eq!(record.catalog_motifs, vec!["CAG", "T"]);
        assert_eq!(record.allele_sequences, vec![b"CAGCAGTTTT".to_vec()]);
        assert_eq!(record.sample_genotypes, vec![vec![Some(0), Some(0)], vec![None]]);
    }

    #[test]
    fn a_sample_column_that_leaves_out_gt_is_a_haploid_no_call() {
        let line = "chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tAL:GT\t3";
        let record = parse_trgt_vcf_record(line, 1).unwrap();
        assert_eq!(record.sample_genotypes, vec![vec![None]]);
    }

    #[test]
    fn records_missing_required_parts_are_errors() {
        assert!(parse_trgt_vcf_record("chr1\t100\t.\tACAG\t.\t.\t.\tMOTIFS=CAG\tGT\t0/0", 1).is_err());
        assert!(parse_trgt_vcf_record("chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x\tGT\t0/0", 1).is_err());
        assert!(parse_trgt_vcf_record("chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tAL\t3", 1).is_err());
        assert!(parse_trgt_vcf_record("chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t0/0", 2).is_err());
        assert!(parse_trgt_vcf_record("chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t0/1", 1).is_err());
    }

    #[test]
    fn sample_names_come_from_the_columns_after_format() {
        assert_eq!(
            parse_sample_names_from_header_line("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tS1\tS2"),
            vec!["S1", "S2"]
        );
        assert_eq!(
            parse_sample_names_from_header_line("#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO"),
            Vec::<String>::new()
        );
    }

    #[test]
    fn empty_gt_or_colon_leading_sample_column_is_error() {
        assert!(parse_trgt_vcf_record("chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT:AL\t:3", 1).is_err());
        assert!(parse_trgt_vcf_record("chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT:AL\t0:1:2", 1).is_ok());
        assert_eq!(
            parse_trgt_vcf_record("chr1\t100\t.\tACAG\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT:AL\t0:1:2", 1)
                .unwrap()
                .sample_genotypes,
            vec![vec![Some(0)]]
        );
    }

    #[test]
    fn parallel_bgzf_reader_matches_plain_vcf_and_handles_concatenated_bgzf_and_plain_gzip() {
        use std::path::PathBuf;
        let data_dir = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("tests").join("data");
        let plain_bytes = std::fs::read(data_dir.join("small_trgt.vcf")).unwrap();
        let bgzf_bytes = std::fs::read(data_dir.join("small_trgt.vcf.gz")).unwrap();
        let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap());

        // Single BGZF file via open_vcf_for_reading_with_thread_pool
        let mut reader = open_vcf_for_reading_with_thread_pool(
            data_dir.join("small_trgt.vcf.gz").to_str().unwrap(),
            Some(Arc::clone(&pool)),
        )
        .unwrap();
        let mut decompressed = Vec::new();
        reader.read_to_end(&mut decompressed).unwrap();
        assert_eq!(decompressed, plain_bytes);

        // Concatenated BGZF (>64 blocks + empty EOF markers in the middle) followed by a plain gzip member
        let mut combined_compressed = Vec::new();
        let mut expected = Vec::new();
        for _ in 0..80 {
            combined_compressed.extend_from_slice(&bgzf_bytes);
            expected.extend_from_slice(&plain_bytes);
        }
        let mut plain_gz = flate2::write::GzEncoder::new(Vec::new(), flate2::Compression::default());
        io::Write::write_all(&mut plain_gz, b"TRAILING_PLAIN_GZIP\n").unwrap();
        combined_compressed.extend_from_slice(&plain_gz.finish().unwrap());
        expected.extend_from_slice(b"TRAILING_PLAIN_GZIP\n");

        let mut reader = decompress_if_gzip(Box::new(io::Cursor::new(combined_compressed)), Some(pool)).unwrap();
        let mut actual = Vec::new();
        reader.read_to_end(&mut actual).unwrap();
        assert_eq!(actual, expected);
    }
}
