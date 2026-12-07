//! Opening a TRGT VCF (plain text, gzip or bgzip; local, gs:// or s3://) and parsing its header and records.

use std::fs::File;
use std::io::{self, BufRead, BufReader, Read};

use flate2::read::MultiGzDecoder;

use crate::cloud_storage_reading::{is_cloud_storage_url, open_cloud_storage_object_for_reading};

/// The first two bytes of every gzip file, bgzip included.
const GZIP_MAGIC_BYTES: [u8; 2] = [0x1f, 0x8b];

const READ_BUFFER_SIZE_IN_BYTES: usize = 1 << 20;

/// One sample's genotype (the GT FORMAT field): the allele indices in GT order (0 for REF, 1 for the first ALT
/// allele, and so on), None for a missing allele. For example `[Some(0), Some(1)]` for `0/1`, `[Some(1), None]` for
/// `1/.`, `[None, None]` for the diploid no-call `./.` and `[None]` for the haploid no-call `.`.
pub type SampleGenotype = Vec<Option<usize>>;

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
    let file: Box<dyn Read> = if is_cloud_storage_url(path_or_url) {
        Box::new(open_cloud_storage_object_for_reading(path_or_url)?)
    } else {
        Box::new(File::open(path_or_url).map_err(|error| format!("could not open {}: {}", path_or_url, error))?)
    };
    decompress_if_gzip(file).map_err(|error| format!("could not read {}: {}", path_or_url, error))
}

/// Returns a buffered reader of a file's uncompressed text, decompressing it if it starts with the gzip magic bytes.
fn decompress_if_gzip(mut file: Box<dyn Read>) -> io::Result<Box<dyn BufRead>> {
    let mut first_bytes = Vec::with_capacity(GZIP_MAGIC_BYTES.len());
    (&mut file).take(GZIP_MAGIC_BYTES.len() as u64).read_to_end(&mut first_bytes)?;
    let is_gzip = first_bytes == GZIP_MAGIC_BYTES;
    // The bytes already read go back in front of the rest, since a pipe or a download can't be rewound
    let whole_file = io::Cursor::new(first_bytes).chain(file);
    if is_gzip {
        Ok(Box::new(BufReader::with_capacity(
            READ_BUFFER_SIZE_IN_BYTES,
            MultiGzDecoder::new(BufReader::with_capacity(READ_BUFFER_SIZE_IN_BYTES, whole_file)),
        )))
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

/// Returns an allele's sequence without its first base and in uppercase. TRGT VCF alleles start with one padding
/// base: POS is the base before the repeat.
fn remove_padding_base_and_uppercase(allele_text: &str) -> Vec<u8> {
    allele_text.as_bytes().get(1..).unwrap_or(&[]).to_ascii_uppercase()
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
    let fields: Vec<&str> = line.split('\t').collect();
    let number_of_sample_columns = fields.len().saturating_sub(9);
    if fields.len() < 8 || number_of_sample_columns != number_of_samples {
        return Err(format!(
            "expected {} columns ({} samples) but found {}",
            if number_of_samples == 0 { 8 } else { 9 + number_of_samples },
            number_of_samples,
            fields.len()
        ));
    }

    let mut allele_sequences = vec![remove_padding_base_and_uppercase(fields[3])];
    if fields[4] != "." {
        allele_sequences.extend(fields[4].split(',').map(remove_padding_base_and_uppercase));
    }

    let mut tandem_repeat_id = None;
    let mut catalog_motifs = None;
    for info_entry in fields[7].split(';') {
        if let Some(value) = info_entry.strip_prefix("TRID=") {
            tandem_repeat_id = Some(value.to_string());
        } else if let Some(value) = info_entry.strip_prefix("MOTIFS=") {
            catalog_motifs = Some(value.split(',').map(String::from).collect());
        }
    }
    let tandem_repeat_id = tandem_repeat_id.ok_or("the INFO column has no TRID")?;
    let catalog_motifs = catalog_motifs.ok_or("the INFO column has no MOTIFS")?;

    let mut sample_genotypes = Vec::with_capacity(number_of_samples);
    if number_of_samples > 0 {
        let genotype_field_index =
            fields[8].split(':').position(|key| key == "GT").ok_or("the FORMAT column has no GT field")?;
        for (sample_index, sample_column) in fields[9..].iter().enumerate() {
            // The VCF format lets a sample column leave out trailing fields, which then count as missing
            let genotype_text = sample_column.split(':').nth(genotype_field_index).unwrap_or(".");
            let sample_genotype = parse_genotype(genotype_text, allele_sequences.len())
                .map_err(|error_message| format!("sample {}: {}", sample_index + 1, error_message))?;
            sample_genotypes.push(sample_genotype);
        }
    }

    Ok(TrgtVcfRecord { tandem_repeat_id, catalog_motifs, allele_sequences, sample_genotypes })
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
}
