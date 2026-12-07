//! Computing the output rows of one VCF record: a row per catalog motif, then a row per discovered repeat unit.

use std::collections::BTreeSet;
use std::fmt::Write;

use crate::longest_pure_segment::{
    compute_longest_pure_segment_repeat_counts_in_unmarked_stretches, compute_longest_run_of_consecutive_copies,
    find_all_occurrence_start_positions, find_unmarked_stretches, mark_bases_covered_by_copies,
};
use crate::multiple_pattern_search::MultiplePatternSearcher;
use crate::repeat_unit_discovery::discover_repeat_runs_greedily;
use crate::vcf_reading::{SampleGenotype, TrgtVcfRecord};

/// Returns the output header line: `trid`, `motif`, then the sample names, ending with a newline.
///
/// Args:
///     sample_names: the VCF's sample names in order
///
/// Returns:
///     the header line
pub fn format_header_line(sample_names: &[String]) -> String {
    let mut header_line = String::from("trid\tmotif");
    for sample_name in sample_names {
        header_line.push('\t');
        header_line.push_str(sample_name);
    }
    header_line.push('\n');
    header_line
}

/// Appends one sample's value: the values of its alleles in GT order joined by ",", with "." for a missing allele,
/// like trgt-lps 0.11.0. So a diploid no-call (`./.`) gives ".,." and a haploid one (`.`) gives ".".
///
/// Args:
///     output: the text to append to
///     sample_genotype: the sample's genotype
///     repeat_count_by_allele_index: the value of each allele of the record (REF first)
pub fn append_sample_value(
    output: &mut String,
    sample_genotype: &SampleGenotype,
    repeat_count_by_allele_index: &[u32],
) {
    for (position_in_genotype, allele_index) in sample_genotype.iter().enumerate() {
        if position_in_genotype > 0 {
            output.push(',');
        }
        match allele_index {
            Some(allele_index) => write!(output, "{}", repeat_count_by_allele_index[*allele_index]).unwrap(),
            None => output.push('.'),
        }
    }
}

/// Appends one output row: the TRID, the motif, then one value per sample, ending with a newline.
fn append_output_row(
    output: &mut String,
    tandem_repeat_id: &str,
    motif: &str,
    sample_genotypes: &[SampleGenotype],
    repeat_count_by_allele_index: &[u32],
) {
    output.push_str(tandem_repeat_id);
    output.push('\t');
    output.push_str(motif);
    for sample_genotype in sample_genotypes {
        output.push('\t');
        append_sample_value(output, sample_genotype, repeat_count_by_allele_index);
    }
    output.push('\n');
}

/// Returns, for each allele of the record, whether any sample's genotype includes it.
fn find_alleles_carried_by_any_sample(record: &TrgtVcfRecord) -> Vec<bool> {
    let mut is_allele_carried = vec![false; record.allele_sequences.len()];
    for allele_index in record.sample_genotypes.iter().flatten().flatten() {
        is_allele_carried[*allele_index] = true;
    }
    is_allele_carried
}

/// Computes the output rows of one record.
///
/// A record in which no sample has a called allele gets no rows, like in trgt-lps 0.11.0. Otherwise, for each allele
/// that some sample carries:
/// 1. the strict LPS of each catalog motif (INFO/MOTIFS);
/// 2. unless `only_known_motifs` is set, the marking of every base covered by a copy of any catalog motif, and
///    the greedy search for repeat units in the unmarked bases.
///
/// The rows are one per catalog motif in INFO/MOTIFS order, then, unless `only_known_motifs` is set, one per
/// discovered unit (the union over all carried alleles, leaving out units equal to a catalog motif), sorted by unit
/// length and then by the unit itself. A discovered unit's value in an allele is its strict LPS counting only copies
/// that lie entirely in bases no catalog motif copy covers.
///
/// Args:
///     record: the parsed record
///     only_known_motifs: write only the catalog motif rows and skip the marking and the search
///
/// Returns:
///     the rows, each ending with a newline, or an empty string if no sample has a called allele
pub fn compute_output_rows_for_record(record: &TrgtVcfRecord, only_known_motifs: bool) -> String {
    let is_allele_carried = find_alleles_carried_by_any_sample(record);
    if !is_allele_carried.contains(&true) {
        return String::new();
    }
    let uppercase_catalog_motifs: Vec<Vec<u8>> =
        record.catalog_motifs.iter().map(|motif| motif.as_bytes().to_ascii_uppercase()).collect();
    let number_of_alleles = record.allele_sequences.len();

    // Alleles that no sample carries keep a value of 0, which is never printed
    let mut repeat_count_by_catalog_motif_and_allele_index =
        vec![vec![0u32; number_of_alleles]; record.catalog_motifs.len()];
    let mut unmarked_stretches_by_allele_index = vec![Vec::new(); number_of_alleles];
    let mut discovered_units = BTreeSet::new();
    for (allele_index, allele_sequence) in record.allele_sequences.iter().enumerate() {
        if !is_allele_carried[allele_index] {
            continue;
        }
        let mut is_marked_by_catalog_motif_copy =
            vec![false; if only_known_motifs { 0 } else { allele_sequence.len() }];
        for (motif_index, motif) in uppercase_catalog_motifs.iter().enumerate() {
            let copy_start_positions = find_all_occurrence_start_positions(allele_sequence, motif);
            repeat_count_by_catalog_motif_and_allele_index[motif_index][allele_index] =
                compute_longest_run_of_consecutive_copies(&copy_start_positions, motif.len());
            if !only_known_motifs {
                mark_bases_covered_by_copies(&mut is_marked_by_catalog_motif_copy, &copy_start_positions, motif.len());
            }
        }
        if only_known_motifs {
            continue;
        }
        let unmarked_stretches = find_unmarked_stretches(&is_marked_by_catalog_motif_copy);
        for discovered_run in discover_repeat_runs_greedily(allele_sequence, &unmarked_stretches) {
            discovered_units.insert(
                allele_sequence
                    [discovered_run.start_position..discovered_run.start_position + discovered_run.unit_length]
                    .to_vec(),
            );
        }
        unmarked_stretches_by_allele_index[allele_index] = unmarked_stretches;
    }

    let mut output_rows = String::new();
    for (motif, repeat_count_by_allele_index) in
        record.catalog_motifs.iter().zip(&repeat_count_by_catalog_motif_and_allele_index)
    {
        append_output_row(
            &mut output_rows,
            &record.tandem_repeat_id,
            motif,
            &record.sample_genotypes,
            repeat_count_by_allele_index,
        );
    }
    if only_known_motifs {
        return output_rows;
    }

    // Since every copy of a catalog motif is marked before the search, the search can't currently find a unit equal
    // to one; this filter keeps that rule explicit
    let mut discovered_units_to_report: Vec<Vec<u8>> =
        discovered_units.into_iter().filter(|unit| !uppercase_catalog_motifs.contains(unit)).collect();
    // Most records have no discovered units, and then there is nothing to count in the alleles
    if discovered_units_to_report.is_empty() {
        return output_rows;
    }
    discovered_units_to_report.sort_by(|unit1, unit2| unit1.len().cmp(&unit2.len()).then_with(|| unit1.cmp(unit2)));
    let unit_searcher = MultiplePatternSearcher::new(&discovered_units_to_report);
    let mut repeat_count_by_unit_and_allele_index =
        vec![vec![0u32; number_of_alleles]; discovered_units_to_report.len()];
    for (allele_index, allele_sequence) in record.allele_sequences.iter().enumerate() {
        if !is_allele_carried[allele_index] {
            continue;
        }
        let repeat_count_by_unit = compute_longest_pure_segment_repeat_counts_in_unmarked_stretches(
            allele_sequence,
            &unit_searcher,
            &unmarked_stretches_by_allele_index[allele_index],
        );
        for (unit_index, repeat_count) in repeat_count_by_unit.into_iter().enumerate() {
            repeat_count_by_unit_and_allele_index[unit_index][allele_index] = repeat_count;
        }
    }
    for (unit, repeat_count_by_allele_index) in
        discovered_units_to_report.iter().zip(&repeat_count_by_unit_and_allele_index)
    {
        append_output_row(
            &mut output_rows,
            &record.tandem_repeat_id,
            &String::from_utf8_lossy(unit),
            &record.sample_genotypes,
            repeat_count_by_allele_index,
        );
    }
    output_rows
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::vcf_reading::parse_trgt_vcf_record;

    fn format_sample_value(sample_genotype: &SampleGenotype, repeat_count_by_allele_index: &[u32]) -> String {
        let mut output = String::new();
        append_sample_value(&mut output, sample_genotype, repeat_count_by_allele_index);
        output
    }

    #[test]
    fn sample_values_follow_the_genotype_order() {
        let repeat_count_by_allele_index = [13, 16, 3];
        assert_eq!(format_sample_value(&vec![Some(0), Some(1)], &repeat_count_by_allele_index), "13,16");
        assert_eq!(format_sample_value(&vec![Some(1), Some(0)], &repeat_count_by_allele_index), "16,13");
        assert_eq!(format_sample_value(&vec![Some(2), None], &repeat_count_by_allele_index), "3,.");
        assert_eq!(format_sample_value(&vec![None, Some(2)], &repeat_count_by_allele_index), ".,3");
        assert_eq!(format_sample_value(&vec![Some(1)], &repeat_count_by_allele_index), "16");
    }

    #[test]
    fn a_no_call_gives_one_dot_per_allele() {
        assert_eq!(format_sample_value(&vec![None, None], &[13, 16]), ".,.");
        assert_eq!(format_sample_value(&vec![None], &[13, 16]), ".");
        assert_eq!(format_sample_value(&vec![None, None, None], &[13, 16]), ".,.,.");
    }

    #[test]
    fn header_line_lists_the_samples_in_order() {
        assert_eq!(format_header_line(&["S2".to_string(), "S1".to_string()]), "trid\tmotif\tS2\tS1\n");
        assert_eq!(format_header_line(&[]), "trid\tmotif\n");
    }

    #[test]
    fn catalog_rows_come_in_motifs_order_and_discovered_rows_are_sorted_by_length_then_string() {
        // REF: CAG x4 then GT x6 then A x10. ALT: CAG x6. GT x6 is found first (12 bases against 10), but the row of
        // the shorter unit A comes first.
        let reference_allele = format!("T{}{}{}", "CAG".repeat(4), "GT".repeat(6), "A".repeat(10));
        let alternate_allele = format!("T{}", "CAG".repeat(6));
        let line = format!(
            "chr1\t100\t.\t{}\t{}\t.\t.\tTRID=locus1;MOTIFS=CAG,TTTTTTTTTT\tGT\t0/1\t1\t.",
            reference_allele, alternate_allele
        );
        let record = parse_trgt_vcf_record(&line, 3).unwrap();
        assert_eq!(
            compute_output_rows_for_record(&record, false),
            "locus1\tCAG\t4,6\t6\t.\n\
             locus1\tTTTTTTTTTT\t0,0\t0\t.\n\
             locus1\tA\t10,0\t0\t.\n\
             locus1\tGT\t6,0\t0\t.\n"
        );
        assert_eq!(
            compute_output_rows_for_record(&record, true),
            "locus1\tCAG\t4,6\t6\t.\nlocus1\tTTTTTTTTTT\t0,0\t0\t.\n"
        );
    }

    #[test]
    fn a_unit_equal_to_a_catalog_motif_in_any_case_gets_no_discovered_row() {
        // The allele is CAG x3 then G x10. With only CAG in the catalog, the 10 G's after the last CAG copy are
        // unmarked, so G is discovered with the value 10 (the G that ends the last CAG copy is marked).
        let line = format!("chr1\t100\t.\tT{}{}\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t0", "CAG".repeat(3), "G".repeat(10));
        let record = parse_trgt_vcf_record(&line, 1).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "x\tCAG\t3\nx\tG\t10\n");
        // With the catalog motif g (compared in uppercase), every G is marked, and G gets only its catalog row, with
        // the strict count 11 that includes the G of the last CAG copy
        let line_where_g_is_a_catalog_motif =
            format!("chr1\t100\t.\tT{}{}\t.\t.\t.\tTRID=x;MOTIFS=CAG,g\tGT\t0", "CAG".repeat(3), "G".repeat(10));
        let record = parse_trgt_vcf_record(&line_where_g_is_a_catalog_motif, 1).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "x\tCAG\t3\nx\tg\t11\n");
    }

    #[test]
    fn discovered_unit_values_count_only_bases_outside_catalog_motif_copies() {
        // At a CCCTT locus, a run of 9 C's interrupts the CCCTT copies. The next copy starts with CCC, so the C's
        // run 12 long in the sequence, but the unit C's value is 9: the CCC inside the CCCTT copy is marked.
        let reference_allele = format!("A{}CCCCCCCCC{}", "CCCTT".repeat(5), "CCCTT".repeat(5));
        let alternate_allele = format!("A{}", "CCCTT".repeat(10));
        let line =
            format!("chr1\t100\t.\t{}\t{}\t.\t.\tTRID=x;MOTIFS=CCCTT\tGT\t0/1", reference_allele, alternate_allele);
        let record = parse_trgt_vcf_record(&line, 1).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "x\tCCCTT\t5,10\nx\tC\t9,0\n");
    }

    #[test]
    fn discovered_unit_values_can_be_below_the_discovery_thresholds_in_other_alleles() {
        // GT x5 is discovered in the REF allele; the ALT allele has GT x2 and the second sample's allele none
        let line = format!(
            "chr1\t100\t.\tA{}{}\tA{}GTGTAA,A{}\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t0/1\t2",
            "CAG".repeat(3),
            "GT".repeat(5),
            "CAG".repeat(3),
            "CAG".repeat(3)
        );
        let record = parse_trgt_vcf_record(&line, 2).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "x\tCAG\t3,3\t3\nx\tGT\t5,2\t0\n");
    }

    #[test]
    fn a_record_in_which_no_sample_has_a_called_allele_gets_no_rows_in_either_mode() {
        // Every sample is a no-call, so neither catalog motif gets a row
        let line = format!(
            "chr1\t100\t.\tT{}\tT{}\t.\t.\tTRID=x;MOTIFS=CAG,AG\tGT\t./.\t.\t.|.",
            "CAG".repeat(3),
            "CAG".repeat(2)
        );
        let record = parse_trgt_vcf_record(&line, 3).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "");
        assert_eq!(compute_output_rows_for_record(&record, true), "");

        // A record of a VCF without samples gets no rows either
        let line_without_samples = format!("chr1\t100\t.\tT{}\t.\t.\t.\tTRID=x;MOTIFS=CAG", "CAG".repeat(3));
        let record = parse_trgt_vcf_record(&line_without_samples, 0).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "");
        assert_eq!(compute_output_rows_for_record(&record, true), "");
    }

    #[test]
    fn one_called_allele_in_one_sample_is_enough_for_a_record_to_get_rows() {
        let line = format!("chr1\t100\t.\tT{}\t.\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t./.\t.\t./0", "CAG".repeat(3));
        let record = parse_trgt_vcf_record(&line, 3).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "x\tCAG\t.,.\t.\t.,3\n");
        assert_eq!(compute_output_rows_for_record(&record, true), "x\tCAG\t.,.\t.\t.,3\n");
    }

    #[test]
    fn alleles_that_no_sample_carries_are_not_searched() {
        // Only the ALT allele is carried, so the A x10 in the REF allele is not discovered
        let line = format!(
            "chr1\t100\t.\tT{}{}\tT{}\t.\t.\tTRID=x;MOTIFS=CAG\tGT\t1/1",
            "CAG".repeat(3),
            "A".repeat(10),
            "CAG".repeat(4)
        );
        let record = parse_trgt_vcf_record(&line, 1).unwrap();
        assert_eq!(compute_output_rows_for_record(&record, false), "x\tCAG\t4,4\n");
    }
}
