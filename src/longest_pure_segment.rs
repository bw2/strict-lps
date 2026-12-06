//! Finding every copy of a motif in a sequence, counting the longest run of consecutive exact copies, and marking the
//! bases that the copies cover. All sequences and motifs passed to these functions must already be uppercase.

use crate::multiple_pattern_search::MultiplePatternSearcher;

/// Returns, for each prefix of `pattern`, the length of the longest proper prefix of that prefix that is also its
/// suffix. This is the table that the Knuth-Morris-Pratt search uses to continue after a mismatch.
///
/// Args:
///     pattern: the string to build the table for
///
/// Returns:
///     a vector with one length per prefix: entry `i` describes `pattern[..=i]`
pub fn compute_lengths_of_longest_prefix_that_is_also_a_suffix(pattern: &[u8]) -> Vec<usize> {
    let mut lengths = vec![0; pattern.len()];
    let mut current_length = 0;
    for position in 1..pattern.len() {
        while current_length > 0 && pattern[position] != pattern[current_length] {
            current_length = lengths[current_length - 1];
        }
        if pattern[position] == pattern[current_length] {
            current_length += 1;
        }
        lengths[position] = current_length;
    }
    lengths
}

/// Returns the start position of every occurrence of `pattern` in `sequence`, overlapping occurrences included, in
/// increasing order. Uses the Knuth-Morris-Pratt search, so the time grows with the sum of the two lengths, never
/// their product.
///
/// Args:
///     sequence: the sequence to search
///     pattern: the string to look for
///
/// Returns:
///     the 0-based start positions, empty if `pattern` is empty or doesn't occur
pub fn find_all_occurrence_start_positions(sequence: &[u8], pattern: &[u8]) -> Vec<usize> {
    let mut start_positions = Vec::new();
    if pattern.is_empty() || pattern.len() > sequence.len() {
        return start_positions;
    }
    let lengths_of_longest_prefix_that_is_also_a_suffix =
        compute_lengths_of_longest_prefix_that_is_also_a_suffix(pattern);
    let mut number_of_matched_pattern_bases = 0;
    for (position, &base) in sequence.iter().enumerate() {
        while number_of_matched_pattern_bases > 0 && pattern[number_of_matched_pattern_bases] != base {
            number_of_matched_pattern_bases =
                lengths_of_longest_prefix_that_is_also_a_suffix[number_of_matched_pattern_bases - 1];
        }
        if pattern[number_of_matched_pattern_bases] == base {
            number_of_matched_pattern_bases += 1;
        }
        if number_of_matched_pattern_bases == pattern.len() {
            start_positions.push(position + 1 - pattern.len());
            number_of_matched_pattern_bases =
                lengths_of_longest_prefix_that_is_also_a_suffix[number_of_matched_pattern_bases - 1];
        }
    }
    start_positions
}

/// Returns the largest number of consecutive copies among the given copy positions, where a copy at position `p`
/// continues the run of the copy at `p - motif_length`. It visits only the positions where the motif occurs: the run
/// that ends with the copy at a position is one longer than the run that ends with the copy one motif length earlier.
/// A second index walks forward through the same sorted positions to find that earlier copy.
///
/// Args:
///     copy_start_positions: start positions of the copies to consider, in increasing order
///     motif_length: the motif's length (at least 1)
///
/// Returns:
///     the number of copies in the longest run, 0 if there are no copies
pub fn compute_longest_run_of_consecutive_copies(copy_start_positions: &[usize], motif_length: usize) -> u32 {
    let mut run_length_ending_with_copy = Vec::with_capacity(copy_start_positions.len());
    let mut longest_run_length = 0;
    // Index of the first copy that could still be the copy just before a later copy
    let mut index_of_possible_previous_copy = 0;
    for &position in copy_start_positions {
        let mut run_length = 1;
        if position >= motif_length {
            let previous_copy_position = position - motif_length;
            // previous_copy_position is less than position, so this stops at or before the current copy
            while copy_start_positions[index_of_possible_previous_copy] < previous_copy_position {
                index_of_possible_previous_copy += 1;
            }
            if copy_start_positions[index_of_possible_previous_copy] == previous_copy_position {
                run_length = run_length_ending_with_copy[index_of_possible_previous_copy] + 1;
            }
        }
        run_length_ending_with_copy.push(run_length);
        longest_run_length = longest_run_length.max(run_length);
    }
    longest_run_length
}

/// Returns the strict longest pure segment (LPS) of a motif in a sequence: the largest number of consecutive exact
/// copies of the motif, starting at any position.
///
/// Args:
///     sequence: the uppercase sequence to search
///     motif: the uppercase motif
///
/// Returns:
///     the number of copies, 0 if the motif is empty or doesn't occur
pub fn compute_longest_pure_segment_repeat_count(sequence: &[u8], motif: &[u8]) -> u32 {
    compute_longest_run_of_consecutive_copies(&find_all_occurrence_start_positions(sequence, motif), motif.len())
}

/// Sets to true every base covered by one of the given copies of a motif. Copies may overlap.
///
/// Args:
///     is_marked: one entry per base of the sequence, updated in place
///     copy_start_positions: start positions of the copies, in increasing order
///     motif_length: the motif's length
pub fn mark_bases_covered_by_copies(is_marked: &mut [bool], copy_start_positions: &[usize], motif_length: usize) {
    // Copies come in increasing order, so each base is set at most once even when copies overlap
    let mut marked_up_to_position = 0;
    for &start_position in copy_start_positions {
        let end_position = start_position + motif_length;
        for entry in &mut is_marked[start_position.max(marked_up_to_position)..end_position] {
            *entry = true;
        }
        marked_up_to_position = marked_up_to_position.max(end_position);
    }
}

/// Returns the maximal stretches of unmarked bases.
///
/// Args:
///     is_marked: one entry per base
///
/// Returns:
///     (start, end) pairs, 0-based and end-exclusive, in increasing order
pub fn find_unmarked_stretches(is_marked: &[bool]) -> Vec<(usize, usize)> {
    let mut unmarked_stretches = Vec::new();
    let mut stretch_start = None;
    for (position, &marked) in is_marked.iter().enumerate() {
        match (marked, stretch_start) {
            (false, None) => stretch_start = Some(position),
            (true, Some(start_position)) => {
                unmarked_stretches.push((start_position, position));
                stretch_start = None;
            }
            _ => {}
        }
    }
    if let Some(start_position) = stretch_start {
        unmarked_stretches.push((start_position, is_marked.len()));
    }
    unmarked_stretches
}

/// Returns, for each of several units, its strict longest pure segment counting only copies that lie entirely in
/// unmarked bases: the largest number of consecutive exact copies, starting at any position, none of which covers a
/// marked base. All units are found in one pass over each unmarked stretch.
///
/// Args:
///     sequence: the uppercase sequence to search
///     unit_searcher: a searcher built from the uppercase units
///     unmarked_stretches: the output of find_unmarked_stretches for this sequence
///
/// Returns:
///     the number of copies for each unit, in the searcher's order, 0 for a unit with no copy in unmarked bases
pub fn compute_longest_pure_segment_repeat_counts_in_unmarked_stretches(
    sequence: &[u8],
    unit_searcher: &MultiplePatternSearcher,
    unmarked_stretches: &[(usize, usize)],
) -> Vec<u32> {
    let mut copy_start_positions_by_unit = vec![Vec::new(); unit_searcher.number_of_patterns()];
    for &(stretch_start, stretch_end) in unmarked_stretches {
        unit_searcher.find_all_occurrences_in_range(
            sequence,
            stretch_start,
            stretch_end,
            |unit_index, start_position| copy_start_positions_by_unit[unit_index].push(start_position),
        );
    }
    // A copy and the copy just before it touch, so when both lie in unmarked bases they lie in the same stretch, and
    // the copies of all stretches can be counted together
    copy_start_positions_by_unit
        .iter()
        .enumerate()
        .map(|(unit_index, copy_start_positions)| {
            compute_longest_run_of_consecutive_copies(copy_start_positions, unit_searcher.pattern_length(unit_index))
        })
        .collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    fn find_all_occurrence_start_positions_by_comparing_every_window(sequence: &[u8], pattern: &[u8]) -> Vec<usize> {
        if pattern.is_empty() || pattern.len() > sequence.len() {
            return Vec::new();
        }
        (0..=sequence.len() - pattern.len())
            .filter(|&position| &sequence[position..position + pattern.len()] == pattern)
            .collect()
    }

    #[test]
    fn occurrences_include_overlapping_copies_and_match_a_window_by_window_search() {
        assert_eq!(find_all_occurrence_start_positions(b"ATATATA", b"ATA"), vec![0, 2, 4]);
        assert_eq!(find_all_occurrence_start_positions(b"AAAA", b"AA"), vec![0, 1, 2]);
        assert_eq!(find_all_occurrence_start_positions(b"ACGT", b""), Vec::<usize>::new());
        assert_eq!(find_all_occurrence_start_positions(b"AC", b"ACG"), Vec::<usize>::new());
        let sequence = b"AABAABAAABAABAABAAABAAAAB";
        for pattern in [&b"AAB"[..], b"AABAA", b"ABA", b"AAAB", b"B", b"AABAABAAAB"] {
            assert_eq!(
                find_all_occurrence_start_positions(sequence, pattern),
                find_all_occurrence_start_positions_by_comparing_every_window(sequence, pattern),
                "pattern {}",
                String::from_utf8_lossy(pattern)
            );
        }
    }

    #[test]
    fn strict_count_is_zero_when_the_motif_does_not_occur_and_one_for_a_single_copy() {
        assert_eq!(compute_longest_pure_segment_repeat_count(b"GGGGG", b"CAG"), 0);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"GGCAGGG", b"CAG"), 1);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"", b"CAG"), 0);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"CAGCAG", b""), 0);
    }

    #[test]
    fn strict_count_finds_the_longest_run_starting_at_any_position() {
        assert_eq!(compute_longest_pure_segment_repeat_count(b"TCAGCAGTTCAGCAGCAGCAGT", b"CAG"), 4);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"AGCAGCAG", b"CAG"), 2);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"GAAAAAG", b"A"), 5);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"CAGCAGCATCAGCAGCAGCAGCAGCAG", b"CAG"), 6);
    }

    #[test]
    fn strict_count_handles_self_overlapping_motifs() {
        // ATATA occurs at 0, 2, 4, 9 and 14. The copies at 4, 9 and 14 are consecutive, so the count is 3. Leftmost
        // non-overlapping matching takes the copy at 0, misses the one at 4, and finds only 2 consecutive copies.
        assert_eq!(compute_longest_pure_segment_repeat_count(b"ATATATATAATATAATATA", b"ATATA"), 3);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"ATATATATA", b"ATATA"), 1);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"ATATAATATA", b"ATATA"), 2);
        assert_eq!(compute_longest_pure_segment_repeat_count(b"AAAAAAA", b"AA"), 3);
    }

    #[test]
    fn strict_count_does_not_join_runs_across_an_interruption() {
        // trgt-lps 0.11.0 gives 50 for this allele, joining the two runs across the CCTT
        let sequence = [b"CCCTT".repeat(25), b"CCTT".to_vec(), b"CCCTT".repeat(25)].concat();
        assert_eq!(compute_longest_pure_segment_repeat_count(&sequence, b"CCCTT"), 25);
        let sequence_with_a_longer_second_run = [b"CCCTT".repeat(25), b"CCTT".to_vec(), b"CCCTT".repeat(26)].concat();
        assert_eq!(compute_longest_pure_segment_repeat_count(&sequence_with_a_longer_second_run, b"CCCTT"), 26);
    }

    #[test]
    fn marking_covers_every_base_of_every_copy_including_overlapping_copies_and_single_copies() {
        let sequence = b"GATATATGCAGTT";
        let mut is_marked = vec![false; sequence.len()];
        // ATA occurs at 1 and 3 (overlapping), covering positions 1 to 5
        mark_bases_covered_by_copies(&mut is_marked, &find_all_occurrence_start_positions(sequence, b"ATA"), 3);
        // A single copy of CAG at 8 is marked too
        mark_bases_covered_by_copies(&mut is_marked, &find_all_occurrence_start_positions(sequence, b"CAG"), 3);
        let expected_is_marked: Vec<bool> =
            [0, 1, 1, 1, 1, 1, 0, 0, 1, 1, 1, 0, 0].iter().map(|&value| value == 1).collect();
        assert_eq!(is_marked, expected_is_marked);
        assert_eq!(find_unmarked_stretches(&is_marked), vec![(0, 1), (6, 8), (11, 13)]);
    }

    #[test]
    fn unmarked_stretches() {
        assert_eq!(find_unmarked_stretches(&[]), vec![]);
        assert_eq!(find_unmarked_stretches(&[true, true]), vec![]);
        assert_eq!(find_unmarked_stretches(&[false, false]), vec![(0, 2)]);
        assert_eq!(
            find_unmarked_stretches(&[false, true, true, false, false, true, false]),
            vec![(0, 1), (3, 5), (6, 7)]
        );
    }

    #[test]
    fn marking_with_overlapping_copies_of_a_self_overlapping_motif() {
        let sequence = b"CAAAAAC";
        let mut is_marked = vec![false; sequence.len()];
        mark_bases_covered_by_copies(&mut is_marked, &find_all_occurrence_start_positions(sequence, b"AAA"), 3);
        assert_eq!(is_marked, vec![false, true, true, true, true, true, false]);
    }

    #[test]
    fn counts_in_unmarked_stretches_skip_copies_that_touch_a_marked_base() {
        let sequence = b"CCCCCCAGAGAG";
        let units = vec![b"C".to_vec(), b"CC".to_vec(), b"CCCC".to_vec(), b"G".to_vec(), b"AG".to_vec(), b"T".to_vec()];
        let unit_searcher = MultiplePatternSearcher::new(&units);
        let is_marked = [false, false, false, true, false, false, false, false, false, false, false, true];
        let unmarked_stretches = find_unmarked_stretches(&is_marked);
        assert_eq!(
            compute_longest_pure_segment_repeat_counts_in_unmarked_stretches(
                sequence,
                &unit_searcher,
                &unmarked_stretches
            ),
            vec![3, 1, 0, 1, 2, 0]
        );
        assert_eq!(
            compute_longest_pure_segment_repeat_counts_in_unmarked_stretches(sequence, &unit_searcher, &[]),
            vec![0; units.len()]
        );
        // With nothing marked, the counts equal the strict counts
        assert_eq!(
            compute_longest_pure_segment_repeat_counts_in_unmarked_stretches(
                sequence,
                &unit_searcher,
                &[(0, sequence.len())]
            ),
            units.iter().map(|unit| compute_longest_pure_segment_repeat_count(sequence, unit)).collect::<Vec<u32>>()
        );
    }

    /// Counts consecutive copies from every start position, the slowest and plainest way.
    fn compute_longest_pure_segment_repeat_count_from_every_start_position(sequence: &[u8], motif: &[u8]) -> u32 {
        let mut longest_run_length = 0;
        for start_position in 0..sequence.len() {
            let mut run_length = 0;
            while sequence[start_position + run_length * motif.len()..].starts_with(motif) {
                run_length += 1;
            }
            longest_run_length = longest_run_length.max(run_length as u32);
        }
        longest_run_length
    }

    #[test]
    fn strict_count_matches_counting_from_every_start_position() {
        // Every sequence over A and C up to 12 bases long, with motifs including self-overlapping ones
        for sequence_length in 0..=12 {
            for number in 0..(1usize << sequence_length) {
                let sequence: Vec<u8> = (0..sequence_length).map(|index| b"AC"[(number >> index) & 1]).collect();
                for motif in [&b"A"[..], b"AC", b"AA", b"ACA", b"AAC", b"ACAC", b"ACACA", b"AACAA"] {
                    assert_eq!(
                        compute_longest_pure_segment_repeat_count(&sequence, motif),
                        compute_longest_pure_segment_repeat_count_from_every_start_position(&sequence, motif),
                        "sequence {} motif {}",
                        String::from_utf8_lossy(&sequence),
                        String::from_utf8_lossy(motif)
                    );
                }
            }
        }
    }
}
