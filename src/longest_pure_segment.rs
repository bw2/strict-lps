//! Finding every copy of a motif in a sequence, counting the longest run of consecutive exact copies, and marking the
//! bases that the copies cover. All sequences and motifs passed to these functions must already be uppercase.

use memchr::memmem;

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
        let fill_start = start_position.max(marked_up_to_position);
        if fill_start < end_position {
            is_marked[fill_start..end_position].fill(true);
            marked_up_to_position = end_position;
        }
    }
}

/// Reusable scratch buffers for streaming strict-LPS counting without allocating match position lists.
#[derive(Default)]
pub struct StreamingPhaseScratch {
    last_end_by_phase: Vec<usize>,
    run_length_by_phase: Vec<u32>,
    phase_offsets_by_unit: Vec<usize>,
}

/// A precompiled searcher for one uppercase motif, built once per record and reused across every allele.
///
/// Fuses searching, strict-LPS run counting, and optional base marking into a single streaming pass with zero
/// per-occurrence heap allocations:
/// - 1-byte motifs use SIMD `memchr` + tight run counting.
/// - Non-self-overlapping motifs (`lps[m - 1] == 0`, ~90% of TR motifs) use SIMD `memmem` + direct copy-by-copy runs.
/// - Self-overlapping motifs use SIMD `memmem` to skip gaps and KMP + `O(m)` phase arrays across overlapping regions,
///   preserving strict `O(N)` worst-case time.
pub struct PreparedMotifSearcher<'a> {
    motif: &'a [u8],
    /// Minimum shift between overlapping copies (`motif.len() - lps[motif.len() - 1]`).
    minimum_shift: usize,
    /// KMP failure table, populated only when `motif.len() > 1` and the motif can overlap itself.
    kmp_lps: Vec<usize>,
    /// SIMD substring finder, populated when `motif.len() > 1`.
    finder: Option<memmem::Finder<'a>>,
}

impl<'a> PreparedMotifSearcher<'a> {
    pub fn new(motif: &'a [u8]) -> Self {
        let m = motif.len();
        if m <= 1 {
            return Self { motif, minimum_shift: m, kmp_lps: Vec::new(), finder: None };
        }
        let kmp_lps = compute_lengths_of_longest_prefix_that_is_also_a_suffix(motif);
        let minimum_shift = m - kmp_lps[m - 1];
        let finder = Some(memmem::Finder::new(motif));
        if minimum_shift == m {
            // Non-self-overlapping motif never needs the KMP table during search
            Self { motif, minimum_shift, kmp_lps: Vec::new(), finder }
        } else {
            Self { motif, minimum_shift, kmp_lps, finder }
        }
    }

    pub fn motif_len(&self) -> usize {
        self.motif.len()
    }

    /// Returns `Some(copy_count)` if `sequence` is non-empty and consists entirely of exact consecutive copies of
    /// `self.motif`. When true, `copy_count` is guaranteed to equal the strict LPS and every base is covered.
    #[inline]
    pub fn exact_full_repeat_copy_count(&self, sequence: &[u8]) -> Option<u32> {
        let m = self.motif.len();
        let len = sequence.len();
        if m == 0 || len == 0 || len % m != 0 {
            return None;
        }
        if &sequence[..m] == self.motif && sequence[..len - m] == sequence[m..] {
            Some((len / m) as u32)
        } else {
            None
        }
    }

    /// Computes the strict LPS of `self.motif` in `sequence`, and if `is_marked` is `Some`, sets to `true` every base
    /// covered by any copy of `self.motif`.
    pub fn compute_lps_and_optionally_mark(
        &self,
        sequence: &[u8],
        mut is_marked: Option<&mut [bool]>,
        scratch: &mut StreamingPhaseScratch,
    ) -> u32 {
        let m = self.motif.len();
        if m == 0 || m > sequence.len() {
            return 0;
        }
        if m == 1 {
            let target = self.motif[0];
            let mut pos = 0usize;
            let mut longest_run = 0u32;
            while pos < sequence.len() {
                let Some(offset) = memchr::memchr(target, &sequence[pos..]) else {
                    break;
                };
                let start = pos + offset;
                let mut end = start + 1;
                while end < sequence.len() && sequence[end] == target {
                    end += 1;
                }
                let run_length = (end - start) as u32;
                if run_length > longest_run {
                    longest_run = run_length;
                }
                if let Some(ref mut marked) = is_marked {
                    marked[start..end].fill(true);
                }
                // sequence[end] != target (or end == sequence.len()), so the next match can't start before end + 1
                pos = end + 1;
            }
            return longest_run;
        }

        let finder = self.finder.as_ref().unwrap();
        if self.minimum_shift == m {
            // Copies cannot overlap, so every run is a contiguous chain of adjacent matches
            let mut pos = 0usize;
            let mut longest_run = 0u32;
            while pos + m <= sequence.len() {
                let Some(offset) = finder.find(&sequence[pos..]) else {
                    break;
                };
                let run_start = pos + offset;
                let mut run_end = run_start + m;
                let mut run_copies = 1u32;
                while run_end + m <= sequence.len() && &sequence[run_end..run_end + m] == self.motif {
                    run_end += m;
                    run_copies += 1;
                }
                if run_copies > longest_run {
                    longest_run = run_copies;
                }
                if let Some(ref mut marked) = is_marked {
                    marked[run_start..run_end].fill(true);
                }
                // No copy can overlap [run_end - m..run_end), and run_end itself didn't match
                pos = run_end + 1;
            }
            return longest_run;
        }

        // Self-overlapping motif: SIMD `memmem` skips non-matching spans; once a match is found, KMP continues while
        // `matched > 0` and streams occurrences into an O(m) phase table.
        scratch.last_end_by_phase.clear();
        scratch.last_end_by_phase.resize(m, usize::MAX);
        scratch.run_length_by_phase.clear();
        scratch.run_length_by_phase.resize(m, 0);

        let last_end_by_phase = &mut scratch.last_end_by_phase;
        let run_length_by_phase = &mut scratch.run_length_by_phase;
        let mut marked_up_to = 0usize;
        let mut longest_run = 0u32;

        let mut record_match = |start_position: usize| {
            let phase = start_position % m;
            let run_length =
                if last_end_by_phase[phase] == start_position { run_length_by_phase[phase] + 1 } else { 1 };
            let end_position = start_position + m;
            last_end_by_phase[phase] = end_position;
            run_length_by_phase[phase] = run_length;
            if run_length > longest_run {
                longest_run = run_length;
            }
            if let Some(ref mut marked) = is_marked {
                let fill_start = start_position.max(marked_up_to);
                if fill_start < end_position {
                    marked[fill_start..end_position].fill(true);
                    marked_up_to = end_position;
                }
            }
        };

        let border_after_full_match = self.kmp_lps[m - 1];
        let mut search_pos = 0usize;
        while search_pos + m <= sequence.len() {
            let Some(offset) = finder.find(&sequence[search_pos..]) else {
                break;
            };
            let match_start = search_pos + offset;
            record_match(match_start);
            let mut matched = border_after_full_match;
            let mut idx = match_start + m;
            while idx < sequence.len() && matched > 0 {
                let base = sequence[idx];
                while matched > 0 && self.motif[matched] != base {
                    matched = self.kmp_lps[matched - 1];
                }
                if self.motif[matched] == base {
                    matched += 1;
                    if matched == m {
                        record_match(idx + 1 - m);
                        matched = border_after_full_match;
                    }
                }
                idx += 1;
            }
            // Either idx == sequence.len(), or matched == 0 after sequence[idx - 1], meaning no prefix of motif ends at
            // idx - 1 and no unreported occurrence can start before idx.
            search_pos = idx;
        }
        longest_run
    }

    /// Computes the strict LPS of `self.motif` restricted to copies lying wholly inside one of `unmarked_stretches`.
    pub fn compute_lps_in_unmarked_stretches(
        &self,
        sequence: &[u8],
        unmarked_stretches: &[(usize, usize)],
        scratch: &mut StreamingPhaseScratch,
    ) -> u32 {
        let mut longest_run = 0u32;
        for &(stretch_start, stretch_end) in unmarked_stretches {
            if stretch_end - stretch_start < self.motif.len() {
                continue;
            }
            let stretch_lps =
                self.compute_lps_and_optionally_mark(&sequence[stretch_start..stretch_end], None, scratch);
            if stretch_lps > longest_run {
                longest_run = stretch_lps;
            }
        }
        longest_run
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
    find_unmarked_stretches_into(is_marked, &mut unmarked_stretches);
    unmarked_stretches
}

/// Appends the maximal stretches of unmarked bases into `unmarked_stretches` (clearing it first).
pub fn find_unmarked_stretches_into(is_marked: &[bool], unmarked_stretches: &mut Vec<(usize, usize)>) {
    unmarked_stretches.clear();
    let bytes: &[u8] = bools_as_bytes(is_marked);
    let mut pos = 0usize;
    while pos < bytes.len() {
        let Some(unmarked_offset) = memchr::memchr(0, &bytes[pos..]) else {
            break;
        };
        let stretch_start = pos + unmarked_offset;
        let stretch_end = match memchr::memchr(1, &bytes[stretch_start + 1..]) {
            Some(marked_offset) => stretch_start + 1 + marked_offset,
            None => bytes.len(),
        };
        unmarked_stretches.push((stretch_start, stretch_end));
        pos = stretch_end + 1;
    }
}

/// Views a `&[bool]` as `&[u8]` (`false == 0`, `true == 1`) so SIMD `memchr` can scan stretches of unmarked bases.
#[inline]
fn bools_as_bytes(slice: &[bool]) -> &[u8] {
    // SAFETY: Rust guarantees `size_of::<bool>() == 1`, `align_of::<bool>() == 1`, `false == 0u8`, `true == 1u8`.
    unsafe { std::slice::from_raw_parts(slice.as_ptr() as *const u8, slice.len()) }
}

/// Returns, for each of several units, its strict longest pure segment counting only copies that lie entirely in
/// unmarked bases: the largest number of consecutive exact copies, starting at any position, none of which covers a
/// marked base. All units are found in one pass over each unmarked stretch, streaming directly into an O(sum unit len)
/// phase table without allocating per-occurrence position vectors.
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
    let mut scratch = StreamingPhaseScratch::default();
    let mut longest_run_by_unit = vec![0u32; unit_searcher.number_of_patterns()];
    compute_longest_pure_segment_repeat_counts_in_unmarked_stretches_into(
        sequence,
        unit_searcher,
        unmarked_stretches,
        &mut scratch,
        &mut longest_run_by_unit,
    );
    longest_run_by_unit
}

/// Streaming version of [`compute_longest_pure_segment_repeat_counts_in_unmarked_stretches`] that reuses scratch and
/// writes results directly into `longest_run_by_unit` (which must have length `unit_searcher.number_of_patterns()`).
pub fn compute_longest_pure_segment_repeat_counts_in_unmarked_stretches_into(
    sequence: &[u8],
    unit_searcher: &MultiplePatternSearcher,
    unmarked_stretches: &[(usize, usize)],
    scratch: &mut StreamingPhaseScratch,
    longest_run_by_unit: &mut [u32],
) {
    longest_run_by_unit.fill(0);
    let number_of_units = unit_searcher.number_of_patterns();
    if number_of_units == 0 || unmarked_stretches.is_empty() {
        return;
    }

    scratch.phase_offsets_by_unit.clear();
    let mut total_phases = 0usize;
    for unit_index in 0..number_of_units {
        scratch.phase_offsets_by_unit.push(total_phases);
        total_phases += unit_searcher.pattern_length(unit_index);
    }
    scratch.last_end_by_phase.clear();
    scratch.last_end_by_phase.resize(total_phases, usize::MAX);
    scratch.run_length_by_phase.clear();
    scratch.run_length_by_phase.resize(total_phases, 0);

    let phase_offsets_by_unit = &scratch.phase_offsets_by_unit;
    let last_end_by_phase = &mut scratch.last_end_by_phase;
    let run_length_by_phase = &mut scratch.run_length_by_phase;

    for &(stretch_start, stretch_end) in unmarked_stretches {
        unit_searcher.find_all_occurrences_in_range(
            sequence,
            stretch_start,
            stretch_end,
            |unit_index, start_position| {
                let unit_length = unit_searcher.pattern_length(unit_index);
                let phase = if unit_length == 1 { 0 } else { start_position % unit_length };
                let slot = phase_offsets_by_unit[unit_index] + phase;
                let run_length =
                    if last_end_by_phase[slot] == start_position { run_length_by_phase[slot] + 1 } else { 1 };
                last_end_by_phase[slot] = start_position + unit_length;
                run_length_by_phase[slot] = run_length;
                if run_length > longest_run_by_unit[unit_index] {
                    longest_run_by_unit[unit_index] = run_length;
                }
            },
        );
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Returns the strict LPS of a motif in a sequence the way compute_output_rows_for_record computes it for a
    /// catalog motif: the longest run among all of the motif's copies.
    fn compute_longest_pure_segment_repeat_count(sequence: &[u8], motif: &[u8]) -> u32 {
        compute_longest_run_of_consecutive_copies(&find_all_occurrence_start_positions(sequence, motif), motif.len())
    }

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
        let mut scratch = StreamingPhaseScratch::default();
        for sequence_length in 0..=12 {
            for number in 0..(1usize << sequence_length) {
                let sequence: Vec<u8> = (0..sequence_length).map(|index| b"AC"[(number >> index) & 1]).collect();
                for motif in [&b"A"[..], b"AC", b"AA", b"ACA", b"AAC", b"ACAC", b"ACACA", b"AACAA"] {
                    let expected_lps =
                        compute_longest_pure_segment_repeat_count_from_every_start_position(&sequence, motif);
                    assert_eq!(
                        compute_longest_pure_segment_repeat_count(&sequence, motif),
                        expected_lps,
                        "sequence {} motif {}",
                        String::from_utf8_lossy(&sequence),
                        String::from_utf8_lossy(motif)
                    );

                    // Verify PreparedMotifSearcher matches both LPS and marking bit-for-bit
                    let searcher = PreparedMotifSearcher::new(motif);
                    let mut expected_marked = vec![false; sequence.len()];
                    mark_bases_covered_by_copies(
                        &mut expected_marked,
                        &find_all_occurrence_start_positions(&sequence, motif),
                        motif.len(),
                    );
                    let mut actual_marked = vec![false; sequence.len()];
                    let actual_lps =
                        searcher.compute_lps_and_optionally_mark(&sequence, Some(&mut actual_marked), &mut scratch);
                    assert_eq!(
                        actual_lps,
                        expected_lps,
                        "PreparedMotifSearcher LPS mismatch: sequence {} motif {}",
                        String::from_utf8_lossy(&sequence),
                        String::from_utf8_lossy(motif)
                    );
                    assert_eq!(
                        actual_marked,
                        expected_marked,
                        "PreparedMotifSearcher marking mismatch: sequence {} motif {}",
                        String::from_utf8_lossy(&sequence),
                        String::from_utf8_lossy(motif)
                    );
                    if let Some(full_count) = searcher.exact_full_repeat_copy_count(&sequence) {
                        assert_eq!(full_count, expected_lps);
                        assert!(expected_marked.iter().all(|&m| m));
                    }
                }
            }
        }
    }
}
