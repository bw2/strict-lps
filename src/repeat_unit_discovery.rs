//! The greedy search for repeat units in the bases of an allele that no catalog motif copy covers.
//!
//! A candidate is a run of at least MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY exact consecutive copies of a primitive
//! unit, covering at least MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY bases, lying entirely inside one stretch of unmarked
//! bases. The search repeatedly takes the candidate that covers the most bases (ties go to the shorter unit, then to
//! the leftmost start), marks only that run's bases, and continues until no candidate is left.

use std::cmp::Reverse;

#[cfg(test)]
use crate::longest_pure_segment::find_unmarked_stretches;

/// The fewest consecutive copies a run needs before its unit is reported.
pub const MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY: usize = 3;

/// The fewest bases a run's whole copies must cover before its unit is reported.
pub const MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY: usize = 9;

/// A run of consecutive exact copies chosen by the greedy search. Its unit is
/// `sequence[start_position..start_position + unit_length]`.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct DiscoveredRepeatRun {
    pub start_position: usize,
    pub unit_length: usize,
    pub number_of_copies: usize,
}

/// A maximal stretch of bases, inside one unmarked stretch, in which every base equals the base `unit_length`
/// positions later (as long as that base is inside the stretch too). Its best candidate starts at its first base and
/// takes as many whole copies as fit.
#[derive(Clone, Copy, Debug)]
struct PeriodicSegment {
    start_position: usize,
    end_position: usize,
    unit_length: usize,
}

impl PeriodicSegment {
    fn number_of_whole_copies(&self) -> usize {
        (self.end_position - self.start_position) / self.unit_length
    }

    fn number_of_bases_in_whole_copies(&self) -> usize {
        self.number_of_whole_copies() * self.unit_length
    }

    fn meets_discovery_thresholds(&self) -> bool {
        self.number_of_whole_copies() >= MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY
            && self.number_of_bases_in_whole_copies() >= MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY
    }
}

/// Reusable scratch buffers for repeat discovery, so worker threads avoid repeated heap allocations across alleles.
#[derive(Default)]
pub struct RepeatDiscoveryScratch {
    candidate_segments: Vec<PeriodicSegment>,
    split_right_segments: Vec<PeriodicSegment>,
    /// Previously found primitive runs `(start, end, unit_length)` relative to the current stretch, sorted by their
    /// Fine & Wilf dead-zone start `start + unit_length - 1`.
    active_dead_zone_runs: Vec<(usize, usize, usize)>,
    newly_found_runs: Vec<(usize, usize, usize)>,
}

/// Returns whether a unit is primitive, i.e. not a repetition of a shorter string (AAAA and ATAT are not primitive;
/// they are A and AT repeated).
///
/// A non-empty string of length `n` is non-primitive iff it has a period `n / q` for some prime factor `q` of `n`.
/// Checking only prime-factor periods avoids heap allocation and compares slices directly.
///
/// Args:
///     unit: the unit to check
///
/// Returns:
///     true if the unit is non-empty and primitive
pub fn is_primitive_unit(unit: &[u8]) -> bool {
    let length = unit.len();
    match length {
        0 => false,
        1 => true,
        2 => unit[0] != unit[1],
        3 => !(unit[0] == unit[1] && unit[1] == unit[2]),
        4 => unit[0..2] != unit[2..4],
        _ => {
            let mut remaining = length;
            let mut divisor = 2usize;
            while divisor * divisor <= remaining {
                if remaining % divisor == 0 {
                    let period = length / divisor;
                    if unit[..length - period] == unit[period..] {
                        return false;
                    }
                    while remaining % divisor == 0 {
                        remaining /= divisor;
                    }
                }
                divisor += if divisor == 2 { 1 } else { 2 };
            }
            if remaining > 1 {
                let period = length / remaining;
                if unit[..length - period] == unit[period..] {
                    return false;
                }
            }
            true
        }
    }
}

/// Adds to `candidate_segments` every periodic segment inside `sequence[stretch_start..stretch_end]` whose unit is
/// primitive and whose whole copies meet the discovery thresholds.
///
/// For each unit length `k` from 1 to a third of the stretch length, looks for maximal runs of positions whose base
/// equals the base `k` positions later. Only the end of each window just long enough to qualify is probed at first; a
/// mismatch there rules out every start in the window.
///
/// Previously discovered primitive runs `[a, b)` of shorter period `p < k` also prune the search via Fine & Wilf's
/// periodicity lemma: any primitive segment of period `k > p` with at least 3 copies overlaps `[a, b)` by fewer than
/// `p + k` bases, so it can contain no equal-at-distance-`k` position in `[a + p - 1, b - p - k + 1)`. Skipping these
/// dead zones eliminates the `O(L^2 / p)` blowup on long periodic stretches (such as homopolymers or novel expansions).
fn find_candidate_segments_in_unmarked_stretch_with_scratch(
    sequence: &[u8],
    stretch_start: usize,
    stretch_end: usize,
    active_dead_zone_runs: &mut Vec<(usize, usize, usize)>,
    newly_found_runs: &mut Vec<(usize, usize, usize)>,
    candidate_segments: &mut Vec<PeriodicSegment>,
) {
    let stretch = &sequence[stretch_start..stretch_end];
    let stretch_length = stretch.len();
    if stretch_length < MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY {
        return;
    }
    active_dead_zone_runs.clear();
    newly_found_runs.clear();

    for unit_length in 1..=stretch_length / MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY {
        if !newly_found_runs.is_empty() {
            active_dead_zone_runs.append(newly_found_runs);
            active_dead_zone_runs.sort_unstable_by_key(|&(start, _, period)| start + period - 1);
        }
        if !active_dead_zone_runs.is_empty() {
            // [start + period - 1, end - period - unit_length + 1) is non-empty iff end - start > 2*period + unit_length - 2
            active_dead_zone_runs.retain(|&(start, end, period)| end - start > 2 * period + unit_length - 2);
        }

        let minimum_number_of_copies =
            MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY.max(MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY.div_ceil(unit_length));
        // A segment with this many equal positions has at least minimum_number_of_copies whole copies.
        // Because MINIMUM_NUMBER_OF_COPIES_FOR_DISCOVERY == 3 and MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY == 9,
        // minimum_number_of_equal_positions is always at least 6 (8 for k=1,2; 6 for k=3; 2k >= 8 for k>=4).
        let minimum_number_of_equal_positions = (minimum_number_of_copies - 1) * unit_length;
        let end_of_compared_positions = stretch_length - unit_length;
        let left = &stretch[..end_of_compared_positions];
        let right = &stretch[unit_length..];
        let mut first_position_not_yet_searched = 0usize;

        if active_dead_zone_runs.is_empty() {
            while first_position_not_yet_searched + minimum_number_of_equal_positions <= end_of_compared_positions {
                let probe_position = first_position_not_yet_searched + minimum_number_of_equal_positions - 1;
                // Unrolling 3 probe checks rejects >98% of random windows without entering the extension loops
                if left[probe_position] != right[probe_position] {
                    first_position_not_yet_searched = probe_position + 1;
                    continue;
                }
                if left[probe_position - 1] != right[probe_position - 1] {
                    first_position_not_yet_searched = probe_position;
                    continue;
                }
                if left[probe_position - 2] != right[probe_position - 2] {
                    first_position_not_yet_searched = probe_position - 1;
                    continue;
                }
                let mut run_start = probe_position - 2;
                while run_start > first_position_not_yet_searched && left[run_start - 1] == right[run_start - 1] {
                    run_start -= 1;
                }
                let mut run_end = probe_position + 1;
                while run_end < end_of_compared_positions && left[run_end] == right[run_end] {
                    run_end += 1;
                }
                if run_end - run_start >= minimum_number_of_equal_positions
                    && is_primitive_unit(&stretch[run_start..run_start + unit_length])
                {
                    let segment_end = run_end + unit_length;
                    candidate_segments.push(PeriodicSegment {
                        start_position: stretch_start + run_start,
                        end_position: stretch_start + segment_end,
                        unit_length,
                    });
                    newly_found_runs.push((run_start, segment_end, unit_length));
                }
                first_position_not_yet_searched = run_end + 1;
            }
        } else {
            let mut active_run_index = 0usize;
            while first_position_not_yet_searched + minimum_number_of_equal_positions <= end_of_compared_positions {
                let probe_position = first_position_not_yet_searched + minimum_number_of_equal_positions - 1;
                let mut skipped_dead_zone = false;
                while active_run_index < active_dead_zone_runs.len() {
                    let (run_start, run_end, period) = active_dead_zone_runs[active_run_index];
                    let dead_zone_start = run_start + period - 1;
                    if dead_zone_start > probe_position {
                        break;
                    }
                    let dead_zone_end = run_end - period - unit_length + 1;
                    if probe_position < dead_zone_end {
                        first_position_not_yet_searched = dead_zone_end;
                        skipped_dead_zone = true;
                        break;
                    }
                    active_run_index += 1;
                }
                if skipped_dead_zone {
                    continue;
                }
                if left[probe_position] != right[probe_position] {
                    first_position_not_yet_searched = probe_position + 1;
                    continue;
                }
                if left[probe_position - 1] != right[probe_position - 1] {
                    first_position_not_yet_searched = probe_position;
                    continue;
                }
                if left[probe_position - 2] != right[probe_position - 2] {
                    first_position_not_yet_searched = probe_position - 1;
                    continue;
                }
                let mut run_start = probe_position - 2;
                while run_start > first_position_not_yet_searched && left[run_start - 1] == right[run_start - 1] {
                    run_start -= 1;
                }
                let mut run_end = probe_position + 1;
                while run_end < end_of_compared_positions && left[run_end] == right[run_end] {
                    run_end += 1;
                }
                if run_end - run_start >= minimum_number_of_equal_positions
                    && is_primitive_unit(&stretch[run_start..run_start + unit_length])
                {
                    let segment_end = run_end + unit_length;
                    candidate_segments.push(PeriodicSegment {
                        start_position: stretch_start + run_start,
                        end_position: stretch_start + segment_end,
                        unit_length,
                    });
                    newly_found_runs.push((run_start, segment_end, unit_length));
                }
                first_position_not_yet_searched = run_end + 1;
            }
        }
    }
}

/// Removes a newly marked run's bases from `candidate_segments` in place. A segment that overlaps the run keeps the
/// parts on either side of it that still meet the thresholds; the others stay as they are.
///
/// This gives exactly the candidates that a fresh search of the two stretches the run splits off would find: the
/// part of a periodic segment that lies inside a smaller stretch is a maximal periodic segment of that stretch,
/// marking never creates new segments, and the parts keep a primitive unit since their units are rotations of the
/// segment's unit. The cap on the unit length (a third of the new stretch's length) needs no separate check, because
/// a run of at least 3 copies that fits in a stretch has a unit no longer than a third of it.
fn remove_marked_run_from_candidate_segments_in_place(
    candidate_segments: &mut Vec<PeriodicSegment>,
    split_right_segments: &mut Vec<PeriodicSegment>,
    run_start: usize,
    run_end: usize,
) {
    split_right_segments.clear();
    let mut write_index = 0usize;
    for read_index in 0..candidate_segments.len() {
        let segment = candidate_segments[read_index];
        if segment.end_position <= run_start || segment.start_position >= run_end {
            candidate_segments[write_index] = segment;
            write_index += 1;
            continue;
        }
        let mut kept_left_part = false;
        if segment.start_position < run_start {
            let part_before_run = PeriodicSegment { end_position: run_start, ..segment };
            if part_before_run.meets_discovery_thresholds() {
                candidate_segments[write_index] = part_before_run;
                write_index += 1;
                kept_left_part = true;
            }
        }
        if segment.end_position > run_end {
            let part_after_run = PeriodicSegment { start_position: run_end, ..segment };
            if part_after_run.meets_discovery_thresholds() {
                if kept_left_part {
                    split_right_segments.push(part_after_run);
                } else {
                    candidate_segments[write_index] = part_after_run;
                    write_index += 1;
                }
            }
        }
    }
    candidate_segments.truncate(write_index);
    candidate_segments.extend_from_slice(split_right_segments);
}

/// Returns the run the greedy search takes next: the candidate covering the most bases, with ties going to the
/// shorter unit and then to the leftmost start.
fn choose_candidate_covering_the_most_bases(candidate_segments: &[PeriodicSegment]) -> Option<DiscoveredRepeatRun> {
    candidate_segments
        .iter()
        .min_by_key(|segment| {
            (Reverse(segment.number_of_bases_in_whole_copies()), segment.unit_length, segment.start_position)
        })
        .map(|segment| DiscoveredRepeatRun {
            start_position: segment.start_position,
            unit_length: segment.unit_length,
            number_of_copies: segment.number_of_whole_copies(),
        })
}

/// Returns the first run the greedy search would choose: the candidate covering the most bases, with ties going to
/// the shorter unit and then to the leftmost start. Its number of copies is the strict LPS of its unit, since a
/// longer run of the same unit would be a candidate covering more bases.
///
/// Args:
///     sequence: the uppercase sequence
///     unmarked_stretches: the stretches to search, e.g. `[(0, sequence.len())]` for the whole sequence
///
/// Returns:
///     the run, or None if no candidate meets the discovery thresholds
pub fn find_repeat_run_covering_the_most_bases(
    sequence: &[u8],
    unmarked_stretches: &[(usize, usize)],
) -> Option<DiscoveredRepeatRun> {
    let mut scratch = RepeatDiscoveryScratch::default();
    for &(stretch_start, stretch_end) in unmarked_stretches {
        find_candidate_segments_in_unmarked_stretch_with_scratch(
            sequence,
            stretch_start,
            stretch_end,
            &mut scratch.active_dead_zone_runs,
            &mut scratch.newly_found_runs,
            &mut scratch.candidate_segments,
        );
    }
    choose_candidate_covering_the_most_bases(&scratch.candidate_segments)
}

/// Runs the greedy search inside a single unmarked stretch `stretch` (`0..stretch.len()`), calling `on_discovered_unit`
/// with each chosen run's unit slice. Disjoint unmarked stretches don't interact, so running per stretch finds the exact
/// same set of discovered units as searching all stretches together, with smaller candidate lists and reusable scratch.
pub fn discover_repeat_units_in_single_stretch<'a>(
    stretch: &'a [u8],
    scratch: &mut RepeatDiscoveryScratch,
    mut on_discovered_unit: impl FnMut(&'a [u8]),
) {
    if stretch.len() < MINIMUM_NUMBER_OF_BASES_FOR_DISCOVERY {
        return;
    }
    scratch.candidate_segments.clear();
    find_candidate_segments_in_unmarked_stretch_with_scratch(
        stretch,
        0,
        stretch.len(),
        &mut scratch.active_dead_zone_runs,
        &mut scratch.newly_found_runs,
        &mut scratch.candidate_segments,
    );
    while let Some(chosen_run) = choose_candidate_covering_the_most_bases(&scratch.candidate_segments) {
        on_discovered_unit(&stretch[chosen_run.start_position..chosen_run.start_position + chosen_run.unit_length]);
        remove_marked_run_from_candidate_segments_in_place(
            &mut scratch.candidate_segments,
            &mut scratch.split_right_segments,
            chosen_run.start_position,
            chosen_run.start_position + chosen_run.number_of_copies * chosen_run.unit_length,
        );
    }
}

/// Runs the greedy search for repeat units in the bases not marked as catalog motif copies.
///
/// Args:
///     sequence: the uppercase allele sequence
///     unmarked_stretches: the maximal stretches of bases that no catalog motif copy covers, from
///         find_unmarked_stretches
///
/// Returns:
///     the chosen runs, in the order the search chose them
pub fn discover_repeat_runs_greedily(
    sequence: &[u8],
    unmarked_stretches: &[(usize, usize)],
) -> Vec<DiscoveredRepeatRun> {
    let mut scratch = RepeatDiscoveryScratch::default();
    for &(stretch_start, stretch_end) in unmarked_stretches {
        find_candidate_segments_in_unmarked_stretch_with_scratch(
            sequence,
            stretch_start,
            stretch_end,
            &mut scratch.active_dead_zone_runs,
            &mut scratch.newly_found_runs,
            &mut scratch.candidate_segments,
        );
    }
    let mut chosen_runs = Vec::new();
    while let Some(chosen_run) = choose_candidate_covering_the_most_bases(&scratch.candidate_segments) {
        chosen_runs.push(chosen_run);
        remove_marked_run_from_candidate_segments_in_place(
            &mut scratch.candidate_segments,
            &mut scratch.split_right_segments,
            chosen_run.start_position,
            chosen_run.start_position + chosen_run.number_of_copies * chosen_run.unit_length,
        );
    }
    chosen_runs
}

#[cfg(test)]
mod tests {
    use super::*;

    fn discover_units(sequence: &[u8], is_marked_by_catalog_motif_copy: &[bool]) -> Vec<String> {
        discover_repeat_runs_greedily(sequence, &find_unmarked_stretches(is_marked_by_catalog_motif_copy))
            .iter()
            .map(|run| {
                String::from_utf8_lossy(&sequence[run.start_position..run.start_position + run.unit_length])
                    .into_owned()
            })
            .collect()
    }

    fn discover_units_with_nothing_marked(sequence: &[u8]) -> Vec<String> {
        discover_units(sequence, &vec![false; sequence.len()])
    }

    fn is_primitive_unit_by_trying_every_shorter_unit(unit: &[u8]) -> bool {
        !unit.is_empty()
            && (1..unit.len())
                .filter(|shorter_length| unit.len() % shorter_length == 0)
                .all(|shorter_length| unit[..shorter_length].repeat(unit.len() / shorter_length) != unit)
    }

    /// Follows the definition literally: before every pick, recomputes the unmarked stretches and their caps on the
    /// unit length, and tries every start position and unit length.
    fn discover_repeat_runs_by_trying_every_candidate(sequence: &[u8], is_marked: &[bool]) -> Vec<DiscoveredRepeatRun> {
        let mut is_marked = is_marked.to_vec();
        let mut chosen_runs = Vec::new();
        loop {
            let mut best_run: Option<DiscoveredRepeatRun> = None;
            for (stretch_start, stretch_end) in find_unmarked_stretches(&is_marked) {
                for unit_length in 1..=(stretch_end - stretch_start) / 3 {
                    for start_position in stretch_start..=stretch_end - unit_length {
                        let unit = &sequence[start_position..start_position + unit_length];
                        if !is_primitive_unit_by_trying_every_shorter_unit(unit) {
                            continue;
                        }
                        let mut number_of_copies = 1;
                        while start_position + (number_of_copies + 1) * unit_length <= stretch_end
                            && &sequence[start_position + number_of_copies * unit_length
                                ..start_position + (number_of_copies + 1) * unit_length]
                                == unit
                        {
                            number_of_copies += 1;
                        }
                        if number_of_copies < 3 || number_of_copies * unit_length < 9 {
                            continue;
                        }
                        let run = DiscoveredRepeatRun { start_position, unit_length, number_of_copies };
                        let sort_key = |run: &DiscoveredRepeatRun| {
                            (Reverse(run.number_of_copies * run.unit_length), run.unit_length, run.start_position)
                        };
                        if best_run.is_none_or(|best_run| sort_key(&run) < sort_key(&best_run)) {
                            best_run = Some(run);
                        }
                    }
                }
            }
            let Some(best_run) = best_run else { break };
            for entry in &mut is_marked
                [best_run.start_position..best_run.start_position + best_run.number_of_copies * best_run.unit_length]
            {
                *entry = true;
            }
            chosen_runs.push(best_run);
        }
        chosen_runs
    }

    /// A small deterministic pseudo-random number generator (xorshift), so the tests need no extra dependency.
    struct DeterministicRandomNumbers {
        state: u64,
    }

    impl DeterministicRandomNumbers {
        fn next_below(&mut self, upper_bound: usize) -> usize {
            self.state ^= self.state << 13;
            self.state ^= self.state >> 7;
            self.state ^= self.state << 17;
            (self.state % upper_bound as u64) as usize
        }
    }

    #[test]
    fn primitive_units() {
        for unit in [&b"A"[..], b"AT", b"CAG", b"AAT", b"ATATA", b"GATGGT", b"CCCTT"] {
            assert!(is_primitive_unit(unit), "{}", String::from_utf8_lossy(unit));
        }
        for unit in [&b"AA"[..], b"AAAA", b"ATAT", b"CAGCAG", b"GATGGTGATGGT", b""] {
            assert!(!is_primitive_unit(unit), "{}", String::from_utf8_lossy(unit));
        }
        for length in 1..=8 {
            for number in 0..(1usize << (2 * length)) {
                let unit: Vec<u8> = (0..length).map(|index| b"ACGT"[(number >> (2 * index)) & 3]).collect();
                assert_eq!(is_primitive_unit(&unit), is_primitive_unit_by_trying_every_shorter_unit(&unit));
            }
        }
    }

    #[test]
    fn eight_copies_of_a_single_base_are_not_discovered_and_nine_are() {
        assert_eq!(discover_units_with_nothing_marked(b"AGTCCCCCCCCTGA"), Vec::<String>::new());
        assert_eq!(discover_units_with_nothing_marked(b"AGTCCCCCCCCCTGA"), vec!["C"]);
    }

    #[test]
    fn four_copies_of_a_two_base_unit_are_not_discovered_and_five_are() {
        assert_eq!(discover_units_with_nothing_marked(b"GGCATATATATCGG"), Vec::<String>::new());
        assert_eq!(discover_units_with_nothing_marked(b"GGCATATATATATCGG"), vec!["AT"]);
    }

    #[test]
    fn three_copies_of_a_three_base_unit_covering_nine_bases_are_discovered() {
        assert_eq!(discover_units_with_nothing_marked(b"CCGTAGTAGTACC"), vec!["GTA"]);
        assert_eq!(discover_units_with_nothing_marked(b"CCGTAGTACC"), Vec::<String>::new());
    }

    #[test]
    fn non_primitive_units_are_never_reported() {
        assert_eq!(discover_units_with_nothing_marked(b"AAAAAAAAAAAAAAAAAAAAAAAA"), vec!["A"]);
        assert_eq!(discover_units_with_nothing_marked(b"GATATATATATATATATATATATAG"), vec!["AT"]);
        assert_eq!(discover_units_with_nothing_marked(b"CAGCAGCAGCAGCAGCAGCAGCAG"), vec!["CAG"]);
    }

    #[test]
    fn units_are_reported_as_their_exact_string_without_merging_rotations() {
        // Both runs have unit length 2 and 5 copies; TA starts at the T after the G
        assert_eq!(discover_units_with_nothing_marked(b"ATATATATATGTATATATATA"), vec!["AT", "TA"]);
    }

    #[test]
    fn ties_in_covered_bases_go_to_the_shorter_unit() {
        // A x12 and AAG x4 (starting at the last two A's) both cover 12 bases. A wins, which leaves GAAGAAGAA, so GAA
        // x3 is discovered next. If AAG won, A x10 would follow instead.
        let sequence = [b"A".repeat(12), b"GAAGAAGAAG".to_vec()].concat();
        assert_eq!(discover_units_with_nothing_marked(&sequence), vec!["A", "GAA"]);
    }

    #[test]
    fn ties_in_covered_bases_and_unit_length_go_to_the_leftmost_start() {
        // AC x5 at 0 and CG x5 at 9 share the C at position 9. AC wins, which leaves GC x4 (8 bases), too few.
        assert_eq!(discover_units_with_nothing_marked(b"ACACACACACGCGCGCGCG"), vec!["AC"]);
    }

    #[test]
    fn the_run_covering_the_most_bases_is_chosen_first_and_splits_its_stretch() {
        // CAG x5 (15 bases) wins over A x9 (9 bases); A x9 lies outside it and is found next
        let sequence = [b"AAAAAAAAA".to_vec(), b"T".to_vec(), b"CAG".repeat(5), b"T".to_vec()].concat();
        let runs = discover_repeat_runs_greedily(&sequence, &[(0, sequence.len())]);
        assert_eq!(
            runs,
            vec![
                DiscoveredRepeatRun { start_position: 10, unit_length: 3, number_of_copies: 5 },
                DiscoveredRepeatRun { start_position: 0, unit_length: 1, number_of_copies: 9 },
            ]
        );
    }

    #[test]
    fn the_unit_length_cap_is_recomputed_for_the_stretches_left_after_a_split() {
        // The whole sequence starts as one 30-base stretch (cap 10). After C x12 is marked, the stretches on either
        // side are exactly GTAGTAGTA, 9 bases each, whose cap of 3 still allows GTA, so both are found.
        let sequence = [b"GTAGTAGTA".to_vec(), b"C".repeat(12), b"GTAGTAGTA".to_vec()].concat();
        assert_eq!(discover_units_with_nothing_marked(&sequence), vec!["C", "GTA", "GTA"]);
    }

    #[test]
    fn a_candidate_that_overlaps_the_chosen_run_keeps_only_the_copies_outside_it() {
        // TA x5 ends with the A where A x11 starts. Once A x11 is taken, only TA x4 (8 bases) is left, too few.
        let sequence = [b"TATATATATA".to_vec(), b"A".repeat(10)].concat();
        assert_eq!(discover_units_with_nothing_marked(&sequence), vec!["A"]);
    }

    #[test]
    fn candidates_must_lie_inside_one_unmarked_stretch() {
        let sequence = b"CCCCCGCCCCC";
        let mut is_marked = vec![false; sequence.len()];
        assert_eq!(discover_units(sequence, &is_marked), Vec::<String>::new());
        let sequence = b"CCCCCCCCCCCC";
        is_marked = vec![false; sequence.len()];
        is_marked[6] = true;
        assert_eq!(discover_units(sequence, &is_marked), Vec::<String>::new());
        is_marked[6] = false;
        is_marked[11] = true;
        assert_eq!(discover_units(sequence, &is_marked), vec!["C"]);
    }

    #[test]
    fn greedy_search_matches_a_search_that_tries_every_candidate_and_recomputes_the_stretches_after_every_pick() {
        let mut random_numbers = DeterministicRandomNumbers { state: 0x9E37_79B9_7F4A_7C15 };
        for test_index in 0..3000 {
            let alphabet: &[u8] = [&b"AC"[..], b"ACG", b"ACGT"][test_index % 3];
            // Build the sequence from short units repeated a few times, so that it has plenty of repeats
            let mut sequence = Vec::new();
            let target_length = 10 + random_numbers.next_below(90);
            while sequence.len() < target_length {
                let unit_length = 1 + random_numbers.next_below(6);
                let unit: Vec<u8> =
                    (0..unit_length).map(|_| alphabet[random_numbers.next_below(alphabet.len())]).collect();
                let number_of_copies = 1 + random_numbers.next_below(6);
                for _ in 0..number_of_copies {
                    sequence.extend_from_slice(&unit);
                }
            }
            let mut is_marked = vec![false; sequence.len()];
            for _ in 0..random_numbers.next_below(3) {
                let marked_start = random_numbers.next_below(sequence.len());
                let marked_end = (marked_start + 1 + random_numbers.next_below(8)).min(sequence.len());
                for entry in &mut is_marked[marked_start..marked_end] {
                    *entry = true;
                }
            }
            assert_eq!(
                discover_repeat_runs_greedily(&sequence, &find_unmarked_stretches(&is_marked)),
                discover_repeat_runs_by_trying_every_candidate(&sequence, &is_marked),
                "sequence {} with marked bases {:?}",
                String::from_utf8_lossy(&sequence),
                is_marked
            );
        }
    }

    #[test]
    fn single_stretch_discovery_matches_full_greedy_search_set_of_units() {
        use std::collections::BTreeSet;
        let sequence =
            [b"GTAGTAGTA".to_vec(), b"C".repeat(12), b"X".to_vec(), b"A".repeat(10), b"ATATATATAT".to_vec()].concat();
        let is_marked: Vec<bool> = sequence.iter().map(|&b| b == b'X').collect();
        let stretches = find_unmarked_stretches(&is_marked);
        let expected: BTreeSet<Vec<u8>> = discover_repeat_runs_greedily(&sequence, &stretches)
            .into_iter()
            .map(|run| sequence[run.start_position..run.start_position + run.unit_length].to_vec())
            .collect();
        let mut actual = BTreeSet::new();
        let mut scratch = RepeatDiscoveryScratch::default();
        for &(start, end) in &stretches {
            discover_repeat_units_in_single_stretch(&sequence[start..end], &mut scratch, |unit| {
                actual.insert(unit.to_vec());
            });
        }
        assert_eq!(actual, expected);
    }
}
