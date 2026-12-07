//! Finding every occurrence of several patterns in one pass over a sequence (the Aho-Corasick algorithm), so that the
//! values of many discovered units can be computed without one full pass over each allele per unit.

use std::collections::VecDeque;

/// Marks a missing trie edge while the search table is being built.
const NO_STATE: u32 = u32::MAX;

/// A search table built from a list of distinct, non-empty patterns. Each state stands for a string: the longest end
/// of the text read so far that is the start of some pattern.
pub struct MultiplePatternSearcher {
    /// Maps each byte to its column in `next_state_table`. Bytes that occur in no pattern share column 0.
    column_by_byte: [usize; 256],
    number_of_columns: usize,
    /// `next_state_table[state * number_of_columns + column]` is the state after reading a byte. State 0 is the
    /// empty string.
    next_state_table: Vec<u32>,
    /// The index of the pattern equal to each state's string, if there is one.
    pattern_index_by_state: Vec<Option<usize>>,
    /// For each state, the state of the longest pattern that is a proper suffix of the state's string, if any.
    next_shorter_pattern_state_by_state: Vec<Option<usize>>,
    pattern_lengths: Vec<usize>,
}

impl MultiplePatternSearcher {
    /// Builds the search table.
    ///
    /// Args:
    ///     patterns: distinct, non-empty patterns
    ///
    /// Returns:
    ///     the searcher
    pub fn new(patterns: &[Vec<u8>]) -> Self {
        let mut column_by_byte = [0usize; 256];
        let mut number_of_columns = 1;
        for &byte in patterns.iter().flatten() {
            if column_by_byte[byte as usize] == 0 {
                column_by_byte[byte as usize] = number_of_columns;
                number_of_columns += 1;
            }
        }

        // A tree of the patterns' starts, one state per distinct start
        let mut next_state_table = vec![NO_STATE; number_of_columns];
        let mut pattern_index_by_state = vec![None];
        for (pattern_index, pattern) in patterns.iter().enumerate() {
            let mut state = 0;
            for &byte in pattern {
                let cell = state * number_of_columns + column_by_byte[byte as usize];
                if next_state_table[cell] == NO_STATE {
                    next_state_table[cell] = pattern_index_by_state.len() as u32;
                    pattern_index_by_state.push(None);
                    next_state_table.resize(next_state_table.len() + number_of_columns, NO_STATE);
                }
                state = next_state_table[cell] as usize;
            }
            pattern_index_by_state[state] = Some(pattern_index);
        }

        // Visiting states in order of string length, each state's fallback is the state of the longest proper suffix
        // of its string. A missing edge leads where the fallback's edge leads.
        let number_of_states = pattern_index_by_state.len();
        let mut fallback_state_by_state = vec![0usize; number_of_states];
        let mut next_shorter_pattern_state_by_state = vec![None; number_of_states];
        let mut states_to_visit = VecDeque::new();
        for cell in next_state_table.iter_mut().take(number_of_columns) {
            if *cell == NO_STATE {
                *cell = 0;
            } else {
                states_to_visit.push_back(*cell as usize);
            }
        }
        while let Some(state) = states_to_visit.pop_front() {
            for column in 0..number_of_columns {
                let cell = state * number_of_columns + column;
                let state_after_fallback =
                    next_state_table[fallback_state_by_state[state] * number_of_columns + column] as usize;
                if next_state_table[cell] == NO_STATE {
                    next_state_table[cell] = state_after_fallback as u32;
                    continue;
                }
                let child_state = next_state_table[cell] as usize;
                fallback_state_by_state[child_state] = state_after_fallback;
                next_shorter_pattern_state_by_state[child_state] =
                    if pattern_index_by_state[state_after_fallback].is_some() {
                        Some(state_after_fallback)
                    } else {
                        next_shorter_pattern_state_by_state[state_after_fallback]
                    };
                states_to_visit.push_back(child_state);
            }
        }

        MultiplePatternSearcher {
            column_by_byte,
            number_of_columns,
            next_state_table,
            pattern_index_by_state,
            next_shorter_pattern_state_by_state,
            pattern_lengths: patterns.iter().map(Vec::len).collect(),
        }
    }

    pub fn number_of_patterns(&self) -> usize {
        self.pattern_lengths.len()
    }

    pub fn pattern_length(&self, pattern_index: usize) -> usize {
        self.pattern_lengths[pattern_index]
    }

    /// Reports every occurrence of every pattern that lies entirely inside `sequence[range_start..range_end]`,
    /// overlapping occurrences included. Occurrences come in increasing order of end position, so the occurrences
    /// of any one pattern come in increasing order of start position.
    ///
    /// Args:
    ///     sequence: the sequence to search
    ///     range_start: the first position to search
    ///     range_end: one past the last position to search
    ///     record_occurrence: called with (pattern index, start position) for each occurrence
    pub fn find_all_occurrences_in_range(
        &self,
        sequence: &[u8],
        range_start: usize,
        range_end: usize,
        mut record_occurrence: impl FnMut(usize, usize),
    ) {
        let mut state = 0;
        for (position, &byte) in sequence.iter().enumerate().take(range_end).skip(range_start) {
            state = self.next_state_table[state * self.number_of_columns + self.column_by_byte[byte as usize]] as usize;
            let mut pattern_state = if self.pattern_index_by_state[state].is_some() {
                Some(state)
            } else {
                self.next_shorter_pattern_state_by_state[state]
            };
            while let Some(current_pattern_state) = pattern_state {
                let pattern_index = self.pattern_index_by_state[current_pattern_state].unwrap();
                record_occurrence(pattern_index, position + 1 - self.pattern_lengths[pattern_index]);
                pattern_state = self.next_shorter_pattern_state_by_state[current_pattern_state];
            }
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::longest_pure_segment::find_all_occurrence_start_positions;

    fn find_occurrences_by_pattern(
        searcher: &MultiplePatternSearcher,
        sequence: &[u8],
        range_start: usize,
        range_end: usize,
    ) -> Vec<Vec<usize>> {
        let mut start_positions_by_pattern = vec![Vec::new(); searcher.number_of_patterns()];
        searcher.find_all_occurrences_in_range(sequence, range_start, range_end, |pattern_index, start_position| {
            start_positions_by_pattern[pattern_index].push(start_position)
        });
        start_positions_by_pattern
    }

    #[test]
    fn finds_overlapping_occurrences_and_patterns_inside_other_patterns() {
        let patterns = vec![b"A".to_vec(), b"ATA".to_vec(), b"TA".to_vec(), b"ATATA".to_vec(), b"G".to_vec()];
        let searcher = MultiplePatternSearcher::new(&patterns);
        let sequence = b"CATATATNA";
        assert_eq!(
            find_occurrences_by_pattern(&searcher, sequence, 0, sequence.len()),
            vec![vec![1, 3, 5, 8], vec![1, 3], vec![2, 4], vec![1], vec![]]
        );
    }

    #[test]
    fn occurrences_must_lie_entirely_inside_the_range() {
        let patterns = vec![b"CAG".to_vec(), b"G".to_vec()];
        let searcher = MultiplePatternSearcher::new(&patterns);
        let sequence = b"CAGCAGCAG";
        assert_eq!(find_occurrences_by_pattern(&searcher, sequence, 1, 8), vec![vec![3], vec![2, 5]]);
        assert_eq!(find_occurrences_by_pattern(&searcher, sequence, 4, 4), vec![Vec::<usize>::new(), Vec::new()]);
    }

    #[test]
    fn no_patterns() {
        let searcher = MultiplePatternSearcher::new(&[]);
        assert_eq!(find_occurrences_by_pattern(&searcher, b"ACGT", 0, 4), Vec::<Vec<usize>>::new());
    }

    #[test]
    fn matches_a_separate_search_for_each_pattern() {
        // Every pattern of 1 to 4 bases over A, C and T, searched at once in sequences over A, C, T and N
        let mut patterns = Vec::new();
        for length in 1..=4u32 {
            for number in 0..3usize.pow(length) {
                patterns.push((0..length).map(|index| b"ACT"[number / 3usize.pow(index) % 3]).collect::<Vec<u8>>());
            }
        }
        let searcher = MultiplePatternSearcher::new(&patterns);
        let mut state = 12345u64;
        for _ in 0..200 {
            let sequence: Vec<u8> = (0..60)
                .map(|_| {
                    state = state.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                    b"AACCTTN"[(state >> 33) as usize % 7]
                })
                .collect();
            let start_positions_by_pattern = find_occurrences_by_pattern(&searcher, &sequence, 0, sequence.len());
            for (pattern, start_positions) in patterns.iter().zip(&start_positions_by_pattern) {
                assert_eq!(start_positions, &find_all_occurrence_start_positions(&sequence, pattern));
            }
        }
    }
}
