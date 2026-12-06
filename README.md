# strict-lps

`strict-lps` reads a [TRGT](https://github.com/PacificBiosciences/trgt) VCF and computes, for every allele of every
sample, the **strict longest pure segment (LPS)** of each motif: the largest number of consecutive exact copies of the
motif, starting at any position in the allele. It writes a table in the format of
[trgt-lps](https://github.com/PacificBiosciences/trgt-lps) 0.11.0, with one row per motif listed in `INFO/MOTIFS`
(how it differs from trgt-lps is described [below](#how-it-differs-from-trgt-lps-0110)).

It also looks for other repeat units in the parts of each allele that the listed motifs don't cover (for example a
run of C's that interrupts a CCCTT repeat), and adds a row for each unit it finds. The option
`--only-cataloged-motifs` turns this off.

Given a nucleotide sequence instead of a VCF, it prints the repeat whose strict run covers the most bases.

## Usage

```
strict-lps [--threads N] [--only-cataloged-motifs] <TRGT_VCF> > lps.tsv
strict-lps <SEQUENCE>
```

- `<TRGT_VCF>`: a VCF written by TRGT 1.0 or later (see [Alleles](#alleles)), plain text, gzip or bgzip. Compressed
  files are recognized by their first two bytes, not by the file name. A named pipe such as `<(bcftools view ...)` or
  `/dev/stdin` works too.
- `<SEQUENCE>`: if the argument is not an existing file, it is read as a nucleotide sequence. It may contain only A,
  C, G and T; lowercase letters are accepted and uppercased. Anything else stops the program with an error saying
  the argument is neither an existing file nor a sequence of A, C, G and T.
- `--threads N`: number of threads for a VCF (default 1, like trgt-lps). The output is the same for any number of
  threads. It has no effect for a sequence.
- `--only-cataloged-motifs`: write only a row for each motif in `INFO/MOTIFS`, and skip the search for other repeat
  units entirely (no marking, no search), which is faster. This gives one row per listed motif, like trgt-lps. It
  can't be used with a sequence, which has no catalog motifs.

Build and run:

```
cargo build --release
./target/release/strict-lps --threads 4 trgt.vcf.gz > lps.tsv
./target/release/strict-lps TTCAGCAGCAGCAGCAGTT
```

or install it with `cargo install --path .`.

## Output format

A tab-separated table on stdout:

- a header line: `trid`, `motif`, then the VCF's sample names in order;
- for each VCF record, one row per motif in `INFO/MOTIFS`, in that order, then one row per discovered repeat unit,
  sorted by unit length and then alphabetically. The first column is `INFO/TRID`; the second is the motif or unit.
  A record in which no sample has a called allele gets no rows, as in trgt-lps 0.11.0 (so a VCF without sample
  columns gives only the header line);
- one column per sample. The value lists the sample's allele values in the order of its GT field, joined by `,`,
  with `.` for a missing allele, as trgt-lps 0.11.0 writes them: `13,16` for a diploid genotype, `5` for a haploid
  one, `3,.` when one allele is missing (`1/.`). So a no-call gets one `.` per allele: `.,.` for a diploid no-call
  (`./.`), `.` for a haploid one (`.`) and `.,.,.` for `././.`. Phased (`0|1`) and unphased (`0/1`) genotypes are
  written the same way.

Example (from `tests/data/small_trgt.vcf`):

```
trid             motif   S1      S2      S3     S4
VC:1:300-357     CCCTT   4,10    2,2     10,.   .
VC:1:300-357     ACGT    1,1     0,0     1,.    .
VC:1:300-357     C       9,0     0,0     0,.    .
VC:1:300-357     G       1,0     12,12   0,.    .
VC:1:300-357     ACG     3,0     0,0     0,.    .
```

Here CCCTT and ACGT are listed in `INFO/MOTIFS`; C, G and ACG were discovered.

For a sequence, the output is a single line: the unit, ` x `, and the number of copies in its run, or
`no repeat found`:

```
$ strict-lps TTCAGCAGCAGCAGCAGTT
CAG x 5
$ strict-lps ACGTACGTTGCA
no repeat found
```

## What it computes

### Alleles

The alleles of a record are REF followed by the ALT alleles (ALT may be `.`, meaning there are none). TRGT VCF
alleles start with one padding base (POS is the base before the repeat), so `strict-lps` drops the first base of each
allele. TRGT has written this padding base since version 1.0; VCFs from earlier versions have none, and `strict-lps`
would drop a real base of each of their alleles, which can lower a count by one copy. Sequences and motifs are
uppercased before they are compared. Only the GT FORMAT field is used, and it is found by name, so it doesn't have to
come first. Alleles that no sample's genotype includes are not analyzed.

### Strict LPS of the listed motifs

For each motif in `INFO/MOTIFS` and each allele, the value is the largest number of consecutive exact copies of the
motif, starting at any position, and 0 if the motif doesn't occur. The algorithm visits every position where the
motif occurs (overlapping occurrences included); the run that ends with the copy at position `p` is one longer than
the run that ends with the copy at `p - motif length`, or 1 if there is no copy there.

Because every occurrence is visited, self-overlapping motifs are counted correctly: in `ATATATATAATATAATATA`, ATATA
occurs at positions 0, 2, 4, 9 and 14, and the copies at 4, 9 and 14 make a run of 3.

### Repeat units outside the listed motifs

This part is skipped with `--only-cataloged-motifs`.

1. **Marking.** In each allele, every base covered by any occurrence of any listed motif is marked: occurrences at
   any start position, overlapping occurrences, and single copies all count.
2. **Greedy search.** The search works on the maximal stretches of unmarked bases. A candidate is a run of `m`
   exact consecutive copies of a unit `u` of length `k` that
   - lies entirely inside one unmarked stretch,
   - has `m >= 3` copies covering `m * k >= 9` bases,
   - has a primitive unit, meaning `u` is not a repetition of a shorter string (AAAA is not primitive; it is A
     repeated), and
   - has `k` no larger than a third of the length of the stretch it lies in.

   The search repeatedly takes the candidate that covers the most bases (`m * k`), breaking ties by the shorter unit
   and then by the leftmost start. It marks only that run's bases, which splits its stretch in two, and continues on
   the new stretches until no candidate is left. Each chosen unit is reported as the exact string where its run
   starts; rotations are not merged, so AT and TA are different units.

   So 8 C's are not reported and 9 are; AT x4 (8 bases) is not and AT x5 (10 bases) is; GTA x3 (9 bases) is.
3. **Rows.** A record gets a row for each unit discovered in any allele of any sample (leaving out units equal to a
   listed motif, which can't be found anyway because every copy of a listed motif is marked).
4. **Values.** For each allele, a discovered unit's value is its strict LPS counting only copies that lie entirely
   in bases that the listed motifs leave unmarked (step 1). The bases marked by the greedy search in step 2 don't
   count as marked here. The 3-copy and 9-base thresholds apply only to the search, so values can be 0, 1 or 2. For
   example, at a CCCTT locus, an allele with `CCCTT x5, CCCCCCCCC, CCCTT x5` gets the value 9 for the unit C: the
   sequence has 12 C's in a row, but the last 3 are the start of a CCCTT copy and so are marked.

At variation cluster records that list motifs of 1 to 3 bases, single copies of those motifs can cover nearly the
whole allele, leaving little for the search. For example, at the TYMS cluster record `VC:18:666891-667618` of the
HPRC256 calls, which lists GAT, TGA and TGG among its motifs, a median of 0.6% of each allele's bases is left
unmarked, and no unit is discovered.

### A single sequence

Given a sequence, there are no listed motifs and nothing is marked. The search above runs on the whole sequence,
and `strict-lps` prints the first run it would choose: among runs of at least 3 copies covering at least 9 bases,
with a primitive unit no longer than a third of the sequence, the one covering the most bases, with ties going to
the shorter unit and then to the leftmost run. Its number of copies is the unit's strict LPS in the sequence. The
unit is written as the rotation where the run starts, so it can depend on the bases next to the repeat:
`TGCAGCAGCAGCAGTT` gives `GCA x 4`, because the G before the first CAG starts a run of GCA that is just as long and
further left.

### How the search is kept fast

Alleles can be tens of kb long, so the search doesn't try every start and unit length. For each unit length `k` it
looks for stretches of consecutive positions whose base equals the base `k` positions later: a stretch of `R` such
positions starting at `p` is a segment of `R + k` bases with period `k`, and the best candidate in it starts at `p`
and takes all the whole copies that fit. A candidate needs a minimum number of these positions in a row (enough for
3 copies covering 9 bases), so the search first compares only the last position of the next window of that size: a
mismatch there rules out every start in the window, and only a match is extended left and right to the whole
stretch. Since every unit inside such a segment is a rotation of its first unit, checking the first unit for
being primitive is enough. When a run is marked, only the segments that overlap it change: each keeps the parts on
either side of the run that still meet the thresholds. This gives the same candidates as searching the two new
stretches again, and the unit length cap needs no separate check, because a run of 3 or more copies that fits in a
stretch has a unit no longer than a third of it. A unit test compares the search with a literal implementation of
the definition on thousands of random sequences.

The values of all discovered units in an allele are found in one pass over each unmarked stretch, using an
Aho-Corasick search table built from the units, instead of one pass per unit.

Records are read in batches (up to 1000 records or 64 MB of record lines), each batch is processed on the thread
pool, and its rows are written in record order before the next batch is read, which bounds memory.

On chromosome 22 of the HPRC256 TRGT calls (100,032 records, 256 samples, 323 MB bgzipped), `strict-lps --threads 4`
took 12 to 17 seconds and at most 0.4 GB of memory on an Apple laptop; with `--only-cataloged-motifs` it took 6
seconds.

## How it differs from trgt-lps 0.11.0

trgt-lps doesn't publish its algorithm. From running it on edited copies of a VCF record, and comparing its values
for the HPRC256 alleles with the strict count:

- **It joins runs across interruptions.** An allele with `CCCTT x25, CCTT, CCCTT x25` gets 50 from trgt-lps and 25
  from `strict-lps`. Copies with one substitution can be joined too at long motifs. At TYMS
  (`18-666891-667632-GATGGT`), trgt-lps gives a median of 20 where no allele has more than 11 exact GATGGT copies in a
  row; `strict-lps` gives a median of 7 and a maximum of 11.
- **It often gives 0 for a single copy**, and for short runs in the middle of an allele (under about 6 bases),
  depending on the bases around them.
- **It is sometimes one copy short**: a copy followed by an extra base isn't counted (`CCCTT x10, CCCTTC, CCCTT x10`
  gets 10 where there are 11 consecutive copies).
- **It searches the VCF padding base too**, which can add one copy; `strict-lps` drops it.
- **It reports only the listed motifs**, like `strict-lps --only-cataloged-motifs`.
- **It writes `0` for a sample whose column leaves out the GT field**, and counts that sample as called; `strict-lps`
  writes `.` and counts it as a no-call. TRGT always writes GT, so this comes up only in edited VCFs.
- **It also leaves out a record when no sample's first GT allele is called**, so a record whose only called alleles
  follow a missing one (`./0`, `.|1`) gets no rows from trgt-lps; `strict-lps` writes them. The HPRC256 TRGT calls
  have no such genotype.

Otherwise both tools write no-calls the same way (one `.` per allele in the GT field), and both leave out records in
which no sample has a called allele.

Over 3.3 billion comparisons of an HPRC256 sample allele with a locus's motif (an allele of a variation cluster record
is compared once for each locus in the cluster), trgt-lps's value equals the strict count (with the padding base) for
96.7% of comparisons, is lower for 1.7% and higher for 1.6%. Differences are more common at variation cluster records
and at longer motifs.

## How it differs from calculateLPS.py

The Zuchner lab's
[`calculateLPS.py`](https://github.com/ZuchnerLab/AoU_TRs_PLVI_Manuscript/blob/main/scripts/calculateLPS.py) reports,
for each allele, one motif and the length in bases of that motif's longest run. From its code
(`_find_top_lps_for_allele`):

- **One motif per allele.** It checks the listed motifs in `INFO/MOTIFS` order, then motifs it finds itself, and
  keeps the one whose longest run is longest in bases; ties go to the motif checked first. But the first motif, listed
  or found, whose longest run covers more than half the allele is reported at once, even if a motif checked later
  has a longer run (with motifs AT and TA, the allele `TATATATATATA` is reported as AT, 10 bases). `strict-lps`
  reports a value for every listed motif and every discovered unit.
- **Runs come from leftmost, non-overlapping regular expression matches** of `(?:motif)+`. This gives the strict
  count for motifs that can't overlap themselves, but can come out one copy short for motifs whose start matches
  their end (such as GTG or ATATA): in `ATATATATAATATAATATA`, the match of ATATA at position 0 hides the copy at
  position 4, so it finds 2 consecutive copies where there are 3.
- **It looks for other motifs only in some alleles**: when no listed motif covers more than half the allele, and the
  allele length minus the summed lengths of all matches of all listed motifs is greater than the longest
  listed-motif run. Single copies count as matches, and a base that matches several motifs is subtracted once for
  each. With motifs CAG, AG and A, the allele `CAG x5, T x16` (31 bases) is reported as CAG (15 bases), although the
  16 T's are longer, because 31 - 15 - 10 - 5 = 1 is not greater than 15; with CAG alone, 31 - 15 = 16 is, and it is
  reported as T (16 bases).
- **Its other motifs** are 1 to 20 bases long and at most a third of the allele. A candidate must show up as 3
  identical pieces in a row when the allele is cut into pieces of that length starting from its first base, so a
  repeat that is out of step with the allele's start can be missed: `TCAGCAGCAGT` gives no motif, where `strict-lps`
  finds `CAG x 3`. A candidate's length is then its longest run anywhere in the allele, including bases covered by
  the listed motifs. There is no 9-base minimum (5 T's can be reported), and a reported motif can be a rotation of a
  listed motif or a repetition of a shorter unit (AGGAAGGA).
- **Its choice among the motifs it finds itself depends on Python's set order**, which changes from run to run
  unless `PYTHONHASHSEED` is fixed. Set order decides ties between motifs of the same length whose runs are equally
  long, and which motif is reported at once when several of the same length cover more than half the allele, so the
  reported length in bases can change too.

### Measured on HPRC256 alleles

We ran `_find_top_lps_for_allele` on the 186,318 distinct called alleles (4,874,276 sample alleles) of the first
10,000 records on chromosome 22 of the HPRC256 TRGT calls, giving it each record's `INFO/MOTIFS` and the same allele
sequences as `strict-lps` (without the padding base), with Python's random hash seed (no fixed `PYTHONHASHSEED`):

| calculateLPS.py reports | Distinct alleles | Sample alleles |
|---|---|---|
| a listed motif | 123,381 (66.2%) | 95.2% |
| ... with the same number of copies as `strict-lps` | 120,944 (64.9%) | 94.9% |
| ... with one copy fewer (all at motifs whose start matches their end) | 2,437 (1.3%) | 0.3% |
| another motif | 61,920 (33.2%) | 4.4% |
| ... that `strict-lps` also reports as a discovered unit | 30,504 (16.4%) | 2.2% |
| ... that `strict-lps` reports only as a rotation | 2,586 (1.4%) | 0.3% |
| ... that `strict-lps` doesn't report | 28,830 (15.5%) | 2.0% |
| no motif, or the allele is empty | 1,017 (0.5%) | 0.4% |

- When both report the same discovered unit, the values agree for 26,093 of 30,504 alleles. `strict-lps` is lower
  for 3,927, because it counts only copies outside the listed motifs' copies, and higher by one copy for 484, where
  the regular expression comes out one copy short.
- The other motifs that `strict-lps` doesn't report overlap copies of the listed motifs, which `strict-lps` marks
  before searching (17,302, e.g. GTATATAT at an AT locus); cover fewer than 9 bases (7,161, e.g. 5 T's); are a
  rotation of a listed motif (4,289, e.g. AAAGA x3 in `AAAGAAAAGAAAAGAAAAAAAA` at an AAAAG locus, where `strict-lps`
  gives AAAAG 2 copies); are a repetition of a shorter unit, which `strict-lps` reports instead (70, e.g. AAGAAAGA,
  reported as AAGA); or lose out to an overlapping run in the greedy search (8).
- Run again, with another random hash seed, `calculateLPS.py` reports a different motif for 10,779 of the 186,318
  alleles (5.8%), with the same length in bases for all but 45.

## Dependencies

- [clap](https://crates.io/crates/clap) (with the `derive` feature): command-line parsing.
- [flate2](https://crates.io/crates/flate2): reading gzip and bgzip files (`MultiGzDecoder` reads every gzip member,
  which bgzip files need).
- [rayon](https://crates.io/crates/rayon): processing records in parallel.

## Tests

```
cargo test
```

Unit tests cover the strict count (including self-overlapping motifs and runs split by an interruption), marking,
the search's thresholds and tie-breaks, the values of discovered units, genotype parsing, output formatting
(including no-calls and records in which no sample has a called allele) and sequence input. Integration tests run
the binary on the fixture VCFs in `tests/data` (plain text, and bgzip made of several gzip members, also read through
a pipe) and compare the output with `tests/data/small_trgt.expected.tsv`, check that the fixture record in which
every sample is a no-call gets no rows in either mode, and run it on sequences, including lowercase ones, sequences
without a repeat, and arguments that are neither a file nor a sequence.

## License

`strict-lps` is released under the MIT license (see [LICENSE](LICENSE)).
