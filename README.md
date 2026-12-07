# strict-lps

`strict-lps` reads a [TRGT](https://github.com/PacificBiosciences/trgt) VCF and outputs the **strict longest pure segment (LPS)** of each motif within each allele in each
sample. It computes the LPS as the largest number of consecutive exact copies of the motif, starting anywhere in the allele. Its output has the same format as
[trgt-lps](https://github.com/PacificBiosciences/trgt-lps) 0.11.0, but unlike trgt-lps it never joins runs across an
interruption (see [below](#differences-from-trgt-lps-0110)).

Besides computing the LPS of each annotated motif (the motifs listed in `INFO/MOTIFS`), it also looks for and reports the LPS counts of novel motifs that span at least 3+ repeats and at least 9bp of sections of the allele sequence not covered by repeats of the annotated motifs. This additional motif discovery can be disabled by specifying `--only-known-motifs`.

For easier testing, it also allows a DNA sequence to be provided as input on the command-line instead of the VCF path.

## Installation

With [Rust](https://www.rust-lang.org/tools/install) 1.87 or later installed:

```
cargo install --git https://github.com/bw2/strict-lps
```

## Usage

```
strict-lps [--threads N] [--only-known-motifs] [--output lps.tsv.gz] <TRGT_VCF>
strict-lps <SEQUENCE>
```

- `<TRGT_VCF>`: a VCF from TRGT 1.0 or later (see [Alleles](#alleles)), uncompressed, gzipped or bgzipped: a local
  path, a pipe such as `<(bcftools view ...)`, or a `gs://` or `s3://` URL (see [Cloud storage](#cloud-storage)).
- `<SEQUENCE>`: an argument that isn't an existing file or a URL is read as a sequence of A, C, G and T (lowercase or
  uppercase). Anything else is an error.
- `--threads N`: number of threads (default 1). The output doesn't depend on it.
- `--only-known-motifs`: report only the catalog motifs, like trgt-lps, and skip the search for other repeat
  units, which is faster. Not allowed with a sequence.
- `--output FILE`: write the output to this file instead of stdout, gzip-compressed if the name ends in `.gz`. A run
  that fails partway deletes the partial file, unless `FILE` is a device, a named pipe or a symlink.

### Cloud storage

A `gs://` or `s3://` VCF is streamed, not downloaded first, with credentials found as follows:

- `gs://`: the key file named by `GOOGLE_SERVICE_ACCOUNT`, else the file named by `GOOGLE_APPLICATION_CREDENTIALS` or
  written by `gcloud auth application-default login`, else the service account of a Google Cloud machine.
- `s3://`: `AWS_ACCESS_KEY_ID` and `AWS_SECRET_ACCESS_KEY` (plus `AWS_SESSION_TOKEN` if needed), else the role of an
  AWS machine or container. Profiles in `~/.aws` aren't read; `eval "$(aws configure export-credentials --format
  env)"` exports a profile's keys. The bucket's region is looked up automatically.
- Public buckets can be read without credentials by setting `GOOGLE_SKIP_SIGNATURE=true` or `AWS_SKIP_SIGNATURE=true`.

## Output

A tab-separated table, on stdout or in the `--output` file, with the columns `trid` (from `INFO/TRID`), `motif`, and one column per sample. Each
record gets one row per catalog motif, in `INFO/MOTIFS` order, then one row per discovered repeat unit, sorted by
length and then alphabetically. A record in which no sample has a called allele gets no rows.

A sample's value lists the values of its alleles in GT order, separated by commas, with `.` for a missing allele:
`13,16` for a diploid genotype, `5` for a haploid one, `3,.` for `1/.` and `.,.` for `./.`.

The rows of one record of [`tests/data/small_trgt.vcf`](tests/data/small_trgt.vcf):

```
trid           motif   S1     S2     S3     S4
VC:1:300-357   CCCTT   4,10   2,2    10,.   .
VC:1:300-357   ACGT    1,1    0,0    1,.    .
VC:1:300-357   C       9,0    0,0    0,.    .
VC:1:300-357   G       1,0    12,12  0,.    .
VC:1:300-357   ACG     3,0    0,0    0,.    .
```

CCCTT and ACGT are the catalog motifs; C, G and ACG were discovered. S3's genotype is `1/.` and S4's is `.`.

For a sequence, the output is one line:

```
$ strict-lps TTCAGCAGCAGCAGCAGTT
CAG x 5
$ strict-lps ACGTACGTTGCA
no repeat found
```

## How values are computed

### Alleles

The alleles of a record are REF and the ALT alleles. TRGT starts each allele with one padding base (POS is the base
before the repeat), which `strict-lps` drops. TRGT versions before 1.0 wrote no padding base, so for their VCFs
`strict-lps` would drop a real base, which can lower a count by one copy (`trgt merge`, from TRGT 1.1, adds the
padding base to VCFs from any version). Of the FORMAT fields, only GT is used, and alleles that no sample carries are
skipped. Motifs and sequences are compared in uppercase.

### Catalog motifs

A catalog motif's value is its strict LPS in the allele, or 0 if the motif doesn't occur. Overlapping occurrences are
all considered, so motifs that overlap themselves are counted correctly: in `ATATATATAATATAATATA`, the ATATA copies at
positions 4, 9 and 14 form a run of 3.

### Discovered repeat units

This step is skipped with `--only-known-motifs`. In each allele:

1. Every base covered by a copy of any catalog motif is marked, single copies included.
2. A greedy search then takes the qualifying run that covers the most bases (ties go to the shorter unit, then to the
   leftmost run), marks it, and repeats until no run qualifies. A run qualifies if it lies entirely in unmarked bases,
   has at least 3 consecutive exact copies of its unit covering at least 9 bases, and its unit isn't itself a repeat
   of a shorter unit (as AAAA and ATAT are). So 9 C's qualify and 8 don't; AT x5 qualifies and AT x4 doesn't; GTA x3
   qualifies.
3. Each unit is reported as written at the start of its run. Rotations aren't merged, so AT and TA are separate rows.

A record gets a row for each unit found in any of its alleles. A unit's value in an allele is its strict LPS counting
only copies outside the bases marked in step 1. The 3-copy and 9-base thresholds don't apply to values, so a value can
be 0, 1 or 2. For example, at a CCCTT locus, the allele `CCCTT x5, CCCCCCCCC, CCCTT x5` gives C the value 9: the
allele has 12 C's in a row, but the last 3 start a CCCTT copy and are marked.

At variation cluster records whose catalog motifs include motifs of 1 to 3 bases, single copies of those motifs can
cover almost the whole allele, leaving little to search. For example, at the TYMS cluster `VC:18:666891-667618`, whose
motifs include GAT, TGA and TGG, a median of 0.6% of each allele is left unmarked in the HPRC256 calls (TRGT calls for
256 PacBio-sequenced samples of the Human Pangenome Reference Consortium), and no unit is found.

### A single sequence

Nothing is marked. `strict-lps` runs the search above on the whole sequence and prints the first run it would take:
its unit and number of copies, which is the unit's strict LPS in the sequence. The unit is written as it appears at
the start of the run, so `TGCAGCAGCAGCAGTT` gives `GCA x 4`: the G before the first CAG starts an equally long run of
GCA further left.

## Performance

On chromosome 22 of the HPRC256 calls (100,032 records, 256 samples, 323 MB bgzipped), `--threads 4` took 12 to 17
seconds and at most 0.4 GB of memory on an Apple laptop, and 6 seconds with `--only-known-motifs`. Records are
processed in batches, so memory use doesn't grow with the size of the VCF.

## Differences from trgt-lps 0.11.0

The source code of trgt-lps isn't public. Running it on edited VCF records, and comparing its values with the strict
count on the HPRC256 alleles, showed that it:

- **Joins runs across interruptions**, and at long motifs across single substitutions: `CCCTT x25, CCTT, CCCTT x25`
  gets 50 from trgt-lps and 25 from `strict-lps`. At TYMS (`18-666891-667632-GATGGT`), trgt-lps gives a median of 20
  GATGGT copies, though no allele has more than 11 in a row.
- **Often gives 0 for a single copy**, and for short runs (under about 6 bases) in the middle of an allele.
- **Is sometimes one copy short** when a copy is followed by an extra base: `CCCTT x10, CCCTTC, CCCTT x10` gets 10,
  though it has 11 consecutive copies.
- **Includes the padding base**, which can add a copy.
- **Reports only the catalog motifs**, like `strict-lps --only-known-motifs`.
- **Differs in two edge cases**, neither of which occurs in the HPRC256 calls: it writes 0 for a sample column without
  a GT field (`strict-lps` writes `.`), and it leaves out a record whose only called alleles follow a missing one, as
  in `./0` (`strict-lps` reports it).

Counting the padding base as trgt-lps does, trgt-lps's value equals the strict count for 96.7% of the 3.3 billion
pairs of an HPRC256 sample allele and a locus motif, is lower for 1.7% and higher for 1.6%. Differences are more
common at variation cluster records and at longer motifs.

## Differences from calculateLPS.py

From the code of the Zuchner lab's
[`calculateLPS.py`](https://github.com/ZuchnerLab/AoU_TRs_PLVI_Manuscript/blob/main/scripts/calculateLPS.py)
(`_find_top_lps_for_allele`), it:

- **Reports one motif per allele, with its longest run in bases**: the motif whose run is longest, except that the
  first motif whose run covers more than half the allele is reported at once (with the motifs AT and TA,
  `TATATATATATA` is reported as AT, 10 bases). `strict-lps` reports a copy count for every catalog motif and every
  discovered unit.
- **Finds runs with leftmost, non-overlapping regular expression matches**, which can miss a copy of a motif that
  overlaps itself: in `ATATATATAATATAATATA` it finds 2 consecutive ATATA copies instead of 3.
- **Looks for other motifs only in some alleles**: when no catalog motif covers more than half the allele, and the
  allele length minus the total length of all catalog motif matches (single copies included) is greater than the
  longest catalog motif run.
- **Finds other motifs only in step with the start of the allele**: it cuts the allele into pieces of the unit length,
  starting from its first base, and needs 3 identical pieces in a row, so `TCAGCAGCAGT` gives no motif where
  `strict-lps` finds `CAG x 3`. These motifs are 1 to 20 bases long (at most a third of the allele), need no 9-base
  minimum, can be a rotation of a catalog motif or a repeat of a shorter unit, and their runs are measured anywhere in
  the allele, including over copies of the catalog motifs.
- **Depends on Python's set order** when choosing among the motifs it finds, so its output can change from run to run
  unless `PYTHONHASHSEED` is fixed.

On the 186,318 distinct alleles of the first 10,000 chromosome 22 records of the HPRC256 calls, it reported a catalog
motif for 66.2% of them (95.2% of sample alleles), with the same number of copies as `strict-lps` for 98% of those.
Rerunning it with another hash seed changed the reported motif for 5.8% of the alleles.

## Tests

```
cargo test
```

Unit tests compare the strict count and the greedy search with brute-force versions; integration tests run the
program on the VCFs in `tests/data`.

## License

MIT (see [LICENSE](LICENSE)).
