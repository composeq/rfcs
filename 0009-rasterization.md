---
rfc: 9
authors: [Nezar Abdennur]
status: Draft
type: Kernel semantics
created: 2026-11-18
discussion: null
supersedes: null
---

# RFC 0009: Rasterizing intervals onto positions and bins

## Summary

Define two operations that turn a table of records located on a reference
into a signal: **event rasterization**, which maps each record to a set of
(position, weight) contributions under a named *position rule* (5′ end, 3′
end, fragment midpoint, or full span), and **grid aggregation**, which reduces
contributions, or any interval table, onto a grid of bins (the input intervals
themselves, uniform reference bins, or caller-supplied intervals) with a named
aggregate. The RFC fixes the rules that tools disagree on today: whether
deletions and introns are covered, where a reverse read's 5′ end is, what a
shift does to each end, what happens at contig edges, what an empty bin looks
like, and which of two "means" is meant. Which records take part is the
caller's filter, applied before the operation, and which shift a protocol
wants is the caller's knowledge; both are recorded, not ruled. Outputs are the RFC
0004 signal forms (interval runs, dense windows) plus two sparse forms defined
here (points and boundary deltas). The contract is the Arrow stream.

## Motivation

Every member project rasterizes, and no two agree:

- **The same BAM gives different coverage.** bedtools `genomecov` counts a
  deletion as covered; `samtools depth` does not unless `-J`. mosdepth and
  `mpileup` count an overlapping mate pair once; `samtools depth` and bedtools
  count it twice. mosdepth and polars-bio drop flags `0x704` by default;
  bedtools and deepTools drop nothing; quadrat drops `0xF04`.
- **"Binned coverage" means three things.** deepTools `bamCoverage` at
  `binSize > 1` counts reads overlapping a bin; mosdepth `--by` reports the
  mean per-base depth; `samtools bedcov` reports the sum. They differ by a
  factor of about read length over bin size.
- **"Mean" has two denominators.** pyBigWig, pybbi and UCSC `mean` divide by
  covered bases; UCSC `mean0`, pybigtools `uncovered=0`, CREsted's
  `target="mean"` and the deepTools/mosdepth pileups divide by all bases.
- **Tn5 shifts are applied to different ends by different tools.** ArchR and
  SnapATAC2 use `+4/−5`, quadrat expresses the same intent as
  `start_shift=4, end_shift=-4`, and chrombpnet's shift detector accepts any
  pair in `{3,4,5} × {−4,−5,−6}`. Whether the shifted position is `end` or
  `end − 1` for a reverse read is a known inter-tool ambiguity.
- **Representations don't round-trip.** polars-bio `depth` stores coverage as
  `Int16`, which cannot hold a depth above 32,767. quadrat emits boundary
  deltas, polars-bio emits runs, ArchR emits a sparse tile matrix, and nothing
  states that these are views of the same signal.

GIQL issue #246 (`RASTERIZE`) has the most developed design for the grid half
and found that three query plans produce bit-identical output, but it has no
specification to test against. quadrat's `Aggregate` (commit `005e0f5`) has the
most explicit statement of the event half. This RFC joins the two so that GIQL,
quadrat, oxbow and polars-bio can implement one operation and check each other.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174.

### Scope and inputs

1. **Two operations.** This RFC defines **event rasterization** (§A) and
   **grid aggregation** (§B). A full pileup is A followed by B. B alone
   serves interval and signal tables that need no position rule (bedtools
   `map`, bioframe `coverage`).

2. **Input tables** use the RFC 0001 locus columns (rule 1): `chrom`, `start`,
   `end` and, when present, `strand`, in the canonical 0-based half-open
   convention (RFC 0001 rule 3). An implementation MUST reject an input whose
   position columns are labeled `composeq:base = "1"` on `start` (RFC 0001
   rule 5) unless it
   converts first. Alignment inputs are RFC 0006 tables and additionally use
   `flags`, `cigar` (`List<Struct<op, len>>`) and `template_length`. Signal
   inputs are RFC 0004 interval tables
   (`chrom, start, end, value`).

3. **Contig lengths** are required by both operations. They come from the
   caller, or from a side channel of the input (RFC 0001 rule 16); the stream
   does not carry them. A record on a contig not in the list MUST be dropped.
   If neither source names a length, an implementation MUST refuse rather
   than guess.

### A. Event rasterization

4. **Definition.** Event rasterization maps each input record to zero or
   more **contributions** `(chrom, pos, strand, weight)` under one position
   rule, then sums weights per `(chrom, pos, strand)`. Its output is a sparse
   table (§C). Which records take part is not the operation's concern: a
   caller that wants only some of them (mapped, primary, non-duplicate,
   above a mapping quality) filters the input table first, as it would before
   any other operation. The predicate conventionally used for alignments, and
   the defaults quadrat, mosdepth and polars-bio give it, are recorded in the
   Rationale so that two pileups can be compared knowingly; they are not
   rules here. One exception is structural, not a filter: a record with flag
   `0x4` set contributes nothing under any rule, whatever the caller passed.
   RFC 0006 lets a *placed* unmapped read keep `chrom` and `start` (its
   rules 3 and 7), but that placement is its mate's, not an alignment, and
   rasterizing it would count a read that aligned nowhere.

5. **Record span.** For an alignment, `start` is the leftmost aligned
   reference base and `end` one past the rightmost, as RFC 0006 defines them:
   soft and hard clips are outside the span; `D` and `N` operations are inside
   it. For an interval input, `start` and `end` are taken as given. A record's
   **5′ end** is `start` on the forward strand and `end − 1` on the reverse
   strand; its **3′ end** is the other one. A record is reverse when its
   `strand` is `-`, or, for a table without a `strand` column, when flag
   `0x10` is set; a record with null or `?` `strand` is treated as forward.

6. **Shifts.** `start_shift` and `end_shift`, default `0`, are added to
   `start` and `end` respectively **before** a position is taken. Therefore
   `start_shift` moves a forward record's 5′ end and a reverse record's 3′
   end; `end_shift` moves a reverse record's 5′ end and a forward record's 3′
   end. Shifts are permitted under `five_prime` and `three_prime` only; under
   `midpoint` and `span` a nonzero shift is an error. Which shift a protocol
   calls for (the Tn5 offsets of ATAC-seq, a fragment-end correction) is the
   caller's knowledge, not this RFC's; the Rationale works one example.

7. **Position rules.** Exactly one of:
   - `five_prime`: one contribution at the 5′ end, after shifts.
   - `three_prime`: one contribution at the 3′ end, after shifts.
   - `midpoint`: one contribution per **fragment**, taken from the one record
     of a pair whose `template_length` is positive. The fragment is
     `[start, start + tlen)` for a forward record and `[end − tlen, end)` for
     a reverse one, so both mates describe the same fragment. The position is
     the fragment's leftmost base plus `(tlen − 1) // 2`: the central base, or
     the lower of the two central bases when the length is even. A record
     whose `template_length` is zero, negative or null contributes nothing;
     an unpaired record therefore never does. `midpoint` is always
     unstranded (rule 9).
   - `span`: one contribution of the record's weight at every base in
     `[start, end)`. Deletions (`D`) are covered. Skipped reference (`N`) is
     handled by `spliced`:
     - `spliced = false` (default): an implementation MUST refuse the
       operation if any qualifying record's CIGAR contains `N`, naming the
       first such record. It MUST NOT silently cover the intron.
     - `spliced = true`: each `N` run is left uncovered, so the record covers
       the bases its `M`, `D`, `=` and `X` operations consume, as
       `samtools depth -J` and bedtools `-split` count them (bedtools `-split`
       also uncovers `D`; this RFC does not).

   Implementations MUST emit `span` contributions in the boundary-delta form
   (§C, form c) or in a form that integrates to it exactly.

8. **Weight.** Every contribution carries a weight. It is `1` unless the
   caller names a column of the input to take it from, in which case it is
   that record's value in that column. No column name is implied by default.
   A null weight contributes nothing.

9. **Strand.** With `stranded = true` each contribution goes on the strand of
    the record that produced it (`+` for forward, `-` for reverse), so the
    output has a `strand` column with two tracks. With `stranded = false` both
    strands pool into one track and the output has no `strand` column. The
    default is `stranded = true` except under `midpoint`, where
    `stranded = true` is an error: the positive-TLEN mate is nearly always the
    forward one, so a strand split would say nothing about the fragment.

10. **Overlapping mates.** Two records of one pair that cover the same base
    are counted twice under `span`, and each mate contributes under
    `five_prime` and `three_prime`. This is bedtools' and `samtools depth`'s
    behavior, not mosdepth's or `mpileup`'s; counting a pair's overlap once is
    a different operation (see Future possibilities), not an option of this
    one.

11. **Bounds.** A contribution whose position lies outside `[0, length)` of
    its contig, including one moved there by a shift, is dropped, not clamped.
    `span`
    instead clips to the contig: a record ending on or past the contig's
    length closes with `−1` at `length`, one starting at or past `length`
    contributes nothing, and a skipped run's events are clipped the same way.
    After clipping, the deltas on every contig sum to zero.

12. **Scaling.** `scale_factor`, default `1.0`, multiplies every aggregated
    value exactly once, after accumulation and after grid aggregation if §B
    follows. It MUST NOT be applied to the deltas of form (c): form (c) always
    encodes the unscaled signal, so a consumer that integrates it reads the
    unscaled values correctly without any metadata (RFC 0001 rule 16). A
    producer asked to scale either integrates before emitting or reports the
    factor with the other parameters (rule 23) for the consumer to apply.

### B. Grid aggregation

13. **Definition.** Grid aggregation takes an **input** table of intervals
    with a column `value` (the output of §A, an RFC 0004 interval table, or
    any interval table in which the caller has named a column `value`), and
    a **grid**, and emits
    one row per grid cell with one or more aggregates of the input intervals
    that overlap the cell.

14. **Grids.** One of (names from GIQL #246):
    - `self`: the cells are the maximal intervals on which the set of
      overlapping input intervals is constant, i.e. the output of
      `DISJOIN(input)`. Cells where no input interval lies are not emitted.
      This is bedtools `genomecov -bg`, mosdepth per-base runs and pyranges
      `coverage_ranges`.
    - `reference`: a uniform tiling as RFC 0003 defines it: bins of
      width `bin_size` on every contig from 0, the last bin truncated at the
      contig length and kept, rows in contig order. This is cooler's bin
      table, bioframe `binnify` and deepTools' tiling. The cell table is
      `chrom, start, end`, and the row number identifies the bin; it MAY
      carry that number as a `bin_id` column (`Int64`). The width of a bin
      is `end − start` on its row; a consumer MUST NOT need `bin_size` from
      anywhere else to read the table (RFC 0001 rule 16).
    - `fixed`: a caller-supplied interval table, in the caller's row order,
      possibly overlapping and unsorted. Every cell is emitted, in input
      order, with `grid_index` (`Int64`, the 0-based row index of the cell in
      the caller's table) so that a cell can be matched back even when cells
      repeat. This is bedtools `map`, bioframe `coverage`/`count_overlaps`,
      and UCSC `bigWigAverageOverBed` without BED12 blocks.

15. **Membership.** An input interval `[s, e)` is a member of cell `[a, b)`
    iff `max(s, a) < min(e, b)`; its **overlap length** is
    `min(e, b) − max(s, a)`. An empty input interval (`s == e`) is a member of
    no cell. A point from form (b) is the interval `[pos, pos + 1)`.

16. **Aggregates.** An implementation MUST offer the first five and SHOULD
    offer the summary. Names are fixed, and each aggregate is emitted under
    its own name as the column name, so that which statistic a column holds
    is in the data (RFC 0001 rule 16):

    | Name | Definition over members of a cell | Type |
    | --- | --- | --- |
    | `count` | number of member intervals | `Int64` |
    | `sum` | Σ value | `Float64` |
    | `coverage` | number of bases of the cell covered by ≥ 1 member (breadth) | `Int64` |
    | `overlap_sum` | Σ value × overlap length | `Float64` |
    | `overlap_frac_sum` | Σ value × overlap length / (e − s) | `Float64` |
    | `summary` | the UCSC summary, six columns `bases_covered, min, max, sum, sum_squares, nan_count` over the **per-base** values of the covered bases of the cell (defined below) | six columns |
    | `first` | the value at the first covered base of the cell | `Float64`, null when none |
    | `last` | the value at the last covered base of the cell | `Float64`, null when none |

    `coverage` is bioframe's and polars-bio's `coverage` and bedtools
    `coverage`'s "bases covered"; it is not depth. `count` is deepTools'
    binSize > 1 rule and GIQL's default `COUNT(*)`; a split alignment counted
    under `self`-grid first then re-binned counts once per cell it touches.
    `overlap_frac_sum` assigns each interval's value to cells in proportion to
    the part of it that falls in each, so the sum over all cells equals the sum
    over all intervals (cooler's and GIQL's `overlap_length` weighting).
    **The UCSC summary** is this RFC's definition, and RFC 0004's summary
    form names it (its rule 13). For a cell `[a, b)` over per-base values,
    let *n* be the number of bases in the cell that have a value, NaN
    included (RFC 0004 rule 4: NaN is data), and *k* the number of those
    whose value is NaN. Then `bases_covered = n` (UCSC's `validCount`;
    `Int64`), `nan_count = k` (`Int64`), and `sum = Σ value`, `sum_squares =
    Σ value²`, `min` and `max` are over the `n − k` numeric bases (`Float64`;
    the sums because a sum over many `Float32` values loses precision in
    `Float32`, and a sum is this RFC's computed value, not a source value
    under 0001 rule 9). `min` and `max` are null when `n − k = 0`; `sum` and
    `sum_squares` are then 0. NaN values are thus excluded from the numeric
    statistics and counted, as HiGlass hitile does, so that one NaN base
    does not poison every cell above it in a pyramid; `nan_count` is what
    makes the mean recoverable (rule 17). `nan_count` is nullable: a source
    that cannot say how many of its bases were NaN (a stored bigWig zoom
    level, RFC 0004 rule 15) leaves it null. **Merge identity:** the
    summaries of two disjoint cells combine to the summary of their union by
    `bases_covered + bases_covered`, `nan_count + nan_count` (null if either
    is null), `min(min, min)`, `max(max, max)`, `sum + sum`, `sum_squares +
    sum_squares`, with null `min`/`max` as the identity. This is what makes
    the summary an aggregate state: pyramids are built by repeated merging,
    and the conformance suite tests it. When the summary is nested inside
    another column it is the struct `Struct<bases_covered, min, max, sum,
    sum_squares, nan_count>` with these types. `first` and `last` are the
    per-base values at the cell's first and last covered bases (NaN kept,
    since it is the value there); they merge as `first` of the left cell and
    `last` of the right, and they are what a value-preserving line
    rendering (M4) needs beside `min` and `max`. Selecting a *member record*
    of a cell (the first by start, the one with the largest value) is a
    different operation, not a statistic of this RFC.

17. **Uncovered bases, and derived statistics.** The per-base statistics
    (`summary`, `first`, `last`, and the derived statistics below) take one
    parameter, `uncovered`, which says what a base no member covers is worth
    before aggregation (pybigtools' `values(uncovered=)`):
    - `uncovered = null` (the default): uncovered bases take part in no
      statistic; a cell with no covered base has `bases_covered = 0` and
      null `min`, `max`, `first`, `last` and means.
    - `uncovered = 0`: every uncovered base is taken to have the value 0, so
      no cell is empty, `bases_covered` counts every base (and `coverage_frac`
      is 1), and the statistics are over all `b − a` bases.

    Which it was is in the column name: a per-base statistic computed under
    `uncovered = 0` carries the suffix `0` (`mean0`, `min0`, `max0`,
    `std0`, `first0`; `sum` and `sum_squares` are unchanged by zeros and keep
    their names), so a consumer reads the column correctly without the
    parameter record (RFC 0004 rule 13). No other fill value is a statistic
    anyone names; a consumer that wants uncovered bases to read as some
    other number applies it to the output under RFC 0001 rule 12. The
    member statistics (`count`, `coverage`, `overlap_*`) do not depend on
    `uncovered`.

    Derived statistics are computed from the summary, not stored beside it
    unless asked for. An implementation that emits one MUST use its name as
    the column name, and MUST NOT expose a bare `mean`, which RFC 0004 rule 13
    rejects as a name:

    | Name | Definition |
    | --- | --- |
    | `mean` | `sum / (bases_covered − nan_count)`; null when that is 0 or `nan_count` is null (pyBigWig, pybbi, UCSC `mean`) |
    | `mean0` | `mean` under `uncovered = 0`: `sum / ((b − a) − nan_count)` (UCSC `mean0`, pybigtools `uncovered=0`, mosdepth `--by`, Bioconductor `binnedAverage`) |
    | `std` | `sqrt(sum_squares / n − (sum / n)²)`, `n = bases_covered − nan_count`; null when `n = 0` |
    | `coverage_frac` | `bases_covered / (b − a)` (UCSC `coverage`; named to avoid this RFC's `coverage` count) |

18. **`summary` needs disjoint input.** The UCSC summary is defined over
    per-base values, so its input is a table whose intervals do not overlap
    within a strand and whose `value` is the value at every base of the
    interval: the output of §A, an RFC 0004 interval table from a bigWig, or
    any form (a) table. A general interval table, where members overlap, has
    no per-base value until one is chosen; the caller makes it disjoint first
    (grid aggregation with the `self` grid and `sum` gives per-base depth)
    and then takes `summary` of the result. An implementation MUST reject
    `summary` over an input it cannot show to be disjoint rather than
    choosing a reduction for the caller.

### C. Output forms

19. **Four forms.** An implementation MUST emit (a) and SHOULD emit the others
    on request. All carry the RFC 0001 locus columns and labels (its rule 5) and
    MAY carry `strand` (rule 9).
    - **(a) Interval runs**: the RFC 0004 interval form `chrom, start, end,
      value[, strand]`, with `value` constant on `[start, end)`, runs maximal
      (adjacent runs with equal value and strand MUST be merged), sorted by
      `chrom, start`, non-overlapping within a strand, and **zero-valued runs
      absent**. Canonical for sparse output and the form the oracle compares.
      `value` is the one statistic §A produces, the summed weight at each
      base (rule 8); §B output never uses the name `value` (rule 20).
    - **(b) Points**: `chrom, pos[, strand], value`, one row per position with
      a nonzero value, sorted. Canonical for `five_prime`, `three_prime` and
      `midpoint`. Equivalent to (a) with `start = pos, end = pos + 1`.
    - **(c) Boundary deltas**: `chrom, pos[, strand], delta`, one row per
      position where the signal changes, sorted. **Integration rule:** the
      value at base `p` is the sum of `delta` over rows with the same `chrom`
      and `strand` and `pos ≤ p`; form (a) is the maximal runs of that
      function with zero runs dropped. Each contig's deltas MUST sum to zero
      (rule 11), and the deltas are never scaled (rule 12). Canonical for
      `span` before integration (quadrat's `coverage_deltas`); it is the GIQL
      #246 sweep-line intermediate.
    - **(d) Dense per-window**: the RFC 0004 dense summary form (or, for the
      summed weight of §A at base resolution, its dense window form): §B run
      with a `fixed` grid of equal-width cells, laid out one row per window
      with the cells as list elements (RFC 0004 rule 16). Slicing (RFC 0008)
      produces the base-resolution case from form (a) and nothing coarser;
      binned windows are this RFC's. Every cell of a window has a slot.

20. **Grid cells.** §B output is one row per grid cell: under `self`, form
    (a) with the aggregate's name (rule 16 or 17) in place of `value`; under
    `reference` and `fixed`, the cell table with one column per requested
    aggregate, named as in rules 16 and 17. The column name is the only
    statement of which aggregate a column holds, and the cell's `start` and
    `end` are the only statement of its width (RFC 0001 rule 16). Under
    `reference`, cells with no member MAY be omitted (sparse) or emitted with
    the empty-cell values of rule 21 (dense); either reads correctly, because
    absence means what rule 21 says, and the choice SHOULD be reported with
    the parameters (rule 23). Under `fixed`, every cell is emitted.

21. **Empty cells and bases.** In forms (a), (b) and (c), a base or cell with
    no contribution is **absent**; absence means zero for `count`, `sum`,
    `coverage` and `overlap_*`, and "no data" for `summary`, `first`, `last`
    and the means. In form (d) every base is present: `count`-like aggregates
    hold `0`, and `summary.min`, `summary.max`, `first`, `last` and `mean`
    slots with no data are null (`mean0` and `coverage_frac` are 0 there, by
    definition; under `uncovered = 0` no slot is empty, rule 17) with a
    declared fill the consumer applies under RFC 0001 rule 12. Out-of-contig bases of a
    window are RFC 0008's concern, not this RFC's.

22. **Types.** Positions follow RFC 0001 rule 6. Weighted accumulation MUST be
    in `Float64`; the emitted `value`, `sum` and `overlap_*` MAY be narrowed
    to `Float32` once, after scaling, and `summary` sums stay `Float64`
    (rule 16). Unweighted counts (`count`, `coverage`, integer-weight
    `span` depth and `delta`) MAY be emitted as integers, in which case the
    type MUST be `Int32` or `Int64`; a producer that uses `Int32` MUST report
    an error on overflow and MUST NOT wrap or saturate. `Int16` is not
    permitted (polars-bio `depth` today).

23. **Parameters are out of band.** What an output *means* is in its data:
    the aggregate a column holds is its column name (rules 16, 17 and 21),
    the summed weight of §A is `value` or `delta` (rule 19), and the width of
    a cell is `end − start` (rule 14). The parameters the operation ran with
    (position rule, shifts, `spliced`, `stranded`, the weight column, grid
    kind and `bin_size`, requested aggregates, `uncovered`, `scale_factor`,
    whether empty cells were omitted, and the predicate the caller filtered
    the input with before the operation) are facts about the
    operation, not about the stream, and a consumer reads every value
    correctly without them. A producer therefore MUST NOT put them in Arrow
    metadata under a new key, and this RFC defines no `composeq:` key (RFC
    0001 rule 16). A producer SHOULD make the parameters available through a
    side channel next to the stream (RFC 0001 rule 16), as quadrat's manifest
    already does, so that two outputs can be compared or merged knowingly.
    The output carries `composeq:schema` and `composeq:base` as RFC 0001
    rule 16 provides: `signal/0.1` for form (a),
    `signal-summary/0.1` or `signal-summary-dense/0.1` for §B output under
    RFC 0004's names, and `rasterization-points/0.1` and
    `rasterization-deltas/0.1` for forms (b) and (c), which this RFC defines.

## Rationale and alternatives

**Two operations instead of one.** A single "pileup" that goes from BAM to
binned signal hides the question of whether a bin holds overlapping reads,
summed depth or mean depth. Splitting at the sparse-signal boundary makes the
choice explicit: §A decides what a record contributes, §B decides how a cell
reduces. GIQL #61 proposed the same split (a core operator with strand, shift
and scale as plain SQL around it).

**quadrat's definitions adopted.** The record span, 5′/3′ ends, the midpoint
rounding, the shift semantics, deletion coverage, the `spliced` refusal, contig
clipping and the delta form are taken from quadrat's `Aggregate` docstring
verbatim where sound. They are the only existing text that pins these down,
and quadrat has test coverage for them. One departure: quadrat's record
filter (`exclude_flags`, `require_flags`, `min_mapq`, the template-length
bounds) is part of its `Aggregate`; here it is the caller's predicate on the
input, applied before the operation and recorded in the Rationale, because a
filter is a transform on the table and not a property of rasterization.

**The record filter is the caller's, and here is the conventional one.** An
earlier draft made the filter a parameter of event rasterization, with
`exclude_flags`, `require_flags`, a MAPQ threshold and template-length
bounds. A filter is a predicate on the input table and applies before any
operation; building one into this operation would couple it to alignment
inputs (the draft had to say "for non-alignment inputs the filter does not
apply") and put a question that belongs to the predicate (whether MAPQ 255
is null or 255) into the kernel. The predicate the tools use is still worth
recording, because two pileups built with different predicates differ in
ways no output column shows: quadrat skips flags `0xF04` (unmapped,
secondary, QC-failed, duplicate, supplementary); mosdepth and polars-bio skip
`0x704`, keeping supplementary records, which counts a chimeric fragment at
two places under `five_prime` and inflates depth at the second locus under
`span`; bedtools and deepTools skip nothing by default. A MAPQ threshold,
under RFC 0006, sees 255 as null; a producer that wants it to pass every
threshold, as quadrat does, says so. A caller reports the predicate it
applied with the other parameters (rule 23).

**A worked shift: Tn5.** Under `five_prime`, `start_shift = 4,
end_shift = -4` places a forward read's insertion at `start + 4` and a
reverse read's at `end − 1 − 4 = end − 5`, both on the central base of the
9 bp duplication, so the two reads flanking one insertion report the same
position. The "`+4/−5`" of ArchR and SnapATAC2 is `end_shift = -5` in these
terms, one base left of center for reverse reads; which a given tool uses,
and whether its arithmetic is 1-based, is that tool's documentation to
settle. This RFC defines what a shift does to each end and no more.

**Refusing `N` without `spliced`, instead of a default.** bedtools covers the
intron by default and splits it with `-split`; `samtools depth` never covers it
and covers `D` only with `-J`. Neither default is right for both DNA and RNA.
A refusal costs one extra flag on RNA-seq input and prevents a silently
intron-covering coverage track, which has no legitimate use.

**Overlapping mates counted twice.** Counting once requires pairing mates,
which needs either name-sorted input or a lookahead buffer, and breaks the
one-record-at-a-time model that lets §A run as a SQL projection. It is also
what bedtools, `samtools depth` and deepTools do, so the default matches the
majority. mosdepth's once-counting is the right answer for depth-of-coverage
QC, and it is a different operation (pair the mates, then rasterize the
fragment), noted under Future possibilities.

**Drop, not clamp, shifted events.** A clamped event piles up at the contig
edge and invents signal; a dropped one is absent. ArchR drops fragments
outside `[1, chromLength]`. `span` clips instead because a span that reaches
the edge genuinely covers the bases up to it.

**Drop counts are the API's to surface, not the stream's.** Rules 3 and 11
drop records and contributions, and a caller should be able to learn how
many, so that a shift that lost events does not pass unnoticed. An earlier
draft said the count SHOULD be reported, which named no place and could not
be checked: the output has no row for it, and metadata is not the place
(rule 23). How an implementation tells its caller is its API's business, as
the parameters it ran with are: a return value beside the batch, a warning,
a manifest entry. quadrat's manifest and the reference kernel's report both
carry the count.

**Contig lengths from the caller, not the stream (rule 3).** Every grid, every
clip and every tiling engine needs them, for every query, and none of that
work is done per batch: an engine takes the lengths once from the index, the
header or the genome it serves. Putting them in a window's metadata would
repeat a fact the engine already holds and would not survive the first
operation that drops metadata (RFC 0001, Rationale).

**Boundary deltas as a defined form.** Deltas are two rows per record, are
produced by a plain projection plus `GROUP BY`, and integrate to runs with a
cumulative sum. GIQL #246's sweep-line plan and quadrat's `coverage_deltas`
both already produce them. Defining the integration rule makes them a lossless
encoding of (a) rather than an implementation detail. The cost is that a
consumer must integrate before it can read a value.

**`mean` and `mean0` both named, bare `mean` forbidden.** The notes found the
same word meaning two things in seven tools. Naming both after UCSC
`bigWigAverageOverBed`, the one tool that always reports both, costs nothing.
Behind the two names is one parameter, `uncovered` (rule 17), taken from
pybigtools, which keeps what an uncovered base is worth *before* aggregation
apart from the fills a consumer applies afterwards (`composeq:fill`,
`composeq:fill_oob`); the name suffix is how the parameter stays visible in
the data without a `min0`/`max0`/`std0` zoo being defined one by one.

**NaN excluded and counted.** Under IEEE propagation one NaN base makes a
whole cell's `sum`, `mean`, `min` and `max` NaN at every level of a pyramid
above it. Excluding NaN from the numeric statistics while counting it
(`nan_count`) is datashader's semantics (`count()` counts glyphs, `count(col)`
counts non-NaN values, `sum`/`min`/`max`/`mean` skip NaN), GIS resampling's
`skipna`, and HiGlass hitile's `nan_count`; the explicit count is what keeps
the summary mergeable.

**Float64 accumulation, integer counts allowed.** Summing many `Float32`
weights drifts; summing in `Float64` and narrowing once does not, at
negligible cost. Integer depth is exact and compact, which is why every depth
tool uses it; `Int16` is excluded because 32,767 is exceeded routinely at
mitochondrial, rDNA and amplicon loci.

**Doing nothing.** Each project keeps its own pileup. GIQL #246 has no oracle
but bedtools; quadrat's tracks and polars-bio's `depth` cannot be compared
without reading both codebases; and the `mean`/`mean0` and Tn5 ambiguities
continue to produce silently different training targets.

## Prior art

Checked against source code and specifications on 2026-11-17.

- **bedtools `genomecov` / `coverage` / `map`**: the vocabulary for forms (a)
  (`-bg`, zeros absent; `-bga`, zeros present) and per-base output (`-d`
  1-based, `-dz` 0-based nonzero). `-split` uncovers `N` and `D`; `-5`/`-3`
  are the 5′ and 3′ rules; `-scale` is `scale_factor`; `coverage` reports
  count, bases covered, length and fraction; `map -o` is the `fixed` grid.
- **mosdepth**: CIGAR-walked depth, `-F 1796`, mates counted once, `--by`
  reporting `mean0` per window, quantized runs. The reference for depth QC
  and the model for the mate-overlap-once operation under Future possibilities.
- **samtools `depth` / `mpileup` / `bedcov`**: `D` uncovered unless `-J`,
  `-s` for mate overlap, `-a` for zero positions, `bedcov` as the sum
  aggregate over regions.
- **deepTools 4.x**: pileup at `binSize = 1`, reads-overlapping-bin
  (`count`) above it, last bin short and kept, `--Offset` for 5′ positions,
  RPKM/CPM/BPM/RPGC as post-hoc scaling.
- **bioframe `coverage` / `count_overlaps`, polars-bio `coverage` /
  `count_overlaps`**: breadth and count on a `fixed` grid; `binnify` as the
  `reference` grid with a short last bin.
- **polars-bio `depth`**: runs `contig, pos_start, pos_end, coverage(Int16)`,
  `filter_flag=1796`, 1-based by default. The cautionary case for rule 22.
- **pyranges `coverage_ranges`**: runs with zeros omitted, stranded by
  default, `value_col` for weights; `to_bigwig` normalizes to RPM by default.
- **GIQL #246 `RASTERIZE`**: self / `grid :=` / `bin :=` modes, `agg :=` with
  default `COUNT(*)` and reserved `overlap_length`, `COVERAGE(t)` sugar, and
  the finding that `GROUP BY`, sweep line and `DISJOIN` plans agree
  bit-for-bit on 99.4 M cut sites. Its `zeros :=` question is rule 20.
- **HTSeq `GenomicArray`** (step or ndarray storage, optionally stranded) and
  **Bioconductor `coverage` / `RleList`, `binnedAverage`, `tileGenome`**:
  run-length signal as a first-class type; `binnedAverage` is `mean0`.
- **ArchR, SnapATAC2, chromBPNet**: Tn5 conventions (`+4/−5`, both fragment
  ends as insertions, 500 bp tiles, `binarize`), SnapATAC2's
  `paired-insertion` (a fragment counts once per bin), chromBPNet's shift
  whitelist showing how loose practice is.
- **MACS3**: extends reads to fragment length before piling up; a `span` over
  a shaped interval, which the shifts here do not express (see Future
  possibilities).
- **UCSC `bigWigAverageOverBed`**: `size, covered, sum, mean0, mean`; the
  source of rule 17's names.
- **quadrat `Aggregate` (`005e0f5`)**: the basis of §A.
- **cooler** (`pos // binsize` bins, bin table plus sparse pixel table) and
  **clodius** (sum/mean tile pyramids): the `reference` grid and the summary
  struct as a merge-able aggregate state.

## Migration

- **quadrat.** Rename `unstranded` to `stranded` (inverted). Its record
  filter stays as it is but is understood as the predicate applied before the
  operation; its parameters (`exclude_flags`, `require_flags`, `min_mapq`,
  the template-length bounds) go in the manifest with the others, which is
  already the side channel of rule 23 and stays out of the Parquet metadata.
  Whether MAPQ 255 passes a threshold is then quadrat's choice to state, not
  this RFC's. Everything else in `Aggregate` already conforms.
  The `read_manifest` integration of deltas is rule 19(c).
- **polars-bio.** `depth` should emit `chrom, start, end, coverage` 0-based
  (RFC 0001 migration), widen `coverage` to `Int32` or `Int64` with overflow
  checked, and either change `filter_flag` to `0xF04` or document the
  difference. `coverage` and `count_overlaps` are the `fixed`-grid `coverage`
  and `count` aggregates and need only the output names.
- **GIQL.** `RASTERIZE` maps onto §B: the self grid is `grid = self`,
  `grid := t` is `fixed`, `bin := N` is `reference`; `agg := COUNT(*)` is
  `count`, `agg := SUM(v)` is `sum`, `overlap_length` weighting is
  `overlap_sum`. §A is expressible as a projection before `RASTERIZE`, and
  `COVERAGE(t)` should mean `span` + `self` + `count`. `zeros :=` is rule 20.
  Chrom sizes become a required input (rule 3).
- **oxbow.** Its bigWig zoom records already are the `reference`-grid
  `summary` output, field for field.
- **Users** notice an error on spliced input without `spliced = true`, and
  that which records count is now their filter's business, not a default.

## Conformance

An implementation runs the fixtures below and compares form (a) output,
after integrating form (c) where produced, against the oracle. The oracle is
GIQL #246's `DISJOIN + GROUP BY` plan, cross-checked with `bedtools genomecov
-bg` (self grid, `span`), `bedtools genomecov -bg -5` / `-3` (event rules) and
`bedtools map` / `bedtools coverage` (`fixed` grid), with the flag filter
applied by `samtools view -F` beforehand. Each fixture is a small SAM or BED
with contig lengths, and the expected output is stated in form (a).

1. **Deletion covered.** One read `10M2D10M` at `start = 100`: `span` gives
   `[100, 122) = 1`.
2. **Intron refused and skipped.** One read `10M100N10M` at 100: `span` with
   `spliced = false` is an error naming the record; with `spliced = true`
   gives `[100,110) = 1, [210,220) = 1`, and deltas `+1@100, −1@110, +1@210,
   −1@220`.
3. **Overlapping mates.** A proper pair with mates covering `[100,150)` and
   `[120,170)`: `span` gives `[100,120) = 1, [120,150) = 2, [150,170) = 1`.
4. **No filtering inside the operation.** Four reads at the same locus,
   flags `0`, `0x100`, `0x800`, `0x400`, passed unfiltered: depth 4. The same
   four pre-filtered with the conventional predicates of the Rationale: 1
   (`0xF04`), 2 (`0x704`). An unmapped record (`0x4`) with a placement
   contributes nothing however it is passed.
5. **Count versus depth versus means.** Two reads of length 50 at `start`
   100 and 140 on a `reference` grid with `bin_size = 100`: bin `[100,200)`
   has `count = 2`, `overlap_sum = 100` (sum of per-base depth) and
   `coverage = 90`. `summary` and the means are not defined on the reads
   directly (rule 18): over the `self`-grid `sum` of the reads (depth 1 on
   `[100,140)`, 2 on `[140,150)`, 1 on `[150,190)`) the bin has
   `bases_covered = 90`, `sum = 100`, `mean0 = 1.0`, `mean = 100/90`.
6. **Reverse-read 5′ end.** A reverse read (`0x10`) covering `[100,150)`:
   `five_prime` gives a point at 149 on strand `-`; `three_prime` at 100.
7. **Tn5 shift and which end moves.** Forward and reverse reads covering
   `[100,150)` under `five_prime` with `start_shift = 4, end_shift = -4`:
   points at 104 (`+`) and 145 (`-`). With `end_shift = -5`: 104 and 144.
8. **Shifted event off the contig.** Contig length 150, reverse read covering
   `[100,150)` with `end_shift = +4`: no contribution. Forward read at
   `start = 0` with `start_shift = -4`: the same.
9. **Span clipped, deltas sum to zero.** Contig length 120, read covering
   `[100,150)`: `span` gives `[100,120) = 1`; deltas `+1@100, −1@120`; the
   per-contig delta sum is 0. A read at `start = 120` contributes nothing.
10. **Midpoint parity.** A pair with the positive-TLEN mate forward at 100,
    `tlen = 10`: point at 104. With `tlen = 11`: point at 105. The reverse
    mate (negative TLEN) contributes nothing; the output has no `strand`.
11. **Empty bins.** `reference` grid, `bin_size = 100`, contig length 250,
    one read in `[100,150)`: sparse output has one row; dense output has
    three rows with `count` 0, 1, 0, and the last bin is `[200,250)`.
12. **Last short bin.** Contig length 250, `bin_size = 100`: bins `[0,100)`,
    `[100,200)`, `[200,250)`; no bin `[200,300)`.
13. **Depth overflow.** 40,000 identical reads at one locus: `Int64` depth
    reports 40,000; an `Int32` producer reports it too; emitting
    40,000 mod 2¹⁶ or 32,767 fails the fixture.
14. **Unstranded pooling.** Fixture 6 with `stranded = false`: `five_prime`
    gives 149 with no `strand` column; two reads on opposite strands at the
    same 5′ base give value 2.
15. **`fixed` grid echoes the index.** A caller grid with a duplicated row:
    both rows are emitted with their own `grid_index` and equal aggregates.
16. **Coordinate label.** Input with `composeq:base = "1"` on `start` is
    rejected (or converted and labeled `"0"` on output).

## What would make this a mistake

- **Refusing spliced input is too annoying.** If every RNA-seq pipeline must
  add `spliced = true`, the refusal becomes a reflexive flag and loses its
  protective value; a default of "uncover `N`" would then have been better.
- **Boundary deltas never get consumed as deltas.** If every consumer
  integrates them immediately, form (c) is an implementation detail that did
  not need a public contract.
- **The two-operation split is too fine.** If §B is only ever called right
  after §A, the intermediate sparse table is a cost without a user.
- **Tn5 practice settles on `+4/−5` against the symmetric reading here**, so
  that rule 6's example trains models on positions offset by one from every
  published track.

## Unresolved questions

1. **Form (a) and RFC 0004's interval form.** Form (a) drops zero-valued runs
   and rule 21 reads an absent base as zero for `count`-like aggregates. RFC
   0004 rule 3 defines an absent row as *no data*, distinct from zero, and
   forbids inventing or dropping zero rows. The two give the same shape
   opposite semantics for an absent row. Either form (a) keeps its zero runs
   so that it is a plain RFC 0004 table, or this RFC states that form (a)
   differs from RFC 0004's in that one respect. Deferred.

Other questions an earlier draft carried (MAPQ 255 in the filter, the Tn5
arithmetic of particular tools, the `mate_overlap` tie-break, the weight
column's name, a once-per-fragment count) were each either a property of a
transform outside the operation or a tool's convention, and are recorded under
Rationale or Future possibilities instead.

## Future possibilities

- **Mate-overlap once.** Counting the bases two mates share once (mosdepth,
  `mpileup`) is rasterization of the *fragment* a pair spans rather than of
  each record: pair the mates (name-sorted input or a lookahead buffer), take
  the union of their spans, then apply `span`. The tie-break an earlier draft
  left open (which mate keeps a shared base) does not arise once the fragment
  is the record.
- **Once per fragment per bin.** SnapATAC2's paired-insertion count, where a
  fragment whose two insertions fall in one bin counts once there, is a
  position rule over fragments (both ends, deduplicated per cell), not a
  variant of `count`.
- **Read shaping.** Extension to a fixed fragment length (MACS3 `--extsize`,
  deepTools `--extendReads`, bedtools `-fs`), centering (`--centerReads`) and
  fragment-span mode (`-pc`, mosdepth `--fragment-mode`) as additional
  position rules or as a pre-transform of `start`/`end`.
- **Per-base composition.** `pysam.count_coverage`-style A/C/G/T pileups and
  variant-aware pileup are a different operation (per-base allele counts) and
  belong to their own RFC.
- **Normalization.** RPKM, CPM, BPM, RPGC and RPM-by-default (pyranges) as
  named `scale_factor` recipes that take the mapped-read total and effective
  genome size as inputs.
- **Pyramids.** Repeated `reference`-grid `summary` aggregation at doubling
  `bin_size` gives bigWig zoom levels and clodius tiles; the merge rule for
  two summaries is what makes this exact.
- **Sparse matrices.** A `reference` grid crossed with a per-record group key
  (cell barcode) gives the ArchR/SnapATAC2 tile matrix and cooler's pixel
  table as a `(bin_id, group, value)` COO table.
- **RunEndEncoded output.** An optional encoding of form (a) once Polars and
  pyarrow kernels support it.
