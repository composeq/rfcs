---
rfc: 8
authors: [Nezar Abdennur]
status: Draft
type: Kernel semantics
created: 2026-11-18
discussion:
supersedes: [9]
---

# RFC 0008: Rasterization and resampling

## Summary

**Rasterization** summarizes a table of intervals, called *members*, over the
cells of a *grid*. A grid is laid over a *zone*. By default each contig is a
zone, and a zone table can define other zones. The cells of a grid are given by
one of the following:

- the disjoin of the members over the zone
- cells of a fixed width, except possibly the last, which ends at the zone's end
- a fixed number of cells of nearly equal width
- an explicit list of edges

An *aggregate* is a function that computes one value per cell from the members
that overlap it, or from their attributes. Some aggregates weight each member by
the length of its overlap with the cell. When the grid is the disjoin of the
members, every member that overlaps a cell covers the whole cell, so no
weighting is needed.

A **raster** is a table that assigns at most one value to each nucleotide
position. It is given as runs of constant value, as grid cells on zones, or, for
a sequence, as one character per base. **Resampling** is rasterization applied
to the runs of a raster. Resampling involves overlaying a new grid over the runs
of a raster and assigning a value to each new cell. How the value is found
depends on whether the cell contains an edge of the input runs:

- If a cell lies inside one input run, it can take that run's value. If it lies
  inside a gap, it is a gap too.
- If a cell properly contains one or more input edges, it overlaps several runs
  or gaps, and its value must be given by an aggregate over them.

A grid is a *refinement* of the runs when every run edge is also a grid edge.
Resampling onto a refinement, called *upsampling*, can copy values and needs no
aggregate (for example, a nucleotide-resolution representation of a raster).
Resampling onto any other grid, called *downsampling*, needs an aggregate for at
least some cells.

Members can be split into groups, for example by strand, and each group is
rasterized separately. **Slicing** is resampling onto a grid of one base per
cell, which extracts sequence or per-base signal at a table of windows. When the
caller asks for it, **orientation** reads a zone on the `-` strand from 5′ to
3′: its values come from the `-` track and are reversed, which for a sequence
gives the reverse complement.

## Motivation

Turning intervals into signal, summarizing signal over regions, and reading
windows of sequence and signal are among the most common operations in genomics,
and tools implement them differently. "Binned coverage" is a count of
overlapping reads in deepTools, a mean depth in mosdepth and a sum in
`samtools bedcov`, values that differ by about read length over bin size. "Mean"
divides by the covered bases in some tools and by all bases in others. A window
that runs off a contig is truncated, padded, dropped or rejected depending on
the tool, and strand is ignored or handled in incompatible ways, so the same BED
and FASTA give tensors that differ in width, orientation or alignment.

Two problems hide here. The first is how a record becomes intervals: whether a
deletion is covered, where a read's 5′ end is, whether a mate pair counts once.
These are choices about what substructure each record contributes to a raster
operation. This RFC does not rule on them: records can be broken up into
contributing intervals as an upstream operation.

The second problem is how intervals, once chosen, are aggregated over a chosen
grid, and how windows are read from the result. No engine has a specification
for that.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174. This RFC follows CompoSeq RFC 0001; rule numbers cited as
"RFC 0001 rule N" refer to it.

### Scope

Rasterization takes members (rule 1), zones (rule 4), a grid on each zone (rule
5\) and one or more aggregates (rules 7 and 8). It emits one value per aggregate
for every cell, laid out in run or zone form (rule 10). Slicing (rule 11) is
resampling under `value` onto a one-base grid. Orientation (rule 12) reads a `-`
zone from the input's `-` track, from 5′ to 3′.

Deriving members from records with structure, such as the aligned blocks of a
read, the exons of a gene, the blocks of a BED12, or one base of each, is a
transform on the input before the operation. So is mapping the characters of a
sequence to numbers, such as marking each G or C to compute GC content.

### Inputs

1. **Members.** The members are a table with the locus columns of RFC 0001 rule
   1 (`chrom`, `start`, `end` and optionally `strand`), 0-based half-open (RFC
   0001 rule 3), and any other columns. An implementation MUST reject members
   labeled `composeq:base = "1"` on `start` (RFC 0001 rule 4) unless it converts
   them first. Members may overlap and repeat. An empty member (`start == end`)
   belongs to no cell.

2. **Groups.** The caller MAY name one or more **group columns** of the members.
   The operation then runs separately for each distinct combination of their
   values, with null as a value of its own, as in a group-by. The most common
   example is to group by strand. The output MUST let a reader tell the groups
   apart, for example by a group column or by a separate value column per group;
   this RFC does not fix how.

3. **Contig lengths.** The operation takes a list of contigs, each with its
   length when the length is known (RFC 0001 rule 17). The caller MAY take the
   list from the source or supply it from elsewhere, such as a genome assembly.
   A member on a contig not in the list MUST be dropped.

   - When the zones are the contigs (rule 4), an implementation MUST report an
     error for a contig whose length is not known, since such a contig has no
     end to lay a grid on. It MUST NOT guess the length.
   - A zone from a zone table MAY lie on a contig whose length is not known.
     The contig is then treated as having no end: a zone on it is out of bounds
     (rule 9) only when it starts before 0.
   - Any part of a member before 0 or past its contig's known length is cut
     off, and a member entirely outside its contig contributes nothing. A
     producer SHOULD emit a warning if members partially or fully outside a
     contig are detected.

4. **Zones.** By default each contig is a zone. Otherwise the caller gives a
   zone table of intervals, which may overlap, repeat and appear in any order.
   Each zone is independent: its grid has nothing to do with the grid of any
   other zone. A zone MAY extend past its contig. Rule 9 says what its cells
   there hold.

### Grids

5. **Grids.** A grid cuts a zone into cells that cover it: every position of the
   zone lies in exactly one cell. The caller chooses one of four grids:

   - *Member disjoin*: the disjoin (RFC 0003) of the members that overlap the
     zone, cut to the zone. Taking every distinct `start` and `end` of the
     members as a breakpoint, its cells are the intervals between consecutive
     breakpoints that at least one member covers. Every base of a cell is
     therefore covered by the same members. Two members that meet end to end
     give two cells, and identical members give one. The gaps between these
     cells, and from them to the ends of the zone, are empty cells. When the
     caller names group columns (rule 2), the disjoin is computed per group.
   - *Fixed bin size*: cells of `b` bases from the zone's start. The last cell
     holds the remainder.
   - *Fixed number of bins*: `n` cells, with the edge of cell *i* at
     `start + floor(i × (end − start) / n)`. Widths differ by at most one base,
     and no edge is fractional. A zone shorter than `n` bases has zero-width
     cells (rule 6). An empty zone has `n` empty cells.
   - *Explicit edges*: an increasing list of positions `e0 < e1 < … < en`,
     with `n ≥ 1`. The cells are `[e_i, e_{i+1})`, and the zone is
     `[e0, en)`. A zone table row MAY give its edges in place of its `start`
     and `end`; when it gives both, `start` MUST equal `e0` and `end` MUST
     equal `en`. Edges that are not strictly increasing are an error. Under
     `clip` (rule 9), the first and last edges move to the contig's bounds and
     interior edges outside the contig are dropped.

6. **Membership.** A member `[s, e)` belongs to a cell `[a, b)` when
   `max(s, a) < min(e, b)`. Its **overlap length** is `min(e, b) − max(s, a)`. A
   zero-width cell (`a == b`) is read as the one base `[a, a + 1)`, for
   membership and for every aggregate. Asking for more cells than bases
   therefore repeats each base's value instead of returning empty cells. The
   cell's `start` and `end` are still emitted as computed, equal.

### Aggregation and resampling

Common operations are combinations of zones, grid and aggregate (informative):

| Case               | Zones      | Grid                   | Aggregate | Common tools                                                                                        |
| ------------------ | ---------- | ---------------------- | --------- | --------------------------------------------------------------------------------------------------- |
| coverage           | contigs    | `disjoin`              | `count`   | bedtools `genomecov -bg`, mosdepth per-base runs, pyranges `coverage_ranges`, GIQL self mode        |
| binned signal      | contigs    | `bin_size`             | any       | cooler's bin table, bioframe `binnify`, deepTools' tiling, GIQL `bin :=`; RFC 0003's uniform tiling |
| zonal statistics   | zone table | `bins = 1`             | any       | bedtools `map`, bioframe `coverage`/`count_overlaps`, UCSC `bigWigAverageOverBed`, GIQL `grid :=`   |
| matrix or metagene | zone table | `bins = n`, `bin_size` | any       | deepTools `computeMatrix`                                                                           |
| one cell per pixel | a region   | `bins = n`             | any       | UCSC `bigWigSummary`, kent's `bbiSummaryArrayFromFull`, pybigtools `values()`, pyBigWig `stats()`   |
| per-base window    | zone table | `bin_size = 1`         | `value`   | pyBigWig/pybigtools `values()`                                                                      |

On a disjoin cell, every member covers the whole cell, so `count` is the depth
at every base of the cell and `sum` is the sum of the members' values at every
base. When a member covers only part of a cell, `count` is the number of
overlapping members, not the depth.

An overlap-weighted sum or count, Σ value × overlap length, equals a two-step
result: the disjoin under `sum` (or `count`, for a weight of 1), then resampling
onto the target grid under `sum` (rule 8). An overlap-weighted mean is the ratio
of the two. This relies on how `sum` treats null and NaN (rule 7): it skips
both, and it is NaN when every member of a cell has a NaN target value.

Other overlap-weighted aggregates have no such decomposition, but can be
calculated using intersection joins and reductions.

For resampling rasters, the base statistics described below are UCSC's
zoom-record summaries (`validCount`, `minVal`, `maxVal`, `sumData`,
`sumSquares`), with the NaN count added. A producer that wants output that can
be merged later, such as a pyramid or a zoom level, can emit all six.

07. **Member aggregates.** For any member table, an aggregate is a function of
    the set of members that belong to a cell, with each member counted once. An
    implementation MUST offer `count` and `bases_covered`. It MAY offer other
    aggregates, including aggregates weighted by overlap length (rule 6). This
    RFC defines none of those beyond what this rule says. An aggregate that
    reduces a column, such as `sum`, reduces one **target column**, which the
    caller MUST name.

    `sum` skips members whose target value is null or NaN. A member with a null
    target value counts as absent. When every member of a cell has a NaN target
    value, `sum` is NaN, so that the cell records a measurement that is not a
    number rather than a zero.

    | Name            | Definition over the members that belong to a cell                         | Type      |
    | --------------- | ------------------------------------------------------------------------- | --------- |
    | `count`         | the number of members                                                     | `Int64`   |
    | `bases_covered` | the number of bases of the cell that at least one member covers (breadth) | `Int64`   |
    | `sum` (MAY)     | the sum of the target column over the members                             | `Float64` |

08. **Resampling.** A **raster** assigns at most one value to each base, within
    a group (rule 2) and a value column. Its values are numbers, except in a
    sequence, whose values are characters. A raster is given in one of three
    ways:

    - a member table that is disjoint (RFC 0003) within each group; an RFC 0004
      run-form table is one;
    - an RFC 0004 zone-form table whose zones do not overlap within a group;
    - an RFC 0002 sequence table. Each row is a zone covering the whole contig
      named by `name`, and each character of `sequence` is the value of one base
      (RFC 0002 rule 3). A sequence has no gaps.

    The caller MUST name the value columns to resample, one or more, and an
    implementation MUST NOT supply a default. Each is resampled separately. For
    a sequence table, the value column is `sequence`.

    An implementation MUST reject an input whose rows overlap within a group and
    a value column, rather than choose a reduction for the caller. Resampling
    reads the value at every base of a cell and emits values or statistics
    calculated using the values in a cell, the number of covered bases, and/or
    the cell's width.

    **Base statistics.** A resampling implementation MUST offer `value` and
    SHOULD offer six additional base statistics.

    | Name            | Definition over the bases of a cell `[a, b)`                                               | Type                |
    | --------------- | ------------------------------------------------------------------------------------------ | ------------------- |
    | `value`         | the identity: the one value that every base of the cell holds                              | the track's type    |
    | `bases_covered` | the number of bases that have a value, NaN included (UCSC `validCount`)                    | `Int64`             |
    | `nan_count`     | the number of bases whose value is NaN; null when the source cannot say (RFC 0004 rule A3) | `Int64`, nullable   |
    | `sum`           | the sum of the numeric values                                                              | `Float64`           |
    | `sum_squares`   | the sum of their squares                                                                   | `Float64`           |
    | `min`, `max`    | the smallest and largest numeric value; null when there is none                            | `Float64`, nullable |

    `value` is lossless and keeps the track's type. It is defined only when the
    grid refines the raster's runs and gaps. An implementation MUST report an
    error for a cell that contains the edge of a run in its interior, whether
    the other side is another run or a gap. Each base of a sequence is a run of
    its own, so over a sequence `value` is defined only on a one-base grid,
    which is slicing (rule 11). The other statistics, and the rules for empty
    cells, NaN and types below, need numbers. An implementation MUST report an
    error for a request of any of them over a sequence. A caller who wants them
    from a sequence first maps its characters to numbers and resamples
    the numeric raster that results.

    **Empty cells.** A cell with no overlapping members is **empty**. Its
    aggregates take the values their definitions give on no input:

    - `count`, `bases_covered`, `sum`, `sum_squares`, `nan_count`: 0
    - `min`, `max`, `mean`, `std`: null

    **NaN.** NaN is a value (RFC 0004 rule 4), so it is counted in
    `bases_covered` and `nan_count`. The other base statistics MUST exclude it.
    A cell whose values are all NaN therefore has `sum` and `sum_squares` of 0
    and null `min` and `max`, the identities of the merge rules below, so that
    merging it with another cell gives the other cell's statistics.
    `bases_covered − nan_count` gives the number of covered bases that are not
    NaN.

    **Types.** Positions follow RFC 0001 rule 6. `sum` and `sum_squares` are
    `Float64`, even for a `Float32` track, because a sum of many `Float32`
    values loses precision. Counts (`count`, `bases_covered`, `nan_count`) are
    `Int64`, or `Int32` from a producer that reports an error on overflow. A
    producer MUST NOT let a count wrap or saturate, and MUST NOT use a narrower
    integer type.

    **Merging.** The six base statistics are *distributive* \[1\]: the
    statistics of two disjoint cells give those of their union by these rules:

    - `bases_covered + bases_covered`
    - `nan_count + nan_count` (null if either is null)
    - `sum + sum`
    - `sum_squares + sum_squares`
    - `min(min, min)`, `max(max, max)` (a null `min` or `max` is skipped)

    **Derived statistics.** An implementation MAY offer derived statistics. The
    following examples are *algebraic* [1] aggregates: functions of the six base
    statistics and the cell's width.

    | Name            | Definition                                                                                                                                                                      | Type                |
    | --------------- | ------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------- |
    | `mean`          | `sum / n`; null when `n` is 0 (pyBigWig, pybbi, UCSC `mean`)                                                                                                                    | `Float64`, nullable |
    | `mean0`         | the mean over every base of the cell, uncovered bases taken as 0: `sum / ((b − a) − k)` (UCSC `mean0`, pybigtools `uncovered=0`, mosdepth `--by`, Bioconductor `binnedAverage`) | `Float64`           |
    | `std`           | `sqrt(sum_squares / n − (sum / n)²)`; null when `n` is 0                                                                                                                        | `Float64`, nullable |
    | `coverage_frac` | `bases_covered / (b − a)` (UCSC `coverage`)                                                                                                                                     | `Float64`           |

    Here `b − a` is the cell's width, which is 1 for a zero-width cell (rule 6).
    `k` is `nan_count`, or 0 when `nan_count` is null, and `n = bases_covered −
    k` is the number of covered bases with a numeric value. A null `nan_count`
    means the NaN bases were not counted, as for a bigWig zoom level (RFC 0004
    rule A3). Taking it as 0 is the convention of the tools cited above for
    such data, and it hides nothing: a source that left NaN bases out of
    `bases_covered` gives the mean of the other bases, and one that counted
    them has a NaN `sum`, so the statistic is NaN.

    A name ending in `0` (`mean0`, `min0`, `max0`, `std0`) MAY be used to denote
    a statistic that takes uncovered bases as 0. Note that a statistic with no
    bounded intermediate, such as a median or a mode, is *holistic*: it cannot
    be computed from merged summaries.

09. **Out-of-bounds zones.** A zone is **out of bounds** when `start < 0` or,
    when the length of its contig is known, `end > length(chrom)` (rule 3).
    When the zones come from a zone table, the caller MUST choose a policy for
    such zones:

    - `error`: the operation fails on the first out-of-bounds zone.
    - `pad`: the zone is used as given. A cell partially or entirely outside the
      contig is null under every aggregate, including `count`, because nothing
      exists there to measure. A zone entirely outside the contig is allowed,
      and all its cells are null.
    - `clip`: the zone is cut to the contig before its grid is laid. A zone
      entirely outside the contig yields no cells.
    - `drop`: the zone yields no output.

10. **Output layout.** The output is an RFC 0004 signal table, in run form or
    zone form. Each aggregate is a value column. This RFC does not otherwise
    specify any rules regarding output column naming and structure.

    A producer MAY leave empty cells (rule 8) out of its output, in either form.
    In zone form, a row with cells left out is sparse, and gives its cells as
    `starts` and `ends` or as `block_starts` and `block_sizes` (RFC 0004 rule
    8). A reader treats a missing run or cell as a gap with no data (RFC 0004
    rules 5 and 12). For example, for `count`, this means a region with no
    members reads as a gap, even though its count is 0. A producer that omits empty cells of `count`,
    `bases_covered` or `sum` SHOULD set `composeq:fill` to 0 (RFC 0001 rule 12),
    so that a consumer that fills gaps writes 0 there. Otherwise, a caller who
    needs the distinction between 0 and no data can request all cells.

    In zone form, the form of the list columns (RFC 0004 rule 10) MUST follow
    from the request and not from the data, so an implementation knows the
    form, and *L* for the fixed form, before it computes any row. This RFC does
    not fix how a caller asks for a form, or which form an API gives when the
    caller does not ask. It sets only these limits:

    - When the output is in the fixed form, an implementation MUST report an
      error for a row with any number of cells other than *L*.
    - A dense grid `bins = N` that keeps every cell gives each row exactly *N*
      cells. An implementation MAY give such a request the fixed form with
      *L* = *N* without being asked. It MUST report an error for a request
      that pairs such a grid with any other *L*.
    - Under any other grid, rows can differ in length. An implementation MUST
      NOT give the fixed form unless the request states *L*.

### Slicing and orientation

11. **Slicing.** A **slice** is resampling under `value` onto a grid of fixed
    bin size 1 laid on each zone of a zone table, in zone form. Every edge of a
    raster falls between two bases, so a one-base grid is always a refinement of
    a raster. That means `value` is always defined for every cell, and each
    element of a slice holds the value of one base. A slice selects values and
    computes no statistics.

    - For a signal, each element has the type of its value column. A slice
      has one element per base of its zone, so it is in the fixed form only
      when the request states its length (rule 10).
    - For a sequence, a slice is a string of the same type as `sequence`, with
      one character per base, kept exactly as RFC 0002 rule 3 requires. It is
      not a signal table. Under `pad` (rule 9), each position outside the contig
      is the character `N` instead of null. The limits of rule 10 apply to
      the string as to a list, where *L* corresponds to the number of characters.

12. **Orientation.** A caller MAY ask for zone-form output to be oriented by
    naming a zone attribute that holds a strand, usually `strand`. Without that
    request, every row is in genomic order (RFC 0004 rule 8), and an
    implementation MUST NOT orient it.

    For orientation, the input has a `+` track and a `-` track:

    - The `-` track of unstranded input is the same as its `+` track.
    - The tracks of stranded input are its `+` and `-` groups (rule 2), or a
      pair of value columns that the caller names.
    - The `-` track of a sequence is the complement of its `+` track: `A↔T`,
      `C↔G`, and the IUPAC ambiguity codes `R↔Y`, `K↔M`, `B↔V`, `D↔H`. `S`, `W`
      and `N` map to themselves. A lowercase letter maps to the lowercase
      complement, so soft-masking survives. Every other character, including
      `U`, `*`, `-` and `.`, maps to itself. An implementation MUST NOT report
      an error for a character with no complement.

    The row of a `+` zone is computed from the `+` track, in genomic order. The
    row of a `-` zone is computed from the `-` track in genomic order; then
    every list in the row, cell coordinates included, is reversed, a sequence
    slice is reversed by character, and the row's `reversed` column is set to
    true (RFC 0004 rule 8). Element *i* of each list then describes the cell *L
    − 1 − i* in genomic order. In a slice, element or character *i* of a `-` row
    holds the value at base `end − 1 − i`, and for a sequence this is the
    reverse complement. Oriented output carries `reversed` on every row, false
    for rows that were not reversed. A zone whose strand is `?` or null is
    computed in genomic order from unstranded input. For stranded input, such a
    zone is an error.

    Values are not negated or otherwise changed. Orientation is applied after
    padding, so padding that lies past the contig's end in reference coordinates
    appears at the start of an oriented `-` row.

## Rationale and alternatives

**The operation begins at the member table.** An earlier draft also ruled how
alignments become members: position rules, shifts, a `spliced` flag, mate
counting. It kept growing, every piece of it was a projection an engine can
already do, and none of it is agreed on in practice. Starting from intervals
leaves those choices to the caller and pins down the part that every tool
computes differently.

**Zones, grids and aggregates instead of kinds of cell.** An earlier draft named
kinds of cell (`self`, `fixed`, `regions`, `windows`). They were points in a
smaller space: where a grid lives (the contigs or a zone table), how a zone is
cut (a disjoin, a width, a count, explicit edges), and what is computed per
cell. Naming the axes admits combinations the names left out, such as a disjoin
within each gene, and shows that zonal statistics are a zone table with one cell
each. The by-count grid uses UCSC's integer arithmetic so that no edge is
fractional, and reads a zero-width cell as its first base, as kent does, so that
asking for more cells than bases repeats values instead of leaving holes.

**Rasterize and resample.** A member aggregate is a function of the set of
members that overlap a cell, which any interval table provides. A raster
statistic reads one value at every base, which only a raster provides: where two
members cover a base, the RFC does not choose which value a mean should use. The
caller chooses, by rasterizing first. Keeping the two families apart lets an API
offer them as two functions with different input contracts.

**`value` as a statistic.** The identity is what a raster supports and what a
slice returns. Naming it as a statistic puts the difference between lossless and
lossy output on the statistic, where it belongs, rather than on a kind of cell.

**Columns are named, never assumed.** Every tool that reduces a value takes the
column as a parameter (bedtools `map -c`, pyranges `value_col`), because nothing
in the data says which column to reduce. The same holds for a raster's value
columns: a column's type does not say whether it is a track.

**Groups named by the caller.** Some tools split by strand whenever a `strand`
column is present, and others never do. Either default hides a choice in the
presence of a column. Strand is also one case of a wider need: a track, a sample
or a cell barcode splits a table the same way. So the caller names the group
columns, and nothing is split unless it asks.

**A contig without a known length can hold zones but cannot be one.** A
tabix or CSI index names its contigs but stores no lengths, so a BED or GFF
file often cannot say how long its contigs are. A zone from a zone table has
its own start and end, and its grid needs nothing else, so rule 3 lets it lie
on such a contig. The only check lost is whether the zone runs past the
contig's real end. A whole contig used as a zone has no end without its length,
and an implementation that took the end from the members would make the output
depend on the data. The caller can always supply the lengths from the genome
assembly instead.

**Output naming is the API's.** An earlier draft named every output column after
its aggregate. That ruled out reasonable choices an API might make, such as
keeping the input column's name or returning one struct per column with a field
per statistic. What a consumer needs is that a column's meaning can be read from
its name or its struct field.

**Dropped members are the API's to report.** Rule 3 drops members on contigs
not in the list, and a caller should be able to learn how many. The output has
no place for that count, and metadata is not the place (RFC 0001 rule 16), so
how to report it is the API's choice.

**`mean` and `mean0` both named.** The same word means two things across tools.
Naming both, as UCSC `bigWigAverageOverBed` does, costs nothing. The six base
statistics always count covered bases, and every statistic that takes uncovered
bases as 0 is a function of the six and the cell's width.

**NaN excluded and counted.** Under IEEE rules, one NaN base makes a cell's
`sum`, `mean`, `min` and `max` NaN, and every cell merged with it. Excluding NaN
from the statistics while counting it in `nan_count` is what datashader, GIS
resampling's `skipna` and HiGlass do, and the count keeps the statistics
mergeable. For the same reason, a cell whose values are all NaN takes the merge
identities rather than NaN. Member `sum` is not merged, so it keeps NaN when
every member is NaN: the disjoin raster then records those bases as measured but
not a number, and resampling counts them in `nan_count`.

**`Float64` sums, integer counts.** Summing many `Float32` values drifts, and
summing in `Float64` costs little. Integer depth is exact, and `Int16` is
excluded because depth overflows it at mitochondrial, rDNA and amplicon loci.

**Slicing is resampling.** An earlier draft defined slicing in a separate RFC
0009\. Once resampling had the identity statistic `value`, a slice of a signal
was resampling under `value` on a one-base grid, and the two RFCs described the
same computation twice. Treating a sequence as a raster whose values are
characters extends the same definition to FASTA. The out-of-bounds policy and
orientation apply to any zone table, so they live in rules 9 and 12.

**The request decides the list shape.** An earlier draft had the producer
choose `FixedSizeList` whenever the lengths in its output happened to agree. A
stream has one schema, so the producer then had to read every zone before
emitting a row, and a stream of zones had no fixed form at all, although that
is the tensor path's own case. With the shape taken from the request, every
path is one pass. A fixed request fails loudly on a row of another length,
which is what a training loader wants, and a ragged request never fails. A
dense `bins = N` grid fixes the length without the data, so an API may give it
the fixed form without being asked. How a caller asks for a shape, and what an
API gives when it is not asked, are left to the API, as output naming is.

**Sequences are sliced, not summarized.** A sequence fits the definition of a
raster, but its values are characters, and RFC 0004 signal values are numbers.
Allowing characters in RFC 0004 would put a condition on every rule that
assumes numbers, such as NaN, fills, sums and the tensor hand-off, for the sake
of string-valued runs that nobody asks for. So a sequence takes part only in
slicing. Statistics of a sequence, such as GC content or the frequency of each
base, are statistics of numbers derived from it. That derivation has many
reasonable forms: whether soft-masked lowercase counts, whether `N` and other
ambiguity codes are gaps or zeros, and which encoding a model expects. Fixing
one would rule out the others, so the derivation is left to the caller, as the
derivation of members from records is.

**A required out-of-bounds policy, not a default.** No out-of-bounds behavior is
used by more than a third of the tools surveyed, so any default would surprise
most users, and three of the five behaviors change the output's shape without
saying so. With the contigs as zones the question cannot arise, so the policy is
required only for a zone table.

**`N` as the sequence pad.** It is what pyfaidx, GenVarLoader and Selene use, it
encodes to all zeros in the usual one-hot, and a padded window is still valid
sequence. A consumer that needs to tell padding from an `N` in the reference
compares the zone with the contig length.

**Orientation reads the zone's own strand.** Giving every input a `+` track and
a `-` track makes orientation one rule: a `-` zone reads its `-` track from 5′
to 3′. For an unstranded signal the two tracks are the same, for a stranded
signal they are the two strands' data, and for a sequence the `-` track is the
complement. Reverse complementing is then not a special case, and sequence and
signal stay aligned because both are read the same way. Orientation happens only
when the caller asks, and an oriented row says so in its `reversed` column (RFC
0004 rule 8). Padding is placed before orientation, because a window is a span
of reference coordinates and the strand only decides how it is read; Selene does
the opposite and misaligns the padding.

A `-` zone gives the sense track only. A model that predicts both strands, such
as BPNet, also wants the antisense track in the same orientation; a caller gets
it by slicing the opposite track and reversing the rows of `-` zones.

**One-hot and centering are transforms.** One-hot encoding is a transform on a
sequence slice, and centering is a rewrite of the zone table. Neither changes
what slicing does.

**Doing nothing.** Each project keeps its own pileup and its own slicer, there
is no oracle to test against but bedtools, and the `mean`/`mean0` ambiguity
keeps producing different training targets from the same data.

## Prior art

Checked against source code and specifications on 2026-11-17.

- **bedtools `genomecov` / `coverage` / `map`**: the vocabulary for sparse and
  dense output (`-bg`, zeros absent; `-bga`, zeros present) and for a grid at
  bin 1 (`-d` 1-based, `-dz` 0-based nonzero); `coverage` reports count, bases
  covered, length and fraction; `map -o` is a zone table with one cell each. Its
  `-split`, `-5`, `-3` and `-scale` are choices about the members, made before
  the operation.
- **mosdepth**: `--by` reporting `mean0` per window, quantized runs. Its depth
  engine (CIGAR-walked, mates counted once) decides the members; the windows are
  a zone table with one cell each under `mean0`.
- **samtools `bedcov`**: the sum of per-base depth over regions, which is the
  two-step of rules 7 and 8 done in one pass.
- **deepTools 4.x**: reads-overlapping-bin (`count`) above `binSize = 1`, last
  bin short and kept; `--Offset` and RPKM/CPM/BPM/RPGC are transforms on the
  members and on the output.
- **bioframe `coverage` / `count_overlaps`, polars-bio `coverage` /
  `count_overlaps`**: breadth and count over a zone table; `binnify` as
  `bin_size` on the contigs with a short last bin.
- **polars-bio `depth`**: runs `contig, pos_start, pos_end, coverage(Int16)`,
  `filter_flag=1796`, 1-based by default. The cautionary case for rule 8's
  types.
- **pyranges `coverage_ranges`**: runs with zeros omitted, stranded by default
  (here, `strand` named as a group column, rule 2), `value_col` for weights;
  `to_bigwig` normalizes to RPM by default.
- **GIQL #246 `RASTERIZE`**: self / `grid :=` / `bin :=` modes, `agg :=` with
  default `COUNT(*)` and reserved `overlap_length`, `COVERAGE(t)` sugar, and the
  finding that `GROUP BY`, sweep line and `DISJOIN` plans agree bit-for-bit on
  99.4 M cut sites. Its `zeros :=` question is rule 10.
- **HTSeq `GenomicArray`** (step or ndarray storage, optionally stranded) and
  **Bioconductor `coverage` / `RleList`, `binnedAverage`, `tileGenome`**:
  run-length signal as a first-class type; `binnedAverage` is `mean0`.
- **UCSC `bigWigAverageOverBed`**: `size, covered, sum, mean0, mean`; the source
  of rule 8's names.
- **quadrat `Aggregate` (`005e0f5`)**: a derivation of members (position rules,
  shifts, a record filter) followed by this operation; the most explicit
  statement of what a read contributes, and the reason that choice is left to
  callers here.
- **cooler** (`pos // binsize` bins, bin table plus sparse pixel table) and
  **clodius** (sum/mean tile pyramids): `bin_size` on the contigs and the six
  distributive statistics as a merge-able aggregate state.
- **The data cube paper [1]**: the distributive, algebraic and holistic classes
  of aggregate function that rule 8 uses.
- **pyfaidx, pysam and oxbow (slicing).** pyfaidx truncates at the contig end by
  default and offers right-only `N` padding; it underlies kipoiseq, Selene,
  tangermeme and quadrat. pysam clamps the end silently. oxbow's `regions=`
  stream returns one row per region but does no bound check. Rule 12 takes
  pyfaidx's case-preserving IUPAC complement.
- **pybbi `stackup`.** Many windows to an `(n, L)` array, with separate fills
  for missing and out-of-bounds positions: the precedent for RFC 0004's
  `composeq:fill` and `composeq:fill_oob`.

## What would make this a mistake

- **The member table is the wrong place to begin.** If every pileup turns out to
  need the same derivation of members from alignments, and every implementation
  writes it, then a shared definition of that step was worth having after all,
  and the earlier draft's position rules come back as a separate RFC.
- **`value` as an aggregate confuses more than it unifies.** If the identity is
  only ever wanted as a slice (rule 11), and slicing is clearer as an operation
  of its own, then the two should be split again, as an earlier draft did in a
  separate RFC 0009.

## Unresolved questions

None at present. Whether a sparse `count` output's absent rows mean zero or no
data was open in an earlier draft; rule 10 settles it: they mean no data, and
`composeq:fill` says what to fill them with.

Other questions an earlier draft carried (MAPQ 255 in a filter, the Tn5
arithmetic of particular tools, the `mate_overlap` tie-break, the weight
column's name, a once-per-fragment count) were each about deriving members from
alignments, which this RFC no longer rules; they are recorded under Future
possibilities.

## Conformance

An implementation runs the fixtures below and compares its output with the
expected tables. The `disjoin` and zonal cases are cross-checked against GIQL
#246's `DISJOIN + GROUP BY` plan and against `bedtools genomecov` and
`bedtools map`. Each fixture is a small BED, bedGraph or FASTA with contig
lengths.

01. **Count versus depth versus means.** Two intervals of length 50 at `start`
    100 and 140 with `bin_size = 100`: bin `[100,200)` has `count = 2` and
    `bases_covered = 90`. The raster statistics are not defined on the intervals
    directly (rule 8): over their `disjoin` `count` (depth 1 on `[100,140)`, 2
    on `[140,150)`, 1 on `[150,190)`) the bin has `bases_covered = 90`,
    `sum = 100`, `mean0 = 1.0`, `mean = 100/90`.

02. **Clipped to the contig.** Contig length 120, an interval `[100,150)`:
    `disjoin` with `count` gives `[100,120) = 1`. An interval at `start = 120`
    contributes nothing. Emitted dense, the output is `[0,100) = 0`,
    `[100,120) = 1`, bedtools `genomecov -bga`; sparse, the first row is absent,
    `-bg`.

03. **Empty bins.** `bin_size = 100` on a contig of length 250, one interval
    `[100,150)`: sparse output has one row; dense output has three rows with
    `count` 0, 1, 0, and the last bin is `[200,250)`.

04. **Last short bin.** Contig length 250, `bin_size = 100`: bins `[0,100)`,
    `[100,200)`, `[200,250)`; no bin `[200,300)`.

05. **Depth overflow.** 40,000 identical intervals at one locus: `Int64` depth
    reports 40,000; an `Int32` producer reports it too; emitting 40,000 mod 2¹⁶
    or 32,767 fails the fixture.

06. **Strands piled separately on request.** Two intervals on opposite strands
    over the same bases, grouped by `strand`: the output has `strand` and a run
    of 1 on each. The same input without group columns gives one run of 2,
    although it has a `strand` column.

07. **Repeated zones stay separate.** A zone table with a duplicated row, with
    `bins = 1`: both zones are emitted, with equal aggregates, and each output
    row joins back to its own zone row.

08. **Coordinate label.** Input with `composeq:base = "1"` on `start` is
    rejected, or converted first; the output is canonical and unlabeled.

09. **`value` needs disjoint members.** A signal of runs
    `[0,10) = 1.0, [10,20) = 2.0` with `bin_size = 5` under `value` of its
    `value` column gives four bins 1.0, 1.0, 2.0, 2.0; with `bin_size = 8` the
    bin `[8,16)` is an error; two overlapping members under `value` are an
    error.

10. **By-count cells.** A zone `[0,25)` with `bins = 4`: edges at 0, 6, 12, 18
    and 25 (widths 6, 6, 6, 7); in zone form, the list has four elements and a
    consumer recovers the edges from the zone's extent and the length.

11. **More cells than bases.** A zone `[10,13)` with `bins = 10` under `value`
    over a per-base signal gives the values of bases 10, 10, 10, 10, 11, 11, 11,
    12, 12, 12; in run form, the zero-width rows have `start == end`.

12. **Merging two cells.** A signal with runs `[0,50) = 2.0`, `[50,60) = NaN`
    and `[120,200) = 1.0`, resampled with `bin_size = 100` and with
    `bin_size = 200`. Combining the two 100-base cells by rule 8's merge rule
    gives the 200-base cell exactly: `bases_covered = 140`, `nan_count = 10`,
    `sum = 180`, `sum_squares = 280`, `min = 1.0`, `max = 2.0`. The same signal
    with the third run removed: the cell `[100,200)` has null `min` and `max`,
    and the merged cell takes the first cell's, `2.0` and `2.0`. A cell
    `[50,60)` over the NaN run alone has `bases_covered = 10`, `nan_count = 10`,
    `sum = 0`, `sum_squares = 0` and null `min` and `max`, and merging it with
    any other cell gives that cell's `sum`, `min` and `max`.

13. **Out-of-bounds zones under each policy.** A zone table with a zone that
    overhangs the contig's start (`start < 0`), one that overhangs its end, and
    one entirely outside. `error` fails; `pad` keeps each zone's full width,
    with nulls for a signal and `N` characters for a sequence on the correct
    side; `clip` cuts the zones to the contig and gives no cells for the third;
    `drop` gives no rows for all three. Under `pad`, a cell partly outside the
    contig is null under every aggregate, including `count`. With the contigs as
    zones, no policy is asked for.

14. **Slice of a signal.** A signal with runs `[0,10) = 1.0` and
    `[20,30) = 2.0`, sliced at the zone `[5,25)`: twenty elements, five of 1.0,
    ten nulls and five of 2.0. A zoom level with 10-base cells sliced at a
    15-base zone gives 15 elements, each cell's statistic repeated over its
    bases in the statistic's type.

15. **Orientation with padding.** A sequence zone that overhangs the contig's
    end, with strand `-`, sliced under `pad` and oriented: the `N` padding
    appears at the start of the slice, and the remaining characters are the
    reverse complement of the unoriented slice; `reversed` is true. Without a
    request to orient, the slice is in genomic order and has no `reversed`
    column.

16. **Complement table.** A `-` zone over a sequence `acgtRYKMBVDHSWN*-.U`,
    oriented, gives `U.-*NWSDHBVKMRYacgt`.

17. **Stranded and unstranded signal.** A stranded signal with `+` values 1, 2,
    3 and `-` values 7, 8, 9 over a 3-base zone. Oriented, a `+` zone gives 1,
    2, 3 with `reversed` false, and a `-` zone gives 9, 8, 7 with `reversed`
    true. A zone with strand `?` is an error. The `+` values alone, as an
    unstranded signal, give 3, 2, 1 for the `-` zone and 1, 2, 3 for the `?`
    zone.

18. **Orienting binned output.** An unstranded signal resampled under `mean`
    onto a zone `[0,25)` with `bin_size = 10` gives three cells `[0,10)`,
    `[10,20)` and `[20,25)` with means *m0*, *m1*, *m2*. Oriented, a `-` zone
    gives *m2*, *m1*, *m0* with `reversed` true; `bin_size` describes the
    genomic row, so element 0 belongs to `[20,25)`. The same zone under the
    disjoin of runs `[0,5)` and `[12,25)`, in sparse form, gives
    `starts = [12, 0]` and `ends = [25, 5]` alongside the reversed values.

19. **Member `sum` with null and NaN.** Members over the same cell with target
    values 2.0 and NaN give `sum = 2.0`; 2.0 and null give 2.0; NaN and NaN give
    NaN. The disjoin raster of the NaN-only members, resampled, counts their
    bases in `nan_count`.

20. **Value columns are named.** A run-form signal with tracks `a` and `b`,
    resampled with only `a` named, gives statistics of `a` alone. Resampling
    with no value column named is an error.

21. **Explicit edges.** A zone row with edges `[100, 130, 160, 200]` and no
    `start` or `end` has the zone `[100,200)` and the cells `[100,130)`,
    `[130,160)` and `[160,200)`. The same row with `start = 100` and
    `end = 200` gives the same cells; with `end = 210` it is an error, and so
    is the edge list `[100, 160, 130, 200]`.

22. **A contig of unknown length.** Contigs `[("c", null)]` and one member
    `[100,150)`. A grid on the contigs, with `bin_size = 100`, is an error. A
    zone table with the zone `[0,300)` under `error`, with `bin_size = 100`,
    gives three cells with `count` 0, 1 and 0. The zone `[-10,300)` under
    `error` is an error.

23. **The request decides the shape.** Zones `[0,100)` and `[0,50)`, a raster
    with one run `[0,100)`. A dense grid with `bins = 10` gives 10 cells in
    each row. In the fixed form its value lists are `FixedSizeList[10]`, and a
    request that pairs it with *L* = 5 is an error. A grid with
    `bin_size = 10` gives rows of 10 and 5 cells. A request that states
    *L* = 10 for it is an error at the second zone, and a request that states
    no *L* gives a ragged list column. A slice of the zone `[0,10)` alone,
    with no *L* stated, is ragged although its only row has 10 elements.

24. **A sequence is sliced, not summarized.** A sequence `ACGTACGTAC` on a
    contig of length 10. With `bin_size = 1` under `value`, it gives the ten
    characters. With `bin_size = 2` under `value`, it is an error at the first
    cell, since `A` and `C` differ. Under `mean` or `bases_covered`, with any
    grid, it is an error.

## Future possibilities

- **Deriving members from alignments.** Cut sites (one base per read, the 5′ end
  after a shift such as Tn5's), fragment midpoints from a pair's template
  length, mates counted once as the union of their blocks, extension to a
  fragment length (MACS3 `--extsize`, deepTools `--extendReads`), and which
  CIGAR operations count as covered are all transforms on the alignment table
  before this operation: RFC 0006's span and `cigar` give what they need, and an
  engine's projections and unnests do the rest. Which of them a
  sequence-to-function model should train on is open; quadrat is where they are
  explored, and a later RFC may name the ones that settle.
- **Per-base composition.** `pysam.count_coverage`-style A/C/G/T pileups and
  variant-aware pileup are a different operation (per-base allele counts) and
  belong to their own RFC.
- **Normalization.** RPKM, CPM, BPM, RPGC and RPM-by-default (pyranges) as
  multiplications on the output that take the mapped-read total and effective
  genome size as inputs.
- **Pyramids.** Resampling the six merging statistics at doubling `bin_size`
  gives bigWig zoom levels and clodius tiles; rule 8's merge identity is what
  makes this exact.
- **Sparse matrices.** A `bin_size` grid with a cell barcode as a group column
  (rule 2) gives the ArchR/SnapATAC2 tile matrix and cooler's pixel table. What
  is not yet defined is their usual layout, a `(bin_id, group, value)` COO
  table.
- **A `members` aggregate.** The list of the members at a cell: the lossless
  member aggregate for overlapping members on the disjoin, where it is exact.
- **A delta form.** Boundary deltas (`chrom, pos, delta`: the change in a signal
  at each position, integrating back to it by a cumulative sum) are how a
  pile-up is computed, quadrat's `coverage_deltas` and GIQL's sweep-line plan
  both produce them, and they add across files. An earlier draft made them an
  output encoding of this RFC and no consumer read them as deltas; if one does,
  they belong to RFC 0004 as a third form.
- **`first` and `last`.** The value at the first and the last covered base of a
  cell, NaN kept, merging as `first` of the left cell and `last` of the right.
  With `min` and `max` they are the four statistics of M4 [2], which make a line
  rendering pixel-exact across column boundaries. No browser draws signal that
  way today, so they are not defined here; an implementation can add them under
  these names without conflict.
- **RunEndEncoded output.** An optional layout of run-form output once Polars
  and pyarrow kernels support it.

## References

1. J. Gray, S. Chaudhuri, A. Bosworth, A. Layman, D. Reichart, M. Venkatrao, F.
   Pellow and H. Pirahesh. "Data Cube: A Relational Aggregation Operator
   Generalizing Group-By, Cross-Tab, and Sub-Totals." *Data Mining and Knowledge
   Discovery* 1(1):29–53, 1997. doi:10.1023/A:1009726021843.
2. U. Jugel, Z. Jerzak, G. Hackenbroich and V. Markl. "M4: A
   Visualization-Oriented Time Series Data Aggregation." *Proceedings of the
   VLDB Endowment* 7(10):797–808, 2014. doi:10.14778/2732951.2732953.
