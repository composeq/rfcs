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

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174.

### Scope

Rasterization takes members (rule 1), zones (rule 4), a grid on each zone (rule
5\) and one or more aggregates (rules 7 and 8). It emits one value per aggregate
for every cell, laid out in run or zone form (rule 10). Slicing (rule 11) is
resampling under `value` onto a one-base grid. Orientation (rule 12) reads a `-`
zone from the input's `-` track, from 5′ to 3′.

Deriving members from records with structure, such as the aligned blocks of a
read, the exons of a gene, the blocks of a BED12, or one base of each, is a
transform on the input before the operation.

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

3. **Contig lengths.** The operation requires contig lengths (RFC 0001 rule 17).
   A member on a contig not in the list MUST be dropped. If no length is
   available for a contig, an implementation MUST refuse rather than guess. Any
   part of a member outside `[0, length)` of its contig is cut off, and a member
   entirely outside its contig contributes nothing. A producer SHOULD emit a
   warning if members partially or fully outside a contig are detected.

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
   - *Explicit edges*: breakpoints strictly inside the zone, in order. The cells
     run from the zone's start to the first breakpoint, between consecutive
     breakpoints, and from the last breakpoint to the zone's end.

6. **Membership.** A member `[s, e)` belongs to a cell `[a, b)` when
   `max(s, a) < min(e, b)`. Its **overlap length** is `min(e, b) − max(s, a)`. A
   zero-width cell (`a == b`) is read as the one base `[a, a + 1)`, for
   membership and for every aggregate. Asking for more cells than bases
   therefore repeats each base's value instead of returning empty cells. The
   cell's `start` and `end` are still emitted as computed, equal.

### Aggregation and resampling

Some informative examples are reducible to combinations of zones, grid
structure, and aggregate:

| Case               | Zones              | Grid                   | Aggregate | Common Tools                                                                                        |
| ------------------ | ------------------ | ---------------------- | --------- | --------------------------------------------------------------------------------------------------- |
| coverage           | contigs            | `disjoin`              | `count`   | bedtools `genomecov -bg`, mosdepth per-base runs, pyranges `coverage_ranges`, GIQL self mode        |
| binned signal      | contigs            | `bin_size`             | any       | cooler's bin table, bioframe `binnify`, deepTools' tiling, GIQL `bin :=`; RFC 0003's uniform tiling |
| zonal statistics   | zone table         | `bins = 1`             | any       | bedtools `map`, bioframe `coverage`/`count_overlaps`, UCSC `bigWigAverageOverBed`, GIQL `grid :=`   |
| matrix or metagene | zone table, nested | `bins = n`, `bin_size` | any       | deepTools `computeMatrix`                                                                           |
| one cell per pixel | a region           | `bins = n`             | any       | UCSC `bigWigSummary`, kent's `bbiSummaryArrayFromFull`, pybigtools `values()`, pyBigWig `stats()`   |
| per-base window    | zone table, nested | `bin_size = 1`         | `value`   | pyBigWig/pybigtools `values()`                                                                      |

On a disjoin cell, every member covers the whole cell, so `count` is the depth
at every base in the cell and `sum` is the summed value across members shared at
every base. When a member covers only part of the cell `count` yields the number
of overlapping members, but not the depth across the cell.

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
    a group (rule 2) and a value column. Its values may be of any type. A raster
    is given in one of three ways:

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
    | `nan_count`     | the number of bases whose value is NaN; null when the source cannot say (RFC 0004 rule 18) | `Int64`, nullable   |
    | `sum`           | the sum of the numeric values                                                              | `Float64`           |
    | `sum_squares`   | the sum of their squares                                                                   | `Float64`           |
    | `min`, `max`    | the smallest and largest numeric value; null when there is none                            | `Float64`, nullable |

    `value` is lossless and keeps the track's type. It is defined only when the
    grid refines the raster's runs and gaps. An implementation MUST report an
    error for a cell that contains the edge of a run in its interior, whether
    the other side is another run or a gap. `value` applies to values of any
    type, including sequences, where the values are string characters. The other
    statistics, and the rules for empty cells, NaN and types below, apply only
    to numeric values.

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

    **Derived statistics**. An implementation MAY offer derived statistics. The
    following examples are *algebraic* [1] aggregates: functions of the six base
    statistics and the cell's width. Examples:

    | Name            | Definition                                                                                                                                                                              | Type                |
    | --------------- | --------------------------------------------------------------------------------------------------------------------------------------------------------------------------------------- | ------------------- |
    | `mean`          | `sum / (bases_covered − nan_count)`; null when that is 0 or `nan_count` is null (pyBigWig, pybbi, UCSC `mean`)                                                                          | `Float64`, nullable |
    | `mean0`         | the mean over every base of the cell, uncovered bases taken as 0: `sum / ((b − a) − nan_count)` (UCSC `mean0`, pybigtools `uncovered=0`, mosdepth `--by`, Bioconductor `binnedAverage`) | `Float64`           |
    | `std`           | `sqrt(sum_squares / n − (sum / n)²)` with `n = bases_covered − nan_count`; null when `n = 0`                                                                                            | `Float64`, nullable |
    | `coverage_frac` | `bases_covered / (b − a)` (UCSC `coverage`)                                                                                                                                             | `Float64`           |

    Here `b − a` is the cell's width, which is 1 for a zero-width cell (rule 6).

    A name ending in `0` (`mean0`, `min0`, `max0`, `std0`) MAY be used to denote
    a statistic that takes uncovered bases as 0. Note that a statistic with no
    bounded intermediate, such as a median or a mode, is *holistic*: it cannot
    be computed from merged summaries.

09. **Out of bounds zones.** A zone is **out of bounds** when `start < 0` or
    `end > length(chrom)`. When the zones come from a zone table, the caller
    MUST choose a policy for such zones:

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

    A producer MAY leave empty cells (rule 8) out of run-form output. A reader
    treats a missing run as a gap with no data (RFC 0004 rule 5). For example,
    for `count`, this means a region with no members reads as a gap, even though
    its count is 0. A producer that omits empty cells of `count`,
    `bases_covered` or `sum` SHOULD set `composeq:fill` to 0 (RFC 0001 rule 12),
    so that a consumer that fills gaps writes 0 there. Otherwise, a caller who
    needs the distinction between 0 and no data can request all cells.

### Slicing and orientation

11. **Slicing.** A **slice** is resampling under `value` onto a grid of fixed
    bin size 1 laid on each zone of a zone table, in zone form. Every edge of a
    raster falls between two bases, so a one-base grid is always a refinement of
    a raster. That means `value` is always defined for every cell, and each
    element of a slice holds the value of one base. A slice selects values and
    computes no statistics.

    - For a signal, each element has the type of its value column.
    - For a sequence, a slice is a string of the same type as `sequence`, with
      one character per base, kept exactly as RFC 0002 rule 3 requires. It is
      not a signal table. Under `pad` (rule 9), each position outside the contig
      is the character `N` instead of null.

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
    true (RFC 0004 rule 8). Element *i* of each list then describes the cell
    *L − 1 − i* in genomic order. In a slice, element or character *i* of a `-`
    row holds the value at base `end − 1 − i`, and for a sequence this is the
    reverse complement. Oriented output carries `reversed` on every row, false
    for rows that were not reversed. A zone whose strand is
    `?` or null is computed in genomic order from unstranded input. For stranded
    input, such a zone is an error.

    Values are not negated or otherwise changed. Orientation is applied after
    padding, so padding that lies past the contig's end in reference coordinates
    appears at the start of an oriented `-` row.

## Motivation

Every member project rasterizes, and no two agree:

- **The same BAM gives different coverage.** bedtools `genomecov` counts a
  deletion as covered; `samtools depth` does not unless `-J`. mosdepth and
  `mpileup` count an overlapping mate pair once; `samtools depth` and bedtools
  count it twice. mosdepth and polars-bio drop flags `0x704` by default;
  bedtools and deepTools drop nothing; quadrat drops `0xF04`.
- **"Binned coverage" means three things.** deepTools `bamCoverage` at
  `binSize > 1` counts reads overlapping a bin; mosdepth `--by` reports the mean
  per-base depth; `samtools bedcov` reports the sum. They differ by a factor of
  about read length over bin size.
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

Two problems hide in that list. The first is how an alignment becomes intervals:
whether a deletion or an intron is covered, where a reverse read's 5′ end is,
what a Tn5 shift moves, whether a mate pair counts once. Those are choices about
what a read contributes, they are still being explored (sequence-to-function
models take one base per read today and may not tomorrow), and an engine makes
them with the projections and unnests it already has, no kernel required: RFC
0006 says what a record's span and CIGAR are, and the rest is column arithmetic.
The second problem is how intervals pile up once chosen, and no engine has that:
GIQL issue #246 (`RASTERIZE`) has the most developed design and found that three
query plans produce bit-identical output, but it has no specification to test
against. This RFC rules the second problem and leaves the first to its callers,
so that GIQL, quadrat, oxbow and polars-bio can implement one operation and
check each other.

Slicing, the extraction of sequence and per-base signal at a batch of windows,
is the input pipeline of every sequence model, and its tools disagree just as
silently. A window that runs off a contig is truncated by pyfaidx, pysam,
noodles and kipoiseq, raises an error in pyBigWig, is filled with a sentinel by
pybbi and GenVarLoader, is dropped by tangermeme, and becomes `""` in Selene.
Most readers ignore strand. GenVarLoader and gReLU reverse signal along
position, and bpnet-lite also flips the track axis, which is correct only when
the tracks are exactly one `+`/`-` pair. Selene pads an out-of-bounds `-` window
after reverse complementing it, so the padding lands at the wrong end. Two
projects can read the same BED and FASTA and produce tensors that differ in
width, orientation or alignment.

## Rationale and alternatives

**One operation, and where it begins.** A single "pileup" that goes from BAM to
binned signal hides two choices: what a read contributes, and how a cell
reduces. An earlier draft of this RFC ruled both, with a section of position
rules (5′ end, 3′ end, fragment midpoint, span), shifts, a `spliced` flag and a
mate-counting rule, and it kept growing: deletions needed a knob like introns,
BED12 blocks and exons needed the same treatment, mosdepth's once-counting
needed a pairing step. All of it was selecting the sub-intervals of a record
that count, which an engine does with a projection and an unnest, and none of it
is agreed on in practice: sequence-to-function models take one base per read
today, and whether they should train on the full pileup is an open question. So
the RFC now begins at the member table. The pile-up of intervals is what no
engine has and what the disagreements in the Motivation showed to need pinning;
the record's side is RFC 0006's to describe (its span and CIGAR) and the
caller's to choose from. GIQL #61 proposed the same boundary (a core operator
with strand, shift and scale as plain SQL around it).

**Zones and grids instead of kinds of cell.** An earlier draft named four kinds
of cell (`self`, `reference`, `fixed`, `dense`; then `disjoin`, `grid`,
`regions`, `windows`). They were points in a smaller space: where a grid lives
(the contigs, or each interval of a caller's table, taken independently), how a
zone is cut (its members' disjoin, a width, a count, explicit edges), and how
the output is laid out (the grid as a table, or a list per zone). Naming the
axes admits the combinations the names left out, the disjoin within each gene, a
matrix laid out flat, without a new word, and makes plain the two things the
names muddled: zonal statistics are a zone table with one cell each, and a
per-base window table is a zone table at one base per cell, the same rows a
slice (rule 11) reads off a raster. Map algebra draws the same lines:
rasterizing onto a lattice is a grid on the contigs, zonal statistics are zones,
and the disjoin is vector overlay. The by-count grid uses UCSC's integer
arithmetic because metagenes and matrices need a fixed number of cells per zone
and no fractional edge, and UCSC's reading of a zero-width cell as its first
base because a browser zoomed past the lattice wants each base repeated across
its pixels, not holes; pybbi inherits it from kent and pybigtools does the same.

**Rasterize and resample.** An earlier draft listed every aggregate in one table
with a precondition per row. The preconditions fell into two groups, and the
groups are the two inputs. A member aggregate is a function of a set of members,
which any interval table provides, and it is exact on the disjoin because the
set does not change inside a cell; on a wider cell each member counts once,
which is what SQL's `GROUP BY` over an overlap join gives and what GIQL and
deepTools do. A raster statistic reads one value at every base, which only a
raster provides: two members over the same base give two values, and the RFC
does not pick which one the mean should use. The caller picks, by rasterizing
first, and the output of that step is a raster. Keeping the two families apart
lets an API expose them as two functions with different input contracts,
`rasterize` for any interval table and `resample` for a raster, where the second
can check its precondition in the same sweep that computes the result. Map
algebra makes the same cut: rasterizing a vector layer and resampling a raster
are different tools that share a grid.

**`value` as a statistic.** The identity is what a raster supports and what a
slice returns. Naming it as a statistic puts the lossless-versus-lossy
distinction on the statistic axis, where it belongs, rather than on a kind of
cell: a window at base resolution with `mean` over overlapping features is a
summary, and `value` on a grid whose bins lie inside a signal's runs is
lossless.

**The target column is named, never assumed.** Every tool that reduces a value
takes the column as a parameter (bedtools `map -c`, pyranges `value_col`, GIQL
`agg := SUM(v)`), because a BED5 reduces `score`, an alignment table `mapq`, a
pixel table `count`, and nothing in the data says which. An earlier draft
required the members to carry a column named `value`, which was RFC 0004's
single-track convention leaking into every input, and a default of `value` when
such a column exists would have hidden a parameter in a column name and made a
signal and a BED behave differently for no stated reason. The caller names it,
as the caller names the out-of-bounds policy (rule 9). A raster's value columns
are named the same way (rule 8): a column's type does not say whether it is a
track, and a signal table may carry attributes beside its tracks.

**Groups named by the caller.** Several tools split by strand whenever a
`strand` column is present (pyranges by default), and others never do. Either
default hides a choice in the presence of a column. Strand is also one case of
a wider need: a track, a sample or a cell barcode splits a table the same way.
So the caller names the group columns (rule 2), and nothing is split unless it
asks.

**Column names are not this RFC's.** An earlier draft named a pileup's summed
weight `value` and every other aggregated column by its aggregate, so that a
one-statistic output was an RFC 0004 run-form table by construction. That tied
the operation to one schema's column name, which RFC 0004 may itself relax, and
it ruled out ergonomic choices an API might reasonably make: keeping the input
column's name, qualifying it with the statistic, or returning one struct per
column with a field per statistic. What a consumer needs is that a column's
meaning be readable from its name or its struct field, and that is the API's to
provide (RFC 0004, Unresolved questions).

**Drop counts are the API's to surface, not the stream's.** Rule 3 drops members
on contigs the caller did not name, and a caller should be able to learn how
many, so that a wrong contig list does not pass unnoticed. An earlier draft said
the count SHOULD be reported, which named no place and could not be checked: the
output has no row for it, and metadata is not the place (RFC 0001 rule 16). How
an implementation tells its caller is its API's business, as the parameters it
ran with are: a return value beside the batch, a warning, a manifest entry.

**Contig lengths from the caller, not the stream (rule 3).** Every grid, every
clip and every tiling engine needs them, for every query, and none of that work
is done per batch: an engine takes the lengths once from the index, the header
or the genome it serves. Putting them in a window's metadata would repeat a fact
the engine already holds and would not survive the first operation that drops
metadata (RFC 0001 rules 16 and 17).

**`mean` and `mean0` both named.** The notes found the same word meaning two
things in seven tools. Naming both after UCSC `bigWigAverageOverBed`, the one
tool that always reports both, costs nothing. An earlier draft put a parameter
behind the two names, `uncovered`, taken from pybigtools, which changed what the
six base statistics counted. That was a rule about an API knob. The six now
always have their usual meaning, over the covered bases, and every statistic
that takes uncovered bases as zero is a function of the six and the cell's
width: `mean0` divides `sum` by the width instead of by `bases_covered`, `min0`
is `min(min, 0)` when the cell has an uncovered base, and so on. The `0` suffix
is a naming convention for those, not a rule, and the fills a consumer applies
afterwards (`composeq:fill`, `composeq:fill_oob`) are a separate matter.

**NaN excluded and counted.** Under IEEE propagation one NaN base makes a whole
cell's `sum`, `mean`, `min` and `max` NaN at every level of a pyramid above it.
Excluding NaN from the numeric statistics while counting it (`nan_count`) is
datashader's semantics (`count()` counts glyphs, `count(col)` counts non-NaN
values, `sum`/`min`/`max`/`mean` skip NaN), GIS resampling's `skipna`, and
HiGlass hitile's `nan_count`; the explicit count is what keeps the summary
mergeable. For the same reason, a cell whose values are all NaN takes the merge
identities, 0 for the sums and null for `min` and `max`, rather than NaN, which
would poison any cell it is merged with. Member `sum` is not merged, so it keeps
NaN for a cell whose members are all NaN: the disjoin raster then records those
bases as measured but not a number, and resampling counts them in
`nan_count`.

**Float64 accumulation, integer counts allowed.** Summing many `Float32` values
drifts; summing in `Float64` and narrowing once does not, at negligible cost.
Integer depth is exact and compact, which is why every depth tool uses it;
`Int16` is excluded because 32,767 is exceeded routinely at mitochondrial, rDNA
and amplicon loci.

**Slicing is resampling.** An earlier draft defined slicing in a separate RFC
0009, as an operation that selects and never computes. Once resampling had the
identity statistic `value`, a slice of a signal was resampling under `value` on
a one-base grid, and the two RFCs described the same computation twice. Treating
a sequence as a raster with character values, for which `value` is the only
statistic, extends the same definition to FASTA. What 0009 added beyond that,
the out-of-bounds policy and orientation, applies to any zone table and now
lives in rules 9 and 12. Its query echo is dropped: the zone identification that
RFC 0004 requires already joins a row back to its zone.

**A required out-of-bounds policy, not a default.** No single out-of-bounds
behavior is used by more than a third of the tools surveyed, so any default
would surprise most users. Three of the five behaviors in the wild (truncate,
`""`, drop silently) change the output shape without saying so. Requiring the
caller to choose costs one argument. With the contigs as zones the question
cannot arise, so the policy is required only for a zone table.

**`N` as the sequence pad.** It is what pyfaidx (`default_seq`), GenVarLoader
and Selene use, it encodes to all zeros in the usual one-hot, and it is a legal
FASTA character, so a padded window is still valid sequence. A consumer that
needs to tell padding from an `N` in the reference compares the zone with the
contig length.

**Orientation reads the zone's own strand.** An earlier draft defined
orientation as three steps on a `-` row: reverse every list, complement a
sequence, and swap the two columns of each strand pair. Giving every input a
`+` track and a `-` track makes these one rule. A `-` zone reads the `-` track
from 5′ to 3′. For an unstranded signal that track is the same as the `+` track,
for a stranded signal it is the `-` strand's data, and for a sequence it is the
Crick strand, the complement of the Watson strand. Reverse complementing is then
not a special case, and sequence and signal stay aligned, because both are read
the same way. Orientation happens only when the caller names the attribute that
holds the strand, for the same reason that grouping by strand does (rule 2).
An oriented row says so in its `reversed` column (RFC 0004 rule 8), so a reader
of the output does not need to know what the caller asked for.

Padding is placed before orientation because a window is a span of reference
coordinates and the strand only decides how it is read out. Selene's ordering is
the counterexample.

A `-` zone gives the sense track only. Models that predict both strands, such as
BPNet, also want the antisense track in the same orientation. A caller gets it
by slicing the opposite track and reversing the rows of `-` zones, which is a
per-row expression. bpnet-lite instead flips the whole track axis, which
permutes tasks when there are more than two tracks. An earlier draft carried
strand pairs as a struct type and swapped them; this RFC needs neither.

**One-hot and centering are transforms.** One-hot encoding is a transform on a
sequence slice, and centering is a rewrite of the zone table. Neither changes
what slicing does, and both are left to the caller.

**Doing nothing.** Each project keeps its own pileup. GIQL #246 has no oracle
but bedtools; quadrat's tracks and polars-bio's `depth` cannot be compared
without reading both codebases; and the `mean`/`mean0` ambiguity continues to
produce silently different training targets.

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
  (here, `strand` named as a group column, rule 2),
  `value_col` for weights; `to_bigwig` normalizes to RPM by default.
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

## Migration

- **quadrat.** Its `Aggregate` is a derivation of members (position rule,
  shifts, the record filter) followed by this operation; the derivation stays
  quadrat's, recorded in its manifest, and the pile-up, the summary and the
  output names are this RFC's. Its boundary deltas are an intermediate that
  integrates to this operation's output (see Future possibilities).
- **polars-bio.** `depth` should emit `chrom, start, end, coverage` 0-based (RFC
  0001 migration), widen `coverage` to `Int32` or `Int64` with overflow checked,
  and treat `filter_flag` as the caller's predicate on the members. `coverage`
  and `count_overlaps` are `bases_covered` and `count` over a zone table and
  need only the output names.
- **GIQL.** `RASTERIZE` maps onto the grids and aggregates: its self mode is the
  contigs cut by the disjoin, `grid := t` is a zone table with one cell each,
  `bin := N` is `bin_size`; `agg := COUNT(*)` is `count`, `agg := SUM(v)` is
  `sum`, and `overlap_length` weighting is an overlap-weighted member aggregate
  this RFC does not name (rule 7). Deriving members from alignments is a
  projection before `RASTERIZE`, and `COVERAGE(t)` should mean the disjoin of
  the aligned blocks with `count`. `zeros :=` is rule 10. Chrom sizes become a
  required input (rule 3).
- **oxbow.** Its bigWig zoom records already are rule 8's six base statistics
  over a `bin_size` grid, field for field.
- **deepTools `computeMatrix`.** Is zone form over its BED as the zone
  table under `count`, with `bin_size` = its `--binSize` in `reference-point`
  mode (the point and the flanks are a transform on the zone table) and
  `bins = n` in `scale-regions` mode; `--skipZeros` is a consumer's filter on
  the output, and orienting `-` rows is rule 12.

## Conformance

An implementation runs the fixtures below and compares the `disjoin` output
against the oracle. The oracle is GIQL #246's `DISJOIN + GROUP BY` plan,
cross-checked with `bedtools genomecov -bg` over a BED (`disjoin`, `count`) and
`bedtools map` / `bedtools coverage` (a zone table with one cell each). Each
fixture is a small BED or bigWig with contig lengths, and the expected output is
stated as `disjoin` cells.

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
    and 25 (widths 6, 6, 6, 7); nested, the list has four elements and a
    consumer recovers the edges from the zone's extent and the length.

11. **More cells than bases.** A zone `[10,13)` with `bins = 10` under `value`
    over a per-base signal gives the values of bases 10, 10, 10, 10, 11, 11, 11,
    12, 12, 12; flat, the zero-width rows have `start == end`.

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
    reverse complement of the unoriented slice, and `reversed` is true. Without
    a request to orient, the slice is in genomic order and has no `reversed`
    column.

16. **Complement table.** A `-` zone over a sequence `acgtRYKMBVDHSWN*-.U`,
    oriented, gives `U.-*NWSDHBVKMRYacgt`.

17. **Stranded and unstranded signal.** A stranded signal with `+` values 1, 2,
    3 and `-` values 7, 8, 9 over a 3-base zone. Oriented, a `+` zone gives 1,
    2, 3 with `reversed` false, and a `-` zone gives 9, 8, 7 with `reversed`
    true. A zone with strand `?` is an error. The
    `+` values alone, as an unstranded signal, give 3, 2, 1 for the `-` zone and
    1, 2, 3 for the `?` zone.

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
- **RunEndEncoded output.** An optional layout of run-form output once Polars and
  pyarrow kernels support it.

## References

1. J. Gray, S. Chaudhuri, A. Bosworth, A. Layman, D. Reichart, M. Venkatrao, F.
   Pellow and H. Pirahesh. "Data Cube: A Relational Aggregation Operator
   Generalizing Group-By, Cross-Tab, and Sub-Totals." *Data Mining and Knowledge
   Discovery* 1(1):29–53, 1997. doi:10.1023/A:1009726021843.
2. U. Jugel, Z. Jerzak, G. Hackenbroich and V. Markl. "M4: A
   Visualization-Oriented Time Series Data Aggregation." *Proceedings of the
   VLDB Endowment* 7(10):797–808, 2014. doi:10.14778/2732951.2732953.
