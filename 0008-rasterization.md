---
rfc: 8
authors: [Nezar Abdennur]
status: Draft
type: Kernel semantics
created: 2026-11-18
discussion: null
supersedes: null
---

# RFC 0008: Rasterization and resampling

## Summary

Define one operation, **rasterization**, that aggregates a table of
*members*, intervals on a reference, over the cells of a *grid* with a named
*aggregate*. A grid is laid on a *zone*: by default each contig, otherwise
each interval of a caller's table, taken independently. A zone is cut into
cells by the disjoin its members define, by a cell width, by a cell count
(UCSC's arithmetic, the metagene case), or by explicit edges. The output is
the grid as an interval table with a column per aggregate, or one row per
zone with a list per aggregate. Aggregates come in two families. Member
aggregates (`count`, `bases_covered`, and SQL aggregates such as `sum`)
apply to any member table and are
exact on the disjoin, where the same members cover every base of a cell.
Raster statistics (`value`, the identity; the UCSC statistics `min`,
`max`, `sum`, `mean`, `mean0` and the rest) apply to a raster, a table
with at most one value per base, such as a signal or the output of the
first family; that case is **resampling**, and the two compose, since a
member aggregate over the disjoin turns overlapping members into a raster.
Coverage is the contigs cut by
the disjoin with `count`; bedtools `map` is a zone table with one cell each;
deepTools' matrix is a zone table cut into `n` cells, nested. Slicing, the
selection of a raster's bases at windows with no aggregation, is RFC
0009's, and this operation's output is one of its inputs. What the members
are is the caller's: an engine turns an alignment, a BED12 or a gene into
the intervals to pile up with the projections and unnests it already has,
and which of a read's bases count is a modeling choice this RFC does not
rule. What it rules is the pile-up of the intervals once chosen: what a
disjoin is, the grids, when the identity is defined, what an empty cell
looks like, which of two "means" is meant, and how a summary merges. The
contract is the Arrow stream.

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

Two problems hide in that list. The first is how an alignment becomes
intervals: whether a deletion or an intron is covered, where a reverse
read's 5′ end is, what a Tn5 shift moves, whether a mate pair counts once.
Those are choices about what a read contributes, they are still being
explored (sequence-to-function models take one base per read today and may
not tomorrow), and an engine makes them with the projections and unnests it
already has, no kernel required: RFC 0006 says what a record's span and
CIGAR are, and the rest is column arithmetic. The second problem is how
intervals pile up once chosen, and no engine has that: GIQL issue #246
(`RASTERIZE`) has the most developed design and found that three query
plans produce bit-identical output, but it has no specification to test
against. This RFC rules the second problem and leaves the first to its
callers, so that GIQL, quadrat, oxbow and polars-bio can implement one
operation and check each other.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174.

### Scope and inputs

1. **One operation.** Rasterization takes **members**, a table of intervals;
   **zones**, by default the contigs and otherwise a table of intervals
   (rule 5); a **grid** on each zone (rule 5); and one or more **aggregates**
   (rules 7 and 8); and emits a value per aggregate for every cell of every
   grid, laid out flat or nested (rule 9). When the members are any
   interval table the aggregates are the member aggregates (rule 7). When
   the members are a raster, a table with at most one value per base, the
   aggregates are statistics of those values (rule 8); that case is
   **resampling**. The two compose: a member aggregate over the disjoin
   turns overlapping members into a raster. Coverage is the contigs cut by the
   disjoin with `count`; bedtools `map` and bioframe `coverage` are a zone
   table with one cell per zone; deepTools' matrix is a zone table cut into
   `n` cells, nested. Deriving the members from records with structure, the
   aligned blocks of a read, the exons of a gene, the blocks of a BED12, or
   one base of each, is a transform on the input table before the
   operation, not part of it. Selecting the bases of a raster at windows
   without aggregating, a slice, is RFC 0009's operation; its inputs are
   rasters, this operation's output among them.

2. **Members** use the RFC 0001 locus columns (rule 1): `chrom`, `start`,
   `end` and, when present, `strand`, in the canonical 0-based half-open
   convention (RFC 0001 rule 3), and any other columns; a member aggregate
   that reduces a column is told which one by the caller (rule 7), and a
   raster's value columns are its tracks (rule 8). An
   implementation MUST reject an input whose position columns
   are labeled `composeq:base = "1"` on `start` (RFC 0001 rule 5) unless it
   converts first. A signal is an RFC 0004 interval table. Members may
   overlap and repeat; an empty member (`start == end`) is a member of no
   cell. With a `strand` column, the members of each strand are piled up
   separately and the output carries `strand`; a caller who wants the
   strands pooled drops the column first. The part of a member outside
   `[0, length)` of its contig is cut off, and a member entirely outside
   contributes nothing, so no cell extends past a contig.

3. **Contig lengths** are required by the operation. They come from the
   caller, or from a side channel of the input (RFC 0001 rule 16); the stream
   does not carry them. A record on a contig not in the list MUST be dropped.
   If neither source names a length, an implementation MUST refuse rather
   than guess.

### Cells and aggregates

4. **Definition.** Aggregation takes the members (rule 2) and the cells of
    the grids (rule 5), and emits for every cell one value per aggregate
    (rules 7 and 8) of the members that overlap the cell.

5. **Zones and grids.** The cells of the output are those of a grid laid on
    each zone.
    - **Zones.** By default every contig of rule 3 is a zone. Otherwise the
      caller gives a table of intervals, in its row order, possibly
      overlapping, repeated and unsorted; each is a zone on its own, and the
      grids of two zones have nothing to do with each other. A zone MAY
      extend past its contig: the cells out there have no members (rule 2)
      and are empty, and a consumer tells them from the contig length (RFC
      0004 rule 11). A caller who wants such zones clipped, dropped or
      refused edits, filters or checks the zone table first; those are the
      out-of-bounds policies of RFC 0009 as transforms on the input.
    - **Grids.** A zone is cut into cells, all inside the zone, in order and
      without overlap, in one of four ways:
      - `disjoin`: the **disjoin** of the members that overlap the zone, cut
        to the zone: the coarsest set of non-overlapping intervals such that
        every member is a union of them and every one of them lies inside at
        least one member. Equivalently, taking every distinct `start` and
        `end` of the members on a contig as breakpoints in order, the cells
        are the intervals between consecutive breakpoints that at least one
        member covers. In other words: where two members meet end to end
        there are two cells, not one; where several members are identical
        there is one cell; and every base of a cell is covered by the same
        members, so nothing changes inside a cell. That is the disjoin
        proper; as a grid it also has the gaps, between its cells and from
        them to the zone's ends, as empty cells, so that it covers the zone
        like every other grid, and a sparse output (rule 9) is the disjoin
        proper again. Computed per strand
        when the members carry one (rule 2). This is Bioconductor's
        `disjoin`, GIQL's `DISJOIN`, and the one-dimensional case of a vector
        overlay.
      - `bin_size = b`: cells of `b` bases from the zone's start, the last
        holding the remainder. On the contigs this is RFC 0003's uniform
        tiling: cooler's bin table, bioframe `binnify`, deepTools' tiling,
        GIQL's `bin :=`.
      - `bins = n`: `n` cells, the edge of cell *i* at
        `start + floor(i × (end − start) / n)`, so that widths differ by at
        most one base and no edge is fractional, as UCSC's `bigWigSummary`
        cuts a region. A zone shorter than `n` has zero-width cells; such a
        cell is read as the one base at its start, `[a, a + 1)`, for
        membership (rule 6) and for every aggregate, as kent's
        `bbiSummaryArrayFromFull` does, so that asking for more cells than
        bases repeats each base's value, a zoom past the raster's
        resolution, rather than returning holes; the cell's `start` and
        `end` are emitted as computed, equal. An empty zone has `n` empty
        cells. This is the metagene and matrix case, and a browser's one
        cell per pixel.
      - `edges`: explicit breakpoints strictly inside the zone, in order;
        the cells run from the zone's start to the first breakpoint, between
        consecutive breakpoints, and from the last to the zone's end.
        Variable bins, a restriction digest.

    A grid covers the zone it is applied to: every position in the zone
    lies in exactly one grid cell. Cells that do not overlap any members
    are gap cells that may be omitted from the grid representation if
    this happens to be known, as in the sparse representation of a member
    table's disjoin grid (rule 9). A caller who wants only some regions
    makes them zones. The cells carry `chrom, start, end`; their width is `end − start` on the
    row, and a consumer MUST NOT need `bin_size` or `bins` from anywhere
    else to read the table (RFC 0001 rule 16).
    
    **Named cases.** A zone table with `bins = 1` is zonal statistics
    (bedtools `map`, bioframe `coverage`/`count_overlaps`, UCSC
    `bigWigAverageOverBed`, GIQL's `grid :=`); the contigs with `disjoin`
    are coverage (bedtools `genomecov -bg`, mosdepth per-base runs,
    pyranges `coverage_ranges`, GIQL's self mode); a zone table with
    `bins = n`, nested, is a matrix or a metagene (deepTools
    `computeMatrix`), and at `bin_size = 1` under `value` it is the rows
    a slice (RFC 0009) reads off a signal without this operation.

6. **Membership.** An input interval `[s, e)` is a member of cell `[a, b)`
    iff `max(s, a) < min(e, b)`; its **overlap length** is
    `min(e, b) − max(s, a)`. An empty input interval (`s == e`) is a member of
    no cell. A zero-width cell (`a == b`, rule 5's `bins = n`) is read as
    `[a, a + 1)` here and in every aggregate.

7. **Member aggregates: rasterizing a member table.** When the members are
    any interval table, an aggregate is a function of the set of members
    that overlap a cell, with each member counted once. An implementation
    MUST offer `count` and `bases_covered`. It MAY offer other aggregates
    of the members under their SQL names, `sum`, `min`, `max` and so on,
    including aggregates of member values weighted by the extent of each
    member's overlap with the cell (its overlap length, rule 6); this RFC
    defines none of those beyond what this rule says of every member
    aggregate. An aggregate that reduces a column, such as `sum`, reduces
    one **target column** of the members, which the caller MUST name; an
    implementation MUST NOT supply a default. `count` and `bases_covered`
    reduce nothing and take no column.

    | Name | Definition over the members that overlap a cell | Type |
    | --- | --- | --- |
    | `count` | the number of members | `Int64` |
    | `bases_covered` | the number of bases of the cell that at least one member covers (breadth) | `Int64` |
    | `sum` (MAY) | the sum of the target column over the members | `Float64` |

    On a disjoin cell the same members cover every base of the cell (rule
    5), so `count` is the depth at every base and `sum` is the summed value
    at every base; the aggregates are exact, and nothing has to be weighted
    by partial overlap. On a wider cell a member may cover only part of the
    cell. `count` and `sum` then count each member that touches the cell
    once: `count` is deepTools' reads-overlapping-bin and GIQL's
    `COUNT(*)`, and it is not depth. `bases_covered` is the one named
    aggregate that looks at bases rather than members. It equals the
    `bases_covered` of the sparse depth raster's summary (rule 8), computed
    in one pass, as bedtools `coverage` computes it. It is what bioframe,
    polars-bio and bedtools `coverage` call coverage, the breadth; this RFC
    does not use that word for an aggregate, because as many tools use it
    for depth. An overlap-weighted aggregate, such as the sum of each
    member's value times its overlap length (GIQL's `overlap_length`
    weighting; `samtools bedcov` with a value of 1), equals a two-step
    result, the disjoin under `sum` or `count` followed by the summary's
    `sum` (rule 8), and an engine computes it as an expression after an
    overlap join. A single member aggregate over the contigs produces a
    raster, which is the input of rule 8.

8. **Raster statistics: resampling a raster.** A **raster** is a member
    table with at most one value per base: its rows do not overlap within a
    strand and within a track, and its value columns are its tracks as RFC
    0004 defines them (its rule 17). An RFC 0004 signal is a raster, and so
    is the output of rule 7 over the contigs. Resampling a raster onto a
    grid reads the value at every base of a cell and emits statistics of
    those values for each track. It names no target column, because the
    raster's tracks are known from its schema. An implementation MUST
    reject a raster whose rows overlap rather than choose a reduction for
    the caller; the caller makes the table disjoint first with rule 7 over
    the disjoin, `count` for depth or, where offered, `sum` for a summed
    value. The statistics are the identity, the six base statistics, and
    the derived statistics that are computed from the six. An
    implementation MUST offer `value`, SHOULD offer the six base statistics,
    which merge (the distributive statistics below), and MAY offer the
    derived statistics; a consumer
    that has the six can compute every derived statistic itself.

    | Name | Definition over the bases of a cell `[a, b)` | Type |
    | --- | --- | --- |
    | `value` | the identity: the one value that every base of the cell holds. Defined when the grid refines the raster's runs, so that a single run covers the whole cell; empty when no run covers the cell; an error when a cell straddles two runs | the track's type |
    | `bases_covered` | the number of bases that have a value, NaN included (UCSC `validCount`) | `Int64` |
    | `nan_count` | the number of bases whose value is NaN; null when the source cannot say (RFC 0004 rule 15) | `Int64`, nullable |
    | `sum` | the sum of the numeric values | `Float64` |
    | `sum_squares` | the sum of their squares | `Float64` |
    | `min`, `max` | the smallest and largest numeric value; null when there is none | `Float64`, nullable |

    `value` is lossless and keeps the track's type. It is what makes a
    raster its own resampling, and it is what a slice (RFC 0009) reads at
    base resolution without this operation. A multi-track raster in RFC
    0004's long layout resampled onto the disjoin under `value` gives every
    track's value on the joint breakpoints, the struct layout of RFC 0004
    rule 17; that is the first step of any arithmetic across tracks.

    `sum` and `sum_squares` are `Float64` even for a `Float32`
    track, because a sum over many `Float32` values loses precision.

    If a member has a value of NaN, it is treated as data (RFC 0004 rule 4), 
    so it is counted in `bases_covered`. The base statistics above MUST exclude 
    NaN in their calculations to prevent their propagation. NaNs themselves are 
    monitored via `nan_count` such that `bases_covered − nan_count` gives the
    number of non-NaN covered bases in a cell.

   **Distributive statistics.** The six base statistics above,
    `bases_covered`, `nan_count`, `min`, `max`, `sum` and `sum_squares`,
    are UCSC's zoom record summaries (`validCount`, `minVal`, `maxVal`,
    `sumData`, `sumSquares`, with the NaN count added). They are
    *distributive* [1]: the value for a union of cells is computed from 
    the values of the parts by a fixed rule. For the case of a union of 
    two disjoint cells, the composite value is given by:

    * `bases_covered + bases_covered`
    * `nan_count + nan_count`, (null if either is null)
    * `min(min, min)`, `max(max, max)`, (null `min` or `max` is ignored)
    * `sum + sum`
    * `sum_squares + sum_squares`

    A producer that wants an output that can be merged later, a pyramid, 
    a tile cache, a zoom level, emits the six; conformance case 12 checks 
    that merging two cells' six gives the six of their union. 

   **Derived statistics.** Derived statistics are calculated from the six
    base statistics and the cell's width; they are *algebraic* [1] over
    those seven quantities. Examples include:

    | Name | Definition | Type |
    | --- | --- | --- |
    | `mean` | `sum / (bases_covered − nan_count)`; null when that is 0 or `nan_count` is null (pyBigWig, pybbi, UCSC `mean`) | `Float64`, nullable |
    | `mean0` | the mean over every base of the cell, uncovered bases taken as 0: `sum / ((b − a) − nan_count)` (UCSC `mean0`, pybigtools `uncovered=0`, mosdepth `--by`, Bioconductor `binnedAverage`) | `Float64` |
    | `std` | `sqrt(sum_squares / n − (sum / n)²)` with `n = bases_covered − nan_count`; null when `n = 0` | `Float64`, nullable |
    | `coverage_frac` | `bases_covered / (b − a)` (UCSC `coverage`; not named `coverage` here because many tools mean depth by that word) | `Float64` |

    **Uncovered bases.** Derived statistics may consider only the bases
    covered by members as their support or may consider the width of the
    cell as their support, taking uncovered bases to have the value 0.
    Names for such statistics sometimes carry the suffix `0`: `mean0`, 
    `min0`, `max0`, `std0`.
    
   **Holistic statistics.** A statistic with no bounded intermediate, such as
    a median or a mode, is *holistic*, meaning it cannot be offered by a 
    merged summary at all.

### Output

9. **Layout.** The output is **flat** or **nested**.
    - *Flat*: one row per cell, carrying the cell's `chrom, start, end`, the
      RFC 0001 labels (its rule 5), `strand` when the members had it (rule
      2), one column per aggregate, and, over a zone table, `zone_id`
      (`Int64`, the 0-based row index of the cell's zone in the caller's
      table), the key by which a cell is joined back to its zone even when
      zones repeat or overlap. Over the contigs the rows are sorted by `chrom, start` and do
      not overlap within a strand, and cells with no member MAY be omitted
      (sparse) or emitted with the empty-cell values of rule 11 (dense),
      either of which reads correctly because absence means what rule 11
      says; the choice SHOULD be reported with the parameters (rule 13).
      For the disjoin, sparse is the disjoin proper (bedtools `genomecov
      -bg`) and dense adds its gaps as empty cells (`-bga`, mosdepth's zero
      runs); in a single-aggregate output whose empty value is no data a
      null `value` is not allowed (RFC 0004 rule 4), so there the gaps stay
      absent.
      Over a zone table every cell is emitted, zone by zone in the caller's
      order. Merging adjacent cells whose aggregates are equal into one run
      is a transform on the output, not part of the operation.
    - *Nested*: the flat output imploded by zone, and by strand when the
      members had one: one row per zone in the caller's order, carrying
      `zone_id`, the zone's `chrom, start, end`, and per aggregate a list
      with one element per cell in genomic order, every cell present: RFC
      0004's dense window form under `value` and its dense summary form
      otherwise. The cells' coordinates implode with them into `starts` and
      `ends`, which are omitted when the row recovers the cells (RFC 0004
      rules 9 and 16): under `value` at `bin_size = 1`, under a summary at
      `bins = n` or a `bin_size` that divides the zone; a width with a
      remainder, the disjoin and `edges` carry them. The two layouts are the
      same data, and an engine moves between them with a group-by and an
      explode. Lists are in genomic order whatever the zone's `strand`;
      orienting a `-` zone's lists, the reversal and the swap of a strand
      pair, is the transform RFC 0009 rules 12 and 13 define, applied by the
      caller. The lists take RFC 0004 rule 9's shapes, and a producer MAY
      offer the fixed shape under a caller-given length as RFC 0009 rule 6
      does.

10. **Columns.** This RFC does not name output columns. How an API names
    the column that holds an aggregate or a statistic, by the statistic,
    by the input column, by both, or as a struct with one field per
    statistic, is its own business, and RFC 0004's struct layouts (its rule
    17) accommodate the common choices. An output that a producer labels
    with an RFC 0004 schema follows that RFC's column rules. In every
    layout the cell's `start` and `end` are the only statement of its
    width (RFC 0001 rule 16).

11. **Empty cells.** A cell that no member overlaps is **empty**. Its
    aggregates take the values their definitions give on nothing: 0 for
    `count`, `bases_covered`, `sum`, `sum_squares`, `nan_count`, `mean0`
    and `coverage_frac`; null for `min`, `max`, `mean` and `std`; and no
    value at all for `value`. A flat output may leave empty cells out (rule
    9), and a consumer reads a cell that is missing from a flat output as
    empty. The nested layout holds every cell, so an empty cell's zeros and
    nulls sit in the lists; a null there means no data (RFC 0001 rule 10),
    and the consumer fills it under RFC 0001 rule 12. A cell past the end
    of a contig (rule 5) is an ordinary empty cell; whether a consumer
    treats it as out of bounds is RFC 0004 rule 11's concern.

12. **Types.** Positions follow RFC 0001 rule 6. Sums are `Float64`
    (rules 7 and 8). Counts (`count`, `bases_covered`, `nan_count`) are
    `Int64`, or `Int32` from a producer that reports an error on overflow.
    A producer MUST NOT let a count wrap or saturate, and MUST NOT use a
    narrower integer: polars-bio's `Int16` depth overflows at 32,767, which
    deep amplicon panels reach.

13. **Parameters are out of band.** The parameters a run used, the zones
    and the grid, the aggregates and the target column, the layout,
    whether empty cells were left out, any filter applied to the members,
    and how the members were derived from records, are facts about the
    operation, not about the output. A reader needs none of them: what a
    column holds is in its name or its struct field (rule 10), and a
    cell's width is `end − start` (rule 5). This RFC defines no
    `composeq:` metadata key and no schema name. A producer does not put
    its parameters in the stream's metadata, which RFC 0001 rule 16
    reserves for facts about the data; it SHOULD expose them beside the
    stream, as quadrat's manifest does, so that two outputs can be compared
    or merged knowingly. An output that follows one of RFC 0004's forms MAY
    carry that form's `composeq:schema` name, and `composeq:base` as RFC
    0001 rule 16 provides.

## Rationale and alternatives

**One operation, and where it begins.** A single "pileup" that goes from BAM
to binned signal hides two choices: what a read contributes, and how a cell
reduces. An earlier draft of this RFC ruled both, with a section of
position rules (5′ end, 3′ end, fragment midpoint, span), shifts, a
`spliced` flag and a mate-counting rule, and it kept growing: deletions
needed a knob like introns, BED12 blocks and exons needed the same
treatment, mosdepth's once-counting needed a pairing step. All of it was
selecting the sub-intervals of a record that count, which an engine does
with a projection and an unnest, and none of it is agreed on in practice:
sequence-to-function models take one base per read today, and whether they
should train on the full pileup is an open question. So the RFC now begins
at the member table. The pile-up of intervals is what no engine has and
what the disagreements in the Motivation showed to need pinning; the
record's side is RFC 0006's to describe (its span and CIGAR) and the
caller's to choose from. GIQL #61 proposed the same boundary (a core
operator with strand, shift and scale as plain SQL around it).

**Zones and grids instead of kinds of cell.** An earlier draft named four
kinds of cell (`self`, `reference`, `fixed`, `dense`; then `disjoin`,
`grid`, `regions`, `windows`). They were points in a smaller space: where a
grid lives (the contigs, or each interval of a caller's table, taken
independently), how a zone is cut (its members' disjoin, a width, a count,
explicit edges), and how the output is laid out (the grid as a table, or a
list per zone). Naming the axes admits the combinations the names left out,
the disjoin within each gene, a matrix laid out flat, without a new word,
and makes plain the two things the names muddled: zonal statistics are a
zone table with one cell each, and a per-base window table is a zone table
at one base per cell, the same rows a slice (RFC 0009) reads off a raster. Map algebra draws the same lines: rasterizing onto a lattice is a
grid on the contigs, zonal statistics are zones, and the disjoin is vector
overlay. The by-count grid uses UCSC's integer arithmetic because metagenes
and matrices need a fixed number of cells per zone and no fractional edge,
and UCSC's reading of a zero-width cell as its first base because a browser
zoomed past the lattice wants each base repeated across its pixels, not
holes; pybbi inherits it from kent and pybigtools does the same.

**Rasterize and resample.** An earlier draft listed every aggregate in
one table with a precondition per row. The preconditions fell into two
groups, and the groups are the two inputs. A member aggregate is a function
of a set of members, which any interval table provides, and it is exact on
the disjoin because the set does not change inside a cell; on a wider cell
each member counts once, which is what SQL's `GROUP BY` over an overlap
join gives and what GIQL and deepTools do. A raster statistic reads one
value at every base, which only a raster provides: two members over the
same base give two values, and the RFC does not pick which one the mean
should use. The caller picks, by rasterizing first, and the output of that
step is a raster. Keeping the two families apart lets an API expose them as
two functions with different input contracts, `rasterize` for any interval
table and `resample` for a raster, where the second can check its
precondition in the same sweep that computes the result. Map algebra makes
the same cut: rasterizing a vector layer and resampling a raster are
different tools that share a grid.

**`value` as a statistic.** The identity is what a raster supports and what
a slice returns. Naming it as a statistic puts the lossless-versus-lossy
distinction on the statistic axis, where it belongs, rather than on a kind
of cell: a window at base resolution with `mean` over overlapping features
is a summary, and `value` on a grid whose bins lie inside a signal's runs
is lossless.

**The target column is named, never assumed.** Every tool that reduces a
value takes the column as a parameter (bedtools `map -c`, pyranges
`value_col`, GIQL `agg := SUM(v)`), because a BED5 reduces `score`, an
alignment table `mapq`, a pixel table `count`, and nothing in the data says
which. An earlier draft required the members to carry a column named
`value`, which was RFC 0004's single-track convention leaking into every
input, and a default of `value` when such a column exists would have hidden
a parameter in a column name and made a signal and a BED behave differently
for no stated reason. The caller names it, as the caller names the
out-of-bounds policy in RFC 0009. A raster is the one input that needs no
name, because RFC 0004 already says which of its columns are tracks, and
resampling applies to all of them, as slicing does.

**Column names are not this RFC's.** An earlier draft named a pileup's
summed weight `value` and every other aggregated column by its aggregate,
so that a one-statistic output was an RFC 0004 interval table by
construction. That tied the operation to one schema's column name, which
RFC 0004 may itself relax, and it ruled out ergonomic choices an API might
reasonably make: keeping the input column's name, qualifying it with the
statistic, or returning one struct per column with a field per statistic.
What a consumer needs is that a column's meaning be readable from its name
or its struct field, which is RFC 0004 rule 13's requirement for tables
that claim its schema and otherwise the API's.

**Drop counts are the API's to surface, not the stream's.** Rule 3 drops
members on contigs the caller did not name, and a caller should be able to
learn how many, so that a wrong contig list does not pass unnoticed. An
earlier draft said the count SHOULD be reported, which named no place and
could not be checked: the output has no row for it, and metadata is not the
place (rule 13). How an implementation tells its caller is its API's
business, as the parameters it ran with are: a return value beside the
batch, a warning, a manifest entry.

**Contig lengths from the caller, not the stream (rule 3).** Every grid, every
clip and every tiling engine needs them, for every query, and none of that
work is done per batch: an engine takes the lengths once from the index, the
header or the genome it serves. Putting them in a window's metadata would
repeat a fact the engine already holds and would not survive the first
operation that drops metadata (RFC 0001, Rationale).

**`mean` and `mean0` both named.** The notes found the same word meaning
two things in seven tools. Naming both after UCSC `bigWigAverageOverBed`,
the one tool that always reports both, costs nothing. An earlier draft put
a parameter behind the two names, `uncovered`, taken from pybigtools, which
changed what the six base statistics counted. That was a rule about an API
knob. The six now always have their usual meaning, over the covered bases,
and every statistic that takes uncovered bases as zero is a function of the
six and the cell's width: `mean0` divides `sum` by the width instead of by
`bases_covered`, `min0` is `min(min, 0)` when the cell has an uncovered
base, and so on. The `0` suffix is a naming convention for those, not a
rule, and the fills a consumer applies afterwards (`composeq:fill`,
`composeq:fill_oob`) are a separate matter.

**NaN excluded and counted.** Under IEEE propagation one NaN base makes a
whole cell's `sum`, `mean`, `min` and `max` NaN at every level of a pyramid
above it. Excluding NaN from the numeric statistics while counting it
(`nan_count`) is datashader's semantics (`count()` counts glyphs, `count(col)`
counts non-NaN values, `sum`/`min`/`max`/`mean` skip NaN), GIS resampling's
`skipna`, and HiGlass hitile's `nan_count`; the explicit count is what keeps
the summary mergeable.

**Float64 accumulation, integer counts allowed.** Summing many `Float32`
values drifts; summing in `Float64` and narrowing once does not, at
negligible cost. Integer depth is exact and compact, which is why every depth
tool uses it; `Int16` is excluded because 32,767 is exceeded routinely at
mitochondrial, rDNA and amplicon loci.

**Doing nothing.** Each project keeps its own pileup. GIQL #246 has no oracle
but bedtools; quadrat's tracks and polars-bio's `depth` cannot be compared
without reading both codebases; and the `mean`/`mean0` ambiguity continues
to produce silently different training targets.

## Prior art

Checked against source code and specifications on 2026-11-17.

- **bedtools `genomecov` / `coverage` / `map`**: the vocabulary for sparse
  and dense output (`-bg`, zeros absent; `-bga`, zeros present) and for a
  grid at bin 1 (`-d` 1-based, `-dz` 0-based nonzero); `coverage` reports count, bases covered,
  length and fraction; `map -o` is a zone table with one cell each. Its `-split`, `-5`, `-3`
  and `-scale` are choices about the members, made before the operation.
- **mosdepth**: `--by` reporting `mean0` per window, quantized runs. Its
  depth engine (CIGAR-walked, mates counted once) decides the members; the
  windows are a zone table with one cell each under `mean0`.
- **samtools `bedcov`**: the sum of per-base depth over regions, which is
  the two-step of rules 7 and 8 done in one pass.
- **deepTools 4.x**: reads-overlapping-bin (`count`) above `binSize = 1`,
  last bin short and kept; `--Offset` and RPKM/CPM/BPM/RPGC are transforms
  on the members and on the output.
- **bioframe `coverage` / `count_overlaps`, polars-bio `coverage` /
  `count_overlaps`**: breadth and count over a zone table; `binnify` as
  `bin_size` on the contigs with a short last bin.
- **polars-bio `depth`**: runs `contig, pos_start, pos_end, coverage(Int16)`,
  `filter_flag=1796`, 1-based by default. The cautionary case for rule 12.
- **pyranges `coverage_ranges`**: runs with zeros omitted, stranded by
  default, `value_col` for weights; `to_bigwig` normalizes to RPM by default.
- **GIQL #246 `RASTERIZE`**: self / `grid :=` / `bin :=` modes, `agg :=` with
  default `COUNT(*)` and reserved `overlap_length`, `COVERAGE(t)` sugar, and
  the finding that `GROUP BY`, sweep line and `DISJOIN` plans agree
  bit-for-bit on 99.4 M cut sites. Its `zeros :=` question is rule 9.
- **HTSeq `GenomicArray`** (step or ndarray storage, optionally stranded) and
  **Bioconductor `coverage` / `RleList`, `binnedAverage`, `tileGenome`**:
  run-length signal as a first-class type; `binnedAverage` is `mean0`.
- **UCSC `bigWigAverageOverBed`**: `size, covered, sum, mean0, mean`; the
  source of rule 8's names.
- **quadrat `Aggregate` (`005e0f5`)**: a derivation of members (position
  rules, shifts, a record filter) followed by this operation; the most
  explicit statement of what a read contributes, and the reason that choice
  is left to callers here.
- **cooler** (`pos // binsize` bins, bin table plus sparse pixel table) and
  **clodius** (sum/mean tile pyramids): `bin_size` on the contigs and the
  six distributive statistics as a merge-able aggregate state.
- **The data cube paper [1]**: the distributive, algebraic and holistic
  classes of aggregate function that rule 8 uses.

## Migration

- **quadrat.** Its `Aggregate` is a derivation of members (position rule,
  shifts, the record filter) followed by this operation; the derivation
  stays quadrat's, recorded in its manifest, and the pile-up, the summary
  and the output names are this RFC's. Its boundary deltas are an
  intermediate that integrates to this operation's output (see Future
  possibilities).
- **polars-bio.** `depth` should emit `chrom, start, end, coverage` 0-based
  (RFC 0001 migration), widen `coverage` to `Int32` or `Int64` with overflow
  checked, and treat `filter_flag` as the caller's predicate on the members.
  `coverage` and `count_overlaps` are `bases_covered` and `count` over a
  zone table and need only the output names.
- **GIQL.** `RASTERIZE` maps onto the grids and aggregates: its self mode is
  the contigs cut by the disjoin, `grid := t` is a zone table with one cell
  each, `bin := N` is `bin_size`; `agg := COUNT(*)` is
  `count`, `agg := SUM(v)` is `sum`, and `overlap_length` weighting is an
  overlap-weighted member aggregate this RFC does not name (rule 7).
  Deriving members from alignments is a projection before `RASTERIZE`,
  and `COVERAGE(t)` should mean the disjoin of the aligned blocks with
  `count`. `zeros :=` is rule 9.
  Chrom sizes become a required input (rule 3).
- **oxbow.** Its bigWig zoom records already are rule 8's six base statistics
  over a `bin_size` grid, field for field.
- **deepTools `computeMatrix`.** Is the nested layout over its BED as the
  zone table under `count`, with `bin_size` = its `--binSize` in
  `reference-point` mode (the point and the flanks are a transform on the
  zone table) and `bins = n` in `scale-regions` mode; `--skipZeros` is a
  consumer's filter on the output, and orienting `-` rows is RFC 0009's
  reversal.

## Conformance

An implementation runs the fixtures below and compares the `disjoin` output
against the oracle. The oracle is GIQL #246's `DISJOIN + GROUP BY` plan, cross-checked with
`bedtools genomecov -bg` over a BED (`disjoin`, `count`) and `bedtools map` /
`bedtools coverage` (a zone table with one cell each). Each fixture is a small BED or bigWig with
contig lengths, and the expected output is stated as `disjoin` cells.

1. **Count versus depth versus means.** Two intervals of length 50 at
   `start` 100 and 140 with `bin_size = 100`: bin
   `[100,200)` has `count = 2` and `bases_covered = 90`. The raster
   statistics are not defined on the intervals directly (rule 8): over their `disjoin` `count` (depth 1 on
   `[100,140)`, 2 on `[140,150)`, 1 on `[150,190)`) the bin has
   `bases_covered = 90`, `sum = 100`, `mean0 = 1.0`, `mean = 100/90`.
2. **Clipped to the contig.** Contig length 120, an interval `[100,150)`:
   `disjoin` with `count` gives `[100,120) = 1`. An interval at `start = 120`
   contributes nothing. Emitted dense, the output is `[0,100) = 0`,
   `[100,120) = 1`, bedtools `genomecov -bga`; sparse, the first row is
   absent, `-bg`.
3. **Empty bins.** `bin_size = 100` on a contig of length 250, one
   interval `[100,150)`: sparse output has one row; dense output has three
   rows with `count` 0, 1, 0, and the last bin is `[200,250)`.
4. **Last short bin.** Contig length 250, `bin_size = 100`: bins `[0,100)`,
   `[100,200)`, `[200,250)`; no bin `[200,300)`.
5. **Depth overflow.** 40,000 identical intervals at one locus: `Int64`
   depth reports 40,000; an `Int32` producer reports it too; emitting
   40,000 mod 2¹⁶ or 32,767 fails the fixture.
6. **Strands piled separately.** Two intervals on opposite strands over the
   same bases: the output has `strand` and a run of 1 on each; the same
   input with its `strand` column dropped gives one run of 2.
7. **A zone table echoes the index.** A zone table with a duplicated row,
   flat with `bins = 1`: both rows are emitted with their own `zone_id`
   and equal aggregates; imploded by `zone_id`, they are two nested rows.
8. **Coordinate label.** Input with `composeq:base = "1"` on `start` is
   rejected (or converted and labeled `"0"` on output).
9. **`value` needs disjoint members.** A signal of runs `[0,10) = 1.0,
   [10,20) = 2.0` with `bin_size = 5` under `value` of its `value` column gives
   four bins 1.0, 1.0, 2.0, 2.0; with `bin_size = 8` the bin `[8,16)` is an
   error; two overlapping members under `value` are an error.
10. **By-count cells.** A zone `[0,25)` with `bins = 4`: edges at 0, 6, 12,
    18 and 25 (widths 6, 6, 6, 7); nested, the list has four elements and a
    consumer recovers the edges from the zone's extent and the length.
11. **More cells than bases.** A zone `[10,13)` with `bins = 10` under
    `value` over a per-base signal gives the values of bases 10, 10, 10,
    10, 11, 11, 11, 12, 12, 12; flat, the zero-width rows have
    `start == end`.
12. **Merging two cells.** A signal with runs `[0,50) = 2.0`,
    `[50,60) = NaN` and `[120,200) = 1.0`, resampled with `bin_size = 100`
    and with `bin_size = 200`. Combining the two 100-base cells by rule 8's merge rule
    gives the 200-base cell exactly: `bases_covered = 140`,
    `nan_count = 10`, `sum = 180`, `sum_squares = 280`, `min = 1.0`,
    `max = 2.0`. The same signal with the second run removed: the cell
    `[100,200)` has null `min` and `max`, and the merged cell takes the
    first cell's, `2.0` and `2.0`.

## What would make this a mistake

- **The member table is the wrong place to begin.** If every pileup turns
  out to need the same derivation of members from alignments, and every
  implementation writes it, then a shared definition of that step was worth
  having after all, and the earlier draft's position rules come back as a
  separate RFC.
- **`value` as an aggregate confuses more than it unifies.** If the
  identity is only ever wanted as a slice (RFC 0009), which needs no
  aggregate, then `value` here names a case nobody calls, and the nested
  layout under `value` should go with it.

## Unresolved questions

1. **The disjoin output and RFC 0004's interval form.** A sparse output
   over the disjoin has a row only where a member lies, and rule 11 reads
   an absent base as zero for `count`-like aggregates. RFC 0004 rule 3 defines an absent row
   as *no data*, distinct from zero, and forbids inventing or dropping zero
   rows. The two give the same shape opposite semantics for an absent row,
   and a producer may label such an output `signal/0.1` (rule 13). Either a
   count-like output over `disjoin` fills the gaps with zero rows so that it
   is a plain RFC 0004 table, or this RFC states that its absent rows mean
   zero under those aggregates and no data under `value` and the summaries.
   Rule 10 now allows the first as the dense choice, which removes the
   conflict for a producer that takes it; what a sparse count-like output's
   absent rows mean to an RFC 0004 consumer is still open. Deferred.

Other questions an earlier draft carried (MAPQ 255 in a filter, the Tn5
arithmetic of particular tools, the `mate_overlap` tie-break, the weight
column's name, a once-per-fragment count) were each about deriving members
from alignments, which this RFC no longer rules; they are recorded under
Future possibilities.

## Future possibilities

- **Deriving members from alignments.** Cut sites (one base per read, the
  5′ end after a shift such as Tn5's), fragment midpoints from a pair's
  template length, mates counted once as the union of their blocks,
  extension to a fragment length (MACS3 `--extsize`, deepTools
  `--extendReads`), and which CIGAR operations count as covered are all
  transforms on the alignment table before this operation: RFC 0006's span
  and `cigar` give what they need, and an engine's projections and unnests
  do the rest. Which of them a sequence-to-function model should train on
  is open; quadrat is where they are explored, and a later RFC may name the
  ones that settle.
- **Per-base composition.** `pysam.count_coverage`-style A/C/G/T pileups and
  variant-aware pileup are a different operation (per-base allele counts) and
  belong to their own RFC.
- **Normalization.** RPKM, CPM, BPM, RPGC and RPM-by-default (pyranges) as
  multiplications on the output that take the mapped-read total and
  effective genome size as inputs.
- **Pyramids.** Resampling the six merging statistics at doubling
  `bin_size` gives bigWig zoom levels and clodius tiles; rule 8's merge
  identity is what makes this exact.
- **Sparse matrices.** A `bin_size` grid crossed with a per-record group key
  (cell barcode) gives the ArchR/SnapATAC2 tile matrix and cooler's pixel
  table as a `(bin_id, group, value)` COO table.
- **A `members` aggregate.** The list of the members at a cell: the lossless
  member aggregate for overlapping members on the disjoin, where it is exact.
- **A delta form.** Boundary deltas (`chrom, pos, delta`: the change in a
  signal at each position, integrating back to it by a cumulative sum) are
  how a pile-up is computed, quadrat's `coverage_deltas` and GIQL's
  sweep-line plan both produce them, and they add across files. An earlier
  draft made them an output encoding of this RFC and no consumer read them
  as deltas; if one does, they belong to RFC 0004 as a third form.
- **`first` and `last`.** The value at the first and the last covered base
  of a cell, NaN kept, merging as `first` of the left cell and `last` of
  the right. With `min` and `max` they are the four statistics of M4 [2],
  which make a line rendering pixel-exact across column boundaries. No browser draws
  signal that way today, so they are not defined here; an implementation
  can add them under these names without conflict.
- **RunEndEncoded output.** An optional layout of a flat output once Polars
  and pyarrow kernels support it.

## References

1. J. Gray, S. Chaudhuri, A. Bosworth, A. Layman, D. Reichart, M. Venkatrao,
   F. Pellow and H. Pirahesh. "Data Cube: A Relational Aggregation Operator
   Generalizing Group-By, Cross-Tab, and Sub-Totals." *Data Mining and
   Knowledge Discovery* 1(1):29–53, 1997. doi:10.1023/A:1009726021843.
2. U. Jugel, Z. Jerzak, G. Hackenbroich and V. Markl. "M4: A
   Visualization-Oriented Time Series Data Aggregation." *Proceedings of
   the VLDB Endowment* 7(10):797–808, 2014. doi:10.14778/2732951.2732953.
