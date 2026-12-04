---
rfc: 4
authors: [Nezar Abdennur]
status: Draft
type: Schema
created: 2026-11-18
discussion:
supersedes:
---

# RFC 0004: Arrow schemas for genomic signal tracks

## Summary

A **signal track** is defined as a quantitative raster on the genomic coordinate
lattice: every nucleotide position maps to at most one signal value. A signal
track may be defined over a whole genome, a contig, or a shorter contiguous
region. These regions are termed "zones". This RFC defines tables that may hold
one or several independent signal tracks covering one or more independent zones.
There are two layouts.

**Run form** (`chrom, start, end, value`) is the canonical interchange layout.
It is a run-length representation of the single-nucleotide raster: the runs of a
single track do not overlap. A gap or missing position is interpreted as having
*no data*, which is distinct from an explicit zero. Gap intervals may be
included by using null values, or excluded from the stream. Multiple tracks can
be represented in a stream using an additional identifier column. Independent
signal tracks covering different zones can also be represented in a stream by
using a join column to a zone table.

**Zone form** (zone, `values`) is the form more suitable for array-oriented
applications. Each zone is divided into "cells", and a values list holds one
element per cell. In a dense row the cells cover the zone, and a gap is a cell
with a null value; a sparse row may leave gaps out. Commonly, cells represent
single nucleotides, bins of a fixed width, or a zone divided into a fixed number
of bins of nearly equal width, so the bin edges are implicit and can be
reconstructed. A `bin_size` column gives cells of a fixed width with a shorter
last cell, and `block_starts` gives any other cells of a dense row. A sparse row
gives its cells as `starts` and `ends` or as `block_starts` and `block_sizes`.

A signal track's values may be measurements, statistics derived from a
collection of intervals, or a finer raster resampled onto a coarser grid.

## Motivation

Genomic signal feeds genome browsers, coverage pipelines and nearly every
sequence-to-function model. Projects disagree on basic representations. They
disagree on what an uncovered base means (NaN, 0 or NA), so the same file gives
different results on different engines. They disagree on coordinate and value
types. Every machine-learning loader turns windows into dense arrays with its
own fill policy. And the UCSC zoom-level summary is shared by every bigWig
library under different names, with nothing saying how two summaries combine.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174. This RFC follows CompoSeq RFC 0001; rule numbers cited as
"RFC 0001 rule N" refer to it.

### Scope

This RFC specifies one data type, **Signal 0.1**, in two layouts:

| Layout    | `composeq:schema`  | One row per                                       |
| --------- | ------------------ | ------------------------------------------------- |
| Run form  | `signal-runs/0.1`  | a run: an interval with one value per track       |
| Zone form | `signal-zones/0.1` | a zone: a list per zone with one element per cell |

### Terms

A **signal track** is a raster on the reference: an assignment of at most one
value to each position.

A **zone** is a contiguous region a track is defined over: a contig, or an
interval within one. A **run** is an interval over which a track has one value.

A **cell** is one interval of a partition of a zone; a track's value over a cell
is defined when one run covers the whole cell. A position of a zone that no run
covers has **no data**, which is distinct from a value of zero.

A **value column** holds a track's values. Other columns are attribute columns
(RFC 0003 rule 2). A column's type does not say whether it is a value column, so
an operation that reads a signal table is told which columns are value columns
by its caller (RFC 0008 rule 8).

A table in run form can hold several tracks either in (i) a **wide** layout,
with one value column per track, which may be flat or in a nested structure, or
in (ii) a **tidy** layout, with a single value column and a `track` column
naming each row's track. A table in zone form can hold several tracks only in
the **wide** layout.

Stranded tracks, which are pairs of tracks over the same zone associated with
opposite strands, can be distinguished using the `strand` column in **tidy**
form or by distinct value column names in **wide** form.

### Run form

Each row corresponds to a run interval of a single value per track.

| Column               | Logical type | Presence    | Nullable | Meaning                                                                     |
| -------------------- | ------------ | ----------- | -------- | --------------------------------------------------------------------------- |
| `chrom`              | string       | required    | no       | contig of the track's zone                                                  |
| *other zone columns* | -            | optional    | no       | other locus columns describing zone intervals or a join key to a zone table |
| `start`              | integer      | required    | no       | first base of the run, 0-based                                              |
| `end`                | integer      | required    | no       | one past the 0-based last base                                              |
| `track`              | string       | optional    | no       | the name of the run's track (tidy form only)                                |
| *value columns* …    | numeric      | one or more | yes      | a track's value over `[start, end)`                                         |
| *attributes* …       | any          | optional    | any      | any further property of the run (RFC 0003 rule 2)                           |

1. **Zones.** A table holds runs of one or more zones, with one or more tracks
   defined on each. Zones are independent: runs of different zones MAY overlap.
   A producer SHOULD emit sufficient information about each zone to decode its
   extent, given contig lengths (RFC 0001 rule 17). A producer MUST emit
   `chrom`, since it is also a locus column for each run interval. If zone
   extents are not indicated, each unique contig in the table is considered a
   zone. If zones are more precise than whole contigs, it MUST also emit either:

   - (i) a join key to a companion zone table, `zone_id`.
   - (ii) the zone's start and end as `zone_start` and `zone_end`, prefixed to
     avoid clashing with the run's coordinates, and optionally the zone's
     `strand` or other attributes.

2. **Columns.** Producers MUST emit `start` and `end` under these names (RFC
   0001 rule 1) and MAY add attribute columns of any type. A table with one
   track or in tidy layout SHOULD name its value column `value`. Consumers MUST
   look columns up by name.

3. **Runs.** Within one track and one zone, runs MUST NOT overlap. A producer
   that reads a source whose runs overlap MUST report an error (RFC 0001 rule
   11). Runs need not be maximal: two adjacent runs with the same value are
   allowed, and a producer SHOULD NOT merge or split runs given by a source.
   Runs are usually, but do not need to be, sorted by coordinate.

4. **Values.** The logical type **signal value** is a number, with the physical
   types `Float32`, `Float64`, `Int32` and `Int64`. Consumers MUST accept all
   four. A producer SHOULD keep the source's type. NaN is considered a value,
   and is distinct from no data.

5. **Gaps.** Any position in a given zone and track not covered by a run (a gap)
   is considered to have no data associated with it. A null emitted in a value
   column also means no data over a run's extent and is equivalent to an absent
   run. A producer MAY write a gap as a null run and MAY leave it out. Zero is a
   value, distinct from a gap: a producer that reads a source MUST NOT write a
   zero where the source has a gap, and MUST NOT leave out a run that the source
   gives a value of zero.

6. **Multiple tracks.** A table in run form MAY hold several tracks, using
   exactly one of two layouts:

   - (i) **wide** layout, with one value column per track. The value columns MAY
     be flat or grouped in a struct column.
   - (ii) **tidy** layout, with a single value column and a `track` column
     naming each row's track.

### Zone form

Each row corresponds to a zone and the tracks that cover it.

| Column               | Logical type    | Presence                           | Nullable           | Meaning                                                                     |
| -------------------- | --------------- | ---------------------------------- | ------------------ | --------------------------------------------------------------------------- |
| `chrom`              | string          | required                           | no                 | contig of the track's zone                                                  |
| *other zone columns* | -               | optional                           | no                 | other locus columns describing zone intervals or a join key to a zone table |
| `starts`, `ends`     | list of integer | sparse, absolute (rule 8)          | no                 | each cell's start and end, in reference coordinates                         |
| `block_starts`       | list of integer | dense explicit, or sparse relative | no                 | each cell's offset from the zone's start                                    |
| `block_sizes`        | list of integer | sparse relative                    | no                 | each cell's width                                                           |
| `bin_size`           | integer         | dense fixed width                  | no                 | the width of every cell but the last                                        |
| `reversed`           | boolean         | optional                           | no                 | true when the row's lists run in reverse genomic order (rule 8)             |
| *value columns* …    | list of numeric | one or more                        | no (elements: yes) | one element per cell                                                        |

07. **Zones.** Each row holds one zone, with one or more tracks defined on it.
    Zones are independent: the zones of different rows MAY overlap. A producer
    SHOULD emit sufficient information about each zone to decode its extent,
    given contig lengths (RFC 0001 rule 17). A producer MUST emit `chrom`, the
    contig of the row's zone. If zone extents are not indicated, each row's zone
    is its whole contig. If zones are more precise than whole contigs, it MUST
    also emit either:

    - (i) a join key to a companion zone table, `zone_id`.
    - (ii) the zone's start and end as `start` and `end`, and optionally the
      zone's `strand` or other zone attributes.

08. **Cells.** The list fields of a row, its cell coordinates and its value
    columns, have the same length *L*. Their elements MUST be in genomic order,
    or in reverse genomic order when the row's `reversed` column is true. A row
    with `reversed` true is the genomic row with every list reversed, cell
    coordinates included, so that element *i* of each list describes the same
    cell. Reversing its lists again gives the genomic row, which the rest of
    this rule decodes. Without a `reversed` column, every row is in genomic
    order. A row is **dense** when its cells cover the zone, and **sparse** when
    they may leave gaps. It gives its cells in exactly one of these ways:

    - *Dense, implicit*: includes none of the additional columns below. Cell *i*
      is interpreted as running from `start + floor(i·(end − start)/L)` to
      `start + floor((i+1)·(end − start)/L)`. When *L* equals `end − start`, the
      cells are single bases. When *L* exceeds the zone length, some cells are
      zero-width and hold the value at their start. A producer MAY use this form
      only when the cells are those slices.
    - *Dense, fixed width*: includes `bin_size`, an integer column. Cell *i* is
      interpreted as running from `start + i·bin_size` to
      `min(start + (i+1)·bin_size, end)`, so the last cell holds the remainder
      and *L* is `ceil((end − start) / bin_size)`.
    - *Dense, explicit*: `block_starts` alone, each cell's offset from the
      zone's `start`. `block_starts[0]` MUST be 0. Each cell runs to the next
      cell's start, and the last cell runs to the zone's `end`.
    - *Sparse, absolute*: `starts` and `ends`, each cell's coordinates on the
      reference. This is run form grouped by zone.
    - *Sparse, relative*: `block_starts` and `block_sizes`, each cell's offset
      from the zone's `start` and its width, as in BED12.

    In a sparse row, the cells MUST NOT overlap and MUST lie inside the zone. A
    position of the zone not covered by a cell is a gap.

    Every way except the absolute one gives cells relative to the zone's `start`
    and `end`. When a row names its zone only by a join key, its cells can be
    decoded after joining it to the zone table. The five ways convert into one
    another without loss, so a consumer may support only some of them and
    convert the others first.

09. **Values.** Element *i* of a values list is the track's value over cell *i*:
    the value of the run that covers the whole cell, or null when no run covers
    it. A producer SHOULD set `composeq:fill` on each list field to indicate how
    to fill nulls at tensor hand-off (RFC 0001 rule 12).

10. **Shape.** The list columns of a zone-form table take one of two forms:

    - The **fixed form**, `FixedSizeList<T>[L]`, in which every row has the
      same length *L*.
    - The **ragged form**, `List<T>` or `LargeList<T>`, in which rows may
      differ in length. For large zones and large *L*, `LargeList<T>` is the
      recommended type.

    A producer that emits a stream MUST fix the form, and *L* for the fixed
    form, before it emits the first row. It MUST NOT choose the form from the
    lengths of the rows, so a ragged column stays ragged even when every row
    it holds has the same length. In the fixed form, a producer MUST report an
    error for a row of any other length, and it MUST NOT clip or pad a zone to
    give it length *L*. An operation that produces zone form says what the
    choice of form may depend on, as RFC 0008 rule 10 does.

11. **Out of bounds.** A zone MAY extend past the ends of its contig. Elements
    for cells entirely or partly outside `[0, length)` are null, and the field
    metadata key `composeq:fill_oob`, which this RFC defines on the terms of RFC
    0001 rule 16, says what an out-of-bounds null stands for at tensor hand-off.
    A consumer tells the two apart from the zone's `start` and `end` and the
    contig length. A producer MAY refuse an out-of-bounds zone with an error; it
    MUST NOT shorten the zone silently.

12. **Gaps.** In a dense row, every gap MUST be included as a cell with a null
    value. In a sparse row, a gap MAY be included as a cell with a null value or
    left out, as in run form (rule 5).

13. **Multiple tracks.** A table in zone form MAY hold several tracks, using the
    **wide** layout, with one value column per track, as in rule 6.

14. **Tensor hand-off.** A `FixedSizeList<T>[L]` column with *N* rows can be
    handed to a tensor library without copying: its child values buffer is a
    contiguous `(N, L)` array of `T`. A consumer MUST take the child through the
    array's offset (`flatten()` in pyarrow), not the raw child, because a sliced
    array keeps the full child buffer. The consumer first writes the fills of
    rules 9 and 11 into the null slots, in place when it owns the buffer, and
    then drops the validity bitmap (RFC 0001 rule 12).

    In pyarrow, the bitmap is dropped by rebuilding the child over its own
    values buffer, and the result exports through DLPack without a copy:

    ```python
    pa.Array.from_buffers(child.type, len(child), [None, values],
                          offset=child.offset)
    ```

### Metadata

15. Producers SHOULD set `composeq:schema` to the Scope table's value. This RFC
    defines one metadata key, `composeq:fill_oob`, and uses `composeq:base` and
    `composeq:fill` as RFC 0001 defines them.

### Mapping from formats

A1. **bedGraph.** A line `chrom chromStart chromEnd dataValue`, or a
bedGraph-type item of a bigWig section, maps to one run without change: the
text is 0-based half-open, and an empty interval is kept. Lines that overlap
are an error (rule 3). The value is `Float32` unless the source says
otherwise.

A2. **wiggle.** Positions are 1-based. With the section's `span` (default 1), a
`variableStep` item at position *p* is the run `[p − 1, p − 1 + span)`, and
the *i*-th item (from 0) of a `fixedStep` section with `start = s` and
`step` is the run `[s − 1 + i·step, s − 1 + i·step + span)`. Each item is
one run; a producer MUST NOT merge a section into one run. A section with
`span > step` describes overlapping runs and is an error (rule 3). bigWig
stores the same section types and maps the same way.

A3. **bigWig zoom levels.** A zoom record
`(chromId, start, end, validCount, minVal, maxVal, sumData, sumSquares)`
maps to one run of value columns `bases_covered` as `Int64`, and `min`,
`max`, `sum` and `sum_squares`, each widened to `Float64`, with `nan_count`
null because the record does not count its NaN bases. A producer MUST pass
records through with their own extents and MUST NOT re-bin them; records
with `validCount = 0` are absent from the file and MUST NOT be invented. The
level a table came from and its reduction size are facts about the source
(RFC 0001 rule 16).

## Rationale and alternatives

**Runs as the canonical form.** Run form is what every reader emits and what
bigtools writes. It loses only the section type of fixedStep and variableStep
data, which bigtools and libBigWig already discard.

**No data as an absent row, not a zero row.** bigWig defines it that way, and
the distinction cannot be recovered once zeros are written. Densifying to 0, as
rtracklayer, pyrle and D4 do, moves a modeling choice into the reader. Rule 5
keeps the source's zeros and gaps as the source has them.

**One logical type for integer and float values.** A separate "count" type would
force a schema change when a pipeline normalizes depth to CPM. With one logical
type, the integer or float distinction stays in the physical type, where a
consumer that cares can read it. `Int16` is excluded because depth overflows it
in deep amplicon panels.

**Zone form is run form grouped by zone.** An earlier draft had four forms, an
interval form and a summary form, each flat and nested ("dense window" and
"dense summary"), and drew the line between a value and a statistic by cell
width. The line is content, not width, and it needs no form of its own: a
statistic column is a value column whose values summarize their cells. Seen as
run form grouped by zone, a zone-form row is nothing new. Grouping the runs
gives `starts` and `ends`, a sparse row that may leave gaps out as run form
does. A row whose cells cover the zone is dense and needs less: `block_starts`,
a `bin_size`, or nothing when the cells are *L* equal slices. That is why a
tensor loader sees a values list and nothing else, and why a disjoin within each
gene or a digest's fragments can be in zone form too. The cell width is part of
neither form: windows of different lengths rescaled to a common *L* (deepTools'
`scale-regions`) and windows binned at a width that divides them are the same
rows, and what the width was is a fact about the producer. The arithmetic for
equal slices is UCSC's, with floors, so that it round-trips to run form's
integer cells.

**Null, not NaN, for no data in zone form, filled by the consumer.** NaN and 0
both collide with real values: bigWig can store NaN, and 0 is the most common
measurement. Null keeps the meaning narrow, and the consumer writes the declared
fill into the null slots at hand-off (rule 14). The measurements behind this
rule, with pyarrow 26.0.1:

- An array with nulls fails DLPack export. With a fill under each null and the
  bitmap dropped, it exports without a copy.
- A fill written by a producer under its nulls does not survive. `filter` and
  `slice` keep it, but `take` and a Parquet round trip overwrite it with 0, and
  all of them keep the `composeq:fill` key. A consumer that trusted the key
  would read 0 as data.

So the fill is written at hand-off, which costs one pass over the null slots and
depends on nothing a producer or engine did. The key remains as the producer's
statement of what no data should become: 0 for a count, NaN for a signal.

**Out of bounds recovered from coordinates, not a mask.** A second validity
bitmap would need a non-standard layout, and a mask column would add a list per
row. The zone's coordinates and the contig length determine exactly which
elements are out of bounds, so a separate fill is enough, and a consumer that
needs a mask computes it from three integers.

**No statistics defined here.** Which statistics exist, how they are defined and
how they merge is an operation's concern, and RFC 0008 defines them for
rasterization and pyramids. One owner keeps two definitions from drifting apart.
A consumer reads a statistic column by its name, which the API chooses (RFC 0008
rule 10); whether that name should be standardized is an open question.

**Wide or tidy.** What decides between one value column per track and a `track`
column is whether the tracks share their cells. Zone-form windows always do, so
zone form is wide. Run-form tracks often do not, so run form allows both. A
table of statistics has two things to group by, tracks and statistics; the leaf
arrays are the same under either nesting of the struct, so both are allowed.

**Value columns are named, not inferred.** A signal table may carry attributes
beside its tracks, and a column's type does not say which it is. An operation is
therefore told which columns are value columns, as RFC 0008 is told its target
column.

**A `reversed` column for oriented rows.** A row read on the `-` strand lists
its cells from the zone's end to its start. For cells given by their own
coordinates, the order could be seen in the data, but for implicit cells, a
`bin_size` or dense `block_starts`, a reversed row looks exactly like a genomic
one. A boolean column puts that fact in the data, where RFC 0001 rule 16 wants
it.

**No tensor layout in the schema.** An earlier draft made a `[L, T]`
`fixed_shape_tensor` the canonical multi-track layout. The extension is an
annotation on a `FixedSizeList` that changes nothing in storage, and DuckDB
drops it. Rules about an annotation that may not survive the first engine are
not schema rules. A struct of tracks carries the track names in the data, which
the tensor cannot, and a loader stacks its fields with one copy.

**No bin table of its own.** A table of uniform bins is an RFC 0003 tiling, and
a value column beside it is run form whose rows happen to tile the genome.
Whether a signal table covers the genome is a fact a consumer can check, not a
form to declare.

**Doing nothing.** Readers would stay compatible on the run columns by accident,
every loader would keep its own fill policy, and zone form would be invented
once per project.

## Prior art

Checked against source code and specifications on 2026-11-17. The main
precedents, by form:

- **Run form.** oxbow and datafusion-bio-formats both emit
  `chrom, start, end, value` with `Float32` values. bigtools'
  `Value { start, end, value }` and libBigWig's `bwOverlappingIntervals_t` are
  the same shape in Rust and C. rtracklayer's `GRanges` with `score` and
  GenVarLoader's on-disk `starts, ends, values` are the same shape in R and in
  flat files.
- **No data.** bigWig's own semantics (no record). NaN: pyBigWig `values()`,
  pybigtools 0.3, HiGlass, bwtool `-fill=na`. Zero: pybbi `missing=0.0`,
  rtracklayer `RleList`/`NumericList`, pyrle, WiggleTools, D4, GenVarLoader and
  every ML loader via `nan_to_num`. NA: R `summary(defaultValue=NA)` and
  `mcolAsRleList`. Out of bounds as a separate state: pybbi `oob`, pybigtools
  `oob`, CREsted (NaN for absent chromosomes).
- **Zone form (windows).** Basenji/Enformer `(positions, targets)` float16;
  Janggu `(N, length, strand, condition)`; tangermeme and gReLU
  `(n, tracks, length)`; GenVarLoader `(regions, samples, tracks, length)`,
  densified from intervals at load time by painting onto zeros; pbzarr
  `(position, sample)` with a per-track fill value. pyarrow 26 adds DLPack
  export of `FixedShapeTensorArray`.
- **Summaries.** kent `bbiSummaryElement` (`validCount`, doubles), bigtools
  `Summary` (`bases_covered`, f64), pybbi `fetch_summaries` (`validCount`),
  oxbow zoom records (`bases_covered`, `Float64`), R `summary()` types. HiGlass
  hitile stores `sum` plus `nan_count`, a subset. IGV TDF precomputes each
  window function separately instead of storing a mergeable state.
- **Bin tables.** Cooler's `bins` with implicit row id and `chrom_offset` index;
  multivec's per-chrom `(n_bins, tracks)` arrays; pbzarr's concatenated
  `position` dimension. These are uniform tilings (RFC 0003, Terms) with a value
  column beside them.
- **Run-length.** S4Vectors `Rle`, pyrle, bionumpy's `RunLengthArray`, mosdepth
  per-base output, cooler's suggestion of RLE for `chrom`. None uses Arrow
  `RunEndEncoded`.

What this RFC does differently: null rather than NaN or 0 for no data, a
declared fill the consumer applies, out-of-bounds as a distinct fill, and
statistics left to RFC 0008.

## What would make this a mistake

- **Tensor consumers fill anyway.** If loaders always call `fill_null` with a
  value of their own, `composeq:fill` (rule 9) is advice nobody reads; NaN in
  the buffer with no validity bitmap would have been simpler.
- **Integer and float values in one logical type cause more casts than they
  save,** for example `UNION` failures between depth and normalized tracks that
  users expected to concatenate.
- **Out-of-bounds recovery from coordinates is too awkward** and consumers want
  a mask column after all.
- **bigWig zoom records turn out to be unaligned often enough** that zoom-level
  tables cannot serve as a tiled pyramid without recomputation, in which case
  rule A3 should have required bin alignment from the start.
- **Loaders need the tensor layout after all**, because stacking a per-track
  struct into `[L, T]` (one copy per batch) turns out to cost more than the
  forward pass tolerates; then the tensor annotation should have stayed
  normative, with its axis-order rules.
- **A fixedStep row form is wanted** by a consumer that needs the section
  structure (for example an exact bigWig rewrite), and run form loses it.

## Unresolved questions

1. **Integer values.** Is one logical type with four physical types right, or
   should integer counts be a separate logical type? Should `Int16` and the
   unsigned types be accepted?

2. **`span > step` in wiggle.** Error, or pass the overlapping rows through
   under rule 3?

3. **Out-of-band track facts.** What a producer exposes beside a multi-track
   stream (source, units, description), and in what shape (RFC 0001 rule 16).

4. **Statistic names.** RFC 0008 names its statistics but leaves column names to
   the API (its rule 10). Should a value column that holds an RFC 0008 statistic
   be named after it, so that a reader of a table of statistics knows what each
   column holds?

5. **Out of bounds depends on the contig length.** Rule 11 lets a consumer tell
   an out-of-bounds null from a no-data null only by comparing the window to the
   contig length, which the stream does not carry (RFC 0001 rule 17). A fact
   needed to read values belongs in the data. Options: carry the contig length,
   or the number of out-of-bounds elements at each end, as a column of zone
   form; or accept that the two kinds of null merge for a consumer without the
   length and say so. Deferred.

## Conformance

The suite provides inputs and expected Arrow IPC outputs. Fixtures:

- **bedGraph with gaps:** three rows with uncovered bases between them; output
  has exactly three rows and no zero rows. The same file with explicit zero rows
  (`-bga` style) keeps them, and the two outputs differ.
- **fixedStep:** a section with `start=1 step=10 span=5` and four values gives
  rows `[0,5) [10,15) [20,25) [30,35)`; a section with `span` equal to `step`
  and two equal adjacent values gives two rows, not one.
- **variableStep:** positions `1, 100` with `span=3` give `[0,3)` and
  `[99,102)`; `span > step` is reported as an error.
- **bigWig with all three section types** gives the same table as the bedGraph
  the file was built from, after casting `chrom` to `Utf8`.
- **Integer source:** a mosdepth per-base file read with the integer option
  gives `Int64` values and keeps its zero runs; read without it gives `Float32`
  values that are equal after casting.
- **NaN versus no data:** a bedGraph containing a `nan` value and a gap; the
  run-form output has a non-null NaN row; the zone-form output has a non-null
  NaN element and a null element; `composeq:fill` names the fill for the null.
- **Zone form from runs:** a window over the gap fixture; each element equals
  the covering row's value, a covered 0 is non-null, each uncovered base is
  null; after the consumer writes `composeq:fill` into the null slots and drops
  the bitmap, the array exports through DLPack.
- **Window at the contig end:** a window of length *L* starting *L*/2 before the
  contig end; the last *L*/2 elements are null, `composeq:fill_oob` names their
  fill, and `end` exceeds the contig length.
- **Statistics in zone form:** 10-base cells with columns `mean` and `mean0` (as
  RFC 0008 defines them) over a cell half covered at value 2: `mean` 2.0,
  `mean0` 1.0; an all-uncovered cell gives null under `mean` and 0 under
  `mean0`; the cells follow from `start`, `end` and *L* alone.
- **Cells recovered or carried:** a window `[0,25)` with *L* = 4 has cells
  `[0,6) [6,12) [12,18) [18,25)` from the row alone; the same window cut at
  width 10 carries `bin_size = 10`, or `block_starts = [0,10,20]`. A sparse row
  over `[100,200)` with runs `[110,120)` and `[150,160)` carries
  `starts = [110,150]` and `ends = [120,160]`, or `block_starts = [10,50]` and
  `block_sizes = [10,10]`, and the positions between them are gaps.
- **Implode and explode:** a run-form table over a zone table, grouped by its
  zone key in cell order, equals the zone-form table of the same query, and that
  table exploded equals the run-form one.
- **Reversed row:** a zone-form row with `reversed` true and every list reversed
  decodes to the same cells and values as the genomic row.
- **Zoom row mapping:** a bigWig zoom record maps to a run whose value columns
  are named by RFC 0008's statistics, `bases_covered` as `Int64` and the others
  widened to `Float64`; the merge identity itself is RFC 0008's to test.
- **Attributes beside tracks:** a run-form table with a string `name` column
  beside its value column is valid; `name` is an attribute, not a track.
- **Multi-track tidy:** two bedGraphs with different breakpoints combined with a
  dictionary `track` column, with no metadata beyond RFC 0001's keys.
- **Multi-track zone form:** the same two tracks as a struct of two `values`
  lists; the leaf buffers equal the single-track tables' buffers.
- **RFC 0001 checks** (labels, both coordinate conventions, non-nullable columns
  flagged nullable accepted, `composeq:fill` read correctly with the key
  removed) for every form.

## Future possibilities

- **Tensor annotations.** A multi-track zone-form column may be stored as one
  `FixedSizeList<T>[L·T]` annotated `arrow.fixed_shape_tensor` with
  `shape = [L, T]` and `dim_names = ["position", "track"]`, the storage that
  pyarrow 26 exports through DLPack without a copy. The survey found stores put
  tracks last (multivec, Basenji/Enformer, Janggu) and PyTorch loaders put
  tracks first (tangermeme, gReLU, GenVarLoader); the extension's `permutation`
  records either. It is an annotation, so nothing in this RFC changes when it is
  used; what would make it worth specifying is engine support for the annotation
  (DuckDB drops it today) and for `permutation`, and a way to carry the *T*
  track names, which `dim_names` cannot. The ragged shape would use
  `arrow.variable_shape_tensor`, which has no pyarrow wrapper yet (#40354).
- **A fixedStep row form** `(chrom, start, step, span, values)` for lossless
  bigWig rewrites.
- **Float16 payloads** as a derived representation for ML targets
  (Basenji/Enformer); DuckDB cannot import them, so they are not a schema type.
- **Stranded bigWig pairs** read as one table, with a `strand` column to group
  by (RFC 0008 rule 2) or as a pair of value columns, which RFC 0008 rule 12
  orients.
- **Run-end encoding.** Arrow's `RunEndEncoded` layout, Bioconductor's `Rle`
  with ends instead of lengths, would make a per-base table
  `(chrom, pos, value)` or a tiled interval table as compact as run form while
  keeping it indexable by position. It is a layout, not an extension type, so an
  engine without it cannot read the buffers at all. As of 2026-11 arrow-rs,
  pyarrow, DuckDB (import only) and nanoarrow have it, Polars rejects it,
  Parquet cannot store it (arrow-rs expands it, pyarrow has no mapping) and
  arrow-js lacks it. Nothing in this RFC changes when it is used, since an
  encoded column decodes to exactly the column it stands for; it becomes worth
  offering once the engines that member projects run on accept it.
- **Pyramids** as a table of statistic rows keyed by `bin_size`, modeled on
  `.mcool` and multivec resolutions, built by repeated application of RFC 0008's
  merge identity.
- **Pileup and coverage** as run form from alignments: RFC 0008 piles up the
  intervals once chosen, and which of a read's bases count is the caller's
  derivation, not yet ruled anywhere.
- **Signal written back** to bigWig through bigtools, which writes bedGraph
  sections and `Float32`, so integer values must be cast and precision noted.
