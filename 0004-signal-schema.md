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
It is a run-length representation of the single-nucleotide raster, i.e. there
are no overlaps between run intervals of a single track. A gap or missing
position is interpreted as having *no data*, which is distinct from an explicit
zero. Gap intervals may be included by using null values, or excluded from the
stream. Multiple tracks can be represented in a stream using an additional
identifier column. Independent signal tracks covering different zones can also
be represented in a stream by using a join column to a zone table.

**Zone form** (zone, `values`) is the form more suitable for array-oriented
applications. Each zone is divided into "cells", and a values list holds one
element per cell. In a dense row the cells cover the zone, and a gap is a cell
with a null value; a sparse row may leave gaps out. Commonly, cells represent
single nucleotides, bins of a fixed width, or a zone divided into a fixed number
of equal or nearly-equal sized bins, so the bin edges are implicit and can be
reconstructed. A `bin_size` column gives cells of a fixed width with a shorter
last cell, and `block_starts` gives any other cells of a dense row. A sparse row
may leave gaps out, as run form does, and gives its cells as `starts` and `ends`
or as `block_starts` and `block_sizes`.

A signal track's values may be measurements, statistics derived from a
collection of intervals, or a finer raster resampled onto a coarser grid (RFC
0008).

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174. This RFC follows CompoSeq RFC 0001.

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

Stranded tracks, which are simply pairs of tracks over the same zone interval
associated with opposite strands, can be distinguished using the `strand` column
in **tidy** form or by distinct value column names in **wide** form.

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
   extent, given contig lengths (0001 rule 17). A producer MUST emit `chrom`,
   since it is also a locus column for each run interval. If zone extents are
   not indicated, each unique contig in the table is considered a zone. If zones
   are more precise than whole contigs, it MUST also emit either:

   - (i) a join key to a companion zone table, `zone_id`.
   - (ii) the zone's start and end, (`zone_start`, `zone_end`) prefixed to avoid
     clashing with run coordinates, and optionally the zone's `strand` or other
     attributes.

2. **Columns.** Producers MUST emit `start` and `end` under these names (0001
   rule 1) and MAY add attribute columns of any type. A table with one track or
   in tidy layout SHOULD name its value column `value`. Consumers MUST look
   columns up by name.

3. **Runs.** Within one track and one zone, runs MUST NOT overlap. A producer
   that reads a source whose runs overlap MUST report an error (0001 rule 11).
   Runs need not be maximal: two adjacent runs with the same value are allowed,
   and a producer SHOULD NOT merge or split runs given by a source. Runs are
   usually, but do not need to be, sorted by coordinate.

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
    given contig lengths (0001 rule 17). A producer MUST emit `chrom`, the
    contig of the row's zone. If zone extents are not indicated, each row's zone
    is its whole contig. If zones are more precise than whole contigs, it MUST
    also emit either:

    - (i) a join key to a companion zone table, `zone_id`.
    - (ii) the zone's start and end, (`start`, `end`) and optionally the zone's
      `strand` or other zone attributes.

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
    to fill nulls at tensor hand-off (0001 rule 12).

10. **Shape.** A list column SHOULD be `FixedSizeList<T>[L]` when every row has
    the same *L*, and `List<T>` or `LargeList<T>` otherwise. A producer that
    answers zones of differing length MUST use `List<T>` or `LargeList<T>` or
    report an error; it MUST NOT clip or pad a zone to make lengths agree. For
    large zones and large *L*, `LargeList<T>` is the recommended type.

11. **Out of bounds.** A zone MAY extend past the ends of its contig. Elements
    for cells entirely or partly outside `[0, length)` are null, and the field
    metadata key `composeq:fill_oob`, which this RFC defines on the terms of
    0001 rule 16, says what an out-of-bounds null stands for at tensor hand-off.
    A consumer tells the two apart from the zone's `start` and `end` and the
    contig length. A producer MAY refuse an out-of-bounds zone with an error; it
    MUST NOT shorten the zone silently.

12. **Gaps.** In a dense row, every gap MUST be included as a cell with a null
    value. In a sparse row, a gap MAY be included as a cell with a null value or
    left out, as in run form (rule 5).

13. **Multiple tracks.** A table in zone form MAY hold several tracks, using the
    **wide** layout, with one value column per track, as in rule 6.

14. **Tensor handoff.** A `FixedSizeList<T>[L]` column with *N* rows can be
    handed to a tensor library without copying: its child values buffer is a
    contiguous `(N, L)` array of `T`. A consumer MUST take the child through the
    array's offset (`flatten()` in pyarrow), not the raw child, because a sliced
    array keeps the full child buffer. The consumer first writes the fills of
    rules 9 and 11 into the null slots, in place when it owns the buffer, and
    then drops the validity bitmap (RFC 0001 rule 12).

### Metadata

15. Producers SHOULD set `composeq:schema` to the Scope table's value. This RFC
    defines one metadata key, `composeq:fill_oob`, and uses `composeq:base` and
    `composeq:fill` as RFC 0001 defines them.

### Mapping from formats

16. **bedGraph.** A line `chrom chromStart chromEnd dataValue`, or a
    bedGraph-type item of a bigWig section, maps to one run without change: the
    text is 0-based half-open, and an empty interval is kept. Lines that overlap
    are an error (rule 3). The value is `Float32` unless the source says
    otherwise.

17. **wiggle.** Positions are 1-based. With the section's `span` (default 1), a
    `variableStep` item at position *p* is the run `[p − 1, p − 1 + span)`, and
    the *i*-th item (from 0) of a `fixedStep` section with `start = s` and
    `step` is the run `[s − 1 + i·step, s − 1 + i·step + span)`. Each item is
    one run; a producer MUST NOT merge a section into one run. A section with
    `span > step` describes overlapping runs and is an error (rule 3). bigWig
    stores the same section types and maps the same way.

18. **bigWig zoom levels.** A zoom record
    `(chromId, start, end, validCount, minVal, maxVal, sumData, sumSquares)`
    maps to one run of value columns `bases_covered` as `Int64`, and `min`,
    `max`, `sum` and `sum_squares`, each widened to `Float64`, with `nan_count`
    null because the record does not count its NaN bases. A producer MUST pass
    records through with their own extents and MUST NOT re-bin them; records
    with `validCount = 0` are absent from the file and MUST NOT be invented. The
    level a table came from and its reduction size are facts about the source
    (0001 rule 16).

## Motivation

Signal is the input to genome browsers, to coverage pipelines and to nearly
every sequence-to-function model. The surveyed projects agree on the interval
columns and disagree on everything after them:

- **Missing versus zero.** bigWig has no record for an uncovered base. pyBigWig,
  HiGlass and pybigtools turn that into NaN; pybbi, rtracklayer, pyrle, D4 and
  every machine-learning loader turn it into 0; only R's `summary()` and
  `mcolAsRleList` use a true NA. The same coverage file can be written with zero
  runs explicit (mosdepth, `bedtools genomecov -bga`) or implicit (`-bg`), and a
  reader cannot tell which. A mean computed over covered bases and a mean over
  all bases differ, and tools call both "mean".
- **Types.** oxbow emits `UInt32` coordinates for bigWig and `Int64` for text
  bedGraph, `Utf8` chrom for base records and a dictionary for zoom records, and
  flags every column nullable although none is ever null. polars-bio's pileup
  uses `contig`/`pos_start`/`pos_end`/`coverage` with `Int16` depth.
- **Dense arrays.** Every ML loader builds `(windows, length)` or
  `(windows, tracks, length)` arrays from intervals, each with its own fill
  policy, and none of that is visible in the data that reaches the model.
- **Summaries.** The UCSC zoom record is shared by kent, libBigWig, bigtools,
  pybbi and oxbow, but under three names for its count field, and nothing says
  how two records combine.

The result is that a query such as "mean signal in this window" gives different
answers on different engines, and that a table cannot say whether its zeros are
measurements.

## Rationale and alternatives

**Intervals as the canonical form.** It is what every reader emits (oxbow,
datafusion-bio-formats, pybbi `fetch_intervals`, pybigtools `records`,
rtracklayer `GRanges`) and what bigtools writes. It loses nothing for
bedGraph-type sections, and it loses only the section type for fixedStep and
varStep, which bigtools and libBigWig already discard. A fixedStep row form
`(chrom, start, step, span, values: List)` would preserve it, but nothing
surveyed produces or consumes such rows.

**No data as an absent row, not a zero row.** bigWig defines it that way, and a
reader cannot recover the distinction once zeros are written. The alternative,
densifying to 0 as rtracklayer, pyrle and D4 do, moves a modeling choice into
the reader. Requiring producers to keep explicit zero rows (rule 5) costs
nothing and follows 0001, Scope.

**One logical type for integer and float values.** The alternative, a separate
"count" logical type, would force a schema change when a pipeline normalizes
depth to CPM. Keeping one type with the integer/float distinction in the
physical type lets `UNION` work after a cast, while a consumer that cares can
still read the physical type. `Int16` (polars-bio) is excluded for now because
it overflows at 32,767× depth, which deep amplicon panels reach.

**The nested forms are the flat forms imploded.** An earlier draft let the dense
window form hold bins of any width, naming the column by its statistic when the
width exceeded one base; a later one kept it to base resolution and sent every
wider bin to the summary form. Both were drawing one line by a proxy, width,
when the line is content: an element is a *value* when it is the value over its
whole cell, as an interval row's is over its run, and a *statistic* when it
summarizes the cell, whatever the width. Seen as the flat table grouped by
window, a nested row is nothing new: the interval form imploded gives the dense
window form, the summary form imploded gives the dense summary form, and the
cells' coordinates implode with them into `starts` and `ends`, a sparse row that
may leave gaps out as run form does. A row whose cells cover the zone is dense
and needs less: `block_starts` alone, or nothing when the row recovers its
cells, one cell per base or *L* equal slices. That is why a tensor loader sees a
`values` list and nothing else, and why a disjoin within each gene or a digest's
fragments can be nested too. The slice width is part of neither form: windows of
different lengths rescaled to a common *L* (deepTools' `scale-regions`) and
windows binned at a width that divides them are the same rows, and what the
width was is a fact about the producer. The arithmetic for equal slices is
UCSC's, with floors, so that it round-trips to the flat table's integer cells.

**Null, not NaN, for no data in dense form, filled by the consumer.** Tensor
loaders use NaN or 0, but either collides with a real value: bigWig can store
NaN, and 0 is the most common measurement. Null keeps the meaning narrow; a
consumer writes the declared fill (0001 rule 12) into the null slots at
hand-off, in place when it owns the buffer, and drops the bitmap. This RFC holds
the measurements behind that rule, since the dense form is where it bites:

- Tested 2026-11-17 and 2026-11-19 with pyarrow 26.0.1. An array containing
  nulls fails DLPack export. An array whose values buffer holds a fill under
  each null exports without a copy once the bitmap is dropped
  (`Array.from_buffers(type, n, [None, values])`).
- But a fill a producer writes under its nulls does not survive: `filter` and
  `slice` keep it, `take` and a Parquet round trip overwrite it with 0, and
  every one of them keeps the `composeq:fill` key. A consumer that trusted the
  key and dropped the bitmap after a Parquet write would read 0 as data.
- So an earlier design, in which producers wrote the fill and promised zero-copy
  hand-off on fresh output, was true only until the first `take` or Parquet
  write. Writing the fill at hand-off costs one pass over the null slots, which
  every alternative also paid, and depends on nothing a producer or kernel did.
  The key survives as advice about what the producer meant by "no data", so that
  a count track fills with 0 and a signal track with NaN as intended.

**Out of bounds recovered from coordinates, not a mask.** pybbi and pybigtools
keep `missing` and `oob` as separate parameters. A second validity bitmap would
need a non-standard layout; a boolean mask column would double the metadata per
window. Because the window coordinates and the contig length determine which
elements are out of bounds exactly, a separate fill value in the buffer is
enough, and a consumer that needs a mask computes it from three integers per
row.

**No statistics defined here.** An earlier draft fixed the summary form's
columns as the five UCSC zoom fields, defined them, stated their merge identity,
and named the derived `mean`, `mean0`, `std` and `coverage`. All of that is true
and useful, and none of it is a property of the stream. A consumer reads a
statistic column correctly knowing only that its name names a statistic over the
row's extent; which statistics exist and how they relate is a kernel's concern,
and RFC 0008 already defines the same aggregate for rasterization and needs the
merge identity for pyramids. Keeping one owner avoids two definitions drifting
apart. What stays here is the one requirement the stream needs: a statistic's
name is the consumer's only handle, so it must say what was divided by what. The
cost is that two producers may name the same statistic differently where no RFC
defines it; the schema is not the place to standardize aggregation vocabularies,
and 0008 is.

**Column-major and track-major both allowed.** A summary has two things to group
by, tracks and statistics, where the dense form has one. This is the genotype
question of RFC 0005 again (samples and FORMAT fields), and the same answer
applies: the leaf arrays are identical under either nesting, so allowing both
costs nothing and lets a track's struct be the single-track summary
(track-major) or a statistic stack across tracks (column-major). What decides
between a struct and a `track` column is not the form but whether the tracks
share a segmentation: dense windows always do, summaries over common regions do,
and interval tracks rarely do. A disjoined multi-track bedGraph is the struct
layout of an interval table whose tracks happen to share rows, not a derived
representation.

**No tensor layout in the schema.** An earlier draft made a `[L, T]`
`fixed_shape_tensor` the canonical multi-track dense layout, with rules on axis
order and `permutation`. The extension is an annotation on a `FixedSizeList`:
nothing in the storage changes with it, every engine reads the numbers without
it, and the survey found DuckDB drops it and `permutation` is the least
exercised path in the rest. Rules about an annotation that may not survive the
first engine boundary are not schema rules. The per-track struct carries the
track names in the data, which the tensor could not, and a loader that wants a
tensor stacks the struct's fields (one copy) or reads the annotation when
present (see Future possibilities).

**No bin table of its own.** An earlier draft had a fourth schema, a table of
uniform bins, and a rule making a value column beside it a "bin-aligned" track.
Both were restatements: the bins are an interval table under a tiling
constraint, now RFC 0003's Tilings, and a value column beside them is the run
form (rule 1) whose rows happen to tile the genome. Whether a signal table is
dense over the genome is a fact a consumer can check, not a form to declare.
Truncating the last tile rather than dropping (clodius) or padding (multivec) it
is argued in RFC 0003.

**Doing nothing.** oxbow and datafusion-bio-formats would stay compatible on the
interval columns by accident, and every ML loader would keep its own fill
policy. The summary and dense forms would be invented once per project.

## Prior art

Checked against source code and specifications on 2026-11-17. The main
precedents, by form:

- **Interval form.** oxbow and datafusion-bio-formats both emit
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
- **Dense windows.** Basenji/Enformer `(positions, targets)` float16; Janggu
  `(N, length, strand, condition)`; tangermeme and gReLU `(n, tracks, length)`;
  GenVarLoader `(regions, samples, tracks, length)`, densified from intervals at
  load time by painting onto zeros; pbzarr `(position, sample)` with a per-track
  fill value. pyarrow 26 adds DLPack export of `FixedShapeTensorArray`.
- **Summaries.** kent `bbiSummaryElement` (`validCount`, doubles), bigtools
  `Summary` (`bases_covered`, f64), pybbi `fetch_summaries` (`validCount`),
  oxbow zoom records (`bases_covered`, `Float64`), R `summary()` types. HiGlass
  hitile stores `sum` plus `nan_count`, a subset. IGV TDF precomputes each
  window function separately instead of storing a mergeable state.
- **Bin tables.** Cooler's `bins` with implicit row id and `chrom_offset` index;
  multivec's per-chrom `(n_bins, tracks)` arrays; pbzarr's concatenated
  `position` dimension. These are uniform tilings (RFC 0003, Tilings) with a
  value column beside them.
- **Run-length.** S4Vectors `Rle`, pyrle, bionumpy's `RunLengthArray`, mosdepth
  per-base output, cooler's suggestion of RLE for `chrom`. None uses Arrow
  `RunEndEncoded`.

What this RFC does differently: null rather than NaN or 0 for no data, a
declared fill the consumer applies, out-of-bounds as a distinct fill, a required
name for the two means and the merge identity named here but defined in RFC
0008\.

## Migration

- **oxbow:**

  - bigWig base records: emit `Int64` for `start`/`end` instead of `UInt32`
    (recommended by RFC 0001 rule 6); emit `chrom` as a dictionary over the
    chromosome tree, as the zoom scanner already does; flag `chrom`, `start`,
    `end`, `value` non-nullable; set `composeq:schema` and expose the chromosome
    tree out of band.
  - Zoom records: `bases_covered` already matches; change it from `UInt64` to
    `Int64`; flag all columns except `min`/`max` non-nullable; expose the
    reduction level out of band rather than in metadata; make `start`/`end`
    `Int64`.
  - Text bedGraph through the BED reader already uses `Int64` and `Float32`; add
    the `composeq:base` labels and keep `Float32` (rule 4).
  - Remove or align the legacy `Field::Value` → `Float64` mapping.
  - `coords="11"` output stays available as the labeled alternative (0001 rule
    4).

  These are breaking changes and need a matching version bump.

- **datafusion-bio-formats / polars-bio:**

  - bigWig: `UInt32` coordinates and `Utf8` chrom are accepted (0001 rules 6–7)
    but `Int64` and a dictionary are recommended; add metadata and non-nullable
    flags; add a zoom-level table provider producing the summary form.
  - `depth()` pileup: rename `contig`/`pos_start`/`pos_end`/`coverage` to
    `chrom`/`start`/`end`/`value`, and widen `Int16` to `Int32` or `Int64`.

- **pybbi, pybigtools:** not Arrow producers; unaffected, except that any Arrow
  export they add should use RFC 0008's names for summary statistics.

- **Existing Parquet files** written by either Arrow producer are interval form
  already, up to physical types that 0001 rules 6–7 treat as equivalent. They
  lack the metadata keys and cannot be labeled after the fact.

## Conformance

The suite provides inputs and expected Arrow IPC outputs. Fixtures:

- **bedGraph with gaps:** three rows with uncovered bases between them; output
  has exactly three rows and no zero rows. The same file with explicit zero rows
  (`-bga` style) keeps them, and the two outputs differ.
- **fixedStep:** a section with `start=1 step=10 span=5` and four values gives
  rows `[0,5) [10,15) [20,25) [30,35)`; a section with `span` equal to `step`
  and two equal adjacent values gives two rows, not one.
- **variableStep:** positions `1, 100` with `span=3` give `[0,3)` and
  `[99,102)`; `span > step` is reported as an error (TBD).
- **bigWig with all three section types** gives the same table as the bedGraph
  the file was built from, after casting `chrom` to `Utf8`.
- **Integer source:** a mosdepth per-base file read with the integer option
  gives `Int64` values and keeps its zero runs; read without it gives `Float32`
  values that are equal after casting.
- **NaN versus no data:** a bedGraph containing a `nan` value and a gap; the
  interval output has a non-null NaN row; the dense output has a non-null NaN
  element and a null element; `composeq:fill` names the fill for the null.
- **Dense window from intervals:** a window over the gap fixture; each element
  equals the covering row's value, a covered 0 is non-null, each uncovered base
  is null; after the consumer writes `composeq:fill` into the null slots and
  drops the bitmap, the array exports through DLPack.
- **Window at the contig end:** a window of length *L* starting *L*/2 before the
  contig end; the last *L*/2 elements are null, `composeq:fill_oob` names their
  fill, and `end` exceeds the contig length.
- **Dense summary form:** 10-base slices with columns `mean` and `mean0` (as RFC
  0008 defines them) over a slice half covered at value 2: `mean` 2.0, `mean0`
  1.0; an all-uncovered slice gives null under `mean` and 0 under `mean0`; the
  slice extent follows from `start`, `end` and *L* alone.
- **Cells recovered or carried:** a window `[0,25)` with *L* = 4 has cells
  `[0,6) [6,12) [12,18) [18,25)` from the row alone; the same window cut at
  width 10 carries `bin_size = 10`, or `block_starts = [0,10,20]`. A sparse row
  over `[100,200)` with runs `[110,120)` and `[150,160)` carries
  `starts = [110,150]` and `ends = [120,160]`, or `block_starts = [10,50]` and
  `block_sizes = [10,10]`, and the positions between them are gaps.
- **Implode and explode:** a flat summary table over a zone table, grouped by
  `zone_id` in cell order, equals the dense summary table of the same query, and
  that table exploded equals the flat one.
- **Zoom row mapping:** a bigWig zoom record maps to a row named by RFC 0008's
  UCSC summary, sums widened to `Float64`; the merge identity itself is RFC
  0008's to test.
- **Multi-track long:** two bedGraphs with different breakpoints combined with a
  dictionary `track` column, with no metadata beyond RFC 0001's keys.
- **Multi-track dense:** the same two tracks as a struct of two `values` lists;
  the leaf buffers equal the single-track tables' buffers.
- **RFC 0001 checks** (labels, both coordinate conventions, non-nullable columns
  flagged nullable accepted, `composeq:fill` read correctly with the key
  removed) for every form.

## What would make this a mistake

- **Tensor consumers fill anyway.** If loaders always call `fill_null` with a
  value of their own, `composeq:fill` (rule 9) is advice nobody reads; NaN in
  the buffer with no validity bitmap would have been simpler.
- **Integer and float values in one logical type cause more casts than they
  save,** for example `UNION` failures between depth and normalized tracks that
  users expected to concatenate.
- **Out-of-bounds recovery from coordinates is too awkward** and consumers want
  a mask column after all.
- **bigWig zoom records turn out to be unaligned often enough** that the summary
  form cannot serve as a tiled pyramid without recomputation, in which case the
  summary form should have required bin alignment from the start.
- **Loaders need the tensor layout after all**, because stacking a per-track
  struct into `[L, T]` (one copy per batch) turns out to cost more than the
  forward pass tolerates; then the tensor annotation should have stayed
  normative, with its axis-order rules.
- **A fixedStep row form is wanted** by a consumer that needs the section
  structure (for example an exact bigWig rewrite), and intervals lose it.

## Unresolved questions

1. **Integer values.** Is one logical type with four physical types right, or
   should integer counts be a separate logical type? Should `Int16` and the
   unsigned types be accepted?

2. **`span > step` in wiggle.** Error, or pass the overlapping rows through
   under rule 5?

3. **Overlapping rows.** Should the interval form require disjoint rows (as
   bigWig does) and reject text bedGraph with overlaps, instead of this draft's
   choice that disjointness is not guaranteed and consumers disjoin when they
   need to (rule 5)?

4. **Out-of-band track facts.** What a producer exposes beside a multi-track
   stream (source, units, description), and in what shape (0001 rule 16).

5. **Statistic names.** Rule 13 requires an unambiguous name and defers
   definitions to RFC 0008. Should this RFC list the names RFC 0008 defines, so
   a reader of a summary table has them without the cross-reference?

6. **Out of bounds depends on the contig length.** Rule 11 lets a consumer tell
   an out-of-bounds null from a no-data null only by comparing the window to the
   contig length, which the stream does not carry (0001 rule 16 keeps source
   facts out of band). A fact needed to read values belongs in the data.
   Options: carry the contig length, or the number of out-of-bounds elements at
   each end, as a column of the dense forms; or accept that the two kinds of
   null merge for a consumer without the length and say so. Deferred.

## Future possibilities

- **Tensor annotations.** A multi-track dense or dense summary column may be
  stored as one `FixedSizeList<T>[L·T]` annotated `arrow.fixed_shape_tensor`
  with `shape = [L, T]` and `dim_names = ["position", "track"]`, the storage
  that pyarrow 26 exports through DLPack without a copy. The survey found stores
  put tracks last (multivec, Basenji/Enformer, Janggu) and PyTorch loaders put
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
- **Strand-aware signal** (a `strand` column per 0001 rule 8 for stranded bigWig
  pairs), and orienting zone-form windows as RFC 0008 rule 12 does.
- **Run-end encoding.** Arrow's `RunEndEncoded` layout, Bioconductor's `Rle`
  with ends instead of lengths, would make a per-base table
  `(chrom, pos, value)` or a tiled interval table as compact as the interval
  form while keeping it indexable by position. It is a layout, not an extension
  type, so an engine without it cannot read the buffers at all. As of 2026-11
  arrow-rs, pyarrow, DuckDB (import only) and nanoarrow have it, Polars rejects
  it, Parquet cannot store it (arrow-rs expands it, pyarrow has no mapping) and
  arrow-js lacks it. Nothing in this RFC changes when it is used, since an
  encoded column decodes to exactly the dense column it stands for; it becomes
  worth offering once the engines that member projects run on accept it.
- **Pyramids** as a table of summary rows keyed by `bin_size`, modeled on
  `.mcool` and multivec resolutions, built by repeated application of RFC 0008's
  merge identity.
- **Pileup and coverage** as the interval form from alignments: RFC 0008 piles
  up the intervals once chosen, and which of a read's bases count is the
  caller's derivation, not yet ruled anywhere.
- **Signal written back** to bigWig through bigtools, which writes bedGraph
  sections and `Float32`, so integer values must be cast and precision noted.
