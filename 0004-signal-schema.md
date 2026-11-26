---
rfc: 4
authors: [Nezar Abdennur]
status: Draft
type: Schema
created: 2026-11-18
discussion: null
supersedes: null
---

# RFC 0004: Arrow schemas for genomic signal (bigWig/bedGraph-like tracks)

## Summary

Define four Arrow schemas for quantitative signal along a reference sequence,
and the relations between them. **Interval form** (`chrom, start, end, value`,
bedGraph semantics) is the canonical interchange form: it is what bigWig,
bedGraph and wiggle files decode to, and what every source reader emits. An
absent position means *no data*, which is distinct from an explicit zero.
**Summary form** holds statistics over intervals, one column per statistic
named by it; the two are a value and a statistic per cell of one flat
raster. The **dense window form** and **dense summary form** are the same
two tables imploded, one row per window with its cells' values or
statistics as lists, fixed-length or ragged, with null for no data and a
declared fill that a consumer writes in at tensor hand-off; the cells'
coordinates ride along as lists, or are dropped when the row recovers
them (one per base, or equal slices), which is what a tensor loader sees. It defines no
statistics of its own: the UCSC zoom-level aggregate, the two means and the
merge identity that makes a summary an aggregate state are RFC 0008's, and a
summary table names what RFC 0008 defines. All the complexity of
summarization lives outside the dense form, which has none. The contract is
the Arrow stream; storage is out of scope.

## Motivation

Signal is the input to genome browsers, to coverage pipelines and to nearly every
sequence-to-function model. The surveyed projects agree on the interval columns
and disagree on everything after them:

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

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174. This RFC follows RFC 0001; its rules are cited by number
as "0001 rule *n*".

### Scope

This RFC specifies four schemas, **Signal 0.1**, in two pairs:

| Schema | `composeq:schema` | Layout | One row per |
| --- | --- | --- | --- |
| Interval form | `signal/0.1` | flat | run of constant value |
| Dense window form | `signal-dense/0.1` | nested | genomic window, a list of its cells' values |
| Summary form | `signal-summary/0.1` | flat | summarized interval, one statistic per column |
| Dense summary form | `signal-summary-dense/0.1` | nested | genomic window, a list per statistic |

Each pair is a **flat** layout, one row per cell, and a **nested** layout,
one row per window (a *zone*, RFC 0008 rule 5) whose cells are imploded
into lists; the second pair is the first with a statistic in place of a
value. The two layouts are the same data: a nested table is the flat one
grouped by window, and by strand when there is one, in cell order, with the
cells' `start` and `end` imploded into `starts` and `ends` or omitted when
the row recovers them (rules 9 and 16), and an engine converts either way
with a group-by and an explode. The interval form is canonical: a producer that reads bigWig, bedGraph or wiggle
MUST be able to emit it, and the other forms are defined by their relation
to it. The dense and summary forms are outputs of kernels (rasterization and
slicing, RFCs 0008 and 0009) as well as of readers (bigWig zoom levels).
Those kernels, and how summaries are computed from intervals, are out of scope
except where this RFC states an identity that a conformance test checks.

Coordinates follow 0001 rules 3–4: 0-based half-open, with `composeq:base` on
1-based output only. Position types follow 0001 rule 6, `chrom` follows rule 7,
metadata follows rule 16.

### Interval form

| Column  | Logical type | Nullable | Meaning |
| ------- | ------------ | -------- | ------- |
| `chrom` | string       | no       | reference sequence (0001 rule 7) |
| `start` | integer      | no       | first base, 0-based |
| `end`   | integer      | no       | one past the last base |
| `value` | signal value | no       | the value over `[start, end)` |

1. **Columns.** Producers MUST emit these names, SHOULD emit them in this
   order, and MAY add columns. Consumers MUST look columns up by name.

2. **Value type.** The logical type **signal value** is a number, with the
   equivalent physical types `Float32`, `Float64`, `Int32` and `Int64`.
   Consumers MUST accept all four. A producer keeps the source's type (0001
   rule 9): `Float32` for bigWig and for text bedGraph, whose numbers do not
   say otherwise; an integer type for a source whose values are counts
   (mosdepth, D4, a pileup kernel).

3. **No data.** A base that no row covers has *no data*. That is bigWig's own
   semantics ("positions not specified do not have data"). Producers MUST NOT
   emit rows for uncovered bases, and in particular MUST NOT invent rows with
   value 0 to fill gaps. A row with value 0 that the source contains (mosdepth,
   `genomecov -bga`) is a measurement and MUST be kept (0001, Scope).

4. **NaN.** A row whose value is NaN in the source is emitted with a NaN value.
   It is data, and it is distinct from no data. `value` MUST NOT be null: a row
   with no value would mean no data, which the absent row already says.

5. **Pass-through.** Producers MUST NOT merge adjacent rows of equal value,
   split rows, or reorder them: rows come out as the source has
   them. Whether rows are sorted, and whether they are disjoint, are facts
   about the source (0001 rule 16). bigWig guarantees both and text bedGraph
   guarantees neither, so a consumer MUST NOT assume that `value` is a
   function of position; one that needs sorted or disjoint runs sorts or
   disjoins them itself.

6. **Mapping from bigWig and bedGraph.** A bedGraph-type section item or a
   bedGraph line `chrom chromStart chromEnd dataValue` maps to one row without
   change: the text is 0-based half-open. Empty intervals (`start == end`) are
   kept.

7. **Mapping from wiggle.** Wiggle positions are 1-based. With the section's
   `span` (default 1):
   - a `variableStep` item at position *p* maps to `start = p − 1`,
     `end = p − 1 + span`;
   - the *i*-th item (from 0) of a `fixedStep` section with `start = s` and
     `step` maps to `start = s − 1 + i·step`, `end = start + span`.

   Each item is one row of width `span`; fixedStep is not merged into one row
   per section. A section with `span > step` produces overlapping rows; a
   producer SHOULD report an error for it (TBD, see Unresolved questions).
   bigWig stores the same three section types, and a bigWig producer applies
   the same mapping to varStep and fixedStep sections. The section type is not
   recorded.

8. **Physical types.** `start` and `end` SHOULD be `Int64` (0001 rule 6). A
   producer MAY emit `chrom` as a dictionary, in an order the caller chooses
   (0001 rule 7). Producers SHOULD flag all four columns non-nullable.
   Consumers MUST NOT reject a stream only because a column is flagged nullable.

### Dense window form

| Column   | Logical type | Nullable | Meaning |
| -------- | ------------ | -------- | ------- |
| `zone_id` | integer     | no       | optional: the window's row index in the caller's zone table (rule 12) |
| `chrom`  | string       | no       | reference sequence |
| `start`  | integer      | no       | first base of the window |
| `end`    | integer      | no       | one past the last base |
| `starts`, `ends` | list of integer | no | optional: the cells, when they are not the bases (rule 9) |
| `values` | list of signal value, one per cell | no (elements: yes) | the value over each cell of the window |

9. **Shape.** `values` holds one element per cell of the window, in genomic
    order (RFC 0009 reverses a `-` window and says so in its echoed
    `strand`). The cells are the bases, exactly `end − start` elements,
    unless the row carries `starts` and `ends`: lists of the same length as
    `values` holding the cells' coordinates in order, non-overlapping and
    inside `[start, end)`, which a producer MUST emit when the cells are not
    the bases and MAY omit when they are. `T` is one of the physical types
    in rule 2. `values` has one of two shapes:
    - **Fixed:** `FixedSizeList<T>[L]`, when every row has the same length
      *L*.
    - **Ragged:** `LargeList<T>`, when rows differ in length.

    The two shapes are the same data: a fixed column is a ragged column whose
    lengths happen to agree, and a consumer MAY convert either way when the
    lengths allow. A producer that answers windows of differing length MUST
    use the ragged shape or report an error; it MUST NOT clip or pad windows
    to make them agree (rule 11 pads only outside the contig). The fixed
    shape is the one meant for tensor hand-off (RFC 0009); the ragged shape
    hands off as one flat values buffer plus offsets. An element is a value,
    constant over its cell as an interval row's value is over its run; a
    window whose elements summarize their cells is the dense summary form
    (rule 16).

10. **Elements.** Element *i* is the value over cell *i*: at base
    resolution, the value at base `start + i`, the value of the interval row
    that covers the base, or null if no row covers it; over a wider cell,
    the value of the one interval row that covers the whole cell (RFC 0008's
    `value` statistic), null when none does, and never a summary of several.
    - A null element means no data, and nothing else (0001 rule 10). A zero
      element means a value of 0. A NaN element means a value of NaN.
    - `values` is a column meant for tensor hand-off, so 0001 rule 12 applies:
      a producer SHOULD set `composeq:fill` on the `values` field to say what
      a null stands for, and a consumer fills the nulls itself before hand-off.

11. **Out of bounds.** A window MAY extend past the end of the contig (or
    before position 0, for a window centered near the start). Elements outside
    `[0, length)` are a third state: they are null, and the field metadata
    key `composeq:fill_oob` says what such a null stands for at tensor
    hand-off, as `composeq:fill` does for no data (0001 rule 12). This RFC
    defines `composeq:fill_oob`, on the terms of 0001 rule 16 (its absence
    leaves the data readable), and like `composeq:fill` it is advice
    the consumer applies when it writes the fills. A consumer tells the two
    kinds of null apart from the window's `start` and `end` and the contig
    length, which the stream does not carry (see Unresolved questions). The two fills MAY be equal. A producer MAY instead refuse out-of-bounds
    windows with an error; it MUST NOT clip the window silently, because the
    length would then disagree with `end − start`.

12. **Window identity.** `(chrom, start, end)` is the window as requested or
    tiled, not clipped. Windows may repeat, so the locus is not a key; a
    `zone_id` column, when present, is the window's 0-based row index in the
    caller's zone table (RFC 0008 rule 9), the key by which a consumer
    joins the zone's other columns back and the one column that tells two
    equal windows apart. How else a producer that answers a list of query
    regions identifies each output row (RFC 0009 echoes the query columns in
    query order) is RFC 0009's to define, not this schema's.

### Summary form

| Column     | Logical type | Nullable | Meaning |
| ---------- | ------------ | -------- | ------- |
| `zone_id`  | integer      | no       | optional: the row index of the summarized interval in the caller's zone table (rule 12) |
| `chrom`    | string       | no       | reference sequence |
| `start`    | integer      | no       | first base summarized |
| `end`      | integer      | no       | one past the last |
| *statistic* … | signal value, or list of signal value | yes | one column per statistic, named by it |

13. **Statistic columns.** A summary table has the locus columns and one or
    more **statistic columns**. A statistic column's name names the statistic
    it holds, and that name is the only thing a consumer has: it MUST be
    unambiguous about what was computed, over what, and divided by what.
    `mean` alone would be ambiguous, because a mean over covered bases and a
    mean over all bases of the extent are different numbers with different
    uses; RFC 0008 gives the two their names, `mean` and `mean0`.
    This RFC defines no statistics. Which statistics exist, how they are
    defined, which are sufficient for others and which combine across
    extents are the kernel's concern: RFC 0008 defines the UCSC summary
    (`bases_covered, min, max, sum, sum_squares, nan_count`) and the merge
    identity that makes a summary an aggregate state, and it names the
    common derived statistics, `mean` and `mean0` among them. A producer
    that emits a statistic RFC 0008 defines or names MUST use its name and
    definition. A producer MAY emit a statistic no RFC defines, under a name
    that does not collide with one that is, and SHOULD document it out of
    band (0001 rule 16).

14. **Rows.** Each statistic column holds one scalar per row, the
    statistic over `[start, end)`. A statistic that is undefined for the row
    (no base in the extent has data, for a statistic that divides by covered
    bases) is null (0001 rule 10); a statistic that is defined on no data (a
    count, a sum) holds its value for no data, which is 0. Which case a
    statistic is in follows from its definition, not from this RFC.

15. **Mapping from bigWig zoom levels.** A zoom record `(chromId, start, end,
    validCount, minVal, maxVal, sumData, sumSquares)` maps to one row of the
    summary form whose statistic columns are the UCSC summary as RFC 0008
    defines it: `bases_covered = validCount`, `min`, `max`, `sum`,
    `sum_squares`, the sums widened to `Float64` as RFC 0008 defines them,
    because the file stores them as 32-bit floats and the widening is part
    of the statistic, not of the source value, and `nan_count` null, because
    a zoom record does not say how many of its bases were NaN. Rows are
    passed through unchanged (0001, Scope), including their extents: a zoom
    record starts at the data it summarizes, not on a multiple of the
    reduction size, so a level's records nest within the file's own pyramid
    but align to no other grid, and a producer MUST NOT re-bin them. Rows
    with `validCount = 0` are absent from the file; a producer MUST NOT
    invent them. Which zoom level a table came from, and that level's reduction size
    in bases, are facts about the source (0001 rule 16): a producer SHOULD
    expose them out of band. A consumer reads the rows correctly without
    knowing the level, since each row carries its own extent.

### Dense summary form

| Column     | Logical type | Nullable | Meaning |
| ---------- | ------------ | -------- | ------- |
| `zone_id`  | integer      | no       | optional: the window's row index in the caller's zone table (rule 12) |
| `chrom`    | string       | no       | reference sequence |
| `start`    | integer      | no       | first base of the window |
| `end`      | integer      | no       | one past the last base |
| `starts`, `ends` | list of integer | no | optional: the cells, when they are not equal slices (rule 16) |
| *statistic* … | list of signal value | no (elements: yes) | one element per cell of the window, one column per statistic |

16. **Slices.** The dense summary form is to the summary form what the dense
    window form is to the interval form: one row per window, each statistic
    column holding a list under rules 9–11, every list of a row having the
    same length *L*, element *i* holding the statistic (rule 13) over cell
    *i*, null where the statistic is undefined on no data (rule 14). Without
    `starts` and `ends`, the cells are *L* consecutive slices of
    `[start, end)` of nearly equal width: cell *i* runs from
    `start + floor(i·(end − start)/L)` to
    `start + floor((i+1)·(end − start)/L)`, UCSC's arithmetic (RFC 0008
    rule 5, `bins = n`), so that no edge is fractional and widths differ by
    at most one base; a producer MAY omit the lists only then. *L* MAY
    exceed the window's length, in which case some cells are zero-width and
    hold the statistic of the base at their start (RFC 0008 rule 5), a zoom
    past the raster's resolution. *L* is the
    producer's choice per row, so fixed-width binning whose width divides
    the window and rescaling windows to a common *L* (deepTools'
    `scale-regions`) are the same form, and what the width was is a fact
    about the producer (0001 rule 16). Cells the row cannot recover, a width
    with a remainder, a disjoin, explicit edges, are carried in `starts` and
    `ends`. The name `values` is reserved for the dense window form; this
    form MUST NOT use it.

### Multi-track

17. **Two layouts.** A table of any form holds several tracks in one of two
    layouts, chosen by whether the tracks share a segmentation:
    - **Long:** a column `track` (logical type string, non-null, SHOULD be
      `Dictionary`) first, and the rows of every track after it; the rules of
      the form apply per track. Tracks need not have the same rows. This is
      the layout for the interval form in general, since two tracks rarely
      share breakpoints.
    - **Struct:** every track shares the row's locus, and the tracks are
      fields of struct columns, named by track. Either nesting is allowed:
      **track-major**, one struct per track whose fields are that track's
      value or statistic columns, so that a track's struct is the
      single-track table without its locus columns; or **column-major**, one
      struct per value or statistic column whose fields are the tracks. The
      two hold the same leaf arrays and convert without copying; for the
      dense window form, whose only data column is `values`, they differ only in
      whether `values` or the track name is the outer struct. This
      is the natural layout for the dense forms, whose rows are windows, and
      for a summary of several tracks over the same regions.

    A producer MUST use the long layout when the tracks do not share a
    segmentation, and MAY use either when they do; a long table whose tracks
    share rows and a struct table are the same data. Each leaf list column
    carries its own `composeq:fill`.

18. **Track identity.** A track's name lives in the `track` column or the
    struct field names and nowhere else (0001 rule 16); there is no metadata
    key listing the tracks. Facts about a track beyond its name (its source
    file, units, a description) are out of band (0001 rule 16): a producer
    SHOULD expose them through a side channel keyed by track name, in a shape
    not specified here (TBD).

### Metadata

19. Producers SHOULD set `composeq:schema` (0001 rule 16) to the value in the
    Scope table; the four names distinguish the forms, and there is no
    separate key for the form. The only metadata key this RFC defines is
    `composeq:fill_oob` (rule 11), defined here on the terms of 0001 rule 16. `composeq:base` and `composeq:fill` are used as RFC 0001 defines them. Everything else a consumer needs is in the data
    (0001 rule 16): the cells in `starts` and `ends`, or in `start`, `end`
    and *L* (rules 9 and 16), the window's key in `zone_id` (rule 12),
    the statistic in the column name or struct (rule 13), track names in the
    `track` column or struct field names (rule 18). Track descriptions,
    zoom-level provenance and whether a source's runs are disjoint are out of
    band (0001 rule 16; rules 5, 15, 18). This RFC defines no other
    `composeq:` key.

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
the reader. Requiring producers to keep explicit zero rows (rule 3) costs
nothing and follows 0001, Scope.

**One logical type for integer and float values.** The alternative, a separate
"count" logical type, would force a schema change when a pipeline normalizes
depth to CPM. Keeping one type with the integer/float distinction in the
physical type lets `UNION` work after a cast, while a consumer that cares can
still read the physical type. `Int16` (polars-bio) is excluded for now because
it overflows at 32,767× depth, which deep amplicon panels reach.

**The nested forms are the flat forms imploded.** An earlier draft let the
dense window form hold bins of any width, naming the column by its statistic
when the width exceeded one base; a later one kept it to base resolution and
sent every wider bin to the summary form. Both were drawing one line by a
proxy, width, when the line is content: an element is a *value* when it is
the value over its whole cell, as an interval row's is over its run, and a
*statistic* when it summarizes the cell, whatever the width. Seen as the
flat table grouped by window, a nested row is nothing new: the interval form
imploded gives the dense window form, the summary form imploded gives the
dense summary form, and the cells' coordinates implode with them into
`starts` and `ends`. Those lists are dropped when the row recovers them,
one cell per base or *L* equal slices, which is why a tensor loader sees a
`values` list and nothing else, and carried otherwise, which is why a
disjoin within each gene or a digest's fragments can be nested too. The
slice width is part of neither form: windows of different lengths rescaled
to a common *L* (deepTools' `scale-regions`) and windows binned at a width
that divides them are the same rows, and what the width was is a fact about
the producer. The arithmetic for equal slices is UCSC's, with floors, so
that it round-trips to the flat table's integer cells.

**Null, not NaN, for no data in dense form, filled by the consumer.** Tensor
loaders use NaN or 0, but either collides with a real value: bigWig can store
NaN, and 0 is the most common measurement. Null keeps the meaning narrow; a
consumer writes the declared fill (0001 rule 12) into the null slots at
hand-off, in place when it owns the buffer, and drops the bitmap. This RFC
holds the measurements behind that rule, since the dense form is where it
bites:
- Tested 2026-11-17 and 2026-11-19 with pyarrow 26.0.1. An array containing
  nulls fails DLPack export. An array whose values buffer holds a fill under
  each null exports without a copy once the bitmap is dropped
  (`Array.from_buffers(type, n, [None, values])`).
- But a fill a producer writes under its nulls does not survive: `filter` and
  `slice` keep it, `take` and a Parquet round trip overwrite it with 0, and
  every one of them keeps the `composeq:fill` key. A consumer that trusted
  the key and dropped the bitmap after a Parquet write would read 0 as data.
- So an earlier design, in which producers wrote the fill and promised
  zero-copy hand-off on fresh output, was true only until the first `take`
  or Parquet write. Writing the fill at hand-off costs one pass over the null
  slots, which every alternative also paid, and depends on nothing a
  producer or kernel did. The key survives as advice about what the producer
  meant by "no data", so that a count track fills with 0 and a signal track
  with NaN as intended.

**Out of bounds recovered from coordinates, not a mask.** pybbi and pybigtools
keep `missing` and `oob` as separate parameters. A second validity bitmap would
need a non-standard layout; a boolean mask column would double the metadata
per window. Because the window coordinates and the contig length determine
which elements are out of bounds exactly, a separate fill value in the buffer
is enough, and a consumer that needs a mask computes it from three integers per
row.

**No statistics defined here.** An earlier draft fixed the summary form's
columns as the five UCSC zoom fields, defined them, stated their merge
identity, and named the derived `mean`, `mean0`, `std` and `coverage`. All of
that is true and useful, and none of it is a property of the stream. A
consumer reads a statistic column correctly knowing only that its name names a
statistic over the row's extent; which statistics exist and how they relate
is a kernel's concern, and RFC 0008 already defines the same aggregate for
rasterization and needs the merge identity for pyramids. Keeping one owner
avoids two definitions drifting apart. What stays here is the one requirement
the stream needs: a statistic's name is the consumer's only handle, so it
must say what was divided by what. The cost is that two producers may name
the same statistic differently where no RFC defines it; the schema is not the
place to standardize aggregation vocabularies, and 0008 is.

**Column-major and track-major both allowed.** A summary has two things to
group by, tracks and statistics, where the dense form has one. This is the
genotype question of RFC 0005 again (samples and FORMAT fields), and the same
answer applies: the leaf arrays are identical under either nesting, so
allowing both costs nothing and lets a track's struct be the single-track
summary (track-major) or a statistic stack across tracks (column-major).
What decides between a struct and a `track` column is not the form but
whether the tracks share a segmentation: dense windows always do, summaries
over common regions do, and interval tracks rarely do. A disjoined multi-track
bedGraph is the struct layout of an interval table whose tracks happen to
share rows, not a derived representation.

**No tensor layout in the schema.** An earlier draft made a `[L, T]`
`fixed_shape_tensor` the canonical multi-track dense layout, with rules on
axis order and `permutation`. The extension is an annotation on a
`FixedSizeList`: nothing in the storage changes with it, every engine reads
the numbers without it, and the survey found DuckDB drops it and
`permutation` is the least exercised path in the rest. Rules about an
annotation that may not survive the first engine boundary are not schema
rules. The per-track struct carries the track names in the data, which the
tensor could not, and a loader that wants a tensor stacks the struct's fields
(one copy) or reads the annotation when present (see Future possibilities).

**No bin table of its own.** An earlier draft had a fourth schema, a table of
uniform bins, and a rule making a value column beside it a "bin-aligned"
track. Both were restatements: the bins are an interval table under a tiling
constraint, now RFC 0003's Tilings, and a value column beside them is the
interval form (rule 1) whose rows happen to tile the genome. Whether a signal
table is dense over the genome is a fact a consumer can check, not a form to
declare. Truncating the last tile rather than dropping (clodius) or padding
(multivec) it is argued in RFC 0003.

**Doing nothing.** oxbow and datafusion-bio-formats would stay compatible on
the interval columns by accident, and every ML loader would keep its own fill
policy. The summary and dense forms would be invented once per project.

## Prior art

Checked against source code and specifications on 2026-11-17. The main
precedents, by form:

- **Interval form.** oxbow and datafusion-bio-formats both emit `chrom, start,
  end, value` with `Float32` values. bigtools' `Value { start, end, value }` and
  libBigWig's `bwOverlappingIntervals_t` are the same shape in Rust and C.
  rtracklayer's `GRanges` with `score` and GenVarLoader's on-disk
  `starts, ends, values` are the same shape in R and in flat files.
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
- **Bin tables.** Cooler's `bins` with implicit row id and `chrom_offset`
  index; multivec's per-chrom `(n_bins, tracks)` arrays; pbzarr's concatenated
  `position` dimension. These are uniform tilings (RFC 0003, Tilings) with a value
  column beside them.
- **Run-length.** S4Vectors `Rle`, pyrle, bionumpy's `RunLengthArray`, mosdepth
  per-base output, cooler's suggestion of RLE for `chrom`. None uses Arrow
  `RunEndEncoded`.

What this RFC does differently: null rather than NaN or 0 for no data, a
declared fill the consumer applies, out-of-bounds as a distinct fill, a required name for
the two means and the merge identity named here but defined in RFC 0008.

## Migration

- **oxbow:**
  - bigWig base records: emit `Int64` for `start`/`end` instead of `UInt32`
    (recommended by RFC 0001 rule 6); emit `chrom` as a dictionary over the
    chromosome tree, as the zoom scanner already does; flag `chrom`, `start`,
    `end`, `value` non-nullable; set `composeq:schema` and expose the
    chromosome tree out of band.
  - Zoom records: `bases_covered` already matches; change it from `UInt64` to
    `Int64`; flag all columns except `min`/`max` non-nullable; expose the
    reduction level out of band rather than in metadata; make `start`/`end`
    `Int64`.
  - Text bedGraph through the BED reader already uses `Int64` and `Float32`;
    add the `composeq:base` labels and keep `Float32` (rule 2).
  - Remove or align the legacy `Field::Value` → `Float64` mapping.
  - `coords="11"` output stays available as the labeled alternative (0001
    rule 4).

  These are breaking changes and need a matching version bump.
- **datafusion-bio-formats / polars-bio:**
  - bigWig: `UInt32` coordinates and `Utf8` chrom are accepted (0001 rules 6–7)
    but `Int64` and a dictionary are recommended; add metadata and non-nullable
    flags; add a zoom-level table provider producing the summary form.
  - `depth()` pileup: rename `contig`/`pos_start`/`pos_end`/`coverage` to
    `chrom`/`start`/`end`/`value`, and widen `Int16` to `Int32` or `Int64`.
- **pybbi, pybigtools:** not Arrow producers; unaffected, except that any Arrow
  export they add should use RFC 0008's names for summary statistics.
- **Existing Parquet files** written by either Arrow producer are interval
  form already, up to physical types that 0001 rules 6–7 treat as equivalent.
  They lack the metadata keys and cannot be labeled after the fact.

## Conformance

The suite provides inputs and expected Arrow IPC outputs. Fixtures:

- **bedGraph with gaps:** three rows with uncovered bases between them; output
  has exactly three rows and no zero rows. The same file with explicit zero
  rows (`-bga` style) keeps them, and the two outputs differ.
- **fixedStep:** a section with `start=1 step=10 span=5` and four values gives
  rows `[0,5) [10,15) [20,25) [30,35)`; a section with `span` equal to `step`
  and two equal adjacent values gives two rows, not one.
- **variableStep:** positions `1, 100` with `span=3` give `[0,3)` and
  `[99,102)`; `span > step` is reported as an error (TBD).
- **bigWig with all three section types** gives the same table as the bedGraph
  the file was built from, after casting `chrom` to `Utf8`.
- **Integer source:** a mosdepth per-base file read with the integer option
  gives `Int64` values and keeps its zero runs; read without it gives
  `Float32` values that are equal after casting.
- **NaN versus no data:** a bedGraph containing a `nan` value and a gap; the
  interval output has a non-null NaN row; the dense output has a non-null NaN
  element and a null element; `composeq:fill` names the fill for the null.
- **Dense window from intervals:** a window over the gap fixture;
  each element equals the covering row's value, a covered 0 is non-null, each
  uncovered base is null; after the consumer writes `composeq:fill` into the
  null slots and drops the bitmap, the array exports through DLPack.
- **Window at the contig end:** a window of length *L* starting *L*/2 before
  the contig end; the last *L*/2 elements are null, `composeq:fill_oob` names
  their fill, and `end` exceeds the contig length.
- **Dense summary form:** 10-base slices with columns `mean` and `mean0` (as
  RFC 0008 defines them) over a slice half covered at value 2: `mean` 2.0,
  `mean0` 1.0; an all-uncovered slice gives null under `mean` and 0 under
  `mean0`; the slice extent follows from `start`, `end` and *L* alone.
- **Cells recovered or carried:** a window `[0,25)` with *L* = 4 has cells
  `[0,6) [6,12) [12,18) [18,25)` from the row alone; the same window cut at
  width 10 carries `starts = [0,10,20]` and `ends = [10,20,25]`.
- **Implode and explode:** a flat summary table over a zone table, grouped
  by `zone_id` in cell order, equals the dense summary table of the same
  query, and that table exploded equals the flat one.
- **Zoom row mapping:** a bigWig zoom record maps to a row named by RFC
  0008's UCSC summary, sums widened to `Float64`; the merge identity itself
  is RFC 0008's to test.
- **Multi-track long:** two bedGraphs with different breakpoints combined with
  a dictionary `track` column, with no metadata beyond RFC 0001's keys.
- **Multi-track dense:** the same two tracks as a struct of two `values`
  lists; the leaf buffers equal the single-track tables' buffers.
- **RFC 0001 checks** (labels, both coordinate conventions, non-nullable
  columns flagged nullable accepted, `composeq:fill` read correctly with the
  key removed) for every form.

## What would make this a mistake

- **Tensor consumers fill anyway.** If loaders always call `fill_null` with a
  value of their own, `composeq:fill` (rule 10) is advice nobody reads; NaN in
  the buffer with no validity bitmap would have been simpler.
- **Integer and float values in one logical type cause more casts than they
  save,** for example `UNION` failures between depth and normalized tracks
  that users expected to concatenate.
- **Out-of-bounds recovery from coordinates is too awkward** and consumers
  want a mask column after all.
- **bigWig zoom records turn out to be unaligned often enough** that the
  summary form cannot serve as a tiled pyramid without recomputation, in
  which case the summary form should have required bin alignment from the start.
- **Loaders need the tensor layout after all**, because stacking a
  per-track struct into `[L, T]` (one copy per batch) turns out to cost more
  than the forward pass tolerates; then the tensor annotation should have
  stayed normative, with its axis-order rules.
- **A fixedStep row form is wanted** by a consumer that needs the section
  structure (for example an exact bigWig rewrite), and intervals lose it.

## Unresolved questions

1. **Integer values.** Is one logical type with four physical types right, or
   should integer counts be a separate logical type? Should `Int16` and the
   unsigned types be accepted?
2. **`span > step` in wiggle.** Error, or pass the overlapping rows through
   under rule 5?
3. **Overlapping rows.** Should the interval form require disjoint rows (as
   bigWig does) and reject text bedGraph with overlaps, instead of this
   draft's choice that disjointness is not guaranteed and consumers disjoin
   when they need to (rule 5)?
4. **Out-of-band track facts.** What a producer exposes beside a multi-track
   stream (source, units, description), and in what shape (rule 18).

5. **Statistic names.** Rule 13 requires an unambiguous name and defers
   definitions to RFC 0008. Should this RFC list the names RFC 0008 defines,
   so a reader of a summary table has them without the cross-reference?

7. **Out of bounds depends on the contig length.** Rule 11 lets a consumer
   tell an out-of-bounds null from a no-data null only by comparing the window
   to the contig length, which the stream does not carry (0001 rule 16 keeps
   source facts out of band). A fact needed to read values belongs in the
   data. Options: carry the contig length, or the number of out-of-bounds
   elements at each end, as a column of the dense forms; or accept that the
   two kinds of null merge for a consumer without the length and say so.
   Deferred.
## Future possibilities

- **Tensor annotations.** A multi-track dense or dense summary column may be
  stored as one `FixedSizeList<T>[L·T]` annotated `arrow.fixed_shape_tensor`
  with `shape = [L, T]` and `dim_names = ["position", "track"]`, the storage
  that pyarrow 26 exports through DLPack without a copy. The survey found
  stores put tracks last (multivec, Basenji/Enformer, Janggu) and PyTorch
  loaders put tracks first (tangermeme, gReLU, GenVarLoader); the extension's
  `permutation` records either. It is an annotation, so nothing in this RFC
  changes when it is used; what would make it worth specifying is engine
  support for the annotation (DuckDB drops it today) and for `permutation`,
  and a way to carry the *T* track names, which `dim_names` cannot. The
  ragged shape would use `arrow.variable_shape_tensor`, which has no pyarrow
  wrapper yet (#40354).
- **A fixedStep row form** `(chrom, start, step, span, values)` for lossless
  bigWig rewrites.
- **Float16 payloads** as a derived representation for ML targets
  (Basenji/Enformer); DuckDB cannot import them, so they are not a schema type.
- **Strand-aware signal** (a `strand` column per 0001 rule 8 for stranded
  bigWig pairs), and reverse-complementing dense windows in RFC 0009.
- **Run-end encoding.** Arrow's `RunEndEncoded` layout, Bioconductor's
  `Rle` with ends instead of lengths, would make a per-base table
  `(chrom, pos, value)` or a tiled interval table as compact as the interval
  form while keeping it indexable by position. It is a layout, not an
  extension type, so an engine without it cannot read the buffers at all. As
  of 2026-11 arrow-rs, pyarrow, DuckDB (import only) and nanoarrow have it,
  Polars rejects it, Parquet cannot store it (arrow-rs expands it, pyarrow has
  no mapping) and arrow-js lacks it. Nothing in this RFC changes when it is
  used, since an encoded column decodes to exactly the dense column it stands
  for; it becomes worth offering once the engines that member projects run on
  accept it.
- **Pyramids** as a table of summary rows keyed by `bin_size`, modeled on
  `.mcool` and multivec resolutions, built by repeated application of RFC
  0008's merge identity.
- **Pileup and coverage** as the interval form from alignments: RFC 0008
  piles up the intervals once chosen, and which of a read's bases count is
  the caller's derivation, not yet ruled anywhere.
- **Signal written back** to bigWig through bigtools, which writes bedGraph
  sections and `Float32`, so integer values must be cast and precision noted.
