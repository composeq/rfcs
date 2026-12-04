---
rfc: 3
authors: [Nezar Abdennur]
status: Draft
type: Schema
created: 2026-11-18
discussion:
supersedes:
---

# RFC 0003: Arrow schema for genomic intervals

## Summary

A minimal schema for an Arrow stream of genomic intervals. It includes the locus
columns of RFC 0001 (`chrom`, `start`, `end`, and optionally `strand`), and any
number of declared **attribute columns**. There are no restrictions on mutual
overlap or sort order of intervals or the types and structure of the attribute
columns. Several other schemas are specializations of this one.

This RFC also describes one convention for defining sub-interval structure using
offsets as in the BED format (`block_starts`, `block_sizes`), and the mapping
from BED and bigBed to the schema.

## Motivation

Intervals are the most common genomic data: peaks, genes, regions of interest,
the bins of a grid. A base schema is needed not only to accommodate the records
found across file formats, but also to express more than those formats allow.
Standard operations also need an interval type to start from, whatever source
the intervals came from.

For data read from common file formats, a canonical mapping to the schema lets
projects agree on columns. Currently, attribute fields have different names
(UCSC's `thickStart` or `thick_start`) and different types (`item_rgb` as three
bytes or a string; blocks as lists or comma-joined strings; `score` as an
unsigned, signed, float or string column). The same data read from bigBed and
from BED text comes out differently in the same library, and readers map autoSql
to Arrow in different ways. A query written against one reader's output fails on
another's.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174. This RFC follows CompoSeq RFC 0001; rule numbers cited as
"RFC 0001 rule N" refer to it.

### Terms

An **interval table** is a collection of genomic intervals and their associated
attributes.

An interval table is **disjoint** when no two of its rows on the same contig
overlap.

A **tiling** is a disjoint table whose rows cover each contig with neither gap
nor overlap.

A **uniform tiling** is a tiling whose intervals all have the same width, with
the exception of the last on each contig, which is truncated at the contig
length.

The **disjoin** of a set of intervals is the set of non-overlapping intervals
obtained by cutting the input intervals at every breakpoint (start and end
position) in the input set. A disjoint table is its own disjoin. It is the
coarsest disjoint table that satisfies the following:

- every input interval is a union of components of the disjoin
- every component of the disjoin lies inside at least one input interval

These terms apply to a whole table, or to each group of its rows when the table
is split by the values of some columns, such as `strand` or `track`. A stranded
coverage table is disjoint within each strand, though not as a whole.

### Scope

This RFC specifies the interval type, **Interval 0.1**: the locus columns and
any number of attribute columns. It places no restriction on whether rows
overlap, on their order, or on the types and structure of attribute columns. It
does not specify operations on intervals (overlap joins, computing a disjoin,
rasterization) or how intervals are stored or indexed.

| Column         | Logical type | Presence     | Nullable    | Meaning                                               |
| -------------- | ------------ | ------------ | ----------- | ----------------------------------------------------- |
| `chrom`        | string       | required     | no          | reference sequence (RFC 0001 rule 7)                  |
| `start`        | integer      | required     | no          | first base, 0-based (RFC 0001 rules 3 and 4)          |
| `end`          | integer      | required     | no          | one past the last base                                |
| `strand`       | string       | optional     | yes         | `+`, `-`, `?`; null when unstranded (RFC 0001 rule 8) |
| *attributes* … | any          | zero or more | as declared | any further property of the interval (rule 2)         |

### The interval type

1. **Locus.** Every row has `chrom`, `start` and `end`, non-null, under those
   names (RFC 0001 rule 1). An empty interval, `start == end`, is allowed. A
   producer MUST report an error for a row with `end < start` in the canonical
   convention (RFC 0001 rule 11) and MUST NOT swap the two or drop the row.

2. **Attributes.** Every other column is an **attribute column**: a column of
   any Arrow type and any structure, under a name that is not a locus column's.
   Which attribute columns a stream carries, and with what types, is fixed for
   the stream (RFC 0001 rule 13); how a producer arrives at that declaration is
   its own concern.

3. **Positions and offsets.** An attribute that a mapping below defines as a
   position on the reference, such as `thick_start`, is a position column. It
   follows RFC 0001 rule 4 on 1-based output: a start or single position is
   incremented and labeled, and an end is unchanged. An attribute that holds an
   offset relative to `start` (a block start, a peak offset) is not a position:
   it is never labeled and never changes with the convention. A producer MUST
   NOT, on its own, shift or label any attribute that the mappings do not
   define as a position, such as a declared or autoSql attribute, whatever its
   name. It MAY do so when the caller names the attribute as a position (RFC
   0001 rule 4).

4. **Sub-intervals.** An interval with internal structure (the exons of a
   transcript, the blocks of a BED12 record) MAY carry it as two attribute
   columns, `block_starts` and `block_sizes`: lists of integers of equal length
   with non-null elements, `block_starts` holding offsets from `start` (rule 3),
   in increasing order, the blocks lying inside `[start, end)` without overlap.
   A producer MUST report an error for a block that extends past `end`.

5. **Chromosome dictionary.** A `chrom` dictionary MAY contain names that do not
   occur in the table, so that tables meant to be joined can share one
   dictionary.

### Metadata

6. Producers SHOULD set `composeq:schema` to `interval/0.1`.

### Mapping from BED

The BED formats are one family of sources for the interval type. These rules say
how a BED record becomes a row of the type; they bind producers reading BED and
nothing else.

A1. **Text.** Fields are tab-separated. A producer MAY accept runs of spaces as
separators but MUST then reject empty fields, since the two cannot be told
apart. Lines starting with `#` are comments; `browser` and `track` lines are
skipped and SHOULD be available out of band (RFC 0001 rule 16). The number of
standard columns comes from the declaration, not from the first line. The
declaration is a projection of the line: a line with fewer fields than declared
is an error, and fields past it are not in the stream unless kept in `rest`
(rule A4).

A2. **Standard columns.** BED's first twelve columns map to these columns of the
type, under these names whatever the source calls them (UCSC's `chromStart` and
`chromEnd`, autoSql's `reserved` and `chromStarts`):

| BED col | Column                        | Logical type   | Nullable | Mapping                                                                 |
| ------- | ----------------------------- | -------------- | -------- | ----------------------------------------------------------------------- |
| 1–3     | `chrom`, `start`, `end`       | (rule 1)       | no       | as written; the text is 0-based half-open                               |
| 4       | `name`                        | string         | yes      | `.` → null; an identifier with no uniqueness guarantee                  |
| 5       | `score`                       | integer        | yes      | `.` → null; `0` is a value (rule A3)                                    |
| 6       | `strand`                      | string         | yes      | `.` → null; `+` and `-` kept                                            |
| 7, 8    | `thick_start`, `thick_end`    | integer        | yes      | position columns (rule 3); a value equal to `start` or `end` is a value |
| 9       | `item_rgb`                    | list<uint8>[3] | yes      | `r,g,b` → three bytes; `0` → `[0,0,0]` (rule A3)                        |
| 10      | —                             |                |          | `blockCount` has no column; it is the length of `block_sizes`           |
| 11, 12  | `block_sizes`, `block_starts` | list<integer>  | yes      | rule 4; rule A3                                                         |

A producer emits the standard columns the source has (BED6 gives the first six)
and MAY emit one the source lacks, as all null, when the caller asks. Physical
types, here and for attributes: a string is `Utf8`, `LargeUtf8`, `Utf8View` or a
`Dictionary` over one of those; an integer is `Int32` or `Int64`; a list is
`List` or `LargeList`. Consumers MUST accept each, except `Utf8View`, which is
optional (RFC 0001 rule 5).

A3. **Score, color and blocks.**

- `score`: producers SHOULD emit `Int64`. BEDv1 restricts the range to 0–1000,
  but a producer MUST NOT reject a value outside it, because files in the wild
  do not respect it. A value that is not an integer is an error unless the
  caller declared `score` with another type.
- `item_rgb`: `FixedSizeList<UInt8, 3>` in the order red, green, blue. A single
  `0` is black, `[0, 0, 0]`: BEDv1 defines it as identical to `0,0,0` and as the
  value to write when the color is uninformative, so it is a placeholder inside
  the field's domain and MUST be kept (RFC 0001 rule 10). Any other single
  integer is a packed color, `r << 16 | g << 8 | b`, which UCSC writes in
  bigBed's `reserved` field and accepts in text; a producer MUST unpack it, and
  one above `0xFFFFFF` is an error. Any other value that is not three integers
  in 0–255 is an error.
- Blocks: `block_starts` are the offsets as written. A producer MUST report an
  error when the two lists differ in length, when either differs from
  `blockCount`, or when an element is empty; one trailing comma is allowed, as
  BEDv1 permits. Producers SHOULD use `List<Int64>`.

A4. **Custom fields.** Fields past the standard columns are attribute columns
(rule 2) typed from an autoSql declaration (rule A6), a named set (rule A5), or
the caller. An empty field or a `.` is the placeholder: null in a non-string
attribute, the value itself in a string one (RFC 0001 rule 10). A producer MAY
keep the untyped remainder in a column `rest` of logical type string: the fields
past the declared columns as the source has them, tab-joined, which is what
bigBed stores; it is never null and is empty when nothing remains (RFC 0001 rule
13).

A5. **Named attribute sets.** A producer SHOULD accept these names as
declarations. Each names the attribute columns, in source order, that follow the
standard columns of its base (through `score` for a BED6 base, through the
blocks for BED12), with the types of their autoSql definitions.

| Name         | Base  | Attribute columns                                                                              |
| ------------ | ----- | ---------------------------------------------------------------------------------------------- |
| `narrowPeak` | BED6  | `signal_value Float32`, `p_value Float32`, `q_value Float32`, `peak Int32` (an offset, rule 3) |
| `broadPeak`  | BED6  | `signal_value Float32`, `p_value Float32`, `q_value Float32`                                   |
| `gappedPeak` | BED12 | `signal_value Float32`, `p_value Float32`, `q_value Float32`                                   |
| `bedGraph`   | BED3  | `value Float32`                                                                                |

`p_value` and `q_value` are −log10 values. `-1` in `p_value`, `q_value` and
`peak` is a community convention for "unused" and MUST be kept as `-1` (RFC 0001
rule 10). A producer SHOULD also accept the plain forms `bed3` to `bed12`,
`bedN+` (the standard columns plus `rest`) and `bedN+M` (`M` untyped string
attributes, named by the producer).

A6. **autoSql.** A producer that types attributes from autoSql MUST use this
mapping:

| autoSql                     | Arrow                           |
| --------------------------- | ------------------------------- |
| `byte`, `ubyte`             | `Int8`, `UInt8`                 |
| `short`, `ushort`           | `Int16`, `UInt16`               |
| `int`, `uint`               | `Int32`, `UInt32`               |
| `bigint`                    | `Int64`                         |
| `float`, `double`           | `Float32`, `Float64`            |
| `char`, `char[N]`, `string` | `Utf8`                          |
| `lstring`                   | `LargeUtf8`                     |
| `enum(...)`                 | `Dictionary<Int32, Utf8>`       |
| `set(...)`                  | `List<Dictionary<Int32, Utf8>>` |
| `T[N]`                      | `FixedSizeList<T, N>`           |
| `T[]`, `T[field]`           | `List<T>`                       |

A name from autoSql keeps its spelling (RFC 0001 rule 14), except that the
leading fields whose names are those of UCSC's `bedAsDef`, in order, are the
standard columns of rule A2. `object`, `table` and `simple` composites are not
supported; a producer MUST report an error for them (TBD).

A7. **bigBed.** `chrom`, `start` and `end` come from the record's chromosome id
and `u32` positions. Of the record's `rest` string, the first
`definedFieldCount − 3` fields are the standard columns of rule A2; the
remainder is typed by an autoSql definition (rule A6) or kept as `rest` (rule
A4). bigWig is a signal format; RFC 0004 maps it.

## Rationale and alternatives

**`snake_case` names rather than UCSC's camelCase.** UCSC names are the source
vocabulary, which RFC 0001 rule 14 preserves for keys like SAM tags. But BED
column names are not keys in the data: BED text has no header, and the same
field is `itemRgb` in the FAQ and `reserved` in `bedAsDef`, `blockStarts` in one
and `chromStarts` in the other. Fixing the names to this RFC's spelling makes a
bigBed and its BED text read the same, which no reader surveyed achieves today.
The cost is a rename for oxbow, polars-bio and bioframe users.

**Blocks as lists, `item_rgb` as three bytes.** RFC 0001, Scope requires undoing
an encoding that needs only the field itself: a comma-joined list to a list, a
color triple to three integers. oxbow already does both; rtracklayer does the
equivalent in R. Keeping strings (datafusion-bio-formats, pyranges, duckhts)
pushes the parse to every consumer.

**`block_starts` relative to `start`.** The file stores offsets; making them
absolute would make the column a position column that changes with the
convention (RFC 0001 rule 4 says an offset is never labeled). rtracklayer also
keeps blocks relative.

**No `block_count` column.** It is the length of `block_sizes`. RFC 0002 left
out ADAM's derived `length` for the same reason. The cost is one `list_length()`
call for anyone who wants the count.

**`score` as an integer.** BEDv1 defines it as an integer in 0–1000. The
alternatives are a float (rtracklayer, ADAM, and what MACS and bioframe accept)
or a string (bedtools, duckhts). A float column would accept every file but
would make the 0–1000 display score, which is the field's defined meaning, look
like a measurement; a string defers parsing. Declaring `score` with another type
(rule A3) covers files with float scores without changing the default. `Int64`
over `UInt16` because files use negative and large scores, and because `Int64`
is the position type already recommended by RFC 0001 rule 6.

**`0` in `item_rgb` as black, not null.** BEDv1 says `0` is visualized as
`0,0,0` and is also what to write for an uninformative color, so the two are
indistinguishable by the format's own definition. RFC 0001 rule 10 keeps a
placeholder that is a valid value; oxbow's `[0, 0, 0]` is the precedent,
rtracklayer's NA the alternative not taken.

**`score` `0` and `thick_start == start` stay values.** BEDv1 also lists these
as uninformative, but both are inside the field's domain and are often
informative (a score of 0, a feature that is thick throughout). A null would
destroy the value for the sake of a placeholder that cannot be recognized.

**A minimal type with BED as a mapping.** An earlier draft was organized around
BED's twelve columns, so BED's accidents (column order, `.`, packed colors,
`blockCount`, the 0–1000 score range) became schema content. The interval type
is what every source of intervals shares: a locus and declared attributes.
Everything BED-specific is a mapping rule that binds only a producer reading
BED. Two things stay in the type because they concern intervals, not BED: the
difference between a position attribute and an offset attribute (rule 3), which
every coordinate conversion needs, and blocks as the representation of a
structured locus (rule 4).

**Attribute columns at the top level.** RFC 0001 rule 13 nests an open-ended set
of fields so that a source cannot introduce a name that collides with a core
column. BED's attributes are not open-ended: they are declared before the first
batch, by a named set, an autoSql definition or the caller, so nesting
`signal_value` under a struct would protect against nothing.

**`rest` as one string.** bigBed stores the remaining fields as one tab-joined
string, and oxbow and datafusion-bio-formats keep it that way. A list of fields
would save a split, but a consumer that wants fields typed declares them, and
the string is lossless as it is.

**autoSql widths kept.** A file's autoSql fixes each column's type for every
record, so the declared width is kept (rule A6). Tables from files that
declare different widths for the same column are combined by a cast. This
differs from SAM tags (RFC 0006 rule 16), whose width varies from record to
record within one file, so that no declared width can hold the file.
datafusion-bio-formats widens every autoSql integer to 64 bits.

**narrowPeak `-1` kept.** Every tool surveyed keeps it, and ENCODE's autoSql
describes it as a convention, not a type-level "no value". Under RFC 0001 rule
10 a placeholder inside the field's domain is kept.

**Tilings and disjoins as terms, not schemas.** A table of uniform bins is an
interval table whose rows satisfy a predicate, and cooler, bioframe `binnify`
and deepTools all produce it as plain `chrom, start, end`. Naming the predicate
lets RFC 0004 and RFC 0008 refer to it without a second schema. The last tile is
truncated rather than dropped or padded, because truncation is the only choice
that keeps `end − start` equal to the number of bases a tile covers, which RFC
0008's width-based statistics divide by.

**Terms without strand.** Disjointness, tilings and disjoins are defined for a
plain set of intervals. A stranded table is described by applying them to each
strand, the same way they apply to each track or sample. Building strand into
the definitions would make strand the only way to split a table, which RFC 0008
deliberately avoids (its rule 2).

**Doing nothing.** Each member project keeps its own BED12 names and types,
narrowPeak stays a user-side column list, and bigBed and BED text continue to
read differently in the same library.

## Prior art

Checked against source code and specifications on 2026-11-17. The precedents
this RFC follows and departs from:

- **BEDv1 (hts-specs)** defines the twelve fields, the 0–1000 score, the
  uninformative values, and says custom fields should be int64, uint64, float64,
  character, string or comma lists of those. autoSql is named as one way to
  declare them. This RFC follows its field semantics and placeholder list,
  except for `score` `0` and the thick bounds (see Rationale).
- **UCSC autoSql** is the only typing language in use. `bedAsDef` names column 9
  `reserved` and column 12 `chromStarts`; both oxbow and datafusion-bio-formats
  parse `.as` with bigtools. This RFC uses oxbow's type mapping and overrides
  the names of the first twelve fields.
- **oxbow** is the only reader that parses blocks and colors (`List<Int64>`,
  `FixedSizeList<UInt8, 3>`), and the model for this RFC's standard columns. It
  differs in camelCase names, `UInt16` score, a `block_count` column, `UInt32`
  positions and strings for `.` in bigBed, and null for parse failures in custom
  fields.
- **datafusion-bio-formats** reads BED3–6 with `UInt32` positions and a
  bounds-checked `UInt16` score; its bigBed reader widens all autoSql integers
  to 64 bits and leaves arrays as strings.
- **Exon** used `snake_case` (`thick_start`, `block_sizes`), as this RFC does,
  but emitted 1-based starts without saying so.
- **rtracklayer** is the closest precedent for the value mapping: `.` to NA,
  blocks relative to the feature, color `0` to NA, narrowPeak `-1` kept.
- **bioframe** names the ENCODE columns `fc`, `-log10p`, `-log10q`, `relSummit`;
  ENCODE's own names are `signalValue`, `pValue`, `qValue`, `peak`. This RFC
  uses `snake_case` forms of ENCODE's names.
- **htsjdk** defines interval_list as 1-based closed with a required `@SQ`
  header and no `.` strand.
- **ADAM** put every BED field beyond six into a string map. GRanges and Hail
  attach the reference to the type; RFC 0001's locus extension type (its Future
  possibilities) is the nearest equivalent here.

## What would make this a mistake

- **Users keep UCSC names.** If most consumers rename `thick_start` back to
  `thickStart` to match UCSC tables, tutorials and bioframe, the rename bought
  friction and nothing else.
- **The declaration requirement is too awkward for BED*n*+*m*.** If the common
  case is "read this BED file with whatever columns it has" and users find
  `rest` useless, producers will scan the first lines and invent types anyway,
  which is what RFC 0001 rule 13 tried to make explicit.
- **Float scores are common enough** that the integer default errors on a large
  share of real files, and every reader grows a "score as float" option that
  becomes the default.
- **Black for color `0` is wrong** because users want to tell "no color" from
  black, and the only way left is a writer-side `0` that a reader cannot tell
  apart from `0,0,0`.
- **A decoded `-1`** turns out to be what everyone wants, and the schema should
  have mapped the ENCODE sentinels to null after all.

## Unresolved questions

1. **Named-set spelling** (rule A5). `narrowPeak` (ENCODE's) or `narrow_peak`?
2. **Other UCSC variants** (bedDetail, bedRnaElements). Add them as named sets
   now, or leave them to callers?

## Conformance

The suite provides input files and expected Arrow IPC output, plus the checks
RFC 0001's Conformance section lists for position, strand and placeholder
handling. Fixtures (TBD, to be generated):

- BED3, BED6 and BED12 files; BED12 with trailing commas in block lists, with a
  single block, and with `blockCount` disagreeing with the lists (error)
- `.` in `name`, `score` and `strand` (null); `0` in `item_rgb` (`[0,0,0]`); a
  packed single-integer color (unpacked); `R,G,B` out of range (error)
- `score` of `0`, `1000`, `2000` and `-5` (values); `3.5` (error unless declared
  float)
- `thick_start == start` and `thick_end == end` (values)
- `end < start` (error); `start == end` (a value)
- a BED6+4 narrowPeak with `-1` in `p_value`, `q_value` and `peak` (kept), read
  under the `narrowPeak` name and under an equivalent caller declaration
  (identical output); broadPeak and gappedPeak
- BED6+3 read as `bed6+` (the three fields present in `rest`, tab-joined) and as
  `bed6+3` (three string columns); an empty custom field (null in a non-string
  attribute, `""` in a string attribute); `.` in a string attribute (kept)
- a bigBed built from the BED12 fixture with `bedToBigBed` and no `.as`:
  identical output to the text fixture, up to the `chrom` dictionary; the same
  with a custom `.as` exercising every row of the rule A6 table
- a bigBed whose `.as` is `bigNarrowPeak.as`, matching the text narrowPeak
  fixture
- the same BED read in both conventions: `start`, `thick_start` differ by one,
  `end`, `thick_end`, `block_starts` identical
- a file with no records (zero rows, correct schema); a position past 2³¹ − 1
  (exact in `Int64`)
- a uniform tiling of a 25-base contig at width 10 is `[0,10)`, `[10,20)`,
  `[20,25)`; a table with a gap, an overlap or a padded last row is not a tiling
- a `+` row and a `-` row over the same bases: the table is not disjoint, but it
  is disjoint within each strand
- the disjoin of `[0,10)` and `[5,15)` has the components `[0,5)`, `[5,10)` and
  `[10,15)`; the disjoin of a disjoint table is the table itself

## Future possibilities

- **A locus-pair type.** BEDPE, Hi-C contacts, loops and paired ends as a pair
  are a set of two loci in the sense of RFC 0001 rule 2 (`chrom1`, `start1`,
  `end1`, `chrom2`, …, no bare locus names), not intervals: their slots are
  nullable, since bedtools writes `.`/`-1` for an unmapped side, where this
  type's locus columns are not. Every BEDPE reader is flat (bedtools, bioframe),
  and GIQL and bioframe operate on flat columns with `cols1`/`cols2`; a `Struct`
  per side belongs with the locus extension type of RFC 0001's future
  possibilities. The pair RFC decides whether a record with both sides unknown
  is kept or an error, and what the slots mean (a symmetric contact, a
  fragment's two ends, bait and prey).
- **An interval extension type** or a table-level key naming the interval
  columns (RFC 0001 future possibilities), which would let GIQL find the locus
  columns without configuration.
- **Writers.** A BED writer from this schema (`[0,0,0]` → `0`, null `name` →
  `.`, 1-based → 0-based) and a bigBed writer that derives an autoSql
  declaration from the Arrow schema by inverting the rule A6 table.
- **Decoded sentinels.** A derived representation that maps narrowPeak's `-1` to
  null, and that resolves `block_starts` to absolute positions.
- **Track and browser lines**, autoSql declarations and UCSC `trackDb` metadata:
  the shape in which a producer exposes them out of band (RFC 0001 rule 16),
  once a later RFC settles how side channels are exposed.
- **Relaxed decoding** (RFC 0001 future possibilities), under which a bad custom
  field becomes null with the output marked as relaxed.
