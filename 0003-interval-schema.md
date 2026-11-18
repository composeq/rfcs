---
rfc: 3
authors: [Nezar Abdennur]
status: Draft
type: Schema
created: 2026-11-18
discussion: null
supersedes: null
---

# RFC 0003: Arrow schema for genomic intervals (BED-like records)

## Summary

Define one Arrow schema, **Interval 0.1**, for records read from BED3–BED12,
BED*n*+*m* (with autoSql-typed extra columns), bigBed, the ENCODE peak formats
(narrowPeak, broadPeak, gappedPeak), BEDPE and Picard interval_list. The core
columns are the locus columns of RFC 0001 (`chrom`, `start`, `end`, `strand`).
The remaining BED12 fields get fixed `snake_case` names and natural Arrow types:
`item_rgb` is three unsigned bytes, and blocks are lists of integers. Columns
beyond BED12 are typed from a bigBed autoSql declaration or a caller's
declaration, with an untyped `rest` column as the lossless catch-all. The ENCODE
peak formats are named BED*n*+*m* declarations. BEDPE is flat, with `1`/`2`
suffixes. The contract is the Arrow stream; storage is out of scope.

## Motivation

BED is the smallest genomic format and the one every member project reads, so
it is where the conventions of RFC 0001 are first tested in practice. The
prior-art survey behind this RFC found that the member projects agree on the
first four columns and on little else:

- **Later field names.** oxbow, polars-bio and bioframe use UCSC's camelCase
  (`thickStart`, `itemRgb`, `blockSizes`); Exon and duckhts use `thick_start`,
  `block_sizes`. A query written for one reader's output fails on another's.
- **Later field types.** `itemRgb` is a 3-element `UInt8` list in oxbow and a
  string everywhere else. Blocks are `List<Int64>` in oxbow's BED reader,
  `List<UInt32>` in its bigBed reader, and comma strings in
  datafusion-bio-formats, pyranges and duckhts. `score` is `UInt16` (oxbow,
  datafusion-bio-formats), `Int64` (Exon, pyranges), a double (ADAM) or a string
  (duckhts, bedtools).
- **The same file through two paths.** Reading a bigBed with its autoSql in
  oxbow yields `reserved: UInt32` and `chromStarts` where reading the equivalent
  BED text yields `itemRgb` and `blockStarts`.
- **Coordinates.** polars-bio emits 1-based closed BED by default, so a BED
  file read by polars-bio and by oxbow gives `start` values that differ by one,
  and only datafusion-bio-formats records which is which.
- **Extension columns.** oxbow and datafusion-bio-formats both map autoSql to
  Arrow, with different mappings (`uint` is `UInt32` in one and `UInt64` in the
  other; arrays are lists in one and raw strings in the other).
- **Coverage.** datafusion-bio-formats reads BED3–6 and polars-bio BED4; no
  member project has a narrowPeak or BEDPE preset.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174. This RFC follows RFC 0001; rules cited by number as "RFC
0001 rule *n*" are not restated here.

### Scope

This RFC specifies column names, logical types, nullability and the meaning of
each field for one row per interval record (RFC 0001 rule 18). It covers BED3
through BED12, BED*n*+ and BED*n*+*m* text, bigBed, narrowPeak, broadPeak,
gappedPeak, BEDPE and Picard interval_list, and tilings (uniform bins over a
reference). bedGraph and bigWig are signal
formats and belong to RFC 0004. GFF/GTF belong to the feature annotation RFC.
Region queries return the same columns as whole-file reads; the semantics of
the query itself are out of scope.

Other sources of intervals (a UCSC table dump, a `.narrowPeak.gz` from ENCODE,
an in-memory bioframe or GIQL table) MAY produce this schema, keeping the
meaning of each column.

### Core columns

1. **Locus columns.** Every interval record has `chrom`, `start` and `end`, and
   has `strand` when the source has a strand field. Names, coordinate
   convention, labels and logical types follow RFC 0001 rules 1, 3–5 and 7–9.
   In particular `start` and `end` carry `composeq:base`, positions SHOULD be
   `Int64`, and `strand` maps `.` to null and keeps `+` and `-`.
2. **Non-null.** Producers MUST NOT emit nulls in `chrom`, `start` or `end`,
   except for BEDPE (rule 20).
3. **Degenerate intervals.** `start == end` is allowed (BEDv1 permits it for an
   insertion point). A producer MUST report an error for `end < start` in the
   canonical convention. It MUST NOT silently swap or drop the record.
4. **Chromosome dictionary.** A bigBed producer SHOULD emit `chrom` as a
   `Dictionary` in the order of the file's chromosome tree, and an interval_list
   producer in `@SQ` order (RFC 0001 rule 8). BED text has no header, so a text
   producer emits plain strings unless the caller supplies a contig list.

### Standard BED fields

| Column        | BED col | Logical type   | Nullable | Meaning                                              |
| ------------- | ------- | -------------- | -------- | ---------------------------------------------------- |
| `chrom`       | 1       | string         | no       | reference sequence (RFC 0001 rule 8)                 |
| `start`       | 2       | integer        | no       | first base, 0-based (RFC 0001 rules 3, 5)            |
| `end`         | 3       | integer        | no       | one past the last base                               |
| `name`        | 4       | string         | yes      | feature name; `.` → null                             |
| `score`       | 5       | integer        | yes      | 0–1000 by BEDv1; `.` → null; see rule 7             |
| `strand`      | 6       | string         | yes      | `+`, `-`; `.` → null (RFC 0001 rule 9)               |
| `thick_start` | 7       | integer        | yes      | start of the thick part; a position column           |
| `thick_end`   | 8       | integer        | yes      | end of the thick part; a position column             |
| `item_rgb`    | 9       | list<uint8>[3] | yes      | display color; `0` → null (rule 9)                   |
| `block_sizes` | 11      | list<integer>  | yes      | length of each block, in bases                       |
| `block_starts`| 12      | list<integer>  | yes      | offset of each block from `start`                    |

5. **Names.** The column names above are canonical (RFC 0001 rule 19). A
   producer MUST emit them under these names whatever the source calls them:
   UCSC's `chromStart`/`chromEnd`, autoSql's `reserved` (column 9) and
   `chromStarts` (column 12), and Exon's `color` all map to the names above.
   `blockCount` (column 10) has no column; it is the length of `block_sizes`.
   A producer MAY emit `block_count` as an extra column on request (TBD, see
   Unresolved questions).
6. **Projection.** A producer emits the standard columns the source has: BED6
   gives the first six. A producer MAY emit a standard column the source lacks
   when the caller asks for it, as all null. A producer MAY emit only a subset
   of the columns the source has. Consumers MUST look up columns by name.
7. **Score.** `score` has the logical type integer. The equivalent physical
   types are the Arrow integer types; producers SHOULD emit `Int64` (TBD; see
   Unresolved questions). BEDv1 restricts the range to 0–1000, but producers
   MUST NOT reject values outside it, because files in the wild do not respect
   it. A value that is not an integer (for example `3.5`) is an error (RFC 0001
   rule 12) unless the caller has declared a different type for the column
   (rule 13). `.` maps to null; `0` is a value.
8. **Thick bounds.** `thick_start` and `thick_end` are position columns: they
   carry `composeq:base` (RFC 0001 rule 5) and follow the same convention as
   `start` and `end`.
   A value equal to `start` or `end` is a value, not a placeholder.
9. **Color.** `item_rgb` is a fixed-size list of three `UInt8` values in the
   order red, green, blue. BEDv1 defines `0` as the uninformative value, so
   producers MUST emit null for it. Any other value that is not three integers
   in 0–255 is an error. A single integer other than `0` (a packed color, which
   UCSC accepts) is an error (TBD).
10. **Blocks.** `block_sizes` and `block_starts` are lists of integers with the
    same length. `block_starts` are offsets from `start`, as written in the
    file, and are not position columns: they carry no `composeq:base` and do
    not change when `start` is emitted in another convention. List elements
    MUST NOT be null. Producers MUST report an error when the two lists differ
    in length, when either differs in length from `blockCount`, or when a
    trailing comma is followed by a non-empty element. A single trailing comma
    is allowed, as BEDv1 permits.
11. **Physical types.** The logical types string, integer and list follow RFC
    0001 rules 6–9 and RFC 0002 rule 7. `list<uint8>[3]` is
    `FixedSizeList<UInt8, 3>`. `list<integer>` is `List` or `LargeList` over an
    integer type that consumers accept under RFC 0001 rule 7; producers SHOULD
    use `List<Int64>`.

### Extension columns

12. **Catch-all.** Fields beyond those a producer types are kept in a column
    `rest` of logical type list<string>, one element per tab-separated field in
    file order (RFC 0001 rule 14). An empty field is `""` in `rest`, not null.
    A producer MAY omit `rest` when every field in the source is typed.
13. **Typed fields.** A producer MAY expose fields beyond BED12 (or beyond the
    last standard field the source has) as typed top-level columns (RFC 0001
    rule 15). The names and types MUST be fixed before the first batch, from:
    - the autoSql declaration in a bigBed file;
    - a named schema in this RFC (rule 17);
    - a declaration by the caller, in autoSql notation or as a list of
      `(name, type)` pairs.

    Typed extension columns are top-level, not nested in a struct, because BED
    fields are positional and carry no keys that could collide; see Rationale.
    A declared name that equals a standard column name is an error.
14. **Names of typed fields.** A name from an autoSql declaration keeps its
    spelling (RFC 0001 rule 19 treats it as source vocabulary), except that the
    first twelve fields of a declaration that matches UCSC's `bedAsDef` are the
    standard columns of rule 5. Named schemas (rule 17) define `snake_case`
    names.
15. **autoSql to Arrow.** A producer that types fields from autoSql MUST use
    this mapping:

    | autoSql                    | Arrow                               |
    | -------------------------- | ----------------------------------- |
    | `byte`, `ubyte`            | `Int8`, `UInt8`                     |
    | `short`, `ushort`          | `Int16`, `UInt16`                   |
    | `int`, `uint`              | `Int32`, `UInt32`                   |
    | `bigint`                   | `Int64`                             |
    | `float`, `double`          | `Float32`, `Float64`                |
    | `char`, `char[N]`, `string`| `Utf8`                              |
    | `lstring`                  | `LargeUtf8`                         |
    | `enum(...)`                | `Dictionary<Int32, Utf8>`           |
    | `set(...)`                 | `List<Dictionary<Int32, Utf8>>`     |
    | `T[N]`                     | `FixedSizeList<T, N>`               |
    | `T[]`, `T[field]`          | `List<T>`                           |

    This is oxbow's mapping. `object`, `table` and `simple` composites are not
    supported; a producer MUST report an error for them (TBD).
16. **Missing values in typed fields.** BEDv1 allows custom fields to be empty.
    An empty field, and the literal `.`, map to null in every typed extension
    column whatever its type. Any other value that does not parse as the
    declared type is an error (RFC 0001 rule 12). Community sentinels such as
    `-1` are values (RFC 0001 rule 11).

### Named schemas

17. A producer SHOULD accept the following names as declarations. Each is
    BED*n* followed by typed extension columns, in file order, with the types
    of their ENCODE autoSql definitions.

    | Name         | Base  | Extension columns                                                            |
    | ------------ | ----- | ---------------------------------------------------------------------------- |
    | `narrowPeak` | BED6  | `signal_value Float32`, `p_value Float32`, `q_value Float32`, `peak Int32`    |
    | `broadPeak`  | BED6  | `signal_value Float32`, `p_value Float32`, `q_value Float32`                  |
    | `gappedPeak` | BED12 | `signal_value Float32`, `p_value Float32`, `q_value Float32`                  |
    | `bedpe`      | —     | see rule 20                                                                  |

    `p_value` and `q_value` are −log10 values. `peak` is an offset from `start`
    and is not a position column. `-1` in `p_value`, `q_value` and `peak` is a
    community convention for "unused" and MUST be kept as `-1` (RFC 0001 rule
    11). A producer SHOULD also accept the plain forms `bed3`…`bed12`,
    `bedN+` (standard columns plus `rest`) and `bedN+M` (`M` untyped string
    columns named `field1`…`fieldM`, TBD).

### Paired intervals (BEDPE)

18. **Columns.** A BEDPE record has `chrom1`, `start1`, `end1`, `chrom2`,
    `start2`, `end2`, then optionally `name`, `score`, `strand1`, `strand2`,
    then extension columns under rules 12–16. A BEDPE record is a set of two
    loci in the sense of RFC 0001 rule 2, so every locus column carries the
    `1`/`2` suffix and the bare names do not appear. This RFC gives the two
    slots no meaning beyond their order in the file: a producer MUST keep them
    as the source has them, and MUST NOT reorder or canonicalize them. What
    the slots mean (a symmetric contact, the two ends of a fragment, a
    capture's bait and prey) is the data's, and a schema built on BEDPE may
    fix it.
19. **Types.** `chrom1`/`chrom2`, `start1`/`end1`/`start2`/`end2` and
    `strand1`/`strand2` have the types and labels of `chrom`, `start`/`end` and
    `strand`. `name` and `score` follow rules 5 and 7.
20. **Unknown loci.** bedtools defines `.` for an unknown chromosome and `-1`
    for an unknown start or end. These are format-defined placeholders, so a
    producer MUST emit null for them, on either side independently (TBD). A
    record whose two sides are both unknown is an error.

### Mapping from sources

21. **BED text.** Fields are tab-separated. A producer MAY accept runs of
    spaces as separators but MUST then reject empty custom fields, since they
    cannot be told apart. Lines starting with `#` are comments; `browser` and
    `track` lines are skipped, and a producer SHOULD make them available out
    of band (RFC 0001 rule 22), not in the stream's metadata. The number of
    standard columns is given by the declaration,
    not inferred from the first line; a line with fewer fields than declared
    is an error.
22. **bigBed.** `chrom`, `start`, `end` come from the record's chromosome id and
    `u32` positions. The `rest` string is split on tabs. With the file's
    autoSql, fields are typed by rules 13–15; without one, the producer emits
    `rest`. The chromosome tree gives `composeq:contigs` (RFC 0001 rule 21)
    and the `chrom` dictionary (rule 4); the autoSql text itself is a fact
    about the source and is available out of band (RFC 0001 rule 22). When
    the declaration is the standard `bedAsDef`,
    columns 9 and 12 are `item_rgb` and `block_starts`, and `reserved` holds a
    packed color (`r << 16 | g << 8 | b`) that the producer MUST unpack (TBD:
    whether `0` is null as in rule 9).
23. **interval_list.** The five fields are contig, 1-based closed start, 1-based
    closed end, strand and name. A producer emits `start = start − 1` and
    `end = end`, labeled `"0"`/`"1"`. A zero-length interval written as
    `start = end + 1` becomes `start == end`. Strand is `+` or `-` and never
    null; htsjdk rejects `.`, and so does a producer. The `@SQ` lines give
    `composeq:contigs` (RFC 0001 rule 21); the rest of the header (`@HD`,
    `@RG`, `@PG`, `@CO`, and `@SQ` tags beyond name and length) is available
    out of band (RFC 0001 rule 22).
24. **1-based output.** When the caller asks for 1-based closed output (RFC 0001
    rule 4), `start`, `thick_start`, `start1` and `start2` are incremented and
    labeled `"1"`; `end` columns are unchanged; `block_starts` and `peak` are
    unchanged.

### Tilings

25. **Tiling.** A **tiling** is an interval table (rules 1–3, without
    `strand`) whose rows partition each contig: for every contig in the
    table, the rows on it cover `[0, length)` in order, with neither gap nor
    overlap, and all rows but the last on a contig have the same width. The
    last row is truncated at the contig length, never dropped or padded. Rows
    are in contig order (RFC 0001 rule 8), then by `start`, so a row's number
    identifies its tile. The tile width is `end − start` of any row that is
    not the last on its contig; no producer declares it. A tiling is fully
    determined by its contigs and width, so a producer MAY omit it and a
    consumer that knows both MAY reconstruct it. A tiling is a constraint on
    an interval table, not a separate schema; it carries `composeq:schema`
    `interval/0.1` like any other. Rasterization (RFC 0009) uses a tiling as
    its `reference` grid, and a signal table (RFC 0004) whose rows form a
    tiling is dense over the genome.

### Metadata

25. Producers SHOULD set `composeq:schema` to `interval/0.1`, and SHOULD set
    `composeq:contigs` when the source declares its reference sequences (a
    bigBed chromosome tree, an interval_list `@SQ` header, or a contig list
    supplied by the caller; RFC 0001 rule 21). This RFC defines no metadata
    key of its own. The declaration a producer typed columns from (a named
    schema of rule 17, a caller's declaration, a bigBed's autoSql) is not
    recorded in metadata: everything a consumer needs from it is already in
    the column names and types (RFC 0001 rule 20), and the declaration itself
    is a fact about the source that a producer SHOULD make available out of
    band (RFC 0001 rule 22), alongside the track lines and autoSql text of
    this RFC's rules 21 and 22.

## Rationale and alternatives

**`snake_case` names rather than UCSC's camelCase.** UCSC names are the source
vocabulary, which RFC 0001 rule 19 preserves for keys like SAM tags. But BED
column names are not keys in the data: BED text has no header, and the same
field is `itemRgb` in the FAQ and `reserved` in `bedAsDef`, `blockStarts` in
one and `chromStarts` in the other. Fixing the names to this RFC's spelling
makes a bigBed and its BED text read the same, which no reader surveyed
achieves today. The cost is a rename for oxbow, polars-bio and bioframe users.

**Blocks as lists, `item_rgb` as three bytes.** RFC 0001 rule 17 requires
undoing an encoding that needs only the field itself: a comma-joined list to a
list, a color triple to three integers. oxbow already does both; rtracklayer
does the equivalent in R. Keeping strings (datafusion-bio-formats, pyranges,
duckhts) pushes the parse to every consumer.

**`block_starts` relative to `start`.** The file stores offsets; making them
absolute would need `start` (a second field), which crosses rule 17's line, and
would make the column a position column that changes with the convention.
rtracklayer also keeps blocks relative.

**No `block_count` column.** It is the length of `block_sizes`. RFC 0002 left
out ADAM's derived `length` for the same reason. The cost is one
`list_length()` call for anyone who wants the count.

**`score` as an integer.** BEDv1 defines it as an integer in 0–1000. The
alternatives are a float (rtracklayer, ADAM, and what MACS and bioframe accept)
or a string (bedtools, duckhts). A float column would accept every file but
would make the 0–1000 display score, which is the field's defined meaning, look
like a measurement; a string defers parsing. The rule 13 escape (declare
`score` as `float`) covers files with float scores without changing the
default. `Int64` over `UInt16` because files use negative and large scores, and
because `Int64` is the position type already recommended by RFC 0001 rule 7.

**`0` in `item_rgb` as null.** BEDv1 defines `0` as uninformative, which RFC
0001 rule 11 turns into null. oxbow emits `[0, 0, 0]`, which is black and
indistinguishable from a feature colored black. rtracklayer's NA is the
precedent followed here.

**`score` `0` and `thick_start == start` stay values.** BEDv1 also lists these
as uninformative, but both are inside the field's domain and are often
informative (a score of 0, a feature that is thick throughout). A null would
destroy the value for the sake of a placeholder that cannot be recognized.

**Typed extension columns at the top level.** RFC 0001 rule 15 prefers a
nested struct so that top-level columns do not depend on the file. BED columns
already depend on the file (BED3 vs BED12), the fields are positional so there
is no key to collide with, and `peaks.signal_value` would be the common query
for every ENCODE file. Nesting would cost more than it protects. The RFC still
requires the set to be fixed before the first batch.

**`rest` as a list of strings, not a tab-joined string.** oxbow and
datafusion-bio-formats keep one string. A list is the natural value (RFC 0001
rule 17): the fields are already delimited and need no second parse. A string
is what bigBed stores and is cheaper to emit; this is flagged below.

**narrowPeak `-1` kept.** Every tool surveyed keeps it (rtracklayer, ADAM,
ENCODE's own definitions). RFC 0001 rule 11 settles this: ENCODE's autoSql
describes `-1` as a convention, not as a type-level "no value". Turning it to
null is a derived representation.

**Tilings as a constraint, not a schema.** A table of uniform bins is an
interval table whose rows satisfy a predicate, and cooler, bioframe
`binnify` and deepTools all produce it as plain `chrom, start, end`. Naming
the constraint lets RFC 0009 and RFC 0004 refer to it without a second schema
or a `bins` type. The last tile is truncated rather than dropped (clodius
bigWig tiles) or padded (multivec) because truncation is the only choice that
keeps `end − start` equal to the number of bases a tile covers, which the
`mean0` and `coverage` statistics of RFC 0004 divide by. Row number as the
tile's identity follows from the ordering rule, as it does for cooler's
implicit bin id.

**BEDPE flat, not a struct per side.** Every BEDPE reader is flat (bedtools,
bioframe), and GIQL and bioframe operate on flat columns with `cols1`/`cols2`.
A `Struct<chrom, start, end, strand>` per side would be the first nested
interval in Arrow; it belongs with the extension-type idea in RFC 0001's future
possibilities. The `1`/`2` suffix is what RFC 0001 rule 2 prescribes for a
set of loci, and what the file format uses; polars-bio's `_1`/`_2` is a join
convention.

**Doing nothing.** Each member project keeps its own BED12 names and types,
narrowPeak stays a user-side column list, and bigBed and BED text continue to
read differently in the same library.

## Prior art

Checked against source code and specifications on 2026-11-17. The precedents
this RFC follows and departs from:

- **BEDv1 (hts-specs)** defines the twelve fields, the 0–1000 score, the
  uninformative values, and says custom fields should be int64, uint64,
  float64, character, string or comma lists of those. autoSql is named as one
  way to declare them. This RFC follows its field semantics and placeholder
  list, except for `score` `0` and the thick bounds (see Rationale).
- **UCSC autoSql** is the only typing language in use. `bedAsDef` names column
  9 `reserved` and column 12 `chromStarts`; both oxbow and datafusion-bio-formats
  parse `.as` with bigtools. This RFC uses oxbow's type mapping and overrides
  the names of the first twelve fields.
- **oxbow** is the only reader that parses blocks and colors (`List<Int64>`,
  `FixedSizeList<UInt8, 3>`), and the model for this RFC's standard columns. It
  differs in camelCase names, `UInt16` score, `[0,0,0]` for color `0`, a
  `block_count` column, `UInt32` positions and strings for `.` in bigBed, and
  null for parse failures in custom fields.
- **datafusion-bio-formats** reads BED3–6 with `UInt32` positions and a
  bounds-checked `UInt16` score; its bigBed reader widens all autoSql integers
  to 64 bits and leaves arrays as strings.
- **Exon** used `snake_case` (`thick_start`, `block_sizes`), as this RFC does,
  but emitted 1-based starts without saying so.
- **rtracklayer** is the closest precedent for the value mapping: `.` to NA,
  blocks relative to the feature, color `0` to NA, narrowPeak `-1` kept.
- **bioframe** names the ENCODE columns `fc`, `-log10p`, `-log10q`,
  `relSummit`; ENCODE's own names are `signalValue`, `pValue`, `qValue`,
  `peak`. This RFC uses `snake_case` forms of ENCODE's names.
- **bedtools** defines BEDPE and its `.`/`-1` placeholders.
- **htsjdk** defines interval_list as 1-based closed with a required `@SQ`
  header and no `.` strand.
- **ADAM** put every BED field beyond six into a string map. GRanges and Hail
  attach the reference to the type; RFC 0001's `composeq:contigs` (rule 21)
  is the nearest equivalent here.

## Migration

- **oxbow:**
  - rename `thickStart`, `thickEnd`, `itemRgb`, `blockSizes`, `blockStarts` to
    the `snake_case` names, and `reserved`/`chromStarts` from autoSql to
    `item_rgb`/`block_starts`;
  - emit `Int64` positions and blocks from bigBed (currently `UInt32`), and a
    dictionary `chrom` from the chromosome tree;
  - map `.` to null in bigBed `strand` and in typed extension columns, and
    unpack `reserved` into `item_rgb`;
  - emit null for color `0`, and `Int64` for `score`;
  - drop `block_count` (or keep it as an opt-in extra column);
  - report errors instead of null for custom numeric values that fail to parse;
  - add the named schemas and a BEDPE reader. Its `strand`
    `Dictionary<UInt8, Utf8>` is already a conformant physical type (RFC 0001
    rule 9) and can stay.

  These are breaking changes and need a matching version bump.
- **datafusion-bio-formats / polars-bio:**
  - make 0-based half-open the default in polars-bio (RFC 0001's main migration
    item) and label position columns;
  - `UInt32` positions stay conformant (RFC 0001 rule 7) but cannot hold the
    null-free BEDPE `-1` conversion or chromosomes over 4 Gb; `Int64` is
    recommended;
  - extend the BED reader past BED6 with the standard column types, and parse
    bigBed arrays into lists;
  - align the autoSql mapping with rule 15 (currently widened to 64 bits);
  - replace polars-bio's camelCase `SCHEMAS` names with this RFC's.
- **bioframe / GIQL:** the core columns already match and nothing in either
  operates on BED12 fields. bioframe's `SCHEMAS` names for narrowPeak differ
  from rule 17 and could add an alias.
- **Existing Parquet files** written by oxbow keep camelCase names and
  unlabeled positions; a rename is enough for the names, and the convention is
  whatever the producer used.

## Conformance

The suite provides input files and expected Arrow IPC output, plus the checks
RFC 0001's Conformance section lists for position, strand and placeholder
handling. Fixtures (TBD, to be generated):

- BED3, BED6 and BED12 files; BED12 with trailing commas in block lists, with
  a single block, and with `blockCount` disagreeing with the lists (error)
- `.` in `name`, `score` and `strand` (null); `0` in `item_rgb` (null); a
  packed single-integer color (error); `R,G,B` out of range (error)
- `score` of `0`, `1000`, `2000` and `-5` (values); `3.5` (error unless
  declared float)
- `thick_start == start` and `thick_end == end` (values)
- `end < start` (error); `start == end` (a value)
- a BED6+4 narrowPeak with `-1` in `p_value`, `q_value` and `peak` (kept),
  read under the `narrowPeak` name and under an equivalent caller declaration
  (identical output); broadPeak and gappedPeak
- BED6+3 read as `bed6+` (`rest` of three elements) and as `bed6+3` (three
  string columns); an empty custom field (null in a typed column, `""` in
  `rest`)
- a bigBed built from the BED12 fixture with `bedToBigBed` and no `.as`:
  identical output to the text fixture, up to the `chrom` dictionary and
  `composeq:contigs`; the same with a custom `.as` exercising every row of the
  rule 15 table
- a bigBed whose `.as` is `bigNarrowPeak.as`, matching the text narrowPeak
  fixture
- BEDPE with and without the optional columns; one side `.`/`-1` (null); both
  sides unknown (error)
- interval_list with a zero-length interval, read 0-based (`start == end`) and
  1-based (`start == end + 1`); `.` strand (error)
- the same BED read in both conventions: `start`, `thick_start` differ by
  one, `end`, `thick_end`, `block_starts` identical
- a file with no records (zero rows, correct schema); a position past
  2³¹ − 1 (exact in `Int64`)
- A tiling of a 25-base contig at width 10 gives `[0,10)`, `[10,20)`,
  `[20,25)`; two contigs give row numbers that continue across them; a table
  with a gap, an overlap or a padded last row is not a tiling.


## What would make this a mistake

- **Users keep UCSC names.** If most consumers rename `thick_start` back to
  `thickStart` to match UCSC tables, tutorials and bioframe, the rename bought
  friction and nothing else.
- **The declaration requirement is too awkward for BED*n*+*m*.** If the common
  case is "read this BED file with whatever columns it has" and users find
  `rest` useless, producers will scan the first lines and invent types anyway,
  which is what RFC 0001 rule 15 tried to make explicit.
- **Float scores are common enough** that the integer default errors on a
  large share of real files, and every reader grows a "score as float" option
  that becomes the default.
- **Null for color `0` is wrong** because downstream tools (genome browsers,
  writers) need a color for every feature and fill the null with black anyway.
- **Flat BEDPE is a dead end** once the slicing and join kernels want to treat
  an interval as one value; an extension type arrives and BEDPE has to be
  re-specified around it.
- **A decoded `-1`** turns out to be what everyone wants, and the base schema
  should have mapped the ENCODE sentinels to null after all.

## Unresolved questions

1. **`score` type.** Integer with `Int64` recommended (rule 7), or `Float64`
   to accept every file without a declaration? Should `UInt16` be the
   recommended physical type instead, to match oxbow and datafusion-bio-formats?
2. **`block_count`.** Drop it (rule 5) or keep it as a standard column for
   compatibility with oxbow and UCSC tables?
3. **Color `0`.** Null (rule 9) or `[0, 0, 0]` as oxbow emits today? Should a
   packed integer color be unpacked (as rule 22 does for bigBed `reserved`)
   rather than rejected in BED text?
4. **`rest` type.** `List<Utf8>` (rule 12) or the tab-joined `Utf8` that oxbow,
   datafusion-bio-formats and bigBed itself use?
5. **`.` in typed string extension columns.** Rule 16 maps it to null for every
   type; oxbow keeps `.` for strings. Is a literal `.` string value ever
   meaningful?
6. **autoSql integer widths.** Rule 15 keeps the declared width; datafusion-bio-formats
   widens to 64 bits. Does RFC 0001 rule 16's argument (one width per field)
   apply when the width is declared in the header?
7. **Top-level extension columns** depart from RFC 0001 rule 15's SHOULD. Is
   the positional-fields argument enough, or should `narrowPeak` nest its four
   columns in a `fields` struct for consistency with VCF `info`?
8. **BEDPE null loci** (rule 20). Null in `start1` means a `UInt32` producer
   cannot represent an unknown side. Should the `-1` be kept as a value
   instead, as a community convention under RFC 0001 rule 11?
9. **Named-schema names.** `narrowPeak` (ENCODE's spelling) or `narrow_peak`?
10. **bedDetail, bedRnaElements and other UCSC `bedN+M` variants:** add them as
    named schemas now, or leave them to callers?

## Future possibilities

- **An interval extension type** or a table-level key naming the interval
  columns (RFC 0001 future possibilities), which would give BEDPE a
  struct-per-side representation and let GIQL find `chrom1`/`start1`/`end1`
  without configuration.
- **Writers.** A BED writer from this schema (`item_rgb` null → `0`, null
  `name` → `.`, 1-based → 0-based) and a bigBed writer that derives an autoSql
  declaration from the Arrow schema by inverting the rule 15 table.
- **Decoded sentinels.** A derived representation that maps narrowPeak's `-1`
  to null, and that resolves `block_starts` to absolute positions.
- **bedGraph** as the interval form of signal, in RFC 0004, which is this
  schema's BED3 plus a `value` column.
- **Track and browser lines**, autoSql declarations and UCSC `trackDb`
  metadata: the shape in which a producer exposes them out of band (RFC 0001
  rule 22), once a later RFC settles how side channels are exposed.
- **Relaxed decoding** (RFC 0001 future possibilities), under which a bad
  custom field becomes null with the output marked as relaxed.
