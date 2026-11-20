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

Define one Arrow schema, **Interval 0.1**, for a genomic interval with
properties: the locus columns of RFC 0001 (`chrom`, `start`, `end`, and
`strand` when the record has one), an optional `name`, and any number of
typed **attribute columns** whose set is declared before the first batch. The
type is minimal on purpose: it is what a BED file, a bigBed, a peak call, a
bioframe or GIQL table and a tiling of the genome have in common, and it does
not depend on any of them. BED and its relatives are then **mappings** onto
this type: each BED column becomes an attribute with a fixed `snake_case` name
and a natural Arrow type (`item_rgb` as three unsigned bytes, blocks as lists
of offsets), the ENCODE peak formats are named attribute sets, and interval_list
is converted from 1-based. A record that is a pair of loci (BEDPE) uses the
`1`/`2` suffixes of RFC 0001 rule 2. The contract is the Arrow stream; storage
is out of scope.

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

This RFC specifies the interval type: its columns, their logical types and
nullability, and how attribute columns are declared. It then specifies how
BED3 through BED12, BED*n*+ and BED*n*+*m* text, bigBed, the ENCODE peak
formats (narrowPeak, broadPeak, gappedPeak), BEDPE and Picard interval_list map
onto it, one row per record. Any source of intervals (a
UCSC table dump, an ENCODE download, a bioframe or GIQL table) MAY produce the
type directly, keeping the meaning of each column. bedGraph and bigWig are
signal formats (RFC 0004); GFF and GTF are feature annotations (RFC 0007).
Region queries return the same columns as whole-file reads; the semantics of
the query are out of scope.

### The interval type

| Column   | Logical type | Nullable | Meaning |
| -------- | ------------ | -------- | ------- |
| `chrom`  | string       | no       | reference sequence (RFC 0001 rule 7) |
| `start`  | integer      | no       | first base, 0-based (RFC 0001 rules 3–4) |
| `end`    | integer      | no       | one past the last base |
| `strand` | string       | yes      | `+`, `-`, `?`; null when unstranded (RFC 0001 rule 8); present when the source has it |
| `name`   | string       | yes      | an identifier for the record; present when the source has it |
| *attributes* … | declared | declared | any further property of the interval (rule 5) |

1. **Locus.** Every record has `chrom`, `start` and `end`, non-null, and has
   `strand` when the source carries one. Names, coordinate convention, labels
   and logical types follow RFC 0001 rules 1, 3–4 and 6–8: `start` and `end`
   carry `composeq:base`, positions SHOULD be `Int64`, and `strand` keeps `?`
   distinct from null.

2. **Degenerate intervals.** `start == end` is allowed (an insertion point). A
   producer MUST report an error for `end < start` in the canonical
   convention and MUST NOT silently swap or drop the record.

3. **Chromosome dictionary.** A producer MAY emit `chrom` as a `Dictionary`
   (RFC 0001 rule 7). The caller chooses the order, so that tables it means
   to join share one dictionary; a source's own declaration (a bigBed
   chromosome tree, an interval_list `@SQ` header) is one order a producer
   can offer, not the default.

4. **Name.** `name` is a string that identifies the record within its source.
   It has no uniqueness guarantee. A source that has no name field has no
   `name` column.

5. **Attributes.** Any other property of an interval is an **attribute
   column**: a typed, top-level column named per RFC 0001 rule 14. The set of
   attribute columns and their types MUST be fixed before the first batch,
   from one of: the source's own declaration (bigBed autoSql), a named
   attribute set of this RFC (rule 12), or a declaration by the caller. Attribute
   columns are top-level rather than nested because their set is declared, not
   discovered from the file, so no file can introduce a name that collides
   with a core column (RFC 0001 rule 13); a declared name equal to a core
   column name is an error. A value that does not parse as the declared type
   is an error (RFC 0001 rule 11). A producer MAY emit only a subset of the
   columns a source has, and consumers MUST look columns up by name.

6. **Positions and offsets among attributes.** An attribute that names a base
   on the reference (a thick-region bound, a summit position) is a position
   column: it carries `composeq:base` and follows the record's convention. An
   attribute that is an offset relative to `start` (a block start, a peak
   offset) is not a position: it carries no label and does not change when
   the record is emitted in another convention. A declaration MUST say which
   of the two an integer attribute is when it is either; the mappings below
   say so for the fields they define.

7. **Sub-intervals.** An interval whose locus has structure (the exons of a
   transcript, the blocks of a BED12 record) represents it as two attributes,
   `block_starts` and `block_sizes`, lists of integers of equal length,
   `block_starts` being offsets from `start` (rule 6), ordered by start,
   elements non-null, each block within `[start, end)`. This is the
   representation RFC 0001 notes under its locus columns; a schema MAY choose
   another (RFC 0007's child rows), but an interval table uses this one.

8. **Catch-all.** A producer that does not type every field of its source
   MAY keep the untyped remainder in a column `rest` of logical type
   list<string>, one element per field in source order (RFC 0001 rule 13). An
   empty field is `""`, not null. A field neither typed nor kept in `rest`
   is not in the stream.

### Sets of loci (BEDPE)

9. **Columns.** A BEDPE record is a set of two loci in the sense of RFC 0001
    rule 2: `chrom1`, `start1`, `end1`, `chrom2`, `start2`, `end2`, then
    optionally `name`, `score`, `strand1`, `strand2`, then attributes under
    rules 5–8 and 12. Every locus column carries the `1`/`2` suffix and the bare names
    do not appear. The locus columns have the types and labels of rule 1. This
    RFC gives the two slots no meaning beyond their order in the source: a
    producer MUST keep them as the source has them and MUST NOT reorder or
    canonicalize them. What the slots mean (a symmetric contact, a fragment's
    two ends, a capture's bait and prey) is the data's, and a schema built on
    BEDPE may fix it.

10. **Unknown loci.** bedtools defines `.` for an unknown chromosome and `-1`
    for an unknown start or end. These are format-defined placeholders, so a
    producer MUST emit null for them, on either side independently. A record
    whose two sides are both unknown is kept, with both null (TBD: bedtools
    `pairToBed` emits such records for unmapped pairs).

### Tilings

11. **Tiling.** A **tiling** is an interval table (rules 1–2, without
    `strand`) whose rows partition each contig: for every contig in the
    table, the rows on it cover `[0, length)` in order, with neither gap nor
    overlap, and all rows but the last on a contig have the same width. The
    last row is truncated at the contig length, never dropped or padded. Rows
    are in contig order (RFC 0001 rule 7), then by `start`, so a row's number
    identifies its tile. The tile width is `end − start` of any row that is
    not the last on its contig; no producer declares it. A tiling is fully
    determined by its contigs and width, so a producer MAY omit it and a
    consumer that knows both MAY reconstruct it. A tiling is a constraint on
    an interval table, not a separate schema; it carries `composeq:schema`
    `interval/0.1` like any other. Rasterization (RFC 0009) uses a tiling as
    its `reference` grid, and a signal table (RFC 0004) whose rows form a
    tiling is dense over the genome.

### Named attribute sets

12. A producer SHOULD accept these names as declarations. Each names the
   attribute columns, in source order, that follow the locus, `name` and the
   standard BED attributes of rule 14 (through `score` for BED6 bases and
   through the blocks for BED12), with the types of their ENCODE autoSql
   definitions.

   | Name         | Base  | Attribute columns |
   | ------------ | ----- | ----------------- |
   | `narrowPeak` | BED6  | `signal_value Float32`, `p_value Float32`, `q_value Float32`, `peak Int32` (an offset, rule 6) |
   | `broadPeak`  | BED6  | `signal_value Float32`, `p_value Float32`, `q_value Float32` |
   | `gappedPeak` | BED12 | `signal_value Float32`, `p_value Float32`, `q_value Float32` |
   | `bedpe`      | —     | see rule 9 |

   `p_value` and `q_value` are −log10 values. `-1` in `p_value`, `q_value`
   and `peak` is a community convention for "unused" and MUST be kept as `-1`
   (RFC 0001 rule 10). A producer SHOULD also accept the plain forms
   `bed3`…`bed12`, `bedN+` (standard attributes plus `rest`) and `bedN+M`
   (`M` untyped string attributes named `field1`…`fieldM`, TBD).

### Mapping from BED

The BED formats are one family of sources for the interval type. These rules
say how each BED column becomes a column of the type; they bind producers
reading BED and nothing else.

13. **Text.** Fields are tab-separated. A producer MAY accept runs of spaces
    as separators but MUST then reject empty fields, since they cannot be told
    apart. Lines starting with `#` are comments; `browser` and `track` lines
    are skipped and SHOULD be available out of band (RFC 0001 rule 16). The
    number of standard columns is given by the declaration, not inferred from
    the first line; a line with fewer fields than declared is an error.

14. **Standard columns.** BED's first twelve columns map to these columns of
    the type, under these names whatever the source calls them (UCSC's
    `chromStart`/`chromEnd`, autoSql's `reserved` and `chromStarts`, Exon's
    `color`):

    | BED col | Column         | Logical type   | Nullable | Mapping |
    | ------- | -------------- | -------------- | -------- | ------- |
    | 1–3     | `chrom`, `start`, `end` | (rule 1) | no | as written; the text is 0-based half-open |
    | 4       | `name`         | string         | yes      | `.` → null |
    | 5       | `score`        | integer        | yes      | `.` → null; `0` is a value; rule 15 |
    | 6       | `strand`       | string         | yes      | `.` → null; `+`, `-` kept |
    | 7, 8    | `thick_start`, `thick_end` | integer | yes | position columns (rule 6); a value equal to `start`/`end` is a value |
    | 9       | `item_rgb`     | list<uint8>[3] | yes      | `r,g,b` → three bytes; `0` → null (rule 16) |
    | 10      | —              |                |          | `blockCount` has no column; it is the length of `block_sizes` |
    | 11, 12  | `block_sizes`, `block_starts` | list<integer> | yes | rule 7; rule 17 |

    A producer emits the standard columns the source has (BED6 gives the first
    six) and MAY emit one the source lacks, as all null, when the caller asks.

15. **Score.** `score` has the logical type integer; producers SHOULD emit
    `Int64`. BEDv1 restricts the range to 0–1000, but producers MUST NOT
    reject values outside it, because files in the wild do not respect it. A
    value that is not an integer (`3.5`) is an error unless the caller has
    declared `score` with another type.

16. **Color.** `item_rgb` is `FixedSizeList<UInt8, 3>` in the order red,
    green, blue. BEDv1 defines `0` as the uninformative value, so producers
    MUST emit null for it. A single integer other than `0` is a packed color
    (`r << 16 | g << 8 | b`), which UCSC writes in bigBed's `reserved` field
    and accepts in text; a producer MUST unpack it (TBD: whether to reject it
    in text). Any other value that is not three integers in 0–255 is an error.

17. **Blocks.** `block_starts` are offsets from `start` as written. Producers
    MUST report an error when the two lists differ in length, when either
    differs from `blockCount`, or when a trailing comma is followed by a
    non-empty element. A single trailing comma is allowed, as BEDv1 permits.
    Physical types: `List` or `LargeList` over an integer type (RFC 0001 rule
    6); producers SHOULD use `List<Int64>`.

18. **Columns beyond BED12 and `.`.** Fields beyond the standard columns are
    attributes (rule 5) typed from an autoSql declaration, a named set (rule
    12) or the caller, or else kept in `rest` (rule 8). In a typed attribute of
    non-string type, an empty field and the literal `.` map to null; in a
    string attribute they are values, since `.` can be a string, unless the
    declaration says `.` is null for that column (TBD).

19. **autoSql.** A producer that types attributes from autoSql MUST use this
    mapping, which is oxbow's:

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

    A name from autoSql keeps its spelling (source vocabulary, RFC 0001 rule
    14), except that the first twelve fields of a declaration matching UCSC's
    `bedAsDef` are the standard columns of rule 14. `object`, `table` and
    `simple` composites are not supported; a producer MUST report an error for
    them (TBD).

20. **bigBed.** `chrom`, `start`, `end` come from the record's chromosome id
    and `u32` positions; the `rest` string is split on tabs and typed by the
    file's autoSql (rule 19) or kept as `rest`. The chromosome tree gives
    `composeq:contigs` (RFC 0001 rule 16) and the `chrom` dictionary (rule 3);
    the autoSql text is available out of band (RFC 0001 rule 16).

21. **interval_list.** The five fields are contig, 1-based closed start,
    1-based closed end, strand and name. A producer emits `start = start − 1`
    and `end = end`, labeled `"0"`/`"1"`; a zero-length interval written as
    `start = end + 1` becomes `start == end`. Strand is `+` or `-` and never
    null; htsjdk rejects `.`, and so does a producer. The `@SQ` lines give
    `composeq:contigs` (RFC 0001 rule 16); the rest of the header is available
    out of band (RFC 0001 rule 16).

22. **1-based output.** When the caller asks for 1-based closed output (RFC
    0001 rule 4), every position column (`start`, `thick_start`, `start1`,
    `start2`, and any position attribute under rule 6) is incremented and
    labeled `"1"`; `end` columns and offsets are unchanged.

### Metadata

23. Producers SHOULD set `composeq:schema` to `interval/0.1`, and SHOULD set
    `composeq:contigs` when the source declares its reference sequences or the
    caller supplies a contig list (RFC 0001 rule 16). This RFC defines no
    metadata key of its own. The declaration a producer typed attributes from
    is not recorded in metadata: everything a consumer needs from it is in the
    column names and types (RFC 0001 rule 16), and the declaration itself, the
    track lines and the autoSql text are facts about the source that a producer
    SHOULD make available out of band (RFC 0001 rule 16).

## Rationale and alternatives

**`snake_case` names rather than UCSC's camelCase.** UCSC names are the source
vocabulary, which RFC 0001 rule 14 preserves for keys like SAM tags. But BED
column names are not keys in the data: BED text has no header, and the same
field is `itemRgb` in the FAQ and `reserved` in `bedAsDef`, `blockStarts` in
one and `chromStarts` in the other. Fixing the names to this RFC's spelling
makes a bigBed and its BED text read the same, which no reader surveyed
achieves today. The cost is a rename for oxbow, polars-bio and bioframe users.

**Blocks as lists, `item_rgb` as three bytes.** RFC 0001, Scope requires
undoing an encoding that needs only the field itself: a comma-joined list to a
list, a color triple to three integers. oxbow already does both; rtracklayer
does the equivalent in R. Keeping strings (datafusion-bio-formats, pyranges,
duckhts) pushes the parse to every consumer.

**`block_starts` relative to `start`.** The file stores offsets; making them
absolute would need `start` (a second field), which crosses RFC 0001, Scope's line, and
would make the column a position column that changes with the convention.
rtracklayer also keeps blocks relative.

**No `block_count` column.** It is the length of `block_sizes`. RFC 0002 left
out ADAM's derived `length` for the same reason. The cost is one
`list_length()` call for anyone who wants the count.

**`score` as an integer.** BEDv1 defines it as an integer in 0–1000. The
alternatives are a float (rtracklayer, ADAM, and what MACS and bioframe accept)
or a string (bedtools, duckhts). A float column would accept every file but
would make the 0–1000 display score, which is the field's defined meaning, look
like a measurement; a string defers parsing. The rule 15 escape (declare
`score` as `float`) covers files with float scores without changing the
default. `Int64` over `UInt16` because files use negative and large scores, and
because `Int64` is the position type already recommended by RFC 0001 rule 6.

**`0` in `item_rgb` as null.** BEDv1 defines `0` as uninformative, which RFC
0001 rule 10 turns into null. oxbow emits `[0, 0, 0]`, which is black and
indistinguishable from a feature colored black. rtracklayer's NA is the
precedent followed here.

**`score` `0` and `thick_start == start` stay values.** BEDv1 also lists these
as uninformative, but both are inside the field's domain and are often
informative (a score of 0, a feature that is thick throughout). A null would
destroy the value for the sake of a placeholder that cannot be recognized.

**A minimal type with BED as a mapping.** An earlier draft was organized
around BED's twelve positional columns, so BED's accidents (column order, `.`,
packed colors, `blockCount`, the 0–1000 score range, `reserved`) became schema
content, and a table that was not BED12 had to pretend to be. The interval type
is what every source of intervals shares: a locus, an optional name, and
declared attributes. Everything BED-specific is a mapping rule that binds only
a producer reading BED, as RFC 0002's header rules bind only FASTA and FASTQ
readers. Two things stay in the type rather than the mapping because they are
about intervals, not about BED: the distinction between a position attribute
and an offset attribute (rule 6), which no Arrow type expresses and every
coordinate conversion needs, and blocks as the representation of a structured
locus (rule 7), which RFC 0001 points at.

**Attribute columns at the top level.** RFC 0001 rule 13 prefers a nested
struct so that top-level columns do not depend on the file, and permits the
top level when the set is fixed by a declaration rather than discovered. BED
attributes are the second case: their set is declared before the first batch,
and no file can introduce a colliding name. Nesting `signal_value` under a
struct would serve no purpose that the declaration does not already serve.

**`rest` as a list of strings, not a tab-joined string.** oxbow and
datafusion-bio-formats keep one string. A list is the natural value (RFC 0001
rule 16): the fields are already delimited and need no second parse. A string
is what bigBed stores and is cheaper to emit; this is flagged below.

**narrowPeak `-1` kept.** Every tool surveyed keeps it (rtracklayer, ADAM,
ENCODE's own definitions). RFC 0001 rule 10 settles this: ENCODE's autoSql
describes `-1` as a convention, not as a type-level "no value". Turning it to
null is a derived representation.

**Tilings as a constraint, not a schema.** A table of uniform bins is an
interval table whose rows satisfy a predicate, and cooler, bioframe
`binnify` and deepTools all produce it as plain `chrom, start, end`. Naming
the constraint lets RFC 0009 and RFC 0004 refer to it without a second schema
or a `bins` type. The last tile is truncated rather than dropped (clodius
bigWig tiles) or padded (multivec) because truncation is the only choice that
keeps `end − start` equal to the number of bases a tile covers, which the
`mean0` and `coverage_frac` statistics of RFC 0009 divide by. Row number as the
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
  attach the reference to the type; RFC 0001's `composeq:contigs` (its rule 16)
  is the nearest equivalent here.

## Migration

- **oxbow:**
  - rename `thickStart`, `thickEnd`, `itemRgb`, `blockSizes`, `blockStarts` to
    the `snake_case` names, and `reserved`/`chromStarts` from autoSql to
    `item_rgb`/`block_starts`;
  - emit `Int64` positions and blocks from bigBed (currently `UInt32`), and
    offer a dictionary `chrom` in a caller-chosen order;
  - map `.` to null in bigBed `strand` and in non-string attributes, and
    unpack `reserved` into `item_rgb`;
  - emit null for color `0`, and `Int64` for `score`;
  - drop `block_count` (or keep it as an opt-in extra column);
  - report errors instead of null for custom numeric values that fail to parse;
  - add the named attribute sets and a BEDPE reader. Its `strand`
    `Dictionary<UInt8, Utf8>` is already a conformant physical type (RFC 0001
    rule 9) and can stay.

  These are breaking changes and need a matching version bump.
- **datafusion-bio-formats / polars-bio:**
  - make 0-based half-open the default in polars-bio (RFC 0001's main migration
    item) and label position columns;
  - `UInt32` positions stay conformant (RFC 0001 rule 6) but cannot hold the
    null-free BEDPE `-1` conversion or chromosomes over 4 Gb; `Int64` is
    recommended;
  - extend the BED reader past BED6 with the standard columns of rule 14, and parse
    bigBed arrays into lists;
  - align the autoSql mapping with rule 19 (currently widened to 64 bits);
  - replace polars-bio's camelCase `SCHEMAS` names with this RFC's.
- **bioframe / GIQL:** the core columns already match and nothing in either
  operates on BED12 attributes. bioframe's `SCHEMAS` names for narrowPeak differ
  from rule 12 and could add an alias.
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
  packed single-integer color (unpacked); `R,G,B` out of range (error)
- `score` of `0`, `1000`, `2000` and `-5` (values); `3.5` (error unless
  declared float)
- `thick_start == start` and `thick_end == end` (values)
- `end < start` (error); `start == end` (a value)
- a BED6+4 narrowPeak with `-1` in `p_value`, `q_value` and `peak` (kept),
  read under the `narrowPeak` name and under an equivalent caller declaration
  (identical output); broadPeak and gappedPeak
- BED6+3 read as `bed6+` (`rest` of three elements) and as `bed6+3` (three
  string columns); an empty custom field (null in a non-string attribute,
  `""` in a string attribute and in `rest`); `.` in a string attribute (kept)
- a bigBed built from the BED12 fixture with `bedToBigBed` and no `.as`:
  identical output to the text fixture, up to the `chrom` dictionary and
  `composeq:contigs`; the same with a custom `.as` exercising every row of the
  rule 19 table
- a bigBed whose `.as` is `bigNarrowPeak.as`, matching the text narrowPeak
  fixture
- BEDPE with and without the optional columns; one side `.`/`-1` (null); both
  sides unknown (both null)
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
  which is what RFC 0001 rule 13 tried to make explicit.
- **Float scores are common enough** that the integer default errors on a
  large share of real files, and every reader grows a "score as float" option
  that becomes the default.
- **Null for color `0` is wrong** because downstream tools (genome browsers,
  writers) need a color for every feature and fill the null with black anyway.
- **Flat BEDPE is a dead end** once the slicing and join kernels want to treat
  an interval as one value; an extension type arrives and BEDPE has to be
  re-specified around it.
- **A decoded `-1`** turns out to be what everyone wants, and the schema
  should have mapped the ENCODE sentinels to null after all.

## Unresolved questions

1. **Packed colors in text** (rule 16). Unpack, as for bigBed `reserved`, or
   reject in BED text where UCSC's own tools tolerate it?
2. **`.` in string attributes** (rule 18). This draft keeps it as a value; a
   declaration may say otherwise per column. Is a per-column flag the right
   mechanism, or should `.` be null everywhere for uniformity?
3. **autoSql integer widths** (rule 19). This draft keeps the declared width;
   datafusion-bio-formats widens to 64 bits. Does RFC 0001 rule 13's argument
   (one width per field) apply when the width is declared in the header?
4. **BEDPE records with both sides unknown** (rule 10). Kept with both null,
   as drafted, or an error?
5. **`bedN+M` field names** (rule 12). `field1`…`fieldM`, or UCSC's
   convention?
6. **Named-set spelling** (rule 12). `narrowPeak` (ENCODE's) or `narrow_peak`?
7. **Other UCSC variants** (bedDetail, bedRnaElements). Add them as named
   sets now, or leave them to callers?

## Future possibilities

- **An interval extension type** or a table-level key naming the interval
  columns (RFC 0001 future possibilities), which would give BEDPE a
  struct-per-side representation and let GIQL find `chrom1`/`start1`/`end1`
  without configuration.
- **Writers.** A BED writer from this schema (`item_rgb` null → `0`, null
  `name` → `.`, 1-based → 0-based) and a bigBed writer that derives an autoSql
  declaration from the Arrow schema by inverting the rule 19 table.
- **Decoded sentinels.** A derived representation that maps narrowPeak's `-1`
  to null, and that resolves `block_starts` to absolute positions.
- **bedGraph** as the interval form of signal, in RFC 0004, which is this
  schema's BED3 plus a `value` column.
- **Track and browser lines**, autoSql declarations and UCSC `trackDb`
  metadata: the shape in which a producer exposes them out of band (RFC 0001
  rule 16), once a later RFC settles how side channels are exposed.
- **Relaxed decoding** (RFC 0001 future possibilities), under which a bad
  custom field becomes null with the output marked as relaxed.
