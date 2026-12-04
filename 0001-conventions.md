---
rfc: 1
authors: [Nezar Abdennur]
status: Draft
type: Schema
created: 2026-11-18
discussion:
supersedes:
---

# RFC 0001: Conventions shared by CompoSeq schemas

## Summary

We define the conventions shared by CompoSeq schema RFCs. They are:

- the canonical names of the columns that specify the location of genomic data
  records on reference sequences;
- the logical types of columns, and the physical Arrow types that fulfill those
  logical types;
- a canonical coordinate convention, and a method to declare an alternative
  convention;
- conventions around Arrow streams: batch size as an upper bound, lookup by
  name, list child names, and nullable flags;
- the semantics of null in nullable columns, and fill-in values when
  transferring numeric arrays to tensors;
- how fields that vary from source to source (SAM tags, VCF INFO, GFF
  attributes) are declared and typed;
- the naming style for columns;
- which facts go in the record batches, which hints to include in Arrow
  metadata, and what information should stay out of band.

The contract, as in every CompoSeq schema, is the Arrow stream.

## Motivation

Every CompoSeq schema answers the same questions: what to call the columns that
locate a record, which coordinate convention its positions use, which Arrow
types and data structures carry them, what null means, and how to hold fields
that vary from source to source. Member projects show drift today: naming the
reference sequence `rname`, `seqid` or `chrom` depending on the format, using
different integer types for positions, and defaulting to 0- or 1-based output.
Several readers turn a value they cannot parse into null, which then reads as
absent. SAM tags alone are represented six different ways. This RFC answers the
shared questions once, so that each schema RFC can cite the answers.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174.

### Scope

These conventions apply to every CompoSeq schema RFC, which cites this RFC. A
schema RFC MAY narrow a convention for its own columns, for example by requiring
one physical type. It MUST NOT contradict one.

This RFC defines no columns of its own beyond the locus columns, and no
operations. How engines combine tables, and how consumers check conventions when
they do, is out of scope.

A schema represents a value in an Arrow type natural to it rather than in the
form a source serializes it in. A representation that needs outside context, a
full pass over the input, or a normalization choice is a *derived
representation*: a separate operation.

### Locus columns

A single locus as defined here may have sub-intervals (BED12 blocks, exons, a
CIGAR's aligned segments). How a schema represents such parts is its own choice:
offsets relative to `start`, a list of operations, or child rows that name their
parent.

1. **Names.** A schema whose records lie on a reference sequence MUST name the
   columns that locate them `chrom`, `start`, `end` and, when the record has an
   orientation, `strand`. A schema whose records occupy a single position MAY
   name that column `pos` in place of `start` and `end`.

2. **Records with more than one locus.** A record at one locus that refers to
   another (an alignment and its mate) keeps the names of rule 1 for its own
   locus and prefixes them for the other with the relation (`mate_chrom`,
   `mate_start`); the schema RFC names the prefix. A record that maps to several
   loci, none of them primary (a BEDPE row, a Hi-C contact), suffixes every
   locus column with a 1-based slot index (`chrom1`, `start1`, …, `chrom2`, …)
   and uses no bare locus names. The schema RFC says what the slots mean,
   whether they are ordered, and how many there are. A record with a variable
   number of loci (a walk) is out of scope for this RFC (see Future
   possibilities).

### Coordinates

3. **Canonical convention.** Positions are **0-based** and intervals
   **half-open**: `start` is the 0-based index of the first base, `end` one past
   the last, `end − start` the length, and `start == end` an empty interval;
   `pos` is the 0-based index of the base. A position column with no
   `composeq:base` label (rule 4) is canonical.

4. **1-based output.** A producer MAY emit **1-based closed** positions when a
   caller asks, so that a data source can answer a query in the convention the
   query was written in: `start` is the 1-based index of the first base, `end`
   of the last, and an empty interval has `start == end + 1`. Positions in a
   stream are all canonical or all 1-based. The producer MUST then set the field
   metadata key `composeq:base` to `"1"` on every column that its schema RFC
   defines as a start or a single position, such as `start`, `pos`,
   `mate_start`, `start1` or `thick_start`. The producer MUST NOT shift or label
   any other column on its own, whatever its name. When the caller names
   another column as holding a start or a single position, such as a declared
   attribute, the producer MAY shift and label that column as well. `end` needs
   no label: the exclusive 0-based end
   and the inclusive 1-based end are the same number. Such output is for the caller
   at the point it asked: the label is lost at the first engine that drops
   metadata (rule 16), after which the data reads as canonical and is wrong by
   one. 1-based positions MUST NOT be written to a stored format: a producer
   whose output is a file emits canonical positions whatever the caller asked.
   An offset relative to another position (a BED12 block start) is not a
   position and is never labeled.

### Types

5. **Logical and physical types.** A schema RFC specifies each column's
   **logical** type (integer, string, list of integers) and names the Arrow
   **physical** types that may carry it. Conformance is to the logical type: two
   streams that differ only in which of the equivalent physical types they use
   are equivalent, and consumers MUST accept every physical type the schema RFC
   lists, except one the schema RFC marks as optional for consumers. `Utf8View`
   is optional for consumers wherever it is listed, in this RFC and in every
   schema RFC, because some Arrow implementations do not yet support it.
   Consumers SHOULD accept it.

6. **Positions** are integers: `Int32`, `UInt32` or `Int64`, all of which
   consumers MUST accept. Producers SHOULD emit `Int64` because some chromosomes
   are longer than `Int32` can address.

7. **`chrom`** is a string: `Utf8`, `LargeUtf8`, `Utf8View`, or a `Dictionary`
   with any index type over one of those. A producer that offers a `Dictionary`
   SHOULD let the caller choose the dictionary's order.

8. **`strand`** is a string restricted to `+`, `-` and `?`, with the physical
   types of rule 7. `?` means the record lives on a strand but which one is not
   known. Null means strand does not apply to the record, or was not recorded
   (`.` in BED and GFF, `*` in GRanges); a source with no strand information may
   give a whole column of nulls. Producers MUST NOT turn a `?` into a null.

9. **Floating-point values** keep the precision of the source where it has one
   (`Float32` for bigWig values and BCF `Float` fields); for a text source the
   schema RFC fixes the type.

### Null

10. **Semantics.** Null means that the value is absent in the source, and
    nothing else. Null MUST NOT be used to silently denote a parse failure or to
    denote a censored value.

    - A declared field absent from a record MUST be emitted as null.
    - For a scalar field, a source format's "no value" placeholder MUST
      translate to null when it lies outside the field's domain as defined by
      the source format (`.` in a number, `*` in a name, MAPQ 255 in a 0–254
      quality).
    - For a field that represents a collection of values (VCF ID and ALT, a GFF3
      `Parent` list, GFF column 9), a source format's "no value" placeholder
      SHOULD translate to an empty list, not a null, unless a schema RFC
      specifies otherwise.
    - If a "no value" placeholder is itself a valid value of the field
      (narrowPeak's `-1`, TLEN `0`) it MUST be kept, because it could represent
      data. Each schema RFC lists its formats' placeholders and says which case
      each is.

11. **Errors.** A producer that cannot parse, decode or represent a value in its
    declared type MUST fail with an error, never emit null or a substitute. A
    field of the source that no column of the stream declares MAY be dropped. A
    relaxed mode that turns such values into null is not defined by this RFC
    (see Future possibilities).

12. **Nulls at tensor hand-off.** A consumer that hands a numeric column to a
    tensor library, which cannot take nulls, MUST first write a fill into every
    null slot (in place when it owns the buffer, otherwise into a copy) and then
    drop the validity bitmap. A producer MAY suggest the fill in the field
    metadata key `composeq:fill` (a decimal number, `NaN`, `Inf` or `-Inf`,
    representable in the column's numeric type).

### Variable columns

13. **Variable columns.** A schema may have columns whose presence, names or
    types are not fixed by the schema but vary from one source to another (e.g.,
    SAM tags, VCF INFO and FORMAT keys, GFF attributes, BED columns past the
    standard ones). The variable columns a stream carries, and their types, MUST
    be fixed for the whole stream so that schemas match across batches. An
    open-ended set of related variable columns SHOULD be nested in one struct
    (`tags`, `info`, `attributes`) so that a source's other fields do not
    collide with the schema's columns. If a source format fixes the set of
    possible variable columns (as BED's standard columns), the layout MAY be
    flat.

    How a producer arrives at the declaration of variable columns is its own
    concern. Each schema RFC describes the types that a variable column may
    have. A schema RFC MAY further define the shape of an opt-in **remainder
    column** that gathers undeclared fields from the same locations in the
    source. A remainder column MUST hold only fields that no declared column
    holds. The remainder column is never null: its value is an empty container
    when nothing remains for a given record. Its name and shape are set by the
    schema RFC. It SHOULD mirror the layout of the variable columns it
    complements (top-level or nested). A producer MAY restrict a remainder column to the
    fields a caller selects, or to all but those; the fields left out are
    dropped (rule 11).

### Names

14. **Style.** Column and struct-field names a CompoSeq schema defines SHOULD be
    lowercase `snake_case` and descriptive (`quality_scores`, not `qual`). Keys
    from the source's own vocabulary keep their spelling (`NM`, `DP`, `GT`, GFF
    attribute keys).

### Streams and metadata

15. **Streams.** A requested batch size is an upper bound, not a promise: a
    producer MAY end a batch early, and consumers MUST NOT assume every batch
    before the last is full. A stream MAY be a projection of a schema's columns
    and MAY carry extra columns under names the schema does not define, so
    consumers MUST look columns up by name, not position. When a schema RFC says
    a producer MUST emit a column, it describes the full table. A consumer MAY
    request a projection that leaves out required columns; the producer then
    MUST return exactly the requested columns, and the projected table is still
    conforming. Consumers MUST NOT depend on the name of a list's child field.
    Producers SHOULD set each field's `nullable` flag to match the schema RFC's
    table, and consumers MUST NOT reject a schema only because a column's flag
    differs from the RFC.

16. **Metadata.** Arrow metadata is unreliable: it is dropped by Polars and
    DuckDB on import and by DataFusion on Parquet read. Therefore Arrow metadata
    MUST carry only optional information about a stream that a consumer MAY use,
    and every key MUST have a defined meaning when absent. Keys this series
    defines are `composeq:`-prefixed; values are UTF-8 strings, JSON when
    structured. Consumers ignore keys they do not know. This RFC defines the
    keys below; a schema or kernel RFC MAY define further hints of the same kind
    and MUST document any key it uses.

    | Key               | On                                                     | Value                                                          | When absent          |
    | ----------------- | ------------------------------------------------------ | -------------------------------------------------------------- | -------------------- |
    | `composeq:base`   | start and single-position fields                       | `"1"` for 1-based output (rule 4)                              | Canonical (rule 3)   |
    | `composeq:fill`   | numeric fields, or the list field of a list of numbers | the fill to write into null slots at tensor hand-off (rule 12) | The consumer chooses |
    | `composeq:schema` | the schema                                             | the schema's name and version, e.g. `sequence/0.1`             | Unknown schema       |

    A producer SHOULD set `composeq:schema`.

    Other facts about a source (a SAM or VCF header, GFF directives, field
    definitions, a sample sheet, a kernel's parameters) MUST NOT be put in the
    stream's metadata; a producer SHOULD expose them through a side channel next
    to it, in a shape the schema RFC MAY specify.

17. **Contig lengths.** Some operations and checks need the length of each
    contig: a grid laid on whole contigs, or a test for whether an interval
    extends past its contig. The lengths are a side channel (rule 16): a list of
    `chrom` names with their lengths, taken from the caller or from a source's
    header or index (a FASTA index, a bigWig or SAM header). They are not
    carried in the stream or its metadata. An RFC that needs them cites this
    rule.

## Rationale and alternatives

**0-based half-open as the canonical form.** It is the only convention in which
`end − start` is the length and adjacent intervals share a boundary, which grids
and slices need. BED, UCSC, bigWig, bedtools, GA4GH and pysam use it. The
alternative, 1-based closed, is what SAM, VCF and GFF text use; rule 4 keeps it
available as labeled output.

**1-based output is labeled and never stored.** An unlabeled column is
canonical, so only 1-based output needs a mark, and only on starts and single
positions, because `end` is the same number either way. The label is lost at the
first engine that drops field metadata (Polars and DuckDB drop it on import), so
1-based output is safe only at the point the caller asked for it. Forbidding it
in stored files means that data which outlives an engine is canonical. Dropping
1-based output altogether would lose oxbow's `coords="11"`, which its users rely
on.

**1-based output covers only the schema's own position columns.** Files carry
all sorts of extra columns, and some of them may hold positions. A schema RFC
cannot list them in advance, and a producer cannot tell them apart from offsets
or other integers by their names. So rule 4 shifts only the columns the schema
defines, and accepts that any other position column stays as it was in the
source unless the caller names it.

**`end`, although it is a reserved word.** `end` has to be quoted in DuckDB and
often in DataFusion. The alternatives (`stop`, `end_pos`) would break the one
locus convention the member projects already share.

**One set of locus names.** A region filter, a tile cache or a containment test
written against `chrom`, `start` and `end` then serves every schema, with no
code for each format. That is why rule 1 fixes the names rather than
recommending them.

**`Int64` recommended, three integer types accepted.** Producers use all three
today. `UInt32` cannot hold a negative distance or a `-1` placeholder, and
`Int32` cannot address chromosomes longer than 2 Gb. Accepting all three avoids
casts at the boundary between producers.

**`?` kept distinct from null in `strand`.** GFF3 defines `?` as "relevant but
unknown" and `.` as "not stranded". Keeping them apart costs nothing.

**Null for no data, filled by the consumer at hand-off.** NaN would go straight
to a tensor library but cannot be told from a computed NaN. Null keeps the
meaning narrow, but DLPack rejects arrays with nulls. A fill written by the
producer under its nulls does not survive `take` or a Parquet round trip, which
overwrite it with 0. So the consumer writes the fill when it hands the column
over; RFC 0004's Rationale records the measurements.

**Dictionary order is the caller's.** Two tables can compare dictionary-encoded
`chrom` columns without recoding only when their dictionaries agree, and they
agree only when the order comes from something both share, such as a contig list
the caller supplies.

**A declaration, not a discovery mechanism.** How a producer learns which
variable columns to emit (from the caller, a header, or a scan) is a question
for its API. What the stream needs is that the set is fixed before the first
batch, that an absent field is null, and that a value that does not fit is an
error. Nesting an open-ended set in one struct keeps the top level the same for
every stream and stops a tag or INFO key from colliding with a core column.

**One rule for remainder columns.** The schema RFCs shape their remainders after
their formats: a string for BED, maps for SAM tags and INFO keys, a list of
pairs for GFF attributes. What they share is rule 13: a remainder holds nothing
a declared column holds, is never null, and is named after what it completes.
Left to each RFC, the names drifted four ways.

**Source facts and contig lengths out of band.** A header stored in metadata
survives IPC and little else, so a tool that depends on it works on fresh output
and fails after the first engine. A side channel makes the dependency visible.
Contig lengths (rule 17) are the side-channel fact that operations need most
often, so they get a rule of their own.

**Natural values (Scope).** RFC 0002 decodes Phred+33 quality strings into
integers. Producers do the decoding once, and no schema has to define a codec.
The boundary (no outside context, no full pass, no choice) keeps the principle
from absorbing representations that depend on context.

**Doing nothing.** Each schema RFC would settle these questions for its own
formats, and the result is what the surveys found: one project with three
position types, two names for `chrom`, and coordinate conventions recorded
nowhere.

## Prior art

This RFC draws on the prior-art surveys for RFCs 0003–0008, which were checked
against source code and specifications on 2026-11-17. Each of those RFCs cites
its own precedents in detail. The main precedents for the conventions
themselves:

- **Locus column names.** `chrom`/`start`/`end`/`strand` is used by oxbow (BED,
  VCF), datafusion-bio-formats (every format), polars-bio, GIQL, bioframe and
  duckhts.
  - polars-bio replaced its earlier `contig`/`pos_start`/`pos_end` with these
    names.
  - Outliers: pyranges (`Chromosome`/`Start`/`End`/`Strand`), GRanges
    (`seqnames`), ADAM (`referenceName`), Exon (`reference_sequence_name`).
- **Coordinate labels.**
  - datafusion-bio-formats is the only producer that labels its output, with
    `bio.coordinate_system_zero_based` in schema metadata.
  - polars-bio keeps the same flag in its own frame metadata and raises an error
    when two inputs disagree.
  - GIQL declares the convention per table in Python.
  - tabix records it as a flag in the index header.
- **Reference sequences in metadata.**
  - datafusion-bio-formats stores VCF contigs and their lengths as JSON in
    schema metadata.
  - GRanges carries a `Seqinfo`, and Hail puts the reference genome in its locus
    type.
- **Extension types as a model for labels.**
  - pandas stores closedness in the metadata of its `pandas.interval` extension
    type.
  - GeoArrow puts the coordinate reference system in extension metadata.
  - GeoParquet names a table's geometry columns in table-level metadata.

## What would make this a mistake

- **Users need 1-based output often enough** that producers carry two code paths
  forever, and 1-based data ends up stored despite rule 4.
- **The fill at hand-off turns out to cost what it was meant to save**, for
  example because consumers rarely own the buffer and always copy; then the key
  is advice nobody acts on, and NaN for no data would have been simpler.
- **Requiring a declaration up front** makes common workflows (read a BAM, look
  at its tags) so awkward that producers grow the schema as they go, and no two
  streams of the same source agree.

## Unresolved questions

1. **Key namespace.** Should keys be `composeq:`-prefixed (rule 16), or should
   CompoSeq share datafusion-bio-formats' `bio.` namespace, which already
   carries contigs and header metadata?

## Conformance

Each schema RFC's conformance suite includes these checks for its columns:

- canonical output carries no `composeq:base`; 1-based output carries `"1"` on
  every start and single-position column, and its `end` values equal the
  canonical ones;
- a position past 2³¹ − 1 is represented exactly or fails with an error, never
  wrapped;
- placeholders listed by the schema RFC become null, an empty list, or a kept
  value as the RFC says, and an unparseable or mistyped value is an error;
- a column that declares `composeq:fill` reads correctly with the key removed,
  and filling its nulls at hand-off with the declared value gives the same
  tensor whether or not the stream was written to Parquet;
- `strand` keeps `?` and maps `.` to null;
- a stream whose `nullable` flags differ from the table, and whose batches vary
  in size, is accepted;
- a requested projection that leaves out required columns returns exactly the
  requested columns;
- a producer writing a file emits canonical positions even when the caller asked
  for 1-based output;
- a consumer that does not accept `Utf8View` is still conforming.

## Future possibilities

- **Relaxed decoding.** An opt-in reader mode in which a value that fails to
  parse becomes null, with the output marked as relaxed and, possibly, an
  `_errors` column recording each failure. It applies to every schema, so it
  could be defined once.

- **A locus extension type.** The flat columns of rules 1 and 2 are how BED
  serialized a locus; they were never a model of one. The model, if it were
  designed without regard to legacy, would make a locus a single Arrow value and
  let Arrow's own constructors build everything else:

  - **Atoms.** A point is `Struct<ref, pos>`; an interval is
    `Struct<ref, start, end>`; a stranded interval adds `strand` as an enum
    (`+`, `-`, unknown). A type that has no `strand` field is unstranded,
    instead of null meaning that in the data.
  - **The reference as part of the type.** `ref` is not a name but an index into
    a sequence collection, whose digest (GA4GH seqcol) is carried in the
    extension type's metadata, with the contig names as the dictionary. Two
    columns of the same type are then joinable by construction, and two of
    different types are not, which the type system can say before a join runs.
    Data with no declared assembly uses a collection made from its own names,
    which is what bare `chrom` strings are today, only stated.
  - **Coordinates as part of the type.** 0-based half-open is a property of the
    type, so the `composeq:base` label (rule 4) is not needed.
  - **Composition.** A structured locus (the note at the head of Locus columns)
    is `Struct<outer: Interval, parts: List<Interval>>`. A related locus is a
    field of locus type (`mate: Interval`). A set of loci is
    `FixedSizeList<Locus, n>`, or a `Struct` whose field names are the roles
    (`rna`, `dna`), and a walk of unknown length is `List<Locus>`. Each composes
    with the others: a pair of spliced reads is
    `FixedSizeList<StructuredLocus, 2>`.

  Kernels then take and return locus values: slicing maps `List<Interval>` to
  `List<Slice>`, and rasterization lifts over any container of intervals. GIQL's
  per-table column configuration disappears, because the engine recognizes the
  type. The relational form of a structured locus (child rows that name their
  parent) becomes a view of the nested one.

  The cost is engine support. Struct columns are second-class in SQL engines
  today: predicate pushdown, statistics and joins on struct fields are weaker
  than on flat columns, and DuckDB decodes extension types to their storage type
  on import. GeoArrow faced the same situation and answered it with both a
  native struct encoding and a serialized escape hatch (WKB), then got engines
  to adopt the type. The same path applies here: the extension type is the
  model, the flat columns of this RFC are the projection that engines already
  understand, and the mapping between the two is mechanical. Until the type
  exists, a table-level metadata key naming a table's locus columns, modeled on
  GeoParquet's `primary_column`, would give engines most of the recognition at
  none of the cost.
