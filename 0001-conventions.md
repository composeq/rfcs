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
   and uses no bare locus names; what the slots mean, whether they are ordered,
   and how many there are is the schema RFC's to say. A record with a variable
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
   metadata key `composeq:base` to `"1"` on every column that holds a start or a
   single position, under any prefix or suffix (`start`, `pos`, `mate_start`,
   `start1`, `thick_start`). `end` needs no label: the exclusive 0-based end and
   the inclusive 1-based end are the same number. Such output is for the caller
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
    when nothing remains for a given record. Its name and shape is set by the
    schema RFC. It should mirror the layout of the variable columns it
    complements (top-level or nested).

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
    consumers MUST look columns up by name, not position. When a schema RFC
    says a producer MUST emit a column, it describes the full table. A consumer
    MAY request a projection that leaves out required columns; the producer
    then MUST return exactly the requested columns, and the projected table is
    still conforming. Consumers MUST NOT
    depend on the name of a list's child field. Producers SHOULD set each
    field's `nullable` flag to match the schema RFC's table, and consumers MUST
    NOT reject a schema only because a column's flag differs from the RFC.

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
    extends past its contig. The lengths are a side channel (rule 16): a list
    of `chrom` names with their lengths, taken from the caller or from a
    source's header or index (a FASTA index, a bigWig or SAM header). They are
    not carried in the stream or its metadata. An RFC that needs them cites
    this rule.

## Motivation

The prior-art surveys for alignments, variants, annotations, intervals and
signal found that most of the hard choices in each schema are the same choice,
made once per format. The member projects make that choice differently today:

- **Locus columns.** oxbow calls the reference sequence `rname` in alignments,
  `seqid` in GFF and `chrom` in BED and VCF. datafusion-bio-formats calls it
  `chrom` everywhere.
- **Coordinates.**
  - oxbow and polars-bio default to 1-based output, polars-bio even for BED. The
    datafusion-bio-formats Rust library defaults to 0-based.
  - Only datafusion-bio-formats records the choice in the data, and as a single
    boolean. A Parquet file written by the other readers doesn't say which
    convention its positions use.
- **Position types.** oxbow uses `Int32` for alignments and GFF, `Int64` for BED
  and bedGraph, and `UInt32` for bigWig and bigBed.
- **Null.** Several readers turn a value they cannot parse into null, which is
  indistinguishable from a value that was absent in the source. Examples: oxbow
  for VCF INFO values, SAM tags and GFF attributes, and duckhts for type
  mismatches.
- **Columns that vary from source to source.** SAM tags alone are represented
  six ways across projects: a struct of declared tags, top-level columns, a map
  of strings, a list of pairs, a joined string, and a typed union.

## Rationale and alternatives

**0-based half-open as the canonical form.**

- BEDv1, UCSC, bigWig, bedtools, VRS (interresidue coordinates), ADAM, GA4GH,
  pysam and GIQL's internal representation all use it.
- It is the only convention in which `end - start` is the length, and in which
  adjacent intervals share a boundary. Slicing and rasterization kernels need
  both properties.

The alternative is 1-based closed. It is what SAM, VCF and GFF text use, and
what users of those formats read. Rule 4 keeps it available as a labeled output.

**1-based output exists, is labeled, and is not for storage.** An earlier draft
labeled every position column with its index base (`"0"` or `"1"`) and required
consumers that combine inputs to check the labels. Both were more than the
mission needs. Since an unlabeled column is canonical, a `"0"` label carries no
information; only 1-based output needs a mark, and only on `start` and `pos`,
because `end` is the same number either way. And no consumer can be required to
check a label that Polars and DuckDB drop on import (tested 2026-11-17 with
pyarrow 26.0.1, Polars 2.1.0, DuckDB 2.0.0, DataFusion 55.0.0: only pyarrow and
DataFusion keep field metadata, and both lose it on some operation). So rule 4
says what 1-based output is for, a caller's own query echo, and forbids storing
it: the data that survives engines is canonical by construction. The
alternative, no 1-based output at all, would lose oxbow's `coords="11"`, which
its users rely on; the cost of keeping it is one key and one MUST NOT.

**`end` despite being a reserved word.** `end` must be quoted in DuckDB SQL and
often in DataFusion (`SELECT "end"`), which is a cost every query on these
schemas pays. The alternatives (`stop`, `end_pos`) would break the one locus
convention the member projects already share (bioframe, polars-bio, GIQL,
oxbow), and the transpilers already quote it.

**One locus convention, so that engines need no per-format code.** A region
filter, a tile cache or a containment check written against `chrom`, `start` and
`end` serves every schema built on this RFC. One predicate
(`end > s AND start < e`, with `start >= a` to assign a record to the tile it
starts in) answered region queries over alignments, signal, intervals, features
and variants in a browser engine built on these schemas (2026-11-23), with no
format-specific code. That is what rule 1 fixing the names, rather than
recommending them, is for.

**`Int64` recommended, all three integer types accepted.**

- Producers use all three today.
- `UInt32` cannot represent negative distances or a `-1` placeholder.
- `Int32` cannot address chromosomes longer than 2 Gb, which RFC 0002 notes
  exist.
- Accepting all three, as RFC 0002 does for its string types, avoids casts at
  the boundary between producers.

**`?` kept distinct from null in `strand`.** GFF3 defines `?` as "relevant but
unknown" and `.` as "not stranded"; the two say different things, and keeping
them apart costs a producer nothing. `?` is rare in practice, which is a reason
not to say more about it, not a reason to lose it.

**Null for no data, filled by the consumer at hand-off.** NaN would hand off to
tensor libraries directly but cannot be told from a computed NaN; null keeps the
meaning narrow but DLPack rejects arrays with nulls. An earlier draft had
producers write a fill under their nulls and promised zero-copy hand-off; `take`
and a Parquet round trip overwrite that fill with 0 while keeping the key, so
the promise held only for fresh output. Writing the fill at hand-off costs one
pass over the null slots, which the producer-written fill also paid, and depends
on nothing a producer or kernel did. The measurements behind this (which pyarrow
operations keep a fill under nulls and which replace it) are recorded with the
signal schema's dense form, the column this bites.

**Dictionary order is the caller's.** Dictionary encoding is cheap and, in
engines that keep Arrow dictionaries (pyarrow, arrow-rs; Polars re-encodes and
DuckDB decodes), makes `chrom` comparable across tables without recoding when
their dictionaries agree. They agree only if the order comes from somewhere the
tables share (a contig list the caller supplies) rather than from each source's
own header.

**A declaration, not a discovery mechanism.** An earlier draft told producers
where a declaration comes from (a header, the caller, or a scan whose result
must be shown) and required a lossless catch-all for everything undeclared.
Neither changes the stream. How a producer learns the set of fields is an API
question, and oxbow already answers it three ways (a caller's declaration, a
sniff of a fixed number of rows, a VCF header read by default); what the stream
needs is only that the set is fixed before the first batch, that an absent field
is null, and that a misfit value is an error. Those three are what let a caller
project one tag declaration onto many sources. The catch-all is likewise one
more thing a declaration can ask for: `bed5+` is a declaration whose last field
is "the rest, as text." The schema RFC fixes its shape so that two producers'
remainders agree, and leaves whether to offer it to the producer. The surveys'
warning stands as advice: a catch-all that stringifies typed values (Google
Genomics, ADAM) loses `H` from `B`, so the shape should keep the source's type
text. Nesting the declared fields keeps the top level the same for every stream
and avoids a tag or INFO key colliding with a core column; a set the format
itself fixes (BED) cannot collide, so it may be flat.

**Source facts out of band, not in metadata.** A header in a metadata key harms
no consumer that ignores it, but it promises what metadata cannot keep: the
header survives IPC and nothing else, so a tool that reads it works on fresh
output and fails after the first engine. A side channel makes the dependency
visible, and keeps the stream's metadata small enough that dropping it costs
nothing.

**One rule for catch-alls.** The schema RFCs each shaped their catch-all after
the format: one string of remaining fields for BED, maps for SAM tags and INFO
keys, a list of pairs for GFF attributes whose keys repeat. What they share is
rule 13's: a remainder, so that nothing is in the stream twice; never null,
since "nothing undeclared" is a value and not an absence; and a name that says
which declared struct it completes. An earlier draft left the names to each RFC,
and they drifted four ways.

**Natural values (Scope).** RFC 0002 already decodes Phred+33 quality strings
into integers. The cost is decoding work in producers, plus a commitment about
meaning: qualities are integers. The gain is that no schema RFC has to define
codecs. The boundary (no outside context, no full pass, no choice) keeps the
principle from absorbing representations that depend on context.

**Doing nothing.** Each schema RFC would settle these questions for its own
formats. The surveys show what that produces: the same member project with three
position types, two names for `chrom`, and coordinate conventions that are not
recorded anywhere.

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

## Migration

- **oxbow:**

  - rename `rname` (alignments) and `seqid` (GFF) to `chrom`, and the alignment
    position columns to `start`/`end`;
  - make 0-based half-open the default for SAM, VCF and GFF, keeping
    `coords="11"` as the labeled alternative;
  - set `composeq:base` only on 1-based output;
  - emit `Int64` positions (currently `Int32` for alignments and GFF, `UInt32`
    for bigWig and bigBed);
  - keep `?` distinct from null in GFF strand;
  - fail instead of emitting null for INFO values, SAM tags and GFF attributes
    it cannot parse.

  These are breaking changes and need a matching version bump.

- **datafusion-bio-formats / polars-bio:**

  - make 0-based half-open the default output in polars-bio, as it already is in
    the datafusion-bio-formats Rust library;
  - drop `bio.coordinate_system_zero_based` for canonical output and set
    `composeq:base` on 1-based output, or emit both during a transition;
  - emit `Int64` positions or keep `UInt32`, which consumers must accept (rule
    6).

- **Existing Parquet files** carry no `composeq:base` labels. A consumer reads
  them as canonical (rule 3); a file written 1-based is wrong by one until
  rewritten.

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
  in size, is accepted.

## What would make this a mistake

- **Users need 1-based output often enough** that producers carry two code paths
  forever, and most data in the wild ends up 1-based despite rule 3.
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
