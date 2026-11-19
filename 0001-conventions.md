---
rfc: 1
authors: [Nezar Abdennur]
status: Draft
type: Schema
created: 2026-11-18
discussion: null
supersedes: null
---

# RFC 0001: Conventions shared by CompoSeq schemas

## Summary

We define the conventions shared by CompoSeq schema RFCs. They are:

- the names of the columns that locate a record on a reference sequence
  (`chrom`, `start`, `end`, `strand`);
- one canonical coordinate convention, and a per-column label for output that
  uses another;
- the logical types of those columns, and which physical Arrow types count as
  equivalent;
- three facts about Arrow streams that every consumer must tolerate: batch
  size as an upper bound, list child names, and nullable flags;
- what null means, and what is written under a null in numeric arrays meant for
  tensors;
- how a schema handles fields whose names and types vary from file to file
  (SAM tags, VCF INFO, GFF attributes);
- which values a schema represents decoded, and which it leaves to derived
  representations;
- which facts go in the data, which in Arrow metadata as hints, and which
  stay out of band.

The contract, as in every CompoSeq schema, is the Arrow stream.

## Motivation

The prior-art surveys for alignments, variants, annotations, intervals and
signal found that most of the hard choices in each schema are the same choice,
made once per format. The member projects make that choice differently today:

- **Locus columns.** oxbow calls the reference sequence `rname` in alignments,
  `seqid` in GFF and `chrom` in BED and VCF. datafusion-bio-formats calls it
  `chrom` everywhere.
- **Coordinates.**
  - oxbow and polars-bio default to 1-based output, polars-bio even for BED.
    The datafusion-bio-formats Rust library defaults to 0-based.
  - Only datafusion-bio-formats records the choice in the data, and as a single
    boolean. A Parquet file written by the other readers doesn't say which
    convention its positions use.
- **Position types.** oxbow uses `Int32` for alignments and GFF, `Int64` for
  BED and bedGraph, and `UInt32` for bigWig and bigBed.
- **Null.** Several readers turn a value they cannot parse into null, which is
  indistinguishable from a value that was absent in the file. Examples: oxbow
  for VCF INFO values, SAM tags and GFF attributes, and duckhts for type
  mismatches.
- **Fields whose schema varies by file.** SAM tags alone are represented six
  ways across projects: a struct of declared tags, top-level columns, a map of
  strings, a list of pairs, a joined string, and a typed union.

RFC 0002 (sequence records) set some of these conventions for one schema: the
logical and physical type split, and the narrow meaning of null. This RFC
generalizes them, so that RFCs 0003 onward can cite them.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174.

### Scope

These conventions apply to every CompoSeq schema RFC, which cites this RFC. A
schema RFC MAY narrow a convention for its own columns, for example by
requiring one physical type. It MUST NOT contradict one.

This RFC defines no columns of its own beyond the locus columns, and no
operations. How engines combine tables, and how consumers check conventions
when they do, is out of scope.

### Locus columns

Note that a single locus as defined here may have sub-intervals. The
representation of these parts is up to the respective schema, e.g. offsets
relative to the starting position, as a list of operations (like CIGAR), or as
child rows that name their parent (like GFF).

1. **Names.** A schema whose records lie on a reference sequence names the
   columns that locate them `chrom`, `start`, `end` and, when the record has an
   orientation, `strand`. A schema whose records occupy a single position MAY
   name that column `pos`.

2. **Records with more than one locus.** Two cases are distinguished by
   whether the record has a locus of its own.
   - **A related locus.** The record is at one locus and refers to another:
     an alignment and its mate. The record's own locus uses the names in rule
     1, and the related locus reuses them with a prefix naming the relation.
     The schema RFC defines the prefix, for example `mate_chrom`,
     `mate_start`.
   - **A set of loci.** The record consists of several loci and has no locus
     of its own: a BEDPE row, a Hi-C contact, an RNA–DNA capture pair, a
     multi-contact walk. Each locus uses the names in rule 1 with a 1-based
     index as a suffix on every column (`chrom1`, `start1`, `end1`, `strand1`,
     `chrom2`, …), and the bare names MUST NOT appear. The suffix names a
     slot and nothing else. What the slots mean is the schema RFC's to define:
     whether they are exchangeable (a Hi-C pair), carry fixed roles (the RNA
     and DNA sides of a capture), or are ordered (the steps of a walk); and
     whether rows are canonically ordered. The schema RFC fixes the number of
     slots. A record with a variable number of loci is a list, not a set of
     suffixed columns (see Future possibilities).

### Coordinates

3. **Canonical convention.** Positions are **0-based**. Intervals are
   **half-open**: `start` is the 0-based index of the first base, and `end` is
   one past the last. `end - start` is the length. An empty interval has
   `start == end`. This is the canonical representation for every schema.

4. **Other conventions.** A producer MAY emit positions in another convention
   when the caller asks for it. This lets a data source answer a query in the
   same convention the caller used to write the query range. The only other
   convention allowed is **1-based closed**: `start` is the 1-based index of
   the first base, and `end` is the 1-based index of the last.

5. **Label.** Every position column carries the field metadata key
   `composeq:base`, whose value is the string `"0"` or `"1"`. It is the index
   base of the base the value names, counted inclusively.

   | Column | 0-based half-open | 1-based closed |
   | --- | --- | --- |
   | `start` | `"0"` | `"1"` |
   | `end` | `"1"` | `"1"` |
   | `pos` (a single base) | `"0"` | `"1"` |

   `end` is labeled `"1"` in both conventions because the exclusive 0-based end
   and the inclusive 1-based end are the same number.

   - Producers MUST set `composeq:base` on every position column they emit,
     including related loci (`mate_start`), the slots of a set of loci
     (`start1`, `start2`) and positions inside nested fields. A value that is
     an offset relative to another position, such as a BED12 block start
     relative to `start`, is not a position and carries no label.
   - A column without the key carries no information about its convention.
   - A value computed from a position column, such as `start + 1`, is not a
     position column of the source and needs no label.

### Types

6. **Logical and physical types.** As in RFC 0002, conformance is to a
   logical type. Two schemas that differ only in which of the equivalent
   physical types they use are conformant and equivalent.

7. **Positions** have the logical type **integer**. The equivalent physical
   types are `Int32`, `UInt32` and `Int64`.
   - Consumers MUST accept all three.
   - Producers SHOULD emit `Int64`. `Int32` cannot address bases past 2³¹ − 1,
     and some chromosomes are longer than that.
   - A producer that uses `Int32` or `UInt32` MUST report an error for a
     position it cannot represent, and MUST NOT wrap or truncate it.

8. **`chrom`** has the logical type **string**. The equivalent physical types
   are `Utf8`, `LargeUtf8`, `Utf8View`, and `Dictionary` with any integer index
   type over any of those.
   - When the source declares its reference sequences in order (SAM `@SQ`, VCF
     `##contig`, the bigWig chromosome tree), a producer SHOULD emit a
     `Dictionary` whose values are the declared names in the declared order, so
     that index *i* is the *i*-th declared sequence.

9. **`strand`** has the logical type **string**, restricted to `+`, `-` and
   `?` (unknown).
   - Null means the record has no orientation. That covers `.` in BED, GFF and
     bedGraph-like formats, and `*` in GRanges.
   - Producers MUST keep `?` distinct from null.
   - The equivalent physical types are those listed for `chrom` in rule 8.

10. **Floating-point values** keep the precision of the source: `Float32` for
    bigWig values and VCF/BCF `Float` fields. A schema RFC MAY specify a wider
    type for values computed by summing, such as `Float64` for the sums in a
    summary statistic.

### Streams

11. **Batch size is an upper bound.** A caller's requested batch size is the
    largest number of rows a batch may hold, not a promise. A producer MAY end
    a batch early, for example when a 32-bit offset buffer would overflow (RFC
    0002 rule 9), and consumers MUST NOT assume that every batch before the
    last has exactly the requested number of rows.

12. **List child names.** Consumers MUST NOT depend on the name of a list
    type's child field (`item` or `element`, depending on the library that
    built the array).

13. **Nullable flags.** Producers SHOULD set each field's `nullable` flag to
    match the schema RFC's columns table. Consumers MUST NOT reject a schema
    only because a column the RFC lists as non-nullable is flagged nullable.

### Null

14. **Meaning.** Null means that the value is absent in the source, and nothing
    else.
    - A placeholder that a format's specification defines as "no value" is
      absent, and producers MUST emit it as null, when the field's value is
      a scalar. Examples: `.` for VCF QUAL and GFF score, `*` and MAPQ 255
      in SAM. When the field's value is a *set* (VCF ID and ALT, a GFF3
      `Parent` list, GFF column 9), the same placeholder means the set is
      empty, which is a value, not an absence: producers MUST emit an empty
      list. "No identifiers" is not "identifiers unknown". Each schema RFC
      lists the placeholders of its formats and says which case each is.
    - A value that a community convention uses as a placeholder, but the
      format's specification does not define as one, is kept as a value.
      Examples: narrowPeak's `-1`, SAM TLEN 0.

15. **Errors.** A producer that cannot parse or decode a value MUST report an
    error. It MUST NOT emit null, or a substitute value, in its place.
    - A relaxed mode that turns such values into null MAY be offered only if
      its output is marked as relaxed (see Future possibilities).

16. **Fill under null.** Some numeric columns are meant to be handed to tensor
    libraries, which cannot take arrays that contain nulls. The schema or
    kernel RFC that defines such a column says so.
    - A producer that emits such a column MUST record a fill value in the field
      metadata key `composeq:fill`, as a decimal number, `NaN`, `Inf` or
      `-Inf`.
    - It MUST write that fill value in the values buffer at every null slot.
      Arrow leaves those slots undefined; this RFC defines them.
    - A consumer that receives the column as the producer emitted it can then
      drop the validity bitmap and use the values buffer without copying.
    - Because Arrow compute kernels may overwrite the slots under nulls, the
      guarantee holds only for the producer's own output. Producers MUST NOT
      carry `composeq:fill` onto a column they did not write themselves.
    - A column may have a second kind of null, a position outside the
      reference, with its own fill under the key `composeq:fill_oob`. RFC
      0004 defines it; the rules above apply to it in the same way.

### Fields whose schema varies by file

17. **Lossless catch-all.** When a format has fields whose names or types vary
    by file, the schema keeps every such field in a catch-all column whose type
    does not depend on the file. The schema RFC defines that type. Examples:
    - the SAM text value of every undeclared tag;
    - GFF attributes as `List<Struct<key, value>>`.

18. **Typed fields.** A schema MAY also expose some of these fields as typed
    columns. The set of typed fields and their types MUST be fixed before the
    first batch is produced. The fixed set comes from:
    - the source's header, where the format has one (VCF `##INFO` and
      `##FORMAT`, bigBed autoSql);
    - otherwise, a declaration by the caller, or a list of standard fields that
      the schema RFC names (the SAM tags specification, GFF3 reserved
      attributes).

    Specifically:
    - A producer MAY offer to build the declaration by scanning part of the
      input. The declaration it builds MUST be visible to the caller.
    - A value that does not match its declared type MUST be reported as an
      error (rule 15).
    - Typed fields SHOULD be nested in one struct column, named by the schema
      RFC (for example `tags`, `info`, `attributes`), so that the top-level
      columns are the same for every file. They MAY be top-level when the set
      is fixed by a declared schema rather than discovered from the file, so
      that no file can introduce a name that collides with a core column:
      BED attribute columns under a named attribute set (RFC 0003) are such a case,
      and SAM tags are not.

19. **Integer widths.** Where a format lets the integer width of one field vary
    from record to record (SAM tags do), the typed column uses one width for
    all records, wide enough for the format's range.

### What a schema represents

20. **Natural values.** A schema represents what a value means, in its natural
    Arrow type. How a file encodes the value is the producer's concern, and a
    schema RFC does not define codecs.
    - A producer MUST undo an encoding when doing so needs only that field and
      involves no choices. Examples: Phred+33 quality strings to integers (RFC
      0002), comma-joined lists to lists, percent-encoded text to text,
      `B`-typed SAM tags to lists.
    - A representation that needs other fields, outside context, a full pass
      over the input, or a normalization choice is a **derived
      representation**. It belongs to a later RFC, not to the base schema.
      Examples: base modifications from SAM `MM`/`ML` (which need SEQ, FLAG
      and hard clips), multi-allelic records split per allele, transcript
      models assembled from GFF rows.

21. **Record granularity.** A **base schema** is one whose rows are the
    records of a source format. It has one row per record: one alignment,
    one VCF record (multi-allelic ALTs kept together), one GFF or GTF line,
    one BED or bigWig interval. Producers MUST NOT merge, split or drop
    records, except where the caller asks for a subset (a region query or a
    filter). A schema that a kernel produces (RFC 0004's dense and summary
    forms, the outputs of RFCs 0008 and 0009) is not a base schema: what a
    row is there is the kernel's definition, and this rule does not apply.

### Names

22. **Style.** Column and struct-field names that a CompoSeq schema defines are
    lowercase `snake_case` and descriptive (`quality_scores`, not `qual`). Keys
    that come from the source's own vocabulary keep their spelling: SAM tag
    names (`NM`), VCF INFO and FORMAT keys (`DP`, `GT`), GFF attribute keys.

### Metadata

Facts about a stream live in one of three places, chosen by who needs them
and when.

| Place | What belongs there | Test |
| --- | --- | --- |
| **The data** | Anything needed to read a value correctly | If every engine dropped it, values would be misread |
| **Arrow metadata** | Hints that help when present and cost nothing when absent | A consumer without it still reads the data correctly |
| **Out of band** | Facts about the source rather than the stream | Only some consumers want them, and they can ask |

23. **Data first.** A fact that a consumer needs in order to read values
    correctly MUST be in the data, not only in metadata. Examples: sample
    identity in a genotype table, which statistic a column holds, the extent
    each element of a binned array covers. "In the data" includes what the
    data determines: a bin's extent follows from the row's `start`, `end` and
    the array's length, so no column need state it. Arrow metadata is dropped by Polars and DuckDB on import and by
    DataFusion on Parquet read, so nothing that matters can depend on it.

24. **Metadata as hints.** CompoSeq metadata keys start with `composeq:`, and
    their values are UTF-8 strings; a structured value is a JSON document.
    Every key is defined so that its absence has a meaning, and a consumer
    MUST read the data correctly whether or not the key is present. This RFC
    lists five keys (four it defines, one RFC 0004 defines), and a schema or
    kernel RFC MUST NOT define a new one
    unless it passes the test in the table above:

    | Key | On | Value | When absent |
    | --- | --- | --- | --- |
    | `composeq:base` | position fields | `"0"` or `"1"` (rule 5) | The canonical convention (rule 3) |
    | `composeq:fill` | numeric fields | the fill written under nulls (rule 16) | No fill is guaranteed |
    | `composeq:fill_oob` | numeric fields | the fill written under out-of-bounds nulls (defined by RFC 0004, listed here) | No out-of-bounds fill is guaranteed |
    | `composeq:schema` | the schema | the schema's name and version, e.g. `sequence/0.1` | Unknown schema |
    | `composeq:contigs` | the schema | JSON array of `{name, length}` in the source's declared order, optionally with `digest`, a GA4GH seqcol digest of the collection | Contigs unknown |

    A producer SHOULD set `composeq:schema`, and SHOULD set `composeq:contigs`
    when it knows the reference sequences of its source.

25. **Out of band.** Facts about the source that the stream does not need are
    not put in it. Examples: a SAM or VCF header, GFF directives, the
    definitions of INFO and FORMAT fields, a sample sheet, the parameters a
    kernel was run with. A producer SHOULD make such facts available through a
    side channel next to the stream, as oxbow's `chrom_names` and
    `chrom_sizes` already are. A schema RFC MAY specify what a producer
    exposes this way and in what shape; how it is exposed (a method, a
    second stream, a file) is outside this RFC and may be settled by a later
    one.

## Rationale and alternatives

**0-based half-open as the canonical form.**
- BEDv1, UCSC, bigWig, bedtools, VRS (interresidue coordinates), ADAM, GA4GH,
  pysam and GIQL's internal representation all use it.
- It is the only convention in which `end - start` is the length, and in which
  adjacent intervals share a boundary. The slicing and rasterization kernels
  (RFCs 0008 and 0009) need both properties.

The alternative is 1-based closed. It is what SAM, VCF and GFF text use, and
what users of those formats read. Rule 4 keeps it available as a labeled
output.

**Not requiring consumers to check conventions.** An earlier draft required
any consumer that combines inputs to check their labels, and to convert or
reject them. Most engines can't do that: Polars and DuckDB drop Arrow metadata
on import (see below), so they never see the labels. The schema's job is to
make the convention recoverable from the data. oxbow's approach, declaring
`coords=` explicitly on every input so that inputs agree by construction,
works without any consumer support.

**A label on each position column, not on the schema.** These were tested on
2026-11-17 with pyarrow 26.0.1, Polars 2.1.0, DuckDB 2.0.0 and DataFusion
55.0.0:

- Durability is the same for both kinds:
  - pyarrow keeps schema and field metadata through Parquet, select and
    filter, and loses both on join.
  - Polars and DuckDB drop both on import.
  - DataFusion keeps both through select, filter and join, and drops both
    when reading Parquet.
- They differ in three cases:
  - **A join of a 0-based table with a 1-based table** in DataFusion produced
    one schema-level label, wrong for half the columns. The field labels stayed
    correct on both sides.
  - **A renamed column** keeps its field label.
  - **A computed column** (`start + 1`) loses its field label, while a
    schema-level label would still claim the table is 0-based.

**`composeq:base` instead of a convention name.**
- **One boolean**, as in datafusion-bio-formats' `bio.coordinate_system_zero_based`,
  assumes the start base and whether the end is closed always change together.
  A per-column index base handles both, because the end has the same value in
  both allowed conventions.
- **1-based half-open,** used by duckdb-miint and by Hail's BED import, would
  need an end labeled `"2"`. Rule 4 excludes it instead (see Unresolved
  questions).

**`Int64` recommended, all three integer types accepted.**
- Producers use all three today.
- `UInt32` cannot represent negative distances or a `-1` placeholder.
- `Int32` cannot address chromosomes longer than 2 Gb, which RFC 0002 notes
  exist.
- Accepting all three, as RFC 0002 does for its string types, avoids casts at
  the boundary between producers.

**`?` kept distinct from null in `strand`.** GFF3 defines `?` as "relevant but
unknown", and `.` as "not stranded". Only ADAM and datafusion-bio-formats
preserve the difference today. The others lose information that the format
records, and keeping it costs nothing.

**Null with a defined fill, rather than NaN.**
- **The conflict:**
  - NaN would let tensor libraries take signal arrays directly, but it makes
    "no data" indistinguishable from a computed NaN.
  - Null keeps the meaning narrow (rule 14), but DLPack export fails on arrays
    that contain nulls.
- **Tested on 2026-11-17 with pyarrow 26.0.1:**
  - an array containing nulls fails to export;
  - an array whose bitmap has no nulls exports without a copy;
  - an array whose values buffer holds the fill under each null exports
    without a copy once the bitmap is dropped (`Array.from_buffers(type, n,
    [None, values])`);
  - `fill_null` allocates a new buffer.

  Rule 16 makes the third case available to every consumer of producer output.

**Typed fields in a nested struct.** Top-level typed columns are friendlier
in SQL. But:
- their names can collide with core columns (a SAM tag and a schema column, or
  two keys that differ only in case under DuckDB's case-insensitive names);
- they make the top-level schema depend on the file.

A projection to top-level columns remains available to readers.

**A catch-all plus typed fields, rather than either alone.**
- **Typed columns alone:** the schema depends on a declaration, and any field
  the declaration missed is lost.
- **A catch-all alone:** values stay strings and must be parsed downstream.
  Google Genomics and ADAM converted all tags to strings, and lost the
  distinction between SAM `H` and `B` types.

Every typed design surveyed also keeps an untyped remainder.

**Natural values (rule 20).** RFC 0002 already decodes Phred+33 quality strings
into integers. The cost is decoding work in producers, plus a commitment about
meaning: qualities are integers. The gain is that no schema RFC has to define
codecs. The boundary in rule 20 (needs only that field, involves no choices)
keeps the rule from absorbing representations that depend on context.

**Doing nothing.** Each schema RFC would settle these questions for its own
formats. The surveys show what that produces: the same member project with
three position types, two names for `chrom`, and coordinate conventions that
are not recorded anywhere.

## Prior art

This RFC draws on the prior-art surveys for RFCs 0003–0009, which were
checked against source code and specifications on 2026-11-17. Each of those
RFCs cites its own precedents in detail. The main precedents for the
conventions themselves:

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
  - polars-bio keeps the same flag in its own frame metadata and raises an
    error when two inputs disagree.
  - GIQL declares the convention per table in Python.
  - tabix records it as a flag in the index header.
- **Reference sequences in metadata.**
  - datafusion-bio-formats stores VCF contigs and their lengths as JSON in
    schema metadata.
  - GRanges carries a `Seqinfo`, and Hail puts the reference genome in its
    locus type.
- **Extension types as a model for labels.**
  - pandas stores closedness in the metadata of its `pandas.interval`
    extension type.
  - GeoArrow puts the coordinate reference system in extension metadata.
  - GeoParquet names a table's geometry columns in table-level metadata.

## Migration

- **oxbow:**
  - rename `rname` (alignments) and `seqid` (GFF) to `chrom`, and the
    alignment position columns to `start`/`end`;
  - make 0-based half-open the default for SAM, VCF and GFF, keeping
    `coords="11"` as the labeled alternative;
  - label every position column with `composeq:base`;
  - emit `Int64` positions (currently `Int32` for alignments and GFF, `UInt32`
    for bigWig and bigBed);
  - keep `?` distinct from null in GFF strand;
  - report errors instead of emitting null for INFO values, SAM tags and GFF
    attributes it cannot parse.

  These are breaking changes and need a matching version bump.
- **datafusion-bio-formats / polars-bio:**
  - make 0-based half-open the default output in polars-bio, as it already is
    in the datafusion-bio-formats Rust library;
  - replace `bio.coordinate_system_zero_based` with `composeq:base` on each
    position column, or emit both during a transition;
  - emit `Int64` positions or keep `UInt32`, which consumers must accept
    (rule 7).
- **RFC 0002** cites this RFC for rules 6 (logical and physical types), 14
  and 15 (null), 11–13 (streams) and 24–25 (metadata); its earlier question
  about schema metadata is closed by rules 23–25.
- **Existing Parquet files** carry no `composeq:base` labels. They stay
  readable, and their convention is whatever the producer used. The label
  cannot be added after the fact without knowing that.

## Conformance

Each schema RFC's conformance suite includes these checks for its columns:

- every position column has `composeq:base`, with the values in rule 5's
  table, for both the canonical and the 1-based output;
- the same input read in both conventions gives `start` values that differ by
  one and identical `end` values;
- a position past 2³¹ − 1 is either represented exactly or reported as an
  error, never wrapped;
- placeholders listed by the schema RFC become null, and community-convention
  placeholders are kept;
- an unparseable value is reported as an error;
- a typed field whose value does not match its declared type is reported as an
  error;
- where a column declares `composeq:fill`, every null slot holds that value in
  the values buffer;
- `strand` keeps `?` and maps `.` to null.

## What would make this a mistake

- **Metadata labels are lost so often that they never reach the people who need
  them.** The coordinate convention would then live only in documentation and
  habit, as it does today, and the per-column label would be wasted effort. A
  fixed convention with no alternative would have been better.
- **Users need 1-based output often enough** that producers carry two code
  paths forever, and most data in the wild ends up 1-based despite rule 3.
- **Fill under null is broken in practice.** For example, the first engine
  transform overwrites it, so consumers end up calling `fill_null` anyway. Then
  rule 16 adds a constraint on producers that buys nothing.
- **Requiring declarations for typed fields** makes common workflows (read a
  BAM, look at its tags) so awkward that producers default to scanning without
  showing the result, and typed columns become file-dependent anyway.

## Unresolved questions

1. **1-based half-open.** Rule 4 excludes it. Should the base key instead allow
   `end` to be labeled `"2"`, or should a separate key mark an exclusive end?
2. **Key namespace.** Should keys be `composeq:`-prefixed (rule 24), or should
   CompoSeq share datafusion-bio-formats' `bio.` namespace, which already
   carries contigs and header metadata?
3. **The contigs digest.** Should `digest` in `composeq:contigs` be the seqcol
   top-level digest, or a digest that ignores names and order (seqcol's
   `sorted_name_length_pairs`)? The first identifies a file's reference
   exactly; the second identifies a coordinate system.
4. **Catch-all column names.** Each schema names its lossless catch-all
   (rule 17) for itself: `rest` (0003), `info_undeclared` (0005),
   `tags_other` (0006), `attribute_pairs` (0007). Each name says what that
   column holds, and a uniform suffix would say less; whether to standardize
   the pattern anyway is deferred.

## Future possibilities

- **Relaxed decoding.** An opt-in reader mode in which a value that fails to
  parse becomes null, with the output marked as relaxed and, possibly, an
  `_errors` column recording each failure. RFC 0002's future possibilities
  describe it. It applies to every schema, so it could be defined once.
- **A locus extension type.** The flat columns of rules 1 and 2 are how BED
  serialized a locus; they were never a model of one. The model, if it were
  designed without regard to legacy, would make a locus a single Arrow value
  and let Arrow's own constructors build everything else:

  - **Atoms.** A point is `Struct<ref, pos>`; an interval is
    `Struct<ref, start, end>`; a stranded interval adds `strand` as an enum
    (`+`, `-`, unknown). A type that has no `strand` field is unstranded,
    instead of null meaning that in the data.
  - **The reference as part of the type.** `ref` is not a name but an index
    into a sequence collection, whose digest (GA4GH seqcol) is carried in the
    extension type's metadata, with the contig names as the dictionary. Two
    columns of the same type are then joinable by construction, and two of
    different types are not, which the type system can say before a join runs.
    Data with no declared assembly uses a collection made from its own names,
    which is what bare `chrom` strings are today, only stated.
  - **Coordinates as part of the type.** 0-based half-open is a property of
    the type, so the `composeq:base` label (rule 5) is not needed.
  - **Composition.** A structured locus (the note at the head of Locus columns) is
    `Struct<outer: Interval, parts: List<Interval>>`. A related locus is a
    field of locus type (`mate: Interval`). A set of loci is
    `FixedSizeList<Locus, n>`, or a `Struct` whose field names are the roles
    (`rna`, `dna`), and a walk of unknown length is `List<Locus>`. Each
    composes with the others: a pair of spliced reads is
    `FixedSizeList<StructuredLocus, 2>`.

  Kernels then take and return locus values: slicing maps `List<Interval>` to
  `List<Slice>`, and rasterization lifts over any container of intervals.
  GIQL's per-table column configuration disappears, because the engine
  recognizes the type. The relational form of a structured locus (RFC 0007's
  child rows with `parent_ids`) becomes a view of the nested one.

  The cost is engine support. Struct columns are second-class in SQL engines
  today: predicate pushdown, statistics and joins on struct fields are weaker
  than on flat columns, and Polars drops extension metadata on import.
  GeoArrow faced the same situation and answered it with both a native struct
  encoding and a flat-column escape hatch (GeoParquet's `covering`), then got
  engines to adopt the type. The same path applies here: the extension type
  is the model, the flat columns of this RFC are the projection that engines
  already understand, and the mapping between the two is mechanical. Until
  the type exists, a table-level metadata key naming a table's locus columns,
  modeled on GeoParquet's `primary_column`, would give engines most of the
  recognition at none of the cost.
