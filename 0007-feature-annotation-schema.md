---
rfc: 7
authors: [Nezar Abdennur]
status: Draft
type: Schema
created: 2026-11-18
discussion: null
supersedes: null
---

# RFC 0007: Arrow schema for feature annotations (GFF3/GTF)

## Summary

Define one Arrow schema, **Feature annotation 0.1**, for records read from GFF3
and GTF files: one row per line, with the nine columns of the text format
mapped onto `chrom`, `source`, `type`, `start`, `end`, `score`, `strand`,
`phase` and a lossless `attribute_pairs` column. Two columns, `id` and
`parent_ids`, promote the identifiers that link rows into a hierarchy. A
typed projection of declared attribute keys is optional. Coordinates, strand,
null and metadata follow RFC 0001. Derived forms (transcript models,
relational tables, typed attribute values) are out of scope. The contract is
the Arrow stream.

## Motivation

GFF3 and GTF are the formats in which gene models are distributed (Ensembl,
GENCODE, RefSeq), and the flat row is the only layout every streaming reader
can produce. Yet the prior-art survey found that no two readers agree on what
a row contains:

- **The attribute column** is a struct of discovered keys (oxbow, Glow, Hail,
  rtracklayer), a map (Exon, duckdb-miint), a list of pairs
  (datafusion-bio-formats, duckhts) or a raw string (bioframe). Struct and
  per-key layouts make the schema depend on the file.
- **Multiple values are lost.** GTF `tag`, which GENCODE repeats on most
  transcripts, is reduced to one value by rtracklayer, ADAM, HTSeq and
  pyranges by default. `Parent=a,b` becomes the single parent `"a,b"` in
  ADAM, datafusion-bio-formats and duckdb-miint.
- **Decoding is partial.** datafusion-bio-formats decodes `%2C` to `,` and
  then joins repeated keys with `,`, so a literal comma and a separator are
  indistinguishable; it does not decode `%25`. Glow decodes nothing.
- **Phase** is `frame` in oxbow and `phase` in datafusion-bio-formats
  regardless of input format. gtfparse turns a missing frame into `0`.
  `?` strand collapses to null in oxbow and Exon.
- **`##FASTA`** ends the scan only in duckhts; other readers skip the
  sequence lines as parse failures, raise, or filter them heuristically.
- **Discontinuous features** (CDS rows sharing one `ID`) are rejected by
  gffutils by default, and no flat reader marks them.

A user who joins a GENCODE table from one reader with a RefSeq table from
another cannot rely on any of these being the same.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174. This RFC follows RFC 0001; rule numbers cited as "RFC
0001 rule N" refer to it.

### Scope

This RFC specifies the feature record type: an interval with a kind, an
identity in a hierarchy, and attributes. It then specifies how GFF3 (v1.26)
and GTF (GTF2.2 and the Ensembl and GENCODE dialects) map onto it, one row per
feature line (RFC 0001 rule 21). The caller tells the producer which format it
is reading; format detection, GFF2 and GFF1 are out of scope. So are derived
representations (transcript models, relational tables, typed attribute
values; see Future possibilities) and storage.

### The feature record type

A feature record is RFC 0003's interval with a kind, an identity and attributes added:

| Part | Columns | What it is |
| --- | --- | --- |
| **Locus** | `chrom`, `start`, `end`, `strand` | where (RFC 0001 rules 1, 3–5, 7–9) |
| **Kind** | `type` | what the feature is; the one required field beyond the locus |
| **Identity** | `id`, `parent_ids` | the feature's name in a hierarchy and the features it belongs to. Several rows may share an `id` and together form one feature |
| **Attributes** | `source`, `score`, `phase`, `attribute_pairs`, `attributes` | fixed attributes the formats give every row, the open-ended key-value bag, and a typed projection of declared keys |

A feature with no hierarchy (no `id`, no parents) is the type with the
identity part empty, which is what most BED-like annotations are once given a
`type`.

| Column            | Logical type                           | Nullable | GFF3 source           | GTF source                        |
| ----------------- | -------------------------------------- | -------- | --------------------- | --------------------------------- |
| `chrom`           | string (RFC 0001 rule 8)               | no       | column 1, seqid       | column 1, seqname                 |
| `start`           | integer (RFC 0001 rule 7)              | no       | column 4              | column 4                          |
| `end`             | integer (RFC 0001 rule 7)              | no       | column 5              | column 5                          |
| `strand`          | string (RFC 0001 rule 9)               | yes      | column 7              | column 7                          |
| `type`            | string                                 | no       | column 3              | column 3, feature                 |
| `id`              | string                                 | yes      | `ID` attribute        | derived (rule 19)                 |
| `parent_ids`      | list<string>                           | no       | `Parent` attribute    | derived (rule 19)                 |
| `source`          | string                                 | yes      | column 2              | column 2                          |
| `score`           | float32                                | yes      | column 6              | column 6                          |
| `phase`           | uint8                                  | yes      | column 8              | column 8, frame                   |
| `attribute_pairs` | list<struct<key: string, value: string>> | no     | column 9              | column 9                          |
| `attributes`      | struct<…: list<string>>                | yes      | declared keys         | declared keys                     |

1. **Names and order.** Producers MUST emit columns under these names. If a
   producer emits all the columns, it SHOULD use the order shown. A producer
   MAY emit a subset (projection), and MAY add extra columns under names not
   used here. Column names within one output MUST be unique. Consumers MUST
   look up columns by name.

2. **Default set.** By default a producer SHOULD emit every column except
   `attributes`, which is emitted when the caller declares keys (rule 12);
   `attribute_pairs` is always present unless projected away.

### Locus

3. **Coordinates.** GFF3 and GTF positions are 1-based closed. The canonical
   output is 0-based half-open (RFC 0001 rule 3): `start` is the text start
   minus one, and `end` is the text end unchanged. A producer MAY emit 1-based
   closed output on request (RFC 0001 rule 4). Every position column MUST
   carry `composeq:base` (RFC 0001 rule 5). A text start greater than the
   text end MUST be reported as an error. An end beyond the landmark's length
   (GFF3 circular landmarks) MUST be kept. A GFF3 zero-length feature (text
   start equal to text end, which the specification glosses as "to the right
   of the indicated base", an insertion point) MUST become the empty interval
   `[end, end)`, not the length-one interval the arithmetic above would give;
   RFC 0003 rule 2 allows it.

4. **`chrom`** is column 1, percent-decoded (rule 16). When the file declares
   `##sequence-region` directives, a producer SHOULD emit `chrom` as a
   dictionary over the declared names in declared order (RFC 0001 rule 8).
   Names not declared are appended (TBD).

5. **`strand`** follows RFC 0001 rule 9: `+` and `-` as written, `?` kept as
   the string `?`, `.` emitted as null.

### Kind and other fixed attributes

6. **`source`** is column 2, percent-decoded. `.` is null (RFC 0001 rule
   14). NCBI writes `BestRefSeq%2CGnomon` here, which decodes to a single
   value containing a comma; it is not split.

7. **`type`** is column 3, percent-decoded, kept as written. For GFF3 it is a
   Sequence Ontology term or accession; for GTF it is the feature name
   (`exon`, `CDS`, `5UTR`, …). Producers MUST NOT validate it against an
   ontology or rewrite it. `.` in this column MUST be reported as an error,
   because both formats require a type. Producers MAY emit `type` as a
   dictionary.

8. **`score`** is column 6 as a 32-bit float. `.` is null. **`phase`** is
   column 8: `0`, `1` or `2`, and null for `.`. GTF calls the column "frame";
   the GTF2.2 formula gives it the same meaning as GFF3 phase, so both land in
   `phase`. Producers MUST NOT substitute `0` for `.`. Any other value MUST be
   reported as an error (RFC 0001 rule 15).

### Identity and hierarchy

9. **`id`** is the GFF3 `ID` attribute value, decoded, or null when the row
    has none. `ID` with more than one value MUST be reported as an error.
    **`parent_ids`** is the list of decoded `Parent` values in file order; a
    row with no `Parent` has no parents, which is the empty list, not null
    (the same rule as RFC 0005's `alt`: a set with nothing in it is a value).
    Both also remain in `attribute_pairs`.
    Producers MUST NOT check that a parent exists in the file; the parent may
    come later, or in another file.

10. **Discontinuous features.** GFF3 lets several rows share one `ID`; they
    together form one feature (a multi-exon CDS, a trans-spliced mRNA). Each
    such row is a row of this schema. Producers MUST NOT merge, deduplicate,
    rename or reject them (RFC 0001 rule 21). Consumers that need one record
    per feature group by `id`. No ordering column is defined for the parts;
    NCBI's `part=X/Y` attribute, where present, stays in `attribute_pairs` (an
    optional `part` column is Unresolved question 1).

### Attributes

11. **`attribute_pairs`** is the lossless catch-all (RFC 0001 rule 17):
    `List<Struct<key: Utf8 non-null, value: Utf8 non-null>>`, one pair per
    value, in file order.
    - A GFF3 attribute with *n* comma-separated values gives *n* consecutive
      pairs with the same key: `Parent=a,b` gives `[{Parent, a}, {Parent,
      b}]`.
    - A GTF key that repeats gives one pair per occurrence, in file order:
      three `tag` attributes give three pairs.
    - A repeated GFF3 key (`Parent=a;Parent=b`, which the specification does
      not forbid) also gives one pair per value.
    - Keys keep the source's spelling and case (RFC 0001 rule 22). `Parent`
      and `parent` are different keys.
    - A `.` in column 9 is a row with no attributes: the empty list, never
      null. The column is non-nullable.

12. **`attributes`** is the typed projection (RFC 0001 rule 18): a nullable struct with one field per declared key, in declaration
    order, each of type `List<Utf8>`. The field is null when the row has no
    such key, and otherwise holds that key's values in file order, as they
    appear in `attribute_pairs`. A key with one value gives a list of length one;
    the type never depends on the data.
    - The key set MUST be fixed before the first batch. It comes from a
      caller declaration, or from a standard list the producer offers:
      the GFF3 reserved attributes (`ID`, `Name`, `Alias`, `Parent`,
      `Target`, `Gap`, `Derives_from`, `Note`, `Dbxref`, `Ontology_term`,
      `Is_circular`) or the GTF mandatory keys (`gene_id`, `transcript_id`;
      TBD whether to add the GENCODE mandatory set).
    - A producer MAY build the declaration by scanning part of the input. The
      declaration is a fact about the source, not the stream: it is already
      visible as the struct's field names, and a producer SHOULD also expose
      the declaration it used out of band (RFC 0001 rule 25), not as a
      metadata key.
    - Values stay strings. Parsing `Dbxref` on its first colon, `Is_circular`
      to a boolean or `exon_number` to an integer is a derived representation
      (Future possibilities).

### Physical types and nulls

13. Logical and physical types follow RFC 0001 rule 6. Positions SHOULD be
    `Int64` (RFC 0001 rule 7). String columns MAY be `Utf8`, `LargeUtf8`,
    `Utf8View` or a dictionary over one of those; `type`, `source` and
    `strand` are good candidates for dictionaries. Lists MAY be `List` or
    `LargeList`. Consumers MUST NOT depend on the name of a list's child
    field.

14. Producers SHOULD set each field's `nullable` flag as in the table. The
    placeholders of these formats are `.` in columns 2, 6, 7 and 8, each of
    which becomes null (RFC 0001 rule 14), and `.` in column 9, which is the
    empty set and becomes an empty `attribute_pairs` (rule 11). Anything a producer cannot parse MUST be
    reported as an error (RFC 0001 rule 15), including a line with fewer than
    nine tab-separated columns, a non-integer position, a non-numeric score
    and an out-of-range phase. Lines MUST NOT be skipped silently.

### Metadata

15. Metadata follows RFC 0001 rules 23–25. A producer SHOULD set
    `composeq:schema` to `feature-annotation/0.1` (name TBD) and SHOULD set
    `composeq:contigs` from `##sequence-region` (rule 20). Every position
    column carries `composeq:base` (rule 3). This RFC defines no other
    metadata key.

    In particular there is no key naming the source format. Rule 19 makes
    `id` and `parent_ids` derived for GTF and transcribed for GFF3, but a
    consumer does not need the format to read them: both columns mean the
    same thing in both cases. A consumer that wants the distinction can
    find it in the data: a row from a GTF file carries `gene_id` and, below
    the gene level, `transcript_id` pairs in `attribute_pairs` and never an `ID`
    pair, while a GFF3 row with a non-null `id` carries an `ID` pair. A
    producer SHOULD also expose the format it was told to read (Scope) out
    of band, next to the directives (rule 20).

### Mapping from GFF3

16. **Percent-decoding.** GFF3 percent-encodes tabs, newlines, `%` and control
   characters anywhere, and `; = & ,` inside column 9. Undoing this needs only
   the field itself (RFC 0001 rule 20), so producers MUST decode every `%XX`
   escape in columns 1, 2, 3 and in every attribute key and value, including
   `%25`. Decoding happens after splitting (rule 17), so a decoded `,` or `;`
   is a literal. A `%` not followed by two hex digits MUST be reported as an
   error (TBD: or kept literally, since some writers never encode `%`).

17. **Column 9 parsing.** Attributes are separated by `;`; each is
    `key=value`. A value is split on every `,` into one value per part, and
    the parts are then percent-decoded. The split applies to every key, not
    only the five the specification lists as multi-valued (see Rationale).
    Quotes are kept as part of the value. Empty attributes (`;;`, a trailing
    `;`) are ignored. `.` in column 9 means no attributes and gives an empty
    list (rule 11). An attribute without `=` MUST be reported as an error (TBD).

### Mapping from GTF

18. **Column 9 parsing.** Attributes are separated by `;`. Each attribute is a
    key, one or more spaces, and a value. A value is either quoted with `"`,
    in which case the quotes are removed and the text inside is kept, or
    unquoted, in which case it is kept as written. GTF defines no escaping
    inside quotes; what a producer does with a `\"` or `\\` it meets there
    is a parsing choice, not this schema's (see Unresolved questions). Unquoted values such as
    GENCODE's `level 2` and `exon_number 1` are kept as the strings `"2"` and
    `"1"`; producers MUST NOT type them. There is no percent-decoding and no
    comma splitting. A trailing `;` and a trailing space are ignored. A `#`
    outside quotes starts a comment that runs to the end of the line (TBD).

19. **`id` and `parent_ids` for GTF.** GTF has no `ID` or `Parent`. Producers
    derive them by `type`:

    | `type`       | `id`            | `parent_ids`      |
    | ------------ | --------------- | ----------------- |
    | `gene`       | `gene_id`       | `[]`              |
    | `transcript` | `transcript_id` | `[gene_id]`       |
    | anything else | null           | `[transcript_id]` |

    A key absent from the row gives null for `id` and an empty list for
    `parent_ids`. This is the rule gffread and BCBio-GFF use to turn GTF into
    a GFF3-style hierarchy. It is part of the base schema because it needs
    only the row (RFC 0001 rule 20): GTF encodes its hierarchy in two
    attributes, and the derivation reads it back.

### Lines that are not features (both formats)

20. **Directives.**
    - `##gff-version` MUST be accepted as the first line of a GFF3 file. A
      value other than `3` (TBD: `3.x`) MUST be reported as an error.
    - `##sequence-region seqid start end`: the producer SHOULD record the
      declared sequences in `composeq:contigs` (RFC 0001 rule 24) as `{name,
      length}` in declared order, where `length` is `end` when `start` is 1
      (a start other than 1 is TBD).
    - Every other `##` directive (including `##gff-version`), and Ensembl's
      `#!` header lines, are facts about the source, not the stream (RFC 0001
      rule 25). They MUST NOT be put in Arrow metadata; a producer SHOULD
      expose them through a side channel, as the lines in file order. `###`
      is a synchronization mark and is dropped. Directives that appear after
      the first batch has been emitted MAY be ignored (TBD).
    - `##FASTA`, or any line beginning with `>`, ends the feature section.
      Producers MUST stop reading there and MUST NOT emit rows or errors for
      the lines that follow.

21. **Comments and blank lines.** Lines beginning with a single `#` and blank
    lines are dropped.

22. All string values are UTF-8. Invalid UTF-8 MUST be reported as an error,
    not replaced (as RFC 0002 rule 6). Lines ending in CRLF MUST be accepted,
    and the `\r` MUST NOT appear in any value.

## Rationale and alternatives

**One row per line, no hierarchy.** A GFF3 parent may come after its
children, `###` is optional, and a child may have several parents. Every
hierarchical layout surveyed (TxDb, EnsDb, gffutils, gffbase, TxParq,
genePred) is built by a full pass and normalization choices, which RFC 0001
rule 20 puts in a later RFC. The flat row is also the only lossless layout.

**`chrom`, not `seqid` or `seqname`** (RFC 0001 rule 1). **`phase`, not
`frame`.** GFF3 defines phase and distinguishes it from frame; GTF2.2's
frame formula yields the same number. ADAM keeps both as separate fields,
leaving one null in every row. oxbow uses `frame` for both formats;
datafusion-bio-formats, Glow and rtracklayer use `phase`.

**`Float32` score.** Both member projects already use it; duckhts, Glow and
Hail use 64-bit. Text has no fixed precision, so RFC 0001 rule 10 does not
decide this, and `Float32` keeps the member projects unchanged.

**A list of pairs as the catch-all.** The candidates with precedent are a map
of lists (Exon GFF, duckhts `attributes_list`, GA4GH), a struct of discovered
keys (oxbow, Glow, Hail, rtracklayer) and a list of pairs
(datafusion-bio-formats, duckhts `attributes_pairs`). Only the list of pairs
has a type that is the same for every file and keeps both the order and the
repetition of keys. The cost is that a key lookup is a list search; the typed
projection (rule 12) exists for that.

**One pair per value, not one pair per key with a list of values.**
`List<Struct<key, values: List<Utf8>>>` would keep `Parent=a,b` as one entry,
but GTF has no multi-value syntax; it repeats the key. Three one-element
lists for `tag` and one two-element list for `Parent` would make the formats
look different for the same thing. The cost is that a writer cannot tell
`Parent=a,b` from `Parent=a;Parent=b`, which GFF3 treats as equivalent (TBD:
confirm).

**Splitting every GFF3 value on commas, not only the reserved keys.** The
specification says `,` must be escaped "when used in other contexts", so an
unescaped comma in any value is a separator by definition. plastid splits
only the reserved keys; rtracklayer splits any column that contains a comma,
which makes the type depend on the data; noodles, Exon, duckhts and gffutils
split everywhere. Only the last rule depends on neither the key nor the data.

**Always `List<Utf8>` in the typed projection.** oxbow makes a key `Utf8` or
`List<Utf8>` depending on whether any scanned value contained a comma;
rtracklayer does the same per column. The type of `Name` then differs between
files, and a scan of 1,024 rows can get it wrong. A list of length one costs
an offsets buffer and nothing else.

**Promoting `id` and `parent_ids`.** ADAM, Glow and GA4GH all promote them,
because the hierarchy is unusable without parsing attributes. GA4GH's single
`parent_id` cannot represent GFF3's multiple parents; a list can. The values
stay in `attribute_pairs` too, which keeps the catch-all lossless.

**Deriving them for GTF.** The alternative is to leave both null for GTF and
let users read `gene_id`/`transcript_id` from the typed projection. That is
format-faithful, but a query for "children of transcript X" is then written
differently for the two formats. The derivation is what gffread and BCBio-GFF
do, and it stays in the base schema because it passes RFC 0001 rule 20's
test: it needs only the row, and it undoes an encoding (GTF's hierarchy is
written as two attributes) rather than making a choice.

**An empty list, not null, for a missing `Parent` and for `.` in column 9.**
A row without `Parent` has no parents, and a row whose column 9 is `.` has no
attributes: in both cases the set is empty, which is a value, not an unknown.
This is the rule RFC 0005 applies to `alt` and `id`, and ADAM's `[]`. An
earlier draft used null, reading RFC 0001 rule 14 as applying to every `.`;
rule 14 maps a placeholder to null because null means *absent*, and an empty
set is not absent. Null is kept for the scalar fields `source`, `score`,
`phase` and `strand`, where `.` does mean no value.

**The typed struct is `attributes`, the catch-all `attribute_pairs`.** The
struct is what a caller who declared keys works with, so it gets the plain
name, as `tags` does in RFC 0006 next to `tags_other`; the catch-all's name
says what it is, a list of pairs.

**Keeping discontinuous features as rows.** gffutils rejects them by default
and renames them under `merge`; gffbase builds a `segments` table for them.
Both are the full-pass behavior RFC 0001 rule 21 forbids in a base schema.
Grouping by `id` is a one-line operation downstream.

**Stopping at `##FASTA`.** Readers that do not stop either skip sequence
lines as parse failures (oxbow, datafusion-bio-formats) or raise (Exon).
Because rule 14 forbids silent skipping, a producer that does not stop would
have to raise on every GFF3 with embedded sequence.

**`##sequence-region` in metadata, other directives out of band.**
`##sequence-region` is the GFF3 equivalent of SAM `@SQ` and VCF `##contig`,
so it feeds `composeq:contigs` where RFC 0001 rule 24 puts those. The rest
(`##gff-version`, `##species`, `#!genome-build`, …) are few, free-form and
needed by no consumer to read a value, so RFC 0001 rule 25 keeps them out of
the stream; a dedicated `composeq:` key would pass RFC 0001 rule 24's absence test,
but would be one more key for no reader. rtracklayer's
`readGFFPragmas` and gffutils' `directives` table are the precedents for
exposing them through a side channel.

**Doing nothing.** Each reader keeps its own attribute layout, and GENCODE's
`tag` values keep disappearing.

## Prior art

Checked against source code and specifications on 2026-11-17.

**Arrow and DataFusion readers.** oxbow (noodles-based, one "GXF" model for
both formats): `seqid`, `Int32`, 1-based by default, `frame: UInt8`, `.` and
`?` strand both null; attributes are an optional struct whose keys are
declared or found by scanning N rows, each `Utf8` or `List<Utf8>` depending
on the data; parse failures are skipped with a warning; no `##FASTA` stop.
datafusion-bio-formats / polars-bio: `chrom`, `UInt32`, 1-based by default
with a schema-metadata flag, `phase: UInt32`, strand kept as `"."`;
`attributes` is `List<Struct<tag, value>>` in file order or flat `Utf8`
columns for declared keys; GFF3 commas are not split, decoding skips `%25`,
and flattened GTF repeats are joined with `,`. Exon / biobear (dormant):
`seqname`, `Int64`, 1-based, `phase: Utf8`, GFF attributes
`Map<Utf8, List<Utf8>>` and GTF `Map<Utf8, Utf8>` with duplicate keys.

**DuckDB.** duckhts keeps the raw attribute string by default, with map,
map-of-lists and ordered `LIST(STRUCT(key, value, idx))` options, and stops
at `##FASTA`; strand and frame stay `"."`. duckdb-miint uses 1-based
half-open `position`/`stop_position` and a percent-decoded
`MAP(VARCHAR, VARCHAR)` with commas not split.

**Spark, Hail, ADAM.** Glow reads GFF3 only, 0-based half-open, one column
per tag from a full pass with reserved tags typed (`parent: array<string>`),
no percent-decoding. Hail `import_gtf` reads GTF only into a 1-based interval
key with one `str` field per key from a whole-table aggregation. ADAM's
`Feature` is 0-based half-open with `featureId`, `parentIds: array<string>`,
separate `phase` and `frame` fields and a strand enum that keeps
`INDEPENDENT` distinct from `UNKNOWN`; its GTF regex drops unquoted values,
`Parent=a,b` becomes one parent, and the remainder map keeps the last value.

**Bioconductor.** rtracklayer `readGFF` builds one column per tag from a
first pass; the reserved multi-value tags and any column containing a comma
become `CharacterList`, split and decoded; GTF repeats keep the last value.
GenomicFeatures TxDb and ensembldb EnsDb are relational layouts with
`exon_rank`/`exon_idx`, shared exons and (txdbmaker) the stop codon merged
into CDS. TxParq writes per-level Parquet tables for GENCODE with `level` and
`exon_number` typed and `tag` joined with `;`.

**Python and command-line tools.** gffutils (SQLite, JSON attribute lists,
duplicate IDs rejected by default), gffbase (DuckDB `features` + `segments` +
long `attributes` + `edges`, the closest normalized columnar model), pyranges
and gtfparse (one column per key, last value or `,`-joined; gtfparse fills
frame with 0), BCBio-GFF and gffread (synthesize GTF IDs and Parents from
`transcript_id`/`gene_id`), AGAT (expands multi-parent exons into one copy
per parent).

**Specifications and data sources.** GFF3 v1.26, GTF2.2, Ensembl ("a key can
be repeated"), GENCODE (unquoted `level` and `exon_number`; `tag`, `ccdsid`,
`ont` repeat), NCBI RefSeq GFF3 (`part=X/Y`, percent-encoded `source`), UCSC
genePred and bigGenePred (the transcript-row model), GA4GH `Feature`
(retired; single `parent_id`, typed `AttributeValue`).

**What this RFC takes from them.** The list of pairs from
datafusion-bio-formats and duckhts; splitting and decoding from noodles, Exon
and rtracklayer; `parent_ids` as a list from ADAM; the GTF derivation from
gffread; the `##FASTA` stop from duckhts. What it rejects: data-dependent
attribute types (oxbow, rtracklayer), last-value and joined repeats (ADAM,
gtfparse, TxParq), 1-based half-open (duckdb-miint), and silent skipping of
unparseable lines (oxbow, datafusion-bio-formats).

## Migration

- **oxbow:** rename `seqid` to `chrom` and `frame` to `phase`; default to
  0-based half-open with `composeq:base` labels, keeping `coords="11"` as the
  labeled alternative; emit `Int64` positions; keep `?` distinct from null;
  add `id` and `parent_ids`; add the `attribute_pairs` list of pairs as the default
  column and move the current struct (with its scan) to the `attributes`
  projection, every field `List<Utf8>`, keys in declaration order rather than
  alphabetical; report errors instead of null for attribute parse failures and
  instead of skipping unparseable lines; stop at `##FASTA`; set
  `composeq:contigs` from `##sequence-region` and expose the other
  directives and the attribute declaration out of band, as `chrom_names`
  and `chrom_sizes` already are. These are breaking changes and need a
  matching version bump.
- **datafusion-bio-formats / polars-bio:**
  - default to 0-based half-open and replace
    `bio.coordinate_system_zero_based` with `composeq:base` (RFC 0001
    Migration);
  - rename the struct field `tag` to `key`; split GFF3 values on unescaped
    commas; decode every percent escape, including `%25`; stop stripping
    quotes from GFF3 values;
  - in the flat projection, emit `List<Utf8>` instead of joining GTF repeats
    with `,` and keeping the last GFF3 value;
  - emit null for `.` strand and `source` instead of the literal string;
    narrow `phase` to `UInt8` or keep `UInt32` (TBD whether RFC 0001 rule 6
    treats them as equivalent);
  - add `id` and `parent_ids`; stop at `##FASTA`; report errors instead of
    skipping lines in the fast path.
- **Exon / biobear** (dormant) and **Glow** are not member projects; for
  comparison: Exon would rename `seqname`, change `phase` from `Utf8` to
  `UInt8`, replace its maps with the list of pairs and keep `?`. Glow already
  uses 0-based half-open but would need percent-decoding, the catch-all
  instead of a full-pass per-tag schema, and exact key matching.
- **Existing Parquet files** from oxbow and datafusion-bio-formats keep their
  current column names and coordinate conventions. Their attribute columns
  cannot be converted to this schema without re-reading the source, because
  comma splitting (datafusion-bio-formats) and the error-versus-null
  distinction (oxbow) are not recoverable from the written data.

## Conformance

The suite will provide GFF3 and GTF input files and their expected output as
Arrow IPC, in both coordinate conventions. It tests the mapping from lines to
rows, not parsing beyond what the Specification states. Fixtures:

- **GFF3 multi-value:** `Parent=a,b` gives `parent_ids = ["a", "b"]` and two
  `attribute_pairs` entries; `Parent=a;Parent=b` gives the same; a row with no
  `Parent` gives `parent_ids = []`.
- **Percent-encoding:** `%3B`, `%3D`, `%2C` and `%25` decode to `;`, `=`, `,`
  and `%` with no further splitting; a value with both `%2C` and an unescaped
  `,` gives two values, one containing a comma; `source` of
  `BestRefSeq%2CGnomon` decodes to one string.
- **GTF repeated keys:** `tag` three times gives three pairs in file order,
  and `attributes.tag` a list of three.
- **Discontinuous CDS:** three rows sharing one `ID` give three rows with the
  same `id`, none dropped.
- **Zero-length feature:** GFF3 `start == end == 100` gives the empty interval
  `[100, 100)`; a `.` in column 9 gives an empty `attribute_pairs`, not null.
- **Strand and placeholders:** `?` gives `"?"`; `.` gives null in `strand`,
  `source`, `score` and `phase` (column 9's `.` is the empty list, above);
  `.` in `type` is an error; phase
  `3` is an error.
- **`##FASTA`:** only the rows before it are emitted; a bare `>` line has the
  same effect.
- **Directives:** two `##sequence-region` lines give `composeq:contigs` in
  order and, when emitted, a `chrom` dictionary in that order;
  `##gff-version 3`, `##species` and `#!genome-build` produce no rows and no
  metadata key other than `composeq:contigs`; `###` and `#` comments
  produce nothing. What the side channel carries is not tested here.
- **GTF quoting and derivation:** `level 2;` gives the string `"2"`;
  `gene_name "A B";` gives `A B`; a trailing `;` is ignored; `gene`,
  `transcript` and `exon` rows give the `id`/`parent_ids` of rule 19.
- **Typed projection:** a declared key absent from a row gives null; present
  once gives a one-element list; an undeclared key is only in
  `attribute_pairs`.
- **CRLF:** a CRLF file gives the same table as its LF twin.
- **Errors:** eight columns; a non-integer start; start greater than end;
  invalid UTF-8; a GFF3 attribute with no `=`.
- **Coordinates:** both conventions give the same `end`, `start` values that
  differ by one, and the labels of RFC 0001 rule 5.

## What would make this a mistake

- **The list of pairs is too slow to use.** If every consumer's first step
  is to turn `attribute_pairs` into a map or struct, the catch-all should have
  been a map of lists, and key order would not have mattered.
- **Splitting every GFF3 value on commas breaks real data.** Writers that
  never escape exist. If `Note` and `product` values routinely come back in
  pieces, the split should have been limited to the reserved keys.
- **The GTF derivation of `id`/`parent_ids` is wrong often enough** (files
  with no transcript rows, `transcript_id ""`, Ensembl versioned ids) that
  users ignore the columns for GTF and parse attributes anyway.
- **Nobody groups by `id`.** If every consumer of GFF3 CDS rows wants one
  record per feature, a `part` column, or a merged form, should have been in
  the base schema.
- **The flat row is not what people use.** If every pipeline reads the
  transcript-model table, built once and cached, the precision spent on a
  streaming base schema bought little.

## Unresolved questions

1. **A `part` column.** Should rows of a discontinuous feature carry an
   ordinal (file order, or NCBI's `part=X/Y` when present)? File order is not
   guaranteed (question 3).
2. **Directives and `composeq:contigs`.** What `length` a
   `##sequence-region` whose start is not 1 contributes; whether a
   `##sequence-region` after the first batch, which cannot reach schema
   metadata, is ignored or an error.
3. **Row order.** Should producers guarantee file order (RFC 0002 unresolved
   question 1)?
4. **Lenient parsing.** These are things real files do that neither format
   defines, so a producer has to choose, and the schema does not choose for
   it; a producer states its choices out of band (RFC 0001 rule 25).
   Backslash escapes (`\"`, `\\`) inside GTF quoted values, which some
   writers emit and noodles decodes; `#` comments
   at the end of a GTF line; a `%` not followed by two hex digits; whether a
   `.` phase on a CDS row is an error (both formats require it there).

## Future possibilities

- **Transcript-model table.** One row per transcript with `exons:
  List<Struct<start, end, …>>` and a CDS span, following UCSC genePred,
  bigGenePred and BED12. It needs a full pass and these normalization rules,
  which the derived-representations RFC must settle: whether the stop codon
  is inside the CDS (GTF2.2 excludes it; txdbmaker merges it); exon rank in
  transcription order (TxDb `exon_rank`, GENCODE `exon_number`) versus genomic
  order (genePred, NCBI); whether an exon shared by several transcripts is
  deduplicated (TxDb) or expanded (AGAT); how discontinuous CDS rows become
  per-exon CDS parts with phase.
- **Relational tables.** `features` plus `edges(parent, child)` and a
  `segments` table, as gffbase and gffutils do: the flat rows with
  `parent_ids` exploded, which can be a view.
- **Typed attribute values.** `Dbxref` and `Ontology_term` split on the first
  colon, `Is_circular` as boolean, `exon_number` and `level` as integers,
  `Target` as a struct. GA4GH's `AttributeValue` is the precedent.
- **Attribute schema registry.** Named declarations for the GENCODE, Ensembl
  and RefSeq key sets, so that `attributes` is the same in every
  producer for those sources.
- **Writing.** Percent-encoding, GTF quoting and directive emission for round
  trips; gffutils' `dialect` records formatting quirks for this.
- **GFF2** would need its own column 9 rules.
- **Relaxed decoding** as RFC 0001 Future possibilities describes, with an
  `_errors` column, replacing oxbow's current warn-and-skip.
