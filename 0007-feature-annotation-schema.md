---
rfc: 7
authors: [Nezar Abdennur]
status: Draft
type: Schema
created: 2026-11-18
discussion:
supersedes:
---

# RFC 0007: Arrow schema for feature annotations (GFF3/GTF)

## Summary

Define one Arrow schema, **feature 0.1**, for records defining hierarchical
genomic features, such as genes and transcripts and their parts, with one row
per part. The model is based on the GFF (general feature format) and GTF (gene
transfer format).

The required columns are the locus (`chrom`, `start`, `end`, `strand`), the
feature `type`, the identifiers `id` and `parent_ids` that link rows into a
hierarchy, and the `phase` of rows describing coding . A feature that is not
part of a hierarchy is assigned a null `id` and an empty `parent_ids`.

The optional columns are `source`, `score`, a typed projection of declared
attribute keys (`attributes`), and a catch-all column for the undeclared
attributes.

Coordinates, strand, null and metadata follow RFC 0001. Derived forms
(transcript models, relational tables, typed attribute values) are out of scope.
The contract is the Arrow stream.

## Motivation

GFF3 and GTF are the formats in which gene models are distributed, and the flat
row is the only layout every streaming reader can produce. Yet readers disagree
on what a row contains. Column 9 becomes a struct of discovered keys, a map, a
list of pairs or a raw string, and the struct and per-key layouts make the
schema depend on the file. Repeated values (GTF's `tag`, GFF3's `Parent=a,b`)
are reduced to one, and percent-decoding is partial, so a literal comma and a
separator cannot be told apart. A user who joins a GENCODE table from one reader
with a RefSeq table from another cannot rely on the rows meaning the same thing.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174. This RFC follows RFC 0001; rule numbers cited as "RFC 0001
rule N" refer to it.

### Scope

This RFC specifies the feature record type: an interval with a kind, an identity
in a hierarchy, and attributes. It also specifies how GFF3 (v1.26) and GTF
(GTF2.2 and the Ensembl and GENCODE dialects) map onto it. Derived
representations are out of scope.

### The feature record type

A feature record is RFC 0003's interval with a kind, an identity, coding phase,
and attributes added:

| Part           | Columns                                             | Required | What it is                                                                                                                      |
| -------------- | --------------------------------------------------- | -------- | ------------------------------------------------------------------------------------------------------------------------------- |
| **Locus**      | `chrom`, `start`, `end`, `strand`                   | yes      | where (RFC 0001 rules 1, 3–4, 6–8)                                                                                              |
| **Kind**       | `type`                                              | yes      | what the feature is                                                                                                             |
| **Identity**   | `id`, `parent_ids`                                  | yes      | the feature's name in a hierarchy and the features it belongs to. Several rows may share an `id` and together form one feature  |
| **Coding**     | `phase`                                             | yes      | where the first whole codon starts in a coding feature; null on other rows                                                      |
| **Attributes** | `source`, `score`, `attributes_other`, `attributes` | no       | fixed attributes the formats give every row, the key-value pairs no other column holds, and a typed projection of declared keys |

These expand as follows:

| Column             | Logical type                               | Nullable |
| ------------------ | ------------------------------------------ | -------- |
| `chrom`            | string (RFC 0001 rule 7)                   | no       |
| `start`            | integer (RFC 0001 rule 6)                  | no       |
| `end`              | integer (RFC 0001 rule 6)                  | no       |
| `strand`           | string (RFC 0001 rule 8)                   | yes      |
| `type`             | string                                     | no       |
| `id`               | string                                     | yes      |
| `parent_ids`       | list<string>                               | no       |
| `phase`            | uint8                                      | yes      |
| `source`           | string                                     | yes      |
| `score`            | float32                                    | yes      |
| `attributes`       | struct\<…: string or list<string>>         | yes      |
| `attributes_other` | list\<struct\<key: string, value: string>> | no       |

1. **Names and order.** Producers MUST emit columns under these names. If a
   producer emits all the columns, it SHOULD use the order shown. Projections
   and extra columns follow RFC 0001 rule 15; an extra column MUST NOT reuse
   these names.

2. **Required and optional columns.** A producer MUST emit `chrom`, `start`,
   `end`, `strand`, `type`, `id`, `parent_ids` and `phase` for every input,
   unless the caller requests a projection (RFC 0001 rule 15). This holds even
   when a column has no values: `id` is all null and `parent_ids` all empty in a
   file with no hierarchy, and `phase` is all null in a file with no coding
   rows. `source`, `score` and `attributes_other` (rule 15) are optional, and a
   producer MAY offer them. `attributes` is emitted when the caller declares
   keys (rule 14).

### Locus

3. **Coordinates.** The canonical output is 0-based half-open (RFC 0001 rule 3).
   A producer MAY emit 1-based closed output on request, labeled as RFC 0001
   rule 4 says.

4. **`chrom`**. A producer MAY emit it as a dictionary, in an order the caller
   chooses (RFC 0001 rule 7).

5. **`strand`** follows RFC 0001 rule 8: `+` and `-` as written, `?` kept as the
   string `?`, no strand emitted as null.

### Kind and coding phase

6. **`type`** is a string, kept as written. Producers MUST NOT validate it
   against an ontology or rewrite it. It is never null. Producers MAY emit the
   column as a dictionary.

7. **`phase`** is `0`, `1` or `2`, or null when the source gives no phase.
   Producers MUST NOT substitute `0` for a missing phase. Any other value MUST
   be reported as an error.

### Identity and hierarchy

08. **`id`** is the feature's identifier, or null when the source gives none. A
    row has at most one identifier; a source that gives a row more than one MUST
    be reported as an error.

09. **`parent_ids`** lists the identifiers of the features the row belongs to,
    in source order. It is empty when the row has no parent.

10. **Promoted attributes.** When a source carries the identity as attributes,
    as GFF3 and GTF do (rule A5), the attributes taken for `id` and `parent_ids`
    MUST NOT also appear in `attributes_other`.

11. **Discontinuous features.** Several rows MAY share one `id` and together
    form a single feature: a multi-exon CDS, a trans-spliced mRNA. Producers
    MUST NOT merge, deduplicate, rename or reject such rows. No ordering column
    is defined for the parts of a discontinuous feature.

### Fixed and variable attributes

12. **`source`** is a string, or null when the source gives none (RFC 0001 rule
    10).

13. **`score`** is a 32-bit float, or null when the source gives none.

14. **`attributes`** is a typed projection (RFC 0001 rule 13): a nullable struct
    with one field per declared key, in declaration order. Each key is declared
    as a string or as a list, and the declaration fixes its type:

    - A key declared as a string is `Utf8` and holds the key's one value. A row
      that gives the key more than one value MUST be reported as an error (RFC
      0001 rules 11 and 13).
    - A key declared as a list is `List<Utf8>` and holds the key's values in
      source order. A key with one value gives a list of length one.

    The field is null when the row has no such key. The key set and each key's
    kind MUST be fixed before the first batch (RFC 0001 rule 13). How a producer
    arrives at them is its own concern. Values stay strings. Parsing `Dbxref` on
    its first colon, `Is_circular` to a boolean or `exon_number` to an integer
    is a derived representation (Future possibilities).

15. **`attributes_other`** is the catch-all, which a producer MAY offer (RFC
    0001 rule 13): `List<Struct<key: Utf8 non-null, value: Utf8 non-null>>`. It
    holds, in source order, every attribute of the row that no other column
    holds: not a declared key (rule 14), and not one taken for `id` or
    `parent_ids` (rule 10). It has one pair per value, so a key with *n* values
    gives *n* consecutive pairs with the same key. Keys keep the source's
    spelling and case (RFC 0001 rule 14), so `Parent` and `parent` are different
    keys. The column is never null: a row with no attributes left has an empty
    list.

### Physical types and nulls

16. Logical and physical types follow RFC 0001 rules 5–7: strings as RFC 0001
    rule 7 lists for `chrom`, lists as `List` or `LargeList`, positions
    preferably `Int64`. `type`, `source` and `strand` are good candidates for
    dictionaries.

17. Producers SHOULD set each field's `nullable` flag as in the table. A
    placeholder that means no data becomes null (RFC 0001 rule 10); rule A3
    lists the placeholders of GFF3 and GTF. Anything a producer cannot parse
    from a source MUST be reported as an error (RFC 0001 rule 11). Records MUST
    NOT be skipped silently.

### Metadata

18. Metadata follows RFC 0001 rule 16. A producer SHOULD set `composeq:schema`
    to `annotation/0.1`; `start` carries `composeq:base` on 1-based output (rule
    3). This RFC defines no other metadata key.

### Mapping from GFF3 and GTF

#### Both formats

A1. **Columns.** The columns come from these parts of a feature line:

| Column             | GFF3                | GTF                 |
| ------------------ | ------------------- | ------------------- |
| `chrom`            | column 1, seqid     | column 1, seqname   |
| `start`            | column 4            | column 4            |
| `end`              | column 5            | column 5            |
| `strand`           | column 7            | column 7            |
| `type`             | column 3            | column 3, feature   |
| `id`               | `ID` attribute      | derived (rule A11)  |
| `parent_ids`       | `Parent` attribute  | derived (rule A11)  |
| `phase`            | column 8            | column 8, frame     |
| `source`           | column 2            | column 2            |
| `score`            | column 6            | column 6            |
| `attributes`       | declared keys       | declared keys       |
| `attributes_other` | column 9, remainder | column 9, remainder |

A2. **Coordinates.** GFF3 and GTF positions are 1-based closed, so `start` is
the text start minus one, and `end` is the text end. A text start equal to the
text end MUST be read as a one-base feature, not as an empty one, since the two
cannot be told apart in 1-based closed notation. A text start greater than the
text end MUST be reported as an error.

A3. **Placeholders and errors.** `.` in columns 2, 6, 7 and 8 means no data and
becomes null. `.` in column 3 MUST be reported as an error, because both formats
require a type. `.` in column 9 means no attributes and gives an empty
`attributes_other`. GTF calls column 8 "frame"; it has the same meaning as GFF3
phase. A line with fewer than nine tab-separated columns, a non-integer
position, a non-numeric score, and a phase other than `0`, `1`, `2` or `.` MUST
be reported as errors.

A4. **`type`.** For GFF3, column 3 is a Sequence Ontology term or accession. For
GTF it is a feature name (`exon`, `CDS`, `5UTR`, …).

A5. **Identity.** For GFF3, `id` is the decoded `ID` value, and `parent_ids` is
the list of decoded `Parent` values in source order. An `ID` with more than one
value MUST be reported as an error. For GTF, both are derived (rule A11). The
attributes left out of `attributes_other` (rule 10) are `ID` and `Parent` for
GFF3, and for GTF the `gene_id` and `transcript_id` pairs that rule A11 takes
for the row's type. An exon's `gene_id` therefore stays in `attributes_other`,
while a transcript's does not.

A6. **Multiple values.** A GFF3 attribute with *n* comma-separated values gives
*n* values for its key: `Parent=a,b` gives `[{Parent, a}, {Parent, b}]` in
`attributes_other`. A GTF key that repeats gives one value per occurrence, in
source order: three `tag` attributes give three pairs. Either form is more than
one value for a key declared as a string (rule 14).

A7. **Contigs.** A file's `##sequence-region` directives give one order a
producer can offer for a `chrom` dictionary, and their extents give contig
lengths (RFC 0001 rule 17) when the file has them. A name not in the
dictionary's seed is appended, not an error.

#### GFF3

A8. **Column 9 parsing.** Attributes are separated by `;`, and each is
`key=value`. Within column 9, `;`, `=`, `&` and `,` are reserved and are
percent-encoded when they appear as text. A value is split on every unescaped
`,` into one value per part, and the parts are then percent-decoded (rule A9).
This applies to every key. Quotes are kept as part of the value. GFF3 does not
allow comments at the end of a line.

A9. **Percent-decoding.** GFF3 percent-encodes tabs, newlines, `%` and control
characters anywhere, and `; = & ,` inside column 9. Undoing this needs only the
field itself, so producers MUST decode every `%XX` escape in columns 1, 2, 3 and
in every attribute key and value, including `%25`. Decoding happens after
splitting. Only column 9 is split, so NCBI's `BestRefSeq%2CGnomon` in column 2
decodes to a single value containing a comma.

#### GTF

A10. **Column 9 parsing.** Attributes are separated by `;`. Each attribute is a
key, one or more spaces, and a value. A trailing `;` and a trailing space SHOULD
be ignored. A value is either quoted with `"`, in which case the quotes are
removed and the text inside is kept, or unquoted, in which case it is kept as
written. GTF defines no escaping inside quotes, no percent-decoding and no comma
splitting. An unquoted `#` starts a comment that runs to the end of the line. In
GTF, a comment can start anywhere, not just the beginning of a line.

A11. **`id` and `parent_ids` for GTF.** GTF has no `ID` or `Parent`. GTF encodes
its hierarchy using one of two attributes per row, depending on the `type`
field. Producers MUST derive `id` and `parent_ids` as follows:

| `type`        | `id`            | `parent_ids`      |
| ------------- | --------------- | ----------------- |
| `gene`        | `gene_id`       | `[]`              |
| `transcript`  | `transcript_id` | `[gene_id]`       |
| anything else | null            | `[transcript_id]` |

A key absent from the row gives null for `id` and an empty list for
`parent_ids`. This is the same rule gffread and BCBio-GFF use to turn GTF into a
GFF3-style hierarchy.

#### Lines that are not features (both formats)

A12. **Directives.**

- Every `##` directive (including `##gff-version` and `##sequence-region`), and
  Ensembl's `#!` header lines, are facts about the source, not the stream (RFC
  0001 rule 16). They MUST NOT be put in Arrow metadata; a producer SHOULD
  expose them through a side channel, as the lines in file order. `###` is a
  synchronization mark and is dropped. Directives that appear after the first
  batch has been emitted MAY be ignored.
- `##FASTA`, or any line beginning with `>`, ends the feature section. Producers
  MUST stop reading there and MUST NOT emit rows or errors for the lines that
  follow.

A13. **Comments and blank lines.** Lines beginning with a single `#` and blank
lines are dropped.

A14. All string values are UTF-8. Invalid UTF-8 MUST be reported as an error,
not replaced (as RFC 0002 rule 5). Lines ending in CRLF MUST be accepted, and
the `\r` MUST NOT appear in any value.

#### Input the specifications leave undefined

Neither specification says how to read many things that real files contain. This
RFC maps the concepts of a well-formed file to Arrow and does not rule on every
malformed or ambiguous encoding. We list some example undefined or ambiguous
situations and provide recommendations but no ruling:

- A GFF3 key appears more than once in a row (`Parent=a;Parent=b`). Recommend:
  read as one key whose values are those of every occurrence, in source order.
  This is the same result as `Parent=a,b`.
- An attribute with a key and no value (e.g., a GFF3 attribute without `=`, a
  GTF attribute without a value). Recommend: report an error.
- A literal `%` not followed by two hex digits appears in GFF3 attributes rather
  than being percent-encoded. Recommend: keep as written.
- Backslash escapes `\"` or `\\` in GTF quoted values. Recommend: do not decode.
- An empty attribute (`;;`) or a trailing `;` at the end of column 9. Recommend:
  ignore.
- Whitespace at the start and end of a GFF3 key or value. Recommend: trim.
- A comma left unescaped in a free text value, such as a `Note`. Recommend:
  split it like any other comma, since it cannot be told apart from a separator.
- A disallowed `.` phase on a CDS row. Recommend: read as null.

## Rationale and alternatives

**Start equal to end is one base.** The GFF3 specification also uses start equal
to end for zero-length features such as insertion sites, "to the right of the
indicated base". The same text is how every one-base feature is written, and
nothing in a line distinguishes the two, so reading it as a point would empty
every SNV and single-base exon. Readers (pysam, gffutils, bioframe) read one
base. A caller who knows a file's insertion sites can turn those rows into empty
intervals after reading.

**One row per line, no hierarchy.** A GFF3 parent may come after its children,
`###` is optional, and a child may have several parents. Every hierarchical
layout surveyed (TxDb, EnsDb, gffutils, gffbase, TxParq, genePred) is built by a
full pass and normalization choices, which RFC 0001, Scope puts in a later RFC.
The flat row is also the only lossless layout.

**`chrom`, not `seqid` or `seqname`** (RFC 0001 rule 1). **`phase`, not
`frame`.** GFF3 defines phase and distinguishes it from frame; GTF2.2's frame
formula yields the same number. ADAM keeps both as separate fields, leaving one
null in every row. oxbow uses `frame` for both formats; datafusion-bio-formats,
Glow and rtracklayer use `phase`.

**`Float32` score.** Both member projects already use it; duckhts, Glow and Hail
use 64-bit. Text has no fixed precision, so RFC 0001 rule 9 does not decide
this, and `Float32` keeps the member projects unchanged.

**A list of pairs as the catch-all.** The candidates with precedent are a map of
lists (Exon GFF, duckhts `attributes_list`, GA4GH), a struct of discovered keys
(oxbow, Glow, Hail, rtracklayer) and a list of pairs (datafusion-bio-formats,
duckhts `attributes_pairs`). Only the list of pairs has a type that is the same
for every file and keeps both the order and the repetition of keys. The cost is
that a key lookup is a list search; the typed projection (rule 14) exists for
that.

**One pair per value, not one pair per key with a list of values.**
`List<Struct<key, values: List<Utf8>>>` would keep `Parent=a,b` as one entry,
but GTF has no multi-value syntax; it repeats the key. Three one-element lists
for `tag` and one two-element list for `Parent` would make the formats look
different for the same thing. The cost is that a writer cannot tell `Parent=a,b`
from `Parent=a;Parent=b`, which the section on undefined input recommends
reading the same way.

**Splitting every GFF3 value on commas, not only the reserved keys.** The
specification says `,` must be escaped "when used in other contexts", so an
unescaped comma in any value is a separator by definition. plastid splits only
the reserved keys; rtracklayer splits any column that contains a comma, which
makes the type depend on the data; noodles, Exon, duckhts and gffutils split
everywhere. Only the last rule depends on neither the key nor the data.

**Declared string or list in the typed projection.** Most keys have one value
per row, and making every key a list would turn each lookup into an index
(`attributes.gene_name[0]`). oxbow and rtracklayer instead choose `Utf8` or
`List<Utf8>` for each key from the data, by whether any scanned value contained
a comma. The type of `Name` then differs between files, and a scan of the first
rows can choose wrong without notice. Here each key is declared as a string or a
list before the first batch, so its type follows from the declaration alone. A
scan is still one way to arrive at a declaration, but a later row with more
values than a string key allows is an error, not a silent change of type. RFC
0006 treats SAM tags the same way.

**Promoting `id` and `parent_ids`.** ADAM, Glow and GA4GH all promote them,
because the hierarchy is unusable without parsing attributes. GA4GH's single
`parent_id` cannot represent GFF3's multiple parents; a list can. The values
leave `attributes_other`: the catch-all holds what no other column holds (RFC
0001 rule 13), and column 9 can be rebuilt from the row.

**Deriving them for GTF.** The alternative is to leave both null for GTF and let
users read `gene_id`/`transcript_id` from the typed projection. That is
format-faithful, but a query for "children of transcript X" is then written
differently for the two formats. The derivation is what gffread and BCBio-GFF
do, and it stays in the schema because it passes RFC 0001, Scope's test: it
needs only the row, and it undoes an encoding (GTF's hierarchy is written as two
attributes) rather than making a choice.

**An empty list, not null, for a missing `Parent` and for `.` in column 9.** A
row without `Parent` has no parents, and a row whose column 9 is `.` has no
attributes: in both cases the set is empty, which is a value, not an unknown.
This is the rule RFC 0005 applies to `alt` and `id`, and ADAM's `[]`. An earlier
draft used null, reading RFC 0001 rule 10 as applying to every `.`; rule 14 maps
a placeholder to null because null means *absent*, and an empty set is not
absent. Null is kept for the scalar fields `source`, `score`, `phase` and
`strand`, where `.` does mean no value.

**The typed struct is `attributes`, the catch-all `attributes_other`.** The
struct is what a caller who declared keys works with, so it gets the plain name,
as `tags` does in RFC 0006 next to `tags_other`; the catch-all is named for the
struct it completes (RFC 0001 rule 13). It is a list of pairs rather than a map
because GFF keys repeat and their order is data.

**Keeping discontinuous features as rows.** gffutils rejects them by default and
renames them under `merge`; gffbase builds a `segments` table for them. Both are
the full-pass behavior RFC 0001, Scope keeps out of the schema. Grouping by `id`
is a one-line operation downstream.

**Stopping at `##FASTA`.** Readers that do not stop either skip sequence lines
as parse failures (oxbow, datafusion-bio-formats) or raise (Exon). Because rule
14 forbids silent skipping, a producer that does not stop would have to raise on
every GFF3 with embedded sequence.

**Directives out of band.** `##sequence-region` is the GFF3 equivalent of SAM
`@SQ` and VCF `##contig`, and goes where those go. The directives are few,
free-form and needed by no consumer to read a value, so RFC 0001 rule 16 keeps
them out of the stream; a dedicated `composeq:` key would pass RFC 0001 rule
16's absence test, but would be one more key for no reader. rtracklayer's
`readGFFPragmas` and gffutils' `directives` table are the precedents for
exposing them through a side channel.

**Doing nothing.** Each reader keeps its own attribute layout, and GENCODE's
`tag` values keep disappearing.

## Prior art

Checked against source code and specifications on 2026-11-17.

**Arrow and DataFusion readers.** oxbow (noodles-based, one "GXF" model for both
formats): `seqid`, `Int32`, 1-based by default, `frame: UInt8`, `.` and `?`
strand both null; attributes are an optional struct whose keys are declared or
found by scanning N rows, each `Utf8` or `List<Utf8>` depending on the data;
parse failures are skipped with a warning; no `##FASTA` stop.
datafusion-bio-formats / polars-bio: `chrom`, `UInt32`, 1-based by default with
a schema-metadata flag, `phase: UInt32`, strand kept as `"."`; `attributes` is
`List<Struct<tag, value>>` in file order or flat `Utf8` columns for declared
keys; GFF3 commas are not split, decoding skips `%25`, and flattened GTF repeats
are joined with `,`. Exon / biobear (dormant): `seqname`, `Int64`, 1-based,
`phase: Utf8`, GFF attributes `Map<Utf8, List<Utf8>>` and GTF `Map<Utf8, Utf8>`
with duplicate keys.

**DuckDB.** duckhts keeps the raw attribute string by default, with map,
map-of-lists and ordered `LIST(STRUCT(key, value, idx))` options, and stops at
`##FASTA`; strand and frame stay `"."`. duckdb-miint uses 1-based half-open
`position`/`stop_position` and a percent-decoded `MAP(VARCHAR, VARCHAR)` with
commas not split.

**Spark, Hail, ADAM.** Glow reads GFF3 only, 0-based half-open, one column per
tag from a full pass with reserved tags typed (`parent: array<string>`), no
percent-decoding. Hail `import_gtf` reads GTF only into a 1-based interval key
with one `str` field per key from a whole-table aggregation. ADAM's `Feature` is
0-based half-open with `featureId`, `parentIds: array<string>`, separate `phase`
and `frame` fields and a strand enum that keeps `INDEPENDENT` distinct from
`UNKNOWN`; its GTF regex drops unquoted values, `Parent=a,b` becomes one parent,
and the remainder map keeps the last value.

**Bioconductor.** rtracklayer `readGFF` builds one column per tag from a first
pass; the reserved multi-value tags and any column containing a comma become
`CharacterList`, split and decoded; GTF repeats keep the last value.
GenomicFeatures TxDb and ensembldb EnsDb are relational layouts with
`exon_rank`/`exon_idx`, shared exons and (txdbmaker) the stop codon merged into
CDS. TxParq writes per-level Parquet tables for GENCODE with `level` and
`exon_number` typed and `tag` joined with `;`.

**Python and command-line tools.** gffutils (SQLite, JSON attribute lists,
duplicate IDs rejected by default), gffbase (DuckDB `features` + `segments` +
long `attributes` + `edges`, the closest normalized columnar model), pyranges
and gtfparse (one column per key, last value or `,`-joined; gtfparse fills frame
with 0), BCBio-GFF and gffread (synthesize GTF IDs and Parents from
`transcript_id`/`gene_id`), AGAT (expands multi-parent exons into one copy per
parent).

**Specifications and data sources.** GFF3 v1.26, GTF2.2, Ensembl ("a key can be
repeated"), GENCODE (unquoted `level` and `exon_number`; `tag`, `ccdsid`, `ont`
repeat), NCBI RefSeq GFF3 (`part=X/Y`, percent-encoded `source`), UCSC genePred
and bigGenePred (the transcript-row model), GA4GH `Feature` (retired; single
`parent_id`, typed `AttributeValue`).

**What this RFC takes from them.** The list of pairs from datafusion-bio-formats
and duckhts; splitting and decoding from noodles, Exon and rtracklayer;
`parent_ids` as a list from ADAM; the GTF derivation from gffread; the `##FASTA`
stop from duckhts. What it rejects: data-dependent attribute types (oxbow,
rtracklayer), last-value and joined repeats (ADAM, gtfparse, TxParq), 1-based
half-open (duckdb-miint), and silent skipping of unparseable lines (oxbow,
datafusion-bio-formats).

## What would make this a mistake

- **The list of pairs is too slow to use.** If every consumer's first step is to
  turn `attributes_other` into a map or struct, the catch-all should have been a
  map of lists, and key order would not have mattered.
- **Splitting every GFF3 value on commas breaks real data.** Writers that never
  escape exist. If `Note` and `product` values routinely come back in pieces,
  the split should have been limited to the reserved keys.
- **The GTF derivation of `id`/`parent_ids` is wrong often enough** (files with
  no transcript rows, `transcript_id ""`, Ensembl versioned ids) that users
  ignore the columns for GTF and parse attributes anyway.
- **Nobody groups by `id`.** If every consumer of GFF3 CDS rows wants one record
  per feature, a `part` column, or a merged form, should have been in the
  schema.
- **The flat row is not what people use.** If every pipeline reads the
  transcript-model table, built once and cached, the precision spent on a
  streaming schema bought little.

## Unresolved questions

1. **`##sequence-region`.** What length a line whose start is not 1 declares,
   and whether a line after the first batch is ignored or an error, is the side
   channel's to say.
2. **Row order.** Should producers guarantee file order (RFC 0002 unresolved
   question 1)?

## Conformance

The suite will provide GFF3 and GTF input files and their expected output as
Arrow IPC, in both coordinate conventions. It tests the mapping from lines to
rows, not parsing beyond what the Specification states. Fixtures:

- **GFF3 multi-value:** `Parent=a,b` gives `parent_ids = ["a", "b"]` and no
  `attributes_other` entry for them; a row with no `Parent` gives
  `parent_ids = []`.
- **Percent-encoding:** `%3B`, `%3D`, `%2C` and `%25` decode to `;`, `=`, `,`
  and `%` with no further splitting; a value with both `%2C` and an unescaped
  `,` gives two values, one containing a comma; `source` of
  `BestRefSeq%2CGnomon` decodes to one string.
- **GTF repeated keys:** `tag` three times gives three pairs in file order, and
  `attributes.tag`, declared as a list, a list of three.
- **Discontinuous CDS:** three rows sharing one `ID` give three rows with the
  same `id`, none dropped.
- **One-base feature:** GFF3 `start == end == 100` gives `[99, 100)`; a start
  greater than the end is an error; a `.` in column 9 gives an empty
  `attributes_other`, not null.
- **Strand and placeholders:** `?` gives `"?"`; `.` gives null in `strand`,
  `source`, `score` and `phase` (column 9's `.` is the empty list, above); `.`
  in `type` is an error; phase `3` is an error.
- **`##FASTA`:** only the rows before it are emitted; a bare `>` line has the
  same effect.
- **Directives:** `##sequence-region`, `##gff-version 3`, `##species` and
  `#!genome-build` produce no rows and no metadata key; `###` and `#` comments
  produce nothing. What the side channel carries is not tested here.
- **GTF quoting and derivation:** `level 2;` gives the string `"2"`;
  `gene_name "A B";` gives `A B`; a trailing `;` is ignored; a `# note` after
  the last attribute is dropped; `gene`, `transcript` and `exon` rows give the
  `id`/`parent_ids` of rule A11.
- **Typed projection:** a declared key absent from a row gives null; a string
  key present once gives its value, and a list key a one-element list;
  `Alias=a,b` with `Alias` declared as a string is an error; an undeclared key
  is only in `attributes_other`, and a declared one is not there.
- **CRLF:** a CRLF file gives the same table as its LF twin.
- **Errors:** eight columns; a non-integer start; start greater than end;
  invalid UTF-8.
- **Undefined input:** the cases listed under "Input the specifications leave
  undefined" are not tested.
- **Coordinates:** both conventions give the same `end`, `start` values that
  differ by one, and the labels of RFC 0001 rule 4.

## Future possibilities

- **Transcript-model table.** One row per transcript with
  `exons: List<Struct<start, end, …>>` and a CDS span, following UCSC genePred,
  bigGenePred and BED12. It needs a full pass and these normalization rules,
  which the derived-representations RFC must settle: whether the stop codon is
  inside the CDS (GTF2.2 excludes it; txdbmaker merges it); exon rank in
  transcription order (TxDb `exon_rank`, GENCODE `exon_number`) versus genomic
  order (genePred, NCBI); whether an exon shared by several transcripts is
  deduplicated (TxDb) or expanded (AGAT); how discontinuous CDS rows become
  per-exon CDS parts with phase.
- **A `part` column.** An ordinal for the rows of a discontinuous feature, from
  file order or from NCBI's `part=X/Y` where present.
- **Relational tables.** `features` plus `edges(parent, child)` and a `segments`
  table, as gffbase and gffutils do: the flat rows with `parent_ids` exploded,
  which can be a view.
- **Typed attribute values.** `Dbxref` and `Ontology_term` split on the first
  colon, `Is_circular` as boolean, `exon_number` and `level` as integers,
  `Target` as a struct. GA4GH's `AttributeValue` is the precedent.
- **Attribute schema registry.** Named declarations for the GENCODE, Ensembl and
  RefSeq key sets, so that `attributes` is the same in every producer for those
  sources.
- **Writing.** Percent-encoding, GTF quoting and directive emission for round
  trips; gffutils' `dialect` records formatting quirks for this.
- **GFF2** would need its own column 9 rules.
- **Relaxed decoding** as RFC 0001 Future possibilities describes, with an
  `_errors` column, replacing oxbow's current warn-and-skip.
