---
rfc: 2
authors: [Nezar Abdennur]
status: Draft
type: Schema
created: 2026-10-07
discussion:
supersedes:
---

# RFC 0002: Arrow schema for sequence records

## Summary

A minimal, shared Arrow schema, **Sequence 0.1**, for a sequence record: a
`name`, an optional `description`, the `sequence` itself as text, and optional
per-base `quality_scores` as Phred integers. The contract is the Arrow stream;
how the data is stored is out of scope.

The schema describes what a FASTA record, a FASTQ read, a 2bit entry and an SRA
spot have in common, and it does not depend on any of them. Mappings of FASTA
and FASTQ formats to this schema are described.

## Motivation

FASTA and FASTQ are serialized differently, but as tables they share one schema
up to one field, the quality scores. Without a shared Arrow definition, tools
disagree on string types (`Utf8` or `LargeUtf8`), so their tables cannot be
concatenated without a cast; on how to represent quality scores, whose text
encoding cannot be read from the data; and on what to do with bytes they cannot
decode, which some turn into null. `Utf8` also caps a batch at 2 GiB of
sequence, about twelve human chromosomes, so whole-genome FASTA needs a rule of
its own.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174. This RFC follows CompoSeq RFC 0001; rule numbers cited as
"RFC 0001 rule N" refer to it.

### Scope

This RFC specifies a data type: column names, types, nullability and the meaning
of each field. The contract is the Arrow stream. How the data is stored and
optional reader modes are out of scope (see Future possibilities).

Any source of sequence records MAY produce this schema: FASTA and FASTQ text,
UCSC 2bit, SRA, and FASTQ stored in a compressed codec (DRAGEN ORA, Spring) once
decoded. `name` identifies the record within its source; when the records are
the contigs of a reference, it is the contig name that a `chrom` column refers
to (RFC 0001 rule 1). `description` is optional free text about the record, and
is null when the source has none. `sequence` keeps the source's characters and
case, `quality_scores` holds one Phred score per base, and `description` and
`quality_scores` are null where the source has no equivalent (a 2bit file has no
descriptions, and restores lowercase from its mask blocks).

This RFC also provides the mapping from FASTA and FASTQ.

### Columns

| Column           | Logical type | Nullable |
| ---------------- | ------------ | -------- |
| `name`           | string       | no       |
| `description`    | string       | yes      |
| `sequence`       | string       | no       |
| `quality_scores` | list<uint8>  | yes      |

1. The column names above are canonical. Producers MUST emit columns under these
   names and, when emitting all of them, SHOULD use the order shown.

2. By default a FASTA producer SHOULD NOT emit a `quality_scores` column. A
   FASTA producer MAY emit it when the caller asks for it, for example by
   listing it among the requested columns. Every value in that column is then
   null.

3. **Sequence.** `sequence` is the record's sequence as parsed. Producers MUST
   keep every character exactly as it appears. In particular they MUST keep
   upper and lower case, because lowercase marks soft-masked regions. They MUST
   NOT validate the alphabet or rewrite characters, for example changing case,
   turning `U` into `T`, or removing `*`, `-` or `.`. An empty sequence is
   allowed and is stored as `""`.

4. **Quality scores.** `quality_scores` holds one Phred quality score per base,
   as an unsigned 8-bit integer. Its length MUST equal the number of characters
   in `sequence`; otherwise the producer MUST fail with an error. Its elements
   MUST NOT be null. Values are on the Phred scale, whatever the source's
   encoding. How a producer decodes its source is its own concern and is not
   specified here. For example:

   - FASTQ quality strings are usually Phred+33 (Sanger). A reader might let the
     caller declare another encoding, such as Phred+64.
   - Scores on the Solexa scale would have to be converted to Phred, or the
     input rejected.
   - A source that already stores Phred integers, such as SRA, would pass them
     through unchanged.

### Physical types

Arrow delivers data in batches, and each string or list array's offsets point
into that batch's own data buffer. `Utf8` and `List` have 32-bit offsets, which
can point to addresses up to a 2 GiB limit. This limit applies to the total size
of the values in one batch, not to a whole file. Whether the limit is reached
therefore depends on batch size as well as on record length. Rules 7 and 8 rely
on this.

5. **Encoding.** All string values are UTF-8, as Arrow requires.

6. The logical type **string** can be stored as any of the Arrow types `Utf8`,
   `LargeUtf8` or `Utf8View`. The logical type **list<uint8>** can be stored as
   `List` or `LargeList` with `UInt8` values. Consumers MUST accept `Utf8`,
   `LargeUtf8`, `List` and `LargeList`, and SHOULD accept `Utf8View`, which is
   optional for consumers because some Arrow implementations do not yet support
   it.

7. Recommended defaults:

   - FASTA `sequence` SHOULD be `LargeUtf8`. A FASTA record can be a whole
     chromosome, and some chromosomes (in lungfish and salamanders, for example)
     are longer than 2 GiB on their own.
   - Every other string column, including FASTQ `sequence`, SHOULD be `Utf8`,
     and `quality_scores` SHOULD be `List`. Reads, even ultra-long nanopore
     reads, are far shorter than the limit, so 64-bit offsets would add cost for
     nothing.
   - A producer MAY use `Utf8View` instead, for example when its engine works
     natively with view types. Unlike `Utf8`, `Utf8View` has no limit on the
     total size of a batch. But a view stores each value's length in 32 bits, so
     like `Utf8` it cannot hold a single value longer than 2³¹−1 bytes. It is
     therefore not a substitute for `LargeUtf8` for very long FASTA records.
     Because not every consumer accepts `Utf8View` (rule 6), a producer that
     uses it by default SHOULD let the caller choose `Utf8` or `LargeUtf8`
     instead.

8. A producer that uses `Utf8` or `List` MUST NOT fail or truncate when a batch
   would exceed the 32-bit offset limit: it ends the batch early. `Utf8` and
   `Utf8View` cannot store a single value longer than 2³¹−1 bytes, nor `List` a
   single list longer than 2³¹−1 elements, so a producer using one of them MUST
   fail with an error for such a value.

### Nulls

09. Producers MUST NOT emit nulls in `name` or `sequence`.
10. A FASTQ producer MAY flag `quality_scores` non-nullable.
11. Producers SHOULD NOT set `composeq:fill` on `quality_scores`: no value is
    right, and `0` would read as Phred 0.

### Metadata

12. Producers SHOULD set `composeq:schema` to `sequence/0.1`.

### Mapping from FASTA and FASTQ

This RFC does not redefine FASTA or FASTQ. FASTQ is parsed as described by Cock
et al., "The Sanger FASTQ file format for sequences with quality scores, and the
Solexa/Illumina FASTQ variants", _Nucleic Acids Research_ 38(6):1767–1771
(2010), doi:10.1093/nar/gkp1137. FASTA has no formal specification; it is parsed
according to common practice. A line ends at LF, and a CR before the LF is part
of the line ending. Rules A1 and A2 say how parsed records map onto columns.

| Column           | FASTA                                    | FASTQ                     |
| ---------------- | ---------------------------------------- | ------------------------- |
| `name`           | header up to the first space or tab      | same                      |
| `description`    | the rest of the header, or null          | same                      |
| `sequence`       | the sequence lines, joined               | the sequence line         |
| `quality_scores` | null; left out unless requested (rule 2) | the quality line, decoded |

A1. **Header.** Producers MUST derive `name` and `description` from the header
line and not from a FASTQ `+` line. The header is the text after the leading `>`
(FASTA) or `@` (FASTQ), up to the end of the line. `name` is the header up to,
but not including, the first space or tab. `description` is everything after
that first space or tab, with leading and trailing whitespace removed. If
nothing is left, or the header has no space or tab, `description` MUST be null,
not `""`. A header with nothing after the `>` or `@` gives `name = ""`, which is
allowed.

A2. **Multi-line records.** If a FASTA sequence is wrapped across multiple
lines, producers MUST join them with line endings removed. Producers MAY reject
multi-line FASTQ, where the sequence or quality strings may be wrapped across
multiple lines. If they accept it, the lines of the sequence string and of the
quality string MUST each be joined with line endings removed.

## Rationale and alternatives

**String, not binary, for `sequence`.** Binary skips UTF-8 validation and suits
byte-level kernels, but it loses the engines' string functions (`length`,
`substr`, regex, `upper`), which motif search and slicing rely on. Validation is
cheap next to decompression and parsing, and it rejects corrupt bytes (rule 5).
Reinterpreting a string array as binary costs nothing, while going the other way
needs a validation pass, so storing strings and viewing them as binary when
needed is the cheaper default.

**Phred integers, not the Phred+33 string, for `quality_scores`.** The string is
how FASTQ writes qualities and what most readers store today. But its meaning
depends on an encoding that can only be guessed (Phred+33, Phred+64 or Solexa),
it needs decoding before any arithmetic, and it cannot hold scores above 93.
Integers have one meaning and hand over to a tensor without a copy. The producer
decodes once, since it is the only place that knows the source's encoding.
`Binary` holding raw Phred values would be as compact, but engines show it as
opaque bytes; `List<UInt8>` says what the data is.

**Nullable `quality_scores`.** A non-nullable column would mark FASTQ data and
guarantee equal lengths on every row, but then FASTA and FASTQ tables could not
be combined without breaking the schema. Mixed inputs are common (long reads
arrive as both), and the alignment schema needs a nullable quality column
anyway, because SAM allows `QUAL` to be `*`. RFC 0001 rule 10 keeps null narrow,
and FASTA output leaves the column out by default.

**Descriptive names.** SAM's `seq` and `qual` would match the alignment reader,
but the FASTA and FASTQ readers already use `name` and `sequence`, and SAM's
abbreviations are obscure elsewhere. The alignment schema should reuse these
names for the same fields. `quality` alone could mean a read-level score or
VCF's `QUAL`; `quality_scores` says there is one score per base.

**Logical types, not one physical type.** Requiring, say, `LargeUtf8` everywhere
would make schemas byte-identical, but Polars and DataFusion work natively with
view types, and forcing one type means a copy at the boundary. `LargeUtf8` is
recommended only for FASTA, the one case that approaches the offset limit; for
short reads the wider offsets cost memory for nothing.

**`name` split from the header.** Keeping the whole header in one column would
be lossless, but `name` is the key that joins to SAM `QNAME`, `.fai` indexes and
region queries, so every user would have to split it anyway.

**No storage layout.** The Arrow stream is the contract. Parquet, Lance and
Vortex writers that keep the Arrow schema round-trip this one without loss, and
a schema that prescribed a storage format would need revisiting for each new
one.

## Prior art

**ADAM / bdg-formats.** ADAM, from the Big Data Genomics project, defined its
schemas in Avro IDL (`bdg.avdl` in `bigdatagenomics/bdg-formats`) and stored
them in Parquet using parquet-avro's default mapping. Both repositories have
been inactive since early 2025.

- `Sequence` (FASTA) has `name`, `description`, `alphabet` (`DNA`, `RNA` or
  `PROTEIN`; default `DNA`), `sequence`, `length`, `sampleId` and an
  `attributes` map.
- `Read` (FASTQ) has the same fields plus `qualityScores`, a Sanger (Phred+33)
  string. A read is a sequence with qualities added, as in this RFC.
- `Slice` holds part of a `Sequence`, with 0-based half-open `start`/`end`,
  `strand`, `totalLength`, `index` and `slices` (the slice count). By default,
  `loadSlices` cuts FASTA records into slices of at most 10,000 bases.
- `Alignment` uses `readName`, `sequence` and `qualityScores`. These are the
  same descriptive names as `Read`, not SAM's abbreviations.
- Every field is nullable. In Avro this is the usual idiom for schema evolution,
  not a decision about the meaning of null.
- ADAM wrote Parquet with GZIP compression, 128 MB row groups, 1 MB pages and
  dictionary encoding enabled. It set no per-column options.

This RFC agrees with ADAM on how reads relate to sequences. It differs on
nullability and on quality, which ADAM stored as a Phred+33 string, and it
leaves out the derived `length` field.

**Exon / biobear** (wheretrue). These are Arrow and DataFusion readers, inactive
since early 2025.

- FASTA columns are `id`, `description` (nullable) and `sequence`. FASTQ columns
  are `name`, `description` (nullable), `sequence` and `quality_scores` (a
  Phred+33 `Utf8` string).
- A `sequence_data_type` option chooses `utf8` (the default), `large_utf8`, or
  integer-encoded DNA or protein (`List<Int8>`).
- Qualities are decoded by a separate function, `quality_scores_to_list`
  (`List<Int32>`), not at read time.

datafusion-bio-formats' FASTQ schema is identical to Exon's: the same names,
types and nullability.

**DuckDB extensions.**

- duckhts (htslib-based) returns `NAME`, `DESCRIPTION`, `SEQUENCE` and
  `QUALITY`. These match this RFC's names, except for `QUALITY`. By default the
  values are strings, and options give `UTINYINT[]` for sequence (`nt16`) and
  for decoded Phred quality. Paired FASTQ adds `MATE` and `PAIR_ID`.
- duckdb-miint's `read_fastx` reads FASTA and FASTQ into one schema and sets
  quality to NULL for FASTA, as rule 2 does. It decodes qualities to `UINT8[]`,
  as rule 4 does. It is the closest precedent for this schema.

**NCBI SRA (VDB).** SRA stores reads in columns:

- `READ` holds the bases, stored as packed 2-bit values with ambiguity codes in
  a side column.
- `QUALITY` holds Phred integers. ASCII forms (Phred+33 or Phred+64) are views
  computed from them.
- A row is a sequencing _spot_, which can contain several reads, rather than a
  single read.
- When no qualities were stored, SRA fills in a constant (Phred 30 by default).
  This RFC uses null instead, so that a table never contains values that were
  not in the source.

**GA4GH schemas** (retired in January 2018).

- `ReadAlignment` stores quality as `repeated int32` (Avro: `array<int>`), with
  an empty array for missing qualities.
- `Reference` has a `md5checksum` field, described as equivalent to SAM
  `@SQ M5`.

**Python libraries.** All three decode qualities to integers on read.

- Biopython splits the header as this RFC does, but its `description` repeats
  the id. It accepts multi-line FASTQ, and it supports Solexa and Phred+64
  variants.
- scikit-bio requires the caller to name the quality variant or offset. It uses
  `""` for a missing description, and it can store soft-masking as a separate
  mask.
- bionumpy uses `name`, `sequence` and `quality`, but `name` holds the whole
  header.

**Hail and Glow** have no table for sequence records. Both read a reference
FASTA with its `.fai` index only as a side input, looked up at random. This is
prior art for slicing, not for this schema.

**What emerges.**

- **Names:** most projects use `name`, `description` and `sequence`. Quality is
  split between `quality` (oxbow, duckhts, bionumpy) and `quality_scores` (Exon,
  datafusion-bio-formats; `qualityScores` in ADAM). This RFC uses
  `quality_scores`.
- **Quality as a string:** most Arrow, Avro and SQL readers keep the Phred+33
  string, and decoding is an optional function or reader option (Exon, duckhts).
- **Quality as integers:** duckdb-miint, the in-memory libraries, SRA and GA4GH
  store integers, as this RFC does. Those that support more than one encoding
  must be told which one it is.
- **Nullable quality** across FASTA and FASTQ has precedent in duckdb-miint.

## What would make this a mistake

- UTF-8 validation, or viewing strings as binary, takes a measurable share of
  tensor-loader time. Then `sequence` should have been binary.
- Treating `Utf8`, `LargeUtf8` and `Utf8View` as equivalent causes more
  schema-mismatch errors for users than it prevents.
- The alignment schema ends up with different names for the same fields (SAM's
  `qname`, `seq` and `qual`), so the same reads get different column names
  depending on whether they came from FASTQ or unaligned BAM.
- Null `quality_scores` get filled with a default downstream, so that FASTA
  reads look like Phred 0, or producers start using null for qualities they
  could not parse. Either would mean the nullable column costs more than
  combining FASTA and FASTQ tables is worth.
- Most consumers turn `quality_scores` back into Phred+33 strings, for example
  to write FASTQ, or the cost of storing nested lists dominates in practice. In
  that case the string should have stayed canonical.

## Unresolved questions

1. **Record order:** should producers guarantee file order, given that
   polars-bio reads partitions in parallel? Should there be an optional
   row-index column?

## Conformance

The conformance suite will provide input files and their expected output tables,
stored as Arrow IPC. It tests the mapping from parsed records to columns, not
parsing itself, which follows the references in the Specification. The fixtures
test whole-file reads only, not region queries (see Scope). They will cover:

- lowercase (soft-masked) residues, IUPAC codes, and `*`, `-`, `.`
- headers: no description; tab separator; several spaces; trailing whitespace;
  `>` followed by nothing
- a record with an empty sequence; a file with no records (zero rows, correct
  schema)
- FASTQ whose `+` line repeats the name, and one whose `+` line repeats a
  different name (the name is discarded, rule A1)
- valid non-ASCII UTF-8 in `description`
- FASTA read with `quality_scores` requested (an all-null column) and without it
  (no column); a FASTA and a FASTQ table that can be concatenated after casting
  to a common string type (their default physical types differ, rule 7)
- Phred+33 decoding across the full range, from `!` (0) to `~` (93)
- error cases: quality length differs from sequence length; invalid UTF-8
- a consumer that does not accept `Utf8View` reads every other fixture
- a generated FASTA large enough that the total sequence in one batch passes 2
  GiB, and a generated long-read FASTQ that would pass 2 GiB at the default
  batch size

## Future possibilities

- **Slicing.** Extracting the sequence covered by each interval of a table is
  now specified by RFC 0008: a sequence table is a raster with character values,
  and a slice is resampling under `value` onto a one-base grid (its rule 11),
  with out-of-bounds handling in its rule 9 and reverse complement in its rule
  12\. It is outside this RFC because it is an operation, not a schema.

- **Content digests.** FASTA, FASTQ and 2bit do not store digests, so this RFC
  defines none. Per-sequence digests are kernels for the Execution workstream.
  Each kernel should be named after the standard it implements, because
  standards hash a normalized sequence, not the stored bytes:

  - GA4GH refget (`sha512t24u` and MD5): removes every character outside A–Z
    after uppercasing, so `*`, `-` and `.` are dropped;
  - the SAM `@SQ` `M5` tag: removes only characters outside ASCII 33–126
    (whitespace and control characters) and uppercases the rest. `*` and `-` are
    kept.

  The two MD5s agree only for sequences made entirely of letters. A plain
  `md5(sequence)` over soft-masked FASTA matches neither. Collection-level
  digests, such as GA4GH seqcol for a whole assembly, are aggregates over a
  table. A streaming reader cannot put them in schema metadata, because metadata
  comes before the first batch. Digests that source files do store, such as `M5`
  in SAM headers and `md5` in VCF `##contig` lines, belong to the alignment and
  variant schemas.

- **Facts about the source.** Three facts worth exposing through the side
  channel (RFC 0001 rule 16), since the table does not show them:

  - the source format (FASTA, FASTQ, 2bit, a decoded FASTQ codec). It matters: a
    table read from 2bit can only contain `ACGTN` in either case;
  - the alphabet (DNA, RNA or protein), as ADAM's `alphabet` field recorded. It
    could also be a column. Producers would still not validate residues against
    it (rule 3);
  - the original FASTA line width (see Byte-exact FASTA round trips).

- **Relaxed decoding.** An opt-in reader mode in which a field that fails to
  decode (for example invalid UTF-8, or a quality string of the wrong length)
  becomes null instead of causing an error. Structural errors would still fail.
  This is not specific to sequences. It could be defined once, as a way to relax
  any CompoSeq schema's constraints column by column, with output that is
  clearly marked as relaxed. One possible companion is a column describing each
  failure, such as `_errors: List<Struct<field, code, raw>>`. It would have one
  entry per failed field, with the original bytes in `raw` so that nulled data
  can be recovered.

- Paired-end and interleaved FASTQ (a mate or pair column).

- **Decoded representations.** A cross-cutting RFC covering other
  representations of CIGAR, SAM flags, tags and sequence. This includes Arrow
  extension types for one-hot and 2-bit packed sequence for the DLPack tensor
  loader. Whether those fields follow this RFC's choice for quality (decoded
  values as the canonical column) is for that RFC to decide. The decoding
  kernels themselves belong to the Execution workstream.

- Unaligned BAM/CRAM reads mapped onto this schema.

- **Parsing vendor header conventions.** Sequencers encode per-read metadata in
  each record's header:

  - Illumina (CASAVA 1.8+): instrument, run, flow cell, lane, tile and x/y in
    `name`; mate number, filter flag and index sequence in `description`.
  - ONT: `key=value` pairs such as `runid=` and `ch=` in `description`.
  - PacBio: run, well and read type in `name`.

  Parsing these into structured columns would support per-tile quality checks,
  demultiplexing by barcode and pairing of mates. These are decoded forms of
  `name` and `description`, so they belong with the decoded-representations RFC.

- **Byte-exact FASTA round trips.** Parsing joins wrapped sequence lines, so the
  original line width (typically 60–80) is lost. A FASTA written back out from a
  table may use a different width. It then differs byte for byte from the input,
  which invalidates an existing `.fai` index and changes the file's checksum.
  The width could be exposed through the side channel if this turns out to
  matter. Content-based digests such as GA4GH refget are unaffected.
