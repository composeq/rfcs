# RFC NNNN: Arrow schema for nucleotide sequence records (FASTA/FASTQ)

|                |                               |
| -------------- | ----------------------------- |
| **RFC**        | NNNN (assigned on acceptance) |
| **Authors**    | Nezar Abdennur                |
| **Status**     | Draft                         |
| **Type**       | Schema                        |
| **Created**    | 2026-10-07                    |
| **Discussion** | TBD                           |
| **Supersedes** | —                             |

## Summary

Define one Arrow schema, **Sequence 0.1**, for records read from FASTA and FASTQ
files as well as other sources of sequence records: the column names, their
logical types, which columns can be null, and how parsed records map onto
columns. FASTA and FASTQ share the same columns. `quality_scores` holds Phred
quality scores as integers, one per base. It is null when the source has no
qualities, and FASTA producers leave it out unless asked for it. The contract is
the Arrow stream; how the data is stored is out of scope.

## Motivation

FASTA/FASTQ is the simplest format family and comes first in the Roadmap's
Transport workstream. Settling it first also sets the conventions (logical vs
physical types, nullability, metadata) that the alignment, variant and
annotation schemas will reuse.

While FASTA and FASTQ serve different purposes and are serialized in different
ways, in relational form they really share the same schema up to one extra
field, so it makes sense to unify them. Defining clear specifications for Arrow
representations is important because ambiguities can lead to various issues:

- Concatenating or unioning tables from different tools fails, or forces a cast,
  when the types (`Utf8` vs `LargeUtf8`) or nullability flags differ.
- `Utf8` uses 32-bit offsets, so a batch can hold at most 2 GiB of sequence,
  which is about twelve human chromosomes.
- The interpretation of quality scores can be ambiguous.
- Turning invalid bytes into null loses data without any error, and it makes
  null mean two things: "absent" and "corrupt".

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174.

### Scope

This RFC specifies a data type: column names, types, nullability and the meaning
of each field. The contract is the Arrow stream. How the data is stored and
optional reader modes are out of scope, and are left to future RFCs (see Future
possibilities). Schema metadata is not specified yet (see Unresolved questions).

This schema covers reading a whole FASTA or FASTQ source, one row per record.
This RFC does not specify the output of region queries (i.e., slices) on
nucleotide sequences (e.g. indexed FASTA). A future slicing RFC will define
conventions for slicing and representations of that output (see Future
possibilities).

Other sources of sequence records beyond FASTA and FASTQ MAY also produce this
schema. Examples are UCSC 2bit files and FASTQ stored in compressed formats such
as DRAGEN ORA, Spring or SRA, once decoded. Each source is parsed according to
its own specification. Such a mapping MUST keep the meaning of each column.
`description` and `quality_scores` are null where the source has no equivalent.
For example, a 2bit file has no descriptions, and it restores lowercase from its
mask blocks.

The mapping rules (13 and 14) apply only to FASTA and FASTQ text.

The field definitions (Fields, rules 4–6) apply to every source: `sequence`
keeps the source's characters and case, and `quality_scores` holds one Phred
score per base. The conformance suite does not test other sources.

### Columns

| Column           | Logical type | Nullable | FASTA                 | FASTQ |
| ---------------- | ------------ | -------- | --------------------- | ----- |
| `name`           | string       | no       | ✓                     | ✓     |
| `description`    | string       | yes      | ✓                     | ✓     |
| `sequence`       | string       | no       | ✓                     | ✓     |
| `quality_scores` | list<uint8>  | yes      | on request (all null) | ✓     |

1. The column names above are canonical. Producers MUST emit columns under these
   names. Renaming columns after they are produced is outside this RFC. If a
   producer emits all the columns, it SHOULD use the order shown. A producer MAY
   emit only a subset (projection). Consumers MUST look up columns by name, not
   by position.

2. By default a FASTA producer SHOULD NOT emit a `quality_scores` column. A
   FASTA producer MAY emit it when the caller asks for it, for example by
   listing it among the requested columns. Every value in that column is then
   null.

3. A producer MAY include extra columns, including other representations of a
   canonical column. Extra columns MAY use canonical names, for example a
   one-hot encoded column named `sequence` that replaces the string. Column
   names within one output MUST be unique, because consumers look columns up by
   name.

### Fields

`name` identifies the record within its source. `description` is optional free
text about the record, and is null when the source has none. Rule 13 gives the
FASTA and FASTQ mapping for both. Rules 4–6 define the other fields and the
encoding of string values.

4. **Sequence.** `sequence` is the record's sequence as parsed. Producers MUST
   keep every character exactly as it appears. In particular they MUST keep
   upper and lower case, because lowercase marks soft-masked regions. They MUST
   NOT validate the alphabet or rewrite characters, for example changing case,
   turning `U` into `T`, or removing `*`, `-` or `.`. An empty sequence is
   allowed and is stored as `""`.

5. **Quality scores.** `quality_scores` holds one Phred quality score per base,
   as an unsigned 8-bit integer. Its length MUST equal that of `sequence`;
   otherwise the producer MUST report an error. Its elements MUST NOT be null.
   Values are on the Phred scale, whatever the source's encoding. How a producer
   decodes its source is its own concern and is not specified here. For example:

   - FASTQ quality strings are usually Phred+33 (Sanger). A reader might let the
     caller declare another encoding, such as Phred+64.
   - Scores on the Solexa scale would have to be converted to Phred, or the
     input rejected.
   - A source that already stores Phred integers, such as SRA, would pass them
     through unchanged.

6. **Encoding.** All string values are UTF-8, as Arrow requires. If the input
   contains bytes that are not valid UTF-8, the producer MUST report an error.
   It MUST NOT replace the value with null or with substitute characters.

### Physical types

Arrow delivers data in batches, and each string or list array's offsets point
into that batch's own data buffer. `Utf8` and `List` have 32-bit offsets, which
can point to addresses up to a 2 GiB limit. This limit applies to the total size
of the values in one batch, not to a whole file. Whether the limit is reached
therefore depends on batch size as well as on record length. Rules 8 and 9 rely
on this.

7. The logical type **string** can be stored as any of the Arrow types `Utf8`,
   `LargeUtf8` or `Utf8View`. The logical type **list<uint8>** can be stored as
   `List` or `LargeList` with `UInt8` values. Consumers MUST accept `Utf8`,
   `LargeUtf8`, `List` and `LargeList`, and SHOULD accept `Utf8View`, which some
   Arrow implementations do not yet support. Two schemas that differ only in
   which of them they use are conformant and equivalent. Consumers MUST NOT
   depend on the name of a list's child field (`item` or `element`, depending on
   the library).
8. Recommended defaults:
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
     Because not every consumer accepts `Utf8View` (rule 7), a producer that
     uses it by default SHOULD let the caller choose `Utf8` or `LargeUtf8`
     instead.
9. A producer that uses `Utf8` or `List` MUST NOT fail or truncate when a batch
   would exceed the 32-bit offset limit. It has to end the batch early instead,
   even if that leaves fewer rows than the requested batch size. In general, a
   requested batch size is interpreted as the largest number of rows a batch may
   have. Consumers MUST NOT assume every batch before the last has exactly that
   many rows. Neither `Utf8` nor `Utf8View` can store a single value longer than
   2³¹−1 bytes, so a producer using either one MUST report an error for such a
   value.

### Nulls

10. Producers MUST NOT emit nulls in `name` or `sequence`.
11. A null `quality_scores` means the source format has no quality scores, and
    it means nothing else. A FASTQ producer MUST NOT emit nulls in
    `quality_scores`. A FASTA producer that emits `quality_scores` MUST emit
    only nulls in it.
12. Producers SHOULD set each Arrow field's `nullable` flag to match the table
    above. A FASTQ producer MAY flag `quality_scores` non-nullable. Consumers
    MUST NOT reject a schema only because a non-nullable column is flagged
    nullable.

### Mapping from FASTA and FASTQ

This RFC does not redefine FASTA or FASTQ. FASTQ is parsed as described by Cock
et al., "The Sanger FASTQ file format for sequences with quality scores, and the
Solexa/Illumina FASTQ variants", _Nucleic Acids Research_ 38(6):1767–1771
(2010), doi:10.1093/nar/gkp1137. FASTA has no formal specification; it is parsed
according to common practice. Rules 13 and 14 say how parsed records map onto
columns.

13. **Header.** Producers MUST derive `name` and `description` from the header
    line and not from a FASTQ `+` line. The header is the text after the leading
    `>` (FASTA) or `@` (FASTQ), up to the end of the line. `name` is the header
    up to, but not including, the first space or tab. `description` is
    everything after that first space or tab, with trailing whitespace removed.
    If nothing is left, or the header has no space or tab, `description` MUST be
    null, not `""`. A header with nothing after the `>` or `@` gives
    `name = ""`, which is allowed.

14. **Multi-line records.** If a FASTA sequence is wrapped across multiple
    lines, producers MUST join them with line endings removed. Producers MAY
    reject multi-line FASTQ, where the sequence or quality strings may be
    wrapped across multiple lines. If they accept it, the lines of the sequence
    string MUST be joined with line endings removed.

## Rationale and alternatives

**Binary instead of string for `sequence`.** Binary skips UTF-8 validation and
is the natural input for byte-level kernels and tensor hand-off. It also loses
engine string functions (`length`, `substr`, regex, `upper`) and shows up poorly
in dataframes and SQL output. Searching for motifs and slicing sequences are
among the most common operations on this column, and both rely on those
functions. With Binary, users would cast to string first, validating repeatedly
instead of once. Validation is cheap: SIMD UTF-8 validators run at several GB/s,
a small cost next to decompression and parsing. It also doubles as an integrity
check, rejecting corrupt bytes (rule 6), where Binary would accept anything.
Reinterpreting a string array as binary costs nothing. Going the other way
requires a validation pass. So storing strings and viewing them as binary when
needed is the cheaper default. Quality scores are different: they are numbers,
so `quality_scores` holds integers. A sequence is symbolic text, in which case
and characters such as `*` and `-` carry meaning, so a string type is the
natural choice.

**The Phred+33 string as the canonical `quality_scores`.** This is how FASTQ
writes qualities, and what oxbow, datafusion-bio-formats, Exon and ADAM store.
It is also a flat byte array in storage, where a list is nested. However, the
string's meaning depends on an encoding that cannot be read from the data, only
guessed: Phred+33, Phred+64 or Solexa. A column of Phred+33 text also needs
decoding before any arithmetic, and it cannot represent scores above 93 (`~`).
Integers have one meaning, and they are ready for arithmetic and for tensors:
the list's child buffer is a contiguous array of `uint8` values that can be
handed over through DLPack without copying. Decoding happens once, in the
producer, which is the only place that can know the source's encoding. Writing
FASTQ back out means adding 33 to each score, which is cheap.

**`Binary` holding raw Phred values.** This has the same layout as a string, so
it is flat in storage and as compact as possible. Engines show it as opaque
bytes, though, and it needs a cast before any arithmetic. `List<UInt8>` says
what the data is.

**Non-nullable `quality_scores`.** In this design the presence of a
`quality_scores` column would tell you the data came from FASTQ, and
"`quality_scores` has the same length as `sequence`" would hold on every row.
However, FASTA and FASTQ tables could then only be combined into a table that
breaks the schema, because combining them means filling `quality_scores` with
nulls. This matters for mixed inputs, such as long reads that arrive as FASTA
from some tools and FASTQ from others. The alignment schema also needs a
nullable quality column, because SAM allows `QUAL` to be `*` (absent). A
nullable `quality_scores` column keeps the two schemas consistent and makes room
for unaligned BAM/CRAM reads later. Rule 11 keeps the meaning of null narrow, so
the extra column costs little. FASTA output still leaves the column out by
default, so most users never see it.

**SAM-style names (`seq`, `qual`) matching the alignment schema.** oxbow's
alignment reader uses SAM field names. Matching them would let unaligned reads
from FASTQ and from BAM/CRAM share column names. On the other hand, both
projects' FASTA/FASTQ readers already use `name`/`sequence`, and SAM's
abbreviations are obscure outside SAM. This RFC uses the descriptive names, and
the alignment schema should reuse them for the same fields.

**`quality` instead of `quality_scores`.** `quality` is shorter, and oxbow uses
it today. However, on its own it can also mean a read-level score (such as a
mean Phred score per read) or VCF's `QUAL`. `quality_scores` says that the
column holds one score per base. It is also what Exon and datafusion-bio-formats
use, and what ADAM used (`qualityScores`).

**One required physical type (for example, always `LargeUtf8`).** This would
make schemas byte-identical across tools. However, Polars and newer DataFusion
work natively with view types, so forcing one physical type means a copy at the
boundary. Conformance at the level of logical types avoids that copy. The cost
is that consumers sometimes have to cast before a strict schema-equality check.

**`LargeUtf8` for every sequence column.** This would rule out offset overflow
everywhere, but only FASTA records come anywhere near the limit. For short reads
the wider offsets cost a few percent of memory and I/O. For example, a 150 bp
read stores 300 bytes of sequence and quality, and 64-bit offsets add 8 bytes to
that. So the defaults depend on the format, and rule 9 covers `Utf8` producers
that do hit the limit. Because consumers must accept both `Utf8` and `LargeUtf8`
(rule 7), a mix of defaults across formats costs consumers nothing.

**Keep the full header in one column.** This is lossless, but `name` is the key
used to join against SAM `QNAME`, `.fai` indexes and region queries, so every
user would have to split the header anyway.

**Specifying a storage layout** (for example a Parquet mapping). The Arrow
stream is the contract. Arrow data can be written to Parquet, Lance, Vortex or
other formats, and a schema that prescribed one of them would have to be
revisited for each new format. What storage has to preserve is the Arrow schema
itself. Writers that keep it (Parquet writers in arrow-rs and pyarrow store it
in the file; Lance and Vortex are Arrow-native) round-trip this schema without
loss, up to the string types that rule 7 treats as equivalent. How schema
metadata survives storage is part of unresolved question 1.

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
  quality to NULL for FASTA, as rule 11 does. It decodes qualities to `UINT8[]`,
  as rule 5 does. It is the closest precedent for this schema.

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

## Migration

- **oxbow:** rename `quality` to `quality_scores` and emit decoded Phred
  integers (`List<UInt8>`) instead of the Phred+33 string; use `LargeUtf8` for
  FASTA `sequence`; mark `name` and `sequence` non-nullable; emit null instead
  of `""` for a missing FASTQ description; report an error on invalid UTF-8
  instead of emitting null; end batches early instead of panicking on offset
  overflow (rule 9). Requesting `quality_scores` from a FASTA file currently
  raises an error and should instead return an all-null column. These are
  breaking changes and need a matching version bump.
- **datafusion-bio-formats / polars-bio:** the column names already match. Emit
  `quality_scores` as decoded Phred integers (`List<UInt8>`) instead of the
  Phred+33 string. Report an error on invalid UTF-8 instead of panicking (rule
  6), and end FASTQ batches early instead of overflowing `Utf8` (rule 9).
- **Existing Parquet files:** files written by either tool stay readable. Their
  quality strings convert to this schema by subtracting 33 from each byte. Older
  oxbow output also needs `quality` renamed to `quality_scores`, and it differs
  in other values: `""` for a missing FASTQ description, and nulls where bytes
  were not valid UTF-8. It has to be re-read from the source files to conform.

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
  different name (the name is discarded, rule 13)
- valid non-ASCII UTF-8 in `description`
- FASTA read with `quality_scores` requested (an all-null column) and without it
  (no column); a FASTA and a FASTQ table that can be concatenated after casting
  to a common string type (their default physical types differ, rule 8)
- Phred+33 decoding across the full range, from `!` (0) to `~` (93)
- error cases: quality length differs from sequence length; invalid UTF-8
- a generated FASTA large enough that the total sequence in one batch passes 2
  GiB, and a generated long-read FASTQ that would pass 2 GiB at the default
  batch size

## What would make this a mistake

- The tensor loader benchmark shows that UTF-8 validation, or the conversion
  from strings to binary, takes a measurable share of loader time. In that case
  `sequence` should have been binary.
- Treating `Utf8`, `LargeUtf8` and `Utf8View` as equivalent causes more
  schema-mismatch errors for users than it prevents.
- It is probably undesirable if the schema for alignments uses different names
  for the same fields, for example SAM's `qname`, `seq` and `qual`. The same
  reads (say, a HiFi read set delivered as FASTQ or as unaligned BAM) would then
  get different column names depending on the file they were read from. Every
  pipeline that accepts both would need a renaming step.
- Null `quality_scores` values get silently filled with a default somewhere
  downstream, most likely when converting to tensors, which have no null. For
  example, filling with 0 makes reads that came from FASTA look like reads of
  the worst possible quality (Phred 0). Alternatively, producers start using
  null for qualities they could not parse, despite rule 11. Either would mean
  the nullable column costs more than the convenience of combining FASTA and
  FASTQ tables.
- Most consumers turn `quality_scores` back into Phred+33 strings, for example
  to write FASTQ, or the cost of storing nested lists dominates in practice. In
  that case the string should have stayed canonical.

## Unresolved questions

1. **Schema metadata:** this schema may define specific metadata keys, for
   example a schema identifier and version, the source format or the alphabet
   (see Future possibilities). Which keys belong here, and how should custom
   Arrow metadata be encoded? The encoding is likely to be shared by every
   CompoSeq schema.
2. **Record order:** should producers guarantee file order, given that
   polars-bio reads partitions in parallel? Should there be an optional
   row-index column?

## Future possibilities

- **Slicing.** Extracting sequence at a set of intervals, for example region
  queries on indexed FASTA (`.fai`). This is the most common way many workflows
  use a reference, and it belongs with the Execution workstream rather than
  here, for three reasons:

  - It depends on the coordinate conventions being defined there (0-based
    half-open versus 1-based closed, clipping at the end of a chromosome, strand
    and reverse complement).
  - It is close to the rasterization kernels: slicing at intervals and one-hot
    encoding the result is the input pipeline for sequence models.
  - Its output may need more than this schema: coordinate columns, a link back
    to the source record and possibly tensor output.

  The slicing RFC should not depend on how the sequence is stored. Plain FASTA
  with `.fai`, BGZF FASTA with `.gzi` and `.fai`, and 2bit all support random
  access to regions. ADAM's `Slice` record is prior art for this (see Prior
  art). Slices should probably identify their reference by content digest, not
  by assembly name (see the next item).

- **Content digests.** FASTA, FASTQ and 2bit do not store digests, so this RFC
  defines none. Per-sequence digests are kernels for the Execution workstream.
  Each kernel should be named after the standard it implements, because
  standards hash a normalised sequence, not the stored bytes:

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

- **Reader conventions.** A cross-cutting RFC for reader behaviour that applies
  to every CompoSeq schema, such as treating `batch_size` as an upper bound
  (rule 9).

- **Schema metadata.** How custom Arrow metadata is encoded, and how it survives
  storage, is likely to be shared by every CompoSeq schema (unresolved question
  1). Candidates raised while drafting this RFC:

  - a schema identifier and version, for example
    `composeq:schema = sequence/0.1`;
  - the source format (FASTA, FASTQ, 2bit, a decoded FASTQ codec). A table no
    longer shows it, and it matters: a table read from 2bit can only contain
    `ACGTN` in either case;
  - the alphabet (DNA, RNA or protein), as ADAM's `alphabet` field recorded. It
    could also be a column. Producers would still not validate residues against
    it (rule 4);
  - the original FASTA line width (see Byte-exact FASTA round trips).

- **Permissive decoding.** An opt-in reader mode in which a field that fails to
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
  The width could be kept in metadata if this turns out to matter. Content-based
  digests such as GA4GH refget are unaffected.
