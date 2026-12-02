---
rfc: 6
authors: [Nezar Abdennur]
status: Draft
type: Schema
created: 2026-11-18
discussion:
supersedes:
---

# RFC 0006: Arrow schema for sequence alignments (SAM/BAM/CRAM)

## Summary

Define one Arrow schema, **Alignment 0.1**, for an alignment record, which
consists of:

- a **query** (the read): `name`, `sequence`, `quality_scores`
- the **placement** of the query on a reference: `chrom`, `start`, `end`,
  `strand`, `mapping_quality`
- the **alignment** between the query and the reference: the decoded `cigar`
  operations
- attributes of the record:
  - the record's bit `flags`, kept as one integer
  - the mate's locus (`mate_chrom`, `mate_start`)
  - the `template_length`
  - the SAM tags

SAM tags are split between a struct of declared, typed tags and a lossless map
of the raw text of the remaining tags.

SAM, BAM and CRAM records map onto this model, one row per record. SAM
placeholders (`*`, POS 0, MAPQ 255) become null. Mapped, unmapped, secondary and
supplementary records share one table. An unaligned read is a record of this
type with its placement and alignment empty, so uBAM files produce rows of this
schema too.

The contract is the Arrow stream.

## Motivation

An aligner places each sequenced read on a reference. An alignment record holds
the read itself and the position and orientation at which the aligner placed it,
with a measure of the aligner's confidence. It also holds the base-by-base
alignment between the read and the reference. In addition, each record carries a
set of flags describing the record, the position of the read's mate when the
read is one of a pair, and tags added by aligners and later tools. A read that
was never placed is represented by the same kind of record, with no placement.

SAM and its binary forms, BAM and CRAM, define this model, and nearly all
alignments are distributed in them. The schema therefore uses their vocabulary.
However, readers of these files do not agree on how to represent the model as a
table. For example, SAM's placeholders become null in one reader and values or
empty strings in another, so a filter such as `mapping_quality >= 30` gives
different answers. Some readers nest the tags and others put them at the top
level, some widen their integer types, and some drop tags that were not
declared.

This RFC defines the alignment record as an Arrow record type and then specifies
how SAM, BAM and CRAM records map onto it. Details of the text and binary
encodings are confined to the mapping rules.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174. This RFC follows CompoSeq RFC 0001; rule numbers cited as
"RFC 0001 rule N" refer to it.

### Scope

This RFC specifies the alignment record type: a query sequence, its placement on
a reference, the alignment between the two, and attributes of the record. It
then specifies how SAM text, BAM and CRAM map onto it, one row per record (RFC
0001, Scope), for whole-file reads and region queries alike. It does not specify
parsing, which follows the SAM, BAM and CRAM specifications (hts-specs), nor
CRAM decoding, which needs the reference sequences and is the producer's
concern. Other sources of alignments (SRA alignment tables, PAF once decoded)
MAY produce the type, keeping the meaning of each column; the conformance suite
tests only SAM, BAM and CRAM.

### The alignment record type

An alignment record has three parts, and attributes:

| Part           | Columns                                                                      | What it is                                                                                                           |
| -------------- | ---------------------------------------------------------------------------- | -------------------------------------------------------------------------------------------------------------------- |
| **Query**      | `name`, `sequence`, `quality_scores`                                         | the read, with RFC 0002's definitions, in the orientation the record stores it                                       |
| **Placement**  | `chrom`, `start`, `end`, `strand`, `mapping_quality`                         | where on the reference the query was placed, which way, and how confidently (RFC 0001 rules 1, 3–4, 6–8)             |
| **Alignment**  | `cigar`                                                                      | how the query's bases map onto the placed span                                                                       |
| **Attributes** | `flags`, `mate_chrom`, `mate_start`, `template_length`, `tags`, `tags_other` | a bitset of record properties; a related locus (RFC 0001 rule 2); a pair statistic; the declared and undeclared tags |

An **unaligned read** is a record whose placement and alignment are empty: the
query columns and attributes are present and `chrom`, `start`, `end`, `strand`,
`mapping_quality` and `cigar` are null. It is the type with two parts empty, not
a different type, so an unaligned BAM or CRAM produces this schema (and MAY
project to RFC 0002's columns plus the tags).

| Column            | Logical type                             | Nullable | Part      |
| ----------------- | ---------------------------------------- | -------- | --------- |
| `name`            | string                                   | yes      | query     |
| `sequence`        | string                                   | yes      | query     |
| `quality_scores`  | list<uint8>                              | yes      | query     |
| `chrom`           | string                                   | yes      | placement |
| `start`           | integer (position)                       | yes      | placement |
| `end`             | integer (position)                       | yes      | placement |
| `strand`          | string                                   | yes      | placement |
| `mapping_quality` | integer (UInt8)                          | yes      | placement |
| `cigar`           | list\<struct\<op: string, len: integer>> | yes      | alignment |
| `flags`           | integer (UInt16)                         | no       | attribute |
| `mate_chrom`      | string                                   | yes      | attribute |
| `mate_start`      | integer (position)                       | yes      | attribute |
| `template_length` | integer (Int32)                          | no       | attribute |
| `tags`            | struct\<declared tags…>                  | no       | attribute |
| `tags_other`      | map\<string, string>                     | no       | attribute |

1. **Names, projection and required columns.** The column names above are
   canonical. Producers MUST emit columns under these names and SHOULD use the
   order shown when they emit all of them. A producer MUST emit every column
   except `tags` and `tags_other` for every input, unless the caller requests a
   projection. `tags` is emitted when the producer declares tags (rule 15), and
   `tags_other` is optional (rule 14). Projections and extra columns follow RFC
   0001 rule 15; an extra column may be another representation of a canonical
   column (for example `cigar_string`, see rule 10). Names within one output
   MUST be unique.

2. **Nullability.** `nullable` flags follow the table, as RFC 0001 rule 15 says.
   Null means absent in the source and nothing else (RFC 0001 rule 10). Rules A1
   and A2 list the placeholders of SAM and BAM that mean absent. A
   `template_length` of `0` is a value and is kept.

3. **Unmapped, secondary and supplementary records** are rows of the same table,
   with the same schema. Producers MUST NOT drop or reorder them, and MUST NOT
   null a field because flag 0x4, 0x100 or 0x800 is set. Only absent values
   produce nulls (rule 2). A placed unmapped read (0x4 set, with a reference
   name and position) therefore keeps `chrom` and `start`.

### Query

4. **`name`** is the query name. It is the same field as RFC 0002's `name`,
   except that it is nullable, because an alignment record may have no name. For
   a CRAM file whose names were not stored, see rule A3.

5. **`sequence`** is the query sequence, with RFC 0002 rule 3's definition:
   every character kept as parsed, including case, `=` and `.`. The sequence is
   in the orientation the record stores it, which for a reverse-strand record
   (0x10) is the reverse complement of the read as sequenced. Producers MUST NOT
   re-orient it. An absent sequence MUST be emitted as null, not `""`. `""`
   keeps its RFC 0002 meaning, an empty sequence.

6. **`quality_scores`** are the base qualities, with RFC 0002 rule 4's
   definition: one Phred score per base as `uint8`. Absent qualities MUST be
   emitted as null. When `sequence` is null, `quality_scores` MUST be null. When
   both are present, their lengths MUST be equal; otherwise the producer MUST
   report an error. Elements MUST NOT be null.

### Placement

7. **`chrom`, `start`, `end`.** These are the RFC 0001 locus columns (rules 1,
   3, 4 and 6–8).

   - `chrom` is the name of the reference sequence. Producers MAY emit a
     `Dictionary`, in an order the caller chooses (RFC 0001 rule 7).
   - `start` is the 0-based position of the first reference base the alignment
     covers, or null when the record is unplaced (RFC 0001 rule 10).
   - `end` is `start` plus the reference span of the CIGAR, which is the sum of
     the lengths of `M`, `D`, `N`, `=` and `X` operations. It is 0-based
     exclusive, so `end - start` is the number of reference bases covered. When
     the reference span is zero, which includes every record with no CIGAR (a
     placed unmapped read) and a CIGAR of only clips and insertions, `end`
     equals `start`: the placement is the empty interval `[start, start)`, and
     `end − start` is 0 bases covered. htslib's `bam_endpos` gives `start + 1`
     for these so that they fall into an index bin; that is an indexing need,
     not an extent, and producers MUST NOT emit it (see Rationale). `end` is
     null exactly when `start` is null.
   - A producer MAY emit 1-based closed positions when asked (RFC 0001 rule 4);
     `start` and `mate_start` then carry `composeq:base`, and `end` has the same
     value in both conventions.

8. **`strand`** is the orientation of the placement: `-` when flag 0x10 is set,
   `+` when it is clear, null when `start` is null (an unplaced record has no
   orientation on the reference). It is a projection of `flags` and MUST agree
   with it; it exists so that an alignment table carries the full RFC 0001 locus
   set (`chrom`, `start`, `end`, `strand`) that interval kernels and joins key
   on, without decoding a bitset. Its logical type and physical types follow RFC
   0001 rule 8.

9. **`mapping_quality`** is the mapping quality as `UInt8`, or null when it is
   not available (RFC 0001 rule 10). A mapping quality of 0 on an unmapped read
   is kept as 0.

### Alignment

10. **`cigar`** is the CIGAR decoded into one element per operation, in order:
    `List<Struct<op, len>>`.
    - `op` has the logical type string, restricted to the nine operation
      characters `M`, `I`, `D`, `N`, `S`, `H`, `P`, `=`, `X`. Producers SHOULD
      emit it as a `Dictionary` over `Utf8` whose values are those nine
      characters in that order, so that the dictionary index is the BAM
      operation code (0–8). Consumers MUST accept `Utf8` and a `Dictionary` over
      it with any integer index type. A bare integer code column is not an
      equivalent physical type.
    - `len` has the logical type integer. Producers SHOULD emit `UInt32`, which
      holds BAM's 28-bit length. Consumers MUST also accept `Int64`. Elements of
      the list MUST NOT be null.
    - An absent CIGAR is null. An empty list does not occur from these sources.
    - A producer MAY offer the SAM string form as an extra column (rule 1), for
      example `cigar_string`, as a projection of this column. It MUST NOT use it
      in place of `cigar`.

### Attributes

11. **`flags`** is FLAG as an unsigned integer. The natural value of a bitset is
    the integer (RFC 0001, Scope); decoded booleans are a derived
    representation. Producers SHOULD emit `UInt16`, which is the width SAM
    defines and BAM stores. Consumers MUST accept `UInt16` and `UInt32`.

12. **`mate_chrom`, `mate_start`.** The mate locus, a related locus with the
    `mate_` prefix (RFC 0001 rule 2).

    - `mate_chrom` is the name of the reference sequence of the mate, written
      out in full, or null when there is none. It SHOULD use the same dictionary
      as `chrom`.
    - `mate_start` is the 0-based start of the mate, or null when the mate is
      unplaced.
    - There is no `mate_end`: the mate's CIGAR is not in the record.

13. **`template_length`** is TLEN as `Int32`, never null. The value `0` is kept
    (rule 2).

### Tags

SAM optional fields follow RFC 0001 rule 13: typed fields fixed before the first
batch, plus an optional lossless catch-all whose type does not depend on the
source.

14. **`tags_other`** is the catch-all, which a producer MAY offer: a
    `Map<Utf8, Utf8>` from tag name to the SAM text of the tag's type and value,
    `TYPE:VALUE`, for example `"i:42"`, `"Z:chr1,100,+,50M,60,0;"`,
    `"B:C,1,2,3"`, `"H:1AE301"`. The type character is kept so that `H` and `B`
    arrays, and `A` and single-character `Z` values, stay distinct.

    - It holds every tag of the record that is not in the declared set (rule
      15), in record order. Keys MUST be unique, as SAM requires.
    - A record with no such tags has an empty map, not null.
    - The column is never null.

15. **`tags`** is a `Struct` with one child per declared tag, named by the tag
    (RFC 0001 rule 14: source vocabulary keeps its spelling, so `NM`, not `nm`).
    Each child is nullable; null means the record does not carry the tag. A
    record that carries none of the declared tags has every child null; the
    struct itself is not null.

    - The declared set and its types MUST be fixed before the first batch (RFC
      0001 rule 13). How a producer arrives at it is its own concern: a caller's
      `(tag, SAM type)` pairs such as `("NM", "i")` or `("ML", "B:C")`, or a
      scan of the input. A producer MAY declare nothing, in which case `tags` is
      an empty struct (or omitted by projection).
    - A declared tag never appears in `tags_other`; a tag neither declared nor
      gathered there is not in the stream.
    - A tag whose value does not match its declared type MUST be reported as an
      error (RFC 0001 rules 11 and 13). It MUST NOT become null, and MUST NOT be
      moved to `tags_other`. Rule 16 says which values match.
    - The declaration is a fact about how the stream was produced, not something
      a consumer needs to read it, so it is out of band (RFC 0001 rule 16): a
      producer SHOULD expose the declaration it used, as `(tag, SAM type)`
      pairs, through a side channel. No field metadata records the SAM type
      code. The typed column's Arrow type is sufficient to tell the cases apart
      that the type character distinguishes in `tags_other` (`H` is `Binary`,
      `B:c` is `List<Int64>`), and a writer that needs the exact code takes it
      from the declaration.

16. **Tag types.** The Arrow type of a declared tag is fixed by its SAM type:

    | SAM type        | Arrow type      | Notes                                                                   |
    | --------------- | --------------- | ----------------------------------------------------------------------- |
    | `A`             | `Utf8`          | one printable character                                                 |
    | `c C s S i I`   | `Int64`         | one width for all records (RFC 0001 rule 13); covers BAM's \[−2³¹, 2³²) |
    | `f`             | `Float32`       |                                                                         |
    | `Z`             | `Utf8`          |                                                                         |
    | `H`             | `Binary`        | hex text decoded to bytes (RFC 0001, Scope)                             |
    | `B:c/C/s/S/i/I` | `List<Int64>`   | subtype unified, as for scalars                                         |
    | `B:f`           | `List<Float32>` |                                                                         |

    - A declaration of any integer type (`c` through `I`) means "integer"; a
      value stored at any width matches it. Likewise any integer `B` subtype
      matches a `B` integer declaration. `B:f` matches only `B:f`, so a `B:f`
      value under an integer `B` declaration is an error.
    - An integer value under an `f` declaration matches when `Float32`
      represents it exactly, and is converted. Otherwise it is an error. Some
      writers emit `i:0` for a float tag.
    - String and list columns follow RFC 0002 rule 6 for equivalent physical
      types.
    - This table is the whole of what the schema says about a tag: its Arrow
      type follows from its declared SAM type and nothing else. What a tag
      *means* (that `MM`/`ML` encode base modifications, that `OQ` is a Phred+33
      string parallel to QUAL, that `NM` counts mismatches) is the vocabulary of
      the tools that write it, and the schema does not interpret it. A
      representation that decodes a tag's meaning (base modifications from
      `MM`/`ML`, which also need SEQ, FLAG and clipping) is a derived
      representation (RFC 0001, Scope), for a later RFC or a producer's option.

### Metadata

Everything a consumer needs to read an alignment row is in the data (RFC 0001
rule 16). The stream carries two of RFC 0001's hint keys and defines no new
ones: `composeq:schema` (rule 17), and on 1-based output `composeq:base` on the
start columns `start` and `mate_start` (rule 7, as RFC 0001 rule 4 requires).
The SAM header is out of band.

17. **Schema identity.** Producers SHOULD set `composeq:schema` to
    `alignment/0.1` (RFC 0001 rule 16).

18. **Reference sequences.** The `@SQ` lines (`SN`, `LN`, `M5`, `UR`, `AS`, `SP`
    and the rest) are facts about the source and are out of band (rule 19).
    Their names and lengths are the contig lengths of RFC 0001 rule 17. No
    metadata key carries them.

19. **Header.** The SAM header is out of band (RFC 0001 rule 16): it is not put
    in the stream's metadata. A producer SHOULD expose, through a side channel
    next to the stream, the header text exactly as read, which is what a writer
    needs for a byte-exact header, and the parsed records: `@HD` as one object,
    and `@RG`, `@PG` and `@CO` as arrays in header order, with `@RG` and `@PG`
    entries keyed by their two-letter attributes and `@CO` entries as strings.
    For CRAM the header is the SAM header stored in the file's header container.
    How the side channel is exposed is outside this RFC (RFC 0001 rule 16).

### Mapping from SAM text

A1. Records are parsed as SAMv1 defines. Each mandatory field maps to the column
of the same meaning: QNAME to `name`, RNAME to `chrom`, POS to `start`, MAPQ to
`mapping_quality`, CIGAR to `cigar`, RNEXT and PNEXT to the mate columns, TLEN
to `template_length`, SEQ to `sequence` and QUAL to `quality_scores`. A field
whose value is outside the range the specification gives, or whose text does not
parse, is an error (RFC 0001 rule 11).

- **Placeholders.** `*` in QNAME, RNAME, CIGAR, RNEXT, SEQ and QUAL, `0` in POS
  and PNEXT, and `255` in MAPQ mean absent and become null (rule 2). Producers
  MUST NOT emit 255 as a `mapping_quality`. TLEN `0` is not a placeholder (RFC
  0001 rule 10). The SAM grammar does not allow an empty SEQ, so `""` does not
  occur from SAM.
- **Positions.** `start` is POS − 1 and `mate_start` is PNEXT − 1. POS 0 is
  SAM's placeholder for an unplaced record; unlike VCF's POS 0, it never denotes
  a position.
- `quality_scores` is decoded from Phred+33. A QUAL character outside `!`–`~` is
  an error.
- `RNEXT` of `=` MUST be resolved to the record's own `chrom` (rule 12).
- A SAM text file that carries a `CG` tag with a `kSmN` CIGAR is treated as rule
  A2 says, the same as BAM.
- Tags are parsed as `TAG:TYPE:VALUE`. In SAM text an `i` value has no width; it
  is an error if it does not fit `Int64`.

### Mapping from BAM

A2. BAM records map as follows.

- `refID` −1 → `chrom` null; otherwise the `@SQ` name at that index. A
  producer that emits `chrom` as a dictionary (rule 7) can offer `@SQ` order,
  under which dictionary index *i* is refID *i*, and then use the stored refID
  as the index directly. For SAM text, `@SQ` order is likewise one order a
  producer can offer.
- `pos` −1 → `start` null; otherwise `start = pos`. The same for
  `next_refID`/`next_pos` and the mate columns. A `next_refID` equal to `refID`
  is simply the same name; there is no `=` in BAM.
- `mapq` 255 → null.
- `n_cigar_op` 0 → `cigar` null. Each packed `uint32` gives `op = code & 0xF`
  and `len = code >> 4`.
- **Long CIGARs.** When a record carries the real CIGAR in a `CG:B,I` tag and a
  placeholder of the form `kSmN` in the CIGAR field (SAMv1 §4.2.2; BAM counts
  operations in 16 bits, SAM text has no limit and CRAM stores no CIGAR field,
  so the placeholder exists only in BAM), producers MUST emit the CIGAR from the
  `CG` tag and MUST NOT emit the placeholder. The consumed `CG` tag MUST NOT
  appear in `tags` or `tags_other`. A `CG` tag on a record whose CIGAR is not
  such a placeholder is an ordinary tag.
- `l_seq` 0 → `sequence` and `quality_scores` null. Otherwise `sequence` is the
  4-bit encoding decoded to `=ACMGRSVTWYHKDBN`, and `quality_scores` is null if
  every quality byte is `0xFF`, else the bytes as stored. Producers MUST check
  `l_seq` before treating an empty quality slice as absent, because some
  libraries return the same empty slice for both.
- Tags are decoded from the binary aux fields. Integer widths are unified (rule
  16). BAM stores typed values, not text, so `tags_other` holds each value's
  SAM text as rendered by the producer: every integer type `c C s S i I` is
  written as `i:`, and `B` subtypes keep their letter. A BAM and the SAM text
  it was converted from give equal tables except in `tags_other`, since the
  same value can be written as text in more than one way (`f:1.5`,
  `f:1.50`).

### Mapping from CRAM

A3. CRAM is decoded to SAM-equivalent records by the producer, which needs the
reference sequences; how it finds them is its concern. Once decoded, rules A1
and A2 apply. Two things a CRAM decoder may do are facts about the source, not
about this schema, and a producer SHOULD state them out of band (RFC 0001 rule
16\) rather than have the schema decide them: it may generate read names when the
file stores none (the decoder's names are then not in the source, and whether
`name` carries them or is null is the producer's choice, stated), and it may
recompute `MD` and `NM` (whether they appear in `tags` is likewise stated). CRAM
keeps each tag's BAM integer width in its tag dictionary; widths are unified as
in BAM.

### Input the specifications leave undefined

The SAM specification states requirements that real files sometimes break,
without saying what a reader should do. Two cases, with recommendations rather
than rules:

- A record that carries the same tag twice, which SAM forbids. Recommend: report
  an error, since `tags_other` cannot hold both and neither value can be
  preferred.
- A CIGAR whose query length (the sum of `M`, `I`, `S`, `=` and `X`) differs
  from the length of a present SEQ. Recommend: report an error, as htslib does.

## Rationale and alternatives

**Reusing RFC 0002's read fields.** The alternative is SAM's names (`qname`,
`seq`, `qual`), which oxbow uses today. RFC 0002 already argued against them:
unaligned reads arrive as FASTQ from some tools and as uBAM from others, and the
two tables should concatenate without renaming. datafusion-bio-formats'
alignment columns already use `name`/`sequence`/`quality_scores`, and its
predecessor SeQuiLa moved away from SAM names once. ADAM made the same move
(bdg-formats #126). The remaining names (`flags`, `mapping_quality`,
`mate_chrom`, `mate_start`, `template_length`) are datafusion-bio-formats' as
well, which makes it the only member project with nothing to rename.

**Placeholders as null, including SEQ `*`.** RFC 0001 rule 10 decides this. The
one case that needed a decision was SEQ, which oxbow and datafusion-bio-formats
both emit as `""`. `""` would conflate "secondary record whose sequence was
dropped" with "empty read", and would make `length(sequence)` lie. Null makes
the secondary-record case, which SAMv1 §2 recommends, visible in a filter.

**TLEN kept as 0.** TLEN 0 means both "unavailable" and "single-segment
template", and the specification does not call it a placeholder. RFC 0001 rule
10 keeps community placeholders as values; a null would need a rule the
specification does not give.

**`end` equal to `start` for zero span.** The alternative, used by htslib's
`bam_endpos` and by oxbow in `"01"` mode, is `start + 1`: the record covers one
base, so that region queries find placed unmapped reads next to their mates.
That is an indexing convenience, and it makes `end - start` claim a reference
span of one base that the record does not have. RFC 0001 rule 3 says
`end - start` is the length and that an empty interval has `start == end`.
Region queries on placed unmapped reads are a producer concern, since the index
already finds them.

**RNEXT `=` resolved to the name.** `=` is a compression of the text format; BAM
has no `=`, it stores a refID. Resolving it makes `mate_chrom == chrom` true for
mates on the same reference, with no special case. oxbow already resolves it;
duckdb-miint keeps it. A writer can reintroduce `=`.

**`flags` as an integer, not booleans.** Every Arrow and SQL reader surveyed
keeps the integer. ADAM's eleven booleans lost information in two places: a
record with both or neither of 0x40/0x80 looks like the default, and its SAM
converter never set `secondaryAlignment`. GA4GH replaced 0x1/0x40/0x80 with
`number_reads`/`read_number`, which cannot round-trip either. The integer is
lossless; booleans are a view, and belong to the derived-representations RFC.

**CIGAR decoded.** This is the case where RFC 0001, Scope reopens a choice the
prior art made by habit. The string is a text serialization of a list of
(operation, length) pairs, the same kind of thing as Phred+33. BAM stores the
pairs as packed integers; the text exists only for SAM. Decoding needs nothing
but the field and involves no choices, so rule 10 says the schema holds the
decoded form.

- **For the string:** every Arrow and SQL reader emits it; every tool and user
  knows it; it is one flat column in storage, where a list of structs is three
  buffers.
- **For the list:** reference span, aligned query length, clip lengths and
  pileups from the string mean parsing it per row in a UDF that each project
  writes. From the list they are `sum(len) filter (op in ...)`, expressible in
  any engine. BAM already stores the pairs, so a BAM producer avoids one
  serialization. GA4GH `CigarUnit`, pysam `cigartuples` and bionumpy's parallel
  arrays all chose the structured form when not bound to SAM text.
- **Neither is lossy**, and either converts to the other without context. The
  question is which is canonical and which is a projection.

This RFC takes the list, with the string as an optional extra column. `op` as a
dictionary whose index equals the BAM code lets a BAM producer emit the op
buffer without a lookup and a consumer read it as either a code or a character.
Packed `uint32` (datafusion-bio-formats' `Binary` option, duckhts' `UINTEGER[]`)
is the BAM encoding, not a natural value, and stays an extra column at most.

**Tags: struct plus map.** RFC 0001 rule 13 fixes the pattern. What this RFC
adds:

- **The map value keeps the type character.** duckhts' map stores only the value
  text, so `H:1AE3` and `Z:1AE3` are the same, and so are a `B:c` array and a
  `Z` string of comma-separated numbers. ADAM dropped the type character in its
  first design and had to restore it (adam#92), and still cannot tell `H` from
  `B:c` on the way out. Keeping `TYPE:VALUE` costs two bytes per tag.
- **Partition, not duplication.** Holding every tag in `tags_other` as well as
  in `tags` would make the catch-all lossless regardless of declarations, at the
  cost of storing every declared tag twice, and the declared tags are the ones
  that matter for size (`ML`, `MM`, kinetics arrays). The declaration is visible
  to the caller (rule 15), so what was typed is known.
- **Integers to `Int64`.** The width of a tag varies from record to record by
  specification (SAMv1 §4.2.4) and from writer to writer (PacBio `ip`/`pw` as
  `B,C` or `B,S`); oxbow #107/#108 found this the hard way. `Int32` with an
  error on overflow (datafusion-bio-formats) rejects valid `I` values; `UInt32`
  rejects negative ones. `Int64` covers the whole BAM range.
- **`H` as `Binary`.** The hex string is an encoding of bytes (RFC 0001, Scope).
  No surveyed reader decodes it; none gave a reason not to.
- **Error on type mismatch.** oxbow and duckhts return null here, giving null a
  second meaning, which RFC 0001 rule 11 forbids. The relaxed mode in Future
  possibilities is the escape hatch.
- **Top-level columns per tag** (datafusion-bio-formats, duckhts, duckdb-miint,
  SeQuiLa) collide with core names and with DuckDB's case-insensitive
  identifiers. RFC 0001 rule 13 nests them.
- **A typed union map** (GA4GH `Attributes`) would need no declaration, but no
  Arrow reader uses a union, engine support is uneven, and the width problem
  returns inside the union.

**MM/ML kept raw.** Decoding base modifications needs SEQ, FLAG (0x10 reverses
the walk) and hard clips, and has normalization choices (implicit versus
explicit skips, `MN` staleness checks). That is the definition of a derived
representation in RFC 0001, Scope. pysam's `modified_bases` is the model for the
later RFC.

**One table for every record kind.** SRA splits primary, secondary and unaligned
records into separate tables; GenomicAlignments' `readGAlignments` drops
unmapped reads. One table keeps one row per record, and a filter on `flags`
reproduces any of the splits.

**A `strand` column, as a projection of `flags`.** An alignment has an
orientation, in bit 0x10 of `flags`, and strand is a property of the placement,
which is part of the type. Without the column an alignment table is the one
locus table in the series on which a join or a kernel keyed on
`chrom, start, end, strand` needs a flag decode first. The cost is one byte per
row, dictionary-encoded, and a value that could disagree with `flags`; rule 8
forbids the disagreement. An earlier draft left it out to keep every value in
one place.

**Tags typed, not interpreted.** An earlier draft decoded `MM`/`ML` by their
meaning and asked whether `OQ` and the other per-base Phred strings should be
decoded like QUAL. The SAM tag namespace is whatever aligners and callers emit,
and it keeps growing. A schema that interprets individual tags takes on the
upkeep of that vocabulary. Rule 16 stops at the SAM type: a tag's Arrow type
follows from `i`, `Z`, `B:C` and so on, and what the value means is for the
producer or a later RFC. The same line applies to CRAM (rule A3): what a decoder
generates or recomputes is a fact about the source, stated out of band, not a
case the schema adjudicates.

**Doing nothing.** The member projects keep their current schemas. Users who
combine FASTQ and uBAM, or who move between oxbow and polars-bio, keep writing
renaming and placeholder-fixing code, and `mapping_quality >= 30` keeps meaning
different things.

## Prior art

Checked against source code and specifications on 2026-11-17. The precedents
this RFC leans on:

- **oxbow** (member project). SAM names in lowercase plus `end`; `Int32`
  positions, 1-based by default; `Dictionary<Int32, Utf8>` for `rname` and
  `rnext` filled from `@SQ` in header order, so keys equal BAM refIDs; MAPQ 255,
  POS 0 and `*` to null, except SEQ `*` to `""`; `tags` as a struct of declared
  tags with every integer widened to `Int64` (#107, #108) and `Z` as a universal
  fallback; discovery by scanning 1024 records. CRAM through a FASTA repository.
  This RFC takes its dictionary and its integer widening.
- **datafusion-bio-formats / polars-bio** (member project). Descriptive names
  that this RFC adopts; `UInt32` positions and flags (the flags marked `FIXME`
  in its own code); MAPQ 255 kept; `*` to `""` or `"*"`; one top-level column
  per requested tag, with types resolved from a sample of 100 records, caller
  hints, or a built-in table of standard tags, and `Utf8` with a warning as a
  fallback; `c C s S i` to `Int32`, `I` to `UInt32`, with an error on overflow;
  `MM` as `Utf8` and `ML` as `List<UInt8>`; `@SQ`, `@RG`, `@PG` and `@HD` fields
  as JSON in `bio.bam.*` schema metadata; write support that rebuilds the header
  from that metadata. CRAM always adds computed `MD` and `NM`. This RFC takes
  its names and the shape of its header metadata for the side channel of rule
  19, and differs on placeholders, integer widths, nesting, and the computed
  CRAM tags.
- **Exon / biobear** (inactive since 2025). Descriptive names, `flag` as
  `Int32`, `quality_score` as decoded `List<Int64>` (the closest Arrow precedent
  for rule 6); tags as `List<Struct<tag, value: Utf8>>` or a struct typed from
  the first record of each file. No PNEXT or TLEN.
- **duckhts** (DuckDB, htslib). Uppercase SAM names; placeholders kept
  literally; 56 standard tags as typed columns with `BIGINT` for every integer
  width and NULL on a type mismatch; `AUXILIARY_TAGS` as `MAP(VARCHAR, VARCHAR)`
  of the value text without the type character; raw header text in Parquet
  metadata on export. Its map is the model for `tags_other`.
- **duckdb-miint.** `reference`/`position`/`stop_position`, eleven fixed Bowtie2
  tag columns, decoded quality on request, `=` kept. Its docs note that decoding
  `reference` to a name hides BAM refIDs, which a dictionary in `@SQ` order
  (rule A2) keeps visible.
- **ADAM / bdg-formats** (inactive). 0-based half-open; descriptive names after
  bdg-formats #126; flags as eleven booleans, with the losses described above;
  tags as one tab-joined SAM string that users asked to have replaced
  (bdg-formats #161); header as sidecar Avro files.
- **GA4GH schemas** (retired 2018) and **Google Genomics API v1.** `CigarUnit`
  with an operation enum and length; `Attributes` as a map of typed unions.
  Google's import documented what it lost: tag types, `@CO`, `@SQ` order, and
  the placement of unmapped reads. Rules 16, 19, A2 and 3 avoid each of these.
- **pysam.** 0-based `reference_start`, exclusive `reference_end`, `cigartuples`
  with BAM codes, `query_qualities` as uint8 or None, `modified_bases` for
  MM/ML. The closest library-level match for this schema's values.
- **Rsamtools.** `rname` as a factor over `@SQ` names; NA for `pos` and `mapq`
  whenever 0x4 is set, even for a placed unmapped read, which rule 3 does not
  do; per-tag vectors typed by the first value, with an error on mismatch.
- **bionumpy.** CIGAR as two parallel ragged arrays of op and length.
- **NCBI SRA (VDB).** Stores structured columns and derives `SAM_FLAGS`,
  `CIGAR_*` and Phred+33 text as read-only views: the strongest precedent for
  SAM text as a projection, and a warning, since it dropped arbitrary tags.
- **The SAM specification** defines the placeholders in rule A1 (§1.4), the
  varying integer widths (§4.2.4), the `CG` convention (§4.2.2), and the
  recommendation that secondary records carry SEQ and QUAL `*` (§2).

## What would make this a mistake

- **The decoded CIGAR costs more than it saves.** If most consumers turn it back
  into a string, for example to write SAM or to feed tools that take the string,
  or if the nested layout measurably slows scans of tables where the CIGAR is
  read but not computed on, the string should have been canonical and the list a
  kernel output.
- **Declarations are too awkward**, so every producer scans by default, the scan
  result is ignored, and `tags` becomes file-dependent in practice while
  `tags_other` carries most of the data as text. RFC 0001 lists this risk; it
  bites hardest here, because SAM has no header for tags.
- **Partitioning tags across two columns** turns out to be the wrong choice:
  users who declare a few tags and later want the rest have to re-read the file,
  and would have preferred `tags_other` to be complete.
- **Null placeholders break round trips** in a way writers cannot recover: for
  example a writer cannot tell a null `mapping_quality` (was 255) from a MAPQ
  the pipeline dropped, and so emits 255 for both. That is the intended
  behavior, but if users rely on a difference, the rule was wrong.
- **`end == start` for placed unmapped reads** makes them invisible to interval
  kernels that select by overlap, and users have to special-case them anyway.
  Then htslib's `start + 1` would have been the better convention.
- **Resolving RNEXT `=`** loses something a writer needed, for instance a
  byte-exact SAM round trip for files that mix `=` and explicit names.

## Unresolved questions

None at present. CIGAR is a list (rule 10, Rationale). An integer under an `f`
declaration is converted when exact, and a `B:f` value under an integer `B`
declaration is an error (rule 16).

## Conformance

The conformance suite will provide SAM text inputs with their BAM and, where a
reference is available, CRAM equivalents, and the expected output table as Arrow
IPC. The three encodings of one input give the same table, except in
`tags_other` (rule A2). The fixtures test the mapping from parsed records to
columns, not parsing. In addition to the RFC 0001 checks for position columns,
they cover:

- a placed unmapped read (0x4, RNAME and POS set, CIGAR `*`): `chrom` and
  `start` kept, `end == start`, `cigar` null, `mapping_quality` as stored;
- an unplaced unmapped read: `chrom`, `start`, `end`, `mate_chrom`, `mate_start`
  all null, `flags` and `template_length` present;
- SEQ `*` and QUAL `*` together (a secondary record), and SEQ present with QUAL
  `*` (BAM all `0xFF`): null, not `""`, in each case, and no empty-list
  confusion;
- MAPQ 255 → null; MAPQ 0 on an unmapped read kept;
- RNEXT `=` → `mate_chrom` equal to `chrom`; RNEXT `*` → null; RNEXT naming
  another reference;
- a zero-span alignment with a CIGAR of only soft clips and insertions
  (`end == start`), and a CIGAR with `N` and `D` (reference span counts them);
- a CIGAR with more than 65535 operations stored as `kSmN` plus `CG:B,I`:
  restored in `cigar`, `CG` absent from both tag columns; and a short CIGAR with
  an incidental `CG` tag kept as a tag;
- all nine CIGAR operations, with `op` dictionary indices equal to BAM codes;
- a tag (`NM`) stored as `c`, `C`, `s`, `S`, `i` and `I` across records of one
  file, read as one `Int64` column; an `I` value above 2³¹ and a negative `c`
  value in the same column;
- `B` arrays of each subtype (`c C s S i I f`) declared and undeclared, giving
  `List<Int64>`/`List<Float32>` and `"B:c,…"` text respectively;
- an `H` tag decoded to `Binary`, and as `"H:…"` in `tags_other`;
- an `A` tag and a one-character `Z` tag, distinct in `tags_other`;
- a tag declared with the wrong type (`NM` declared `Z`, `MD` declared `i`): the
  read fails; the same file with no declaration: both tags in `tags_other`;
- lowercase and `X`/`Y`/`Z` vendor tags (`zm:i`, `rq:f`, `XS:i`) undeclared in
  `tags_other` and declared by the caller in `tags`;
- `MM`/`ML` declared by the caller as `Z` and `B:C`, kept as `Utf8` and
  `List<Int64>`;
- secondary (0x100) and supplementary (0x800) records in the same table as the
  primary, in file order, with the supplementary hard-clipped (`H` ops at both
  ends, `sequence` shorter than the query);
- a reverse-strand record (0x10) with `sequence` as stored, not re-oriented, and
  `strand` `-`; a forward record with `strand` `+`; an unmapped record with
  `strand` null whatever 0x10 says;
- a record with no tags: `tags` children all null, `tags_other` an empty map;
- a uBAM file, concatenable with an RFC 0002 FASTQ table after projection; a
  header with no `@SQ`;
- header fixtures: `@SQ`, `@RG`, `@PG` and `@CO` absent from the stream's
  metadata (the side channel of rule 19 is not an Arrow IPC fixture and is
  checked by the producer's own tests);
- error cases: QUAL length differs from SEQ; a QUAL character outside `!`–`~`;
  an `i` value that does not fit `Int64`; an unknown CIGAR operation; invalid
  UTF-8 in a `Z` tag.

## Future possibilities

- **Decoded representations.** The RFC that RFC 0002 anticipated: flag booleans,
  the CIGAR string as a named projection, flattened top-level tag columns, base
  modifications from `MM`/`ML` (model: pysam `modified_bases`), and tensor-ready
  sequence encodings. Each is a view of this schema.
- **Pileup and per-base kernels.** Coverage, pileup and mismatch tables need the
  CIGAR, the sequence and, for `MD`, the reference. They belong to the Execution
  workstream and are the main consumers of the decoded `cigar`.
- **Relaxed decoding.** The opt-in mode from RFC 0001 and RFC 0002's Future
  possibilities, in which a tag that fails its declaration becomes null with the
  output marked as relaxed. It is the escape hatch for rule 15's error.
- **Writing.** The inverse mapping: how a table in this schema becomes SAM, BAM
  or CRAM, including when `name` is null, how `=` is reintroduced, how integer
  widths are chosen on output (from the out-of-band declaration, or the
  narrowest that fits), and how a header is rebuilt from the out-of-band header
  records. datafusion-bio-formats' serializer and duckdb-miint's
  `COPY … (FORMAT BAM)` are the precedents.
- **Reference identity.** A digest of the reference computed from the `@SQ` `M5`
  attributes, so that two files aligned to the same reference get the same
  digest without the reference at hand; which digest, and where it goes, is
  open.
- **Other alignment formats.** PAF and GAF (graph alignments) share most of this
  schema's fields but have no SAM tags and no quality. Whether they map onto
  this schema or get their own is for a later RFC.
