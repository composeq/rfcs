---
rfc: 6
authors: [Nezar Abdennur]
status: Draft
type: Schema
created: 2026-11-18
discussion: null
supersedes: null
---

# RFC 0006: Arrow schema for sequence alignments (SAM/BAM/CRAM)

## Summary

Define one Arrow schema, **Alignment 0.1**, for an alignment record: a
**query** (the read: `name`, `sequence`, `quality_scores`, with RFC 0002's
definitions), its **placement** on a reference (`chrom`, `start`, `end`,
`strand`, `mapping_quality`, with RFC 0001's locus columns), the **alignment**
between the two (`cigar`, decoded into a list of (operation, length) pairs),
and attributes of the record (`flags`, the mate as a related locus,
`template_length`, and the SAM tags, split between a struct of declared,
typed tags and a lossless map of the SAM text of every other). An unaligned
read is the type with its placement and alignment empty, so uBAM produces this
schema. SAM, BAM and CRAM are then mappings onto the type, one row per record;
SAM placeholders (`*`, POS 0, MAPQ 255) become null, and mapped, unmapped,
secondary and supplementary records share one table. The contract is the Arrow
stream; storage is out of scope.

## Motivation

Alignments are the largest data in most pipelines, and the member projects
already disagree about what an alignment table looks like:

- **Names.** oxbow uses SAM's abbreviations in lowercase (`qname`, `rname`,
  `pos`, `seq`, `qual`). datafusion-bio-formats uses descriptive names
  (`name`, `chrom`, `start`, `sequence`, `quality_scores`). The same HiFi read
  set read from FASTQ with RFC 0002 and from uBAM with oxbow gets different
  column names, so every pipeline that accepts both needs a renaming step. RFC
  0002 listed this as something that would make it a mistake.
- **Placeholders.** oxbow turns MAPQ 255, POS 0 and `*` into null, but turns
  SEQ `*` into `""`. datafusion-bio-formats keeps MAPQ 255 as a value, writes
  QNAME `*` as the string `"*"`, and SEQ and QUAL `*` as `""`. A filter such as
  `mapping_quality >= 30` gives different answers on the two engines.
- **Positions.** oxbow emits `Int32`, datafusion-bio-formats `UInt32`. Both
  default to 1-based output, and only one records that in metadata.
- **Tags.** oxbow nests declared tags in a `tags` struct and widens integers to
  `Int64`. datafusion-bio-formats makes one top-level column per requested tag,
  maps `c C s S i` to `Int32` and `I` to `UInt32`, and errors when a value does
  not fit. Both emit null for a tag they cannot parse. Neither keeps the tags
  that were not declared.
- **Quality.** Both keep the Phred+33 string, which RFC 0002 already replaced
  with decoded integers for FASTQ.

RFC 0001 settled the shared conventions. This RFC applies them to alignments
and settles what is specific to SAM: the mate locus, the flag word, CIGAR,
tags, and the header.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174. This RFC follows RFC 0001; rules cited as "RFC 0001 rule
*n*" are not restated here.

### Scope

This RFC specifies the alignment record type: a query sequence, its placement
on a reference, the alignment between the two, and attributes of the record.
It then specifies how SAM text, BAM and CRAM map onto it, one row per record
(RFC 0001 rule 21), for whole-file reads and region queries alike. It does not
specify parsing, which follows the SAM, BAM and CRAM specifications
(hts-specs), nor CRAM decoding, which needs the reference sequences and is the
producer's concern. Other sources of alignments (SRA alignment tables, PAF once
decoded) MAY produce the type, keeping the meaning of each column; the
conformance suite tests only SAM, BAM and CRAM.

### The alignment record type

An alignment record has three parts, and attributes:

| Part | Columns | What it is |
| --- | --- | --- |
| **Query** | `name`, `sequence`, `quality_scores` | the read, with RFC 0002's definitions, in the orientation the record stores it |
| **Placement** | `chrom`, `start`, `end`, `strand`, `mapping_quality` | where on the reference the query was placed, which way, and how confidently (RFC 0001 rules 1, 3–5, 7–9) |
| **Alignment** | `cigar` | how the query's bases map onto the placed span |
| **Attributes** | `flags`, `mate_chrom`, `mate_start`, `template_length`, `tags`, `tags_other` | a bitset of record properties; a related locus (RFC 0001 rule 2); a pair statistic; the declared and undeclared tags |

An **unaligned read** is a record whose placement and alignment are empty: the
query columns and attributes are present and `chrom`, `start`, `end`,
`strand`, `mapping_quality` and `cigar` are null. It is the type with two
parts empty, not a different type, so an unaligned BAM or CRAM produces this
schema (and MAY project to RFC 0002's columns plus the tags).

| Column            | Logical type                        | Nullable | Part | Null when (SAM placeholder) |
| ----------------- | ----------------------------------- | -------- | ---- | --------------------------- |
| `name`            | string                              | yes      | query | `*` |
| `sequence`        | string                              | yes      | query | `*` (BAM `l_seq` 0) |
| `quality_scores`  | list<uint8>                         | yes      | query | `*` (BAM all 0xFF) |
| `chrom`           | string                              | yes      | placement | `*` (BAM refID −1) |
| `start`           | integer (position)                  | yes      | placement | POS 0 (BAM pos −1): unplaced |
| `end`             | integer (position)                  | yes      | placement | `start` is null |
| `strand`          | string                              | yes      | placement | `start` is null |
| `mapping_quality` | integer (UInt8)                     | yes      | placement | 255 |
| `cigar`           | list<struct<op: string, len: integer>> | yes   | alignment | `*` (BAM `n_cigar_op` 0) |
| `flags`           | integer (UInt16)                    | no       | attribute | — |
| `mate_chrom`      | string                              | yes      | attribute | `*` (BAM next_refID −1) |
| `mate_start`      | integer (position)                  | yes      | attribute | PNEXT 0 (BAM −1) |
| `template_length` | integer (Int32)                     | no       | attribute | — |
| `tags`            | struct<declared tags…>              | no       | attribute | — (each field nullable) |
| `tags_other`      | map<string, string>                 | no       | attribute | — |

1. **Names and projection.** The column names above are canonical. Producers
   MUST emit columns under these names, SHOULD use the order shown when they
   emit all of them, and MAY emit a subset. Consumers MUST look columns up by
   name. A producer MAY add extra columns, including other representations of
   a canonical column (for example `cigar_string`, see rule 10), as RFC 0002
   rule 3 allows; names within one output MUST be unique.

2. **Nullability.** Producers SHOULD set each field's `nullable` flag as in
   the table. Consumers MUST NOT reject a schema only because a non-nullable
   column is flagged nullable (RFC 0001 rule 13). Null means absent in the
   source and nothing else (RFC 0001 rule 14). The placeholders of SAM are
   those in the "Null when" column: `*` for QNAME, RNAME, CIGAR, RNEXT, SEQ and
   QUAL; `0` for POS and PNEXT; `255` for MAPQ. TLEN `0` is not a placeholder
   (RFC 0001 rule 14) and is kept as `0`.

3. **Unmapped, secondary and supplementary records** are rows of the same
   table, with the same schema. Producers MUST NOT drop or reorder them, and
   MUST NOT null a field because flag 0x4, 0x100 or 0x800 is set. Only the
   placeholders in rule 2 produce nulls. A placed unmapped read (0x4 set, with
   RNAME and POS) therefore keeps `chrom` and `start`.

### Query

4. **`name`** is QNAME. It is the same field as RFC 0002's `name`, except that
   it is nullable: SAM allows `*`, which FASTQ does not. (TBD: a CRAM file
   whose names were dropped; the CRAM specification says the decoder should
   generate names. Whether producers emit the generated name or null is the
   producer's choice, stated out of band; see rule 22.)

5. **`sequence`** is SEQ, with RFC 0002 rule 4's definition: every character
   kept as parsed, including case, `=` and `.`. The sequence is in the
   orientation the file stores it, which for a reverse-strand record (0x10) is
   the reverse complement of the read as sequenced. Producers MUST NOT
   re-orient it. `*` MUST be emitted as null, not `""`. The SAM grammar does
   not allow an empty SEQ, so `""` does not occur from these sources; it keeps
   its RFC 0002 meaning (an empty sequence) for others.

6. **`quality_scores`** is QUAL, with RFC 0002 rule 5's definition: one Phred
   score per base as `uint8`, decoded from Phred+33 (SAM) or taken as stored
   (BAM, CRAM). `*` MUST be emitted as null. When `sequence` is null,
   `quality_scores` MUST be null. When both are present, their lengths MUST be
   equal; otherwise the producer MUST report an error. Elements MUST NOT be
   null.

### Placement

7. **`chrom`, `start`, `end`.** These are the RFC 0001 locus columns (rules 1,
   3, 5, 7, 8).
   - `chrom` is RNAME, resolved to the sequence name. Producers SHOULD emit a
     `Dictionary` whose values are the `@SQ` names in header order (RFC 0001
     rule 8), so that dictionary index *i* is BAM refID *i*.
   - `start` is the 0-based position of the first reference base the alignment
     covers: POS − 1 in SAM, `pos` as stored in BAM. POS 0 is SAM's placeholder
     for an unplaced record, so it is null (RFC 0001 rule 14); unlike VCF's
     POS 0, it never denotes a position.
   - `end` is `start` plus the reference span of the CIGAR, which is the sum
     of the lengths of `M`, `D`, `N`, `=` and `X` operations. It is 0-based
     exclusive, so `end - start` is the number of reference bases covered. When
     the reference span is zero, which includes every record with CIGAR `*`
     (a placed unmapped read) and a CIGAR of only clips and insertions, `end`
     equals `start`: the placement is the empty interval `[start, start)`, and
     `end − start` is 0 bases covered. htslib's `bam_endpos` gives `start + 1`
     for these so that they fall into an index bin; that is an indexing need,
     not an extent, and producers MUST NOT emit it (see Rationale). `end` is
     null exactly when `start` is null.
   - All three position columns (`start`, `end`, `mate_start`) carry
     `composeq:base` (RFC 0001 rule 5). A producer MAY emit 1-based closed
     positions when asked (RFC 0001 rule 4); `end` has the same value in both
     conventions.

8. **`strand`** is the orientation of the placement: `-` when flag 0x10 is
   set, `+` when it is clear, null when `start` is null (an unplaced record
   has no orientation on the reference). It is a projection of `flags` and
   MUST agree with it; it exists so that an alignment table carries the full
   RFC 0001 locus set (`chrom`, `start`, `end`, `strand`) that interval
   kernels and joins key on, without decoding a bitset. Its logical type and
   physical types follow RFC 0001 rule 9.

9. **`mapping_quality`** is MAPQ as `UInt8`, null for 255 (RFC 0001 rule 14,
    which names this placeholder). Producers MUST NOT emit 255. A MAPQ of 0 on
    an unmapped read is kept as 0.

### Alignment

10. **`cigar`** is the CIGAR decoded into one element per operation, in
    order: `List<Struct<op, len>>`.
    - `op` has the logical type string, restricted to the nine operation
      characters `M`, `I`, `D`, `N`, `S`, `H`, `P`, `=`, `X`. Producers SHOULD
      emit it as a `Dictionary` over `Utf8` whose values are those nine
      characters in that order, so that the dictionary index is the BAM
      operation code (0–8). Consumers MUST accept `Utf8` and a `Dictionary`
      over it with any integer index type. (TBD: whether a bare `UInt8` code
      column is also an equivalent physical type; see unresolved question 1.)
    - `len` has the logical type integer. Producers SHOULD emit `UInt32`, which
      holds BAM's 28-bit length. Elements of the list MUST NOT be null.
    - `*` is null. An empty list does not occur from these sources.
    - **Long CIGARs.** When a BAM or CRAM record carries the real CIGAR in a
      `CG:B,I` tag and a placeholder of the form `kSmN` in the CIGAR field
      (SAMv1 §4.2.2), producers MUST emit the CIGAR from the `CG` tag and MUST
      NOT emit the placeholder. The consumed `CG` tag MUST NOT appear in
      `tags` or `tags_other`. A `CG` tag on a record whose CIGAR is not such a
      placeholder is an ordinary tag.
    - A producer MAY offer the SAM string form as an extra column (rule 1),
      for example `cigar_string`, as a projection of this column. It MUST NOT
      use it in place of `cigar`.

### Attributes

11. **`flags`** is FLAG as an unsigned integer. The natural value of a bitset is
   the integer (RFC 0001 rule 20); decoded booleans are a derived
   representation. Producers SHOULD emit `UInt16`, which is the width SAM
   defines and BAM stores. Consumers MUST accept `UInt16` and `UInt32`.

12. **`mate_chrom`, `mate_start`.** The mate locus, a related locus with the `mate_` prefix
   (RFC 0001 rule 2).
   - `mate_chrom` is RNEXT. `=` MUST be resolved to the record's own `chrom`;
     `*` is null. It SHOULD use the same dictionary as `chrom`.
   - `mate_start` is PNEXT − 1, null for PNEXT 0.
   - There is no `mate_end`: the mate's CIGAR is not in the record.

13. **`template_length`** is TLEN as `Int32`, never null. The value `0` is kept
    (rule 2).

### Tags

SAM optional fields follow RFC 0001 rules 17–19: a lossless catch-all whose
type does not depend on the file, plus typed fields fixed before the first
batch.

14. **`tags_other`** is the catch-all: a
    `Map<Utf8, Utf8>` from tag name to the SAM text of the tag's type and
    value, `TYPE:VALUE`, for example `"i:42"`, `"Z:chr1,100,+,50M,60,0;"`,
    `"B:C,1,2,3"`, `"H:1AE301"`. The type character is kept so that `H` and
    `B` arrays, and `A` and single-character `Z` values, stay distinct.
    - It holds every tag of the record that is not in the declared set (rule
      15), in record order. Keys MUST be unique, as SAM requires.
    - A record with no such tags has an empty map, not null.
    - BAM integer widths are rendered as SAM text does: every integer type
      `c C s S i I` is written as `i:` and `B` subtypes keep their letter.
    - The column is never null and is always present unless projected away.

15. **`tags`** is a `Struct` with one child per declared tag, named by the tag
    (RFC 0001 rule 22: source vocabulary keeps its spelling, so `NM`, not
    `nm`). Each child is nullable; null means the record does not carry the
    tag. A record that carries none of the declared tags has every child null;
    the struct itself is not null.
    - The declared set and its types MUST be fixed before the first batch (RFC
      0001 rule 18). It comes from one or more of:
      1. a declaration by the caller, as `(tag, SAM type)` pairs such as
         `("NM", "i")`, `("ML", "B:C")`;
      2. a scan of part or all of the input, whose result MUST be visible to
         the caller;
      3. the standard tags of the SAMtags specification, with the types it
         gives them.
      A producer MAY declare nothing, in which case `tags` is an empty struct
      (or omitted by projection) and every tag is in `tags_other`.
    - A declared tag never appears in `tags_other`; the two columns partition
      the record's tags.
    - A tag whose value does not match its declared type MUST be reported as
      an error (RFC 0001 rules 15 and 18). It MUST NOT become null, and MUST
      NOT be moved to `tags_other`. (TBD: whether an integer value under an `f`
      declaration is a match; unresolved question 2.)
    - The declaration is a fact about how the stream was produced, not
      something a consumer needs to read it, so it is out of band (RFC 0001
      rule 25): a producer SHOULD expose the declaration it used, as `(tag,
      SAM type)` pairs, through a side channel. No field metadata records the
      SAM type code. The typed column's Arrow type is sufficient to tell the
      cases apart that the type character distinguishes in `tags_other` (`H` is
      `Binary`, `B:c` is `List<Int64>`), and a writer that needs the exact
      code takes it from the declaration.

16. **Tag types.** The Arrow type of a declared tag is fixed by its SAM type:

    | SAM type          | Arrow type       | Notes                                                     |
    | ----------------- | ---------------- | --------------------------------------------------------- |
    | `A`               | `Utf8`           | one printable character                                   |
    | `c C s S i I`     | `Int64`          | one width for all records (RFC 0001 rule 19); covers BAM's [−2³¹, 2³²) |
    | `f`               | `Float32`        |                                                           |
    | `Z`               | `Utf8`           |                                                           |
    | `H`               | `Binary`         | hex text decoded to bytes (RFC 0001 rule 20)              |
    | `B:c/C/s/S/i/I`   | `List<Int64>`    | subtype unified, as for scalars                           |
    | `B:f`             | `List<Float32>`  |                                                           |

    - A declaration of any integer type (`c` through `I`) means "integer";
      a value stored at any width matches it. Likewise any integer `B` subtype
      matches a `B` integer declaration. `B:f` matches only `B:f`.
    - String and list columns follow RFC 0002 rule 7 for equivalent physical
      types.
    - This table is the whole of what the schema says about a tag: its Arrow
      type follows from its declared SAM type and nothing else. What a tag
      *means* (that `MM`/`ML` encode base modifications, that `OQ` is a
      Phred+33 string parallel to QUAL, that `NM` counts mismatches) is the
      vocabulary of the tools that write it, and the schema does not interpret
      it. A representation that decodes a tag's meaning (base modifications
      from `MM`/`ML`, which also need SEQ, FLAG and clipping) is a derived
      representation (RFC 0001 rule 20), for a later RFC or a producer's
      option.

### Metadata

Everything a consumer needs to read an alignment row is in the data (RFC 0001
rule 23). The stream carries two of RFC 0001's hint keys and defines no new
ones; the SAM header is out of band.

17. **Schema identity.** Producers SHOULD set `composeq:schema` to
    `alignment/0.1` (RFC 0001 rule 24).

18. **Reference sequences.** Producers SHOULD set `composeq:contigs` from the
    `@SQ` lines, in header order, with `name` from `SN` and `length` from `LN`
    (RFC 0001 rule 24). A producer MAY add `digest`, the GA4GH seqcol digest
    of the collection, when it can compute it. The other `@SQ` attributes
    (`M5`, `UR`, `AS`, `SP` and the rest) are facts about the source and are
    out of band (rule 19); they MUST NOT be added to the `composeq:contigs`
    objects.

19. **Header.** The SAM header is out of band (RFC 0001 rule 25): it is not put
    in the stream's metadata. A producer SHOULD expose, through a side channel
    next to the stream, the header text exactly as read, which is what a
    writer needs for a byte-exact header, and the parsed records: `@HD` as one
    object, and `@RG`, `@PG` and `@CO` as arrays in header order, with `@RG`
    and `@PG` entries keyed by their two-letter attributes and `@CO` entries
    as strings. For CRAM the header is the SAM header stored in the file's
    header container. How the side channel is exposed is outside this RFC
    (RFC 0001 rule 25).

### Mapping from SAM text

20. Records are parsed as SAMv1 defines. Each mandatory field maps to the
    column in the table above. A field whose value is outside the range the
    specification gives, or whose text does not parse, is an error (RFC 0001
    rule 15).
    - `quality_scores` is decoded from Phred+33. A QUAL character outside
      `!`–`~` is an error.
    - `RNEXT` of `=` becomes the record's `chrom` (rule 12).
    - A SAM text file that carries a `CG` tag with a `kSmN` CIGAR is treated
      as rule 10 says, the same as BAM.
    - Tags are parsed as `TAG:TYPE:VALUE`. In SAM text an `i` value has no
      width; it is an error if it does not fit `Int64`.

### Mapping from BAM

21. BAM records map as follows.
    - `refID` −1 → `chrom` null; otherwise the `@SQ` name at that index, or the
      dictionary index itself when `chrom` is a dictionary.
    - `pos` −1 → `start` null; otherwise `start = pos`. The same for
      `next_refID`/`next_pos` and the mate columns. A `next_refID` equal to
      `refID` is simply the same name; there is no `=` in BAM.
    - `mapq` 255 → null.
    - `n_cigar_op` 0 → `cigar` null. Each packed `uint32` gives `op = code &
      0xF` and `len = code >> 4`. Rule 10 applies for `CG`.
    - `l_seq` 0 → `sequence` and `quality_scores` null. Otherwise `sequence` is
      the 4-bit encoding decoded to `=ACMGRSVTWYHKDBN`, and `quality_scores` is
      null if every quality byte is `0xFF`, else the bytes as stored. Producers
      MUST check `l_seq` before treating an empty quality slice as absent;
      some libraries return the same empty slice for both (noodles does).
    - Tags are decoded from the binary aux fields. Integer widths are unified
      (rule 16); `tags_other` renders them as rule 14 says.

### Mapping from CRAM

22. CRAM is decoded to SAM-equivalent records by the producer, which needs
    the reference sequences; how it finds them is its concern. Once decoded,
    rules 20 and 21 apply. Two things a CRAM decoder may do are facts about
    the source, not about this schema, and a producer SHOULD state them out
    of band (RFC 0001 rule 25) rather than have the schema decide them: it may
    generate read names when the file stores none (the decoder's names are
    then not in the source, and whether `name` carries them or is null is
    the producer's choice, stated), and it may recompute `MD` and `NM`
    (whether they appear in `tags` is likewise stated). CRAM keeps each tag's
    BAM integer width in its tag dictionary; widths are unified as in BAM.

## Rationale and alternatives

**Reusing RFC 0002's read fields.** The alternative is SAM's names (`qname`,
`seq`, `qual`), which oxbow uses today. RFC 0002 already argued against them:
unaligned reads arrive as FASTQ from some tools and as uBAM from others, and
the two tables should concatenate without renaming. datafusion-bio-formats'
alignment columns already use `name`/`sequence`/`quality_scores`, and its
predecessor SeQuiLa moved away from SAM names once. ADAM made the same move
(bdg-formats #126). The remaining names (`flags`, `mapping_quality`,
`mate_chrom`, `mate_start`, `template_length`) are datafusion-bio-formats' as
well, which makes it the only member project with nothing to rename.

**Placeholders as null, including SEQ `*`.** RFC 0001 rule 14 decides this.
The one case that needed a decision was SEQ, which oxbow and
datafusion-bio-formats both emit as `""`. `""` would conflate "secondary
record whose sequence was dropped" with "empty read", and would make
`length(sequence)` lie. Null makes the secondary-record case, which SAMv1 §2
recommends, visible in a filter.

**TLEN kept as 0.** TLEN 0 means both "unavailable" and "single-segment
template", and the specification does not call it a placeholder. RFC 0001 rule
14 keeps community placeholders as values; a null would need a rule the
specification does not give.

**`end` equal to `start` for zero span.** The alternative, used by htslib's
`bam_endpos` and by oxbow in `"01"` mode, is `start + 1`: the record covers one
base, so that region queries find placed unmapped reads next to their mates.
That is an indexing convenience, and it makes `end - start` claim a reference
span of one base that the record does not have. RFC 0001 rule 3 says `end -
start` is the length and that an empty interval has `start == end`. Region
queries on placed unmapped reads are a producer concern, since the index
already finds them.

**RNEXT `=` resolved to the name.** `=` is a compression of the text format;
BAM has no `=`, it stores a refID. Resolving it makes `mate_chrom == chrom`
true for mates on the same reference, with no special case. oxbow already
resolves it; duckdb-miint keeps it. A writer can reintroduce `=`.

**`flags` as an integer, not booleans.** Every Arrow and SQL reader surveyed
keeps the integer. ADAM's eleven booleans lost information in two places: a
record with both or neither of 0x40/0x80 looks like the default, and its SAM
converter never set `secondaryAlignment`. GA4GH replaced 0x1/0x40/0x80 with
`number_reads`/`read_number`, which cannot round-trip either. The integer is
lossless; booleans are a view, and belong to the derived-representations RFC.

**CIGAR decoded (the key open decision).** This is the case where RFC 0001
rule 20 reopens a choice the prior art made by habit. The string is a text
serialization of a list of (operation, length) pairs, the same kind of thing
as Phred+33. BAM stores the pairs as packed integers; the text exists only for
SAM. Decoding needs nothing but the field and involves no choices, so rule 18
says the base schema holds the decoded form.

- **For the string:** every Arrow and SQL reader emits it; every tool and user
  knows it; it is one flat column in storage, where a list of structs is three
  buffers.
- **For the list:** reference span, aligned query length, clip lengths and
  pileups from the string mean parsing it per row in a UDF that each project
  writes. From the list they are `sum(len) filter (op in ...)`, expressible
  in any engine. BAM already stores the pairs, so a BAM producer avoids one
  serialization. GA4GH `CigarUnit`, pysam `cigartuples` and bionumpy's
  parallel arrays all chose the structured form when not bound to SAM text.
- **Neither is lossy**, and either converts to the other without context. The
  question is which is canonical and which is a projection.

This draft takes the list, with the string as an optional extra column, and
flags the decision for Review (unresolved question 1). `op` as a dictionary
whose index equals the BAM code lets a BAM producer emit the op buffer without
a lookup and a consumer read it as either a code or a character. Packed
`uint32` (datafusion-bio-formats' `Binary` option, duckhts' `UINTEGER[]`) is
the BAM encoding, not a natural value, and stays an extra column at most.

**Tags: struct plus map.** RFC 0001 rules 17–19 fix the pattern. What this RFC
adds:

- **The map value keeps the type character.** duckhts' map stores only the
  value text, so `H:1AE3` and `Z:1AE3` are the same, and so are a `B:c` array
  and a `Z` string of comma-separated numbers. ADAM dropped the type character
  in its first design and had to restore it (adam#92), and still cannot tell
  `H` from `B:c` on the way out. Keeping `TYPE:VALUE` costs two bytes per tag.
- **Partition, not duplication.** Holding every tag in `tags_other` as well as
  in `tags` would make the catch-all lossless regardless of declarations, at
  the cost of storing every declared tag twice, and the declared tags are the
  ones that matter for size (`ML`, `MM`, kinetics arrays). The declaration is
  visible to the caller (rule 15), so what was typed is known.
- **Integers to `Int64`.** The width of a tag varies from record to record by
  specification (SAMv1 §4.2.4) and from writer to writer (PacBio `ip`/`pw` as
  `B,C` or `B,S`); oxbow #107/#108 found this the hard way. `Int32` with an
  error on overflow (datafusion-bio-formats) rejects valid `I` values;
  `UInt32` rejects negative ones. `Int64` covers the whole BAM range.
- **`H` as `Binary`.** The hex string is an encoding of bytes (RFC 0001 rule
  20). No surveyed reader decodes it; none gave a reason not to.
- **Error on type mismatch.** oxbow and duckhts return null here, giving null
  a second meaning, which RFC 0001 rule 15 forbids. The relaxed mode in
  Future possibilities is the escape hatch.
- **Top-level columns per tag** (datafusion-bio-formats, duckhts,
  duckdb-miint, SeQuiLa) collide with core names and with DuckDB's
  case-insensitive identifiers. RFC 0001 rule 18 nests them.
- **A typed union map** (GA4GH `Attributes`) would need no declaration, but
  no Arrow reader uses a union, engine support is uneven, and the width
  problem returns inside the union.

**MM/ML kept raw.** Decoding base modifications needs SEQ, FLAG (0x10 reverses
the walk) and hard clips, and has normalization choices (implicit versus
explicit skips, `MN` staleness checks). That is the definition of a derived
representation in RFC 0001 rule 20. pysam's `modified_bases` is the model for
the later RFC.

**One table for every record kind.** SRA splits primary, secondary and
unaligned records into separate tables; GenomicAlignments' `readGAlignments`
drops unmapped reads. One table keeps RFC 0001 rule 21's one-row-per-record promise, and
a filter on `flags` reproduces any of the splits.

**A `strand` column, as a projection of `flags`.** An alignment has an
orientation, in bit 0x10 of `flags`, and strand is a property of the
placement, which is part of the type. Without the column an alignment table is
the one locus table in the series on which a join or a kernel keyed on
`chrom, start, end, strand` needs a flag decode first. The cost is one byte
per row, dictionary-encoded, and a value that could disagree with `flags`;
rule 8 forbids the disagreement. An earlier draft left it out to keep every
value in one place.

**Tags typed, not interpreted.** An earlier draft decoded `MM`/`ML` by
their registry meaning and asked whether `OQ` and the other per-base Phred
strings should be decoded like QUAL. The SAM tag namespace is what aligners
and callers emit, standardized only by a registry that grows (`MN` in 2024),
and a schema that interprets individual tags takes on that registry's upkeep.
Rule 16 stops at the SAM type: a tag's Arrow type follows from `i`, `Z`,
`B:C` and so on, and what the value means is for the producer or a later RFC.
The same line applies to CRAM (rule 22): what a decoder generates or
recomputes is a fact about the source, stated out of band, not a case the
schema adjudicates.

**Doing nothing.** The member projects keep their current schemas. Users who
combine FASTQ and uBAM, or who move between oxbow and polars-bio, keep writing
renaming and placeholder-fixing code, and `mapping_quality >= 30` keeps
meaning different things.

## Prior art

Checked against source code and specifications on 2026-11-17. The precedents
this RFC leans on:

- **oxbow** (member project). SAM names in lowercase plus `end`; `Int32`
  positions, 1-based by default; `Dictionary<Int32, Utf8>` for `rname` and
  `rnext` filled from `@SQ` in header order, so keys equal BAM refIDs; MAPQ
  255, POS 0 and `*` to null, except SEQ `*` to `""`; `tags` as a struct of
  declared tags with every integer widened to `Int64` (#107, #108) and `Z` as
  a universal fallback; discovery by scanning 1024 records. CRAM through a
  FASTA repository. This RFC takes its dictionary and its integer widening.
- **datafusion-bio-formats / polars-bio** (member project). Descriptive names
  that this RFC adopts; `UInt32` positions and flags (the flags marked
  `FIXME` in its own code); MAPQ 255 kept; `*` to `""` or `"*"`; one top-level
  column per requested tag, with types resolved from a sample of 100 records,
  caller hints, or a built-in SAMtags registry, and `Utf8` with a warning as a
  fallback; `c C s S i` to `Int32`, `I` to `UInt32`, with an error on
  overflow; `MM` as `Utf8` and `ML` as `List<UInt8>` in the registry; `@SQ`,
  `@RG`, `@PG` and `@HD` fields as JSON in `bio.bam.*` schema metadata; write
  support that rebuilds the header from that metadata. CRAM always adds
  computed `MD` and `NM`. This RFC takes its names, its registry as a
  declaration source, and the shape of its header metadata for the side
  channel of rule 19, and differs on placeholders,
  integer widths, nesting, and the computed CRAM tags.
- **Exon / biobear** (inactive since 2025). Descriptive names, `flag` as
  `Int32`, `quality_score` as decoded `List<Int64>` (the closest Arrow
  precedent for rule 6); tags as `List<Struct<tag, value: Utf8>>` or a struct
  typed from the first record of each file. No PNEXT or TLEN.
- **duckhts** (DuckDB, htslib). Uppercase SAM names; placeholders kept
  literally; 56 standard tags as typed columns with `BIGINT` for every integer
  width and NULL on a type mismatch; `AUXILIARY_TAGS` as `MAP(VARCHAR,
  VARCHAR)` of the value text without the type character; raw header text in
  Parquet metadata on export. Its map is the model for `tags_other`.
- **duckdb-miint.** `reference`/`position`/`stop_position`, eleven fixed
  Bowtie2 tag columns, decoded quality on request, `=` kept. Its docs note
  that decoding `reference` to a name hides BAM refIDs, which the dictionary
  in rule 7 avoids.
- **ADAM / bdg-formats** (inactive). 0-based half-open; descriptive names
  after bdg-formats #126; flags as eleven booleans, with the losses described
  above; tags as one tab-joined SAM string that users asked to have replaced
  (bdg-formats #161); header as sidecar Avro files.
- **GA4GH schemas** (retired 2018) and **Google Genomics API v1.** `CigarUnit`
  with an operation enum and length; `Attributes` as a map of typed unions.
  Google's import documented what it lost: tag types, `@CO`, `@SQ` order, and
  the placement of unmapped reads. Rules 16, 19, 7 and 3 avoid each of these.
- **pysam.** 0-based `reference_start`, exclusive `reference_end`,
  `cigartuples` with BAM codes, `query_qualities` as uint8 or None,
  `modified_bases` for MM/ML. The closest library-level match for this
  schema's values.
- **Rsamtools.** `rname` as a factor over `@SQ` names; NA for `pos` and `mapq`
  whenever 0x4 is set, even for a placed unmapped read, which rule 3 does not
  do; per-tag vectors typed by the first value, with an error on mismatch.
- **bionumpy.** CIGAR as two parallel ragged arrays of op and length.
- **NCBI SRA (VDB).** Stores structured columns and derives `SAM_FLAGS`,
  `CIGAR_*` and Phred+33 text as read-only views: the strongest precedent for
  SAM text as a projection, and a warning, since it dropped arbitrary tags.
- **The SAM specification** defines the placeholders in rule 2 (§1.4), the
  varying integer widths (§4.2.4), the `CG` convention (§4.2.2), and the
  recommendation that secondary records carry SEQ and QUAL `*` (§2).

## Migration

- **oxbow:**
  - rename `qname` → `name`, `flag` → `flags`, `rname` → `chrom`, `pos` →
    `start`, `mapq` → `mapping_quality`, `rnext` → `mate_chrom`, `pnext` →
    `mate_start`, `tlen` → `template_length`, `seq` → `sequence`, `qual` →
    `quality_scores`;
  - make 0-based half-open the default (`coords="01"`), keep `"11"` as the
    labeled alternative, and set `composeq:base` on `start`, `end` and
    `mate_start` (RFC 0001 Migration);
  - emit `Int64` positions instead of `Int32`;
  - emit null for SEQ `*` instead of `""`, and null `quality_scores` whenever
    `sequence` is null;
  - decode `quality_scores` to `List<UInt8>` (as RFC 0002 already requires for
    its FASTQ reader);
  - emit `cigar` as `List<Struct<op, len>>` and restore `CG`-tag CIGARs; offer
    the string as an extra column;
  - set `end = start` instead of `start + 1` for zero-span records in 0-based
    mode;
  - report an error instead of null for a tag that fails to parse or does not
    match its declaration; add `tags_other`; decode `H` to `Binary`;
  - attach schema metadata (`composeq:schema`, `composeq:contigs`), which it
    does not do today, and expose the header text, the parsed header records
    and the tag declaration through a side channel, as it already exposes
    `chrom_names` and `chrom_sizes`.

  These are breaking changes and need a matching version bump. The names and
  the dictionary for `chrom` are the two things it already does right.
- **datafusion-bio-formats / polars-bio:**
  - the column names already match;
  - `flags`: `UInt32` → `UInt16` (the `FIXME` in its code);
  - `mapping_quality`: `UInt32` → `UInt8`, with 255 → null;
  - `name`: `"*"` → null; `sequence` and `quality_scores`: `""` → null;
  - decode `quality_scores` to `List<UInt8>`;
  - `cigar`: `Utf8` → `List<Struct<op, len>>`, with `CG` restoration; the
    `binary_cigar` option becomes an extra column;
  - `chrom`: emit a dictionary over `@SQ` (recommended, not required);
  - tags: move the requested tags into a `tags` struct, widen integers to
    `Int64`, add `tags_other`, and report an error instead of a null or a `Utf8`
    fallback on a type mismatch; make the inferred declaration deterministic
    and visible;
  - CRAM: state out of band whether computed `MD`/`NM` were added (rule 22);
  - replace `bio.coordinate_system_zero_based` with `composeq:base`, and
    `bio.bam.*` with `composeq:contigs` for `@SQ` and a side channel for the
    rest of the header, or emit both during a transition (RFC 0001 unresolved
    question 2 may change the prefix). The writer that rebuilds a header from
    schema metadata needs to take `@HD`, `@RG` and `@PG` from the side channel
    instead.
- **duckhts** (not a member project; noted because it is the closest SQL
  producer, TBD whether it is in scope): conformance would mean null for the
  literal placeholders, `=` resolved, 0-based positions, the type character in
  its map values, and an error rather than NULL on a standard-tag type
  mismatch. Its typed standard-tag columns are a projection of `tags`.
- **Existing Parquet files** written by either member project keep their
  producer's conventions. Positions can be relabeled only by someone who
  knows which convention was used (RFC 0001 Migration). Quality strings
  convert by subtracting 33; CIGAR strings parse into the list form; `""`
  sequences cannot be told from `*` after the fact and need a re-read.

## Conformance

The conformance suite will provide SAM text inputs with their BAM and, where a
reference is available, CRAM equivalents, and the expected output table as
Arrow IPC. The three encodings of one input give the same table. The fixtures
test the mapping from parsed records to columns, not parsing. In addition to
the RFC 0001 checks for position columns, they cover:

- a placed unmapped read (0x4, RNAME and POS set, CIGAR `*`): `chrom` and
  `start` kept, `end == start`, `cigar` null, `mapping_quality` as stored;
- an unplaced unmapped read: `chrom`, `start`, `end`, `mate_chrom`,
  `mate_start` all null, `flags` and `template_length` present;
- SEQ `*` and QUAL `*` together (a secondary record), and SEQ present with
  QUAL `*` (BAM all `0xFF`): null, not `""`, in each case, and no empty-list
  confusion;
- MAPQ 255 → null; MAPQ 0 on an unmapped read kept;
- RNEXT `=` → `mate_chrom` equal to `chrom`; RNEXT `*` → null; RNEXT naming
  another reference;
- a zero-span alignment with a CIGAR of only soft clips and insertions
  (`end == start`), and a CIGAR with `N` and `D` (reference span counts them);
- a CIGAR with more than 65535 operations stored as `kSmN` plus `CG:B,I`:
  restored in `cigar`, `CG` absent from both tag columns; and a short CIGAR
  with an incidental `CG` tag kept as a tag;
- all nine CIGAR operations, with `op` dictionary indices equal to BAM codes;
- a tag (`NM`) stored as `c`, `C`, `s`, `S`, `i` and `I` across records of one
  file, read as one `Int64` column; an `I` value above 2³¹ and a negative `c`
  value in the same column;
- `B` arrays of each subtype (`c C s S i I f`) declared and undeclared, giving
  `List<Int64>`/`List<Float32>` and `"B:c,…"` text respectively;
- an `H` tag decoded to `Binary`, and as `"H:…"` in `tags_other`;
- an `A` tag and a one-character `Z` tag, distinct in `tags_other`;
- a tag declared with the wrong type (`NM` declared `Z`, `MD` declared `i`):
  the read fails; the same file with no declaration: both tags in `tags_other`;
- lowercase and `X`/`Y`/`Z` vendor tags (`zm:i`, `rq:f`, `XS:i`) undeclared in
  `tags_other` and declared by the caller in `tags`;
- `MM`/`ML` from the registry declaration, kept as `Utf8` and `List<Int64>`;
- secondary (0x100) and supplementary (0x800) records in the same table as the
  primary, in file order, with the supplementary hard-clipped (`H` ops at
  both ends, `sequence` shorter than the query);
- a reverse-strand record (0x10) with `sequence` as stored, not re-oriented,
  and `strand` `-`; a forward record with `strand` `+`; an unmapped record with
  `strand` null whatever 0x10 says;
- a record with no tags: `tags` children all null, `tags_other` an empty map;
- a uBAM file, concatenable with an RFC 0002 FASTQ table after projection; a
  header with no `@SQ`;
- header fixtures: `@SQ` → `composeq:contigs` in order, without `M5` or `UR`
  in the objects; `@RG`, `@PG` and `@CO` absent from the stream's metadata
  (the side channel of rule 19 is not an Arrow IPC fixture and is checked by
  the producer's own tests);
- error cases: QUAL length differs from SEQ; a QUAL character outside `!`–`~`;
  an `i` value that does not fit `Int64`; an unknown CIGAR operation; invalid
  UTF-8 in a `Z` tag.

## What would make this a mistake

- **The decoded CIGAR costs more than it saves.** If most consumers turn it
  back into a string, for example to write SAM or to feed tools that take the
  string, or if the nested layout measurably slows scans of tables where the
  CIGAR is read but not computed on, the string should have been canonical and
  the list a kernel output.
- **Declarations are too awkward**, so every producer scans by default, the
  scan result is ignored, and `tags` becomes file-dependent in practice while
  `tags_other` carries most of the data as text. RFC 0001 lists this risk; it
  bites hardest here, because SAM has no header for tags.
- **Partitioning tags across two columns** turns out to be the wrong choice:
  users who declare a few tags and later want the rest have to re-read the
  file, and would have preferred `tags_other` to be complete.
- **Null placeholders break round trips** in a way writers cannot recover: for
  example a writer cannot tell a null `mapping_quality` (was 255) from a MAPQ
  the pipeline dropped, and so emits 255 for both. That is the intended
  behavior, but if users rely on a difference, the rule was wrong.
- **`end == start` for placed unmapped reads** makes them invisible to
  interval kernels that select by overlap, and users have to special-case
  them anyway. Then htslib's `start + 1` would have been the better convention.
- **Resolving RNEXT `=`** loses something a writer needed, for instance a
  byte-exact SAM round trip for files that mix `=` and explicit names.

## Unresolved questions

1. **CIGAR as list versus string** (the key decision; see Rationale). If the
   list stands: is `op` a dictionary over characters, a bare `UInt8` code, or
   both as equivalent physical types? Is `len` `UInt32` or `Int64` like other
   integers?
2. **Numeric tolerance.** Is an integer value under an `f` declaration a match
   (oxbow accepts 8- and 16-bit integers there, because some writers emit
   `i:0` for a float tag)? Is a `B:f` value under an integer `B` declaration
   an error?
3. **Registry versioning.** The SAMtags registry changes (`MN` was added in
   2024). When a producer declares from the registry, how is the registry
   version recorded in the out-of-band declaration (rule 15)?

## Future possibilities

- **Decoded representations.** The RFC that RFC 0002 anticipated: flag
  booleans, the CIGAR string as a named projection, flattened top-level tag
  columns, base modifications from `MM`/`ML` (model: pysam `modified_bases`),
  and tensor-ready sequence encodings. Each is a view of this schema.
- **Pileup and per-base kernels.** Coverage, pileup and mismatch tables need
  the CIGAR, the sequence and, for `MD`, the reference. They belong to the
  Execution workstream and are the main consumers of the decoded `cigar`.
- **Relaxed decoding.** The opt-in mode from RFC 0001 and RFC 0002's Future
  possibilities, in which a tag that fails its declaration becomes null with
  the output marked as relaxed. It is the escape hatch for rule 15's error.
- **Writing.** The inverse mapping: how a table in this schema becomes SAM,
  BAM or CRAM, including when `name` is null, how `=` is reintroduced, how
  integer widths are chosen on output (from the out-of-band declaration, or
  the narrowest that fits), and how a header is rebuilt from
  `composeq:contigs` and the out-of-band header records. datafusion-bio-formats'
  serializer and duckdb-miint's `COPY … (FORMAT BAM)` are the precedents.
- **Reference identity.** Computing the `digest` of `composeq:contigs` from
  the `@SQ` `M5` attributes, so that two files aligned to the same reference
  get the same digest without the reference at hand; which digest it is waits
  on RFC 0001 unresolved question 3.
- **Other alignment formats.** PAF and GAF (graph alignments) share most of
  this schema's fields but have no tags registry and no quality. Whether they
  map onto this schema or get their own is for a later RFC.
