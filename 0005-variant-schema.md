---
rfc: 5
authors: [Nezar Abdennur]
status: Draft
type: Schema
created: 2026-11-18
discussion:
supersedes:
---

# RFC 0005: Arrow schema for variant calls (VCF/BCF)

## Summary

Define one Arrow schema, **Variant 0.1**, for a variant call record, which
consists of three parts:

- a **locus** (`chrom`, `start`, `end`, from RFC 0001)
- the **alleles** at that locus (`ref` and the list `alt`)
- **observations** of those alleles in samples (genotypes, with per-allele
  phase)

Attributes attach at three levels:

- the record as a whole (`id`, `qual`, `filter`, and INFO fields in `info`)
- each allele (INFO fields with `Number=A` or `R`, as lists parallel to `alt`)
- each observation (FORMAT fields, in `genotypes` or `samples`)

A record with no alternative allele is a reference-only site. A gVCF block is a
reference-only site that covers a span of the reference. A record with no
observations is a sites-only record.

VCF and BCF records map onto this type, one row per record, with multi-allelic
records kept whole. Declared INFO fields are typed children of one `info`
struct. Observations have two interconvertible forms:

- field-major (`genotypes`, one list per FORMAT key with one element per sample)
- sample-major (`samples`, one struct per sample)

GT is decoded into allele indices with per-allele phase, which represents every
VCF 4.4+ genotype, including mixed phase. The header is exposed out of band.

## Motivation

In a variant call, a caller reports which alleles are present at a position on
the reference, and which of them is carried by each member of a collection of 
samples.

Each variant call record identifies a locus, the reference allele and the
alternative alleles. For each sample, it lists the alleles observed in that
sample, together with their phase. Attributes can be attached at three levels:
to the record as a whole, to each allele associated with a record, and to the
observation of each sample's genotype.

VCF and its binary form, BCF, define this model, and nearly all variant calls
are distributed in them. The schema therefore uses their vocabulary. However,
readers of VCF do not agree on how to represent the model as a table. Some
readers emit no end position, so a region query cannot find a deletion that
starts before the query window. Some put sample names in the schema, so tables
from two cohorts have different schemas. Some store a single phase flag per
genotype, which cannot represent a genotype such as `0/1|2`.

This RFC defines the variant call as an Arrow record type and then specifies how
VCF and BCF records map onto it. Details of the text and binary encodings are
confined to the mapping rules.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174. This RFC follows CompoSeq RFC 0001; rule numbers cited as
"RFC 0001 rule N" refer to it.

### Scope

This RFC specifies the variant call type: a locus, the alleles at it, the
observations of those alleles in samples, and attributes of each. It then
specifies how VCF (4.2 through 4.5) and BCF 2.2 map onto it, one row per record.
Any source of variant calls (a PLINK or BGEN matrix, a caller's own output, a
VRS allele table, a sites list) MAY produce the type directly, keeping the
meaning of each column; the genotype-matrix formats are not mapped here.

Out of scope, and left to later RFCs (see Future possibilities): records split
per ALT, the long (record × sample) table, variant normalization and identifiers
such as VRS digests.

### The variant call type

A variant call record has three parts, and attributes of each:

| Part             | Columns                                                                                                                                                     | What it is                                                                                     |
| ---------------- | ----------------------------------------------------------------------------------------------------------------------------------------------------------- | ---------------------------------------------------------------------------------------------- |
| **Locus**        | `chrom`, `start`, `end`                                                                                                                                     | where, on the reference (RFC 0001 rules 1, 3–4)                                                |
| **Alleles**      | `ref`, `alt`                                                                                                                                                | what may be there: the reference allele and the alternatives, which allele index *i* refers to |
| **Observations** | `genotypes` or `samples`                                                                                                                                    | which alleles each sample was observed to carry, with phase                                    |
| **Attributes**   | record: `id`, `qual`, `filter`, `info`; allele: list children of `info` parallel to `alt`; observation: the children of `genotypes`/`samples` other than GT | properties of a record, of one allele, or of one sample's observation                          |

| Column       | Logical type                                                                           | Nullable | Part                                               |
| ------------ | -------------------------------------------------------------------------------------- | -------- | -------------------------------------------------- |
| `chrom`      | string (RFC 0001 rule 7)                                                               | no       | locus                                              |
| `start`      | integer, signed (rule 5)                                                               | no       | locus                                              |
| `end`        | integer, signed (rule 5)                                                               | no       | locus; exclusive end                               |
| `ref`        | string                                                                                 | no       | alleles                                            |
| `alt`        | list<string>                                                                           | no       | alleles; empty for a reference-only site           |
| `id`         | list<string>                                                                           | no       | record attribute; empty when none                  |
| `qual`       | float32                                                                                | yes      | record attribute                                   |
| `filter`     | list<string>                                                                           | yes      | record attribute; rule 8                           |
| `info`       | struct<declared keys>                                                                  | no       | record and allele attributes; rules 9–15           |
| `info_other` | map\<string, string>                                                                   | no       | record attributes not declared; rule 15            |
| `genotypes`  | struct\<sample_id: list<string>, {KEY}: list<T>[, other: list\<map\<string, string>>]> | yes      | observations, field-major; rules 17, 21            |
| `samples`    | list\<struct\<sample_id: string, {KEY}: T[, other: map\<string, string>]>>             | yes      | observations, sample-major; rules 18, 21; optional |

1. **Names, order and required columns.** Producers MUST emit columns under
   these names, in this order when all are present. A producer MUST emit
   `chrom`, `start`, `end`, `ref`, `alt`, `id`, `qual`, `filter` and `info` for
   every input, and `genotypes` for every input that has samples (rule 17),
   unless the caller requests a projection. `info_other` (rule 15) and `samples`
   (rule 18) are optional. Projections and extra columns follow RFC 0001 rule
   15; an extra column MUST NOT reuse these names.

2. **Physical types.** The logical type string follows RFC 0001 rule 7; list<T>
   may be `List` or `LargeList`; map\<string, string> is Arrow `Map` with `Utf8`
   keys and values, or an equivalent `List<Struct<key, value>>`. Consumers MUST
   accept each equivalent physical type.

3. **`chrom`.** The contig name. A producer MAY emit it as a `Dictionary`, in an
   order the caller chooses (RFC 0001 rule 7). A name not in the dictionary's
   seed is appended, not an error.

4. **Alleles.** `ref` is the reference allele at the locus, as written;
   producers MUST NOT change case. `alt` is the list of alternative alleles in
   order, so that allele index *i* ≥ 1 in an observation and in an allele
   attribute refers to `alt[i − 1]`, and index 0 to `ref`. Elements MUST NOT be
   null. A record with no alternative allele is a **reference-only site**: `alt`
   is the empty list, the allele set is `{ref}`, and any observation can only
   carry index 0. It is a well-formed record of the type, not a record with a
   missing field (rule 7), and a consumer that wants variants filters on a
   non-empty `alt`. Symbolic alleles (`<DEL>`, `<*>`), the overlapping-deletion
   marker `*` and breakend strings are alleles like any other and are kept
   verbatim.

5. **Extent.** `start` and `end` bound the reference span the record covers,
   0-based half-open (RFC 0001 rule 3), so that `[start, end)` is what a region
   query overlaps against. `start` is the position of the first base of `ref`.
   `end` is the furthest reference position that `ref` or any allele of the
   record reaches, so a deletion or gVCF block that begins before a window and
   reaches into it is in the window. Rule A1 gives the computation for VCF.
   `end` is a property of the record, and MUST NOT change with the sample
   projection. What a region query returns is for a query RFC to define; this
   rule fixes only the extent it operates on.

   `start` can be −1, for a variant before the first base of a contig (VCF's POS
   0, a telomere). A producer MUST represent it: this RFC narrows RFC 0001 rule
   6 to the signed physical types, `Int32` and `Int64`, because `UInt32` cannot
   hold −1. A producer that emits 1-based closed output (RFC 0001 rule 4) emits
   `start + 1` and the same `end`.

6. **Record attributes `id` and `qual`.** `id` holds the record's identifiers as
   a list; no identifier is the empty list (rule 7), and elements MUST NOT be
   null. `qual` is the call quality, `Float32` (RFC 0001 rule 9), or null when
   absent. NaN and infinities are values.

7. **Empty sets and absent values.** A field whose value is a set (`id`, `alt`)
   holds the empty list when the set is empty. That is a value, not a missing
   field. A field whose value is a scalar (`qual`) is null when absent (RFC 0001
   rule 10). `filter` has both states (rule 8), so it is the one field with both
   an empty list and a null.

8. **`filter`.** Three states: the empty list means the record passed every
   filter; null means filters were not applied; otherwise the list holds the
   names of the failed filters. Elements MUST NOT be null.

### Record and allele attributes (INFO)

An INFO field declared with `Number=A` or `R` is an attribute of each allele,
stored as a list parallel to `alt` (or to `[ref] + alt`); every other INFO field
is an attribute of the record. The type does not separate them structurally; the
`Number` declaration says which a field is, and a consumer splitting a record
per allele has to re-slice the allele attributes.

9. **Container.** Typed INFO fields are children of one `info` struct, one
    child per declared key (RFC 0001 rule 13). The declared set defaults to the
    keys the `##INFO` lines declare, in header order; a producer MAY restrict it
    to a subset the caller names. The struct itself is non-nullable; a record
    without INFO has every child null or, for Flags, `false`.

10. **Type mapping.** By declared Type:

    | VCF Type          | Arrow type |
    | ----------------- | ---------- |
    | Integer           | `Int32`    |
    | Float             | `Float32`  |
    | String, Character | `Utf8`     |
    | Flag              | `Boolean`  |

    Integer MUST NOT be widened or narrowed. Float keeps 32-bit precision (RFC
    0001 rule 9).

11. **Cardinality.** By declared Number:

    - `0` (Flag only) and `1` → scalar of the type above;
    - a fixed `n` > 1, `A`, `R`, `G` or `.` → `List<T>` with nullable elements.
      Producers MUST NOT use `FixedSizeList`, because the whole field may be
      missing and the number of elements present may be shorter than declared.
    - A VCF 4.5 Number of `LA`, `LR`, `LG`, `P` or `M` (FORMAT only) → `List<T>`
      with nullable elements, as above.

12. **Missing values** (RFC 0001 rule 10).

    - A field absent from the record, or present with a missing value, is null.
      The two are not distinguished.
    - A missing element inside a list is a null element. A list whose elements
      are all missing MUST be emitted as null, the same as a missing field. The
      length of an all-missing list tells a consumer nothing, and one
      representation of "no value" keeps validity the test for it (RFC 0001 rule
      10). A list with some elements present keeps its null elements.
    - A value that does not parse as the declared type MUST be reported as an
      error (RFC 0001 rule 11).
    - A list is kept as written, even when its length differs from what a
      fixed `n`, `A`, `R` or `G` implies; a producer MUST NOT check it. A
      consumer that needs the lengths to match checks them itself.

13. **Flags.** A Flag child is non-nullable `Boolean`: `true` when the key is
    present, `false` when absent.

14. **Field definitions.** An `info` child carries no Arrow field metadata for
    its declared Number, Type or Description. The Arrow type of the child is
    what a consumer needs to read it (RFC 0001 rule 16); the declaration itself
    is a fact about the source and is exposed out of band (rule 24).

15. **Catch-all.** A producer MAY offer `info_other`, a `Map<Utf8, Utf8>`
    holding every INFO key not in the declared set, in record order, with the
    raw text after `=` as the value (RFC 0001 rule 13). A key with no `=` (an
    undeclared Flag) has a null value. The column is never null: a record with
    no undeclared key has an empty map. A key neither declared nor gathered here
    is not in the stream.

### Observations (FORMAT and genotypes)

16. **Type mapping.** FORMAT fields use the mapping in rules 10–12 with one
    exception: GT is always the struct in rule 19, whatever its declared Type.
    There is no Flag in FORMAT. A FORMAT key whose value is absent or missing
    for a sample is null for that sample.

17. **Field-major form (required).** A producer that emits per-sample data MUST
    be able to emit `genotypes`, a struct whose first child is `sample_id` (rule
    21\) followed by one child per FORMAT key declared in the header, in header
    order, each of type `List<T>` where `T` is the key's type under rule 16.
    Every list in a row, `sample_id` included, has exactly one element per
    sample, in the order of the header `#CHROM` line, restricted to the samples
    the caller selected. An element is null when the field is missing for that
    sample. The `genotypes` column is null only when the file has no samples (a
    sites-only VCF); a producer MAY omit the column in that case. The FORMAT
    children MAY be restricted to a subset of keys the caller names; `sample_id`
    is always present. A producer MAY offer a last child `other`, a
    `List<Map<Utf8, Utf8>>` with one map per sample holding that sample's FORMAT
    keys not in the declared set, in record order, with the raw token text as
    the value (RFC 0001 rule 13); a sample with none has an empty map, and the
    list, like every other, has one element per sample. A header that declares a
    FORMAT key named `sample_id` or `other` is an error: both are children of
    the struct that are not keys.

18. **Sample-major form (optional).** A producer MAY also, or instead on
    request, emit `samples`, a `List<Struct<sample_id: Utf8, {KEY}: T>>` with
    one struct per sample in the same order and with the same children as rule
    17, `sample_id` first (rule 21) and, when offered, `other` as a
    `Map<Utf8, Utf8>` of that sample's undeclared keys. The two forms hold the
    same information and MUST be convertible into each other without loss. A
    producer MUST NOT emit both by default; if both are requested, both are
    emitted.

19. **GT.** The genotype is decoded (RFC 0001, Scope) into
    `Struct<allele: List<Int32>, phased: List<Boolean>>`:

    - `allele[i]` is the 0-based allele index of the *i*-th allele (0 = `ref`,
      *k* = `alt[k − 1]`). A missing allele is a null element.
    - `phased[i]` is the phase of allele *i*: `true` when it is phased with the
      allele before it, `false` when it is not. For *i* = 0 it is the phase of
      the genotype as a whole. This is the per-allele phase bit that BCF stores;
      rule A1 gives how VCF text writes it.
    - Both lists have the same length, which is the ploidy. Ploidy MAY differ
      between samples and between records.
    - The whole struct is null when the genotype is missing for the sample. A
      genotype that does not parse is an error; alleles MUST NOT be dropped.
    - An allele index is kept as written, even past `len(alt)`; a producer MUST
      NOT check it against `alt`. A consumer that needs valid indices checks
      them itself. An index that does not fit `Int32` is an error (RFC 0001 rule
      11).

20. **Other genotype fields.** PS, LAA, LAD, LPL, LEN and every other FORMAT key
    are ordinary fields under rule 16. This RFC defines no dosage, phase-set or
    local-allele structure; LAA is a `List<Int32>` of 1-based ALT indices as
    written.

21. **Sample identity.** Sample names are data, not metadata (RFC 0001 rule 16).
    Both forms MUST carry them in a `sample_id` child, which is the first child
    of the struct and is not a FORMAT key: in `genotypes` it is a `List<Utf8>`
    with one name per element, parallel to every other key's list; in `samples`
    it is a `Utf8` field of each per-sample struct (Glow's `sampleId`). The
    names are those of the header `#CHROM` line, verbatim, in list order,
    restricted to the samples the caller selected, and MUST NOT be null. A
    producer SHOULD dictionary-encode `sample_id` (RFC 0001 rule 7). Because the
    names and their order are the same on every row, a consumer resolves a name
    to a position once (from any row) and then addresses the sample by index; it
    does not search each row. This RFC defines no `composeq:` key for sample
    names; the full sample list of the file, selected or not, is available out
    of band (rule 24).

22. **Struct-by-sample projection (optional).** A producer MAY offer oxbow's
    `genotype_by` layouts, in which samples are struct fields named by sample
    (`Struct<{sample}: Struct<{KEY}: T>>` or
    `Struct<{KEY}: Struct<{sample}: T>>`), as a projection of rule 17. It is a
    derived form: its schema depends on the sample set, and it is not the
    canonical output. A sample name that is not a valid field name in the
    consumer's engine is the consumer's problem, not this RFC's.

### Header

The stream carries only `composeq:schema` and, on 1-based output,
`composeq:base` (rule 25). Everything else in the
header is a fact about the source and is exposed out of band (RFC 0001 rule 16).
This RFC defines no `composeq:` key of its own.

23. **Contigs.** `##contig` lines, with their `length`, `md5`, `assembly` and
    other attributes, are part of the header exposed by rule 24. Their names and
    lengths are the contig lengths of RFC 0001 rule 17. No metadata key carries
    them.

24. **Header out of band.** A producer SHOULD expose, through a side channel
    next to the stream (RFC 0001 rule 16) and not in Arrow metadata:

    - the header lines verbatim, in order, for byte-faithful write-back (for
      BCF, the header text stored in the file);
    - the parsed definitions: `fileformat`; `info`, `format`, `filter` and `alt`
      as arrays of `{id, number, type, description, …}` in header order, keeping
      any other attributes; the sample names from `#CHROM` in file order (all of
      them, not only the selected ones); and the remaining `##key=value` lines
      as `{key, value}` pairs in order.

    How the side channel is exposed (a method, a second stream, a file) is
    outside this RFC. A consumer MUST NOT need it to read any column.

25. **Schema identity and labels.** Producers SHOULD set `composeq:schema` to
    `variant/0.1` (RFC 0001 rule 16). On 1-based output, `start` carries
    `composeq:base`, as RFC 0001 rule 4 requires.

### Mapping from VCF text and BCF

A1. **VCF text.** Fields are split as the VCF specification defines (`;` for ID,
FILTER and INFO; `,` for ALT and list values; `:` for FORMAT). Percent encoding
in INFO and FORMAT string values (`%3A` etc.) is undone (RFC 0001, Scope).
Invalid UTF-8 is an error.

- **Contig order.** A producer that emits `chrom` as a dictionary (rule 3) can
  offer the order of the `##contig` lines.
- **Missing values.** `.` in ID or ALT is the empty list, and `.` in QUAL is
  null (rule 7). FILTER `PASS` MUST be emitted as the empty list and `.` as
  null; producers MUST NOT emit `["PASS"]` (rule 8). A whole-field `.` in INFO
  or FORMAT is a missing value, and a `.` element a missing element (rule 12):
  `.,.,.` is null and `1,.` is `[1, null]`. A FORMAT field left out at the end
  of a sample's fields is missing for that sample.
- **Flags.** A Flag written with a value (`KEY=1`) is an error.
- **Extent.** `start` is POS − 1, and `end` is the largest of:

  - `start + len(REF)`;
  - INFO `END`, when present (VCF ≤ 4.4; deprecated in 4.5 but still written),
    read as a 1-based inclusive end, which equals the exclusive 0-based end;
  - for a symbolic ALT of type `<DEL>`, `<DUP>`, `<INV>`, `<CNV>` or their
    subtypes, `start + len(REF) + |SVLEN|` for that allele, which is POS +
    |SVLEN|: POS is the base before the variant, and SVLEN counts the variant's
    bases, not that padding base. The absolute value covers files older than
    4.4, which wrote a deletion's SVLEN negative. An `<INS>` contributes nothing
    beyond `len(REF)`: its SVLEN counts inserted bases, which occupy no
    reference;
  - for a `<*>` or `<NON_REF>` allele, `start + max(LEN)` over the FORMAT `LEN`
    values of **all** samples in the record, whether or not the caller selected
    them (rule 5).

  These clauses apply whatever version the file declares. They are VCF 4.5's
  definition of `END` (now a computed field) and of BCF `rlen`: the maximum of
  the REF end, the SVLEN end and the `LEN` end, with `END` standing in for a
  missing SVLEN or `LEN` as the specification itself prescribes for older files.
  Breakend records (`ALT` containing `[` or `]`) use `start + len(REF)`. POS 0
  gives `start = −1` and `end = start + len(REF)`. Tabix and CSI indexes are
  built on POS, and may place a record by `END` and REF alone, so an indexed
  reader has to test the extent after seeking, and a region query through the
  index can miss a SVLEN-only deletion whose padding base lies outside the
  region; a producer can only report that.
- **GT.** Allele indices are separated by `|` (phased) or `/` (unphased), and
  `phased[i]` is the separator before allele *i*. For *i* = 0 it is the leading
  separator when the genotype has one (VCF 4.4+); otherwise it is inferred as
  VCF 4.4 specifies: `false` if any separator in the genotype is `/`, else
  `true`. So `0/1` → `[false, false]`, `0|1` → `[true, true]`, `0/1|2` →
  `[false, false, true]`, haploid `1` → `[true]`, `|0/1` → `[true, false]`. A
  `.` allele is a null element, and a GT of `.` is a null struct (rule 19).

A2. **BCF.** `start` is the stored 0-based `pos`. `rlen` is used as `len(REF)`
for `end`. A typed-vector MISSING value is a null element, and an END_OF_VECTOR
sentinel ends the list, so the emitted list is shorter (rule 12). The other
reserved integer values (−2³¹ + 2 … −2³¹ + 7) MUST be reported as errors (RFC
0001 rule 11). The GT vector decodes per allele as `(v >> 1) − 1` with phase bit
`v & 1`; END_OF_VECTOR padding beyond a sample's ploidy is removed.
Dictionary-encoded strings resolve through the header dictionary. CHROM is
stored as an index into the header's contig dictionary, so a producer that
emits `chrom` as a dictionary in that order (rule 3) can use the stored index
directly.

BCF stores typed values, not text, so the catch-alls (rules 15 and 17) hold
each value's VCF text as rendered by the producer. A BCF and the VCF text it
was converted from MUST produce equal tables up to the physical-type
equivalences in rule 2, except in the catch-alls, since the same value can be
written as text in more than one way (`1.5`, `1.50`).

A3. **gVCF.** Reference blocks (`ALT` of `<*>` or `<NON_REF>` with INFO `END` or
FORMAT `LEN`) are records like any other and pass through with their `end`
computed by rules 5 and A1. Producers MUST NOT merge, expand or drop them (RFC
0001, Scope).

### Input the specifications leave undefined

The VCF specification writes a missing value as `.` and has no form for an
empty one, but real files contain them. One case, with a recommendation rather
than a rule:

- An empty INFO or FORMAT value (`KEY=`, an empty sample field) or an empty
  list element (`1,,2`), which annotation tools write when a source field is
  blank. Recommend: read it as missing, like `.` (rule 12), as htslib does. VCF
  and BCF cannot carry an empty value distinct from a missing one, so this
  reading also keeps a VCF and the BCF converted from it equal (rule A2).

## Rationale and alternatives

**`end` computed in the schema.** Every surveyed project except oxbow
precomputes an end, and region overlap on variants needs it. The VCF 4.5
definition depends on INFO, ALT and FORMAT together, which stretches RFC 0001,
Scope's "needs only that field" boundary. It is included anyway because `end` is
a locus column under RFC 0001 rule 1, and a locus column that is sometimes
absent is worse than one whose definition is intricate. The exact computation in
rule A1 is new; the conformance fixtures are meant to pin it down. Readers
differ from it today: noodles' `variant_end` ignores SVLEN before VCF 4.5, and
from 4.5 takes SVLEN as a length from POS, one base short for a deletion, and
counts an `<INS>`. noodles also returns no position for POS 0, so a producer
built on it (oxbow today) emits null there and such records never match a region
query; both are errors under rules 5 and A1.

**`alt` as a list, not a joined string.** datafusion-bio-formats' `|`-joined
string exists for a downstream VEP engine. Every other Arrow reader and the PGEN
reader in the same crate use a list, and allele indices in GT and in Number=A/R
fields index into it. A joined string is one `array_join` away.

**`.` as the empty set in `id` and `alt`, absence in `qual` and `filter`.** RFC
0001 rule 10 maps a format-defined placeholder to null, but it says what null
means: absent. In ID and ALT, `.` does not mean the identifiers or alleles are
unknown; it means there are none. A record with `ALT=.` is a reference-only
site, a well-formed variant call record whose allele set is `{ref}`: the
degenerate case of the type, not a record with a missing field. The empty list
says that, and makes `len(alt)` the allele count on every row and Number=A
fields (length 0) consistent with it. QUAL `.` is a number not computed, and
FILTER `.` is filters not applied, both absence, so both are null, with `PASS`
as the empty set of failures. oxbow does exactly this for all four fields today;
Glow uses null for ALT, and an earlier draft of this RFC had null for ID.

**Separate `ref` and `alt`, not Hail's single `alleles` list.** Hail's
`[REF, ALT…]` makes GT indices line up with list positions. But every VCF reader
in the member projects, and the formats they write back to, keep REF separate,
and a REF-first list is a trivial projection.

**`filter`: `PASS` as an empty list.** The three VCF states need three
encodings. oxbow and Hail use empty-list/null/list; Glow and duckhts use
`["PASS"]`. The empty list makes "passed" equal to "no failures", which is what
it means, and lets `len(filter) == 0` test for PASS without a string compare.
The Glow form keeps the literal text and survives `array_join` round trips, but
it makes one state a string to compare. GA4GH/ADAM's three booleans were not
adopted because the failed names are needed anyway.

**INFO in a struct.** RFC 0001 rule 13 recommends it. Top-level `INFO_*` columns
(datafusion-bio-formats, Glow, duckhts) are easier in SQL but collide with
FORMAT keys (datafusion-bio-formats prefixes `fmt_` on collision) and make the
top level depend on the file. Engines can unnest.

**No `FixedSizeList`.** oxbow uses it for fixed `n` > 1. The whole field may be
`.`, a BCF vector may end early, and the spec's "`.` and `.,.,.` are equivalent"
rule means the count is not reliable. A nullable `List` costs an offsets buffer.

**All-missing lists are null (rule 12).** The cost falls on the producer: it has
to see the whole list before it appends it, because a builder cannot take
elements back. A parsed value gives it that for free; a tokenizer keeps one list
in a buffer. What it buys is one test for "no value" on the consumer's side,
instead of a validity check followed by a scan of the elements.

**Absent Flag is `false`, not null.** A Flag has exactly two states in VCF, so
null would be a third state that cannot occur. Glow, Hail and
datafusion-bio-formats agree; oxbow and Exon emit null. Non-nullable `false`
also lets the column feed boolean filters without `coalesce`.

**Catch-all as `Map<Utf8, Utf8>` of raw text.** The alternatives were a
`List<Struct<key, value>>` (equivalent, and what consumers without `Map` support
see) and a typed union, which depends on inferring types without a declaration.
Raw text is lossless and the key is recoverable; the cost is that undeclared
values stay strings, which RFC 0001 rule 13 accepts. Only datafusion-bio-
formats' `preserve_record_layout` keeps raw INFO today, and it keeps all of it.

**Field-major required, sample-major optional.** Both are canonical and
interconvertible (a decision recorded in this Rationale). Field-major is
required because:

- it is BCF's on-disk layout and VCF Zarr's array layout, so BCF producers emit
  it without a transpose;
- a key's child buffer already is the `[records × samples]` matrix, which the
  tensor roadmap needs;
- datafusion-bio-formats already emits it for multi-sample files.

Sample-major (Glow, Exon, BigQuery, duckhts `read_geno`) is easier to read one
sample at a time and is the natural input to the long table; it stays as an
option. That most prior art is sample-major says which form people reach for
first, which a producer's option serves, not which form the schema must
guarantee. Wide per-sample columns (oxbow's default, vcf2parquet, duckhts) put
sample names in the schema, which breaks schema equality across files and, at
biobank scale, produces millions of Parquet column chunks. They remain as a
projection (rule 22) because projecting one sample out of storage is where they
win, and by a wide margin. Measured on 2026-11-18 with 100,000 records × 1,000
samples (two `Int32` FORMAT keys, about 164 MB of Parquet in either layout;
Polars 2.1.0, DuckDB 2.0.0), extracting one sample's `DP` by known position:

|                      | samples as struct fields (rule 22) | sample-major list (rule 18) |
| -------------------- | ---------------------------------- | --------------------------- |
| Polars, in memory    | 0.5 ms                             | 1.1 ms                      |
| Polars, from Parquet | 2.1 s                              | 3.7 s                       |
| DuckDB, from Parquet | 17 ms                              | 893 ms                      |

In memory the two are the same: a gather over a child buffer against a pointer
to a child array. From storage the difference is projection pushdown. A sample
that is a struct field is a leaf column in Parquet, so an engine that prunes
leaves (DuckDB) reads one thousandth of the file; a sample that is a list
element shares its leaf column with every other sample, so there is nothing to
skip. Polars did not prune the nested projection in either layout. The opposite
case, the mean `DP` over all samples, took 0.95–1.3 s in the list layout and 1.7
s in the struct layout as a 1,000-term SQL expression that exceeded DuckDB's
default expression-depth limit; at 100,000 samples it would not be writable. The
two layouts have the same in-memory cost and opposite I/O profiles, which is the
case for keeping both: the list form for interchange and cohort-wide work, the
struct-by-sample projection for storage read one sample at a time.

**Sample names inline, not in metadata.** The list form's schema is the same for
every file, so sample identity must live in the data or in metadata.
datafusion-bio-formats uses field metadata; Glow puts `sampleId` inline. An
earlier draft of this RFC used a `composeq:samples` metadata key with an
optional inline child, and left the choice open. RFC 0001 rule 16 settles it: a
genotype with no name is misread, and Arrow metadata is dropped by Polars and
DuckDB on import and by DataFusion on Parquet read, so the names go in the data.
The cost is a string per sample per record, and in the field-major form a
`sample_id` list that is identical on every row. Dictionary encoding is the
physical remedy (rule 21): the per-row cost becomes one index per sample, and
the names themselves are stored once per batch. The alternative, a separate
sample table (duckhts `read_bcf_samples`), is what the side channel in rule 24
provides for the full cohort, but a stream has to carry its own names.

**Header out of band, not in metadata.** datafusion-bio-formats carries the
header, the INFO/FORMAT definitions and the sample names in `bio.vcf.*` metadata
keys, which lets its output be written back to VCF. RFC 0001 rule 16 moves those
facts to a side channel: no column needs them to be read, the typed `info` and
`genotypes` children already encode Number and Type, and metadata that is
dropped on import cannot be relied on for write-back anyway. The stream keeps
only `composeq:schema`.

**GT as allele list plus per-allele phase.** The candidates were a string
(datafusion-bio-formats, Exon, duckhts, vcf2parquet), Hail's packed `int32`,
Glow and VCF Zarr's `List<Int>` plus one `phased` boolean, −1 sentinels, and
oxbow's struct. The string needs a parser for every computation. Hail's packed
int cannot hold ploidy > 2 or a partially missing call. One boolean per call
cannot represent `0/1|2`, which VCF 4.4 allows and BCF stores per allele.
Sentinels are unnecessary with a validity bitmap (RFC 0001 rule 10). The struct
is lossless, is what noodles and htslib hand back, and is what oxbow and duckhts
`read_geno` already emit. `phased[0]` carries the leading indicator so that a
4.4 file round-trips; the inference for files that omit it follows the
specification text.

**Allele indices and list lengths kept as written.** An index past `len(alt)`
is malformed, but noodles and BCF's encoding accept it, and checking it would
make a strict producer reject files every other reader opens. Like a GFF3
`Parent` that may not exist (RFC 0007), it is a relationship between fields
that the schema records rather than validates. A list whose length differs
from its `Number` is the same kind of relationship: noodles and, as far as
the survey went, htslib read it as written, and checking `G` would need each
sample's ploidy while INFO is parsed. A tool that drops alleles without
re-slicing its `A` fields would otherwise make the whole file unreadable.

**`Int32` allele indices.** BCF allows up to 2³¹ − 2 alleles. `Int8` (VCF Zarr,
scikit-allel) saves memory but caps alleles at 127, which large multi-allelic
indels at population scale exceed; it can be a derived narrow form.

**Doing nothing.** Each member project keeps its layout, and the disagreements
listed in the Motivation stay. A query that counts heterozygous calls would be
written three ways.

## Prior art

Checked against source code and specifications on 2026-11-17. The projects and
what this RFC takes from each:

- **oxbow.** The source of the GT struct, the `filter` encoding, `alt` as a list
  and the `info` struct. It differs in having no `end`, 1-based `pos` by
  default, wide per-sample columns, `FixedSizeList` for fixed `n`, null for an
  absent Flag, silent nulls on parse failure, dropped undeclared keys and no
  header metadata.
- **datafusion-bio-formats / polars-bio.** The source of the field-major
  `genotypes: Struct<key: List<T>>` layout, of `false` for absent Flags, of "no
  `FixedSizeList`", and of the shape of the parsed header in rule 24 (its
  `bio.vcf.*` keys carry per-field Number/Type/Description, sample names on the
  `genotypes` field and raw header lines, in Arrow metadata rather than out of
  band). It differs in the joined-string `alt`, `id` and `filter`, `Float64`
  QUAL, 1-based default, top-level INFO columns, GT as text and the
  single-sample special case.
- **Exon / biobear** (inactive). Sample-major `formats: List<Struct>` with no
  sample names, raw INFO text by default. Prior art for the optional `samples`
  form and a warning about dropping sample identity.
- **duckhts.** The clearest missing-value contract surveyed (absent → NULL, `.`
  element → NULL element, END_OF_VECTOR → shorter list), adopted in rules 12 and
  A2. `read_geno`'s `alleles` + `phase_before` is the same GT encoding as rule
  19 under another name, and its separate `read_bcf_samples` table is the
  normalized alternative to rule 21.
- **vcf2parquet.** One row per ALT, with A/R/G re-slicing and GT re-coding to
  biallelic. Evidence that splitting belongs in a derived RFC with a defined
  re-slicing rule.
- **Glow.** `start`/`end` 0-based half-open, `alternateAlleles` as an array,
  `genotypes: array<struct>` with inline `sampleId`, `false` for absent Flags,
  `split_multiallelics` with provenance. Differs in `["PASS"]`, `Float64`,
  renamed FORMAT keys (`DP` → `depth`) and one phase flag per call. The "all-`.`
  list becomes an empty array" hack is not adopted.
- **Hail.** `filters` as a set with empty for PASS, `info` struct, Flags as
  required booleans. Its packed `call` (ploidy ≤ 2, `0/.` wholly missing) shows
  what a compact GT loses. VDS's reference blocks are the model for passing gVCF
  blocks through.
- **ADAM / bdg-formats** (inactive). Split and long by construction; typed
  reserved INFO keys plus a string map. The string map is the precedent for rule
  15; the renaming is not followed.
- **BigQuery Variant Transforms.** Nests Number=A values inside a per-ALT
  record. The only structural binding of A-fields to alleles; incompatible with
  a single `info` struct and left to the split-per-ALT RFC. Its −2³¹ sentinel
  bug is a reminder why sentinels are avoided.
- **TileDB-VCF, VCF Zarr, scikit-allel, SeqArray.** Tensor and array layouts,
  all field-major, which rule 17's layout hands off to. VCF Zarr's
  `call_genotype` (−1 missing, −2 fill) and `call_genotype_phased` (one per
  call) are the closest array analog; this RFC uses nulls and per-allele phase
  instead. VCF Zarr's sized dimensions for `A`/`R`/`G` are a derived dense form.
- **noodles, htslib (pysam, cyvcf2), bcftools.** noodles and htslib both expose
  per-allele phase; pysam and cyvcf2 collapse it to one flag. BCF itself stores
  `(allele + 1) << 1 | phased` per allele, which rule A2 decodes.
- **GA4GH** (retired schemas, VRS, Beacon). 0-based half-open and `calls` nested
  per record. VRS identifiers are deferred (Future possibilities).

## What would make this a mistake

- **`end` is wrong often enough to be distrusted.** If rule A1 disagrees with
  bcftools' `%END` or with tabix overlap on real SV and gVCF data, users will
  recompute it and the column becomes noise. The fix would be to define `end` as
  `start + len(REF)` only and leave the rest to a derived column.
- **Inline sample names cost too much.** If the per-row `sample_id` list is a
  measurable share of a biobank-scale table even when dictionary-encoded, or if
  engines fail to keep the dictionary through Parquet and materialize the
  strings, producers will drop the child and consumers will stop expecting it.
  Then a separate sample table keyed by position, with the stream carrying only
  a count, should have been the rule.
- **Write-back is wanted more than expected.** If users routinely need to
  rebuild a VCF from a table and the side channel in rule 24 is not there when
  they do (a Parquet file written by a third party, a stream handed between
  processes), the header should have been carried in the stream after all, at
  the cost of a key whose absence is not harmless.
- **Field-major is the wrong required form.** If the common workload is
  per-sample filtering and joins, sample-major or long is what people
  materialize, and every producer carries a transpose that is rarely wanted.
- **The GT struct is too awkward for SQL.** If users reach for a string GT for
  every query, decoding bought nothing and a `gt_string` view should have been
  canonical, the same bet RFC 0006 makes for CIGAR by decoding it.
- **Non-nullable Flags break concatenation** with tables whose header did not
  declare the Flag, which then lack the child entirely. Union-by-name with a
  missing non-nullable column fails in some engines.

## Unresolved questions

None at present. Earlier drafts asked which genotype form is required
(field-major; see Rationale), whether `PASS` is an empty list or `["PASS"]` (an
empty list; rule 8), and whether an allele index past `len(alt)` is an error (it
is kept as written; rule 19).

## Conformance

The suite provides VCF text and equivalent BCF inputs with expected Arrow IPC
output, in both genotype forms. It tests the mapping, not parsing. Fixtures:

- a multi-allelic record with Number=A, R and G INFO fields, checking list
  lengths against `len(alt)`;
- `ALT=.` (empty `alt`, zero-length A-fields), `ID=.` (empty `id`), `QUAL=.`
  (null);
- FILTER `PASS`, `.`, one failure and two failures;
- INFO Flag present and absent (`true`/`false`, never null); an undeclared key,
  landing in `info_other`, and an undeclared FORMAT key, landing in `other` for
  the samples that have it; a whole-field `.`; `.,.,.`;
- a BCF with END_OF_VECTOR and MISSING inside the same vector (shorter list with
  a null element);
- GT: `0/1`, `0|1`, `./1`, `./.`, `.`, haploid `1`, `|0/1`, `0/1|2`, and a
  sample with GT absent (trailing fields dropped);
- a multi-sample record with mixed ploidy (chrX: a haploid male and a diploid
  female sample), checking that list lengths differ per sample;
- symbolic ALTs: `<DEL>` with SVLEN and INFO END agreeing, `<DEL>` with SVLEN
  only (4.4+), `<INS>`, `<DUP>` where SVLEN exceeds INFO END, a breakend, and
  `*`; each with the expected `end`;
- a gVCF reference block with INFO `END` (4.4) and one with FORMAT `LEN` (4.5),
  passing through with `end` from the block;
- a VCF 4.5 record with `LAA`, `LAD` and `LPL`, mapped as ordinary lists;
- a sites-only VCF (no `genotypes`), a one-sample VCF (same `genotypes` shape as
  multi-sample), and a region query that returns a deletion starting before the
  window;
- sample identity: `sample_id` is the first child of both forms and matches the
  `#CHROM` line in order; a read that selects a subset of samples yields
  `sample_id` restricted to that subset, in header order; `sample_id` survives a
  FORMAT-key projection; a table with all metadata stripped still names every
  sample;
- metadata: no `composeq:` key other than `composeq:schema` is present on the
  schema or on any field; no `info` child carries field metadata;
- round trip: field-major → sample-major → field-major is the identity,
  `sample_id` included;
- a GT allele index past `len(alt)` (`0/7` with one ALT), kept as written; a
  Number=A field with the wrong count, kept as written;
- error cases: a non-integer in an Integer field, a Flag with a value, a GT with
  an unparseable allele or an index past 2³¹ − 1, a POS past 2³¹ − 1 under
  `Int32`;
- the RFC 0001 checks (labels, 1-based output, nulls).

## Future possibilities

- **Split per ALT.** A derived RFC defining the re-slicing of Number=A/R/G
  fields, GT downcoding and provenance columns (Glow's `splitFromMultiAllelic`,
  Hail's `a_index`/`was_split`), and whether Number=A values move into a per-ALT
  struct as BigQuery does.
- **Long table.** One row per record × sample with `sample_id`, as
  datafusion-bio-formats' `_long` view, duckhts `tidy_format`, ADAM and
  HealthOmics produce. A standard projection of the sample-major form.
- **Variant identifiers.** A VRS allele digest column computed from `chrom`,
  `start`, `ref` and each ALT, with the reference identified out of band (rule
  24). The column must name its VRS version, because 2.1 changed the
  normalization of some insertions and therefore their digests.
- **Normalization.** Left-alignment and trimming (Glow's `normalize_variants`),
  which needs the reference sequence.
- **Narrow and dense genotype forms.** `Int8` alleles, a `[samples × ploidy]`
  `FixedSizeList` for fixed-ploidy cohorts with VCF Zarr's fill semantics,
  dosage and hard-call projections, and the DLPack hand-off of a FORMAT key's
  child buffer.
- **Genotype-matrix formats.** PGEN, BGEN and VCF Zarr producing this schema,
  with the counted-allele metadata that datafusion-bio-formats' readers already
  record.
- **Annotation fields.** Typed parsing of `CSQ`, `ANN` and `BCSQ` (duckhts,
  Glow, bcftools `+split-vep`) into `List<Struct>` from the `Description` text,
  which involves a convention choice and so is derived.
- **Write-back.** A conformance level for producers whose side channel (rule 24)
  suffices to rebuild the header and record layout byte for byte
  (datafusion-bio-formats' `preserve_record_layout`), and a settled shape for
  that side channel once RFC 0001 fixes how one is exposed.
- **Relaxed decoding** and an `_errors` column, as RFC 0001 and RFC 0002
  describe.
