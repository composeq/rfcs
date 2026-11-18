---
rfc: 5
authors: [Nezar Abdennur]
status: Draft
type: Schema
created: 2026-11-18
discussion: null
supersedes: null
---

# RFC 0005: Arrow schema for variant calls (VCF/BCF)

## Summary

Define one Arrow schema, **Variant 0.1**, for records read from VCF and BCF:
one row per record, with multi-allelic records kept whole. The fixed VCF
columns map to `chrom`, `start`, `end`, `id`, `ref`, `alt`, `qual` and
`filter`. INFO fields declared in the header are typed children of one `info`
struct, with undeclared keys kept as raw text in a catch-all. Per-sample FORMAT
data has two canonical, interconvertible **list forms**: field-major
(`genotypes`, one list per FORMAT key with one element per sample) and
sample-major (`samples`, one struct per sample). Producers must offer the
field-major form. GT is decoded into allele indices with per-allele phase,
which is the only lossless encoding of VCF 4.4+ genotypes. Sample names travel
in the data, as a `sample_id` child of either form. The stream carries only
`composeq:schema` and `composeq:contigs` from the header; the header itself and
the INFO/FORMAT definitions are exposed out of band. The contract is the Arrow
stream; storage is out of scope.

## Motivation

VCF is the format with the widest spread of Arrow and columnar representations
in the prior-art survey, and the member projects disagree on nearly every
axis:

- **Coordinates.** oxbow emits a 1-based `pos` and no `end`, so a region query
  on its output cannot find a deletion or a gVCF block that starts before the
  query window. datafusion-bio-formats emits `start`/`end`, 1-based closed by
  default.
- **ALT.** oxbow, Exon, duckhts and Glow use a list of strings.
  datafusion-bio-formats joins ALTs with `|` into one string, and `ALT=.`
  becomes `""`. The same crate's PGEN reader uses a list. A query such as
  "records with more than one ALT" is written differently on each.
- **Genotype layout.** oxbow's default puts every sample name into the Arrow
  schema as a column, so two files with different cohorts have different
  schemas. datafusion-bio-formats changes layout depending on whether the file
  has one sample or several. Exon drops sample names entirely.
- **GT.** datafusion-bio-formats, Exon and duckhts keep GT as text (`"0/1"`),
  so allele counts need a string parser. oxbow decodes it. Glow and VCF Zarr
  decode it but keep one phase flag per call, which cannot represent `0/1|2`.
- **Missing values.** oxbow turns a value it cannot parse into null, which is
  indistinguishable from `.`. An absent Flag is null in oxbow and Exon and
  `false` in Glow, Hail and datafusion-bio-formats.
- **Header.** datafusion-bio-formats keeps the header in Arrow metadata; oxbow
  keeps none of it, so a table cannot be written back to VCF.

RFC 0001 settles the coordinate, null, catch-all and metadata conventions.
This RFC applies them to VCF and settles what is specific to variants: the
columns, the INFO and FORMAT type mapping, the GT encoding and the genotype
layouts.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174. This RFC follows RFC 0001; rule numbers written as
"0001/n" refer to it.

### Scope

This RFC specifies the Arrow schema for a whole-file or region read of VCF
(4.2 through 4.5) and BCF 2.2, one row per record (0001/18). It covers the
fixed columns, INFO, FORMAT, what the stream carries from the header and what
a producer exposes out of band. Parsing follows the VCF
and BCF specifications (hts-specs) and is not redefined here.

Out of scope, and left to later RFCs (see Future possibilities): records split
per ALT, the long (record × sample) table, variant normalization and
identifiers such as VRS digests, and genotype-matrix formats (PGEN, BGEN, VCF
Zarr) beyond noting that they MAY produce this schema.

### Columns

| Column            | Logical type                 | Nullable | Notes                                              |
| ----------------- | ---------------------------- | -------- | -------------------------------------------------- |
| `chrom`           | string (0001/8)              | no       | CHROM                                              |
| `start`           | integer (0001/7)             | no       | POS − 1; `composeq:base` = `"0"`                   |
| `end`             | integer (0001/7)             | no       | exclusive end, rule 4; `composeq:base` = `"1"`     |
| `id`              | list<string>                 | yes      | ID split on `;`; `.` → null                        |
| `ref`             | string                       | no       | REF                                                |
| `alt`             | list<string>                 | no       | ALT split on `,`; `.` → empty list                 |
| `qual`            | float32                      | yes      | `.` → null                                         |
| `filter`          | list<string>                 | yes      | `PASS` → empty list; `.` → null; else failed names |
| `info`            | struct<declared INFO keys>   | no       | rules 7–12                                         |
| `info_undeclared` | map<string, string>          | yes      | rule 13                                            |
| `genotypes`       | struct<sample_id: list<string>, {KEY}: list<T>> | yes | field-major, rules 15 and 19                 |
| `samples`         | list<struct<sample_id: string, {KEY}: T>> | yes | sample-major, rules 16 and 19; optional            |

1. **Names and order.** Producers MUST emit columns under these names, in
   this order when all are present. A producer MAY emit a subset. Consumers
   MUST look columns up by name. A producer MAY add columns, which MUST NOT
   reuse these names.

2. **Physical types.** The logical type string follows 0001/8; list<T> may be
   `List` or `LargeList`; map<string, string> is Arrow `Map` with `Utf8` keys
   and values, or an equivalent `List<Struct<key, value>>`. Consumers MUST
   accept each equivalent physical type.

### Fixed fields

3. **`chrom`.** The CHROM value. A producer SHOULD emit a `Dictionary` seeded
   from the `##contig` lines in header order (0001/8). A CHROM not declared in
   the header is appended to the dictionary, not an error.

4. **`start` and `end`.** `start` is POS − 1. `end` is the 0-based exclusive
   end of the reference span the record covers, computed as the largest of:
   - `start + len(REF)`;
   - INFO `END`, when present (VCF ≤ 4.4; deprecated in 4.5 but still
     written), read as a 1-based inclusive end, which equals the exclusive
     0-based end;
   - for a symbolic ALT of type `<DEL>`, `<DUP>`, `<INV>`, `<CNV>` or their
     subtypes, `start + SVLEN` for that allele, using the absolute value of
     SVLEN for files older than 4.4 (TBD: whether `<INS>` contributes only
     `len(REF)`, as VCF 4.5 implies);
   - for a `<*>` or `<NON_REF>` allele in a VCF 4.5 file, `start + max(LEN)`
     over the FORMAT `LEN` values of all samples (TBD: whether to compute this
     when only a subset of samples is read).

   No surveyed implementation computes this exactly: noodles' `variant_end`,
   which oxbow and datafusion-bio-formats use, takes INFO `END` or REF length
   only. The rule above is this RFC's reading of VCF 4.5 §1.6.1 and is flagged
   for Review. Breakend records (`ALT` containing `[` or `]`) use
   `start + len(REF)`. Both columns carry `composeq:base` (0001/5). A
   producer that emits 1-based closed output (0001/4) emits `start = POS` and
   the same `end`. POS 0 (a telomere) gives `start = −1`, which is why
   `UInt32` positions are discouraged here (TBD).

5. **`id`, `ref`, `alt`, `qual`.**
   - `id` holds the `;`-separated identifiers as a list. `.` means no
     identifier and MUST be null. Elements MUST NOT be null.
   - `ref` is the REF string as written. Producers MUST NOT change case.
   - `alt` holds the `,`-separated ALT alleles in order, so that allele index
     *i* ≥ 1 in GT and in Number=A/R fields refers to `alt[i − 1]`. Symbolic
     alleles (`<DEL>`, `<*>`, `<NON_REF>`), the overlapping-deletion marker
     `*`, and breakend strings are kept verbatim. `ALT=.` means the record has
     no alternate allele and MUST be an empty list, not null (see Rationale).
     Elements MUST NOT be null.
   - `qual` is `Float32` (0001/10). `.` MUST be null. NaN and infinities are
     values, not null.

6. **`filter`.** Three states, as the VCF specification defines them:
   `PASS` MUST be an empty list; `.` (filters not applied) MUST be null; any
   other value is the list of failed filter names. Elements MUST NOT be null.
   Producers MUST NOT emit `["PASS"]`.

### INFO

7. **Container.** Typed INFO fields are children of one `info` struct, one
   child per key declared by a `##INFO` line, in header order (0001/15). A
   producer MAY restrict the children to a subset the caller names. The
   struct itself is non-nullable; a record without INFO (`.`) has every child
   null or, for Flags, `false`.

8. **Type mapping.** By declared Type:

   | VCF Type            | Arrow type |
   | ------------------- | ---------- |
   | Integer             | `Int32`    |
   | Float               | `Float32`  |
   | String, Character   | `Utf8`     |
   | Flag                | `Boolean`  |

   Integer MUST NOT be widened or narrowed; the reserved BCF values
   (−2³¹ … −2³¹ + 7) are errors (0001/12). Float keeps 32-bit precision
   (0001/10).

9. **Cardinality.** By declared Number:
   - `0` (Flag only) and `1` → scalar of the type above;
   - a fixed `n` > 1, `A`, `R`, `G` or `.` → `List<T>` with nullable
     elements. Producers MUST NOT use `FixedSizeList`, because the whole
     field may be `.` and the number of elements present may be shorter than
     declared.
   - A VCF 4.5 Number of `LA`, `LR`, `LG`, `P` or `M` (FORMAT only) → `List<T>`
     with nullable elements, as above.

10. **Missing values** (0001/11).
    - A field absent from the record, or present as a whole-field `.`, is
      null. The two are not distinguished.
    - A `.` element inside a list is a null element. A list whose elements
      are all `.` (`.,.,.`) is a list of nulls, not null and not an empty
      list; VCF declares `.` and `.,.,.` equivalent, so producers MAY emit
      null for either (TBD: pin one).
    - A BCF END_OF_VECTOR sentinel ends the list; the emitted list is shorter.
      A BCF MISSING sentinel is a null element.
    - A value whose text does not parse as the declared type, or whose
      element count contradicts a fixed `n`, `A`, `R` or `G`, MUST be reported
      as an error (0001/12). Producers MUST NOT skip malformed INFO tokens.

11. **Flags.** A Flag child is non-nullable `Boolean`: `true` when the key is
    present, `false` when absent. A Flag written with a value (`KEY=1`) is an
    error.

12. **Field definitions.** An `info` child carries no Arrow field metadata
    for its declared Number, Type or Description. The Arrow type of the child
    is what a consumer needs to read it (0001/20); the declaration itself is
    a fact about the source and is exposed out of band (rule 22).

13. **Catch-all.** `info_undeclared` is a `Map<Utf8, Utf8>` holding every INFO
    key that the header does not declare, in record order, with the raw text
    after `=` as the value (0001/14). A key with no `=` (an undeclared Flag)
    has a null value. The column is null when the record has no undeclared
    key. A producer MAY leave the column out when the caller asks for a
    projection that excludes it. Undeclared keys MUST NOT be dropped silently;
    this replaces oxbow's current behavior.

### FORMAT and genotypes

14. **Type mapping.** FORMAT fields use the mapping in rules 8–10 with one
    exception: GT is always the struct in rule 17, whatever its declared Type.
    There is no Flag in FORMAT. A FORMAT key whose field is absent for a
    sample (trailing fields omitted, or `.`) is null for that sample.

15. **Field-major form (required).** A producer that emits per-sample data
    MUST be able to emit `genotypes`, a struct whose first child is
    `sample_id` (rule 19) followed by one child per FORMAT key declared in
    the header, in header order, each of type `List<T>` where `T` is the
    key's type under rule 14. Every list in a row, `sample_id` included, has
    exactly one element per sample, in the order of the header `#CHROM` line,
    restricted to the samples the caller selected. An element is null when
    the field is missing for that sample. The `genotypes` column is null only
    when the file has no samples (a sites-only VCF); a producer MAY omit the
    column in that case. The FORMAT children MAY be restricted to a subset of
    keys the caller names; `sample_id` is always present.

16. **Sample-major form (optional).** A producer MAY also, or instead on
    request, emit `samples`, a `List<Struct<sample_id: Utf8, {KEY}: T>>` with
    one struct per sample in the same order and with the same children as
    rule 15, `sample_id` first (rule 19). The two
    forms hold the same information and MUST be convertible into each other
    without loss. A producer MUST NOT emit both by default; if both are
    requested, both are emitted.

17. **GT.** The GT value is decoded (0001/17) into
    `Struct<allele: List<Int32>, phased: List<Boolean>>`:
    - `allele[i]` is the 0-based allele index of the *i*-th allele (0 = REF,
      *k* = `alt[k − 1]`). A `.` allele is a null element.
    - `phased[i]` is the phase indicator that precedes allele *i*: `true` for
      `|`, `false` for `/`. For *i* = 0 it is the leading indicator when the
      genotype has one (VCF 4.4+); otherwise it is inferred as VCF 4.4
      specifies: `false` if any separator in the genotype is `/`, else `true`.
      So `0/1` → `[false, false]`, `0|1` → `[true, true]`, `0/1|2` →
      `[false, false, true]`, haploid `1` → `[true]`, `|0/1` → `[true,
      false]`. This matches the per-allele phase bit that BCF stores.
    - Both lists have the same length, which is the ploidy. Ploidy MAY differ
      between samples and between records.
    - The whole struct is null when GT is `.` or absent for the sample. A GT
      that does not parse is an error; alleles MUST NOT be dropped.
    - An allele index past `len(alt)` is an error (TBD: or allowed, since
      VCF 4.5 local-allele files are not validated by every writer).

18. **Other genotype fields.** PS, LAA, LAD, LPL, LEN and every other FORMAT
    key are ordinary fields under rule 14. This RFC defines no dosage,
    phase-set or local-allele structure; LAA is a `List<Int32>` of 1-based
    ALT indices as written.

19. **Sample identity.** Sample names are data, not metadata (0001/20). Both
    forms MUST carry them in a `sample_id` child, which is the first child of
    the struct and is not a FORMAT key: in `genotypes` it is a `List<Utf8>`
    with one name per element, parallel to every other key's list; in
    `samples` it is a `Utf8` field of each per-sample struct (Glow's
    `sampleId`). The names are those of the header `#CHROM` line, verbatim,
    in list order, restricted to the samples the caller selected, and MUST
    NOT be null. A producer SHOULD dictionary-encode `sample_id` (0001/8).
    This RFC defines no `composeq:` key for sample names; the full sample
    list of the file, selected or not, is available out of band (rule 22).

20. **Struct-by-sample projection (optional).** A producer MAY offer
    oxbow's `genotype_by` layouts, in which samples are struct fields named by
    sample (`Struct<{sample}: Struct<{KEY}: T>>` or
    `Struct<{KEY}: Struct<{sample}: T>>`), as a projection of rule 15. It is
    a derived form: its schema depends on the sample set, and it is not the
    canonical output. A sample name that is not a valid field name in the
    consumer's engine is the consumer's problem, not this RFC's.

### Header

The stream carries two facts from the header as metadata hints, both defined
by RFC 0001 (0001/21). Everything else in the header is a fact about the
source and is exposed out of band (0001/22). This RFC defines no `composeq:`
key of its own.

21. **Contigs.** `##contig` lines map to `composeq:contigs` (0001/21): a JSON
    array of `{name, length}` in header order, with `length` null when the
    line has none. A producer that knows the sequences the file was called
    against (from `##contig` `md5` attributes, a `##reference` line it can
    resolve, or the caller) MAY add `digest`, the GA4GH seqcol digest of the
    collection (0001/21); there is no separate assembly key. Other `##contig`
    attributes (`md5`, `assembly`, `species`) are not put in the stream; they
    are part of the header exposed by rule 22.

22. **Header out of band.** A producer SHOULD expose, through a side channel
    next to the stream (0001/22) and not in Arrow metadata:
    - the header lines verbatim, in order, for byte-faithful write-back (for
      BCF, the header text stored in the file);
    - the parsed definitions: `fileformat`; `info`, `format`, `filter` and
      `alt` as arrays of `{id, number, type, description, …}` in header order,
      keeping any other attributes; the sample names from `#CHROM` in file
      order (all of them, not only the selected ones); and the remaining
      `##key=value` lines as `{key, value}` pairs in order.

    How the side channel is exposed (a method, a second stream, a file) is
    outside this RFC. A consumer MUST NOT need it to read any column.

23. **Schema identity.** `composeq:schema` = `variant/0.1` (0001/21).

### Mapping from VCF text and BCF

24. **VCF text.** Fields are split as the VCF specification defines (`;` for
    ID, FILTER and INFO; `,` for ALT and list values; `:` for FORMAT). Percent
    encoding in INFO and FORMAT string values (`%3A` etc.) is undone
    (0001/17). Invalid UTF-8 is an error.

25. **BCF.** `start` is the stored 0-based `pos`. `rlen` is used as
    `len(REF)` for `end`. Typed-vector MISSING and END_OF_VECTOR map as in
    rule 10. The GT vector decodes per allele as `(v >> 1) − 1` with phase bit
    `v & 1`; END_OF_VECTOR padding beyond a sample's ploidy is removed.
    Dictionary-encoded strings resolve through the header dictionary. A BCF
    and the VCF text it was converted from MUST produce equal tables up to
    the physical-type equivalences in rule 2.

26. **gVCF.** Reference blocks (`ALT` of `<*>` or `<NON_REF>` with INFO `END`
    or FORMAT `LEN`) are records like any other and pass through with their
    `end` computed by rule 4. Producers MUST NOT merge, expand or drop them
    (0001/18).

27. **Region queries.** A region query returns every record whose
    `[start, end)` overlaps the query interval, which includes deletions and
    gVCF blocks that begin before the window. A producer that uses a tabix or
    CSI index MUST NOT rely on POS alone (TBD: whether to require this, given
    that the index itself uses `rlen`).

## Rationale and alternatives

**`end` computed in the base schema.** Every surveyed project except oxbow
precomputes an end, and region overlap on variants needs it. The VCF 4.5
definition depends on INFO, ALT and FORMAT together, which stretches 0001/17's
"needs only that field" boundary. It is included anyway because `end` is a
locus column under 0001/1, and a locus column that is sometimes absent is
worse than one whose definition is intricate. The exact rule 4 is new; the
conformance fixtures are meant to pin it down.

**`alt` as a list, not a joined string.** datafusion-bio-formats' `|`-joined
string exists for a downstream VEP engine. Every other Arrow reader and the
PGEN reader in the same crate use a list, and allele indices in GT and in
Number=A/R fields index into it. A joined string is one `array_join` away.

**`ALT=.` as an empty list.** 0001/11 maps format-defined placeholders to
null, and `.` in ID, QUAL and FILTER is null here. ALT is different: `.` means
the record has zero alternate alleles, which is a value, not an unknown. An
empty list makes `len(alt)` the ALT count on every row and makes Number=A
fields (length 0) consistent with it. oxbow already does this; Glow uses null.
This departs from an earlier draft of this RFC, which had nullable elements.

**Separate `ref` and `alt`, not Hail's single `alleles` list.** Hail's
`[REF, ALT…]` makes GT indices line up with list positions. But every VCF
reader in the member projects, and the formats they write back to, keep REF
separate, and a REF-first list is a trivial projection.

**`filter`: `PASS` as an empty list.** The three VCF states need three
encodings. oxbow and Hail use empty-list/null/list; Glow and duckhts use
`["PASS"]`. The empty list makes "passed" equal to "no failures", which is what
it means, and lets `len(filter) == 0` test for PASS without a string compare.
The Glow form keeps the literal text and survives `array_join` round trips;
it is flagged for Review. GA4GH/ADAM's three booleans were not adopted because
the failed names are needed anyway.

**INFO in a struct.** 0001/15 recommends it. Top-level `INFO_*` columns
(datafusion-bio-formats, Glow, duckhts) are easier in SQL but collide with
FORMAT keys (datafusion-bio-formats prefixes `fmt_` on collision) and make
the top level depend on the file. Engines can unnest.

**No `FixedSizeList`.** oxbow uses it for fixed `n` > 1. The whole field may
be `.`, a BCF vector may end early, and the spec's "`.` and `.,.,.` are
equivalent" rule means the count is not reliable. A nullable `List` costs an
offsets buffer.

**Absent Flag is `false`, not null.** A Flag has exactly two states in VCF, so
null would be a third state that cannot occur. Glow, Hail and
datafusion-bio-formats agree; oxbow and Exon emit null. Non-nullable `false`
also lets the column feed boolean filters without `coalesce`.

**Catch-all as `Map<Utf8, Utf8>` of raw text.** The alternatives were a
`List<Struct<key, value>>` (equivalent, and what consumers without `Map`
support see) and a typed union, which depends on inferring types without a
declaration. Raw text is lossless and the key is recoverable; the cost is that
undeclared values stay strings, which 0001/14 accepts. Only datafusion-bio-
formats' `preserve_record_layout` keeps raw INFO today, and it keeps all of it.

**Field-major required, sample-major optional.** Both are canonical and
interconvertible (cross-cutting §7, decided 2026-11-17). Field-major is
required because:
- it is BCF's on-disk layout and VCF Zarr's array layout, so BCF producers
  emit it without a transpose;
- a key's child buffer already is the `[records × samples]` matrix, which the
  tensor roadmap needs;
- datafusion-bio-formats already emits it for multi-sample files.

Sample-major (Glow, Exon, BigQuery, duckhts `read_geno`) is easier to read one
sample at a time and is the natural input to the long table; it stays as an
option. Wide per-sample columns (oxbow's default, vcf2parquet, duckhts) put
sample names in the schema, which breaks schema equality across files and,
at biobank scale, produces millions of Parquet column chunks. They remain as a
projection (rule 20) because projecting one sample out of storage is where
they win.

**Sample names inline, not in metadata.** The list form's schema is the same
for every file, so sample identity must live in the data or in metadata.
datafusion-bio-formats uses field metadata; Glow puts `sampleId` inline. An
earlier draft of this RFC used a `composeq:samples` metadata key with an
optional inline child, and left the choice open. 0001/20 settles it: a
genotype with no name is misread, and Arrow metadata is dropped by Polars and
DuckDB on import and by DataFusion on Parquet read, so the names go in the
data. The cost is a string per sample per record, and in the field-major form
a `sample_id` list that is identical on every row. Dictionary encoding is the
physical remedy (rule 19): the per-row cost becomes one index per sample, and
the names themselves are stored once per batch. The alternative, a separate
sample table (duckhts `read_bcf_samples`), is what the side channel in rule
22 provides for the full cohort, but a stream has to carry its own names.

**Header out of band, not in metadata.** datafusion-bio-formats carries the
header, the INFO/FORMAT definitions and the sample names in `bio.vcf.*`
metadata keys, which lets its output be written back to VCF. 0001/22 moves
those facts to a side channel: no column needs them to be read, the typed
`info` and `genotypes` children already encode Number and Type, and metadata
that is dropped on import cannot be relied on for write-back anyway. The
stream keeps `composeq:contigs`, which a consumer uses to seed dictionaries
and to check coordinate systems, and `composeq:schema`.

**GT as allele list plus per-allele phase.** The candidates were a string
(datafusion-bio-formats, Exon, duckhts, vcf2parquet), Hail's packed `int32`,
Glow and VCF Zarr's `List<Int>` plus one `phased` boolean, −1 sentinels, and
oxbow's struct. The string needs a parser for every computation. Hail's packed
int cannot hold ploidy > 2 or a partially missing call. One boolean per call
cannot represent `0/1|2`, which VCF 4.4 allows and BCF stores per allele.
Sentinels are unnecessary with a validity bitmap (0001/11). The struct is
lossless, is what noodles and htslib hand back, and is what oxbow and duckhts
`read_geno` already emit. `phased[0]` carries the leading indicator so that a
4.4 file round-trips; the inference for files that omit it follows the
specification text.

**`Int32` allele indices.** BCF allows up to 2³¹ − 2 alleles. `Int8` (VCF
Zarr, scikit-allel) saves memory but caps alleles at 127, which large
multi-allelic indels at population scale exceed; it can be a derived narrow
form.

**Doing nothing.** Each member project keeps its layout, and the Migration
section lists the disagreements that stay. A query that counts heterozygous
calls would be written three ways.

## Prior art

Checked against source code and specifications on 2026-11-17. The projects and
what this RFC takes from each:

- **oxbow.** The source of the GT struct, the `filter` encoding, `alt` as a
  list and the `info` struct. It differs in having no `end`, 1-based `pos` by
  default, wide per-sample columns, `FixedSizeList` for fixed `n`, null for an
  absent Flag, silent nulls on parse failure, dropped undeclared keys and no
  header metadata.
- **datafusion-bio-formats / polars-bio.** The source of the field-major
  `genotypes: Struct<key: List<T>>` layout, of `false` for absent Flags, of
  "no `FixedSizeList`", and of the shape of the parsed header in rule 22
  (its `bio.vcf.*` keys carry per-field Number/Type/Description, sample
  names on the `genotypes` field and raw header lines, in Arrow metadata
  rather than out of band). It differs in the joined-string `alt`, `id` and
  `filter`, `Float64` QUAL, 1-based default, top-level INFO columns, GT as
  text and the single-sample special case.
- **Exon / biobear** (inactive). Sample-major `formats: List<Struct>` with no
  sample names, raw INFO text by default. Prior art for the optional `samples`
  form and a warning about dropping sample identity.
- **duckhts.** The clearest missing-value contract surveyed (absent → NULL,
  `.` element → NULL element, END_OF_VECTOR → shorter list), adopted in rule
  10. `read_geno`'s `alleles` + `phase_before` is the same GT encoding as
  rule 17 under another name, and its separate `read_bcf_samples` table is the
  normalized alternative to rule 19.
- **vcf2parquet.** One row per ALT, with A/R/G re-slicing and GT re-coding
  to biallelic. Evidence that splitting belongs in a derived RFC with a
  defined re-slicing rule.
- **Glow.** `start`/`end` 0-based half-open, `alternateAlleles` as an array,
  `genotypes: array<struct>` with inline `sampleId`, `false` for absent Flags,
  `split_multiallelics` with provenance. Differs in `["PASS"]`, `Float64`,
  renamed FORMAT keys (`DP` → `depth`) and one phase flag per call. The
  "all-`.` list becomes an empty array" hack is not adopted.
- **Hail.** `filters` as a set with empty for PASS, `info` struct, Flags as
  required booleans. Its packed `call` (ploidy ≤ 2, `0/.` wholly missing)
  shows what a compact GT loses. VDS's reference blocks are the model for
  passing gVCF blocks through.
- **ADAM / bdg-formats** (inactive). Split and long by construction; typed
  reserved INFO keys plus a string map. The string map is the precedent for
  rule 13; the renaming is not followed.
- **BigQuery Variant Transforms.** Nests Number=A values inside a per-ALT
  record. The only structural binding of A-fields to alleles; incompatible
  with a single `info` struct and left to the split-per-ALT RFC. Its −2³¹
  sentinel bug is a reminder why sentinels are avoided.
- **TileDB-VCF, VCF Zarr, scikit-allel, SeqArray.** Tensor and array layouts,
  all field-major, which rule 15's layout hands off to. VCF Zarr's
  `call_genotype` (−1 missing, −2 fill) and `call_genotype_phased` (one per
  call) are the closest array analog; this RFC uses nulls and per-allele
  phase instead. VCF Zarr's sized dimensions for `A`/`R`/`G` are a derived
  dense form.
- **noodles, htslib (pysam, cyvcf2), bcftools.** noodles and htslib both
  expose per-allele phase; pysam and cyvcf2 collapse it to one flag. BCF
  itself stores `(allele + 1) << 1 | phased` per allele, which rule 25
  decodes.
- **GA4GH** (retired schemas, VRS, Beacon). 0-based half-open and `calls`
  nested per record. VRS identifiers are deferred (Future possibilities).

## Migration

- **oxbow:**
  - add `end` (rule 4) and make 0-based `start`/`end` the default, with
    `coords="11"` as the labeled alternative (0001/4–5);
  - make the field-major list form (`genotypes`) the default when samples are
    requested, and keep `genotype_by` as the projection in rule 20;
  - add the `sample_id` child to both list forms (rule 19); set
    `composeq:contigs` and `composeq:schema`; expose the header through a
    side channel as `chrom_names` and `chrom_sizes` already are (rule 22);
  - replace `FixedSizeList` with `List`; emit `false` for absent Flags;
  - `id` `.` → null instead of an empty list;
  - report errors for unparseable INFO values and GT alleles instead of
    nulling or dropping them (0001/12); add `info_undeclared` instead of
    dropping undeclared keys.

  These are breaking changes and need a matching version bump.
- **datafusion-bio-formats / polars-bio:**
  - `alt`, `id` and `filter` become lists (the `|`-joined `alt` and the
    `""` for `ALT=.` are the largest user-visible change; the VEP engine
    needs a join expression);
  - `qual` becomes `Float32`; `start`/`end` default to 0-based half-open with
    `composeq:base` (0001 Migration);
  - INFO moves into an `info` struct, and the single-sample special case
    goes away so that `genotypes` has the same shape for one sample as for
    many; the `fmt_` prefix is no longer needed;
  - GT becomes the rule 17 struct; the `vcf_an`/`vcf_ac`/`vcf_af` UDFs read
    `allele` instead of parsing text; the dosage mode becomes a derived form;
  - the `bio.vcf.*` metadata is retired from the stream: sample names move
    into `sample_id` (rule 19), the contig list into `composeq:contigs`, and
    the header lines and field definitions into a side channel (rule 22); the
    keys MAY still be emitted during a transition (RFC 0001 unresolved
    question 2);
  - the `_long` view is unchanged in purpose and becomes the long-table RFC's
    reference implementation.
- **vcf2parquet** (not a member project) produces the split-per-ALT form and
  is unaffected until that RFC exists.
- **Existing Parquet files** from either tool stay readable. oxbow output
  lacks `end` and sample names, so it has to be re-read from the source to
  conform. datafusion-bio-formats output converts by splitting the joined
  strings, parsing GT and moving the sample names from the `genotypes` field
  metadata into `sample_id`, except that `ALT=.` as `""` and PASS as
  `"PASS"` are recoverable only by convention.

## Conformance

The suite provides VCF text and equivalent BCF inputs with expected Arrow IPC
output, in both genotype forms. It tests the mapping, not parsing. Fixtures:

- a multi-allelic record with Number=A, R and G INFO fields, checking list
  lengths against `len(alt)`;
- `ALT=.` (empty `alt`, zero-length A-fields), `ID=.`, `QUAL=.`;
- FILTER `PASS`, `.`, one failure and two failures;
- INFO Flag present and absent (`true`/`false`, never null); an undeclared
  key, landing in `info_undeclared`; a whole-field `.`; `.,.,.`;
- a BCF with END_OF_VECTOR and MISSING inside the same vector (shorter list
  with a null element);
- GT: `0/1`, `0|1`, `./1`, `./.`, `.`, haploid `1`, `|0/1`, `0/1|2`, and a
  sample with GT absent (trailing fields dropped);
- a multi-sample record with mixed ploidy (chrX: a haploid male and a diploid
  female sample), checking that list lengths differ per sample;
- symbolic ALTs: `<DEL>` with SVLEN and INFO END agreeing, `<DEL>` with SVLEN
  only (4.4+), `<INS>`, `<DUP>` where SVLEN exceeds INFO END, a breakend,
  and `*`; each with the expected `end`;
- a gVCF reference block with INFO `END` (4.4) and one with FORMAT `LEN`
  (4.5), passing through with `end` from the block;
- a VCF 4.5 record with `LAA`, `LAD` and `LPL`, mapped as ordinary lists;
- a sites-only VCF (no `genotypes`), a one-sample VCF (same `genotypes` shape
  as multi-sample), and a region query that returns a deletion starting
  before the window;
- sample identity: `sample_id` is the first child of both forms and matches
  the `#CHROM` line in order; a read that selects a subset of samples yields
  `sample_id` restricted to that subset, in header order; `sample_id`
  survives a FORMAT-key projection; a table with all metadata stripped still
  names every sample;
- metadata: `composeq:contigs` matches the `##contig` lines; no
  `composeq:` key other than those RFC 0001 defines is present on the schema
  or on any field; no `info` child carries field metadata;
- round trip: field-major → sample-major → field-major is the identity,
  `sample_id` included;
- error cases: a non-integer in an Integer field, a Flag with a value, a GT
  with an unparseable allele, a Number=A field with the wrong count, a POS
  past 2³¹ − 1 under `Int32`;
- the RFC 0001 checks (labels, 1-based output, nulls).

## What would make this a mistake

- **`end` is wrong often enough to be distrusted.** If rule 4 disagrees with
  bcftools' `%END` or with tabix overlap on real SV and gVCF data, users will
  recompute it and the column becomes noise. The fix would be to define `end`
  as `start + len(REF)` only and leave the rest to a derived column.
- **Inline sample names cost too much.** If the per-row `sample_id` list is
  a measurable share of a biobank-scale table even when dictionary-encoded,
  or if engines fail to keep the dictionary through Parquet and materialize
  the strings, producers will drop the child and consumers will stop
  expecting it. Then a separate sample table keyed by position, with the
  stream carrying only a count, should have been the rule.
- **Write-back is wanted more than expected.** If users routinely need to
  rebuild a VCF from a table and the side channel in rule 22 is not there
  when they do (a Parquet file written by a third party, a stream handed
  between processes), the header should have been carried in the stream
  after all, at the cost of a key whose absence is not harmless.
- **Field-major is the wrong required form.** If the common workload is
  per-sample filtering and joins, sample-major or long is what people
  materialize, and every producer carries a transpose that is rarely wanted.
- **The GT struct is too awkward for SQL.** If users reach for a string GT
  for every query, decoding bought nothing and a `gt_string` view should have
  been canonical, as it is for CIGAR in the alignment discussion.
- **Non-nullable Flags break concatenation** with tables whose header did not
  declare the Flag, which then lack the child entirely. Union-by-name with a
  missing non-nullable column fails in some engines.

## Unresolved questions

1. **`end` for `<INS>`, breakends and VCF 4.5 `LEN`** (rule 4). Does an
   insertion contribute `len(REF)` only? Is `LEN` taken over all samples or
   the selected ones?
2. **Which genotype form is required.** This draft requires field-major. The
   argument is the tensor roadmap and BCF's layout; the counter-argument is
   that most prior art (Glow, Exon, BigQuery, duckhts) is sample-major.
3. **`ALT=.`:** empty list (this draft) or null, as the brief for this RFC
   and 0001/11 suggest.
4. **`filter`:** empty list for PASS, or Glow's `["PASS"]`.
5. **All-missing lists:** list of nulls (this draft) or null, given that VCF
   makes `.` and `.,.,.` equivalent.
6. **Allele index out of range** (rule 17): error, or kept.
7. **Telomere POS 0** gives `start = −1`, which `UInt32` cannot hold. Should
   this RFC narrow 0001/7 to signed types?
8. **Region query semantics** (rule 27): is overlap on `[start, end)`
   required of producers, or is that the query RFC's job?
9. **Contigs digest from a VCF.** When should a producer set `digest` in
   `composeq:contigs` (rule 21)? `##contig` `md5` attributes are optional and
   a seqcol digest needs the sequence digests of every contig; a header that
   lacks them can only be matched to a known collection by name and length.

## Future possibilities

- **Split per ALT.** A derived RFC defining the re-slicing of Number=A/R/G
  fields, GT downcoding and provenance columns (Glow's
  `splitFromMultiAllelic`, Hail's `a_index`/`was_split`), and whether
  Number=A values move into a per-ALT struct as BigQuery does.
- **Long table.** One row per record × sample with `sample_id`, as
  datafusion-bio-formats' `_long` view, duckhts `tidy_format`, ADAM and
  HealthOmics produce. A standard projection of the sample-major form.
- **Variant identifiers.** A VRS allele digest column computed from `chrom`,
  `start`, `ref` and each ALT, with the reference identified through the
  `digest` in `composeq:contigs` (rule 21). The column must name its VRS
  version,
  because 2.1 changed the normalization of some insertions and therefore
  their digests.
- **Normalization.** Left-alignment and trimming (Glow's
  `normalize_variants`), which needs the reference sequence.
- **Narrow and dense genotype forms.** `Int8` alleles, a `[samples × ploidy]`
  `FixedSizeList` for fixed-ploidy cohorts with VCF Zarr's fill semantics,
  dosage and hard-call projections, and the DLPack hand-off of a FORMAT
  key's child buffer.
- **Genotype-matrix formats.** PGEN, BGEN and VCF Zarr producing this schema,
  with the counted-allele metadata that datafusion-bio-formats' readers
  already record.
- **Annotation fields.** Typed parsing of `CSQ`, `ANN` and `BCSQ` (duckhts,
  Glow, bcftools `+split-vep`) into `List<Struct>` from the `Description`
  text, which involves a convention choice and so is derived.
- **Write-back.** A conformance level for producers whose side channel (rule
  22) suffices to rebuild the header and record layout byte for byte
  (datafusion-bio-formats' `preserve_record_layout`), and a settled shape
  for that side channel once RFC 0001 fixes how one is exposed.
- **Relaxed decoding** and an `_errors` column, as RFC 0001 and RFC 0002
  describe.
