---
rfc: 8
authors: [Nezar Abdennur]
status: Draft
type: Kernel semantics
created: 2026-11-18
discussion: null
supersedes: null
---

# RFC 0008: Slicing sequence and signal at many intervals

## Summary

Define one operation, **slice**: given a table of query intervals
(`chrom, start, end[, strand]`) and a source, return one row per query, in
query order, carrying the query's own columns plus the piece of the source that
the query covers. For a sequence source (RFC 0002 records) the slice is a window
of ASCII bytes, `FixedSizeList<UInt8>[L]` when every query has length `L` and
`LargeList<UInt8>` otherwise. For a signal source the slice is RFC 0004's dense
window form, a `FixedSizeList<T>[L]` of the track's values in the source's
type, one track per struct field when there are several. A `-` strand
query returns the reverse complement of sequence and the position-reversed
signal. The caller MUST say what happens when a query leaves its contig
(`error`, `pad` or `drop`); silent truncation is forbidden. One-hot encoding is
a derived view of the fixed-length sequence window, with ACGT channels, N and
every other symbol all-zero. This RFC fulfills the "Slicing" future possibility
of RFC 0002.

## Motivation

Extracting sequence and per-base signal at a batch of windows is the input
pipeline of every sequence model and of most reference-genome workflows. The
prior-art survey behind this RFC found that the fourteen tools surveyed
disagree on nearly every rule, and that the
disagreements are silent:

- **Out of bounds.** A window that runs off a contig is truncated without
  warning by pyfaidx, pysam, noodles (and so oxbow) and kipoiseq; raises in
  pyBigWig and Bioconductor `getSeq`; is filled with a sentinel by pybbi,
  pybigtools and GenVarLoader; is dropped by tangermeme; and becomes `""` in
  Selene. Truncation is the dangerous one: a short window breaks a fixed batch
  shape, or worse, shifts the sequence against the signal for the same locus.
  quadrat's `SequenceStore.window` exists largely to work around pyfaidx doing
  this.
- **Batch identity.** oxbow's `regions=` stream returns one row per region but
  nothing says which query a row came from. For FASTA the `name` column holds
  the region string, which is not unique for repeated queries; for bigWig the
  clipped runs of adjacent queries are indistinguishable.
- **Strand.** pysam, pyfaidx (without `rc=`), oxbow and every bigWig reader
  ignore it. GenVarLoader and gReLU reverse signal along position only;
  bpnet-lite also flips the track axis, which is correct only when tracks are
  exactly one (+, −) pair. Selene pads an out-of-bounds `-` strand window
  after reverse complementing, so the padding lands at the wrong end.
- **One-hot.** N is all-zero in tangermeme, SeqPro, gReLU, chrombpnet and
  Basenji, and 0.25 in kipoiseq and Selene. Lowercase is upper-cased, zeroed,
  accepted, or an error, depending on the tool.
- **Centered windows.** tangermeme centers a width-`w` window as
  `[mid − w//2, mid + w//2 + w%2)`; GenVarLoader left-anchors; SeqPro's
  `pad_seqs` puts the odd base on the right. Two tools given the same BED file
  and the same width produce windows that differ by one base.

Two member projects can therefore read the same BED and the same FASTA and
produce tensors that differ in width, orientation, or alignment. This RFC fixes
the rules once so that the slicing kernels in oxbow, quadrat and the loaders
that consume them agree.

## Specification

The key words MUST, MUST NOT, SHOULD, SHOULD NOT and MAY are to be read as in
RFC 2119 / RFC 8174.

### Scope

This RFC specifies an operation: its inputs, its semantics and the Arrow schema
of its output. It does not specify how a source is stored or indexed (plain
FASTA with `.fai`, BGZF with `.gzi`, 2bit, bigWig, an in-memory table), nor an
API surface. Rasterization (aggregating intervals onto positions or bins) is
RFC 0009. Binned summaries of signal over a window are out of scope here (see
Future possibilities).

### Inputs

1. **Query table.** A table with the locus columns of RFC 0001 rule 1:
   `chrom`, `start`, `end` and optionally `strand`, typed per RFC 0001 rules
   7–9. It MAY carry further columns. Coordinates are 0-based half-open (RFC
   0001 rule 3). A producer MAY accept a query table labeled 1-based closed
   (RFC 0001 rules 4–5) and MUST then interpret it accordingly.
   - A query with `end < start` is an error.
   - A query with `end == start` is allowed and yields an empty slice.
   - Queries MAY repeat, overlap, or appear in any order. Producers MUST NOT
     deduplicate, merge or reorder them.
   - A `strand` value of `-` requests the reverse strand (rule 8). `+`, null
     and an absent `strand` column request the forward strand. `?` requests
     the forward strand (TBD; see Unresolved questions).

2. **Source.** One of:
   - a **sequence source**: a table in RFC 0002's Sequence schema, where
     `name` is the contig name a query's `chrom` refers to and `sequence`'s
     length is the contig length; or
   - a **signal source**: a table or file in RFC 0004's signal schema, with
     one or more tracks, and a contig list with lengths (`composeq:contigs`,
     RFC 0001 rule 21; a side channel such as `chrom_sizes`, rule 22; or the
     file's own header).

   A `chrom` that names no contig of the source is an error under every
   out-of-bounds policy.

3. **Out-of-bounds policy.** The caller MUST choose one of `error`, `pad` or
   `drop`. Producers MUST NOT supply a default. A query is **out of bounds**
   when `start < 0` or `end > length(chrom)`. A negative `start` is handled
   exactly like an `end` past the contig, on the other side.
   - `error`: the operation fails on the first out-of-bounds query.
   - `pad`: the slice keeps its full query width `end − start`. Positions
     outside the contig are filled: with the byte `N` (0x4E) for sequence,
     and with the out-of-bounds fill for signal (rule 11). A query entirely
     outside the contig is allowed and is all padding.
   - `drop`: out-of-bounds queries produce no output row. The remaining rows
     keep query order.

   Producers MUST NOT truncate a slice to the contig under any policy.

### Output

4. **Rows.** One row per query, in query order, except for rows removed under
   `drop`. Every column of the query table is echoed into the output unchanged
   and first, in the query table's column order, including columns this RFC
   does not define. Position columns keep the query's `composeq:base` labels.
   The echo, not a name or a region string, is how a consumer links a row to
   its query; because queries may repeat, no echoed column is a key.

5. **Slice columns** follow the echoed columns. Their names are given in rules
   6 and 10 and MUST NOT collide with a query column; a producer MUST report
   an error if the query table already has a column with one of those names.

6. **Sequence slice.** The column is named `sequence`.
   - When every query (after `drop`) has the same length `L`, the type is
     `FixedSizeList<UInt8>[L]`. `L` MAY be 0.
   - Otherwise the type is `LargeList<UInt8>` (the **ragged form**). A
     producer MAY be asked for the ragged form even when lengths agree.
   - Elements are the bytes of `sequence` from the source, as stored:
     case, IUPAC codes and the characters `*`, `-` and `.` are kept (RFC 0002
     rule 4). The column and its elements MUST NOT be null.
   - A `-` strand query returns the reverse complement (rule 8).
   - Under `pad`, padding is applied in reference coordinates, before any
     reverse complement (rule 9).

7. **Which batch a query lands in** is the producer's choice, as in RFC 0002
   rule 9. A `FixedSizeList` column MUST have the same `L` in every batch of
   one stream, so a producer that discovers mixed lengths after the first
   batch MUST either have chosen the ragged form up front or report an error.
   Producers SHOULD inspect the whole query table before emitting the schema.

### Strand

8. **Reverse complement.** For a `-` strand query, the sequence slice is the
   forward slice reversed, with each byte replaced by its complement:
   `A↔T`, `C↔G`, and the IUPAC ambiguity codes `R↔Y`, `K↔M`, `B↔V`, `D↔H`;
   `S`, `W`, `N` map to themselves. Lowercase letters map to the lowercase
   complement, so soft-masking survives. `U` maps to `A` (TBD). Every other
   byte (`*`, `-`, `.`, and anything outside the table) maps to itself.
   Producers MUST NOT report an error for a byte with no complement.

9. **Padding and strand.** Padding (rule 3) is placed in reference
   coordinates and the padded window is then reverse complemented as a whole.
   Padding that lies past the contig's 3′ end in reference coordinates
   therefore appears at the **start** of a `-` strand slice. (Selene does the
   opposite, which misaligns the window by the pad width.)

### Signal slice

10. **Columns.** For a signal source the slice is RFC 0004's dense window
    form: a column `values` of type `FixedSizeList<T>[L]`, one value per base
    of the query window, where `T` is the source column's type (RFC 0004
    rule 2): a slice keeps the source's type and does not widen or cast it.
    Several tracks are one struct column `values` whose fields are the
    tracks, in either nesting of RFC 0004 rule 17; they share the window, so
    the struct layout applies. This RFC adds nothing to that form beyond
    rules 11–13. When the query windows differ in length the slice is RFC
    0004's ragged shape, `LargeList<T>` (its rule 9), chosen under the same
    conditions as the ragged sequence form in rule 8.

11. **No data and out of bounds.** A position inside the contig with no value
    in the source is null, with `composeq:fill` written under it (RFC 0001
    rule 13). A position outside the contig, present only under `pad`, is
    also null, with the value of the field metadata key `composeq:fill_oob`
    written under it. Producers MUST set both keys on every track column they
    emit, in the same format as `composeq:fill`. The two fills MAY be equal
    (RFC 0004 rule 11). For an integer `T` there is no NaN, so both fills are
    declared integers; which integer is the producer's choice, as RFC 0001
    rule 13 already allows.

12. **Reversal.** For a `-` strand query, each track's values are reversed
    along position. Values are not negated or otherwise transformed.

13. **Strand-paired tracks.** That two tracks are the `+` and `-` strands of
    one measurement is a fact a consumer needs in order to read a `-` strand
    row correctly, so it is carried in the data (RFC 0001 rule 20), not in
    metadata. A strand-paired track is one column of type
    `Struct<plus: FixedSizeList<T>[L], minus: FixedSizeList<T>[L]>`, named as
    RFC 0004 names the track, and sitting where a plain track's `values` list
    would sit in RFC 0004's multi-track struct. Then, and only then, a `-`
    strand query swaps the two strands and reverses each: the `plus` child of
    the output row holds the source's `minus` values read backward, and vice
    versa. A plain track column (rule 10) is reversed in
    place (rule 12). Producers MUST NOT swap channels on any other basis,
    such as column order or column names, and MUST NOT pair two plain
    columns through metadata.

### Derived view: one-hot

14. **One-hot column.** A producer MAY emit, instead of or in addition to the
    `sequence` column of rule 6, a column named `one_hot` of the canonical
    extension type `arrow.fixed_shape_tensor` with value type `UInt8`, shape
    `[4, L]` and `dim_names = ["alphabet", "position"]`. It is defined only
    for the fixed-length form; a ragged query table has no one-hot (TBD, see
    Future possibilities).
    - The alphabet is `ACGT` in that order, fixed by this RFC: the
      `alphabet` axis named in `dim_names` always has size 4 and that order,
      so no metadata key is needed to read it. Channel `i` of position `p` is
      1 when the upper-cased byte at `p` equals the `i`-th letter, else 0.
    - Lowercase bytes are upper-cased first, so `a` encodes as `A`.
    - `N`, every IUPAC ambiguity code, `*`, `-`, `.`, padding and any other
      byte encode as an all-zero column. Producers MUST NOT report an error
      for such bytes and MUST NOT substitute 0.25 or any non-zero value.
    - Reverse complement of a one-hot window is then a flip of both axes, and
      MUST equal the one-hot of the reverse-complemented bytes.
    - Producers MAY emit the transposed shape `[L, 4]` with
      `dim_names = ["position", "alphabet"]`. Consumers MUST read `dim_names`
      and MUST NOT assume an axis order.

### Centered windows

15. **Definition.** When a producer offers to build fixed-width windows from
    the query intervals (a `width` option), the window of width `w` for a
    query `[start, end)` is centered on `mid = start + (end − start) // 2`
    and covers `[mid − w // 2, mid + w // 2 + w % 2)`. An odd `w` extends one
    base further to the right of `mid` than to the left. The window replaces
    the query's `start` and `end` in the echoed columns; the original
    interval is not kept (TBD). This is tangermeme's rule, adopted verbatim.

### Metadata

16. The output schema SHOULD set `composeq:schema` to `slice/0.1` and SHOULD
    carry the source's `composeq:contigs` (both RFC 0001 rule 21). This RFC
    defines no metadata key of its own. The out-of-bounds policy in force is
    a parameter of the operation and is reported out of band (RFC 0001 rule
    22); its effect is already in the data: under `pad` every window has its
    query width and padded positions are `N` bytes or nulls over
    `composeq:fill_oob`, and under `drop` the dropped rows are absent. A
    producer SHOULD expose the policy through the same side channel as other
    parameters it was run with.

### Tensor hand-off

17. The fixed-length forms are laid out so that a consumer can export them to
    a tensor without copying: the child values buffer of a
    `FixedSizeList<T>[L]` column with `N` rows is a contiguous `(N, L)` array
    of `T`, a `fixed_shape_tensor` column is `(N, 4, L)`, and each child of a
    strand-paired struct (rule 13) is its own `(N, L)` array. Consumers MUST
    take the child through the array's offset (`flatten()` in pyarrow), not
    the raw child, because a sliced array keeps the full child buffer. For
    signal columns the consumer drops the validity bitmap and relies on rule
    11's fills (RFC 0001 rule 13). This is not a requirement on producers
    beyond rules 6, 10 and 11.

## Rationale and alternatives

**Echoing the query instead of a query index.** An integer `query_index`
column is smaller and is what a join needs. But the echoed columns are what a
consumer needs for everything else (where is this window, which strand, which
label from the BED), and they survive `drop` without a join. Both can coexist;
an optional `query_index` is an unresolved question. oxbow's current `name` =
region string fails for duplicate queries, which training sets often contain.

**A required policy, not a default.** No single out-of-bounds behavior is used
by more than a third of the tools surveyed, so any default would surprise most
users. Three of the five behaviors in the wild (truncate, `""`, drop-silently)
change the output shape without saying so. Requiring the caller to choose from
`error | pad | drop` costs one argument and removes the class of bugs that
quadrat's clip-and-zero-pad was written to avoid. Truncation is excluded
outright rather than offered as a fourth policy because its output cannot be
told from a correct one.

**`N` as the sequence pad.** It is what pyfaidx (`default_seq`), GenVarLoader
and Selene use, it is the only base that encodes to all-zero in the one-hot,
and it is a legal FASTA character, so a padded window round-trips. The
alternative, a byte outside the alphabet such as `\0`, would make padded
windows invalid as sequence and would need special handling in every
downstream string operation.

**Padding before reverse complement.** A window is a span of reference
coordinates; the strand only decides how it is read out. Padding is part of
the span, so it is placed first. Selene's ordering is the counterexample the
conformance suite tests.

**All-zero for N, not 0.25.** All-zero is the majority (tangermeme, SeqPro,
gReLU, chrombpnet, Basenji) and keeps the one-hot an integer type, which
`UInt8` tensors and 2-bit packing both need. 0.25 (kipoiseq, Selene, Basenji's
`n_uniform`) encodes a prior that belongs in the model, requires a float type,
and makes reverse complement of a one-hot no longer a pure flip. A consumer
that wants 0.25 can compute it from the all-zero columns in one line.

**Upper-casing in the one-hot, keeping case in the bytes.** Soft-masking is
information (RFC 0002 rule 4), and the ASCII form keeps it. The one-hot is a
view for models, and every model-facing tool but SeqPro upper-cases. SeqPro's
exact-byte match, which zeroes lowercase, is almost always a bug from the
user's point of view (a repeat-masked enhancer encodes as empty). A separate
mask channel is a possible future addition.

**Channels-first `[4, L]` as canonical, with `dim_names`.** PyTorch tools use
`(4, L)` and Keras/NumPy tools use `(L, 4)`; neither is going away. The
extension type's `dim_names` lets a consumer check rather than assume, and a
producer may emit either. Requiring `dim_names` is the point; `[4, L]` as the
default is a preference for the CompoSeq member projects' own loaders.

**One signal value per base, in the source's type.** This is RFC 0004's form.
pybbi and pybigtools return `float64` for everything; widening buys nothing
for data stored as `float32`, and casting an integer depth track to float
would make slicing the one place in the series that changes a type.

**Null plus two fills, rather than NaN or 0.** RFC 0001 rule 13 already
settles no-data as null with a declared fill. Out of bounds is a third state:
pybbi and pybigtools keep it separate (`missing` vs `oob`), GenVarLoader and
tangermeme collapse both to 0. Collapsing loses the ability to mask padding in
a loss. A second key keeps the distinction without a second column. Whether a
consumer can always recover which null is which is an unresolved question.

**Strand pairing as structure, not metadata.** bpnet-lite flips the track
axis on reverse-complement augmentation, which permutes tasks for any
`T ≠ 2`. Making the pairing explicit lets a producer do the swap correctly
for any number of tracks and never by accident. It is carried as a struct
rather than as a `composeq:strand_pair` key because a
consumer that lost the key would read a `-` strand row with its channels
crossed, which is exactly what RFC 0001 rule 20 forbids: Polars and DuckDB
drop field metadata on import, but a struct's children keep their names
everywhere.

**tangermeme's centering rule verbatim.** Some rule has to be chosen; this one
is in use by tangermeme, bpnet-lite and quadrat (through tangermeme). Its
asymmetry (odd windows extend right) is arbitrary but shared. Rejecting it
would mean every window built by those tools differs by one base from ours.

**Doing nothing.** Each project keeps its own slicer. The cost is the one in
the Motivation: silently different tensors for the same BED and FASTA, and no
way to feed oxbow's stream into a loader that needs batch identity.

## Prior art

Checked against source code and specifications on 2026-11-17.

- **pyfaidx.** 0-based slices and 1-based `get_seq`; silent truncation at the
  end by default, optional right-only `N` padding, negative starts wrap
  Python-style; case-preserving IUPAC complement. It underlies kipoiseq,
  Selene, tangermeme's FASTA path and quadrat, so its truncation default
  propagates into all of them. This RFC takes its complement table (rule 8)
  and its `N` pad, and forbids its truncation.
- **pysam `FastaFile.fetch` / htslib faidx.** 0-based half-open; end clamped
  silently, negative start an error, `start ≥ length` returns `""`, unknown
  contig an error. No strand.
- **oxbow.** `read_fasta(regions=)` is the only sequence reader surveyed with
  a native multi-region stream, one row per region in order, but `name` is the
  region string and noodles does no bound check. bigWig `regions=`
  concatenates clipped runs with no query marker. Its `CoordSystem` on region
  strings is the model for rule 1's labeled 1-based input.
- **pyBigWig.** Errors on `end > length`; NaN for uncovered. No batch.
- **pybbi `stackup`.** The closest precedent for "many windows → `(n, L)`
  array", with separate `missing` (0.0) and `oob` (NaN) fills and a check
  that windows share a length. Rules 3, 6 and 11 follow it.
- **pybigtools `values`.** Clips to the contig and fills the rest with `oob`;
  `uncovered=` makes the mean denominator explicit; `arr=` row-fills a caller
  buffer.
- **GenVarLoader.** Pads with `N` on either side (`padded_slice`), marks
  padded positions `ref_coord = −1`, reverse-complements sequence and reverses
  tracks on `-` rows without swapping pairs, upper-cases the reference at
  cache build (losing soft-masking), and offers ragged, right-padded and
  fixed outputs. Its `Ragged` (data plus int64 offsets) is Arrow `LargeList`
  without validity.
- **tangermeme / bpnet-lite.** The centering rule of rule 15; drops loci that
  fall off a contig; upper-cases; N all-zero, other characters an error;
  `(N, 4, L)` int8; signal NaN → 0 and past-the-end → 0. bpnet-lite's
  augmentation flips the track axis (rule 13's counterexample).
- **kipoiseq.** pyfaidx underneath (truncation), strand-aware `Interval`, N →
  0.25 and lowercase → zero, `(L, 4)` float32 with configurable axes.
- **Selene.** `pad=True` concatenates `N` around an already
  reverse-complemented core, so `-` strand padding lands at the wrong end
  (rule 9's counterexample); `pad=False` returns `""`; N → 0.25.
- **SeqPro.** `ohe` by exact byte equality, so lowercase and N are zero;
  reverse complement of a one-hot is `flip` on both axes; `pad_seqs` puts the
  odd base on the right.
- **gReLU.** genomepy underneath; upper-cases; N all-zero; `(B, 4, L)`
  float32; augmentation reverses labels along length only.
- **chrombpnet / Basenji.** Channels-last `(N, L, 4)` int8 and bool
  respectively; upper-cased; N all-zero (Basenji optionally 0.25 or sampled).
  Together with gReLU and tangermeme they set the ACGT order every tool uses.
- **Bioconductor `getSeq`.** Strand-aware, ragged `DNAStringSet`, error on
  out-of-bounds (from documentation; unverified in source).
- **quadrat `SequenceStore.window`.** pyfaidx plus tangermeme one-hot,
  channels-first; clips to the contig and zero-pads so a window keeps its
  width, all-zero when entirely outside; `end < start` an error. Its code
  comments are the clearest statement of why truncation must be forbidden.
- **ADAM `Slice`.** 0-based half-open `start`/`end` and `strand` on a slice
  record; prior art for carrying the coordinates with the slice.
- **Arrow representation tests** (pyarrow 26.0.1, Polars 2.1, DuckDB 2.0,
  DataFusion 55; Part 3): `FixedSizeList<UInt8>[L]` is accepted everywhere
  and its flattened child exports through DLPack without a copy;
  `arrow.fixed_shape_tensor` survives pyarrow, Polars and DataFusion but
  DuckDB drops the extension to `UTINYINT[4L]`; `variable_shape_tensor` has
  no pyarrow factory; a `FixedSizeList` itself is rejected by DLPack and a
  sliced one keeps its full child.

## Migration

- **oxbow.** Add the query echo to `read_fasta(regions=)` and the bigWig
  `regions=` path, replacing `name` = region string; add a required
  out-of-bounds policy and stop relying on noodles' unchecked query (an `end`
  past the contig currently truncates, and a `start` past it may read into the
  next record); add `strand` handling; emit `FixedSizeList<UInt8>[L]` or
  `LargeList<UInt8>` instead of `Utf8` for region output; add a dense signal
  path (bigtools' `values()` exists but is not exposed). These are breaking
  changes for the `regions=` output and need a version bump.
- **tangermeme / bpnet-lite.** Can consume the fixed-length output directly:
  `one_hot` with `dim_names = ["alphabet", "position"]` is their `(N, 4, L)`
  layout, and track columns flatten to `(N, T, L)`. bpnet-lite's augmentation
  should swap the `plus` and `minus` children of a strand-paired struct (rule
  13), not flip the track axis. tangermeme's `drop` becomes the `drop` policy; its NaN → 0 becomes a
  consumer-side `fill_null`.
- **quadrat.** `SequenceStore.window` should call the slice operation with
  `pad` and read `one_hot`, instead of pyfaidx plus clip-and-zero-pad. The
  observable behavior is the same except that padding past a contig is `N`
  bytes (zero in the one-hot, as today). Its pyfaidx dependency goes away.
- **GenVarLoader, kipoiseq, Selene** are not member projects. Their outputs
  map onto this RFC's forms (GenVarLoader's `Ragged` is `LargeList`); the
  differences listed under Prior art are the migration notes if they adopt it.
- **Existing data.** None; this RFC defines an operation, not a stored
  schema. Windows materialized to Parquet by the slice operation carry their
  echoed coordinates and, when set, `composeq:contigs`, so padding remains
  recoverable even though the policy itself is not stored in the file.

## Conformance

The suite provides a small FASTA (contigs of known length, with lowercase runs,
IUPAC codes and an `N` run), a bigWig with gaps, a `+`/`-` track pair, and
query tables, with expected outputs as Arrow IPC. Each fixture is run against
the sequence source and, where it applies, the signal source. It covers:

- **Contig start and end under each policy:** a window overhanging the start
  (`start < 0`), one overhanging the end, and one entirely outside. `error`
  fails; `pad` keeps the query width with `N` / `fill_oob` on the correct
  side; `drop` removes the row and keeps the others in order.
- **`-` strand with padding:** a window overhanging the contig's end, queried
  on `-`. The padding appears at the start of the slice and the remaining
  bytes are the reverse complement. The one-hot equals the flipped one-hot
  of the `+` slice.
- **Reverse complement of IUPAC and soft-masked bytes:** `acgtRYKMBVDHSWN*-`
  round-trips through rule 8 and back.
- **Centered windows:** odd and even `w` on the same query give the windows
  of rule 15; the odd window extends one base further right.
- **One-hot of N and lowercase:** `n`, `N`, `R` and padding are all-zero;
  `a` equals `A`; the `sequence` column keeps the lowercase.
- **No data versus out of bounds in signal:** a window spanning a bigWig gap
  and the contig end has nulls in both places, `composeq:fill` under the
  first and `composeq:fill_oob` under the second, and the values buffer
  re-wrapped without a bitmap exports through DLPack.
- **Strand pair:** for a strand-paired struct column, a `-` query returns the
  partner strand's reversed values in each child; for the same two tracks as
  plain columns, each column is reversed in place.
- **Duplicate queries:** the same interval three times gives three identical
  rows with identical echoed columns.
- **Mixed lengths:** two queries of different length give `LargeList<UInt8>`;
  equal lengths give `FixedSizeList<UInt8>[L]`.
- **Zero-length query:** `start == end` gives an empty slice and no error.
- **Unknown chromosome:** an error under every policy, including `drop`.
- **`end < start`:** an error.
- **Echo:** an extra query column (`name`) is present in the output, first and
  unchanged, and a query column named `sequence` is rejected.
- **1-based input:** the same queries labeled `composeq:base = "1"` give the
  same slices and the echo keeps the labels.

## What would make this a mistake

- **Nobody uses `pad` or `drop`, and `error` is what everyone wants.** Then a
  required argument is friction with no benefit and an error default was
  right. The signal to watch: wrappers that hard-code one policy.
- **The null-with-two-fills design for signal does not let consumers tell
  padding from no-data** without recomputing bounds from the echo, and they
  end up asking for a mask column anyway (see Unresolved questions 2).
- **`FixedSizeList<UInt8>` is awkward in engines** compared with `Utf8`: no
  string functions, poor display, so users cast back to strings, and the
  ragged `LargeList<UInt8>` should have been `LargeUtf8` all along.
- **Model-facing tools keep their own one-hot encoders** because they need
  float types, 0.25 for N, or a mask channel, and the derived `one_hot` is
  never consumed.
- **The centering rule is wrong for the dominant use case** (for example,
  summit-centered peaks where tools re-center on a column rather than on the
  interval midpoint), and it has to be revised after windows have been
  materialized under it.

## Unresolved questions

1. **Out-of-bounds representation.** This RFC uses RFC 0004's definition
   (its rule 11: null, with `composeq:fill_oob` written underneath). Still
   open, jointly with RFC 0004: whether out-of-bounds should instead be a
   non-null value equal to `fill_oob`.
2. **Recovering which null is which.** With both states null, a consumer can
   tell them apart only from the values buffer (if the fills differ) or from
   the echoed coordinates and `composeq:contigs`. Should `pad` also emit
   `pad_left` / `pad_right` (`Int32`) columns, or a `UInt8` mask column?
3. **`query_index`.** Whether to require, allow or omit an `Int64` column
   giving each row's position in the query table, in addition to the echo.
4. **Strand `?`.** Forward (as drafted), an error, or null output.
5. **`U` in the complement table.** Rule 8 maps `U` to `A`, which makes an RNA
   source read correctly on `-` but turns `U` into `T`-less output on a round
   trip; mapping it to itself is the alternative.
6. **Centered windows and the original interval.** Rule 15 replaces the
   echoed `start`/`end` with the window. Keeping both (for example as
   `query_start`/`query_end`) may be needed for jitter and summit workflows.
7. **Schema name.** One `slice/0.1` for both sources, or `sequence-slice` and
   `signal-slice`.
8. **The `-` strand for strand-paired signal with `drop`.** No interaction
   is expected, but the fixture should confirm it.

## Future possibilities

- **A lowercase mask channel.** A `UInt8` column `mask: FixedSizeList[L]` (1
  where the source byte was lowercase) alongside `one_hot`, so that
  soft-masking survives into the tensor path without changing the ACGT
  alphabet.
- **Ragged one-hot.** When `arrow.variable_shape_tensor` has a pyarrow
  factory and engine support, a one-hot of the `LargeList<UInt8>` form.
- **Binned signal windows.** A window summarized into `bins` cells with the
  `count, min, max, sum, sum_squares` summary struct of the cross-cutting
  conventions, so that `mean` and `mean0` are both derivable. This is pybbi's
  `bins=` and pybigtools' `summary=`, and belongs with RFC 0009.
- **Jitter.** Random shifts within `±j` of each window, as in GenVarLoader
  and bpnet-lite, as a query transformation that precedes the slice.
- **2-bit packed sequence.** tangermeme's `PackedSequence` (four bases per
  byte, N as runs) as a storage encoding for materialized ACGT windows.
- **Haplotype-aware slicing.** Applying variants to the reference before
  slicing, as GenVarLoader does, with realignment of tracks. A separate RFC.
- **Alphabets other than DNA.** Protein and RNA one-hot, with their own
  complement rules (none for protein). A non-default alphabet would be
  expressed in the data, as the tensor's `dim_names` or a differently named
  axis, or declared as a parameter out of band (RFC 0001 rule 22), not as a
  metadata key.
