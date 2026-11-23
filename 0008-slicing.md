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
signal. The caller has to say what happens when a query leaves its contig
(`error`, `pad`, `drop` or `clip`); truncation the caller did not ask for is
forbidden. The operation does
nothing else: one-hot encoding of the result and centering of the queries are
transforms on the output and the input, recorded under Future possibilities.
This RFC fulfills the "Slicing" future possibility of RFC 0002.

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
   6–8. It MAY carry further columns. Coordinates are 0-based half-open (RFC
   0001 rule 3). A producer MAY accept a query table labeled 1-based closed
   (RFC 0001 rule 4) and MUST then interpret it accordingly.
   - A query with `end < start` is an error.
   - A query with `end == start` is allowed and yields an empty slice.
   - Queries MAY repeat, overlap, or appear in any order. Producers MUST NOT
     deduplicate, merge or reorder them.
   - A `strand` value of `-` requests the reverse strand (rule 8). `+`, null,
     `?` and an absent `strand` column request the forward strand: a slice of
     unknown orientation can only be the reference-orientation slice, and an
     error would make a table unusable for a few `?` rows.

2. **Source.** One of:
   - a **sequence source**: a table in RFC 0002's Sequence schema, where
     `name` is the contig name a query's `chrom` refers to and `sequence`'s
     length is the contig length; or
   - a **signal source**: a table or file in RFC 0004's signal schema, with
     one or more tracks, and a contig list with lengths (a side channel such
     as `chrom_sizes`, RFC 0001 rule 16, or the file's own header).

   A `chrom` that names no contig of the source is an error under every
   out-of-bounds policy.

3. **Out-of-bounds policy.** The caller MUST choose one of `error`, `pad`,
   `drop` or `clip`. Producers MUST NOT supply a default. A query is **out of bounds**
   when `start < 0` or `end > length(chrom)`. A negative `start` is handled
   exactly like an `end` past the contig, on the other side.
   - `error`: the operation fails on the first out-of-bounds query.
   - `pad`: the slice keeps its full query width `end − start`. Positions
     outside the contig are filled: with the byte `N` (0x4E) for sequence,
     and with the out-of-bounds fill for signal (rule 11). A query entirely
     outside the contig is allowed and is all padding.
   - `drop`: out-of-bounds queries produce no output row. The remaining rows
     keep query order.
   - `clip`: the slice is the part of the query inside the contig. The row
     keeps the query's columns (rule 4), so a consumer places the slice at
     `max(start, 0)` and reads its width from its length. A query entirely
     outside the contig yields an empty slice. The output is ragged (rule 6)
     unless the clipped lengths happen to agree.

   Producers MUST NOT truncate a slice under any other policy.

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
     reverse complement (rule 9). Under `clip`, the slice is the in-contig
     part of the query, reverse complemented as a whole.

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
   complement, so soft-masking survives. Every other byte (`U`, `*`, `-`,
   `.`, and anything outside the table) maps to itself: RFC 0002 rule 3 keeps
   `U` as written rather than reading it as `T`, and a complement that turned
   `U` into `A` on one strand would be inconsistent with that.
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
    Several tracks use RFC 0004 rule 17's struct layout, since they share the
    window: column-major, one struct column `values` whose fields are the
    tracks, or track-major, one struct column per track whose single field is
    `values`. This RFC adds nothing to that form beyond
    rules 11–13. When the query windows differ in length the slice is RFC
    0004's ragged shape, `LargeList<T>` (its rule 9), chosen under the same
    conditions as the ragged sequence form in rule 6.

11. **No data and out of bounds.** A position inside the contig with no value
    in the source is null (RFC 0001 rule 12); a position outside the contig,
    present only under `pad`, is also null. Producers SHOULD set
    `composeq:fill` and `composeq:fill_oob` on every track column they emit,
    to say what each kind of null stands for; a consumer writes those fills
    in at tensor hand-off (RFC 0001 rule 12, RFC 0004 rule 11). The two fills
    MAY be equal. For an integer `T` there is no NaN, so both fills are
    integers; which is the producer's suggestion and the consumer's choice. A consumer that needs to know which null is
    padding and which is no data has what it needs in the row: the echoed
    `start` and `end` and the contig length bound the padding exactly, so no mask or pad-width column is defined. The same
    holds for a row's position in the query table, which the echo and query
    order already give.

12. **Reversal.** For a `-` strand query, each track's values are reversed
    along position. Values are not negated or otherwise transformed.

13. **Strand-paired tracks.** That two tracks are the `+` and `-` strands of
    one measurement is a fact a consumer needs in order to read a `-` strand
    row correctly, so it is carried in the data (RFC 0001 rule 16), not in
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

### Metadata

14. The output schema SHOULD set `composeq:schema` to `slice/0.1` (RFC 0001
    rule 16). This RFC
    defines no metadata key of its own. The out-of-bounds policy in force is
    a parameter of the operation and is reported out of band (RFC 0001 rule
    16); its effect is already in the data: under `pad` every window has its
    query width and padded positions are `N` bytes or nulls over
    `composeq:fill_oob`, under `drop` the dropped rows are absent, and under
    `clip` a slice is shorter than its query by what lay outside. A
    producer SHOULD expose the policy through the same side channel as other
    parameters it was run with.

### Tensor hand-off

15. The fixed-length forms are laid out so that a consumer can export them to
    a tensor without copying: the child values buffer of a
    `FixedSizeList<T>[L]` column with `N` rows is a contiguous `(N, L)` array
    of `T`, and each child of a strand-paired struct (rule 13) is its own
    `(N, L)` array. Consumers MUST
    take the child through the array's offset (`flatten()` in pyarrow), not
    the raw child, because a sliced array keeps the full child buffer. For
    signal columns the consumer first writes the fills of rule 11 into the
    null slots, in place when it owns the buffer, and then drops the validity
    bitmap (RFC 0001 rule 12). This is not a requirement on producers beyond
    rules 6, 10 and 11.

## Rationale and alternatives

**Echoing the query instead of a query index.** An integer `query_index`
column is smaller and is what a join needs. But the echoed columns are what a
consumer needs for everything else (where is this window, which strand, which
label from the BED), and they survive `drop` without a join. Both can coexist;
an optional `query_index` is not needed (rule 11). oxbow's current `name` =
region string fails for duplicate queries, which training sets often contain.

**A required policy, not a default.** No single out-of-bounds behavior is used
by more than a third of the tools surveyed, so any default would surprise most
users. Three of the five behaviors in the wild (truncate, `""`, drop-silently)
change the output shape without saying so. Requiring the caller to choose from
`error | pad | drop | clip` costs one argument and removes the class of bugs
that quadrat's clip-and-zero-pad was written to avoid. `clip` is a policy
rather than an excluded truncation because the echo makes its output
tellable: the row keeps the query it answers, and its length says how much of
that query lay inside the contig. What the RFC forbids is clipping the caller
did not ask for, the silent kind that breaks a fixed batch or shifts sequence
against signal. A genome browser wants `clip`: a view that hangs off the end
of a chromosome shows the bases that exist, which is also what `samtools
faidx` and pysam do.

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

**One-hot and centering moved out of the operation.** An earlier draft had a
one-hot column and a centered-window option as rules. Both are transforms,
one on the output (an encoding of a sequence column, which applies to any
sequence column) and one on the input (a rewrite of the query table), and
neither changes what slicing does. Keeping them as rules coupled three
operations and lost the original interval under centering. Their decisions
are recorded under Future possibilities so they are not re-argued.

**One signal value per base, in the source's type.** This is RFC 0004's form.
pybbi and pybigtools return `float64` for everything; widening buys nothing
for data stored as `float32`, and casting an integer depth track to float
would make slicing the one place in the series that changes a type.

**Null plus two fills, rather than NaN or 0.** RFC 0001 rule 12 already
settles no-data as null, with a declared fill the consumer applies. Out of bounds is a third state:
pybbi and pybigtools keep it separate (`missing` vs `oob`), GenVarLoader and
tangermeme collapse both to 0. Collapsing loses the ability to mask padding in
a loss. A second key keeps the distinction without a second column. Whether a
consumer can always recover which null is which is answered in rule 11.

**Strand pairing as structure, not metadata.** bpnet-lite flips the track
axis on reverse-complement augmentation, which permutes tasks for any
`T ≠ 2`. Making the pairing explicit lets a producer do the swap correctly
for any number of tracks and never by accident. It is carried as a struct
rather than as a `composeq:strand_pair` key because a
consumer that lost the key would read a `-` strand row with its channels
crossed, which is exactly what RFC 0001 rule 16 forbids: Polars and DuckDB
drop field metadata on import, but a struct's children keep their names
everywhere.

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
- **tangermeme / bpnet-lite.** The centering convention recorded under Future
  possibilities; drops loci that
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
  DataFusion 55): `FixedSizeList<UInt8>[L]` is accepted everywhere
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
  the `sequence` bytes one-hot encode to their `(N, 4, L)` layout (the
  encoding is recorded under Future possibilities), and track columns flatten
  to `(N, T, L)`. bpnet-lite's augmentation
  should swap the `plus` and `minus` children of a strand-paired struct (rule
  13), not flip the track axis. tangermeme's `drop` becomes the `drop` policy; its NaN → 0 becomes a
  consumer-side `fill_null`.
- **quadrat.** `SequenceStore.window` should call the slice operation with
  `pad` and one-hot encode the bytes, instead of pyfaidx plus clip-and-zero-pad. The
  observable behavior is the same except that padding past a contig is `N`
  bytes (zero in the one-hot, as today). Its pyfaidx dependency goes away.
- **GenVarLoader, kipoiseq, Selene** are not member projects. Their outputs
  map onto this RFC's forms (GenVarLoader's `Ragged` is `LargeList`); the
  differences listed under Prior art are the migration notes if they adopt it.
- **Existing data.** None; this RFC defines an operation, not a stored
  schema. Windows materialized to Parquet by the slice operation carry their
  echoed coordinates, so padding remains recoverable with the contig lengths
  even though the policy itself is not stored in the file.

## Conformance

The suite provides a small FASTA (contigs of known length, with lowercase runs,
IUPAC codes and an `N` run), a bigWig with gaps, a `+`/`-` track pair, and
query tables, with expected outputs as Arrow IPC. Each fixture is run against
the sequence source and, where it applies, the signal source. It covers:

- **Contig start and end under each policy:** a window overhanging the start
  (`start < 0`), one overhanging the end, and one entirely outside. `error`
  fails; `pad` keeps the query width with `N` / `fill_oob` on the correct
  side; `drop` removes the row and keeps the others in order; `clip` keeps
  the row with its query echoed and the in-contig bytes, and an empty slice
  for the window entirely outside.
- **`-` strand with padding:** a window overhanging the contig's end, queried
  on `-`. The padding appears at the start of the slice and the remaining
  bytes are the reverse complement of the `+` slice.
- **Reverse complement of IUPAC and soft-masked bytes:** `acgtRYKMBVDHSWN*-`
  round-trips through rule 8 and back.
- **No data versus out of bounds in signal:** a window spanning a bigWig gap
  and the contig end has nulls in both places; `composeq:fill` names the fill
  for the first and `composeq:fill_oob` for the second, and after the consumer
  writes them in and drops the bitmap the values buffer exports through
  DLPack.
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
  end up asking for a mask column anyway, which rule 11 declined.
- **`FixedSizeList<UInt8>` is awkward in engines** compared with `Utf8`: no
  string functions, poor display, so users cast back to strings, and the
  ragged `LargeList<UInt8>` should have been `LargeUtf8` all along.
- **Model-facing tools keep their own one-hot encoders** because they need
  float types, 0.25 for N, or a mask channel, and the one-hot encoding
  recorded here is never consumed.

## Unresolved questions

1. **Out-of-bounds representation.** This RFC uses RFC 0004's definition
   (its rule 11: null, with `composeq:fill_oob` naming the fill). Still open,
   jointly with RFC 0004: whether out-of-bounds should instead be a non-null
   value equal to `fill_oob`, and how a consumer tells the two kinds of null
   apart without the contig length (RFC 0004's unresolved question on this).
2. **Schema name.** One `slice/0.1` for both sources, or `sequence-slice` and
   `signal-slice`.

## Future possibilities

- **One-hot encoding** of a sequence column, as a derived view (RFC 0001, Scope) that applies to any sequence column and not only to slices, which
  is why it is not a rule of this operation. An earlier draft specified it
  here; the decisions it made are worth keeping when it is specified: a
  column `one_hot` of the canonical extension type `arrow.fixed_shape_tensor`
  with value type `UInt8`, shape `[4, L]` and `dim_names = ["alphabet",
  "position"]`; the alphabet fixed as `ACGT` so no metadata is needed to read
  it; lowercase upper-cased first; `N`, every IUPAC code, `*`, `-`, `.`,
  padding and any other byte as an all-zero column, never 0.25 (the
  majority: tangermeme, SeqPro, gReLU, chrombpnet); the transposed `[L, 4]`
  allowed with `dim_names` saying so, and consumers reading `dim_names`
  rather than assuming an axis order; and the invariant that the one-hot of
  a reverse-complemented window equals the flipped one-hot. A ragged one-hot
  waits on `arrow.variable_shape_tensor`.
- **Centered windows.** Building fixed-width windows around each query's
  midpoint is a transform on the query table, not on the slice: the caller
  replaces each `[start, end)` with the window and keeps the original bounds
  in further columns if it wants them, which the echo (rule 4) then carries
  through. An earlier draft made it an option of this operation, which lost
  the original interval. When a convention is needed, tangermeme's is the
  one in use: `mid = start + (end − start) // 2`, window
  `[mid − w // 2, mid + w // 2 + w % 2)`, an odd `w` extending one base
  further right.
- **A lowercase mask channel.** A `UInt8` column `mask: FixedSizeList[L]` (1
  where the source byte was lowercase) alongside `one_hot`, so that
  soft-masking survives into the tensor path without changing the ACGT
  alphabet.
- **Binned signal windows.** A window summarized into `bins` cells with the
  UCSC summary of RFC 0009 (`bases_covered, min, max, sum, sum_squares,
  nan_count`), so that `mean` and `mean0` are both derivable. This is pybbi's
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
  axis, or declared as a parameter out of band (RFC 0001 rule 16), not as a
  metadata key.
