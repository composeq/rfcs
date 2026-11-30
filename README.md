# CompoSeq RFCs

Proposals that change what a CompoSeq schema, kernel or query means. The
process is described in [GOVERNANCE.md §5](../org/GOVERNANCE.md#5-the-rfc-process).
New RFCs start from [0000-template.md](0000-template.md).

The first series is numbered in reading order: each RFC can cite the ones
before it. Numbers are assigned when an RFC is drafted, not when it is
accepted.

| RFC | Title | Type | Status |
| --- | --- | --- | --- |
| [0001](0001-conventions.md) | Conventions shared by CompoSeq schemas | Schema | Draft |
| [0002](0002-sequence-schema.md) | Arrow schema for nucleotide sequence records (FASTA/FASTQ) | Schema | Draft |
| [0003](0003-interval-schema.md) | Arrow schema for genomic intervals (BED-like records) | Schema | Draft |
| [0004](0004-signal-schema.md) | Arrow schemas for genomic signal (bigWig/bedGraph-like tracks) | Schema | Draft |
| [0005](0005-variant-schema.md) | Arrow schema for variant calls (VCF/BCF) | Schema | Draft |
| [0006](0006-alignment-schema.md) | Arrow schema for sequence alignments (SAM/BAM/CRAM) | Schema | Draft |
| [0007](0007-feature-annotation-schema.md) | Arrow schema for feature annotations (GFF3/GTF) | Schema | Draft |
| [0008](0008-rasterization.md) | Rasterization, resampling and slicing: aggregating intervals, re-binning a raster, or slicing sequence and signal, over grids laid on zones (the contigs or a table) | Kernel semantics | Draft |
| [0009](0009-slicing.md) | Slicing: subsetting a raster at many intervals. Folded into 0008 | Kernel semantics | Rejected |

Every RFC in the series is a Draft, except 0009, which was folded into 0008.
RFCs 0001–0004 and 0008 had a second review pass for consistency on
2026-11-30. Each schema RFC opens with the essential type it describes and
treats the file formats as mappings onto it; each kernel RFC defines one
operation, with transforms on its input or output left to the caller. The
choices an author is least sure of are listed under "Unresolved questions";
"(TBD)" in the text marks a fact about a format still to be verified.

## Markdown formatting

```sh
uvx --with mdformat-gfm --with mdformat-frontmatter mdformat --wrap 80 --number {files}
```

