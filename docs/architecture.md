# GeneBerry — M1 architecture and handoff

## Status

M0 established the data model and protocols. M1 implements streaming
format readers and the initial scalar `ReferenceBackend`. No tests, CI,
package builds, import checks or benchmarks have been run. The API and
algorithm semantics are provisional until the validation phase.

M1 uses Python 3.10+ and only the standard library at runtime. Setuptools
is a build-time dependency. Biopython remains an intended independent
reference/optional adapter, not a required runtime package.

## Boundaries

- **Representation:** `sequence.py` stores immutable uppercase ASCII bytes.
  Explicit alphabets accept IUPAC ambiguity symbols and exclude alignment gaps.
  Read-only memoryviews are the starting point for future native bindings.
- **Records:** `record.py` carries record metadata, feature location
  expressions and repeated qualifiers. It is not a complete INSDC data model.
- **I/O:** `fasta.py` and `genbank.py` provide record-at-a-time reading.
  They accept caller-owned text streams and never open or close the stream.
  Memory is bounded by the current record, not necessarily by a fixed chunk
  size: a chromosome-sized record still requires chromosome-sized storage.
- **Contracts:** `translation.py`, `alignment.py`, `backend.py` describe
  requests, results and execution. Backends receive sequences, not files.
- **Reference execution:** `backends/reference.py` implements the contract
  by delegating to the scalar nucleotide and pairwise alignment modules.
  Dispatch, native bindings and accelerated devices do not exist yet.

## File semantics

### FASTA

- A line beginning with '>' starts a record. First whitespace-delimited token
  is the identifier; the remainder is the description. Blank lines and
  whitespace inside sequence lines are ignored.
- The caller chooses the alphabet; the default is UNKNOWN rather than
  guessing whether the sequence is nucleotide or protein.
- Records with empty sequence bodies are accepted. A missing identifier,
  sequence before a header, invalid symbol or non-ASCII sequence is rejected
  using ParseError. Comment dialects and gapped alignment FASTA are unsupported.
- The FASTA writer emits identifier, description and configurable wrapped
  sequence lines. It intentionally does not serialize record annotations.

### GenBank

- Conventional LOCUS/FEATURES/ORIGIN records terminated by '//'; a conventional
  LOCUS name, integer length, and bp/aa unit are required.
- ORIGIN offsets and declared sequence length must agree. VERSION's first
  token supplies the identifier, falling back to ACCESSION then LOCUS.
- Header fields are retained as ordered key/value pairs with continuation
  lines joined. Feature keys, location expressions and repeated qualifiers
  are retained, with formatting whitespace normalized and doubled qualifier
  quotes decoded. Valueless qualifiers are represented with None.
- GenBank location strings are not compute spans. Compound, remote and
  fuzzy locations remain unresolved expressions.
- The sequence alphabet is based on the actual encoding: aa is protein;
  nucleotide sequence containing U is RNA, otherwise DNA. Molecule-type
  metadata is retained independently because GenBank can encode RNA in the
  DNA alphabet. Mixed T/U nucleotide sequences are rejected.
- Assembly-only records without an ORIGIN, remote materialization, unusual
  flatfile dialects, full INSDC validation and lossless round-trip GenBank
  writing are not supported in M1.

Format background: https://www.ncbi.nlm.nih.gov/genbank/samplerecord/

## Compute semantics

Coordinates are zero-based, half-open, and refer to original input
sequences, including reverse-strand ORFs.

### Translation and ORFs

- Require an explicitly DNA/RNA-labelled sequence. RNA U is normalized to T
  for table lookup. M1 implements only NCBI table 1; other tables raise
  NotImplementedError rather than substituting another genetic code.
- Frame offset is 0, 1 or 2. Ambiguous codons translate to the unanimous
  amino acid if all their concrete interpretations agree, otherwise X.
  Definite stops translate to '*'. Literal translation preserves ordinary
  amino acids for alternative start codons; it is not CDS translation.
- An incomplete trailing codon is an error by default; allow_partial=True
  explicitly drops its incomplete bases.
- ORF discovery enumerates every exact ATG start to the next definite
  in-frame stop. alternative_starts=True additionally allows exact CTG/TTG
  starts. Ambiguous starts are not treated as definite starts.
- Results are grouped by requested strand, then oriented frame, then
  oriented start coordinate. Reverse-strand spans map to forward input
  coordinates. The terminal stop, if present, is included in the span and
  counted toward min_length_nt.
- include_partial=True also emits incomplete ORFs from known starts to the
  last complete codon; a leading startless span is permitted only in the
  initial frame segment when that segment has no detected start. A leading
  stop alone does not produce an ORF. No trailing incomplete codon is included.
- This is a linear ORF scan, not gene annotation, splice resolution,
  circular ORF detection or annotated-CDS prediction.

Genetic code table reference:
https://www.ncbi.nlm.nih.gov/Taxonomy/Utils/wprintgc.cgi

### Pairwise alignment

- Integer equality/mismatch scores and affine gaps. A gap of length k costs
  gap_open + (k - 1) * gap_extend, subtracted from the alignment score.
  Adjacent opposite-direction gaps are allowed and charged as separate runs.
- Global alignment consumes both full sequences, including leading/trailing
  gaps. Local alignment can start/end anywhere and returns score zero with
  an empty path if there is no positive-scoring alignment.
- A known alphabet mismatch is rejected. UNKNOWN allows literal comparisons;
  ambiguous symbols are matched literally, not probabilistically.
- INSERTION consumes query only, DELETION consumes target only. Traceback
  paths store run-length edit operations and source spans.
- Tie priority is symbol pair, insertion, deletion. Local endpoints with
  equal scores retain the first in row-major scan order. Later backends
  must either reproduce this or clearly document their tie policy.
- For query length n and target length m, the current DP uses O(n*m) time and
  O(m) score-row memory. Traceback adds exactly three predecessor bytes per
  matrix cell, plus output path and Python object overhead; score-only mode
  omits the predecessor matrix. The reference backend defaults to a
  configurable 10,000,000-cell traceback limit to avoid accidental large
  allocations. This is a development guard, not a validated safe limit.
- Python integers avoid fixed-width overflow in this implementation.
  Substitution matrices, semiglobal alignment, banding, batching, native
  SIMD and GPU kernels remain deferred. No whole-genome scale claims.

## Architecture direction

The tinygrad-like goal is a small, consistent compute API with concrete
execution backends, not a speculative general-purpose compiler. Let measured
workloads justify each abstraction.

1. Keep parsers, record metadata, sequence storage and numeric kernels
   separate.
2. Add a compact batch buffer with offsets/lengths when native and device
   kernels need it, rather than repeatedly converting Python objects.
3. Standardize semantics and eventually compare native/device results to
   the scalar reference and independent implementations.
4. Add a portable native scalar backend before architecture-specific
   specialization. Dispatch SIMD based on actual availability; preserve
   the scalar fallback. Evaluate AVX2 and ARM NEON first, then CUDA for
   sufficiently large batches, including transfer and launch costs.
5. Measure end-to-end throughput, memory traffic, peak memory, latency,
   energy/work and correctness, separately from isolated kernel throughput.

## Subsequent milestones

- M2: expand and refine format/compute semantics, add an explicit batch
  representation and backend selection as justified by use cases. Add
  additional translation tables and scoring models only with a defined
  source and semantics.
- When authorized: formal correctness tests with synthetic/benign inputs and
  Biopython/other independent software as reference, followed by profiling.
- Native C/C++ scalar code and hardware specialization after contracts are
  stable and correctness is established.

No commercial application, GUI, CI pipeline, external service or mandatory
GPU is part of the current work. The MIT-licensed engine is not yet validated
scientific software.
