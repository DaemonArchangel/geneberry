# GeneBerry — M0 architecture and handoff

## Status

Foundation only. The package contains immutable sequence and result types,
record I/O protocols and a compute backend protocol. No actual FASTA/GenBank
reader, translation/ORF algorithm, alignment algorithm, CPU backend, native
extension or GPU kernels exist yet. No tests, CI, builds or benchmarks have
been performed in M0. The interfaces are provisional.

## Boundaries

- **Representation:** `sequence.py` stores uppercase ASCII bytes using explicit
  alphabet labels. It accepts IUPAC ambiguity symbols, does not infer the
  alphabet and excludes alignment gaps. Read-only memoryviews are suitable for
  future native bindings; compact encodings are intentionally deferred.
- **Records:** `record.py` carries record metadata and raw GenBank feature
  location expressions, with repeated qualifiers preserved. It does not claim
  to provide a complete GenBank object or lossless round-trip serialization.
- **I/O:** `formats.py` defines streaming text readers and writers. Streams
  belong to callers. Concrete parsers will be independent of the compute core.
- **Computation:** `translation.py` and `alignment.py` describe requests and
  results; `backend.py` defines the execution contract. A backend receives
  sequences, not file paths or a third-party sequence object.
- **Packaging:** Python 3.10+, standard library only at runtime. Setuptools is
  a build-time dependency. The public API is not stable until validated.

## Semantic conventions

- Coordinates within the compute layer are zero-based, half-open, on the
  original forward sequence, including results from reverse-strand ORFs.
  GenBank location strings are untouched format-specific expressions, not spans.
- Biological sequence data is ungapped; alignment paths carry insertions and
  deletions separately. An insertion consumes query symbols, a deletion
  consumes target symbols.
- Affine gap cost for length k is open + (k - 1) * extend, subtracted from
  the alignment score. Alignment scores are Python integers; later native
  implementations need explicit overflow and precision policies.
- ORF options distinguish strands, translation table and minimum length.
  Complete ORFs include the terminal stop codon in the span.
- Translation table identifiers are NCBI identifiers, not a guarantee that
  every table is supported. Ambiguous codons, partial codons, alternative
  starts, ORF enumeration/order and alignment tie-breaking must be specified
  during reference implementation before optimized kernels are attempted.
- Results must not be silently approximated or hardware-dependent.

## Implementation order

1. Add streaming FASTA and GenBank parsers. Establish how alphabet selection,
   feature locations, failures and record metadata are represented. Use
   Biopython as an optional reference/adapter as appropriate.
2. Implement a reference CPU backend for translation, ORFs and pairwise
   alignment; settle the remaining semantic rules.
3. Once behavior is established, add correctness checks against known
   reference outputs and benign/synthetic datasets before relying on results.
4. Introduce portable native computation after the contract stabilizes.
   Optimize scalar CPU, x86 SIMD, ARM SIMD, then CUDA where batching justifies
   transfer and launch overhead. Additional architectures should be optional.

## Non-goals in M0

No hardware-dependent code, CI, testing suite, CLI, GUI, commercial application,
advanced protein modelling, automatic device discovery, or general-purpose
compiler/runtime. Keep the code small; introduce abstractions only when a
concrete implementation requires them.

The MIT-licensed engine is separate from any future commercial
application. It is currently a development foundation, not validated
scientific software.
