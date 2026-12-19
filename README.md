# GeneBerry

there are blackberries and raspberries, this one has amino acids inside it.

Minimal, hardware-agnostic computational bioinformatics.

GeneBerry is an early-stage project inspired by the simplicity of
tinygrad. The goal is to separate biological data and algorithms from the
hardware that executes them.

## Current implementation (M2)

- Byte-oriented DNA, RNA and protein sequences and record annotations.
- Record-streaming FASTA reader and writer.
- Conventional sequence-bearing GenBank reader, including feature expressions
  and qualifiers.
- Portable reference CPU backend: translation tables 1, 2 and 11, linear ORF discovery,
  global and local pairwise affine-gap alignment with optional traceback.
- Score-only alignment with shorter-axis rows and optional one-byte-per-cell traceback.
- Ordered batch alignment, explicit backend selection and integer substitution matrices.

The package requires Python 3.10+ and has no runtime dependencies. The
reference implementation is deliberately plain Python, not hardware-optimized.

```python
from geneberry import Alphabet, ReferenceBackend, read_fasta, read_genbank

with open("records.fasta", encoding="utf-8") as source:
    for record in read_fasta(source, Alphabet.DNA):
        # Choose your alphabet explicitly for nucleotide computation.
        print(record.identifier, len(record.sequence))

with open("records.gb", encoding="utf-8") as source:
    for record in read_genbank(source):
        print(record.identifier, len(record.features))

backend = ReferenceBackend()
```

**Development status:** Code only, not yet tested or scientifically validated.
No CI, native acceleration or production-scale performance claims. The optional matrices extra loads named scoring tables from Biopython.

## Paired scoring

Given an iterable of (query, target) Sequence pairs, keep both sides together
when splitting work by payload size. The default batch result contains only
the score. Request traceback explicitly when you need an edit path.

```python
from geneberry import align_batch, paired_batches, select_backend

def scores(pairs):
    backend = select_backend("reference")
    for queries, targets in paired_batches(pairs, max_bytes=1 << 20):
        for result in align_batch(queries, targets, backend=backend):
            yield result.score
```

For protein scoring, install the optional extra with `pip install '.[matrices]'`
and pass `AlignmentOptions(matrix=SubstitutionMatrix.from_biopython("BLOSUM62"), traceback=False)`.
Choose gap costs explicitly for the intended scoring model. See the
[M2 engineering notes](docs/m2.md) for memory limits and dispatch behavior.

## Direction

Portable scalar CPU first; native C/C++, x86 SIMD, ARM SIMD and CUDA later.
Hardware-specific features must remain optional. Optimize data movement, not
just kernel arithmetic. Preserve one consistent semantic contract for all
backends.

See [architecture and handoff](docs/architecture.md) for the exact M1 scope,
behavioral conventions, restrictions and next engineering steps.

## License

GeneBerry is licensed under the [Apache License, Version 2.0](LICENSE).

The [MIT license at f2a081a](https://github.com/DaemonArchangel/geneberry/blob/f2a081a73346b9c4c267be38a4fddd0f81f38386/LICENSE) remains available for that revision.
