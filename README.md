# GeneBerry

there are blackberries and raspberries, this one has amino acids inside it.

Minimal, hardware-agnostic computational bioinformatics.

GeneBerry is an early-stage, MIT-licensed project inspired by the simplicity of
tinygrad. The goal is to separate biological data and algorithms from the
hardware that executes them.

## Current implementation (M1)

- Byte-oriented DNA, RNA and protein sequences and record annotations.
- Record-streaming FASTA reader and writer.
- Conventional sequence-bearing GenBank reader, including feature expressions
  and qualifiers.
- Portable reference CPU backend: table-1 translation, linear ORF discovery,
  global and local pairwise affine-gap alignment with optional traceback.
- Rolling score rows and compact traceback storage.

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
No CI, native acceleration or production-scale performance claims. Biopython
is planned as an independent reference for later correctness comparisons.

## Direction

Portable scalar CPU first; native C/C++, x86 SIMD, ARM SIMD and CUDA later.
Hardware-specific features must remain optional. Optimize data movement, not
just kernel arithmetic. Preserve one consistent semantic contract for all
backends.

See [architecture and handoff](docs/architecture.md) for the exact M1 scope,
behavioral conventions, restrictions and next engineering steps.

MIT license.
