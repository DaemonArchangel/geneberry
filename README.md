# GeneBerry

there are blackberries and raspberries, this one has amino acids inside it.

Minimal, hardware-agnostic computational bioinformatics.

GeneBerry is an early-stage, MIT-licensed project inspired by the simplicity of
tinygrad. The goal is to separate biological data and algorithms from the
hardware that executes them.

## Foundation

- Byte-oriented DNA, RNA and protein sequences.
- Sequence records, feature annotations and coordinate conventions.
- Streaming FASTA and GenBank reader/writer contracts.
- Hardware-independent interfaces for ORF discovery, translation and alignment.

The current milestone defines the data model and interfaces. File parsing,
biological algorithms, native CPU/GPU kernels and scientific validation are not
implemented yet.

The foundation uses Python 3.10+ and has no runtime dependencies. Biopython is
planned as a reference implementation during the next development phase.

## Direction

Portable scalar CPU first; native C/C++, x86 SIMD, ARM SIMD and CUDA later.
Hardware-specific features must remain optional. No mandatory GPU, massive
framework or external service.

See [architecture and handoff](docs/architecture.md) for current contracts and
the next implementation milestone.

MIT license.
