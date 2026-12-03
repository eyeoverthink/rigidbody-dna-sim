# Rigidbody DNA Crossover Simulator (`v1.0.0`)

[![CI](https://github.com/eyeoverthink/rigidbody-dna-sim/actions/workflows/ci.yml/badge.svg)](https://github.com/eyeoverthink/rigidbody-dna-sim/actions/workflows/ci.yml)
[![License: Apache-2.0](https://img.shields.io/badge/license-Apache--2.0-blue.svg)](LICENSE)

Zero-dependency deterministic 60Hz 2D circle rigidbody physics simulator (`1280×720`) paired with `256`-bp `ATGC` crossover genetics (`single-point` and `uniform`), Shannon entropy, standard NCBI 6-frame peptide translation, and a WebCrypto SHA-256 hash-chained lineage ledger.

- **Live 100% Offline Simulator:** https://eyeoverthink.github.io/rigidbody-dna-sim/
- **Repository:** https://github.com/eyeoverthink/rigidbody-dna-sim (`v1.0.0`, Apache-2.0)

## What Was Hardened (From Audited Prototype to `GREEN`)

1. **Exact Inheritance Partition (`pctA + pctB === 100.0%`):** Fixed the upstream bug where inheritance readouts could exceed `100%` (e.g., `63% A / 63% B`). `crossoverGenomes()` tracks exact per-locus provenance (`'A'`, `'B'`, `'M'`), ensuring `inheritedFromA + inheritedFromB + mutationCount === length` and `pctA + pctB === 100.0`.
2. **Deterministic Seeded Replay:** Uses `mulberry32(seed)` for reproducible initial genomes, positions, velocities, crossover cut points, and mutations.
3. **2D Elastic Impulse & Anti-Tunneling Separation:** Fixed `60Hz` timestep (`DT = 1/60`) with inverse-mass positional correction and exact restitution impulse.
4. **Honest Technical Framing & 100% Offline Static Assets:** Stripped unbacked WASM/quantum theater copy; runs purely on Canvas 2D + WebCrypto `SHA-256` with zero external requests.

## Quick Start

```bash
npm test
```

## License

Apache-2.0 — see [LICENSE](LICENSE).
