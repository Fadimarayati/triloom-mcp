# Changelog

All notable changes to **Triloom MCP** are documented in this file.

The format follows [Keep a Changelog](https://keepachangelog.com/en/1.1.0/), and this project adheres to [Semantic Versioning](https://semver.org/spec/v2.0.0.html).

## [0.2.1] - 2026-12-25

### Added
- Added academic `CITATION.cff`, semantic `CHANGELOG.md`, and top-level CI, MIT, Python 3.10+, and MCP `2025-03-26` protocol badges in `README.md`.
- Added an end-to-end live-recorded MCP JSON-RPC 2.0 agent session transcript at `examples/agent_audit_transcript.json` demonstrating handshake, tool discovery, `ConstructIR` hazard detection & CEGAR synonymous repair, dual-chemistry $\text{m}^1\Psi$/`U` McCaskill folding, and RNA–LNP comparability mass-balance witnessing.
- Added automated golden-transcript replay verification in `tests/test_triloom_mcp.py` ensuring `examples/agent_audit_transcript.json` stays 100% deterministically synchronized with the live server and `SERVER_INFO["version"] == __version__ == "0.2.1"`.

## [0.2.0] - 2026-12-16

### Added
- Strict MCP JSON-RPC 2.0 `stdio` server (`server.py`, protocol `2025-03-26`) exposing 6 deterministic scientific tools, 2 resources (`triloom://catalog`, `triloom://protocols/ivt-gates`), and the `audit_mrna_construct` prompt.
- Formal plasmid-to-mRNA `ConstructIR` compiler, IVT gate verifier, and protein-preserving CEGAR synonymous repair engine (`construct_ir.py`).
- Dual-chemistry $\text{m}^1\Psi$ vs. canonical `U` McCaskill folder, Wilson–Eulerian 16-dinucleotide RNA null generator, and RNA–LNP integer mass-balance comparability engine (`biophysics.py`).
- Live `stdio` subprocess protocol test suite and GitHub Actions CI.
