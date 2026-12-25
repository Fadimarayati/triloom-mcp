# Triloom MCP

[![CI](https://github.com/Fadimarayati/triloom-mcp/actions/workflows/ci.yml/badge.svg)](https://github.com/Fadimarayati/triloom-mcp/actions/workflows/ci.yml)
[![License: MIT](https://img.shields.io/badge/License-MIT-green.svg)](LICENSE)
[![Python 3.10+](https://img.shields.io/badge/python-3.10+-blue.svg)](https://www.python.org/downloads/)
[![MCP 2025-03-26](https://img.shields.io/badge/MCP-2025--03--26-purple.svg)](https://modelcontextprotocol.io/)

**Typed Model Context Protocol (MCP) Server & Formal `ConstructIR` Verifier Exposing Deterministic mRNA Biophysics, $m^1\Psi$ Thermodynamics, Wilson–Eulerian RNA Nulls, and RNA–LNP Metrology to Frontier AI Agents**

*Developed by [Triloom Bio LLC](https://github.com/Fadimarayati)*

---

## Why Deterministic Scientific MCP Servers Matter

General-purpose LLM agents frequently hallucinate DNA coordinates, miss 1-nt cross-junction Type IIS restriction scars (`BspQI`/`SapI`, `BsaI`), emit slippery $\text{m}^1\Psi_{4+}$ (`UUUU`) $+1$ frameshift runs, overlook $\text{U} \to \text{m}^1\Psi$ 5'-Kozak occlusion traps, or conflate bulk RiboGreen encapsulation percentages with single-particle LNP occupancy.

**Triloom MCP** (`triloom-mcp`) connects Claude Desktop, Cursor, Antigravity, Gemini CLI, and Codex directly to **zero-hallucination, deterministic Python verification engines** over strict **MCP JSON-RPC 2.0 (`stdio`, protocol `2025-03-26`)**—requiring only `numpy` and the Python standard library.

---

## Exposed MCP Tools, Resources & Prompts

### Tools (6 Deterministic Verifiers)

| Tool Name | Scientific Engine | Deterministic Guarantees & Outputs |
| :--- | :--- | :--- |
| **`compile_and_verify_construct_ir`** | Formal `ConstructIR` Compiler & CEGAR Repair | Maps plasmid DNA (`T7 -> 5' UTR -> CDS -> Stop -> 3' UTR -> Poly(A) -> Runoff Cut`) to mature mRNA with nucleotide-exact coordinates; emits typed counterexample traces (`CLEANCAP_AG_INIT`, `CDS_INTERNAL_STOP`, `UTR5_CRYPTIC_UAUG`, `M1PSI_SLIPPERY_U4`, `RESTRICTION_SITE_*`, `POLYA_UNSEGMENTED_RECOMBINATION`); optional `auto_repair_cds=true` performs protein-preserving synonymous repair. |
| **`fold_m1psi_thermodynamics`** | Dual-Chemistry McCaskill Partition Function | Computes exact span-bounded $\Delta G_{\text{ens}}$ and marginal unpaired probabilities under both $\text{m}^1\Psi$ and canonical `U`, flagging 5' UTR–Kozak–`AUG` chemistry-mismatch occlusion traps. |
| **`generate_eulerian_rna_nulls`** | Wilson's Loop-Erased Random Walk + BEST Theorem | Samples strictly uniform 16-dinucleotide-preserving RNA null controls ($\|\Delta\phi\|_2 = 0$) with verified endpoint preservation. |
| **`audit_rna_lnp_comparability`** | RNA–LNP Metrology Engine | Decides whether two published RNA–LNP loading claims share a valid numerical interpretation (`Different quantities`, `Conditional comparison`, `Directly comparable`) and builds an exact integer mass-balance counterexample witness when denominators conflict. |
| **`audit_codon_candidates`** | Multi-Candidate CDS QC | Checks exact translation, Human CAI (Kazusa 9606), GC%, slippery `UUUU` counts, and cross-junction restriction sites across candidate lists. |
| **`inspect_triloom_ecosystem`** | Portfolio & Client Config Registry | Returns structured links to Triloom Bio's GitHub & Hugging Face Hub assets plus client MCP configs. |

### Resources & Prompts
* **Resources:** `triloom://catalog` (JSON ecosystem manifest) and `triloom://protocols/ivt-gates` (pre-manufacturing $\text{m}^1\Psi$ IVT verification rules).
* **Prompts:** `audit_mrna_construct` (multi-step agent verification & synonymous repair playbook).

---

## Quickstart & Client Configuration

### 1. Install & Verify Live JSON-RPC Subprocess Protocol

```bash
pip install -e ".[dev]"
pytest -v
triloom-mcp --list-tools
```

### 2. Connect to Claude Desktop / Cursor / Antigravity / Gemini CLI

Add to your MCP server configuration (`mcp_config.json` / `claude_desktop_config.json`):

```json
{
  "mcpServers": {
    "triloom-bio": {
      "command": "triloom-mcp",
      "args": []
    }
  }
}
```

---

## Repository Structure

```text
src/triloom_mcp/
  construct_ir.py            Formal plasmid-to-mRNA ConstructIR compiler, verifier & synonymous repair
  biophysics.py              m1Psi/U McCaskill folder, Wilson-Eulerian shuffler & RNA-LNP witness
  server.py                  Strict MCP JSON-RPC 2.0 stdio server (tools, resources, prompts)
examples/
  agent_audit_transcript.json Live-recorded MCP JSON-RPC 2.0 audit & repair session (CI-verified)
tests/test_triloom_mcp.py    Live stdio subprocess protocol handshake + verifier invariant tests
.github/workflows/ci.yml     GitHub Actions CI
```

## Citation

If you use **Triloom MCP** in your research or agentic bioinformatics pipelines, please cite via [`CITATION.cff`](CITATION.cff):

```bibtex
@software{marayati2026triloom_mcp,
  author  = {Marayati, Bahjat Fadi},
  title   = {Triloom MCP: Typed Model Context Protocol Server and Formal ConstructIR Verifier for Deterministic mRNA Biophysics},
  year    = {2026},
  version = {0.2.1},
  url     = {https://github.com/Fadimarayati/triloom-mcp}
}
```

## License

MIT License — Copyright (c) 2026 Triloom Bio LLC / Bahjat Fadi Marayati, Ph.D.
