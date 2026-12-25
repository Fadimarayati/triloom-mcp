"""Strict Model Context Protocol (MCP) JSON-RPC 2.0 Stdio Server for Triloom Bio.

Implements MCP protocol version ``2025-03-26`` (backward compatible with ``2024-11-05``)
over newline-delimited JSON-RPC 2.0 stdio with zero network calls and deterministic
biophysical verification tools:

Tools
-----
1. ``compile_and_verify_construct_ir`` — Plasmid-to-mRNA ConstructIR compiler, IVT gate verifier & CEGAR synonymous repair
2. ``fold_m1psi_thermodynamics``       — Exact span-bounded m1Psi vs. canonical-U McCaskill folding & Kozak trap audit
3. ``generate_eulerian_rna_nulls``     — Wilson loop-erased random walk + BEST theorem 16-dinucleotide RNA null generator
4. ``audit_rna_lnp_comparability``     — Deterministic RNA-LNP denominator comparability & integer mass-balance witness
5. ``audit_codon_candidates``          — Multi-candidate synonymous CDS translation, CAI, GC%, UUUU & restriction QC
6. ``inspect_triloom_ecosystem``       — Live Triloom Bio GitHub & HuggingFace Hub catalog + client MCP configs
"""

from __future__ import annotations

import json
import sys
from typing import Any, Callable, Dict, List, Optional

from .biophysics import (
    audit_rna_lnp_comparability,
    eulerian_dinucleotide_shuffle,
    fold_dual_chemistry,
)
from .construct_ir import (
    RESTRICTION_ENZYMES_DNA,
    compile_and_verify_construct,
    compute_cai,
    to_dna,
    to_rna,
    translate_cds,
)

SERVER_INFO = {
    "name": "triloom-mcp",
    "version": "0.2.1",
}
PROTOCOL_VERSION = "2025-03-26"


def audit_codon_candidates(
    expected_protein: str,
    candidates: List[Dict[str, str]],
    utr5: str = "",
    utr3: str = "",
) -> Dict[str, object]:
    """Audit multiple candidate CDS sequences for exact translation, CAI, GC%, UUUU, and restriction sites."""
    exp_prot = expected_protein.strip().upper().rstrip("*")
    u5 = to_rna(utr5) if utr5.strip() else ""
    u3 = to_rna(utr3) if utr3.strip() else ""

    rows: List[Dict[str, object]] = []
    for item in candidates:
        name = str(item.get("name", "candidate"))
        raw_cds = str(item.get("cds", ""))
        try:
            cds = to_rna(raw_cds)
            if len(cds) % 3 != 0:
                raise ValueError(f"CDS length {len(cds)} not divisible by 3")
            prot = translate_cds(cds)
            has_stop = prot.endswith("*")
            prot_no_stop = prot[:-1] if has_stop else prot
            exact_match = (prot_no_stop == exp_prot) and ("*" not in prot_no_stop)
            u4_runs = sum(1 for i in range(len(cds) - 3) if cds[i : i + 4] == "UUUU")
            full_dna = to_dna(u5 + cds + u3)
            re_hits = []
            for enz, (fwd, rev) in RESTRICTION_ENZYMES_DNA.items():
                if fwd in full_dna or rev in full_dna:
                    re_hits.append(enz)
            rows.append(
                {
                    "name": name,
                    "valid_translation": exact_match,
                    "has_terminal_stop": has_stop,
                    "length_nt": len(cds),
                    "gc_fraction": round((cds.count("G") + cds.count("C")) / max(len(cds), 1), 4),
                    "human_cai": round(compute_cai(cds), 4),
                    "slippery_m1psi4_runs": u4_runs,
                    "restriction_sites_detected": re_hits,
                    "passed_hard_gates": bool(exact_match and u4_runs == 0 and len(re_hits) == 0),
                }
            )
        except Exception as exc:
            rows.append({"name": name, "valid_translation": False, "error": str(exc), "passed_hard_gates": False})

    return {
        "expected_protein_length": len(exp_prot),
        "num_candidates": len(rows),
        "num_passed": sum(1 for r in rows if r.get("passed_hard_gates")),
        "candidates": rows,
    }


def inspect_triloom_ecosystem() -> Dict[str, object]:
    """Return structured metadata for Triloom Bio's open-source GitHub & HuggingFace ecosystem."""
    return {
        "organization": "Triloom Bio LLC",
        "github_profile": "https://github.com/Fadimarayati",
        "huggingface_profile": "https://huggingface.co/fadimarayati",
        "github_repositories": [
            {"name": "triloom-mcp", "focus": "Typed MCP server & ConstructIR verifier for AI agents"},
            {"name": "triloom-psialign", "focus": "HuggingFace PreTrainedModel, PEFT LoRA/DoRA, GRPO & DPO RLVR, ONNX INT8"},
            {"name": "triloom-rnasae", "focus": "TopK & JumpReLU Sparse Autoencoders, Feature Atlas & Causal Steering"},
            {"name": "triloom-psiweave", "focus": "Differentiable 6-state m1Psi McCaskill Inside-Outside & Codon-WFA co-design"},
            {"name": "triloom-rnadversary", "focus": "Adversarial counterfactual quartets & Wilson-Eulerian RNA-FM benchmark"},
            {"name": "codon-methods-workbench", "focus": "Offline multi-model GFP/Fluc codon comparator & template QC"},
            {"name": "rna-lnp-measurement-audit", "focus": "Deterministic RNA-LNP comparability & blinded Cohen's kappa harness"},
            {"name": "triloom-utracer", "focus": "Forensic provenance tracing for unknown UTR sequences"},
            {"name": "RNAShift-CGE", "focus": "CGE apparent RNA size shifts vs. ViennaRNA structure metrics"},
        ],
        "huggingface_hub": {
            "models": [
                "fadimarayati/triloom-psialign-grpo",
                "fadimarayati/triloom-rnasae-topk",
            ],
            "datasets": [
                "fadimarayati/triloom-psialign-dataset",
                "fadimarayati/triloom-rnadversary-quartets",
                "fadimarayati/triloom-rnasae-feature-atlas",
            ],
            "spaces": [
                "fadimarayati/triloom-psialign-demo",
                "fadimarayati/triloom-rnasae-explorer",
            ],
        },
        "mcp_client_config_example": {
            "mcpServers": {
                "triloom-bio": {
                    "command": "triloom-mcp",
                    "args": [],
                }
            }
        },
    }


TOOLS: List[Dict[str, Any]] = [
    {
        "name": "compile_and_verify_construct_ir",
        "description": (
            "Compile a plasmid DNA -> mature capped/tailed mRNA ConstructIR with nucleotide-exact coordinates, "
            "run deterministic pre-manufacturing IVT verification gates (CleanCap AG +1/+2, ORF/translation, "
            "cryptic uAUG, slippery m1Psi4+ UUUU runs, cross-junction Type IIS restriction sites, poly(A) segmentation), "
            "and optionally perform deterministic synonymous CDS repair."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "utr5": {"type": "string", "description": "5' UTR nucleotide sequence (DNA or RNA)."},
                "cds": {"type": "string", "description": "Coding sequence (DNA or RNA, excluding stop cassette)."},
                "utr3": {"type": "string", "description": "3' UTR nucleotide sequence (DNA or RNA)."},
                "expected_protein": {"type": "string", "description": "Optional 1-letter amino acid sequence to verify exact translation."},
                "stop_codon": {"type": "string", "default": "UAA", "description": "Termination cassette (e.g. UAA, UGA, UAAUGA)."},
                "poly_a_tail": {"type": "string", "description": "Optional poly(A) tail (defaults to segmented A30-linker-A70)."},
                "linearization_enzyme": {"type": "string", "default": "BspQI/SapI", "description": "Type IIS linearization enzyme."},
                "auto_repair_cds": {"type": "boolean", "default": False, "description": "If true, apply deterministic synonymous codon repair for UUUU and Type IIS sites."},
            },
            "required": ["utr5", "cds", "utr3"],
        },
    },
    {
        "name": "fold_m1psi_thermodynamics",
        "description": (
            "Compare exact span-bounded McCaskill partition functions under N1-methylpseudouridine (m1Psi) "
            "vs. canonical uridine (U) thermodynamics and detect 5' UTR-Kozak-AUG occlusion traps."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "rna_seq": {"type": "string", "description": "RNA/DNA sequence (8-400 nt)."},
                "aug_start_0based": {"type": "integer", "description": "Optional 0-based index of AUG start codon for Kozak [-18:+24] accessibility audit."},
                "max_span": {"type": "integer", "default": 50, "description": "Maximum base-pair span (default 50)."},
            },
            "required": ["rna_seq"],
        },
    },
    {
        "name": "generate_eulerian_rna_nulls",
        "description": (
            "Generate exact uniform 16-dinucleotide-preserving RNA null controls via Wilson's loop-erased "
            "random walk and the BEST theorem (preserving all 16 dinucleotides and endpoints identically)."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "rna_seq": {"type": "string", "description": "Input RNA/DNA sequence."},
                "count": {"type": "integer", "default": 3, "minimum": 1, "maximum": 25},
                "seed": {"type": "integer", "default": 42},
            },
            "required": ["rna_seq"],
        },
    },
    {
        "name": "audit_rna_lnp_comparability",
        "description": (
            "Determine whether two published RNA-LNP loading measurements share a common numerical interpretation "
            "and construct an exact integer mass-balance counterexample when bulk RNA vs. particle denominators conflict."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "metric_a": {"type": "string", "enum": ["bulk_encapsulation_efficiency", "particle_occupancy", "empty_particle_fraction"]},
                "value_a": {"type": "number"},
                "assay_a": {"type": "string"},
                "metric_b": {"type": "string", "enum": ["bulk_encapsulation_efficiency", "particle_occupancy", "empty_particle_fraction"]},
                "value_b": {"type": "number"},
                "assay_b": {"type": "string"},
                "same_sample": {"type": "boolean", "default": True},
            },
            "required": ["metric_a", "value_a", "assay_a", "metric_b", "value_b", "assay_b"],
        },
    },
    {
        "name": "audit_codon_candidates",
        "description": (
            "Verify exact translation, Human CAI (Kazusa 9606), GC%, slippery m1Psi4+ runs, and cross-junction "
            "restriction sites across one or more synonymous CDS candidates."
        ),
        "inputSchema": {
            "type": "object",
            "properties": {
                "expected_protein": {"type": "string"},
                "candidates": {
                    "type": "array",
                    "items": {
                        "type": "object",
                        "properties": {
                            "name": {"type": "string"},
                            "cds": {"type": "string"},
                        },
                        "required": ["name", "cds"],
                    },
                },
                "utr5": {"type": "string", "default": ""},
                "utr3": {"type": "string", "default": ""},
            },
            "required": ["expected_protein", "candidates"],
        },
    },
    {
        "name": "inspect_triloom_ecosystem",
        "description": "List Triloom Bio's public GitHub repositories, HuggingFace Hub models/datasets/spaces, and MCP client config.",
        "inputSchema": {"type": "object", "properties": {}},
    },
]

TOOL_HANDLERS: Dict[str, Callable[..., Dict[str, object]]] = {
    "compile_and_verify_construct_ir": compile_and_verify_construct,
    "fold_m1psi_thermodynamics": fold_dual_chemistry,
    "generate_eulerian_rna_nulls": eulerian_dinucleotide_shuffle,
    "audit_rna_lnp_comparability": audit_rna_lnp_comparability,
    "audit_codon_candidates": audit_codon_candidates,
    "inspect_triloom_ecosystem": inspect_triloom_ecosystem,
}

RESOURCES: List[Dict[str, str]] = [
    {
        "uri": "triloom://catalog",
        "name": "Triloom Bio Ecosystem Catalog",
        "description": "Structured inventory of Triloom Bio GitHub repos and HuggingFace Hub models, datasets, and spaces.",
        "mimeType": "application/json",
    },
    {
        "uri": "triloom://protocols/ivt-gates",
        "name": "Pre-Manufacturing m1Psi IVT Verification Gates",
        "description": "Deterministic checklist for CleanCap AG initiation, m1Psi4+ frameshift avoidance, Type IIS linearization, and poly(A) segmentation.",
        "mimeType": "text/markdown",
    },
]

PROMPTS: List[Dict[str, Any]] = [
    {
        "name": "audit_mrna_construct",
        "description": "Structured agent workflow to compile, verify, fold under m1Psi, and repair an mRNA construct.",
        "arguments": [
            {"name": "target_name", "description": "Name of the therapeutic or reporter construct", "required": True}
        ],
    }
]


def handle_jsonrpc_message(msg: Dict[str, Any]) -> Optional[Dict[str, Any]]:
    """Process one MCP JSON-RPC 2.0 request and return the response dict (or None for notifications)."""
    method = msg.get("method")
    req_id = msg.get("id")
    params = msg.get("params") or {}

    # Notifications (no id) require no response
    if req_id is None and method and method.startswith("notifications/"):
        return None

    def _ok(result: Any) -> Dict[str, Any]:
        return {"jsonrpc": "2.0", "id": req_id, "result": result}

    def _err(code: int, message: str) -> Dict[str, Any]:
        return {"jsonrpc": "2.0", "id": req_id, "error": {"code": code, "message": message}}

    if method == "initialize":
        return _ok(
            {
                "protocolVersion": PROTOCOL_VERSION,
                "capabilities": {
                    "tools": {"listChanged": False},
                    "resources": {"subscribe": False, "listChanged": False},
                    "prompts": {"listChanged": False},
                },
                "serverInfo": SERVER_INFO,
            }
        )
    if method == "ping":
        return _ok({})
    if method == "tools/list":
        return _ok({"tools": TOOLS})
    if method == "tools/call":
        tool_name = params.get("name")
        arguments = params.get("arguments") or {}
        if tool_name not in TOOL_HANDLERS:
            return _err(-32602, f"Unknown tool: {tool_name}")
        try:
            payload = TOOL_HANDLERS[tool_name](**arguments)
            return _ok(
                {
                    "content": [{"type": "text", "text": json.dumps(payload, indent=2)}],
                    "structuredContent": payload,
                    "isError": False,
                }
            )
        except Exception as exc:
            return _ok(
                {
                    "content": [{"type": "text", "text": f"Verification error: {exc}"}],
                    "isError": True,
                }
            )
    if method == "resources/list":
        return _ok({"resources": RESOURCES})
    if method == "resources/read":
        uri = params.get("uri")
        if uri == "triloom://catalog":
            txt = json.dumps(inspect_triloom_ecosystem(), indent=2)
            return _ok({"contents": [{"uri": uri, "mimeType": "application/json", "text": txt}]})
        if uri == "triloom://protocols/ivt-gates":
            txt = (
                "# Triloom Bio Pre-Manufacturing m1Psi IVT Verification Gates\n\n"
                "1. **CleanCap AG Initiation:** +1/+2 nucleotides must begin with `AG` (preferably `AGG`).\n"
                "2. **Exact Translation:** CDS length mod 3 == 0, canonical `AUG` start, zero internal stops, 100% protein match.\n"
                "3. **Slippery m1Psi4+ Avoidance:** Zero in-CDS `UUUU` runs (Mulroney et al., Nature 2024).\n"
                "4. **Type IIS Linearization Safety:** Zero internal `BspQI`/`SapI`, `BsaI`, `BsmBI`, or `NotI` sites across 5' UTR–CDS–3' UTR.\n"
                "5. **Segmented Poly(A):** Prefer `A30-linker-A70` over unsegmented `A70+` homopolymers to limit plasmid recombination.\n"
            )
            return _ok({"contents": [{"uri": uri, "mimeType": "text/markdown", "text": txt}]})
        return _err(-32602, f"Unknown resource URI: {uri}")
    if method == "prompts/list":
        return _ok({"prompts": PROMPTS})
    if method == "prompts/get":
        name = params.get("name")
        if name == "audit_mrna_construct":
            target = (params.get("arguments") or {}).get("target_name", "mRNA construct")
            return _ok(
                {
                    "description": f"Deterministic Triloom Bio audit workflow for {target}",
                    "messages": [
                        {
                            "role": "user",
                            "content": {
                                "type": "text",
                                "text": (
                                    f"Audit {target} step-by-step:\n"
                                    "1. Call `compile_and_verify_construct_ir` to inspect coordinates and IVT counterexamples.\n"
                                    "2. If `M1PSI_SLIPPERY_U4` or Type IIS hits appear in the CDS, re-run with `auto_repair_cds=true`.\n"
                                    "3. Call `fold_m1psi_thermodynamics` around the AUG start codon to check for m1Psi Kozak occlusion traps.\n"
                                    "4. Summarize all verified coordinates, repair edits, and thermodynamic deltas."
                                ),
                            },
                        }
                    ],
                }
            )
        return _err(-32602, f"Unknown prompt: {name}")

    return _err(-32601, f"Method not found: {method}")


def run_stdio_server() -> None:
    """Serve newline-delimited MCP JSON-RPC 2.0 messages over stdin/stdout."""
    for raw_line in sys.stdin:
        line = raw_line.strip()
        if not line:
            continue
        try:
            msg = json.loads(line)
        except json.JSONDecodeError as exc:
            resp = {"jsonrpc": "2.0", "id": None, "error": {"code": -32700, "message": f"Parse error: {exc}"}}
            sys.stdout.write(json.dumps(resp) + "\n")
            sys.stdout.flush()
            continue

        resp = handle_jsonrpc_message(msg)
        if resp is not None:
            sys.stdout.write(json.dumps(resp) + "\n")
            sys.stdout.flush()


def main() -> None:
    if "--list-tools" in sys.argv:
        print(json.dumps([t["name"] for t in TOOLS], indent=2))
        return
    run_stdio_server()


if __name__ == "__main__":
    main()
