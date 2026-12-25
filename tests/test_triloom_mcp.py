"""End-to-end JSON-RPC 2.0 subprocess protocol tests and deterministic biophysical verification tests."""

from __future__ import annotations

import json
import os
import subprocess
import sys
from collections import Counter
from pathlib import Path

from triloom_mcp import (
    __version__,
    audit_rna_lnp_comparability,
    compile_and_verify_construct,
    eulerian_dinucleotide_shuffle,
    fold_dual_chemistry,
    handle_jsonrpc_message,
    translate_cds,
)
from triloom_mcp.server import SERVER_INFO

HBA1_UTR5 = "AGGACUCUUCUGGUCCCCACAGACUCAGAGAGAACCCACC"
HBB_UTR3 = "GCUCGCUUUCUUGCUGUCCAAUUUCUAUUAAAGGUUCC"


def test_construct_ir_detects_hazards_and_auto_repairs_preserving_protein() -> None:
    # Deliberately embed: (1) slippery UUUU (Phe-Leu: UUUUUU), (2) internal BsaI (GGUCUC: Gly-Leu)
    # and check CleanCap AG failure when utr5 doesn't start with AG
    bad_cds = "AUGUUUUUUGGUCUCGACGAGACCGCG"  # M-F-F-G-L-D-E-T-A (contains UUUU, BsaI fwd GGUCUC & rev GAGACC)
    orig_prot = translate_cds(bad_cds)

    res = compile_and_verify_construct(
        utr5="GGG" + HBA1_UTR5[3:],
        cds=bad_cds,
        utr3=HBB_UTR3,
        expected_protein=orig_prot,
        auto_repair_cds=False,
    )
    assert not res["passed_all_error_gates"]
    rule_ids = {c["rule_id"] for c in res["counterexamples"]}
    assert "CLEANCAP_AG_INIT" in rule_ids
    assert "M1PSI_SLIPPERY_U4" in rule_ids
    assert "RESTRICTION_SITE_BSAI" in rule_ids

    # Now fix CleanCap AG and run deterministic CEGAR synonymous repair on the CDS
    repaired = compile_and_verify_construct(
        utr5=HBA1_UTR5,
        cds=bad_cds,
        utr3=HBB_UTR3,
        expected_protein=orig_prot,
        auto_repair_cds=True,
    )
    assert repaired["passed_all_error_gates"], repaired["counterexamples"]
    assert translate_cds(repaired["repaired_cds_rna"]) == orig_prot
    assert "UUUU" not in repaired["repaired_cds_rna"]
    assert len(repaired["repair_edits"]) >= 2


def test_dual_chemistry_m1psi_stabilization_and_kozak_audit() -> None:
    seq = HBA1_UTR5 + "AUGGGCGUGCACGAGUGCCCUGCCUGGCUGUGGCUGCUGCUGAGC" + HBB_UTR3
    res = fold_dual_chemistry(seq, aug_start_0based=len(HBA1_UTR5), max_span=40)
    assert res["m1psi_dg_ens_kcal_mol"] < res["canonical_u_dg_ens_kcal_mol"]
    assert res["chemistry_shift_ddg_kcal_mol"] < 0.0
    assert 0.0 <= res["kozak_window_m1psi_p_unpaired"] <= 1.0
    assert 0.0 <= res["aug_m1psi_p_unpaired"] <= 1.0


def test_eulerian_null_preserves_all_16_dinucleotides_and_endpoints() -> None:
    seq = "GUUCUCGCUUCCAGUGUGAAGCGGAACAGUUCGACUGCUUAGC"
    res = eulerian_dinucleotide_shuffle(seq, count=10, seed=2026)
    orig = Counter(seq[i : i + 2] for i in range(len(seq) - 1))
    assert len(res["null_sequences"]) == 10
    for null in res["null_sequences"]:
        assert len(null) == len(seq)
        assert null[0] == seq[0] and null[-1] == seq[-1]
        assert Counter(null[i : i + 2] for i in range(len(null) - 1)) == orig


def test_rna_lnp_comparability_and_mass_balance_witness() -> None:
    # Classic Li et al. 2022 Table 2: 94.2% bulk RiboGreen vs. 23% RNA-positive particles
    res = audit_rna_lnp_comparability(
        metric_a="bulk_encapsulation_efficiency",
        value_a=94.2,
        assay_a="RiboGreen differential fluorescence",
        metric_b="particle_occupancy",
        value_b=23.0,
        assay_b="CICS single-particle fluorescence",
        same_sample=True,
    )
    assert res["verdict"] == "Different quantities"
    w = res["mass_balance_counterexample"]
    assert w is not None
    assert w["occupied_particles"] == 23
    assert w["empty_particles"] == 77
    assert w["enclosed_rna_units"] == 942


def test_live_stdio_mcp_jsonrpc_handshake_and_all_tools() -> None:
    """Spawn the real triloom-mcp stdio server and verify full MCP JSON-RPC 2.0 session."""
    root = Path(__file__).resolve().parents[1]
    env = dict(os.environ, PYTHONPATH=str(root / "src"))
    proc = subprocess.Popen(
        [sys.executable, "-m", "triloom_mcp.server"],
        stdin=subprocess.PIPE,
        stdout=subprocess.PIPE,
        stderr=subprocess.PIPE,
        text=True,
        env=env,
    )
    assert proc.stdin is not None and proc.stdout is not None

    def rpc(msg: dict) -> dict:
        proc.stdin.write(json.dumps(msg) + "\n")
        proc.stdin.flush()
        line = proc.stdout.readline()
        return json.loads(line)

    try:
        # 1. Initialize handshake
        init_res = rpc({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-03-26"}})
        assert init_res["result"]["serverInfo"]["name"] == "triloom-mcp"

        # 2. List tools
        tools_res = rpc({"jsonrpc": "2.0", "id": 2, "method": "tools/list"})
        tool_names = {t["name"] for t in tools_res["result"]["tools"]}
        assert {
            "compile_and_verify_construct_ir",
            "fold_m1psi_thermodynamics",
            "generate_eulerian_rna_nulls",
            "audit_rna_lnp_comparability",
            "audit_codon_candidates",
            "inspect_triloom_ecosystem",
        }.issubset(tool_names)

        # 3. Call ConstructIR tool with auto-repair
        call_res = rpc(
            {
                "jsonrpc": "2.0",
                "id": 3,
                "method": "tools/call",
                "params": {
                    "name": "compile_and_verify_construct_ir",
                    "arguments": {
                        "utr5": HBA1_UTR5,
                        "cds": "AUGUUUUUUGGUCUCGACGAGACCGCG",
                        "utr3": HBB_UTR3,
                        "auto_repair_cds": True,
                    },
                },
            }
        )
        assert call_res["result"]["isError"] is False
        assert call_res["result"]["structuredContent"]["passed_all_error_gates"] is True

        # 4. Call resources/list & resources/read
        rlist = rpc({"jsonrpc": "2.0", "id": 4, "method": "resources/list"})
        assert len(rlist["result"]["resources"]) == 2
        rread = rpc({"jsonrpc": "2.0", "id": 5, "method": "resources/read", "params": {"uri": "triloom://protocols/ivt-gates"}})
        assert "CleanCap AG" in rread["result"]["contents"][0]["text"]

        # 5. Call prompts/get
        pget = rpc(
            {
                "jsonrpc": "2.0",
                "id": 6,
                "method": "prompts/get",
                "params": {"name": "audit_mrna_construct", "arguments": {"target_name": "EPO-mRNA"}},
            }
        )
        assert "EPO-mRNA" in pget["result"]["messages"][0]["content"]["text"]
    finally:
        proc.stdin.close()
        proc.wait(timeout=5)


def test_example_agent_audit_transcript_replays_deterministically() -> None:
    """Every recorded JSON-RPC exchange in examples/agent_audit_transcript.json must replay identically."""
    assert SERVER_INFO["version"] == __version__ == "0.2.1"

    transcript_path = Path(__file__).resolve().parents[1] / "examples" / "agent_audit_transcript.json"
    assert transcript_path.exists()
    transcript = json.loads(transcript_path.read_text(encoding="utf-8"))
    assert transcript["server_version"] == __version__
    assert len(transcript["exchanges"]) == 6

    for exchange in transcript["exchanges"]:
        live_response = handle_jsonrpc_message(exchange["request"])
        assert live_response == exchange["response"], f"Drift detected on step: {exchange['step']}"
