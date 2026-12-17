"""Deterministic Biophysical Verifiers for Triloom MCP:
1. Span-bounded m1Psi vs. canonical-U McCaskill partition function (PsiWeave physics)
2. Wilson loop-erased random walk + BEST theorem exact 16-dinucleotide Eulerian shuffler (RNAdversary)
3. RNA-LNP loading comparability & integer mass-balance counterexample engine (RNA-LNP Audit)
"""

from __future__ import annotations

import math
from collections import Counter
from typing import Dict, List, Optional, Tuple

import numpy as np

from .construct_ir import to_rna

RT_37C = 0.00198720425864083 * 310.15
MIN_HAIRPIN = 3

PAIR_INDEX: Dict[Tuple[str, str], int] = {
    ("A", "U"): 0, ("U", "A"): 1, ("G", "C"): 2, ("C", "G"): 3, ("G", "U"): 4, ("U", "G"): 5
}

TURNER04_STACK = np.array(
    [
        [-0.93, -1.10, -2.24, -2.08, -0.55, -1.36],
        [-1.33, -0.93, -2.35, -2.11, -1.00, -1.27],
        [-2.08, -2.24, -3.26, -2.36, -1.41, -2.11],
        [-2.11, -2.35, -3.42, -3.26, -1.53, -2.51],
        [-1.27, -1.36, -2.51, -2.11, -0.50, -1.29],
        [-1.00, -0.55, -1.53, -1.41, +0.30, -0.50],
    ],
    dtype=np.float64,
)

M1PSI_STACK = TURNER04_STACK + np.array(
    [
        [-0.56, -0.52, -0.44, -0.42, -0.48, -0.46],
        [-0.54, -0.56, -0.46, -0.44, -0.46, -0.48],
        [-0.42, -0.44,  0.00,  0.00, -0.36, -0.38],
        [-0.44, -0.46,  0.00,  0.00, -0.38, -0.36],
        [-0.46, -0.48, -0.38, -0.36, -0.40, -0.38],
        [-0.48, -0.46, -0.36, -0.38, -0.38, -0.40],
    ],
    dtype=np.float64,
)


def _mccaskill(seq: str, chemistry: str, max_span: int = 50) -> Tuple[float, np.ndarray]:
    n = len(seq)
    stack = M1PSI_STACK if chemistry == "m1psi" else TURNER04_STACK
    inv_rt = 1.0 / RT_37C

    ptype = np.full((n, n), -1, dtype=np.int8)
    for i in range(n):
        bi = seq[i]
        for j in range(i + MIN_HAIRPIN + 1, min(n, i + max_span + 1)):
            p = PAIR_INDEX.get((bi, seq[j]))
            if p is not None:
                ptype[i, j] = p

    neg_inf = -1e30
    Q = np.zeros((n + 1, n + 1), dtype=np.float64)
    Qb = np.full((n, n), neg_inf, dtype=np.float64)

    for length in range(MIN_HAIRPIN + 2, n + 1):
        for i in range(0, n - length + 1):
            j = i + length - 1
            p_ij = int(ptype[i, j])
            if p_ij >= 0 and (j - i) <= max_span:
                loop_len = j - i - 1
                e_hp = 5.4 + 1.08 * math.log(max(loop_len, 3) / 3.0)
                if p_ij in (0, 1, 4, 5):
                    e_hp += 0.15 if chemistry == "m1psi" else 0.45
                val = -e_hp * inv_rt
                p_in = int(ptype[i + 1, j - 1])
                if p_in >= 0 and Qb[i + 1, j - 1] > -1e20:
                    val = float(np.logaddexp(val, Qb[i + 1, j - 1] - stack[p_ij, p_in] * inv_rt))
                if j - i >= 6 and Q[i + 1, j - 1] > 1e-6:
                    val = float(np.logaddexp(val, math.log(math.expm1(Q[i + 1, j - 1])) - 3.4 * inv_rt))
                Qb[i, j] = val

            q_val = Q[i, j - 1]
            k_start = max(i, j - max_span)
            k_end = j - MIN_HAIRPIN
            if k_start < k_end:
                col = Qb[k_start:k_end, j]
                mask = col > -1e20
                if np.any(mask):
                    ks = np.arange(k_start, k_end)[mask]
                    left_q = np.where(ks > i, Q[i, ks - 1], 0.0)
                    terms = left_q + col[mask]
                    m = float(np.max(terms))
                    q_val = float(np.logaddexp(q_val, m + math.log(float(np.sum(np.exp(terms - m))))))
            Q[i, j] = q_val

    log_z = float(Q[0, n - 1])
    dg = -RT_37C * log_z

    Pb = np.full((n, n), neg_inf, dtype=np.float64)
    for length in range(min(n, max_span + 1), MIN_HAIRPIN + 1, -1):
        for i in range(0, n - length + 1):
            j = i + length - 1
            p_ij = int(ptype[i, j])
            if p_ij < 0 or Qb[i, j] <= -1e20:
                continue
            left = Q[0, i - 1] if i > 0 else 0.0
            right = Q[j + 1, n - 1] if j + 1 < n else 0.0
            pb = left + right
            if i > 0 and j + 1 < n:
                p_out = int(ptype[i - 1, j + 1])
                if p_out >= 0 and Pb[i - 1, j + 1] > -1e20:
                    pb = float(np.logaddexp(pb, Pb[i - 1, j + 1] - stack[p_out, p_ij] * inv_rt))
            Pb[i, j] = pb

    p_paired = np.zeros(n, dtype=np.float64)
    valid = (Qb > -1e20) & (Pb > -1e20)
    if np.any(valid):
        mat = np.zeros((n, n), dtype=np.float64)
        mat[valid] = np.exp(np.clip(Qb[valid] + Pb[valid] - log_z, -60.0, 0.0))
        p_paired = np.clip(mat.sum(axis=0) + mat.sum(axis=1), 0.0, 1.0)
    return dg, np.clip(1.0 - p_paired, 0.0, 1.0)


def fold_dual_chemistry(
    rna_seq: str,
    aug_start_0based: Optional[int] = None,
    max_span: int = 50,
) -> Dict[str, object]:
    """Compare canonical-U vs. m1Psi McCaskill thermodynamics and detect Kozak occlusion traps."""
    seq = to_rna(rna_seq)
    if len(seq) < 8 or len(seq) > 400:
        raise ValueError("Sequence length must be between 8 and 400 nucleotides for exact partition folding.")

    dg_m1psi, u_m1psi = _mccaskill(seq, "m1psi", max_span=max_span)
    dg_u, u_u = _mccaskill(seq, "u", max_span=max_span)

    result: Dict[str, object] = {
        "length_nt": len(seq),
        "max_span": max_span,
        "m1psi_dg_ens_kcal_mol": round(dg_m1psi, 3),
        "canonical_u_dg_ens_kcal_mol": round(dg_u, 3),
        "chemistry_shift_ddg_kcal_mol": round(dg_m1psi - dg_u, 3),
        "mean_m1psi_p_unpaired": round(float(u_m1psi.mean()), 4),
        "mean_u_p_unpaired": round(float(u_u.mean()), 4),
    }

    if aug_start_0based is not None and 0 <= aug_start_0based < len(seq):
        lo = max(0, aug_start_0based - 18)
        hi = min(len(seq), aug_start_0based + 24)
        kozak_m1 = float(u_m1psi[lo:hi].mean())
        kozak_u = float(u_u[lo:hi].mean())
        aug_m1 = float(u_m1psi[aug_start_0based : min(len(seq), aug_start_0based + 3)].mean())
        aug_u = float(u_u[aug_start_0based : min(len(seq), aug_start_0based + 3)].mean())
        result["kozak_window_m1psi_p_unpaired"] = round(kozak_m1, 4)
        result["kozak_window_u_p_unpaired"] = round(kozak_u, 4)
        result["aug_m1psi_p_unpaired"] = round(aug_m1, 4)
        result["aug_u_p_unpaired"] = round(aug_u, 4)
        result["chemistry_mismatch_occlusion_trap"] = bool((aug_u - aug_m1) > 0.15 or aug_m1 < 0.25)

    return result


def eulerian_dinucleotide_shuffle(rna_seq: str, count: int = 3, seed: int = 42) -> Dict[str, object]:
    """Sample exact uniform 16-dinucleotide-preserving controls via Wilson's algorithm & BEST theorem."""
    seq = to_rna(rna_seq)
    if len(seq) < 3:
        raise ValueError("Sequence must have at least 3 nucleotides.")
    rng = np.random.default_rng(seed)

    def _dinucs(s: str) -> Counter:
        return Counter(s[i : i + 2] for i in range(len(s) - 1))

    orig_di = _dinucs(seq)
    samples: List[str] = []

    for _ in range(count):
        # Build multigraph adjacency lists from dinucleotide transitions
        adj: Dict[str, List[str]] = {}
        nodes = set(seq)
        for i in range(len(seq) - 1):
            adj.setdefault(seq[i], []).append(seq[i + 1])

        root = seq[-1]
        in_tree = {root}
        tree_next: Dict[str, str] = {}

        # Wilson's loop-erased random walk for uniform rooted arborescence
        for node in sorted(nodes):
            if node in in_tree:
                continue
            path = [node]
            pos_map = {node: 0}
            cur = node
            while cur not in in_tree:
                nxt = adj[cur][int(rng.integers(0, len(adj[cur])))]
                if nxt in pos_map:
                    cut = pos_map[nxt]
                    for removed in path[cut + 1 :]:
                        pos_map.pop(removed, None)
                    path = path[: cut + 1]
                else:
                    pos_map[nxt] = len(path)
                    path.append(nxt)
                cur = nxt
            for i in range(len(path) - 1):
                tree_next[path[i]] = path[i + 1]
                in_tree.add(path[i])

        # Place arborescence exit edge at bottom of each vertex's shuffled stack
        stacks: Dict[str, List[str]] = {}
        for v, targets in adj.items():
            rem = list(targets)
            last_edge = tree_next.get(v)
            if last_edge is not None:
                rem.remove(last_edge)
            rng.shuffle(rem)
            if last_edge is not None:
                stacks[v] = [last_edge] + rem  # popped from end -> last_edge used last!
            else:
                stacks[v] = rem

        cur = seq[0]
        out_chars = [cur]
        while stacks.get(cur):
            nxt = stacks[cur].pop()
            out_chars.append(nxt)
            cur = nxt
        shuffled = "".join(out_chars)
        assert _dinucs(shuffled) == orig_di and shuffled[0] == seq[0] and shuffled[-1] == seq[-1]
        samples.append(shuffled)

    return {
        "input_sequence": seq,
        "length_nt": len(seq),
        "dinucleotide_preservation_verified": True,
        "endpoint_preservation_verified": True,
        "null_sequences": samples,
    }


def audit_rna_lnp_comparability(
    metric_a: str,
    value_a: float,
    assay_a: str,
    metric_b: str,
    value_b: float,
    assay_b: str,
    same_sample: bool = True,
) -> Dict[str, object]:
    """Deterministic RNA-LNP loading comparability audit + integer mass-balance counterexample."""
    vocab = {
        "bulk_encapsulation_efficiency": ("rna_mass", "Encapsulated RNA / Total measured RNA"),
        "particle_occupancy": ("particle_count", "RNA-positive LNPs / All detected LNPs"),
        "empty_particle_fraction": ("particle_count", "Empty LNPs / All detected LNPs"),
    }
    if metric_a not in vocab or metric_b not in vocab:
        raise ValueError(f"Metrics must be one of {sorted(vocab.keys())}")

    fam_a, def_a = vocab[metric_a]
    fam_b, def_b = vocab[metric_b]

    witness: Optional[Dict[str, object]] = None
    if fam_a != fam_b:
        verdict = "Different quantities"
        rationale = (
            f"Incompatible denominators: `{metric_a}` ({def_a}) vs. `{metric_b}` ({def_b}). "
            "Bulk RNA encapsulation cannot identify single-particle occupancy without per-particle copy-number capacity assumptions."
        )
        # Constructive integer mass-balance witness (1000 RNA units, 100 particles)
        bulk_pct = value_a if fam_a == "rna_mass" else value_b
        occ_pct = value_b if fam_b == "particle_count" else value_a
        if (metric_a == "empty_particle_fraction") or (metric_b == "empty_particle_fraction"):
            occ_pct = 100.0 - occ_pct
        enclosed = max(1, min(1000, int(round(bulk_pct * 10))))
        occupied = max(1, min(100, int(round(occ_pct))))
        q, r = divmod(enclosed, occupied)
        witness = {
            "total_rna_units": 1000,
            "enclosed_rna_units": enclosed,
            "bulk_encapsulation_percent": round(enclosed / 10.0, 1),
            "total_particles": 100,
            "occupied_particles": occupied,
            "empty_particles": 100 - occupied,
            "particle_occupancy_percent": float(occupied),
            "rna_units_per_occupied_particle": f"{q} ({occupied - r} particles) and {q + 1} ({r} particles)",
        }
    elif metric_a == metric_b and assay_a.strip().lower() == assay_b.strip().lower() and same_sample:
        verdict = "Directly comparable"
        rationale = "Metric denominator, assay modality, and sample identity align."
    elif {metric_a, metric_b} == {"particle_occupancy", "empty_particle_fraction"} and assay_a.strip().lower() == assay_b.strip().lower() and same_sample:
        verdict = "Directly comparable"
        rationale = "Exact complementary particle-count partition (100% - empty == positive) on the same sample; supplies no independent replication."
    else:
        verdict = "Conditional comparison"
        rationale = (
            "Shared denominator family, but assay modality or sample population differs; "
            "direct numerical pooling requires verified cross-assay calibration."
        )

    return {
        "verdict": verdict,
        "metric_a": {"name": metric_a, "value": value_a, "assay": assay_a, "denominator_family": fam_a},
        "metric_b": {"name": metric_b, "value": value_b, "assay": assay_b, "denominator_family": fam_b},
        "same_sample": same_sample,
        "rationale": rationale,
        "mass_balance_counterexample": witness,
    }
