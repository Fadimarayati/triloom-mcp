"""Formal ConstructIR Plasmid-to-mRNA Compiler, Counterexample Verifier & Synonymous Repair Engine."""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Dict, List, Optional, Tuple

STANDARD_CODE: Dict[str, str] = {
    "UUU": "F", "UUC": "F", "UUA": "L", "UUG": "L",
    "UCU": "S", "UCC": "S", "UCA": "S", "UCG": "S",
    "UAU": "Y", "UAC": "Y", "UAA": "*", "UAG": "*",
    "UGU": "C", "UGC": "C", "UGA": "*", "UGG": "W",
    "CUU": "L", "CUC": "L", "CUA": "L", "CUG": "L",
    "CCU": "P", "CCC": "P", "CCA": "P", "CCG": "P",
    "CAU": "H", "CAC": "H", "CAA": "Q", "CAG": "Q",
    "CGU": "R", "CGC": "R", "CGA": "R", "CGG": "R",
    "AUU": "I", "AUC": "I", "AUA": "I", "AUG": "M",
    "ACU": "T", "ACC": "T", "ACA": "T", "ACG": "T",
    "AAU": "N", "AAC": "N", "AAA": "K", "AAG": "K",
    "AGU": "S", "AGC": "S", "AGA": "R", "AGG": "R",
    "GUU": "V", "GUC": "V", "GTA": "V", "GUA": "V", "GUG": "V",
    "GCU": "A", "GCC": "A", "GCA": "A", "GCG": "A",
    "GAU": "D", "GAC": "D", "GAA": "E", "GAG": "E",
    "GGU": "G", "GGC": "G", "GGA": "G", "GGG": "G",
}
STANDARD_CODE.pop("GTA", None)

HUMAN_FREQ: Dict[str, float] = {
    "UUU": 17.6, "UUC": 20.3, "UUA": 7.7, "UUG": 12.9,
    "UCU": 15.2, "UCC": 17.7, "UCA": 12.2, "UCG": 4.4,
    "UAU": 12.2, "UAC": 15.3, "UAA": 1.0, "UAG": 0.8,
    "UGU": 10.6, "UGC": 12.6, "UGA": 1.6, "UGG": 13.2,
    "CUU": 13.2, "CUC": 19.6, "CUA": 7.2, "CUG": 39.6,
    "CCU": 17.5, "CCC": 19.8, "CCA": 16.9, "CCG": 6.9,
    "CAU": 10.9, "CAC": 15.1, "CAA": 12.3, "CAG": 34.2,
    "CGU": 4.5, "CGC": 10.4, "CGA": 6.2, "CGG": 11.4,
    "AUU": 16.0, "AUC": 20.8, "AUA": 7.5, "AUG": 22.0,
    "ACU": 13.1, "ACC": 18.9, "ACA": 15.1, "ACG": 6.1,
    "AAU": 17.0, "AAC": 19.1, "AAA": 24.4, "AAG": 31.9,
    "AGU": 12.1, "AGC": 19.5, "AGA": 12.2, "AGG": 12.0,
    "GUU": 11.0, "GUC": 14.5, "GUA": 7.1, "GUG": 28.1,
    "GCU": 18.4, "GCC": 27.7, "GCA": 15.8, "GCG": 7.4,
    "GAU": 21.8, "GAC": 25.1, "GAA": 29.0, "GAG": 39.6,
    "GGU": 10.8, "GGC": 22.2, "GGA": 16.5, "GGG": 16.5,
}

AA_TO_CODONS_RANKED: Dict[str, List[str]] = {}
for _c, _aa in STANDARD_CODE.items():
    AA_TO_CODONS_RANKED.setdefault(_aa, []).append(_c)
for _aa in AA_TO_CODONS_RANKED:
    AA_TO_CODONS_RANKED[_aa].sort(key=lambda c: HUMAN_FREQ[c], reverse=True)

HUMAN_CAI_WEIGHTS: Dict[str, float] = {}
for _aa, _codons in AA_TO_CODONS_RANKED.items():
    _m = max(HUMAN_FREQ[c] for c in _codons)
    for _c in _codons:
        HUMAN_CAI_WEIGHTS[_c] = HUMAN_FREQ[_c] / _m

T7_CLEANCAP_PROMOTER_DNA = "TAATACGACTCACTATA"

# Sense-strand DNA recognition motifs (fwd, revcomp)
RESTRICTION_ENZYMES_DNA: Dict[str, Tuple[str, str]] = {
    "BspQI/SapI": ("GCTCTTC", "GAAGAGC"),
    "BsaI": ("GGTCTC", "GAGACC"),
    "BsmBI": ("CGTCTC", "GAGACG"),
    "NotI": ("GCGGCCGC", "GCGGCCGC"),
    "EcoRI": ("GAATTC", "GAATTC"),
    "XbaI": ("TCTAGA", "TCTAGA"),
    "HindIII": ("AAGCTT", "AAGCTT"),
}


def to_rna(seq: str) -> str:
    s = "".join(seq.strip().upper().split()).replace("T", "U")
    bad = set(s) - {"A", "C", "G", "U"}
    if bad:
        raise ValueError(f"Invalid nucleotide character(s): {sorted(bad)}")
    return s


def to_dna(seq: str) -> str:
    return to_rna(seq).replace("U", "T")


def translate_cds(seq: str) -> str:
    rna = to_rna(seq)
    if len(rna) % 3 != 0:
        raise ValueError(f"CDS length {len(rna)} is not divisible by 3")
    return "".join(STANDARD_CODE[rna[i : i + 3]] for i in range(0, len(rna), 3))


def compute_cai(seq: str) -> float:
    rna = to_rna(seq)
    logs = []
    for i in range(0, len(rna) - 2, 3):
        c = rna[i : i + 3]
        if c in ("AUG", "UGG", "UAA", "UAG", "UGA"):
            continue
        logs.append(math.log(max(HUMAN_CAI_WEIGHTS[c], 1e-6)))
    return float(math.exp(sum(logs) / len(logs))) if logs else 1.0


@dataclass(frozen=True)
class CoordinateSpan:
    name: str
    dna_start_1based: int
    dna_end_1based: int
    mrna_start_1based: Optional[int]
    mrna_end_1based: Optional[int]
    length: int


@dataclass(frozen=True)
class CounterexampleTrace:
    rule_id: str
    severity: str  # "ERROR" | "WARNING"
    region: str
    mrna_start_1based: int
    mrna_end_1based: int
    excerpt: str
    message: str
    suggested_repair: str


def compile_and_verify_construct(
    utr5: str,
    cds: str,
    utr3: str,
    expected_protein: Optional[str] = None,
    stop_codon: str = "UAA",
    poly_a_tail: str = "A" * 30 + "GCAUAUGACU" + "A" * 70,
    t7_promoter_dna: str = T7_CLEANCAP_PROMOTER_DNA,
    linearization_enzyme: str = "BspQI/SapI",
    auto_repair_cds: bool = False,
) -> Dict[str, object]:
    """Compile plasmid DNA -> mature capped/tailed mRNA ConstructIR and emit deterministic counterexamples."""
    u5_rna = to_rna(utr5)
    cds_rna = to_rna(cds)
    stop_rna = to_rna(stop_codon)
    u3_rna = to_rna(utr3)
    polya_rna = to_rna(poly_a_tail)
    prom_dna = to_dna(t7_promoter_dna)

    repaired_cds_rna: Optional[str] = None
    repair_edits: List[Dict[str, object]] = []

    if auto_repair_cds and len(cds_rna) % 3 == 0:
        repaired_cds_rna, repair_edits = repair_cds_deterministically(
            u5_rna=u5_rna,
            cds_rna=cds_rna,
            stop_u3_rna=stop_rna + u3_rna,
        )
        cds_rna = repaired_cds_rna

    # Assemble mature mRNA and plasmid DNA template coordinates
    mature_mrna = u5_rna + cds_rna + stop_rna + u3_rna + polya_rna
    tail_cut_dna = "GAAGAGC" if "BspQI" in linearization_enzyme else "GAGACC"
    plasmid_dna = prom_dna + to_dna(mature_mrna) + tail_cut_dna

    # Nucleotide-exact provenance map
    dna_cursor = 1
    mrna_cursor = 1
    spans: List[CoordinateSpan] = []

    spans.append(CoordinateSpan("t7_promoter", dna_cursor, dna_cursor + len(prom_dna) - 1, None, None, len(prom_dna)))
    dna_cursor += len(prom_dna)

    for name, seg in (
        ("utr5", u5_rna),
        ("cds", cds_rna),
        ("stop_cassette", stop_rna),
        ("utr3", u3_rna),
        ("poly_a_tail", polya_rna),
    ):
        L = len(seg)
        spans.append(CoordinateSpan(name, dna_cursor, dna_cursor + L - 1, mrna_cursor, mrna_cursor + L - 1, L))
        dna_cursor += L
        mrna_cursor += L

    spans.append(
        CoordinateSpan(
            "linearization_runoff_site",
            dna_cursor,
            dna_cursor + len(tail_cut_dna) - 1,
            None,
            None,
            len(tail_cut_dna),
        )
    )

    def _region_for_mrna_span(s0: int, e0: int) -> str:
        hit_names = []
        for sp in spans:
            if sp.mrna_start_1based is None or sp.mrna_end_1based is None:
                continue
            if sp.mrna_start_1based - 1 < e0 and sp.mrna_end_1based > s0:
                hit_names.append(sp.name)
        return " / ".join(hit_names) if hit_names else "mature_mrna"

    counterexamples: List[CounterexampleTrace] = []

    # Rule 1: CleanCap AG +1/+2 transcription initiation grammar
    if not u5_rna.startswith("AG"):
        counterexamples.append(
            CounterexampleTrace(
                rule_id="CLEANCAP_AG_INIT",
                severity="ERROR",
                region="utr5",
                mrna_start_1based=1,
                mrna_end_1based=min(3, len(u5_rna)),
                excerpt=u5_rna[:6],
                message="5' UTR does not initiate with CleanCap AG (+1/+2 purine dinucleotide).",
                suggested_repair="Prepend or mutate +1/+2 nucleotides to 'AG' (preferably 'AGG').",
            )
        )

    # Rule 2: CDS frame, translation, internal stop, and stop cassette check
    translated: Optional[str] = None
    if len(cds_rna) % 3 != 0:
        counterexamples.append(
            CounterexampleTrace(
                rule_id="CDS_FRAME_MOD3",
                severity="ERROR",
                region="cds",
                mrna_start_1based=len(u5_rna) + 1,
                mrna_end_1based=len(u5_rna) + len(cds_rna),
                excerpt=cds_rna[:12],
                message=f"CDS length ({len(cds_rna)} nt) is not divisible by 3.",
                suggested_repair="Verify ORF coordinates so coding sequence length is an exact multiple of 3.",
            )
        )
    else:
        translated = translate_cds(cds_rna)
        if not cds_rna.startswith("AUG"):
            counterexamples.append(
                CounterexampleTrace(
                    rule_id="CDS_START_AUG",
                    severity="ERROR",
                    region="cds",
                    mrna_start_1based=len(u5_rna) + 1,
                    mrna_end_1based=len(u5_rna) + 3,
                    excerpt=cds_rna[:6],
                    message="CDS does not begin with canonical AUG start codon.",
                    suggested_repair="Set first codon of CDS to AUG.",
                )
            )
        if "*" in translated:
            pos = translated.index("*")
            s0 = len(u5_rna) + 3 * pos
            counterexamples.append(
                CounterexampleTrace(
                    rule_id="CDS_INTERNAL_STOP",
                    severity="ERROR",
                    region="cds",
                    mrna_start_1based=s0 + 1,
                    mrna_end_1based=s0 + 3,
                    excerpt=cds_rna[3 * pos : 3 * pos + 3],
                    message=f"Premature in-frame stop codon at residue {pos + 1}.",
                    suggested_repair="Replace premature stop codon or truncate CDS before stop cassette.",
                )
            )
        if expected_protein is not None:
            exp = expected_protein.strip().upper().rstrip("*")
            if translated != exp:
                counterexamples.append(
                    CounterexampleTrace(
                        rule_id="CDS_PROTEIN_MISMATCH",
                        severity="ERROR",
                        region="cds",
                        mrna_start_1based=len(u5_rna) + 1,
                        mrna_end_1based=len(u5_rna) + len(cds_rna),
                        excerpt=translated[:24],
                        message=f"Translated protein (len={len(translated)}) does not match expected protein (len={len(exp)}).",
                        suggested_repair="Re-encode CDS strictly within synonymous codon support for expected_protein.",
                    )
                )

    if stop_rna not in ("UAA", "UAG", "UGA", "UAAUAG", "UAAUGA", "UGAUAA"):
        counterexamples.append(
            CounterexampleTrace(
                rule_id="STOP_CASSETTE_INVALID",
                severity="ERROR",
                region="stop_cassette",
                mrna_start_1based=len(u5_rna) + len(cds_rna) + 1,
                mrna_end_1based=len(u5_rna) + len(cds_rna) + len(stop_rna),
                excerpt=stop_rna,
                message=f"Stop cassette '{stop_rna}' is not a standard single or tandem termination motif.",
                suggested_repair="Use UAA, UGA, UAG, or tandem UAAUGA.",
            )
        )

    # Rule 3: Upstream uAUG scan inside 5' UTR
    idx = u5_rna.find("AUG")
    while idx != -1:
        counterexamples.append(
            CounterexampleTrace(
                rule_id="UTR5_CRYPTIC_UAUG",
                severity="WARNING",
                region="utr5",
                mrna_start_1based=idx + 1,
                mrna_end_1based=idx + 3,
                excerpt=u5_rna[max(0, idx - 3) : idx + 6],
                message=f"Cryptic upstream uAUG in 5' UTR at nt {idx + 1} risks 43S ribosome diversion.",
                suggested_repair="Mutate upstream AUG to non-initiating triplet (e.g. ACG or AAG).",
            )
        )
        idx = u5_rna.find("AUG", idx + 1)

    # Rule 4: Slippery m1Psi4+ (UUUU) +1 frameshift runs inside CDS (Mulroney et al., Nature 2024)
    pos = cds_rna.find("UUUU")
    while pos != -1:
        s0 = len(u5_rna) + pos
        counterexamples.append(
            CounterexampleTrace(
                rule_id="M1PSI_SLIPPERY_U4",
                severity="ERROR",
                region="cds",
                mrna_start_1based=s0 + 1,
                mrna_end_1based=s0 + 4,
                excerpt=cds_rna[max(0, pos - 2) : pos + 6],
                message=f"Slippery m1Psi4+ (UUUU) frameshift run at CDS nt {pos + 1}..{pos + 4}.",
                suggested_repair="Apply synonymous codon substitution (e.g. UUU->UUC or CUU->CUG) to break UUUU.",
            )
        )
        pos = cds_rna.find("UUUU", pos + 1)

    # Rule 5: Internal Type IIS / cloning restriction collisions across entire transcribed body (excluding runoff cut)
    body_dna = to_dna(u5_rna + cds_rna + stop_rna + u3_rna + polya_rna)
    for enz, (fwd, rev) in RESTRICTION_ENZYMES_DNA.items():
        patterns = [(fwd, "+")] if fwd == rev else [(fwd, "+"), (rev, "-")]
        for motif, strand in patterns:
            start = body_dna.find(motif)
            while start != -1:
                reg = _region_for_mrna_span(start, start + len(motif))
                sev = "ERROR" if enz in ("BspQI/SapI", "BsaI", "BsmBI", "NotI") else "WARNING"
                counterexamples.append(
                    CounterexampleTrace(
                        rule_id=f"RESTRICTION_SITE_{enz.split('/')[0].upper()}",
                        severity=sev,
                        region=reg,
                        mrna_start_1based=start + 1,
                        mrna_end_1based=start + len(motif),
                        excerpt=motif,
                        message=f"Internal {enz} ({strand} strand) site in {reg} at mRNA nt {start + 1}..{start + len(motif)}.",
                        suggested_repair="Use synonymous codon replacement across overlapping codon(s) to silence motif.",
                    )
                )
                start = body_dna.find(motif, start + 1)

    # Rule 6: Unsegmented homopolymer poly(A) plasmid recombination check
    if "A" * 65 in polya_rna:
        counterexamples.append(
            CounterexampleTrace(
                rule_id="POLYA_UNSEGMENTED_RECOMBINATION",
                severity="WARNING",
                region="poly_a_tail",
                mrna_start_1based=len(u5_rna) + len(cds_rna) + len(stop_rna) + len(u3_rna) + 1,
                mrna_end_1based=len(mature_mrna),
                excerpt=f"polyA(len={len(polya_rna)})",
                message="Unsegmented homopolymer >=65 consecutive A's is prone to E. coli plasmid recombination.",
                suggested_repair="Use a segmented poly(A) architecture such as A30-linker-A70 (Trepotec et al.).",
            )
        )

    errors = [c for c in counterexamples if c.severity == "ERROR"]
    warnings = [c for c in counterexamples if c.severity == "WARNING"]

    return {
        "schema": "triloom.construct_ir/1",
        "passed_all_error_gates": len(errors) == 0,
        "error_count": len(errors),
        "warning_count": len(warnings),
        "mature_mrna_length_nt": len(mature_mrna),
        "plasmid_template_length_nt": len(plasmid_dna),
        "cds_gc_fraction": round((cds_rna.count("G") + cds_rna.count("C")) / max(len(cds_rna), 1), 4),
        "human_cai": round(compute_cai(cds_rna), 4) if len(cds_rna) % 3 == 0 else None,
        "translated_protein_length": len(translated) if translated is not None else None,
        "auto_repaired": auto_repair_cds,
        "repair_edits": repair_edits,
        "repaired_cds_rna": repaired_cds_rna,
        "coordinate_map": [asdict(sp) for sp in spans],
        "counterexamples": [asdict(c) for c in counterexamples],
    }


def repair_cds_deterministically(
    u5_rna: str,
    cds_rna: str,
    stop_u3_rna: str,
    max_rounds: int = 8,
) -> Tuple[str, List[Dict[str, object]]]:
    """Deterministic CEGAR-style synonymous repair eliminating in-CDS UUUU & Type IIS sites."""
    codons = [cds_rna[i : i + 3] for i in range(0, len(cds_rna), 3)]
    protein = [STANDARD_CODE[c] for c in codons]
    edits: List[Dict[str, object]] = []

    hard_motifs_rna = ["UUUU"] + [
        m.replace("T", "U")
        for enz in ("BspQI/SapI", "BsaI", "BsmBI", "NotI")
        for m in RESTRICTION_ENZYMES_DNA[enz]
    ]

    def _count_hazards(c_list: List[str]) -> int:
        body = u5_rna + "".join(c_list) + stop_u3_rna
        cds_s = "".join(c_list)
        total = sum(1 for i in range(len(cds_s) - 3) if cds_s[i : i + 4] == "UUUU")
        for m in hard_motifs_rna[1:]:
            total += body.count(m)
        return total

    for _ in range(max_rounds):
        cur_haz = _count_hazards(codons)
        if cur_haz == 0:
            break
        improved = False
        body = u5_rna + "".join(codons) + stop_u3_rna
        u5_len = len(u5_rna)

        # Find first offending span overlapping CDS
        hit_codons: List[int] = []
        cds_s = "".join(codons)
        u4 = cds_s.find("UUUU")
        if u4 != -1:
            hit_codons = list(range(u4 // 3, min(len(codons), (u4 + 3) // 3 + 1)))
        else:
            for m in hard_motifs_rna[1:]:
                p = body.find(m)
                if p != -1:
                    c_start = max(0, (p - u5_len) // 3)
                    c_end = min(len(codons), (p + len(m) - 1 - u5_len) // 3 + 1)
                    if c_start < c_end:
                        hit_codons = list(range(c_start, c_end))
                        break

        if not hit_codons:
            break

        best_choice = None
        for ci in hit_codons:
            aa = protein[ci]
            orig = codons[ci]
            for alt in AA_TO_CODONS_RANKED[aa]:
                if alt == orig:
                    continue
                trial = list(codons)
                trial[ci] = alt
                h_trial = _count_hazards(trial)
                if h_trial < cur_haz:
                    score = (-h_trial, HUMAN_CAI_WEIGHTS[alt])
                    if best_choice is None or score > best_choice[0]:
                        best_choice = (score, ci, orig, alt, h_trial)

        if best_choice is not None:
            _, ci, orig, alt, _ = best_choice
            codons[ci] = alt
            edits.append({"codon_index_0based": ci, "amino_acid": protein[ci], "from": orig, "to": alt})
            improved = True

        if not improved:
            break

    return "".join(codons), edits
