"""Tests for mpra_variant_designer/modify_re_sites.py"""

import os
import sys
import pytest

# Add repo root to path so we can import the script
sys.path.insert(0, os.path.join(os.path.dirname(__file__), '..'))
from mpra_variant_designer.modify_re_sites import main

# Default flanking sequences used by the script
LEFT_FLANK = "CAACT"
RIGHT_FLANK = "CCTGC"


def run_main(args, tmp_path):
    """Helper: call main() with given arg list, return output file lines."""
    out_file = str(tmp_path / "out.txt")
    main(["modify_re_sites.py"] + args + ["-o", out_file])
    with open(out_file) as fh:
        return [line.rstrip("\n") for line in fh if line.strip()]


def write_input(tmp_path, rows):
    """Write tab-delimited rows to a temp input file and return path string."""
    p = tmp_path / "input.txt"
    p.write_text("\n".join("\t".join(r) for r in rows) + "\n")
    return str(p)


# ---------------------------------------------------------------------------
# Test 1 — No RE sites
# ---------------------------------------------------------------------------

def test_no_re_sites(tmp_path):
    """Sequences with no RE sites pass through unchanged."""
    # Sequences chosen so that seq_c = LEFT_FLANK + seq + RIGHT_FLANK
    # contains neither CCTGCAGG nor GAATTC.
    ref_seq = "TTTTTTTTTTTTTTTTTTTT"
    alt_seq = "AAAAAAAAAAAAAAAAAAAA"
    rows = [
        ("chr1_100_rs2_T_A_ref", ref_seq),
        ("chr1_100_rs2_T_A_alt", alt_seq),
    ]
    inp = write_input(tmp_path, rows)
    lines = run_main([inp], tmp_path)

    assert len(lines) == 2
    ids = {l.split("\t")[0] for l in lines}
    seqs = {l.split("\t")[0]: l.split("\t")[1] for l in lines}

    assert "chr1_100_rs2_T_A_ref" in ids
    assert "chr1_100_rs2_T_A_alt" in ids
    assert seqs["chr1_100_rs2_T_A_ref"] == ref_seq
    assert seqs["chr1_100_rs2_T_A_alt"] == alt_seq


# ---------------------------------------------------------------------------
# Test 2 — RE site at same position in both alleles
# ---------------------------------------------------------------------------

def test_same_re_site_position(tmp_path):
    """RE site at the same position in ref and alt → both modified and kept."""
    # RE1 (CCTGCAGG) starts at seq position 6; in seq_c that is pos 11.
    seq = "GGGGGGCCTGCAGGAAAAAA"
    rows = [
        ("chr1_200_rs1_C_G_ref", seq),
        ("chr1_200_rs1_C_G_alt", seq),
    ]
    inp = write_input(tmp_path, rows)
    lines = run_main([inp], tmp_path)

    assert len(lines) == 2
    seqs = {l.split("\t")[0]: l.split("\t")[1] for l in lines}

    # pos1=1 (default, 1-based) → pos_re=0; seq_pos = 11 + 0 - 5 = 6
    # nt1="A" (default): seq[6]='C' → 'A'
    expected = "GGGGGGACTGCAGGAAAAAA"
    assert seqs["chr1_200_rs1_C_G_ref"] == expected
    assert seqs["chr1_200_rs1_C_G_alt"] == expected


# ---------------------------------------------------------------------------
# Test 3 — Count-based failure case (the specific bug)
# ---------------------------------------------------------------------------

def test_count_based_failure_case(tmp_path):
    """
    ref has RE1 at seq_c pos 11; alt has RE2 at seq_c pos 11.
    Old count check: 1 == 1 → would NOT exclude (bug).
    New set check: {(11,1)} != {(11,2)} → correctly excludes.
    rs1 (same RE1 in both) should still be modified and kept.
    """
    bug_file = os.path.join(
        os.path.dirname(__file__), "..", "data", "test_elements_re_bug.txt"
    )
    lines = run_main([bug_file], tmp_path)

    ids = {l.split("\t")[0] for l in lines}

    # rs0 must be excluded (different RE sets)
    assert not any("rs0" in i for i in ids), \
        "rs0 should be excluded but appeared in output"

    # rs1 must be present and modified
    assert "chr1_200_rs1_C_G_ref" in ids
    assert "chr1_200_rs1_C_G_alt" in ids

    seqs = {l.split("\t")[0]: l.split("\t")[1] for l in lines}
    expected = "GGGGGGACTGCAGGAAAAAA"
    assert seqs["chr1_200_rs1_C_G_ref"] == expected
    assert seqs["chr1_200_rs1_C_G_alt"] == expected


# ---------------------------------------------------------------------------
# Test 4 — Remove mode
# ---------------------------------------------------------------------------

def test_remove_re_elements(tmp_path):
    """--remove-re-elements excludes any element with RE sites; clean elements kept."""
    # rs0: RE sites in ref/alt → excluded in remove mode
    re_ref = "AAAAAACCTGCAGGTTTTTT"
    re_alt = "AAAAAAGAATTCTTTTTTTT"
    # rs2: no RE sites → kept
    clean_ref = "TTTTTTTTTTTTTTTTTTTT"
    clean_alt = "AAAAAAAAAAAAAAAAAAAA"

    rows = [
        ("chr1_100_rs0_A_T_ref", re_ref),
        ("chr1_100_rs0_A_T_alt", re_alt),
        ("chr1_300_rs2_T_A_ref", clean_ref),
        ("chr1_300_rs2_T_A_alt", clean_alt),
    ]
    inp = write_input(tmp_path, rows)
    lines = run_main(["--remove-re-elements", inp], tmp_path)

    ids = {l.split("\t")[0] for l in lines}

    # rs0 must be excluded
    assert not any("rs0" in i for i in ids), \
        "rs0 should be excluded in remove mode"

    # rs2 must be kept unchanged
    assert "chr1_300_rs2_T_A_ref" in ids
    assert "chr1_300_rs2_T_A_alt" in ids

    seqs = {l.split("\t")[0]: l.split("\t")[1] for l in lines}
    assert seqs["chr1_300_rs2_T_A_ref"] == clean_ref
    assert seqs["chr1_300_rs2_T_A_alt"] == clean_alt


# ---------------------------------------------------------------------------
# Test 5 — Process test_elements.txt (integration test)
# ---------------------------------------------------------------------------

def test_process_test_elements(tmp_path):
    """Run the script on data/test_elements.txt; verify valid output format."""
    data_file = os.path.join(
        os.path.dirname(__file__), "..", "data", "test_elements.txt"
    )
    assert os.path.exists(data_file), "data/test_elements.txt not found"

    lines = run_main([data_file], tmp_path)

    # Output should be non-empty and all lines should be tab-delimited pairs
    assert len(lines) > 0, "Output is empty"
    for line in lines:
        parts = line.split("\t")
        assert len(parts) == 2, f"Expected 2 tab-separated fields, got: {line!r}"
        construct_id, seq = parts
        # construct_id must follow the expected naming convention
        fields = construct_id.split("_")
        assert len(fields) == 6, f"Unexpected construct_id format: {construct_id!r}"
        assert fields[-1] in ("ref", "alt"), \
            f"Last field must be ref or alt, got: {fields[-1]!r}"
        # Sequence must be non-empty and contain only valid nucleotides
        assert len(seq) > 0, "Empty sequence"
        assert set(seq.upper()) <= set("ACGTN"), \
            f"Invalid nucleotides in sequence: {seq!r}"
