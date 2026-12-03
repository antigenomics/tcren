"""IMGT unique numbering of a receptor chain's V domain.

The atlas these functions feed is only as good as the frame it is read in, so the tests
check the frame itself: that translating the gapped V-QUEST reference reproduces loop
strings an independent package derived from the same reference, that IMGT's invariant
residues land where IMGT puts them, and that the one locus in the bundled release whose
records sit on a shifted frame is detected rather than numbered wrongly.
"""
from pathlib import Path

import pytest

from tcren.imgtmap import (
    ANCHORS, IMGT_REGIONS, RAGGED_START, anchor_offsets, gapped_v_alleles,
    region_positions, region_slice, translate_gapped,
)

REFERENCE = Path("data/imgt/reference/IMGT_V-QUEST_reference_directory")

pytestmark = pytest.mark.skipif(not REFERENCE.exists(),
                                reason="IMGT V-QUEST reference not present")


@pytest.fixture(scope="module")
def human_trb():
    alleles, _ = gapped_v_alleles(REFERENCE, "human", "TRB")
    return alleles


def test_a_gap_codon_becomes_a_gap_and_a_partial_codon_is_dropped():
    assert translate_gapped("gat...tgg") == "D.W"
    assert translate_gapped("gattggAA") == "DW"
    assert translate_gapped("gatnnntgg") == "DXW"


def test_the_translated_reference_reproduces_an_independent_packages_loops(human_trb):
    """`vdjmatch` ships CDR1/CDR2/CDR2.5 built from the same reference by another route.

    Agreeing byte-for-byte is what says the two are in one numbering, which is the whole
    reason for putting the structures into it.
    """
    gapped = human_trb["TRBV19*01"]
    assert region_slice(gapped, "CDR1") == "LNH.......DA"
    assert region_slice(gapped, "CDR2") == "SQI....VND"
    assert gapped[80:86] == "E.KKES"  # the DE loop, IMGT 81-86


@pytest.mark.parametrize("organism, locus", [("human", "TRA"), ("human", "TRB"),
                                             ("mouse", "TRA"), ("mouse", "TRB")])
def test_the_invariant_residues_land_where_imgt_puts_them(organism, locus):
    alleles, digest = gapped_v_alleles(REFERENCE, organism, locus)
    assert len(digest) == 64 and alleles
    placed = 0
    for gapped in alleles.values():
        offsets = anchor_offsets(gapped)
        shifts = (offsets[0], offsets[0], offsets[1])
        placed += all(
            gapped[position - 1 + shift] == residue
            for (position, residue), shift in zip(ANCHORS, shifts)
            if 0 <= position - 1 + shift < len(gapped)
        )
    # The release is not perfect; the overwhelming majority has to be, or the frame is wrong.
    assert placed > 0.9 * len(alleles)


def test_the_mouse_trav_frame_shift_is_detected_rather_than_assumed():
    """The one locus in the bundled release that is not on the nominal frame."""
    mouse, _ = gapped_v_alleles(REFERENCE, "mouse", "TRA")
    human, _ = gapped_v_alleles(REFERENCE, "human", "TRB")
    shifted = sum(anchor_offsets(g) == (1, 2) for g in mouse.values())
    assert shifted > 0.8 * len(mouse)
    assert all(anchor_offsets(g) == (0, 0) for g in human.values()
               if g[22] == "C" and g[40] == "W" and len(g) > 103 and g[103] == "C")
    # The shift is what puts the conserved Cys at the end of FR3 where FR3 ends.
    gapped = mouse["TRAV14D-2*01"]
    assert region_slice(gapped, "FR3", anchor_offsets(gapped)).endswith("C")
    assert not region_slice(gapped, "FR3").endswith("C")


def test_each_observed_residue_takes_the_next_position_the_allele_fills(human_trb):
    gapped = human_trb["TRBV19*01"]
    # LNH.......DA: five filled positions at 27, 28, 29, 37, 38.
    assert region_positions(gapped, "CDR1", 5) == [27, 28, 29, 37, 38]
    assert region_positions(gapped, "CDR2", 6) == [56, 57, 58, 63, 64, 65]


def test_a_region_pinned_at_both_ends_refuses_a_length_it_cannot_explain(human_trb):
    gapped = human_trb["TRBV19*01"]
    for length in (4, 6, 0):
        assert region_positions(gapped, "CDR1", length) is None
    with pytest.raises(ValueError, match="nonnegative"):
        region_positions(gapped, "CDR1", -1)
    with pytest.raises(ValueError, match="not a numbered"):
        region_slice(gapped, "CDR3")


def test_an_anchored_region_disagrees_only_at_its_unanchored_end(human_trb):
    """FR1 and FR3 end on an anchor, so a length difference has a known location."""
    gapped = human_trb["TRBV19*01"]
    full = region_positions(gapped, "FR1", 26)
    assert full is not None and full[-1] == 26
    short = region_positions(gapped, "FR1", 24, ragged_start=True)
    assert short == full[2:]
    # One residue more than the span numbers: it is left unnumbered, not misnumbered.
    long = region_positions(gapped, "FR1", 27, ragged_start=True)
    assert long == [None] + full
    assert region_positions(gapped, "FR1", 24) is None
    assert set(RAGGED_START) == {"FR1", "FR3"}


def test_the_numbered_regions_tile_the_v_domain_without_overlap():
    spans = sorted(IMGT_REGIONS.values())
    assert spans[0][0] == 1 and spans[-1][1] == 104
    for (_, end), (start, _) in zip(spans, spans[1:]):
        assert start == end + 1


def test_an_unsupported_organism_or_locus_is_refused():
    with pytest.raises(ValueError, match="organism"):
        gapped_v_alleles(REFERENCE, "rhesus", "TRB")
    with pytest.raises(ValueError, match="three-letter TR locus"):
        gapped_v_alleles(REFERENCE, "human", "IGHV")
    with pytest.raises(FileNotFoundError):
        gapped_v_alleles(REFERENCE, "human", "TRE")
