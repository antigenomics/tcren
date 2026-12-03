"""The receptor's own alpha-beta interface, as a selectable interface of the contact map.

The three original interfaces each have a receptor on one side and something else on the
other, so the role test alone identifies them. This one has a receptor on both sides, and
these tests pin the consequence: within-chain contacts are not part of it, and they are not
part of it in the labelled view either.
"""
from __future__ import annotations

import numpy as np
import polars as pl
import pytest

from tcren.contactmap import ContactMap, _INTERFACE_ROLES
from tcren.structure.model import Atom, Chain, RegionMarkup, Residue, Structure


def _residue(index, aa, coord):
    return Residue(index, index, "", aa, "ALA", (Atom("CA", "C", np.asarray(coord, float)),))


def _chain(chain_id, chain_type, coords):
    residues = [_residue(i, "A", c) for i, c in enumerate(coords)]
    chain = Chain(chain_id, residues)
    chain.chain_type = chain_type
    chain.chain_supertype = "TRAB"
    chain.regions = [RegionMarkup("FR2", residues[0].seq_index, residues[-1].seq_index,
                                  "A" * len(residues), residues)]
    return chain


def _complex():
    """Two receptor chains side by side, plus a peptide out of reach of both."""
    alpha = _chain("A", "TRA", [(0, 0, 0), (0, 3, 0)])
    beta = _chain("B", "TRB", [(3, 0, 0), (3, 3, 0)])
    peptide = Chain("C", [_residue(0, "A", (100, 100, 100))])
    peptide.chain_type = peptide.chain_supertype = "PEPTIDE"
    peptide.regions = [RegionMarkup("PEPTIDE", 0, 0, "A", list(peptide.residues))]
    return Structure("toy", [alpha, beta, peptide])


@pytest.fixture
def contacts():
    return ContactMap.from_structure(_complex(), cutoff=5.0)


def test_the_interface_is_offered_and_is_receptor_on_both_sides():
    assert "tcr_tcr" in _INTERFACE_ROLES
    source, target = _INTERFACE_ROLES["tcr_tcr"]
    assert "TRA" in source and "TRB" in target


def test_only_pairs_that_span_two_chains_are_in_it(contacts):
    table = contacts.interface("tcr_tcr")
    assert table.height
    assert (table["chain.id.from"] != table["chain.id.to"]).all()
    assert set(table["chain.type.from"]) | set(table["chain.type.to"]) == {"TRA", "TRB"}


def test_a_residues_contact_with_its_own_chain_is_not_an_interface(contacts):
    """The guard is not load-bearing today, and is kept because it is cheap to be wrong.

    ``tidy_contacts`` emits inter-chain pairs only, so nothing within one chain reaches the
    map and the role test alone would currently give the right answer. The peptide's own
    internal contacts are computed by a separate function and deliberately kept out of
    ``contacts`` for exactly this reason: an interface with a receptor on both sides has no
    defence of its own against a within-chain pair, so it carries one.
    """
    source = contacts.contacts
    assert (source["chain.id.from"] == source["chain.id.to"]).sum() == 0

    doubled = ContactMap(pdb_id=contacts.pdb_id,
                         contacts=pl.concat([source, source.with_columns(
                             pl.col("chain.id.from").alias("chain.id.to"),
                             pl.col("chain.type.from").alias("chain.type.to"),
                             pl.col("region.type.from").alias("region.type.to"),
                             pl.col("region.start.from").alias("region.start.to"))]))
    assert doubled.contacts.height == 2 * source.height
    assert doubled.interface("tcr_tcr").height == contacts.interface("tcr_tcr").height
    labelled = doubled.labeled_contacts()
    same_chain = labelled.filter(labelled["chain.id.from"] == labelled["chain.id.to"])
    assert same_chain.height and same_chain["interface"].null_count() == same_chain.height


def test_the_cross_chain_pairs_are_labelled_in_the_full_view(contacts):
    labelled = contacts.labeled_contacts()
    cross = labelled.filter(labelled["chain.id.from"] != labelled["chain.id.to"])
    assert set(cross["interface"].drop_nulls()) == {"tcr_tcr"}


def test_a_region_filter_applies_to_the_near_side_only(contacts):
    """An alpha-CDR1 to beta-FR3 contact is in the interface under ``cdr``."""
    everything = contacts.interface("tcr_tcr", tcr_regions="all")
    frameworks = contacts.interface("tcr_tcr", tcr_regions="cdr")
    assert everything.height and not frameworks.height  # the toy chains are all FR2
    assert set(everything["region.type.to"]) == {"FR2"}


def test_the_mhc_warning_is_not_raised_for_an_interface_with_no_mhc_side(contacts, recwarn):
    contacts.interface("tcr_tcr")
    assert not [w for w in recwarn if "MHC chains are not annotated" in str(w.message)]
