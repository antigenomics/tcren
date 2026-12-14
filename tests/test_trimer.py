"""Regression for short CD3 fragments in a peptide–beta2m–HLA trimer."""

from tcren.annotation.chains import _split_trimer
from tcren.structure.model import Chain, Residue, Structure


def test_trimer_ligand_and_accessory_chains():
    seq = "SLLMWITQV" + "IQRTPKIQVYSR" + "A" * 67 + "WDRD" + "SHSMRYFF"
    chain = Chain("H", [Residue(i, i + 1, "", aa, "", ()) for i, aa in enumerate(seq)])
    accessory = Chain("X", chain.residues[15:42])
    s = Structure("trimer", [chain, accessory])
    assert not _split_trimer(s, s.chains)
    from dataclasses import replace

    for i, r in enumerate(chain.residues[9:], 9):
        chain.residues[i] = replace(r, pdb_index=r.pdb_index + 100)
    assert _split_trimer(s, list(s.chains))
    assert s.chain("PEP").sequence() == "SLLMWITQV"
    assert s.chain("PEP").chain_type == "PEPTIDE"
    assert s.chain("B2M").sequence() == seq[9:-8]
    assert chain.sequence() == "SHSMRYFF"
    assert accessory.chain_type == "OTHER"
