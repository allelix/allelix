"""False standard-code MT frameshift names are withheld without losing stop terms."""

import pytest
from test_partial_stop_crossing_gene_end import MODELS, model_reference

from allelix.consequence.caller import call
from allelix.consequence.csq import CSQ_FIELDS, AltValues, entry_value
from allelix.consequence.report import entry_dict

CASES = [
    ("MT-ND1", 4258, "A", "AGA", "AGA", "ENST00000361390.2:c.952_953insGA"),
    ("MT-ND1", 4258, "A", "AGG", "AGG", "ENST00000361390.2:c.952_953insGG"),
    ("MT-ND1", 4258, "A", "ATA", "ATA", "ENST00000361390.2:c.952_953insTA"),
    ("MT-ND2", 5508, "T", "AGA", "AGA", "ENST00000361453.3:c.1039delinsAGA"),
    ("MT-ND2", 5508, "T", "AGG", "AGG", "ENST00000361453.3:c.1039delinsAGG"),
    ("MT-ND2", 5508, "T", "ATA", "ATA", "ENST00000361453.3:c.1039delinsATA"),
    ("MT-CO3", 9987, "T", "AGA", "AGA", "ENST00000362079.2:c.781delinsAGA"),
    ("MT-CO3", 9987, "T", "AGG", "AGG", "ENST00000362079.2:c.781delinsAGG"),
    ("MT-CO3", 9987, "T", "ATA", "ATA", "ENST00000362079.2:c.781delinsATA"),
    ("MT-ND3", 10401, "G", "AGA", "AGA", "ENST00000361227.2:c.343delinsAGA"),
    ("MT-ND3", 10401, "G", "AT", "ATA", "ENST00000361227.2:c.343delinsAT"),
    ("MT-ND3", 10401, "GA", "AGG", "AGG", "ENST00000361227.2:c.343_344delinsAGG"),
    ("MT-ND4", 12134, "T", "AGA", "AGA", "ENST00000361381.2:c.1375delinsAGA"),
    ("MT-ND4", 12134, "T", "AGG", "AGG", "ENST00000361381.2:c.1375delinsAGG"),
    ("MT-ND4", 12134, "T", "ATA", "ATA", "ENST00000361381.2:c.1375delinsATA"),
    ("MT-CYB", 15884, "G", "AGA", "AGA", "ENST00000361789.2:c.1138delinsAGA"),
    ("MT-CYB", 15884, "G", "ATA", "ATA", "ENST00000361789.2:c.1138delinsATA"),
    ("MT-CYB", 15884, "GC", "AGG", "AGG", "ENST00000361789.2:c.1138_1139delinsAGG"),
]


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize("symbol,pos,ref,alt,codon,hgvsc", CASES)
def test_standard_code_frameshift_names_are_not_used_for_mitochondria(
    symbol, pos, ref, alt, codon, hgvsc, output
):
    item = next(m for m in MODELS if m["model"]["symbol"] == symbol)
    tx, genome = model_reference(item)
    assert genome.sequence("MT", pos, pos + len(ref) - 1) == ref
    (entry,) = call(pos, ref, alt, [tx], genome)
    assert entry.transcript == tx
    assert entry.hgvsc == hgvsc
    expected = {"frameshift_variant"}
    if codon in {"AGA", "AGG"}:
        expected.add("stop_gained")
    if output == "caller":
        terms, impact, protein = entry.terms, entry.impact, entry.hgvsp
    elif output == "json":
        row = entry_dict(entry, ("MT", pos, ref, alt))
        terms, impact, protein = row["terms"], row["impact"], row["hgvsp"]
        assert row["hgvsc"] == hgvsc
    else:
        row = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        terms, impact, protein = row["Consequence"].split("&"), row["IMPACT"], row["HGVSp"]
        assert row["HGVSc"] == hgvsc
    assert set(terms) == expected
    assert impact == "HIGH"
    # Neither the false VEP name nor a replacement table-2 name is emitted.
    assert not protein


@pytest.mark.parametrize("output", ["caller", "json", "csq"])
@pytest.mark.parametrize(
    "pos,ref,alt,name",
    [(4258, "ACC", "CG", "p.Thr318ArgfsTer?"), (4259, "CC", "T", "p.Thr318IlefsTer?")],
)
def test_true_arg_and_ile_frameshift_names_are_kept(pos, ref, alt, name, output):
    # The edited codons are CGT and ATT: both genetic codes agree here.
    item = next(m for m in MODELS if m["model"]["symbol"] == "MT-ND1")
    tx, genome = model_reference(item)
    (entry,) = call(pos, ref, alt, [tx], genome)
    assert set(entry.terms) == {"frameshift_variant"}
    assert entry.impact == "HIGH"
    if output == "caller":
        protein = entry.hgvsp
    elif output == "json":
        protein = entry_dict(entry, ("MT", pos, ref, alt))["hgvsp"]
    else:
        row = dict(zip(CSQ_FIELDS, entry_value(entry, 1, AltValues()).split("|"), strict=True))
        protein = row["HGVSp"]
    assert protein == "ENSP00000354687.2:" + name
