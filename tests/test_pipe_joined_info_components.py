"""Text within INFO components cannot introduce extra field separators."""

import pytest
from revision_contract_helpers import P37, P38, R1, records, vcf

from allelix.models import Annotation
from allelix.reports.vcf import render_vcf


@pytest.mark.parametrize("build,pos", [("GRCh37", P37), ("GRCh38", P38)])
@pytest.mark.parametrize("text,clean", [("LEFT|RIGHT", "LEFT_RIGHT"), ("LEFTRIGHT", "LEFTRIGHT")])
@pytest.mark.parametrize(
    "source,field,key,parts,index",
    [
        ("clinvar", "significance", "ALLELIX_CLINVAR", ["pathogenic", R1, "GENE"], 0),
        ("clinvar", "rsid", "ALLELIX_CLINVAR", ["pathogenic", R1, "GENE"], 1),
        ("clinvar", "gene", "ALLELIX_CLINVAR", ["pathogenic", R1, "GENE"], 2),
        ("gwas", "trait", "ALLELIX_GWAS", ["trait", "0.01", "study"], 0),
        ("gwas", "attribution", "ALLELIX_GWAS", ["trait", "0.01", "study"], 2),
        ("pharmgkb", "gene", "ALLELIX_CLINPGX", ["GENE", "pathogenic"], 0),
        ("pharmgkb", "significance", "ALLELIX_CLINPGX", ["GENE", "pathogenic"], 1),
        ("snpedia", "rsid", "ALLELIX_SNPEDIA", [R1, "pathogenic"], 0),
        ("snpedia", "significance", "ALLELIX_SNPEDIA", [R1, "pathogenic"], 1),
        ("clinvar", "am_class", "ALLELIX_ALPHAMISSENSE", ["likely_pathogenic", "0.5"], 0),
    ],
)
def test_pipe_in_a_component_does_not_change_the_info_layout(
    tmp_path, build, pos, text, clean, source, field, key, parts, index
):
    ann = Annotation(
        source=source,
        rsid=R1,
        significance="pathogenic",
        category="clinical",
        magnitude=5.0,
        description="Synthetic",
        attribution="study",
        genotype_match="GA",
        gene="GENE",
        condition="Synthetic",
        alt="A",
        trait="trait",
        p_value=0.01,
        am_class="likely_pathogenic",
        am_pathogenicity=0.5,
    )
    setattr(ann, field, text)
    expected = list(parts)
    expected[index] = clean
    original = vcf(tmp_path / "input.vcf", [(pos, R1, "G", "A", "0/1")])
    for attempt in range(2):
        output = tmp_path / f"output-{attempt}.vcf"
        render_vcf(
            input_path=original,
            output_path=output,
            build=build,
            annotators_used=[(source, "synthetic")],
            annotations_by_key={("1", pos, "G", "A"): [ann]},
        )
        row = next(r for r in records(output) if r[1] == str(pos))
        info = dict(x.split("=", 1) for x in row[7].split(";") if "=" in x)
        assert info[key].split("|") == expected
        assert len([x for x in row[7].split(";") if x.startswith(key + "=")]) == 1
        original = output
