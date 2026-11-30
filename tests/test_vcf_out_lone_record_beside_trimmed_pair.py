"""In an unsorted file, a lone record at a trimmed pair's site keeps its own vcf-out finding."""

from single_locus_source_caches import P38, analyze, caches, records, vcf


def test_a_lone_record_after_a_trimmed_pair_is_stamped_with_its_own_finding(tmp_path):
    x, y = "rs880271701", "rs880271702"
    data = caches(tmp_path / "data", clinvar=[(x, "GAC", "G"), (y, "GA", "G")])
    rows = [
        (P38, ".", "GAC", "G", "1/0"),
        (P38, ".", "GA", "G", "0/1"),
        (P38 + 300, ".", "C", "T", "0/1"),
        (P38, ".", "GAC", "GC", "0/1"),
    ]
    out_vcf = tmp_path / "out.vcf"
    report = analyze(
        data, vcf(tmp_path / "in.vcf", rows), tmp_path / "o.json", "--vcf-out", out_vcf
    )
    assert (
        sum(1 for a in report["annotations"] if a["source"] == "clinvar" and a["rsid"] == y) == 2
    )
    (pair_short,) = [c for c in records(out_vcf) if c[1] == str(P38) and c[3] == "GA"]
    (lone,) = [c for c in records(out_vcf) if c[1] == str(P38) and c[3] == "GAC" and c[4] == "GC"]
    assert f"ALLELIX_CLINVAR=clinvar_pathogenic|{y}|" in pair_short[7], pair_short[7]
    assert f"ALLELIX_CLINVAR=clinvar_pathogenic|{y}|" in lone[7], lone[7]
