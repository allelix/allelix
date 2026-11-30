"""Small offline transcript fixtures for consequence output contracts."""

from test_transcript_download_integrity import _api, _close, _new, _payloads, _transport

from allelix.consequence.model import Exon, Transcript


def transcripts(data, root, monkeypatch, build, pos, sequence):
    class Genome:
        def sequence(self, chrom, start, end):
            return "".join(
                sequence[p - pos] if pos <= p < pos + len(sequence) else "C"
                for p in range(start, end + 1)
            )

    tx = Transcript(
        "ENST00000888001.1",
        "ENSG00000888001.1",
        "VERIFYGENE",
        "1",
        1,
        (Exon(1, pos - 10, pos + 30),),
        refseq="NR_00888001.1",
        biotype="lncRNA",
    )
    loader, annotator = _api()
    payloads = _payloads(root, build, "synthetic", transcripts=[tx], genome=Genome())
    _transport(monkeypatch, loader, annotator, payloads, build, [])
    subject = _new(annotator, data, build)
    try:
        subject.setup()
        assert subject.cache_status(build).ready
    finally:
        _close(subject)
    cfg = data / "config.toml"
    cfg.write_text(cfg.read_text().replace("transcripts=false", "transcripts=true"))
