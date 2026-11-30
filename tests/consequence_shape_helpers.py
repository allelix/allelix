"""Small invented transcripts, reflected onto either strand without changing their RNA."""

from allelix.consequence.caller import call
from allelix.consequence.codons import complement
from allelix.consequence.model import Exon, Transcript

TX = "ENST00000889001.1"
PROTEIN = "ENSP00000889001.1"
MIRROR = 1000


class Scene:
    def __init__(self, pieces, exons, cds=None, strand=1, sec=()):
        self.strand = strand
        self.bases = {p: "C" for p in range(1, 1000)}
        for start, sequence in pieces:
            for p, base in enumerate(sequence, start):
                self.bases[p] = base
        if strand < 0:
            self.bases = {MIRROR - p: complement(b) for p, b in self.bases.items()}

        def positions(a, b):
            return (a, b) if strand > 0 else (MIRROR - b, MIRROR - a)

        mapped_exons = tuple(Exon(i, *positions(a, b)) for i, (a, b) in enumerate(exons, 1))
        start, end = positions(*cds) if cds else (None, None)
        self.tx = Transcript(
            TX,
            "ENSG00000889001.1",
            "SYNTHGENE",
            "1",
            strand,
            mapped_exons,
            cds_start=start,
            cds_end=end,
            protein=PROTEIN if cds else "",
            biotype="protein_coding" if cds else "lncRNA",
            selenocysteine=frozenset(sec),
        )

    def sequence(self, chrom, start, end):
        assert chrom == "1"
        return "".join(self.bases.get(p, "N") for p in range(start, end + 1))

    def entry(self, start, gone, came):
        """Replace an unpadded span in the original plus-oriented scene."""
        if self.strand < 0:
            start = MIRROR - (start + len(gone) - 1)
            gone, came = complement(gone), complement(came)
        if not gone or not came:
            start -= 1
            anchor = self.sequence("1", start, start)
            gone, came = anchor + gone, anchor + came
        assert self.sequence("1", start, start + len(gone) - 1) == gone
        (entry,) = call(start, gone, came, [self.tx], self)
        return entry
