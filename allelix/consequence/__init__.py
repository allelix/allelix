# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Gene effects (2.8): each ALT's consequence on one main transcript per gene.

The transcripts are MANE v1.5 (MANE Select, and MANE Plus Clinical as a
second entry for its gene) and Ensembl 116's mitochondrial genes. The terms
are a closed list of Sequence Ontology terms with VEP's impacts and rank
(``terms``). ``caller`` computes an ALT's entries from a transcript model
(``model``) and the reference sequence around its exons; the CSQ writer and
the JSON report read those entries.
"""
