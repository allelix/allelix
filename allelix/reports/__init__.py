# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright (C) 2026 Allelix
"""Report rendering: terminal, JSON, and HTML."""

from __future__ import annotations

import contextlib
import errno
import os
import stat
import sys
import tempfile
from pathlib import Path
from typing import TYPE_CHECKING

if TYPE_CHECKING:
    from collections.abc import Collection, Iterator
    from typing import BinaryIO, TextIO

    from allelix.annotators._placement import PlacementStats
    from allelix.parsers.base import ArrayInputStats
    from allelix.parsers.vcf import VcfQualityStats

# Single source of truth for the project's compliance / regulatory contract.
# Surfaced verbatim in JSON `regulatory_notice` and in the HTML's Technical
# details section; a two-sentence version is at the top of the HTML. See ADR-0003.
REGULATORY_NOTICE = (
    "This report is informational research output. It surfaces classifications "
    "made by external databases (ClinVar, ClinPGx, …) for variants present in "
    "the input genotype file. It is not medical advice and not a diagnosis. "
    "Every classification is attributed to its source database; Allelix does "
    "not independently classify variants."
)


def display_filename(path_or_name: Path | str) -> str:
    """Return a strict-UTF-8 display name for an OS-supplied path or filename.

    Re-encodes surrogate-escaped filesystem bytes and decodes as UTF-8 with
    U+FFFD replacement so non-ASCII filenames in ASCII locales render cleanly
    and invalid byte sequences never raise ``UnicodeEncodeError`` in HTML or
    emit lone surrogates in JSON.
    """
    name = path_or_name.name if isinstance(path_or_name, Path) else path_or_name
    try:
        return os.fsencode(name).decode("utf-8", "replace")
    except UnicodeEncodeError:
        return sanitize_display_text(name)


def sanitize_display_text(value: str) -> str:
    """Replace any lone UTF-16 surrogates in ``value`` with U+FFFD for safe UTF-8 output."""
    try:
        value.encode("utf-8")
    except UnicodeEncodeError:
        return "".join("\ufffd" if 0xD800 <= ord(ch) <= 0xDFFF else ch for ch in value)
    return value


def same_destination(first: Path, second: Path) -> bool:
    """Whether two output paths name one file (2.5.2).

    The same path in any spelling (relative or absolute), through a symlink,
    even a dangling one, or a linked parent folder, or two hardlinks of one
    existing file. Checked before any work, so one output never overwrites
    another.
    """
    if first.resolve() == second.resolve():
        return True
    try:
        return first.exists() and second.exists() and first.samefile(second)
    except OSError:
        return False


class UnwritableDestinationError(OSError):
    """An output this process cannot write; the message names the path (2.5.2)."""


def check_writable(destination: Path) -> None:
    """Refuse a destination that cannot be written, before any work starts (2.5.2).

    An existing file must be writable (a read-only one is never replaced),
    and the folder that will hold it must exist and accept a new file, the
    staging temp. Raises ``UnwritableDestinationError`` naming the path.
    """
    if destination.is_dir():
        msg = f"Cannot write {destination}: it is a directory."
        raise UnwritableDestinationError(msg)
    if destination.exists() and not os.access(destination, os.W_OK):
        msg = f"Cannot write {destination}: the file is read-only."
        raise UnwritableDestinationError(msg)
    folder = destination.absolute().parent
    if not folder.is_dir():
        msg = f"Cannot write {destination}: the folder {folder} does not exist."
        raise UnwritableDestinationError(msg)
    if not os.access(folder, os.W_OK | os.X_OK):
        msg = f"Cannot write {destination}: the folder {folder} is not writable."
        raise UnwritableDestinationError(msg)


def current_umask() -> int:
    """The process umask (read by setting it and restoring it at once)."""
    mask = os.umask(0)
    os.umask(mask)
    return mask


def validate_output_path(input_path: Path, output_path: Path) -> None:
    """Refuse output destinations that alias an input path.

    Missing paths can be compared by resolved identity. Real resolution/stat
    errors propagate rather than certifying an unknown path safe.
    """
    source = input_path.resolve()
    try:
        input_path.stat()
    except FileNotFoundError:
        source_exists = False
    else:
        source_exists = True
    same = output_path.resolve() == source
    if not same:
        try:
            output_path.stat()
        except FileNotFoundError:
            pass
        else:
            if source_exists:
                same = output_path.samefile(input_path)
    if same:
        raise ValueError(f"Output {output_path} aliases input {input_path} through {output_path}.")


# ``os.link`` errors meaning the file system has no hard links.
_NO_HARD_LINKS = {
    errno.EPERM,
    errno.EOPNOTSUPP,
    getattr(errno, "ENOTSUP", errno.EOPNOTSUPP),
    errno.ENOSYS,
    errno.EMLINK,
}


def _no_hard_links_message(destination: Path) -> str:
    return (
        f"Cannot write {destination}: this file system has no hard links, "
        "so the file cannot be written without risking another program's file "
        "of the same name. Write it to a local disk and move it afterwards."
    )


def check_hard_links(destination: Path) -> None:
    """Refuse, before any work, a folder whose file system has no hard links (2.7.1).

    A file that must not replace another program's (``--vcf-out``) is
    committed with a hard link (``StagedOutput.publish``). This links a new
    temp in the destination's own folder to a second temp name there, so FAT,
    exFAT and some network shares are refused at start-up rather than after
    the whole run; both names are removed either way. The temp is the name
    the writer stages under (``StagedOutput``) and the second name is just as
    long (``.lnk`` for ``.tmp``, 2.7.1), so a name the writer can write passes.
    Raises ``UnwritableDestinationError`` naming the destination, never a
    probe path.
    """
    folder = destination.absolute().parent
    try:
        descriptor, name = tempfile.mkstemp(
            dir=folder, prefix="." + destination.name + ".", suffix=".tmp"
        )
    except OSError as exc:
        msg = f"Cannot write {destination}: {exc.strerror or exc}."
        raise UnwritableDestinationError(msg) from exc
    os.close(descriptor)
    probe = Path(name)
    linked = probe.with_suffix(".lnk")
    try:
        try:
            os.link(probe, linked)
        except OSError as exc:
            # The second name is the probe's only once the link succeeded:
            # a name that already exists (EEXIST) is another program's and
            # is left as it is.
            if exc.errno in _NO_HARD_LINKS:
                raise UnwritableDestinationError(_no_hard_links_message(destination)) from exc
            msg = f"Cannot write {destination}: {exc.strerror or exc}."
            raise UnwritableDestinationError(msg) from exc
        with contextlib.suppress(FileNotFoundError):
            linked.unlink()
    finally:
        with contextlib.suppress(FileNotFoundError):
            probe.unlink()


class StagedOutput:
    """One invocation's allocated file and descriptor, published only after close."""

    def __init__(self, destination: Path, *, private: bool = True) -> None:
        """Allocate a private same-directory temp and remember ordinary destination mode.

        ``private``: a new destination is published ``0600`` (a report holds
        personal data); otherwise it gets the mode the umask gives a new file.
        """
        self.destination = destination
        self.private = private
        # Whether the name was taken (a link included) when staging began.
        self.existed = destination.is_symlink() or destination.exists()
        try:
            existing = destination.stat()
        except FileNotFoundError:
            self.mode = None
        else:
            self.mode = existing.st_mode & 0o777 if stat.S_ISREG(existing.st_mode) else None
        try:
            descriptor, name = tempfile.mkstemp(
                dir=destination.parent, prefix="." + destination.name + ".", suffix=".tmp"
            )
        except OSError as exc:
            msg = f"Cannot write {destination}: {exc.strerror or exc}."
            raise UnwritableDestinationError(msg) from exc
        self.temporary = Path(name)
        self.published = False
        self.descriptor: int | None = descriptor
        self.stream: TextIO | BinaryIO | None = None

    def open_text(self, encoding: str | None = "utf-8", newline: str | None = None) -> TextIO:
        """Transfer the allocated descriptor to a text stream exactly once."""
        if self.descriptor is None:
            raise RuntimeError("Staged descriptor already consumed")
        stream = os.fdopen(self.descriptor, "w", encoding=encoding, newline=newline)
        self.stream = stream
        self.descriptor = None
        return stream

    def open_binary(self) -> BinaryIO:
        """Transfer the allocated descriptor to a binary stream exactly once."""
        if self.descriptor is None:
            raise RuntimeError("Staged descriptor already consumed")
        stream = os.fdopen(self.descriptor, "wb")
        self.stream = stream
        self.descriptor = None
        return stream

    def publish(self, *, replace_new: bool = True, replace_existing: bool = True) -> None:
        """Replace the destination with complete, closed content.

        An existing destination keeps its mode. A new one is 0600 when
        private (2.7.0: reports, annotated VCFs and PLINK files), else the
        mode the user's umask gives a new file (0644 under umask 022).

        ``replace_new`` False: a destination that was free when staging began
        must still be free when the content is committed. ``replace_existing``
        False: the destination must be free whatever it was at the start (the
        caller promised a new file for its whole run). Where replacing is not
        allowed, the content is committed with a hard link, which fails if the
        name is taken, so there is no gap between a check and the write; a
        name another program holds (a file, a link, a dangling link) is left
        as it is and ``UnwritableDestinationError`` says so (2.7.0). A file
        system without hard links cannot do that safely, so the write is
        refused there and nothing is left at the destination.
        """
        if self.published:
            raise RuntimeError("Staged output already published")
        if self.stream is None or not self.stream.closed:
            raise RuntimeError("Staged output must close successfully before publication")
        mode = self.mode
        if mode is None:
            mode = 0o600 if self.private else 0o666 & ~current_umask()
        self.temporary.chmod(mode)
        if replace_existing if self.existed else replace_new:
            os.replace(self.temporary, self.destination)
        else:
            self._link_without_replacing()
        self.published = True

    def _link_without_replacing(self) -> None:
        """Commit the temp under the destination's name only if that name is free."""
        try:
            os.link(self.temporary, self.destination)
        except FileExistsError as exc:
            msg = (
                f"Cannot write {self.destination}: another program created it while this "
                "run was writing, and it is left as it is. Choose a different path."
            )
            raise UnwritableDestinationError(msg) from exc
        except OSError as exc:
            if exc.errno not in _NO_HARD_LINKS:
                raise
            # No hard links (FAT, exFAT, some network shares): there is no
            # portable way to write a name only if it is free, and a claim
            # followed by a rename could replace another program's file.
            raise UnwritableDestinationError(_no_hard_links_message(self.destination)) from exc
        self.temporary.unlink()

    def cleanup(self) -> None:
        """Close and remove only resources allocated by this invocation."""
        error: BaseException | None = None
        try:
            if self.stream is not None:
                self.stream.close()
            elif self.descriptor is not None:
                descriptor, self.descriptor = self.descriptor, None
                os.close(descriptor)
        except BaseException as exc:
            error = exc
        try:
            if not self.published:
                try:
                    self.temporary.unlink(missing_ok=True)
                except PermissionError:
                    if os.name != "nt":
                        raise
                    # Only this still-owned unpublished temp may need its
                    # Windows readonly attribute cleared after failed replace.
                    self.temporary.chmod(stat.S_IREAD | stat.S_IWRITE)
                    self.temporary.unlink(missing_ok=True)
        except BaseException as exc:
            if error is None:
                error = exc
        if error is not None:
            raise error


@contextlib.contextmanager
def staged_output(destination: Path, *, private: bool = True) -> Iterator[StagedOutput]:
    """Own one staged output through failures and interrupts; never delete final files."""
    staged = StagedOutput(destination, private=private)
    try:
        yield staged
    finally:
        primary_error = sys.exc_info()[0] is not None
        try:
            staged.cleanup()
        except BaseException:
            if not primary_error:
                raise


def atomic_write_text(
    path: Path,
    content: str,
    encoding: str = "utf-8",
    *,
    input_path: Path | None = None,
    private: bool = True,
) -> None:
    """Publish complete text through a private owned temp in the target directory.

    Preserve an allowed ordinary destination's mode; a new file is 0600
    unless ``private`` is False (see ``StagedOutput``). Failures before publication
    keep prior output; cleanup never touches unrelated old fixed temp paths.
    Ownership, ACLs, xattrs, crash durability and concurrent path swaps are not
    guaranteed.
    """
    if input_path is not None:
        validate_output_path(input_path, path)
    with staged_output(path, private=private) as staged:
        with staged.open_text(encoding=encoding) as stream:
            stream.write(content)
        staged.publish()


def vcf_quality_lines(
    stats: VcfQualityStats | None,
    *,
    sources_ran: Collection[str] | None = None,
) -> list[str]:
    """Plain-language lines describing what the VCF quality gate did.

    Shared by the terminal, HTML and CLI output so every surface says the
    same thing. Empty when the input was not a VCF or nothing was gated.
    When ``sources_ran`` is provided, half-call notes name only the active
    single-allele sources (ClinVar, GWAS Catalog) that actually ran.
    """
    if stats is None:
        return []
    lines: list[str] = []
    if stats.hom_ref_calls and not stats.non_reference_calls:
        lines.append("This file has no non-reference calls.")
    if stats.filtered_rows:
        labels = ", ".join(
            f"{label} {count:,}" for label, count in sorted(stats.filtered_by_label.items())
        )
        if stats.kept_filtered:
            lines.append(
                f"{stats.filtered_rows:,} row(s) failed the variant caller's filters "
                f"({labels}) and were kept because of --keep-filtered."
            )
        else:
            lines.append(
                f"{stats.filtered_rows:,} row(s) excluded by the variant caller's filters "
                f"({labels}). Use --keep-filtered to include them."
            )
    if stats.low_quality_calls:
        lines.append(
            f"{stats.low_quality_calls:,} call(s) reported as no-calls: genotype quality "
            f"below {stats.min_gq} or no reads."
        )
    ran_single = (
        ["ClinVar", "the GWAS Catalog"]
        if sources_ran is None
        else [
            label
            for key, label in (("clinvar", "ClinVar"), ("gwas", "the GWAS Catalog"))
            if key in sources_ran
        ]
    )
    if stats.spanning_deletion_calls:
        if len(ran_single) == 2:
            span_detail = (
                "ClinVar and the GWAS Catalog assessed the called allele; "
                "ClinPGx and SNPedia, which need both alleles, did not."
            )
        elif len(ran_single) == 1:
            span_detail = (
                f"{ran_single[0]} assessed the called allele; "
                "ClinPGx and SNPedia, which need both alleles, did not."
            )
        else:
            span_detail = (
                "no active source in this run assesses single-allele spanning-deletion calls; "
                "ClinPGx and SNPedia need both alleles."
            )
        lines.append(
            f"{stats.spanning_deletion_calls:,} call(s) with a spanning deletion (*): the star "
            "allele is not assessed; a passing real ALT paired with it is assessed as hemizygous "
            f"over a deletion (e.g. G/del): {span_detail} The JSON report lists their positions."
        )
    if stats.half_calls:
        if len(ran_single) == 2:
            detail = (
                "ClinVar and the GWAS Catalog assessed the called allele; "
                "ClinPGx and SNPedia, which need both alleles, did not."
            )
        elif len(ran_single) == 1:
            detail = (
                f"{ran_single[0]} assessed the called allele; "
                "ClinPGx and SNPedia, which need both alleles, did not."
            )
        else:
            detail = (
                "no active source in this run assesses single-allele half calls; "
                "ClinPGx and SNPedia need both alleles."
            )
        lines.append(
            f"{stats.half_calls:,} half call(s) with one allele not called (such as ./1): {detail}"
        )
    if stats.split_site_half_calls:
        if len(ran_single) == 2:
            split_detail = (
                "each is given only to the sources that read one allele, ClinVar and the GWAS "
                "Catalog, to assess; ClinPGx and SNPedia, which need the genotype, are not "
                "given it."
            )
        elif len(ran_single) == 1:
            split_detail = (
                f"each is given only to {ran_single[0]}, which reads one allele, to assess; "
                "ClinPGx and SNPedia, which need the genotype, are not given it."
            )
        else:
            split_detail = (
                "no active source in this run assesses single-allele half calls; "
                "ClinPGx and SNPedia need the full genotype."
            )
        lines.append(
            f"{stats.split_site_half_calls:,} split-site half call(s), the called alleles of "
            f"sites written over several VCF records that agree but are not one exact pair: "
            f"{split_detail}"
        )
    if stats.trimmed_matches:
        lines.append(
            f"{stats.trimmed_matches:,} call(s) written with untrimmed alleles matched "
            "ClinVar after trimming."
        )
    if stats.clinvar_ref_mismatches:
        lines.append(
            f"{stats.clinvar_ref_mismatches:,} record(s) at a ClinVar position have a "
            "REF that is not ClinVar's there (not matched; a VCF is forward strand, so a "
            "complemented REF is a mismatch). Check the file's build and coordinates."
        )
    if stats.reference_carried_calls:
        lines.append(
            f"{stats.reference_carried_calls:,} homozygous-reference call(s) at sites where "
            "a ClinVar record describes the allele the reference genome itself carries "
            "were reconstructed with the ploidy declared by the file; one whose record "
            "names an rsID ClinVar places elsewhere is then withheld and counted on its own."
        )
    if stats.reference_source_conflicts:
        lines.append(
            f"{stats.reference_source_conflicts:,} reference call(s) were not assessed "
            "because reference sources disagree at the same build and position. "
            "The reference databases do not establish one reference base; "
            "this is not an established input REF mismatch."
        )
    if stats.reference_ploidy_conflicts:
        lines.append(
            f"{stats.reference_ploidy_conflicts:,} reference call(s) were not assessed "
            "because matching input observations disagree about ploidy "
            "(haploid versus diploid) at the same position."
        )
    if stats.reference_carried_not_in_file:
        lines.append(
            f"{stats.reference_carried_not_in_file:,} site(s) where the reference genome "
            "carries a ClinVar variant allele have no record in this VCF. A person "
            "homozygous for that allele has no record there either, so these sites were "
            "not assessed; a gVCF or an all-sites VCF says which."
        )
    if stats.malformed_rows:
        lines.append(f"{stats.malformed_rows:,} malformed row(s) were skipped.")
    if stats.no_genotype_rows:
        lines.append(
            f"{stats.no_genotype_rows:,} row(s) had no genotype for this sample and were "
            "not assessed."
        )
    if stats.unusable_genotype_calls:
        lines.append(
            f"{stats.unusable_genotype_calls:,} call(s) had a genotype that names no allele "
            "of its record and were not assessed."
        )
    if stats.symbolic_allele_calls:
        lines.append(
            f"{stats.symbolic_allele_calls:,} call(s) named a symbolic allele (such as "
            "<NON_REF>) and were not assessed."
        )
    if stats.gvcf_block_low_quality_targets:
        lines.append(
            f"{stats.gvcf_block_low_quality_targets:,} watched SNV target(s) inside gVCF "
            f"reference blocks were left unassessed because block quality was below "
            f"GQ {stats.min_gq} or depth was missing or zero."
        )
    if stats.symbolic_rows:
        lines.append(
            f"{stats.symbolic_rows:,} structural-variant / copy-number record(s) were "
            "not assessed: Allelix annotates SNVs and indels."
        )
    if not stats.is_gvcf:
        lines.append(
            "This VCF has no reference blocks, so a position without a record may be "
            "reference or may not have been covered. Only explicit no-calls are listed."
        )
    return lines


def array_quality_lines(
    stats: ArrayInputStats | None, probe_classes: dict[str, int] | None
) -> list[str]:
    """Plain-language lines on the array calls ClinVar cannot match (ADR-0051).

    Shared by the terminal and HTML output. Empty for VCF input, or when
    there is nothing to say.
    """
    lines: list[str] = []
    i_probes = probe_classes.get("i_probes_at_plp_loci", 0) if probe_classes else 0
    if i_probes:
        lines.append(
            f"{i_probes:,} vendor probe(s) without an rsID (such as i5000123) sit where "
            "ClinVar classifies the variant as Pathogenic or Likely pathogenic. They are "
            "not matched to ClinVar: nothing confirms that a probe tests that variant."
        )
    foreign = probe_classes.get("foreign_allele_calls_at_plp_loci", 0) if probe_classes else 0
    if foreign:
        lines.append(
            f"{foreign:,} call(s) sit where ClinVar classifies a variant as Pathogenic or "
            "Likely pathogenic, but name a base that is not one of their own rsID's alleles "
            "there (in the rsID identity table, ClinVar or gnomAD). ClinVar compared them "
            "only with their own rsID's rows."
        )
    unknown = probe_classes.get("unknown_allele_calls_at_plp_loci", 0) if probe_classes else 0
    if unknown:
        lines.append(
            f"{unknown:,} call(s) sit where ClinVar classifies a variant as Pathogenic or "
            "Likely pathogenic, under an rsID whose alleles there no source knows. ClinVar "
            "did not take the variant there for theirs."
        )
    if stats is not None and stats.di_calls:
        at_plp = probe_classes.get("di_calls_at_plp_rsids", 0) if probe_classes else 0
        lines.append(
            f"{stats.di_calls:,} call(s) are written as D or I (a deletion or an "
            "insertion), which Allelix cannot match to ClinVar"
            + (
                f"; {at_plp:,} of them at rsIDs ClinVar classifies as Pathogenic or "
                "Likely pathogenic."
                if at_plp
                else "."
            )
        )
    return lines


def placement_lines(placement: PlacementStats | None) -> list[str]:
    """Plain-language lines on how a position-less file's rows were placed (ADR-0069).

    Shared by the terminal and HTML output. Empty for files with positions.
    """
    from allelix.annotators._placement import UNPLACED_WORDS

    if placement is None:
        return []
    lines = [
        f"The file has no positions: {placement.placed:,} of {placement.rows:,} rows "
        f"were placed on {placement.build} from the rsID identity table"
        + (
            f", {placement.complemented:,} of them complemented to the forward strand."
            if placement.complemented
            else "."
        )
    ]
    if placement.unplaced_total:
        reasons = "; ".join(
            f"{count:,} {UNPLACED_WORDS[reason]}"
            for reason, count in placement.unplaced.items()
            if count
        )
        lines.append(
            f"{placement.unplaced_total:,} row(s) could not be placed ({reasons}). "
            "Position-keyed sources skip them; SNPedia, ClinPGx and the GWAS Catalog still "
            "look them up by rsID, under their own strand checks."
        )
    return lines


def input_left_unchecked(
    stats: VcfQualityStats | None,
    array_stats: ArrayInputStats | None,
    probe_classes: dict[str, int] | None,
) -> bool:
    """True when the input-quality lines report calls that were not checked.

    The counterpart of ``vcf_quality_lines`` and ``array_quality_lines``
    for the HTML summary line: rows excluded, no-calls, and calls not
    assessed by every source count. The notes that only describe the
    file (no reference blocks, kept filtered rows, trimmed matches,
    reference-carried calls made) do not.
    """
    if stats is not None and (
        (stats.filtered_rows and not stats.kept_filtered)
        or stats.low_quality_calls
        or stats.spanning_deletion_calls
        or stats.half_calls
        or stats.split_site_half_calls
        or stats.clinvar_ref_mismatches
        or stats.reference_source_conflicts
        or stats.reference_ploidy_conflicts
        or stats.reference_carried_not_in_file
        or stats.malformed_rows
        or stats.no_genotype_rows
        or stats.unusable_genotype_calls
        or stats.symbolic_allele_calls
        or stats.symbolic_rows
        or stats.gvcf_block_low_quality_targets
    ):
        return True
    if probe_classes and (
        probe_classes.get("i_probes_at_plp_loci", 0)
        or probe_classes.get("foreign_allele_calls_at_plp_loci", 0)
        or probe_classes.get("unknown_allele_calls_at_plp_loci", 0)
    ):
        return True
    return bool(array_stats is not None and array_stats.di_calls)


# How each declared input method is described to the user.
_METHOD_LABELS: dict[str, str] = {
    "low-pass-wgs-imputed": (
        "low-pass whole genome sequencing (about 2x coverage); genotypes are imputed"
    ),
    "array-imputed": (
        "a genotyping array extended by imputation; most genotypes are imputed, not measured"
    ),
    "vcf-imputed": (
        "imputed: the VCF header declares imputation fields (Minimac, Beagle or GLIMPSE), so most "
        "genotypes are imputed, not measured"
    ),
}


def input_method_label(method: str) -> str:
    """Plain-language provenance for a declared input method, or "" if none."""
    if not method:
        return ""
    return _METHOD_LABELS.get(method, method)


def is_imputed(method: str) -> bool:
    """True when the input's genotypes are imputed rather than directly called."""
    return method.endswith("-imputed")


# ADR-0076: Concise 2-line research and educational notice for ClinPGx sections.
SINGLE_SNP_PGX_NOTICE = (
    "Single-SNP pharmacogenomic lookups do not phase multi-variant star alleles "
    "or detect CYP2D6 copy-number or hybrid structural variants.\n"
    "Research and educational reference only — confirm any pharmacogenomic finding "
    "with a dedicated star-allele assay before making medication decisions."
)


def unplaced_contig_line(count: int) -> str:
    """Return a summary line for calls on unplaced/unknown contigs, or '' when 0."""
    if count <= 0:
        return ""
    noun = (
        "call on an unplaced or unknown contig"
        if count == 1
        else "calls on unplaced or unknown contigs"
    )
    return (
        f"{count:,} {noun} (not on chromosomes 1-22, X, Y, or MT); "
        "coordinate-based lookups cover canonical chromosomes only."
    )
