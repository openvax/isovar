"""Sequenced segments are observations; SAM placements are hypotheses.

Collected reads carry immutable ``(segment_id, alignment_id)`` pairs.
Segment IDs are (read group, QNAME, first/last-segment flag bits); alignment
IDs are (reference ID, reference start, CIGAR, reverse strand). Legacy
caller-created reads without this metadata retain their original semantics.
"""

from hashlib import sha256


def read_group(read):
    """SAM read group of a pysam record, or "" when it has no RG tag."""
    return read.get_tag("RG") if read.has_tag("RG") else ""


def scoped_read_group(read, *, library_id=None):
    """Return read group, scoped by ``library_id`` when pooling multiple libraries."""
    group = read_group(read)
    if library_id is None:
        library_id = getattr(read, "library_id", None)
    if library_id is None:
        return group
    return (library_id, group)


def source_alignments_from_pysam(read, name, *, library_id=None, cigar_string=None):
    """The (segment ID, alignment ID) pair identifying one SAM record.

    When ``library_id`` is provided (for explicitly pooled technical libraries),
    the read-group component is scoped as ``(library_id, read_group)`` so
    identical QNAMEs or read-group names across files never collide.
    """
    group = scoped_read_group(read, library_id=library_id)
    segment = read.flag & 0xC0 if read.is_paired else 0
    cigar = read.cigarstring if cigar_string is None else cigar_string
    return (((group, name, segment), (
        read.reference_id, read.reference_start, cigar,
        read.is_reverse)),)


def segment_identity(read, *, library_id=None):
    """(read group, QNAME, mate bits): one sequenced segment in one library."""
    return (
        scoped_read_group(read, library_id=library_id),
        read.query_name,
        read.flag & 0xC0 if read.is_paired else 0,
    )


def read_fragment_key(read):
    """Library- and read-group-scoped fragment key for mate grouping."""
    source_alignments = getattr(read, "source_alignments", ())
    if source_alignments:
        return source_alignments[0][0][:2]
    return getattr(read, "name", read)


def source_library_ids(reads):
    """Sorted unique library IDs present on library-scoped reads."""
    libraries = set()
    for read in reads:
        for seg_key, _ in getattr(read, "source_alignments", ()):
            group = seg_key[0]
            if isinstance(group, tuple) and len(group) == 2:
                libraries.add(group[0])
    return tuple(sorted(libraries))


def source_read_ids(read):
    """Segment IDs of the SAM records behind a read (empty for legacy objects)."""
    return {key for key, _ in getattr(read, "source_alignments", ())}


def allele_read_mate_label(read):
    """Human-readable mate/segment label derived from ``source_alignments``.

    Parameters
    ----------
    read : AlleleRead or LocusRead
        Read observation carrying optional ``source_alignments`` metadata.

    Returns
    -------
    str or None
        ``"R1"`` for first-in-pair, ``"R2"`` for second-in-pair, ``"R1+R2"``
        for merged overlapping mates (or both pair bits set), ``"unpaired"``
        for single-end/unpaired records, or ``None`` when no SAM provenance is
        attached.
    """
    keys = source_read_ids(read)
    if not keys:
        return None
    bits = {key[2] for key in keys}
    if bits == {0}:
        return "unpaired"
    has_r1 = any(bit & 0x40 for bit in bits)
    has_r2 = any(bit & 0x80 for bit in bits)
    if has_r1 and has_r2:
        return "R1+R2"
    if has_r1:
        return "R1"
    if has_r2:
        return "R2"
    return "unpaired"


def count_reads(reads):
    """Count each sequenced segment once, including merged mates."""
    identities = set()
    legacy_count = 0
    for read in reads:
        alignments = getattr(read, "source_alignments", ())
        if alignments:
            for key, _ in alignments:
                identities.add(key)
        else:
            legacy_count += getattr(read, "source_read_count", 1)
    return len(identities) + legacy_count


def observation_groups(reads):
    """Deduplicate placements without changing merged-pair coverage semantics.

    A collapsed pair contributes one coverage observation, while two separate
    mates contribute two. A retained single-mate view cannot count again when
    its exact placement is already represented by a collapsed pair.
    """
    reads = list(reads)
    merged = {}
    for read in reads:
        keys = frozenset(source_read_ids(read))
        if len(keys) > 1:
            merged.update((key, keys) for key in keys)
    groups = {}
    for read in reads:
        keys = source_read_ids(read)
        if keys:
            key = next(iter(keys))
            key = merged.get(key, frozenset([key]))
        else:
            key = read
        groups.setdefault(key, []).append(read)
    return list(groups.values())


def fragment_ids(reads):
    """Read-group-aware fragment keys, with raw names for legacy objects."""
    result = set()
    for read in reads:
        alignments = getattr(read, "source_alignments", ())
        if alignments:
            for key, _ in alignments:
                result.add(key[:2])
        else:
            result.add(getattr(read, "name", read))
    return result


def alignment_constraints(reads):
    """Map segments to their selected placements, rejecting self-extension."""
    result = {}
    for read in reads:
        for key, placement in getattr(read, "source_alignments", ()):
            if key in result and result[key] != placement:
                raise ValueError("Alternative alignments of one segment cannot support one assembly")
            result[key] = placement
    return result


def compatible_alignments(constraints, reads):
    """Whether adding these observations selects at most one placement/segment."""
    combined = dict(constraints)
    for read in reads:
        for key, placement in getattr(read, "source_alignments", ()):
            if key in combined and combined[key] != placement:
                return False
            combined[key] = placement
    return True


def partition_read_alignments(reads):
    """Keep incompatible placements separate when grouping identical cDNA."""
    reads_list = list(reads)
    if len(reads_list) <= 1:
        return [set(reads_list)] if reads_list else []
    seen = {}
    has_conflict = False
    for read in reads_list:
        for key, value in getattr(read, "source_alignments", ()):
            prev = seen.get(key)
            if prev is None:
                seen[key] = value
            elif prev != value:
                has_conflict = True
                break
        if has_conflict:
            break
    if not has_conflict:
        return [set(reads_list)]
    groups = []
    for read in sorted(reads_list, key=read_sort_key):
        placements = getattr(read, "source_alignments", ())
        for constraints, group in groups:
            if all(key not in constraints or constraints[key] == value
                   for key, value in placements):
                constraints.update(placements)
                group.add(read)
                break
        else:
            groups.append((dict(placements), {read}))
    return [group for _, group in groups]


def read_sort_key(read):
    """Stable ordering for alternative observations (also accepts legacy mocks)."""
    return (tuple(getattr(read, "source_alignments", ())),
            getattr(read, "name", read if isinstance(read, str) else ""),
            getattr(read, "prefix", ""), getattr(read, "allele", ""),
            getattr(read, "suffix", ""))


def sam_record_id(read):
    """Hash one original SAM payload independently of header contig ordering.

    Parameters
    ----------
    read : pysam.AlignedSegment
        Original alignment payload.

    Returns
    -------
    str
        SHA-256 of the SAM text. This is record provenance, not a segment,
        fragment or molecule identity; use segment_identity for counting.
    """
    return sha256(read.to_string().encode()).hexdigest()
