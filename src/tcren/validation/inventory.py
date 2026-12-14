"""Stream private/local coordinate collections and retain sequence-match provenance."""

from contextlib import closing, contextmanager
import gzip
import hashlib
from pathlib import Path
import tarfile
from tempfile import TemporaryDirectory

from ..structure.io import is_structure_file


def coordinate_stream(root, *, member_name=None):
    """Yield source identity and PDB text, optionally for one exact tar member."""
    root = Path(root)
    for path in [root] if root.is_file() else sorted(root.rglob("*")):
        if not path.is_file() or path.name.startswith("._"):
            continue
        if path.name.endswith(".pdb") and member_name is None:
            yield str(path), path.read_text(encoding="utf-8")
        elif path.name.endswith(".pdb.gz") and member_name is None:
            with gzip.open(path, "rt", encoding="utf-8") as handle:
                yield str(path), handle.read()
        elif path.name.endswith((".tgz", ".tar.gz")):
            with tarfile.open(path, "r|gz") as archive:
                for member in archive:
                    if (
                        (member_name is None or member.name == member_name)
                        and member.isfile()
                        and member.name.endswith(".pdb")
                        and is_structure_file(member.name)
                    ):
                        yield f"{path}::{member.name}", archive.extractfile(member).read().decode()


@contextmanager
def verified_reference(source, coordinate_sha256):
    """Yield a temporary PDB verified against an inventory's source PDB text hash.

    The source is a retained PDB or PDB.gz path, or `archive.tar.gz::member.pdb`.
    A missing source/member raises FileNotFoundError. Duplicate member names and
    checksum mismatches raise ValueError. Archive paths are never extracted.
    """
    filename, separator, member = str(source).partition("::")
    path = Path(filename)
    if not path.is_file() or (separator and not member):
        raise FileNotFoundError(f"Reference source unavailable: {source}")
    matches = coordinate_stream(path, member_name=member if separator else None)
    with closing(matches):
        match = next(matches, None)
        if match is None or (not separator and match[0] != str(path)):
            raise FileNotFoundError(f"Reference coordinate unavailable: {source}")
        if next(matches, None) is not None:
            raise ValueError(f"Ambiguous reference source: {source}")
    data = match[1].encode("utf-8")
    if hashlib.sha256(data).hexdigest() != coordinate_sha256:
        raise ValueError(f"Reference coordinate checksum mismatch: {source}")
    with TemporaryDirectory(prefix="tcren-reference-") as directory:
        local = Path(directory) / "reference.pdb"
        local.write_bytes(data)
        yield local


def compatible_sequence_span(sequence, query, terminal_budget=0, *, reject_ambiguous=False):
    """Unique exact shared span, allowing only a stated number of missing query termini.

    No substitutions or internal deletions; repeated/ambiguous spans return None.
    Ambiguity is rejected at the first matching truncation level, including repeated
    alternatives beside a unique span. Extra reference termini are allowed.
    Set reject_ambiguous for role assignment that must distinguish ambiguity
    from absent identity across several candidate coordinate chains.
    """
    if not query or terminal_budget < 0 or terminal_budget >= len(query):
        raise ValueError("nonempty query and terminal budget smaller than query length required")
    for missing in range(terminal_budget + 1):
        matches = []
        for left in range(missing + 1):
            right = missing - left
            fragment = query[left : len(query) - right]
            start = sequence.find(fragment)
            if start >= 0:
                if sequence.find(fragment, start + 1) >= 0:
                    if reject_ambiguous:
                        raise ValueError("Ambiguous repeated sequence span")
                    return None
                matches.append(dict(reference_start=start, input_start=left, length=len(fragment)))
        if matches:
            if len({tuple(sorted(row.items())) for row in matches}) == 1:
                return matches[0]
            if reject_ambiguous:
                raise ValueError("Ambiguous alternative terminal spans")
            return None
    return None
