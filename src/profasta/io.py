"""FASTA file I/O.

This module provides functionality for parsing and writing FASTA files.

Classes:
    AbstractFastaRecord (Protocol): Interface for a protein record in a FASTA file.
    FastaRecord: Representation of a protein record in a FASTA file.

Functions:
    parse_fasta: Parse a FASTA file object and yield FastaRecords.
    write_fasta: Write a list of FastaRecords to a file object.
    write_fasta_file: Write a list of FastaRecords to a file path.
"""

import os
import pathlib
from collections.abc import Generator, Iterable
from dataclasses import dataclass
from typing import IO, Protocol


class AbstractFastaRecord(Protocol):
    """Abstract FASTA file record.

    Attributes:
        header: The FASTA header, not containing the starting ">" character.
        sequence: The amino acid sequence.
    """

    header: str
    sequence: str


@dataclass
class FastaRecord:
    """FASTA file record.

    Attributes:
        header: The FASTA header, not containing the starting ">" character.
        sequence: The amino acid sequence.
    """

    header: str
    sequence: str


def parse_fasta(file_object: IO[str]) -> Generator[FastaRecord, None, None]:
    """Parse a FASTA file object and yield FastaRecords.

    Lines starting with ">" are header lines, all others are sequence lines.
    Each header line is followed by one or multiple sequence lines. Multiple sequence
    lines are joined by removing new line characters into one single sequence string.
    Sequence strings are converted to uppercase and spaces and trailing "*" characters
    are removed. A leading UTF-8 byte order mark (BOM) is ignored, and LF, CRLF and CR
    line endings are accepted.

    Args:
        file_object: A file object to parse.

    Yields:
        Yields FastaRecords.

    Raises:
        ValueError: If the file object contains text but no header line. An empty file
            object, or one that contains only whitespace, yields no records instead.
    """
    fasta_text = file_object.read().removeprefix("\ufeff")
    if "\r" in fasta_text:
        fasta_text = fasta_text.replace("\r\n", "\n").replace("\r", "\n")
    if not fasta_text.startswith("\n"):
        fasta_text = "\n" + fasta_text

    preamble, *blocks = fasta_text.split("\n>")
    if not blocks and preamble.strip():
        raise ValueError(
            "No FASTA entries found, because no line starts with '>'. Check that this "
            "is a FASTA file."
        )

    for block in blocks:
        lines = block.split("\n")
        header = lines[0].strip()
        sequence = "".join(lines[1:]).replace(" ", "").rstrip("*").upper()
        yield FastaRecord(header, sequence)


def write_fasta(
    file_object: IO[str],
    fasta_records: Iterable[AbstractFastaRecord],
    line_width: int = 60,
):
    """Write a list of FASTA entries to a file object.

    Args:
        file_object: A file object to write to.
        fasta_records: A list of FastaRecords.
        line_width: The number of sequence characters per line, the default value is 60.
            If -1, the sequence is not split into multiple lines.

    Raises:
        ValueError: If `line_width` is neither -1 nor a positive number.
    """
    _check_line_width(line_width)
    for entry in fasta_records:
        record_str = make_record_string(entry.header, entry.sequence, line_width)
        file_object.write(record_str + "\n")


def write_fasta_file(
    path: str | os.PathLike[str],
    fasta_records: Iterable[AbstractFastaRecord],
    append: bool = False,
    line_width: int = 60,
) -> None:
    """Write FASTA records to a file path, as UTF-8 text with LF line endings.

    Creates missing parent directories. When appending to a file that does not end with
    a newline, adds one first, so that the first new record starts on its own line.

    Args:
        path: The path to the output FASTA file.
        fasta_records: The FASTA records to write.
        append: If True, adds the records to the end of an existing file. Otherwise,
            creates or overwrites the file. Defaults to False.
        line_width: The number of sequence characters per line. If -1, the sequence is
            not split into multiple lines. Defaults to 60.

    Raises:
        ValueError: If `line_width` is neither -1 nor a positive number. An existing
            file is not changed in this case.
    """
    # Check before opening the file, because opening it with "w" deletes its content.
    _check_line_width(line_width)

    output_path = pathlib.Path(path)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    add_newline = append and _is_missing_final_newline(output_path)
    mode = "a" if append else "w"
    with open(output_path, mode, encoding="utf-8", newline="\n") as file:
        if add_newline:
            file.write("\n")
        write_fasta(file, fasta_records, line_width)


def make_record_string(header: str, sequence: str, line_width: int = -1) -> str:
    """Create a FASTA string from a header and a sequence.

    Args:
        header: The header string, not containing the starting ">" character.
        sequence: The sequence string.
        line_width: The number of sequence characters per line, the default value is -1.
            If -1, the sequence is not split into multiple lines.

    Returns:
        A FASTA entry string as it appears in a FASTA file.

    Raises:
        ValueError: If `line_width` is neither -1 nor a positive number.
    """
    _check_line_width(line_width)
    lines = [f">{header}"]
    if line_width == -1:
        lines.append(sequence)
    else:
        lines.extend(
            [sequence[i : i + line_width] for i in range(0, len(sequence), line_width)]
        )
    return "\n".join(lines)


def _check_line_width(line_width: int) -> None:
    """Raise a ValueError if `line_width` is neither -1 nor a positive number."""
    if line_width != -1 and line_width < 1:
        raise ValueError(
            f"Invalid line_width {line_width!r}. Must be a positive number of sequence "
            f"characters per line, or -1 to write each sequence on a single line."
        )


def _is_missing_final_newline(path: pathlib.Path) -> bool:
    """Return True if the file exists, is not empty and does not end with a newline."""
    if not path.exists() or path.stat().st_size == 0:
        return False
    with open(path, "rb") as file:
        file.seek(-1, os.SEEK_END)
        return file.read(1) != b"\n"
