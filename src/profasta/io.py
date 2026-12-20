"""FASTA file I/O.

This module provides functionality for parsing and writing FASTA files.

Classes:
    AbstractFastaRecord (Protocol): Interface for a protein record in a FASTA file.
    FastaRecord: Representation of a protein record in a FASTA file.

Functions:
    parse_fasta: Parse a FASTA file or path and yield FastaRecords.
    write_fasta: Write FastaRecords to a file object or file path.
    make_record_string: Create a FASTA string from a header and a sequence.
"""

from __future__ import annotations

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


def parse_fasta(
    file_object: IO[str] | str | os.PathLike[str],
) -> Generator[FastaRecord, None, None]:
    """Parse a FASTA file or file path and yield `FastaRecord` objects.

    Lines starting with `'>'` are header lines and all other lines are sequence lines.
    Blank lines and `';'` comment lines before the first header line are ignored.
    Multiple sequence lines are joined into one sequence string. All whitespace is
    removed from sequences, sequences are converted to uppercase, and trailing `'*'`
    characters are removed. Other characters (such as digits, `'-'`, or internal `'*'`)
    are kept. A leading UTF-8 byte order mark (BOM) is ignored, and LF, CRLF and CR
    line endings are accepted. When given a path, the file is read as UTF-8 text on
    first iteration.

    Args:
        file_object: An open text file object or a path to a FASTA file. A `str` is
            always treated as a file path, never as FASTA text; pass
            `io.StringIO(text)` to parse a string.

    Yields:
        A `FastaRecord` for each entry in the FASTA input.

    Raises:
        ValueError: If the input contains text but no header line. An empty input, or
            one that contains only whitespace, yields no records instead.
        ValueError: If text other than blank lines or `';'` comment lines appears
            before the first header line.
        ValueError: If `file_object` is a path and the file is not UTF-8 encoded.
    """
    if isinstance(file_object, (str, os.PathLike)):
        try:
            with open(file_object, encoding="utf-8") as file:
                fasta_text = file.read()
            yield from _parse_fasta_text(fasta_text)
        except UnicodeDecodeError as error:
            raise ValueError(
                f"Could not read '{file_object}', because it is not UTF-8 encoded. "
                f"Save the file with UTF-8 encoding and try again."
            ) from error
        except ValueError as error:
            raise ValueError(f"Could not read '{file_object}': {error}") from error
    else:
        yield from _parse_fasta_text(file_object.read())


def write_fasta(
    file_object: IO[str] | str | os.PathLike[str],
    fasta_records: Iterable[AbstractFastaRecord],
    line_width: int = 60,
    append: bool = False,
) -> None:
    """Write FASTA records to an open file object or a file path.

    When given a path, writes UTF-8 text with LF line endings and creates missing
    parent directories. All records are read before the output path is opened, so
    writing a file in place (for example `write_fasta(path, parse_fasta(path))`) keeps
    its entries. To rewrite a file in place, pass its path rather than an open file,
    because opening the file for writing deletes its content first. When appending to a
    path that does not end with a newline, adds one first so that the first new record
    starts on its own line. For an open file object, the caller must ensure any
    existing content ends with a newline.

    Args:
        file_object: An open text file object or a path to the output FASTA file. A
            `str` is always treated as a file path.
        fasta_records: The FASTA records to write.
        line_width: The number of sequence characters per line. If -1, the sequence is
            not split into multiple lines. Defaults to 60.
        append: If True, adds the records to the end of an existing file when
            `file_object` is a path. Otherwise, creates or overwrites the file. Not
            supported for open file objects. Defaults to False.

    Raises:
        ValueError: If `line_width` is neither -1 nor a positive number. An existing
            file is not changed in this case.
        ValueError: If `append` is True and `file_object` is an open file object.
    """
    # Check before opening the file, because opening it with "w" deletes its content.
    _check_line_width(line_width)

    if isinstance(file_object, (str, os.PathLike)):
        # Consume records before opening so in-place rewrites do not truncate input.
        records = list(fasta_records)
        output_path = pathlib.Path(file_object)
        output_path.parent.mkdir(parents=True, exist_ok=True)
        add_newline = append and _is_missing_final_newline(output_path)
        mode = "a" if append else "w"
        with open(output_path, mode, encoding="utf-8", newline="\n") as file:
            if add_newline:
                file.write("\n")
            _write_fasta_records(file, records, line_width)
    else:
        if append:
            raise ValueError(
                "append=True is only supported when writing to a file path. Pass a "
                "file path instead of an open file object."
            )
        _write_fasta_records(file_object, fasta_records, line_width)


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


def _parse_fasta_text(fasta_text: str) -> Generator[FastaRecord, None, None]:
    """Parse raw FASTA text and yield `FastaRecord` objects."""
    fasta_text = fasta_text.removeprefix("\ufeff")
    if "\r" in fasta_text:
        fasta_text = fasta_text.replace("\r\n", "\n").replace("\r", "\n")
    if not fasta_text.startswith("\n"):
        fasta_text = "\n" + fasta_text

    preamble, *blocks = fasta_text.split("\n>")
    if not blocks and preamble.strip():
        raise ValueError(
            "No FASTA entries found, because no line starts with '>'. Check that this "
            "is a FASTA file and that there is no space before '>'."
        )
    for line in preamble.split("\n"):
        if line.strip() and not line.startswith(";"):
            preview = line if len(line) <= 60 else f"{line[:60]}..."
            raise ValueError(
                f"Unexpected text before the first FASTA header: {preview!r}. "
                f"Check for stray text or a leading space before '>'."
            )

    for block in blocks:
        lines = block.split("\n")
        header = lines[0].strip()
        sequence = "".join("".join(lines[1:]).split()).rstrip("*").upper()
        yield FastaRecord(header, sequence)


def _write_fasta_records(
    file_object: IO[str],
    fasta_records: Iterable[AbstractFastaRecord],
    line_width: int,
) -> None:
    """Write FASTA records to an open file object."""
    for entry in fasta_records:
        record_str = make_record_string(entry.header, entry.sequence, line_width)
        file_object.write(record_str + "\n")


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
