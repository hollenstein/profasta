"""Module for managing protein entries derived from FASTA files.

This module provides a ProteinDatabase class for managing protein entries derived from
FASTA files. The database can be used to import FASTA files, access the protein entries
by their identifier, and write the protein entries back to a FASTA file.

Classes:
    AbstractDatabaseEntry (Protocol): Interface for representing a protein entry.
    DatabaseEntry: Representation of a protein entry.
    ProteinDatabase: A database for managing protein entries derived from FASTA files.
"""

from __future__ import annotations

import inspect
import logging
import os
import pathlib
from collections import Counter
from collections.abc import Callable, Iterator, Mapping
from dataclasses import dataclass
from typing import (
    Protocol,
    Self,
)

import profasta.io
from profasta.parser import (
    AbstractHeaderParser,
    AbstractHeaderWriter,
    UniprotLikeParser,
    get_parser,
    get_writer,
)

logger = logging.getLogger(__name__)


class AbstractDatabaseEntry(Protocol):
    """A protein entry derived from a protein record in a FASTA file."""

    identifier: str
    header: str
    sequence: str
    header_fields: dict[str, str]


@dataclass
class DatabaseEntry:
    """A protein entry derived from a protein record in a FASTA file."""

    identifier: str
    header: str
    sequence: str
    header_fields: dict[str, str]


class ProteinDatabase(Mapping[str, AbstractDatabaseEntry]):
    """A database for storing protein entries derived from FASTA files.

    This class provides functionality for managing a collection of protein entries
    derived from FASTA files. It allows for importing protein entries from FASTA files,
    adding new entries, and exporting entries back to FASTA format.

    The class implements a dict-like interface:
    - Access entries by identifier: `db[identifier]`
    - Safe access with default: `db.get(identifier, default)`
    - Check membership: `identifier in db`
    - Iterate over identifiers: `for identifier in db`
    - Iterate over entries: `db.keys()`, `db.values()`, `db.items()`
    - Get database size: `len(db)`
    - Check if non-empty: `bool(db)` or `if db:`

    Attributes:
        added_fasta_files: List of FASTA files that have been imported into the
            database.
        skipped_fasta_entries: Dictionary mapping added FASTA names to lists of FASTA
            entry headers that could not be parsed by the header parser, and thus were
            not added to the database. Files with the same name share one list.
    """

    added_fasta_files: list[str]
    skipped_fasta_entries: dict[str, list[str]]

    def __init__(self) -> None:
        self._db: dict[str, AbstractDatabaseEntry] = {}
        self.added_fasta_files = []
        self.skipped_fasta_entries = {}

    @classmethod
    def from_fasta(
        cls,
        *paths: str | os.PathLike[str],
        header_parser: str
        | AbstractHeaderParser
        | type[AbstractHeaderParser] = "uniprot_like",
        overwrite: bool = False,
        skip_invalid: bool = False,
    ) -> Self:
        """Create a ProteinDatabase from one or more FASTA files.

        A convenience constructor that creates a new database and immediately populates
        it by calling `.add_fasta` for each supplied path. All paths are parsed with the
        same `header_parser`.

        Args:
            *paths: One or more paths to FASTA files to import.
            header_parser: Registered parser name or a parser class or instance with a
                `parse` method. Defaults to `'uniprot_like'`, which ignores unknown and
                invalid tags. Use `'uniprot'` to check that headers follow the standard
                UniProt format, or `'default'` for other headers.
            overwrite: If True, overwrite existing entries with duplicate identifiers.
                If an identifier occurs more than once in a file, the last entry is
                kept. If False, a KeyError is raised before any entries of the file are
                added, if an identifier is already present in the database or occurs
                more than once in the file.
            skip_invalid: If True, entries with a non-parsable header are skipped. If
                False, a ValueError is raised when an entry is encountered which header
                could not be parsed by the header_parser. Headers of skipped entries are
                stored in the skipped_fasta_entries attribute.

        Returns:
            A `ProteinDatabase` with all entries from the supplied FASTA files.

        Raises:
            TypeError: If any argument in `paths` is not a `str` or `os.PathLike`, for
                example a list or generator of paths (pass `from_fasta(*paths)`
                instead).
            TypeError: If `header_parser` is neither a `str` nor a class or instance
                with a callable `parse` method.
            KeyError: If `header_parser` is a `str` that is not registered in the
                parser registry.
            KeyError: If `overwrite` is `False` and a duplicate identifier is found
                within a file or across the imported files.
            ValueError: If `skip_invalid` is `False` and a FASTA header cannot be parsed
                by `header_parser`.
            ValueError: If the file is not UTF-8 encoded, contains text before the first
                header, or contains text but no FASTA entries. This is raised regardless
                of `skip_invalid`.
        """
        for path in paths:
            if not isinstance(path, (str, os.PathLike)):
                raise TypeError(
                    f"from_fasta() expects file paths (str or os.PathLike), not "
                    f"{type(path).__name__}. To pass several paths, unpack them: "
                    f"from_fasta(*paths)."
                )
        db = cls()
        for path in paths:
            db.add_fasta(
                path,
                header_parser,
                overwrite=overwrite,
                skip_invalid=skip_invalid,
            )
        return db

    def add_fasta(
        self,
        path: str | os.PathLike[str],
        header_parser: str
        | AbstractHeaderParser
        | type[AbstractHeaderParser] = "uniprot_like",
        fasta_name: str | None = None,
        overwrite: bool = False,
        skip_invalid: bool = False,
    ) -> None:
        """Add protein entries from a FASTA file to the database.

        Args:
            path: The path to the FASTA file.
            header_parser: Registered parser name or a parser class or instance with a
                `parse` method. Defaults to `'uniprot_like'`, which ignores unknown and
                invalid tags. Use `'uniprot'` to check that headers follow the standard
                UniProt format, or `'default'` for other headers.
            fasta_name: Optional name for the FASTA file. If not provided, the filename
                will be used instead.
            overwrite: If True, overwrite existing entries with duplicate identifiers.
                If an identifier occurs more than once in a file, the last entry is
                kept. If False, a KeyError is raised before any entries of the file are
                added, if an identifier is already present in the database or occurs
                more than once in the file.
            skip_invalid: If True, entries with a non-parsable header are skipped. If
                False, a ValueError is raised when an entry is encountered which header
                could not be parsed by the header_parser. Headers of skipped entries are
                stored in the skipped_fasta_entries attribute.

        Raises:
            TypeError: If `header_parser` is neither a `str` nor a class or instance
                with a callable `parse` method.
            KeyError: If `header_parser` is a `str` that is not registered in the
                parser registry.
            KeyError: If `overwrite` is `False` and a duplicate identifier is found
                within a file or across the imported files.
            ValueError: If `skip_invalid` is `False` and a FASTA header cannot be parsed
                by `header_parser`.
            ValueError: If the file is not UTF-8 encoded, contains text before the first
                header, or contains text but no FASTA entries. This is raised regardless
                of `skip_invalid`.
        """
        fasta_name = fasta_name if fasta_name is not None else pathlib.Path(path).name
        parser, parser_name = _resolve_header_parser(header_parser)
        parsed_protein_entries: list[DatabaseEntry] = []
        skipped_entry_headers: list[str] = []

        for record_index, fasta_record in enumerate(
            profasta.io.parse_fasta(path), start=1
        ):
            try:
                parsed_header = parser.parse(fasta_record.header)
            except ValueError as error:
                if skip_invalid:
                    skipped_entry_headers.append(fasta_record.header)
                    continue
                reason = f" {error}" if str(error) else ""
                suggestion = (
                    " For non-UniProt headers, use header_parser='default' or pass a "
                    "custom parser."
                    if parser is UniprotLikeParser
                    else ""
                )
                raise ValueError(
                    f"FASTA header of entry {record_index} in '{fasta_name}' could "
                    f"not be parsed with the '{parser_name}' parser: "
                    f"{fasta_record.header!r}.{reason}{suggestion}"
                ) from error
            protein_entry = DatabaseEntry(
                parsed_header.identifier,
                parsed_header.header,
                fasta_record.sequence,
                parsed_header.header_fields,
            )
            parsed_protein_entries.append(protein_entry)

        if not overwrite:
            counts = Counter(entry.identifier for entry in parsed_protein_entries)
            present = [identifier for identifier in counts if identifier in self._db]
            repeated = [identifier for identifier, n in counts.items() if n > 1]
            problems = []
            if present:
                problems.append(
                    f"{len(present)} identifier(s) are already present in the "
                    f"database: {_summarize_identifiers(present)}."
                )
            if repeated:
                problems.append(
                    f"{len(repeated)} identifier(s) occur more than once in the file: "
                    f"{_summarize_identifiers(repeated)}."
                )
            if problems:
                raise KeyError(
                    f"No entries were added from '{fasta_name}'. {' '.join(problems)} "
                    f"Use overwrite=True to keep only the last entry for each "
                    f"identifier."
                )

        self.added_fasta_files.append(fasta_name)
        self.skipped_fasta_entries.setdefault(fasta_name, []).extend(
            skipped_entry_headers
        )
        overwritten: dict[str, None] = {}  # Ordered and without repeated identifiers
        for protein_entry in parsed_protein_entries:
            if protein_entry.identifier in self._db:
                overwritten[protein_entry.identifier] = None
            # add_entry() would log a separate warning for each overwritten entry.
            self._db[protein_entry.identifier] = protein_entry

        if overwritten:
            logger.warning(
                f"Overwrote the entries of {len(overwritten)} identifier(s) in a "
                f"ProteinDatabase while adding '{fasta_name}': "
                f"{_summarize_identifiers(list(overwritten))}."
            )
        if skipped_entry_headers:
            num_skipped = len(skipped_entry_headers)
            num_total = num_skipped + len(parsed_protein_entries)
            logger.warning(
                f"Skipped {num_skipped}/{num_total} entries while adding "
                f"'{fasta_name}' to a ProteinDatabase because their headers could not "
                f"be parsed with the '{parser_name}' parser."
            )

    def add_entry(
        self, protein_entry: AbstractDatabaseEntry, overwrite: bool = False
    ) -> None:
        """Add a protein entry to the database.

        Args:
            protein_entry: The protein entry to add.
            overwrite: If True, overwrite an existing entry with the same identifier.
                If False and an entry with the same identifier already exists, a
                KeyError will be raised.
        """
        if protein_entry.identifier in self._db:
            if overwrite:
                logger.warning(
                    f"Overwriting existing entry with identifier "
                    f"'{protein_entry.identifier}' in ProteinDatabase."
                )
            else:
                raise KeyError(
                    f"Identifier '{protein_entry.identifier}' already in database."
                )

        self._db[protein_entry.identifier] = protein_entry

    def filter(self, condition: Callable[[AbstractDatabaseEntry], bool]) -> Self:
        """Return a new ProteinDatabase containing only entries matching a condition.

        Note that the returned database has empty `added_fasta_files` and
        `skipped_fasta_entries` attributes, as the filtered database is not directly
        derived from any FASTA files.

        Args:
            condition: A callable that takes an `AbstractDatabaseEntry` and returns
                `True` if the entry should be included in the returned database.

        Returns:
            A new instance of `ProteinDatabase` containing only the entries for which
            `condition` returns `True`.
        """
        new_db = type(self)()
        for entry in self._db.values():
            if condition(entry):
                new_db.add_entry(entry)
        return new_db

    def write_fasta(
        self,
        path: str | os.PathLike[str],
        append: bool = False,
        header_writer: str
        | AbstractHeaderWriter
        | type[AbstractHeaderWriter]
        | None = None,
        line_width: int = 60,
    ) -> None:
        """Write all protein entries in the database to a FASTA file.

        Parent directories of `path` are created automatically if they do not exist.

        Args:
            path: The path to write the FASTA file to.
            append: If False, the file is created or overwritten. If True, the entries
                are appended to an existing file. The default value is False.
            header_writer: Registered writer name or a writer class or instance with a
                `write` method. If None (default), writes the original header strings.
            line_width: The number of sequence characters per line, the default value is
                60. If -1, the sequence is not split into multiple lines.

        Raises:
            TypeError: If `header_writer` is neither None, a `str`, nor a class or
                instance with a callable `write` method.
            KeyError: If `header_writer` is a `str` that is not registered in the
                writer registry.
            ValueError: If `line_width` is neither -1 nor a positive number.
        """
        fasta_records: list[profasta.io.AbstractFastaRecord] = []
        if header_writer is None:
            fasta_records = list(self._db.values())
        else:
            writer = _resolve_header_writer(header_writer)
            for protein_entry in self._db.values():
                header = writer.write(protein_entry)
                fasta_records.append(
                    profasta.io.FastaRecord(header, protein_entry.sequence)
                )

        profasta.io.write_fasta(
            path, fasta_records, line_width=line_width, append=append
        )

    def __getitem__(self, key: str) -> AbstractDatabaseEntry:
        return self._db[key]

    def __contains__(self, identifier: object) -> bool:
        return identifier in self._db

    def __iter__(self) -> Iterator[str]:
        return iter(self._db)

    def __len__(self) -> int:
        """Return the number of protein entries in the database."""
        return len(self._db)

    def __repr__(self) -> str:
        """Return a string representation of the ProteinDatabase."""
        num_entries = len(self._db)
        num_files = len(self.added_fasta_files)
        total_skipped = sum(
            len(headers) for headers in self.skipped_fasta_entries.values()
        )

        parts = [f"entries={num_entries}"]
        if num_files > 0:
            parts.append(f"files={num_files}")
        if total_skipped > 0:
            parts.append(f"skipped_entries={total_skipped}")

        return "ProteinDatabase(" + ", ".join(parts) + ")"


def _resolve_header_parser(
    header_parser: str | AbstractHeaderParser | type[AbstractHeaderParser],
) -> tuple[AbstractHeaderParser | type[AbstractHeaderParser], str]:
    """Return a parser object and a readable name for it."""
    if isinstance(header_parser, str):
        return get_parser(header_parser), header_parser
    if isinstance(header_parser, type) and inspect.isfunction(
        inspect.getattr_static(header_parser, "parse", None)
    ):
        raise TypeError(
            f"Invalid header_parser {header_parser!r}. "
            f"'{header_parser.__name__}.parse' is an instance method, not a "
            f"classmethod. Pass an instance ({header_parser.__name__}()) or decorate "
            f"'parse' with @classmethod."
        )
    if callable(getattr(header_parser, "parse", None)):
        return header_parser, _format_object_name(header_parser)
    raise TypeError(
        f"Invalid header_parser {header_parser!r}. Expected a registered parser name "
        f"or a class or instance with a 'parse' method (plain functions are not "
        f"supported)."
    )


def _resolve_header_writer(
    header_writer: str | AbstractHeaderWriter | type[AbstractHeaderWriter],
) -> AbstractHeaderWriter | type[AbstractHeaderWriter]:
    """Return a writer object from a registered name, class, or instance."""
    if isinstance(header_writer, str):
        return get_writer(header_writer)
    if isinstance(header_writer, type) and inspect.isfunction(
        inspect.getattr_static(header_writer, "write", None)
    ):
        raise TypeError(
            f"Invalid header_writer {header_writer!r}. "
            f"'{header_writer.__name__}.write' is an instance method, not a "
            f"classmethod. Pass an instance ({header_writer.__name__}()) or decorate "
            f"'write' with @classmethod."
        )
    if callable(getattr(header_writer, "write", None)):
        return header_writer
    raise TypeError(
        f"Invalid header_writer {header_writer!r}. Expected None, a registered writer "
        f"name, or a class or instance with a 'write' method (plain functions are not "
        f"supported)."
    )


def _format_object_name(obj: object) -> str:
    """Return the class name of a class or instance."""
    return obj.__name__ if isinstance(obj, type) else type(obj).__name__


def _summarize_identifiers(identifiers: list[str], max_shown: int = 10) -> str:
    """Join identifiers for a message and shorten the list if it is long."""
    summary = ", ".join(f"'{identifier}'" for identifier in identifiers[:max_shown])
    if len(identifiers) > max_shown:
        summary += f" and {len(identifiers) - max_shown} more"
    return summary
