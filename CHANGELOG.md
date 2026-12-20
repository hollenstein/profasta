# Changelog

## [0.2.0] - 2026-12-20

### Added
- The package now ships a `py.typed` marker, so type checkers use its type hints.
- `io.parse_fasta()` and `io.write_fasta()` now accept a file path (`str` or `os.PathLike`) in addition to an open file object, and `io.write_fasta()` accepts an `append` argument for paths.
- Added `validation.find_sequence_issues()` and `validation.SequenceIssue` to report FASTA records with empty sequences or characters outside ASCII `A-Z`.
- `ProteinDatabase.from_fasta()`, `ProteinDatabase.add_fasta()`, and `ProteinDatabase.write_fasta()` now accept a parser or writer class or instance directly in addition to a registered name.
- Exported `FastaRecord`, `ParsedHeader`, `parse_fasta`, `write_fasta`, `register_parser`, and `register_writer` from the top-level `profasta` package.

### Changed
- (!) Dropped Python 3.11 support; profasta now requires Python 3.12 or later.
- (!) `io.parse_fasta()` now raises a `ValueError` when non-blank text other than `;` comment lines appears before the first `>` header, instead of silently ignoring it.
- `ProteinDatabase.from_fasta()` and `ProteinDatabase.add_fasta()` now default to `header_parser="uniprot_like"`. When parsing a header fails, the `ValueError` includes the parser's reason and, for `uniprot_like`, suggests `header_parser="default"` for non-UniProt headers.
- (!) `io.write_fasta()` no longer adds a missing newline before the first entry when given an open file object. Make sure that existing content ends with a newline, or pass the path with `append=True`.
- (!) The `uniprot` header parser now raises a `ValueError` for headers without a protein name or without `OS=`, and for headers with unknown, repeated or invalid tags. Previously, unknown and invalid tags were added to the protein name, headers without `OS=` were accepted, and repeated tags used the last value. `OX=`, `GN=`, `PE=` and `SV=` remain optional. Use the `uniprot_like` parser for incomplete headers.
- (!) The `uniprot` header writer now requires the `organism_name` field.
- (!) Removed the class attributes `UniprotParser.header_pattern`, `UniprotParser.field_names`, `UniprotWriter.field_names`, `UniprotLikeParser.field_pattern`, and `UniprotLikeWriter.tag_names`. (`UniprotLikeParser.tag_names` is kept.)

### Fixed
- Added the missing return type annotation of `DecoyWriter.with_tag()`.
- Corrected path type annotations in `db.py` and `decoy.py` to `str | os.PathLike[str]`, added missing return annotations, and annotated `ProteinDatabase.from_fasta()` to return `Self`.
- `ProteinDatabase.from_fasta()` now raises a `TypeError` pointing to `from_fasta(*paths)` when given a non-path argument such as a list or generator of paths.
- An invalid `line_width` (0 or below -1) now raises a clear `ValueError` before the output file is opened. Previously, 0 emptied an existing file, and values below -1 wrote entries without their sequences.
- `io.write_fasta()` no longer overwrites the last character when it is called repeatedly on a file opened for writing. When appending to a path, it ensures the new entries start on a new line; for an open file object, it no longer seeks or modifies existing content.
- FASTA files written by path now use LF line endings on all platforms, including Windows; for an open file object, line endings depend on how it was opened.
- `io.parse_fasta()` now removes all whitespace (such as tabs) from sequences before stripping trailing `*` characters.
- `io.parse_fasta()` no longer loses the first entry of files that start with a UTF-8 byte order mark (BOM), and no longer leaves carriage returns in sequences when the line endings have not been converted.
- `io.parse_fasta()` now raises a `ValueError` for input that contains text but no FASTA entries, instead of silently returning nothing. When given a file path, it names the file in this error and also when the file is not UTF-8 encoded.
- `ProteinDatabase.add_fasta()` no longer adds part of the entries when an identifier occurs more than once in the file. The `KeyError` for duplicate identifiers now names them.
- `ProteinDatabase.skipped_fasta_entries` now keeps the skipped headers of all files when several added files have the same name.
- `ProteinDatabase.add_fasta()` with `overwrite=True` now logs one summary warning per file instead of one warning per overwritten entry.
- The error for a FASTA header that cannot be parsed now includes the file name and the position of the entry in the file.
- The `default` header parser now raises a `ValueError` for empty or whitespace-only headers instead of an `IndexError`, so that `ProteinDatabase.add_fasta()` with `skip_invalid=True` skips these entries.
- The `uniprot` and `uniprot_like` header parsers now share the same rules for reading tags such as `OS=` and `GN=`:
  - The `uniprot` parser reads gene names that contain spaces, for example `GN=ORF 1`, and organism names that contain `=`, for example `OS=Aeropyrum camini SY1 = JCM 12091`. Previously, it added these tags to the protein name.
  - Only two uppercase letters followed by `=` at the start of a word are read as a tag. Previously, the `uniprot_like` parser also found tags inside of words.
  - Headers with an empty database, identifier or entry name, and empty headers, raise a `ValueError`.
- The `uniprot_like` header parser no longer stores invalid tag values, for example `OX=abc`, and unknown tags no longer become part of the previous value.

### Chores
- Pinned the dev tools (pytest, pytest-cov, ruff, pyrefly) in a uv dependency group, replacing the `tests` and `dev` extras.
- Added a ruff format check and pyrefly type checking to the CI workflow.
- CI now tests on Linux, Windows and macOS, and on Python 3.15.
- Switched the build system from hatchling to uv_build and moved the package to a `src/` layout. The version is now declared only in `pyproject.toml`; `profasta.__version__` reads it from the installed package metadata.
- Added a GitHub Actions release workflow for `vX.Y.Z` tags using PyPI trusted publishing.

## [0.1.1] - 2026-03-21

### Added
- `ProteinDatabase.write_fasta()` now automatically creates missing parent directories.
- `write_fasta()` now ensures output starts on a new line when appending to an existing file.

### Changed
- `ProteinDatabase` now inherits from `collections.abc.Mapping`.
- Default FASTA line width in `io.write_fasta()` changed to 60 characters, to ensure consistency with `db.ProteinDatabase.write_fasta()`.
- Registry operations now have standardized error semantics.
- Clarified in readme that DecoyWriter is not registered by default; refined parser docstrings.

### Fixed
- UTF-8 encoding is now enforced for all file I/O for cross-platform consistency.
- Remaining unintended public exposure of the `_db` attribute removed from `ProteinDatabase`.

## [0.1.0] - 2026-03-20

### Added
- `ProteinDatabase` now implements dict-like interface with `__len__`, `__bool__`, and `__repr__` methods.
- `ProteinDatabase.filter()` method for condition-based entry selection.
- `ProteinDatabase.from_fasta()` convenience constructor that supports loading from multiple FASTA paths.
- `DecoyWriter` can now be instantiated with a custom decoy tag.
- `write_decoy_fasta()` function for writing decoy sequences directly to a FASTA file.
- Added a `validation` module, currently providing the function `find_header_ascii_issues` for FASTA header ASCII checks.
- Improved parser and writer registry:
  - Added `list_parsers` and `list_writers` for inspecting the content of the registy.
  - Added `replace_parser` and `replace_writer` for updating non built-in entries.
- Warning logged when overwriting existing entries in `ProteinDatabase`.
- Required and optional header fields are now documented for FASTA header parsers and writers.

### Changed
- `ProteinDatabase.db` is now a private attribute.
- Parser and writer registries are now private attributes.
- Package exports and the public API are now explicitly defined via `__all__`.

### Fixed
- `ProteinDatabase.add_fasta()` no longer leaves the database in an inconsistent state when duplicate identifiers are encountered.

### Chores
- (!) Dropped Python 3.9 / 3.10 support.
- Added 3.13 / 3.14 support.
- Switched build system from setuptools to hatchling.
- Switched CI to uv for faster installs; added linting with ruff.
- Removed nox for local testing.

## [0.0.5] - 2024-04-19

### Added
- Add otpion to `db.ProteinDatabase.add_fasta` that allows skipping entries which headers could not be parsed, instead of raising a `ValueError`. (Suggested by @xeniorn)
- Added `keys`, `values`, and `items` methods to `db.ProteinDatabase` to allow more convenient iteration over the database's entries.

### Changed
- Made `decoy.reverse_sequence` a private function.
- Renamed the protocol classes `HeaderParser` and `HeaderWriter` to `AbstractHeaderParser` and `AbstractHeaderWriter` to be consistent with the naming of the other abstract classes. (Suggested by @xeniorn)

### Fixed
- Parsing a FASTA file returned invalid protein sequences when the sequence contained a terminal `*` character or lowercase letters. Terminal `*` characters are now removed from the sequence and the sequence is capitalized. (Contributed by @xeniorn)

### Chores
- Added a GitHub Actions CI workflow for automated testing. (Contributed by @xeniorn)
- Minor corrections and additions to some docstrings.
- Added a Jupyter notebook containing usage examples for the ProFASTA library.
