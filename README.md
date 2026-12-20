# ProFASTA
[![Project Status: Active – The project has reached a stable, usable state and is being actively developed.](https://www.repostatus.org/badges/latest/active.svg)](https://www.repostatus.org/#active)
![Python Version from PEP 621 TOML](https://img.shields.io/python/required-version-toml?tomlFilePath=https%3A%2F%2Fraw.githubusercontent.com%2Fhollenstein%2Fprofasta%2Fmain%2Fpyproject.toml)
[![pypi](https://img.shields.io/pypi/v/profasta)](https://pypi.org/project/profasta)
[![CI](https://github.com/hollenstein/profasta/actions/workflows/ci.yml/badge.svg)](https://github.com/hollenstein/profasta/actions/workflows/ci.yml)

## Introduction

ProFASTA is a Python library for working with FASTA files containing protein records. It prioritizes simplicity while providing a practical set of features for proteomics-based mass spectrometry workflows.

Core functionality includes:

- **Parsing and writing FASTA files** via `profasta.parse_fasta` and `profasta.write_fasta`
- **Structured header parsing** via built-in parsers, directly passed parser objects, or a registry
- **A protein database** (`ProteinDatabase`) for managing entries loaded from one or more FASTA files
- **Decoy database generation** by sequence reversal
- **Header and sequence validation** via `profasta.validation`

ProFASTA is developed as part of the computational toolbox for the [Mass Spectrometry Facility](https://www.maxperutzlabs.ac.at/research/facilities/mass-spectrometry-facility) at the Max Perutz Labs (University of Vienna).

## Similar projects

If ProFASTA doesn't meet your requirements, consider exploring these alternative Python packages with a focus on protein-containing FASTA files:

- [fastapy](https://pypi.org/project/fastapy/) is a lightweight package with no dependencies that offers FASTA reading functionality.
- [protfasta](https://pypi.org/project/protfasta/) is another library with no dependencies that provides reading functionality along with basic validation (e.g., duplicate headers, conversion of non-canonical amino acids). The library also allows writing FASTA files with the ability to specify the sequence line length.
- [pyteomics](https://pyteomics.readthedocs.io/en/latest/index.html) is a feature-rich package that provides tools to handle various sorts of proteomics data. It provides functions for FASTA reading, automatic parsing of headers (in various formats defined at uniprot.org), writing, and generation of decoy entries. Note that pyteomics is a large package with many dependencies.

## Requirements

Python >= 3.12

ProFASTA has no dependencies beyond the Python standard library.

## Installation

Install from [PyPI](https://pypi.org/project/profasta/):

```
pip install profasta
```

## Quick start

The examples below use `uniprot_hsapiens_10entries.fasta` from the repository's [`examples/`](https://github.com/hollenstein/profasta/tree/main/examples) directory; replace it with the path to your own FASTA file.

```python
import profasta

# Load a FASTA file (uses the tolerant "uniprot_like" parser by default)
db = profasta.ProteinDatabase.from_fasta("examples/uniprot_hsapiens_10entries.fasta")

# Look up an entry by identifier
entry = db["O75385"]
print(entry.header_fields["gene_name"])  # ULK1

# Filter entries into a new ProteinDatabase
human_db = db.filter(lambda e: e.header_fields.get("organism_identifier") == "9606")

# Write the filtered database to a new FASTA file
human_db.write_fasta("human_proteins.fasta")
```

To read raw records without building a database, pass a file path directly to `profasta.parse_fasta`:

```python
import profasta

for record in profasta.parse_fasta("examples/uniprot_hsapiens_10entries.fasta"):
    print(record.header, len(record.sequence))
```

## Key concepts

### FASTA reading and writing

`profasta.parse_fasta` and `profasta.write_fasta` both accept a file path (`str` or `os.PathLike`) or an open text file object. Files read and written by path always use UTF-8 encoding, and files written by path use LF line endings on all platforms.

A `str` passed to `parse_fasta` is always treated as a file path, never as FASTA text. To parse an in-memory string, wrap it in `io.StringIO(text)`.

### Choosing a header parser

`ProteinDatabase.from_fasta` and `ProteinDatabase.add_fasta` default to `header_parser="uniprot_like"`. Pick the parser that matches your goal:

| Name | When to use | Behavior |
|---|---|---|
| `"uniprot_like"` *(default)* | General UniProt-style files, including slightly non-standard or incomplete headers | Requires non-empty `db\|identifier\|entry_name`; `protein_name` and all tags are optional. Unknown and invalid tags are ignored. |
| `"uniprot"` | When you want to check that headers strictly follow UniProt format | Requires `protein_name` and `OS=`; `OX=`, `GN=`, `PE=`, and `SV=` are optional. Rejects unknown, repeated, or malformed tags. |
| `"default"` | Any other header format | Uses the text before the first whitespace as the identifier; fails on empty or whitespace-only headers. |

Built-in writers follow the same naming convention.

> **Note**: `DecoyWriter` is available in `profasta.parser` but is **not** registered by default. It only prepends `"rev_"` (or a custom prefix with `DecoyWriter.with_tag("your_tag")`) to the header string—it does not reverse sequences. Use `profasta.write_decoy_fasta` or `profasta.create_decoy_db` to generate decoy sequences.

### Custom parsers and writers

A parser must have a `parse(header: str) -> ParsedHeader` method that raises a `ValueError` for headers it cannot parse (`skip_invalid=True` skips only `ValueError`). A writer must have a `write(parsed_header: ParsedHeader) -> str` method. Methods may be `@classmethod`s on a class or instance methods on an instance; plain functions are not accepted.

You can pass a parser or writer class or instance directly without registering it:

```python
import profasta

class CustomHeaderParser:
    @classmethod
    def parse(cls, header: str) -> profasta.ParsedHeader:
        parts = header.split(maxsplit=1)
        if not parts:
            raise ValueError("Header is empty.")
        identifier = parts[0]
        return profasta.ParsedHeader(identifier, header, {"identifier": identifier})

db = profasta.ProteinDatabase.from_fasta("custom.fasta", header_parser=CustomHeaderParser)

# DecoyWriter.with_tag() returns a writer class; reverse sequences first with create_decoy_db()
decoy_db = profasta.create_decoy_db(db)
decoy_db.write_fasta("decoys.fasta", header_writer=profasta.parser.DecoyWriter.with_tag("decoy_"))
```

If you want to refer to a custom parser or writer by name across your code, register it first. Each name can be registered only once; use `profasta.parser.replace_parser` or `profasta.parser.replace_writer` to update an existing non-built-in entry:

```python
profasta.register_parser("my_parser", CustomHeaderParser)
profasta.register_writer("decoy", profasta.parser.DecoyWriter)
```

### Parsed UniProt header fields

The following `header_fields` keys are available after parsing with `UniprotParser` or `UniprotLikeParser`. Guaranteed fields are always present; optional fields are only populated if the corresponding tag was found in the header.

> **Note**: All fields are stored as strings, including `organism_identifier`.

| Field | UniprotParser | UniprotLikeParser | Notes |
|---|---|---|---|
| `db` | guaranteed | guaranteed | Source database identifier |
| `identifier` | guaranteed | guaranteed | Accession or unique ID |
| `entry_name` | guaranteed | guaranteed | Entry name |
| `protein_name` | guaranteed | optional | Text before the first tag field |
| `organism_name` | guaranteed | optional | `OS` field |
| `organism_identifier` | optional | optional | `OX` field (NCBI taxonomy ID) |
| `gene_name` | optional | optional | `GN` field |
| `protein_existence` | optional | optional | `PE` field |
| `sequence_version` | optional | optional | `SV` field |

### ProteinDatabase

`ProteinDatabase` provides a dict-like interface for managing protein entries loaded from one or more FASTA files:

```python
import profasta

# Create directly from one or more paths (unpack a list with *paths)
fasta_paths = ["proteome1.fasta", "proteome2.fasta"]
db = profasta.ProteinDatabase.from_fasta(*fasta_paths)

# Or add files incrementally (skip_invalid=True leaves out unparseable entries and records them in db.skipped_fasta_entries)
db = profasta.ProteinDatabase()
db.add_fasta("proteins.fasta", header_parser="uniprot", skip_invalid=True)

# Filter entries into a new ProteinDatabase
human_db = db.filter(lambda e: e.header_fields.get("organism_identifier") == "9606")
```

### Validation

`profasta.validation` checks any iterable of FASTA records (such as `profasta.parse_fasta(path)` or `db.values()`):

- `find_header_ascii_issues` reports headers containing non-ASCII characters.
- `find_sequence_issues` reports empty sequences and characters outside ASCII `A-Z`.

```python
import profasta

records = list(profasta.parse_fasta("proteins.fasta"))

for issue in profasta.validation.find_header_ascii_issues(records):
    print("Non-ASCII header:", issue.header, issue.non_ascii_characters)

for issue in profasta.validation.find_sequence_issues(records):
    print("Sequence issue:", issue.header, issue.is_empty, issue.invalid_characters)
```

## Things to watch out for

- **Sequence normalization.** `parse_fasta` removes all whitespace from sequences, converts letters to uppercase, and strips trailing `*` characters. It keeps digits, `-`, internal `*`, and any other characters rather than silently dropping them. Use `profasta.validation.find_sequence_issues` to detect them.
- **Text before the first `>`.** Blank lines and legacy `;` comment lines before the first header are ignored. Any other text before the first `>` raises a `ValueError`.
- **UTF-8 encoding.** Files read and written by path use UTF-8 encoding. A leading UTF-8 byte order mark (BOM) is stripped when reading. Non-UTF-8 files raise a `ValueError` naming the file.
- **Writing edited `header_fields`.** `ProteinDatabase.write_fasta()` writes each entry's original `header` string and ignores edits made to `header_fields` by default (the same applies when `header_writer="default"`). To write updated headers built from `header_fields`, pass a writer that uses those fields, such as `header_writer="uniprot_like"` or `header_writer="uniprot"`. These writers rebuild the header from known fields only, so unknown or invalid tags are not written, and required fields must be present (`db`, `identifier`, and `entry_name` for `"uniprot_like"`; `"uniprot"` also requires `protein_name` and `organism_name`).
- **Multiple paths in `from_fasta`.** Pass paths as separate arguments (`ProteinDatabase.from_fasta(*paths)`), not as a single list or generator.

## Usage examples

### Combine multiple FASTA files and add decoy entries

A common proteomics workflow is to combine one or more FASTA files and append reversed decoy sequences. Use `profasta.write_decoy_fasta` to write decoy entries directly to a FASTA file:

```python
import profasta

# Load one or more forward databases
db = profasta.ProteinDatabase.from_fasta("proteome.fasta", "additional.fasta")

# Write the forward entries, then append decoy entries with reversed sequences
output_path = "combined_with_decoys.fasta"
db.write_fasta(output_path)
profasta.write_decoy_fasta(db, output_path, append=True)
```

Decoy headers are automatically prefixed with `rev_`. A custom prefix can be set via the `decoy_tag` argument:

```python
profasta.write_decoy_fasta(db, output_path, append=True, decoy_tag="decoy_")
```

## Contributors

- Juraj Ahel - [@xeniorn](https://github.com/xeniorn)
