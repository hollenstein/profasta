"""ProFASTA - A Python library for working with protein containing FASTA files."""

import importlib.metadata

from . import db, decoy, io, parser, validation
from .db import DatabaseEntry, ProteinDatabase
from .decoy import create_decoy_db, write_decoy_fasta
from .io import FastaRecord, parse_fasta, write_fasta
from .parser import ParsedHeader, register_parser, register_writer

__author__ = "David M. Hollenstein"
__license__ = "MIT"
__version__ = importlib.metadata.version("profasta")
__all__ = [
    "DatabaseEntry",
    "FastaRecord",
    "ParsedHeader",
    "ProteinDatabase",
    "create_decoy_db",
    "parse_fasta",
    "register_parser",
    "register_writer",
    "write_decoy_fasta",
    "write_fasta",
    # submodules
    "db",
    "decoy",
    "parser",
    "io",
    "validation",
]
