import pytest

import profasta.db
import profasta.io
import profasta.parser


class _ClassParser:
    @classmethod
    def parse(cls, header: str) -> profasta.parser.ParsedHeader:
        return profasta.parser.ParsedHeader(f"cls_{header}", header)


class _InstanceParser:
    def __init__(self, prefix: str) -> None:
        self.prefix = prefix

    def parse(self, header: str) -> profasta.parser.ParsedHeader:
        return profasta.parser.ParsedHeader(f"{self.prefix}{header}", header)


class _FailingParser:
    def parse(self, header: str) -> profasta.parser.ParsedHeader:
        raise ValueError("bad header")


class _InstanceWriter:
    def __init__(self, prefix: str) -> None:
        self.prefix = prefix

    def write(self, parsed_header: profasta.parser.AbstractParsedHeader) -> str:
        return f"{self.prefix}{parsed_header.header}"


class TestProteinDatabase:
    def test_from_fasta_imports_entries_from_multiple_paths(self, tmp_path):
        path1 = tmp_path / "a.fasta"
        path2 = tmp_path / "b.fasta"
        path1.write_text(">xx|id_01|entry\nMKKK")
        path2.write_text(">xx|id_02|entry\nMRRR")

        db = profasta.db.ProteinDatabase.from_fasta(path1, path2, header_parser="uniprot_like")
        assert len(db) == 2
        assert "id_01" in db and "id_02" in db
        assert "a.fasta" in db.added_fasta_files and "b.fasta" in db.added_fasta_files

    def test_filter_returns_only_matching_entries(self):
        db = profasta.db.ProteinDatabase()
        db.add_entry(profasta.db.DatabaseEntry("id_01", "header_01", "MKKK", {"gene": "BRCA1"}))
        db.add_entry(profasta.db.DatabaseEntry("id_02", "header_02", "MRRR", {"gene": "TP53"}))
        db.add_entry(profasta.db.DatabaseEntry("id_03", "header_03", "MMMM", {"gene": "BRCA1"}))

        filtered = db.filter(lambda e: e.header_fields.get("gene") == "BRCA1")
        assert len(filtered) == 2
        assert "id_01" in filtered and "id_03" in filtered
        assert "id_02" not in filtered

    def test_add_fasta_raises_value_error_when_a_header_cannot_be_parsed(self, tmp_path):
        fasta_entries = [
            ">xx|uniprot_like_01|entry\nMKKK",
            ">not_uniprot_like_entry\nMRRR",
        ]
        fasta_path = tmp_path / "test.fasta"
        with open(fasta_path, "w", encoding="utf-8") as file:
            file.write("\n".join(fasta_entries))

        protein_db = profasta.db.ProteinDatabase()
        with pytest.raises(ValueError, match=r"entry 2 in 'test\.fasta'"):
            protein_db.add_fasta(fasta_path, header_parser="uniprot_like")

    def test_add_fasta_adds_valid_entries_when_skip_invalid_is_true(self, tmp_path):
        fasta_entries = [
            ">xx|uniprot_like_01|entry\nMKKK",
            ">not_uniprot_like_entry\nMRRR",
        ]
        fasta_path = tmp_path / "test.fasta"
        with open(fasta_path, "w", encoding="utf-8") as file:
            file.write("\n".join(fasta_entries))

        protein_db = profasta.db.ProteinDatabase()
        protein_db.add_fasta(fasta_path, header_parser="uniprot_like", skip_invalid=True)
        assert len(protein_db) == 1 and "uniprot_like_01" in protein_db

    def test_add_fasta_adds_records_invalid_entry_headers_when_skip_invalid_is_true(self, tmp_path):
        fasta_entries = [
            ">xx|uniprot_like_01|entry\nMKKK",
            ">not_uniprot_like_entry\nMRRR",
        ]
        fasta_path = tmp_path / "test.fasta"
        with open(fasta_path, "w", encoding="utf-8") as file:
            file.write("\n".join(fasta_entries))

        protein_db = profasta.db.ProteinDatabase()
        protein_db.add_fasta(fasta_path, header_parser="uniprot_like", skip_invalid=True)
        skipped_headers = protein_db.skipped_fasta_entries["test.fasta"]
        assert len(skipped_headers) == 1 and "not_uniprot_like_entry" in skipped_headers

    def test_add_fasta_skips_empty_header_with_default_parser(self, tmp_path):
        fasta_path = tmp_path / "test.fasta"
        fasta_path.write_text(">P1 desc\nMKKK\n>\nMRRR\n", encoding="utf-8")

        protein_db = profasta.db.ProteinDatabase()
        protein_db.add_fasta(fasta_path, header_parser="default", skip_invalid=True)

        assert list(protein_db) == ["P1"]
        assert protein_db.skipped_fasta_entries["test.fasta"] == [""]

    def test_add_fasta_does_not_add_any_entries_when_failing_to_parse_a_header(self, tmp_path):
        fasta_entries = [
            ">xx|uniprot_like_01|entry\nMKKK",
            ">not_uniprot_like_entry\nMRRR",
        ]
        fasta_path = tmp_path / "test.fasta"
        with open(fasta_path, "w", encoding="utf-8") as file:
            file.write("\n".join(fasta_entries))

        protein_db = profasta.db.ProteinDatabase()
        try:
            protein_db.add_fasta(fasta_path, header_parser="uniprot_like")
        except ValueError:
            pass

        assert len(protein_db) == 0
        assert len(protein_db.added_fasta_files) == 0

    def test_add_fasta_raises_on_file_level_parse_error_even_with_skip_invalid(self, tmp_path):
        path = tmp_path / "wrong.fasta"
        path.write_bytes(b" >H1\nMKKK\n>H2\nMAAA\n")
        with pytest.raises(ValueError, match=r"wrong\.fasta.*before the first FASTA header"):
            profasta.db.ProteinDatabase().add_fasta(path, header_parser="default", skip_invalid=True)

    @pytest.mark.parametrize(
        "new_content, duplicate",
        [
            (">id_02\nMA\n>id_02\nMC\n", "id_02"),
            (">id_03\nMA\n>id_01\nMC\n", "id_01"),
            ("".join(f">new_{i}\nMA\n" for i in range(12)) * 2, "and 2 more"),
        ],
    )
    def test_add_fasta_with_duplicate_identifier_names_it_and_leaves_database_unchanged(
        self, tmp_path, new_content, duplicate
    ):
        path, new_path = tmp_path / "a.fasta", tmp_path / "b.fasta"
        path.write_text(">id_01\nMKKK\n")
        new_path.write_text(new_content)
        db = profasta.db.ProteinDatabase.from_fasta(path, header_parser="default")

        with pytest.raises(KeyError, match=duplicate):
            db.add_fasta(new_path, header_parser="default")
        assert list(db) == ["id_01"] and db["id_01"].sequence == "MKKK"
        assert db.added_fasta_files == ["a.fasta"]
        assert db.skipped_fasta_entries == {"a.fasta": []}

    def test_add_fasta_keeps_skipped_headers_of_files_with_the_same_name(self, tmp_path):
        paths = [tmp_path / "a" / "test.fasta", tmp_path / "b" / "test.fasta"]
        for i, path in enumerate(paths):
            path.parent.mkdir()
            path.write_text(f">invalid_{i}\nMKKK\n")
        db = profasta.db.ProteinDatabase.from_fasta(*paths, header_parser="uniprot_like", skip_invalid=True)
        assert db.skipped_fasta_entries == {"test.fasta": ["invalid_0", "invalid_1"]}

    def test_add_fasta_with_overwrite_keeps_last_entry_and_logs_one_warning(self, tmp_path, caplog):
        path = tmp_path / "test.fasta"
        path.write_text(">id_01\nMB\n>id_01\nMA\n>id_02\nMC\n>id_02\nMD\n")
        db = profasta.db.ProteinDatabase()
        db.add_entry(profasta.db.DatabaseEntry("id_01", "id_01", "MKKK", {}))

        db.add_fasta(path, header_parser="default", overwrite=True)
        assert {identifier: entry.sequence for identifier, entry in db.items()} == {"id_01": "MA", "id_02": "MD"}
        assert len(caplog.records) == 1
        assert "2 identifier(s)" in caplog.text

    @pytest.mark.parametrize(
        "header_parser, expected_id",
        [
            (_ClassParser, "cls_P1"),
            (_InstanceParser("inst_"), "inst_P1"),
        ],
    )
    def test_from_fasta_and_add_fasta_accept_parser_objects(self, tmp_path, header_parser, expected_id):
        path = tmp_path / "test.fasta"
        path.write_text(">P1\nMKKK\n", encoding="utf-8")

        db_from = profasta.db.ProteinDatabase.from_fasta(path, header_parser=header_parser)
        db_add = profasta.db.ProteinDatabase()
        db_add.add_fasta(path, header_parser=header_parser)

        assert list(db_from) == [expected_id]
        assert list(db_add) == [expected_id]

    def test_add_fasta_parse_error_names_parser_by_class_name(self, tmp_path):
        path = tmp_path / "test.fasta"
        path.write_text(">P1\nMKKK\n", encoding="utf-8")

        with pytest.raises(ValueError, match=r"'_FailingParser' parser") as exc_info:
            profasta.db.ProteinDatabase().add_fasta(path, header_parser=_FailingParser())
        message = str(exc_info.value)
        assert "object at" not in message
        assert "bad header" in message
        assert "header_parser='default'" not in message

    def test_from_fasta_and_add_fasta_default_to_uniprot_like_parser(self, tmp_path):
        path = tmp_path / "test.fasta"
        path.write_text(">sp|P12345|INS_HUMAN Insulin OS=Homo sapiens\nMKKK\n", encoding="utf-8")

        db_from = profasta.db.ProteinDatabase.from_fasta(path)
        db_add = profasta.db.ProteinDatabase()
        db_add.add_fasta(path)

        assert db_from["P12345"].header_fields["organism_name"] == "Homo sapiens"
        assert db_add["P12345"].header_fields["organism_name"] == "Homo sapiens"

    def test_add_fasta_default_parser_error_includes_reason_and_suggestion(self, tmp_path):
        path = tmp_path / "test.fasta"
        path.write_text(">P12345 my protein\nMKKK\n", encoding="utf-8")

        with pytest.raises(ValueError) as exc_info:
            profasta.db.ProteinDatabase().add_fasta(path)
        message = str(exc_info.value)
        assert "db|identifier|entry_name" in message
        assert "header_parser='default'" in message

    @pytest.mark.parametrize(
        "header_writer, expected_header",
        [
            (profasta.parser.DecoyWriter.with_tag("decoy_"), "decoy_P1"),
            (_InstanceWriter("w_"), "w_P1"),
        ],
    )
    def test_write_fasta_accepts_writer_objects(self, tmp_path, header_writer, expected_header):
        out_path = tmp_path / "out.fasta"
        db = profasta.db.ProteinDatabase()
        db.add_entry(profasta.db.DatabaseEntry("P1", "P1", "MKKK", {}))

        db.write_fasta(out_path, header_writer=header_writer)
        records = list(profasta.io.parse_fasta(out_path))
        assert [record.header for record in records] == [expected_header]

    @pytest.mark.parametrize(
        "invalid_parser",
        [lambda header: profasta.parser.ParsedHeader(header, header), 123, _InstanceParser],
    )
    def test_from_fasta_and_add_fasta_raise_type_error_for_invalid_parser(self, tmp_path, invalid_parser):
        path = tmp_path / "test.fasta"
        path.write_text(">P1\nMKKK\n", encoding="utf-8")

        with pytest.raises(TypeError, match="Invalid header_parser"):
            profasta.db.ProteinDatabase.from_fasta(path, header_parser=invalid_parser)
        with pytest.raises(TypeError, match="Invalid header_parser"):
            profasta.db.ProteinDatabase().add_fasta(path, header_parser=invalid_parser)

    @pytest.mark.parametrize("invalid_writer", [lambda entry: entry.header, 123, _InstanceWriter])
    def test_write_fasta_raises_type_error_for_invalid_writer(self, tmp_path, invalid_writer):
        out_path = tmp_path / "out.fasta"
        db = profasta.db.ProteinDatabase()
        db.add_entry(profasta.db.DatabaseEntry("P1", "P1", "MKKK", {}))

        with pytest.raises(TypeError, match="Invalid header_writer"):
            db.write_fasta(out_path, header_writer=invalid_writer)

    @pytest.mark.parametrize("make_paths", [list, lambda p: (x for x in p)])
    def test_from_fasta_raises_type_error_for_collection_of_paths(self, tmp_path, make_paths):
        path = tmp_path / "a.fasta"
        path.write_text(">sp|P1|E1\nMKKK\n", encoding="utf-8")

        with pytest.raises(TypeError, match=r"from_fasta\(\*paths\)"):
            profasta.db.ProteinDatabase.from_fasta(make_paths([path]))
