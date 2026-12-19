import pytest

import profasta.db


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

    @pytest.mark.parametrize(
        "content, problem",
        [
            (b"id,sequence\nP1,MKKK\n", "No FASTA entries"),
            (">xx|id_01|K\u00f6ln\nMKKK".encode("latin-1"), "not UTF-8 encoded"),
        ],
    )
    def test_add_fasta_names_the_file_when_it_is_not_a_utf8_fasta_file(self, tmp_path, content, problem):
        path = tmp_path / "wrong.fasta"
        path.write_bytes(content)
        with pytest.raises(ValueError, match=rf"wrong\.fasta.*{problem}"):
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
