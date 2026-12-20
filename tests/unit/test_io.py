import io

import pytest

import profasta.io


@pytest.mark.parametrize(
    "fasta_content, expected_header, expected_sequence",
    [
        (">H1\nMKKK\n>H2\nMAAA", "H1", "MKKK"),
        (">H1\nMKKK\nRRR", "H1", "MKKKRRR"),
        (">H1\nMKK K\nRR R", "H1", "MKKKRRR"),
        (">H1\nMKK\tK\nRR\tR* \t", "H1", "MKKKRRR"),
        (">H1\nmkk*1-2*\n", "H1", "MKK*1-2"),
        (">H1\nMKKK\nRRR*", "H1", "MKKKRRR"),
        ("\n  \n; legacy comment\n>H1\nMKKK\n", "H1", "MKKK"),
        ("\ufeff>H1\nMKKK\n>H2\nMAAA", "H1", "MKKK"),
        (">H1\r\nMKKK\r\nRRR*\r\n", "H1", "MKKKRRR"),
        (">H1\rMKKK\rRRR\r", "H1", "MKKKRRR"),
    ],
)
def test_parse_fasta_file(fasta_content, expected_header, expected_sequence):
    file_buffer = io.StringIO(fasta_content, newline="")
    fasta_parser = profasta.io.parse_fasta(file_buffer)
    record = next(fasta_parser)

    assert record.header == expected_header
    assert record.sequence == expected_sequence


@pytest.mark.parametrize("fasta_content", ["", "\ufeff", " \n\n"])
def test_parse_fasta_yields_no_records_from_blank_input(fasta_content):
    assert list(profasta.io.parse_fasta(io.StringIO(fasta_content))) == []


@pytest.mark.parametrize("fasta_content", ["id,sequence\nP1>2,MKKK\n", "; only a comment\n"])
def test_parse_fasta_raises_value_error_on_text_without_header(fasta_content):
    with pytest.raises(ValueError, match="No FASTA entries"):
        list(profasta.io.parse_fasta(io.StringIO(fasta_content)))


@pytest.mark.parametrize("fasta_content", [" >H1\nMKKK\n>H2\nMAAA\n", "stray text\n>H1\nMKKK\n"])
def test_parse_fasta_raises_value_error_on_text_before_first_header(fasta_content):
    with pytest.raises(ValueError, match="before the first FASTA header"):
        list(profasta.io.parse_fasta(io.StringIO(fasta_content)))


@pytest.mark.parametrize("as_str", [False, True])
def test_parse_fasta_accepts_path(tmp_path, as_str):
    path = tmp_path / "test.fasta"
    path.write_text(">H1\nMKKK\n>H2\nMAAA\n", encoding="utf-8")
    target = str(path) if as_str else path
    records = list(profasta.io.parse_fasta(target))
    assert records == [
        profasta.io.FastaRecord("H1", "MKKK"),
        profasta.io.FastaRecord("H2", "MAAA"),
    ]


@pytest.mark.parametrize(
    "content, problem",
    [
        (b"id,sequence\nP1,MKKK\n", "No FASTA entries"),
        (">H1 K\u00f6ln\nMKKK".encode("latin-1"), "not UTF-8 encoded"),
    ],
)
def test_parse_fasta_path_errors_name_the_file(tmp_path, content, problem):
    path = tmp_path / "wrong.fasta"
    path.write_bytes(content)
    with pytest.raises(ValueError, match=rf"wrong\.fasta.*{problem}"):
        list(profasta.io.parse_fasta(path))


class TestWriteFasta:
    def test_standard_write(self):
        buffer = io.StringIO()
        record_1 = profasta.io.FastaRecord(header="H1", sequence="ACGT")
        record_2 = profasta.io.FastaRecord(header="H2", sequence="TGCA")
        profasta.io.write_fasta(buffer, [record_1, record_2])

        expected = ">H1\nACGT\n>H2\nTGCA\n"
        assert buffer.getvalue() == expected

    def test_multiple_calls_to_same_buffer(self):
        buffer = io.StringIO()
        record_1 = profasta.io.FastaRecord(header="H1", sequence="ACGT")
        record_2 = profasta.io.FastaRecord(header="H2", sequence="TGCA")
        profasta.io.write_fasta(buffer, [record_1])
        profasta.io.write_fasta(buffer, [record_2])

        expected = ">H1\nACGT\n>H2\nTGCA\n"
        assert buffer.getvalue() == expected

    def test_multiple_calls_to_same_write_only_file(self, tmp_path):
        path = tmp_path / "test.fasta"
        with open(path, "w", encoding="utf-8") as file:
            profasta.io.write_fasta(file, [profasta.io.FastaRecord("H1", "ACGT")])
            profasta.io.write_fasta(file, [profasta.io.FastaRecord("H2", "TGCA")])
        assert path.read_text(encoding="utf-8") == ">H1\nACGT\n>H2\nTGCA\n"

    @pytest.mark.parametrize("line_width", [0, -2])
    def test_raises_value_error_on_invalid_line_width(self, line_width):
        with pytest.raises(ValueError, match="line_width"):
            profasta.io.write_fasta(io.StringIO(), [], line_width=line_width)

    def test_append_with_open_file_raises_value_error(self):
        with pytest.raises(ValueError, match="append"):
            profasta.io.write_fasta(io.StringIO(), [], append=True)

    @pytest.mark.parametrize("as_str", [False, True])
    def test_accepts_path(self, tmp_path, as_str):
        path = tmp_path / "sub" / "test.fasta"
        target = str(path) if as_str else path
        profasta.io.write_fasta(target, [profasta.io.FastaRecord("H1", "ACGT")])
        assert path.read_bytes() == b">H1\nACGT\n"

    def test_write_in_place_keeps_entries(self, tmp_path):
        path = tmp_path / "test.fasta"
        path.write_text(">H1\nmk kk*\n>H2\nmaaa\n", encoding="utf-8")
        profasta.io.write_fasta(path, profasta.io.parse_fasta(path))
        assert path.read_bytes() == b">H1\nMKKK\n>H2\nMAAA\n"

    @pytest.mark.parametrize("line_width, expected", [(-1, b">H1\nACGT\n"), (3, b">H1\nACG\nT\n")])
    def test_writes_lf_line_endings(self, tmp_path, line_width, expected):
        path = tmp_path / "test.fasta"
        profasta.io.write_fasta(path, [profasta.io.FastaRecord("H1", "ACGT")], line_width=line_width)
        assert path.read_bytes() == expected

    @pytest.mark.parametrize("line_width", [0, -2])
    def test_invalid_line_width_raises_value_error_and_keeps_existing_file(self, tmp_path, line_width):
        path = tmp_path / "test.fasta"
        path.write_bytes(b">H1\nACGT\n")
        with pytest.raises(ValueError, match="line_width"):
            profasta.io.write_fasta(path, [profasta.io.FastaRecord("H2", "TGCA")], line_width=line_width)
        assert path.read_bytes() == b">H1\nACGT\n"

    def test_append_creates_missing_file(self, tmp_path):
        path = tmp_path / "new.fasta"
        profasta.io.write_fasta(path, [profasta.io.FastaRecord("H1", "ACGT")], append=True)
        assert path.read_bytes() == b">H1\nACGT\n"

    def test_append_adds_missing_newline(self, tmp_path):
        path = tmp_path / "existing.fasta"
        path.write_bytes(b">H1\nACGT")
        profasta.io.write_fasta(path, [profasta.io.FastaRecord("H2", "TGCA")], append=True)
        assert path.read_bytes() == b">H1\nACGT\n>H2\nTGCA\n"


class TestMakeRecordString:
    @pytest.fixture
    def setup(self):
        self.header = "Header"
        self.sequence = "ACGTACGTACGTACGT"

    def test_with_no_line_breaks(self, setup):
        expected = ">Header\nACGTACGTACGTACGT"
        assert profasta.io.make_record_string(self.header, self.sequence, line_width=-1) == expected

    def test_with_line_width_5(self, setup):
        expected = ">Header\nACGTA\nCGTAC\nGTACG\nT"
        assert profasta.io.make_record_string(self.header, self.sequence, line_width=5) == expected

    def test_with_line_width_longer_than_the_sequence(self, setup):
        expected = ">Header\nACGTACGTACGTACGT"
        assert profasta.io.make_record_string(self.header, self.sequence, line_width=99) == expected

    @pytest.mark.parametrize("line_width", [0, -2])
    def test_raises_value_error_on_invalid_line_width(self, setup, line_width):
        with pytest.raises(ValueError, match="line_width"):
            profasta.io.make_record_string(self.header, self.sequence, line_width=line_width)
