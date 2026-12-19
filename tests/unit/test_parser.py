import pytest

import profasta.parser


@pytest.fixture(autouse=True)
def reset_registries():
    profasta.parser._reset_registries()


class TestDefaultParser:
    def test_parse_header_with_description(self):
        header = "P12345 Some protein description"
        parsed = profasta.parser.DefaultParser.parse(header)
        assert parsed.identifier == "P12345"
        assert parsed.header == header
        assert parsed.header_fields == {"description": "Some protein description"}

    def test_parse_header_without_description(self):
        header = "P12345"
        parsed = profasta.parser.DefaultParser.parse(header)
        assert parsed.identifier == "P12345"
        assert parsed.header_fields == {}

    @pytest.mark.parametrize("header", ["", "   "])
    def test_parse_empty_or_whitespace_header_raises_value_error(self, header):
        with pytest.raises(ValueError):
            profasta.parser.DefaultParser.parse(header)


class TestDefaultWriter:
    def test_write_returns_original_header(self):
        header = "P12345 Some protein description"
        parsed = profasta.parser.ParsedHeader("P12345", header, {})
        assert profasta.parser.DefaultWriter.write(parsed) == header

    def test_parse_write_roundtrip(self):
        header = "ACC_001 A multi-word description"
        parsed = profasta.parser.DefaultParser.parse(header)
        assert profasta.parser.DefaultWriter.write(parsed) == header


class TestUniprotLikeParser:
    def test_parse_full_uniprot_header(self):
        header = "sp|O75385|ULK1_HUMAN Serine/threonine-protein kinase ULK1 OS=Homo sapiens OX=9606 GN=ULK1 PE=1 SV=2"
        expected_fields = {
            "db": "sp",
            "identifier": "O75385",
            "entry_name": "ULK1_HUMAN",
            "protein_name": "Serine/threonine-protein kinase ULK1",
            "organism_name": "Homo sapiens",
            "organism_identifier": "9606",
            "gene_name": "ULK1",
            "protein_existence": "1",
            "sequence_version": "2",
        }
        parsed_header = profasta.parser.UniprotLikeParser.parse(header)
        assert parsed_header.header_fields == expected_fields

    def test_parse_partial_uniprot_header_with_some_tag_fields_missing(self):
        header = "sp|O75385|ULK1_HUMAN Serine/threonine-protein kinase ULK1 OX=9606 GN=ULK1"
        expected_fields = {
            "db": "sp",
            "identifier": "O75385",
            "entry_name": "ULK1_HUMAN",
            "protein_name": "Serine/threonine-protein kinase ULK1",
            "organism_identifier": "9606",
            "gene_name": "ULK1",
        }
        parsed_header = profasta.parser.UniprotLikeParser.parse(header)
        assert parsed_header.header_fields == expected_fields

    def test_parse_partial_uniprot_header_with_protein_name_missing(self):
        header = "sp|O75385|ULK1_HUMAN OS=Homo sapiens OX=9606 GN=ULK1 PE=1 SV=2"
        expected_fields = {
            "db": "sp",
            "identifier": "O75385",
            "entry_name": "ULK1_HUMAN",
            "organism_name": "Homo sapiens",
            "organism_identifier": "9606",
            "gene_name": "ULK1",
            "protein_existence": "1",
            "sequence_version": "2",
        }
        parsed_header = profasta.parser.UniprotLikeParser.parse(header)
        assert parsed_header.header_fields == expected_fields

    def test_parse_partial_uniprot_header_with_no_tag_fields(self):
        header = "sp|O75385|ULK1_HUMAN Serine/threonine-protein kinase ULK1"
        expected_fields = {
            "db": "sp",
            "identifier": "O75385",
            "entry_name": "ULK1_HUMAN",
            "protein_name": "Serine/threonine-protein kinase ULK1",
        }

        parsed_header = profasta.parser.UniprotLikeParser.parse(header)
        assert parsed_header.header_fields == expected_fields

    def test_parse_minimal_uniprot_header_with_no_description(self):
        header = "sp|O75385|ULK1_HUMAN"
        expected_fields = {
            "db": "sp",
            "identifier": "O75385",
            "entry_name": "ULK1_HUMAN",
        }

        parsed_header = profasta.parser.UniprotLikeParser.parse(header)
        assert parsed_header.header_fields == expected_fields

    @pytest.mark.parametrize(
        "description, expected_fields",
        [
            pytest.param("OX=abc", {}, id="malformed tag"),
            pytest.param("OS=Homo sapiens XX=1", {"organism_name": "Homo sapiens"}, id="unknown tag"),
            pytest.param("GN=A GN=B", {"gene_name": "A"}, id="repeated tag"),
            pytest.param("OX=abc OX=9606", {"organism_identifier": "9606"}, id="repeated tag, first malformed"),
            pytest.param("OX= 9606", {"organism_identifier": "9606"}, id="space after equal sign"),
        ],
    )
    def test_parse_stores_only_valid_tags(self, description, expected_fields):
        parsed_header = profasta.parser.UniprotLikeParser.parse(f"sp|P1|E1 {description}")
        assert parsed_header.header_fields == {"db": "sp", "identifier": "P1", "entry_name": "E1", **expected_fields}


class TestUniprotParser:
    def test_parse_accepts_tags_in_any_order(self):
        header = "sp|P1|E1 Name SV=2 GN=ABC OX=9606 OS=Homo sapiens PE=1"
        parsed_header = profasta.parser.UniprotParser.parse(header)
        assert parsed_header.header_fields == {
            "db": "sp",
            "identifier": "P1",
            "entry_name": "E1",
            "protein_name": "Name",
            "organism_name": "Homo sapiens",
            "organism_identifier": "9606",
            "gene_name": "ABC",
            "protein_existence": "1",
            "sequence_version": "2",
        }

    @pytest.mark.parametrize(
        "header",
        [
            pytest.param("sp|P.1|E1 Name OS=Homo sapiens", id="invalid identifier character"),
            pytest.param("sp|P1|E1", id="only identifiers"),
            pytest.param("sp|P1|E1 OS=Homo sapiens OX=9606", id="no protein name"),
            pytest.param("sp|P1|E1 Name OX=9606", id="no organism name"),
            pytest.param("sp|P1|E1 Name OS=Homo sapiens XX=1", id="unknown tag"),
            pytest.param("sp|P1|E1 Name OS=Homo sapiens OS=Mus musculus", id="repeated tag"),
            pytest.param("sp|P1|E1 Name OS= OX=9606", id="empty OS"),
            pytest.param("sp|P1|E1 Name OS=Homo sapiens GN=", id="empty GN"),
            pytest.param("sp|P1|E1 Name OS=Homo sapiens OX=abc", id="malformed OX"),
            pytest.param("sp|P1|E1 Name OS=Homo sapiens OX= 9606", id="space after equal sign"),
            pytest.param("sp|P1|E1 Name OS=Homo sapiens PE=12", id="malformed PE"),
            pytest.param("sp|P1|E1 Name OS=Homo sapiens SV=1 text", id="malformed SV"),
        ],
    )
    def test_parse_invalid_header_raises_value_error(self, header):
        with pytest.raises(ValueError):
            profasta.parser.UniprotParser.parse(header)


@pytest.mark.parametrize("parser_name", ["uniprot", "uniprot_like"])
class TestBothUniprotParsers:
    def test_gene_name_with_space_is_parsed_and_round_trips(self, parser_name):
        header = "tr|Q9E9R6|Q9E9R6_9VIRU 224 kDa protein OS=Hop latent virus OX=104263 GN=ORF 1 PE=2 SV=1"
        parsed_header = profasta.parser.get_parser(parser_name).parse(header)
        assert parsed_header.identifier == "Q9E9R6"
        assert parsed_header.header_fields == {
            "db": "tr",
            "identifier": "Q9E9R6",
            "entry_name": "Q9E9R6_9VIRU",
            "protein_name": "224 kDa protein",
            "organism_name": "Hop latent virus",
            "organism_identifier": "104263",
            "gene_name": "ORF 1",
            "protein_existence": "2",
            "sequence_version": "1",
        }
        assert profasta.parser.get_writer(parser_name).write(parsed_header) == header

    @pytest.mark.parametrize(
        "protein_name, organism_name",
        [
            ("Protein n=2 POS=3", "Homo sapiens"),
            ("Protein (OS=x) BOS=1 os=2", "Homo sapiens"),
            ("Reverse gyrase", "Aeropyrum camini SY1 = JCM 12091"),
        ],
    )
    def test_other_equal_signs_are_part_of_the_text(self, parser_name, protein_name, organism_name):
        header = f"sp|P1-2|E1 {protein_name} OS={organism_name} GN=ABC"
        parsed_header = profasta.parser.get_parser(parser_name).parse(header)
        assert parsed_header.header_fields == {
            "db": "sp",
            "identifier": "P1-2",
            "entry_name": "E1",
            "protein_name": protein_name,
            "organism_name": organism_name,
            "gene_name": "ABC",
        }

    @pytest.mark.parametrize(
        "header", ["", "   ", "|| Name OS=Homo sapiens", "sp||E1 Name OS=Homo sapiens", "sp|P1 Name OS=Homo sapiens"]
    )
    def test_invalid_id_fields_raise_value_error(self, parser_name, header):
        with pytest.raises(ValueError):
            profasta.parser.get_parser(parser_name).parse(header)


class TestUniprotWriter:
    def test_write_without_organism_name_raises_value_error(self):
        fields = {"db": "sp", "identifier": "P1", "entry_name": "E1", "protein_name": "Name"}
        with pytest.raises(ValueError, match="organism_name"):
            profasta.parser.UniprotWriter.write(profasta.parser.ParsedHeader("P1", "", fields))


class TestDecoyWriter:
    def test_decoy_tag_added(self):
        header = "sp|O75385|ULK1_HUMAN"
        parsed_header = profasta.parser.ParsedHeader("", header, {})
        decoy_header = profasta.parser.DecoyWriter.write(parsed_header)
        assert decoy_header == "rev_" + header

    def test_with_custom_tag(self):
        header = "sp|O75385|ULK1_HUMAN"
        parsed_header = profasta.parser.ParsedHeader("", header, {})
        CustomDecoyWriter = profasta.parser.DecoyWriter.with_tag("decoy_")
        assert CustomDecoyWriter.write(parsed_header) == "decoy_" + header

    def test_init_with_custom_tag_does_not_affect_default_class(self):
        header = "sp|O75385|ULK1_HUMAN"
        parsed_header = profasta.parser.ParsedHeader("", header, {})
        profasta.parser.DecoyWriter.with_tag("decoy_")
        assert profasta.parser.DecoyWriter.write(parsed_header) == "rev_" + header


class TestParserRegistry:
    def test_get_builtin_parser(self):
        assert profasta.parser.get_parser("default") is profasta.parser.DefaultParser

    def test_get_unknown_parser_raises_key_error(self):
        with pytest.raises(KeyError, match="unknown_parser"):
            profasta.parser.get_parser("unknown_parser")

    def test_register_and_get_custom_parser(self):
        class MyParser:
            @classmethod
            def parse(cls, header):
                return profasta.parser.ParsedHeader(header, header)

        profasta.parser.register_parser("my_parser", MyParser)
        assert profasta.parser.get_parser("my_parser") is MyParser

    def test_register_builtin_name_raises_value_error(self):
        with pytest.raises(ValueError, match="built-in"):
            profasta.parser.register_parser("default", profasta.parser.DefaultParser)

    def test_register_duplicate_name_raises_value_error(self):
        class AnotherParser:
            @classmethod
            def parse(cls, header):
                return profasta.parser.ParsedHeader(header, header)

        profasta.parser.register_parser("dup_parser", AnotherParser)
        with pytest.raises(ValueError, match="dup_parser"):
            profasta.parser.register_parser("dup_parser", AnotherParser)

    def test_replace_parser_updates_registry(self):
        class ParserV1:
            @classmethod
            def parse(cls, header):
                return profasta.parser.ParsedHeader(header, header)

        class ParserV2:
            @classmethod
            def parse(cls, header):
                return profasta.parser.ParsedHeader(header, header)

        profasta.parser.register_parser("replaceable_parser", ParserV1)
        profasta.parser.replace_parser("replaceable_parser", ParserV2)
        assert profasta.parser.get_parser("replaceable_parser") is ParserV2

    def test_replace_builtin_parser_raises_key_error(self):
        with pytest.raises(ValueError, match="built-in"):
            profasta.parser.replace_parser("uniprot", profasta.parser.DefaultParser)

    def test_replace_unregistered_parser_raises_key_error(self):
        with pytest.raises(ValueError, match="nonexistent_parser"):
            profasta.parser.replace_parser("nonexistent_parser", profasta.parser.DefaultParser)

    def test_list_parsers_contains_builtins(self):
        names = profasta.parser.list_parsers()
        assert "default" in names
        assert "uniprot" in names
        assert "uniprot_like" in names

    def test_list_parsers_returns_list(self):
        assert isinstance(profasta.parser.list_parsers(), list)


class TestWriterRegistry:
    def test_get_builtin_writer(self):
        assert profasta.parser.get_writer("default") is profasta.parser.DefaultWriter

    def test_get_unknown_writer_raises_key_error(self):
        with pytest.raises(KeyError, match="unknown_writer"):
            profasta.parser.get_writer("unknown_writer")

    def test_register_and_get_custom_writer(self):
        class CustomWriter:
            @classmethod
            def write(cls, parsed_header):
                return parsed_header.header

        profasta.parser.register_writer("custom_writer", CustomWriter)
        assert profasta.parser.get_writer("custom_writer") is CustomWriter

    def test_register_builtin_name_raises_value_error(self):
        with pytest.raises(ValueError, match="built-in"):
            profasta.parser.register_writer("default", profasta.parser.DefaultWriter)

    def test_register_duplicate_name_raises_value_error(self):
        class AnotherWriter:
            @classmethod
            def write(cls, parsed_header):
                return parsed_header.header

        profasta.parser.register_writer("dup_writer", AnotherWriter)
        with pytest.raises(ValueError, match="dup_writer"):
            profasta.parser.register_writer("dup_writer", AnotherWriter)

    def test_replace_writer_updates_registry(self):
        class WriterV1:
            @classmethod
            def write(cls, parsed_header):
                return parsed_header.header

        class WriterV2:
            @classmethod
            def write(cls, parsed_header):
                return parsed_header.header

        profasta.parser.register_writer("replaceable_writer", WriterV1)
        profasta.parser.replace_writer("replaceable_writer", WriterV2)
        assert profasta.parser.get_writer("replaceable_writer") is WriterV2

    def test_replace_builtin_writer_raises_key_error(self):
        with pytest.raises(ValueError, match="built-in"):
            profasta.parser.replace_writer("default", profasta.parser.DefaultWriter)

    def test_replace_unregistered_writer_raises_key_error(self):
        with pytest.raises(ValueError, match="nonexistent_writer"):
            profasta.parser.replace_writer("nonexistent_writer", profasta.parser.DefaultWriter)

    def test_list_writers_contains_builtins(self):
        names = profasta.parser.list_writers()
        assert "default" in names
        assert "uniprot" in names
        assert "uniprot_like" in names

    def test_list_writers_returns_list(self):
        assert isinstance(profasta.parser.list_writers(), list)
