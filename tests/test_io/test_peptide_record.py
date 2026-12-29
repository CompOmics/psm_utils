"""Tests for psm_utils.io.peptide_record."""

import pytest

from psm_utils.io.peptide_record import (
    InvalidPeprecError,
    InvalidPeprecModificationError,
    PeptideRecordReader,
    PeptideRecordWriter,
    _analyze_peprec_file,
    peprec_to_proforma,
)
from psm_utils.psm import PSM
from psm_utils.psm_list import PSMList


class TestPeprecFileAnalysis:
    def test_analyze_peprec_file(self):
        # Tab
        separator, header = _analyze_peprec_file("./tests/test_data/peprec.tsv")
        assert separator == "\t"
        assert "spec_id" in header
        assert "peptide" in header
        assert "modifications" in header

        # Comma
        separator, header = _analyze_peprec_file("./tests/test_data/peprec.csv")
        assert separator == ","
        assert "spec_id" in header
        assert "peptide" in header
        assert "modifications" in header

        # Space
        separator, header = _analyze_peprec_file("./tests/test_data/peprec.txt")
        assert separator == " "
        assert "spec_id" in header
        assert "peptide" in header
        assert "modifications" in header

        # Invalid: Mixed use of separators
        with pytest.raises(InvalidPeprecError):
            _analyze_peprec_file("./tests/test_data/peprec_invalid.csv")


class TestPeprecToProforma:
    def test_peprec_to_proforma(self):
        # Valid cases
        valid_test_cases = [
            (("ACDMEK", ""), "ACDMEK"),
            (("ACDMEK", "-"), "ACDMEK"),
            (("ACDMEK", "4|Oxidation"), "ACDM[Oxidation]EK"),
            (("ACDMEK", "0|Acetylation"), "[Acetylation]-ACDMEK"),
            (("ACDMEK", "-1|Amidation"), "ACDMEK-[Amidation]"),
            (("ACDMEK", "4|Oxidation|-1|Amidation"), "ACDM[Oxidation]EK-[Amidation]"),
            (("ACDMEK", "0|Acetyl|4|Ox|-1|Amide"), "[Acetyl]-ACDM[Ox]EK-[Amide]"),
            (
                ("ACDMEK", "6|Methylation|-1|Amide"),
                "ACDMEK[Methylation]-[Amide]",
            ),  # See levitsky/pyteomics/#77
            (("MCDMEK", "0|Acetyl|1|Oxidation"), "[Acetyl]-M[Oxidation]CDMEK"),
            (("ACDMEK", "", "2"), "ACDMEK/2"),
        ]
        for test_in, expected_out in valid_test_cases:
            test_out = peprec_to_proforma(*test_in)
            assert test_out.proforma == expected_out

        # Invalid cases
        invalid_test_cases = [
            ("ACDE", "|"),
            ("ACDE", "8|Oxidation"),
        ]
        for test_in in invalid_test_cases:
            with pytest.raises(InvalidPeprecModificationError):
                peprec_to_proforma(*test_in)


class TestPeptideRecordReader:
    # TODO!!!
    def test_read_file(self):
        pass

    def test_read_file_without_optional_values(self, tmp_path):
        """Read back a file with PSMs that lack a retention time, score, charge, or label."""
        psm_list = PSMList(
            psm_list=[
                PSM(peptidoform="ACDEK/2", spectrum_id="1", retention_time=0.0, score=0.0),
                PSM(peptidoform="ACDEK", spectrum_id="2"),
            ]
        )
        filename = tmp_path / "test.peprec"
        with PeptideRecordWriter(filename) as writer:
            writer.write_file(psm_list)

        psms = PeptideRecordReader(filename).read_file()
        assert [psm.retention_time for psm in psms] == [0.0, None]
        assert [psm.score for psm in psms] == [0.0, None]
        assert [psm.get_precursor_charge() for psm in psms] == [2, None]
        assert [psm.is_decoy for psm in psms] == [None, None]
