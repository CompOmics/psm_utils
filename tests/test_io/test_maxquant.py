import pytest

import psm_utils.io.maxquant as maxquant
from psm_utils import Peptidoform

TEST_COL = [
    "Raw file",
    "Scan number",
    "Charge",
    "Modified sequence",
    "Proteins",
    "m/z",
    "Reverse",
    "Retention time",
    "PEP",
    "Score",
]


class TestMSMSReader:
    def test_evaluate_columns(self):
        columns = TEST_COL.copy()
        # Test with the right column names
        maxquant.MSMSReader._evaluate_columns(columns)

        # Test with right columns names but lowercase columnname
        columns[0] = "raw file"
        maxquant.MSMSReader._evaluate_columns(columns)

        # Test when column name is missing
        columns.remove("m/z")
        with pytest.raises(maxquant.MSMSParsingError):
            maxquant.MSMSReader._evaluate_columns(columns)

    def test_parse_peptidoform(self):
        test_cases = {
            "input": [
                ("_VGVGFGR_", 2),
                ("_MCK_", 2),
                ("_(ac)EEEIAALVIDNGSGMCK_", 2),
                ("_(gl)QYDADLEQILIQWITTQCRK_", 2),
                ("_LAM(ox)QEFMILPVGAANFR_", 2),
                ("_VGVN(de)GFGR_", 2),
                ("_(ac)EEEIAALVIDNGSGM(ox)CK_", 2),
                ("_(ac)SDKPDM(ox)AEIEK_", 2),
                ("_YYWGGHYSWDM(Ox)AK_", 2),
                ("_YYWGGHYSWDM(Oxidation (M))AK_", 2),
                ("_YYWGGHYM(ox)WDM(ox)AK_", 2),
                ("_(Acetyl (Protein N-term))ATGPM(ox)SFLK_", 2),
                ("_ACDE(Amidated (Peptide C-term))_", 2),
                ("_ACM(Ox)DE(Amidated (Peptide C-term))_", 2),
                ("_(ac)AK(ac)DEK_", 2),
                ("_PEPK(gl)TIDEK_", 2),
                ("_PEPT(Custom (T))IDEK_", 2),
                ("_PEPTIDEK(gl)_", 2),
                ("_(gl)EPEPTIDE_", 2),
                ("_PEPTIDEK(Novel)_", 2),
                # "_(Acetyl (Protein N-term))M(Ox)ACM(Ox)DEM(Ox)(Amidated (Peptide C-term))_",  # See levitsky/pyteomics/#77
            ],
            "expected_output": [
                "VGVGFGR/2",
                "MCK/2",
                "[MOD:01458]-EEEIAALVIDNGSGMCK/2",
                "[MOD:00040]-QYDADLEQILIQWITTQCRK/2",
                "LAM[MOD:00719]QEFMILPVGAANFR/2",
                "VGVN[MOD:00684]GFGR/2",
                "[MOD:01458]-EEEIAALVIDNGSGM[MOD:00719]CK/2",
                "[MOD:01458]-SDKPDM[MOD:00719]AEIEK/2",
                "YYWGGHYSWDM[MOD:00719]AK/2",
                "YYWGGHYSWDM[MOD:00719]AK/2",
                "YYWGGHYM[MOD:00719]WDM[MOD:00719]AK/2",
                "[MOD:01458]-ATGPM[MOD:00719]SFLK/2",
                "ACDE-[MOD:00883]/2",
                "ACM[MOD:00719]DE-[MOD:00883]/2",
                "[MOD:01458]-AK[MOD:00064]DEK/2",
                "PEPK[MOD:00492]TIDEK/2",
                "PEPT[Custom (T)]IDEK/2",
                "PEPTIDEK[MOD:00492]/2",
                "[MOD:00420]-EPEPTIDE/2",
                "PEPTIDEK-[Novel]/2",
                # "[Acetyl (Protein N-term)]-M[Ox]ACM[Ox]DEM[Ox]-[Amidated (Peptide C-term)]",
            ],
        }

        msms_reader = maxquant.MSMSReader("./tests/test_data/test_msms.txt")

        for test_in, expected_out in zip(test_cases["input"], test_cases["expected_output"]):
            output = msms_reader._parse_peptidoform(*test_in)
            assert output.proforma == expected_out

    def test_unmapped_modification_label_warns_once(self, caplog):
        msms_reader = maxquant.MSMSReader("./tests/test_data/test_msms.txt")
        with caplog.at_level("WARNING", logger="psm_utils.io.maxquant"):
            for _ in range(2):
                msms_reader._parse_peptidoform("_PEPT(Custom (T))IDEK(Custom (T))_", 2)
        assert ["Custom (T)" in record.message for record in caplog.records] == [True]

    def test_fixed_modifications_warning(self, caplog):
        with caplog.at_level("WARNING", logger="psm_utils.io.maxquant"):
            list(maxquant.MSMSReader("./tests/test_data/test_msms.txt"))
        assert sum("fixed modifications" in r.message for r in caplog.records) == 1


UNIMOD_MASS_SHIFTS = {
    "Acetyl": 42.010565,
    "Amidated": -0.984016,
    "Carbamidomethyl": 57.021464,
    "Carbamyl": 43.005814,
    "Deamidated": 0.984016,
    "Dimethyl": 28.0313,
    "GG": 114.042927,
    "Gln->pyro-Glu": -17.026549,
    "Glu->pyro-Glu": -18.010565,
    "Methyl": 14.01565,
    "Oxidation": 15.994915,
    "Phospho": 79.966331,
}


@pytest.mark.parametrize(("name", "site"), list(maxquant.PSI_MOD_ACCESSIONS))
def test_psi_mod_accession_mass_shift(name, site):
    """Each PSI-MOD accession has the mass shift of the corresponding Unimod modification."""
    accession = maxquant.PSI_MOD_ACCESSIONS[(name, site)]
    if site == "N-term":
        modified = f"[{accession}]-QPEPTIDE"
    elif site == "C-term":
        modified = f"QPEPTIDE-[{accession}]"
    else:
        modified = f"QPEPTIDE{site}[{accession}]"
    unmodified = Peptidoform(modified).sequence
    shift = Peptidoform(modified).theoretical_mass - Peptidoform(unmodified).theoretical_mass
    assert shift == pytest.approx(UNIMOD_MASS_SHIFTS[name], abs=1e-5)
