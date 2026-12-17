"""Interface to MaxQuant msms.txt PSM files."""

from __future__ import annotations

import csv
import logging
import re
from collections.abc import Iterator, Sequence
from itertools import compress
from pathlib import Path

import numpy as np

from psm_utils.exceptions import PSMUtilsException
from psm_utils.io._base_classes import ReaderBase
from psm_utils.io._utils import set_csv_field_size_limit
from psm_utils.peptidoform import Peptidoform
from psm_utils.psm import PSM

set_csv_field_size_limit()

logger = logging.getLogger(__name__)

MSMS_REQUIRED_COLUMNS = [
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

# MaxQuant modification labels (short codes and default descriptive labels) to modification names
MODIFICATION_NAMES = {
    "ac": "Acetyl",
    "Acetyl (K)": "Acetyl",
    "Acetyl (N-term)": "Acetyl",
    "Acetyl (Protein N-term)": "Acetyl",
    "Amidated (C-term)": "Amidated",
    "Amidated (Peptide C-term)": "Amidated",
    "Amidated (Protein C-term)": "Amidated",
    "Carbamidomethyl (C)": "Carbamidomethyl",
    "Carbamyl (N-term)": "Carbamyl",
    "de": "Deamidated",
    "Deamidation (N)": "Deamidated",
    "Deamidation (NQ)": "Deamidated",
    "Deamidation (Q)": "Deamidated",
    "Dimethyl (KR)": "Dimethyl",
    "gl": "GG",
    "Gln->pyro-Glu": "Gln->pyro-Glu",
    "Glu->pyro-Glu": "Glu->pyro-Glu",
    "GlyGly (K)": "GG",
    "Methyl (KR)": "Methyl",
    "ox": "Oxidation",
    "Ox": "Oxidation",
    "Oxidation (M)": "Oxidation",
    "Oxidation (P)": "Oxidation",
    "ph": "Phospho",
    "Phospho (ST)": "Phospho",
    "Phospho (STY)": "Phospho",
}
# MaxQuant writes pyro-Glu as an N-terminal "gl", and GlyGly (K) as "gl" after the residue
N_TERM_MODIFICATION_NAMES = {("gl", "Q"): "Gln->pyro-Glu", ("gl", "E"): "Glu->pyro-Glu"}
# Modification names and sites (residue, "N-term", or "C-term") to PSI-MOD accessions
PSI_MOD_ACCESSIONS = {
    ("Acetyl", "K"): "MOD:00064",
    ("Acetyl", "N-term"): "MOD:01458",
    ("Amidated", "C-term"): "MOD:00883",
    ("Carbamidomethyl", "C"): "MOD:01060",
    ("Carbamyl", "N-term"): "MOD:01679",
    ("Deamidated", "N"): "MOD:00684",
    ("Deamidated", "Q"): "MOD:00685",
    ("Dimethyl", "K"): "MOD:00084",
    ("Dimethyl", "R"): "MOD:00783",
    ("GG", "K"): "MOD:00492",
    ("Gln->pyro-Glu", "N-term"): "MOD:00040",
    ("Glu->pyro-Glu", "N-term"): "MOD:00420",
    ("Methyl", "K"): "MOD:00085",
    ("Methyl", "R"): "MOD:00414",
    ("Oxidation", "M"): "MOD:00719",
    ("Oxidation", "P"): "MOD:01024",
    ("Phospho", "S"): "MOD:00046",
    ("Phospho", "T"): "MOD:00047",
    ("Phospho", "Y"): "MOD:00048",
}


class MSMSReader(ReaderBase):
    """Reader for MaxQuant msms.txt PSM files."""

    def __init__(
        self,
        filename: str | Path,
        *args,
        **kwargs,
    ) -> None:
        """
        Initialize reader for MaxQuant msms.txt PSM files.

        Parameters
        ----------
        filename
            Path to the MaxQuant msms.txt PSM file.
        *args
            Additional positional arguments passed to parent class.
        **kwargs
            Additional keyword arguments passed to parent class.

        Examples
        --------
        MSMSReader supports iteration:

        >>> from psm_utils.io.maxquant import MSMSReader
        >>> for psm in MSMSReader("msms.txt"):
        ...     print(psm.peptidoform.proforma)
        WFEELSK
        NDVPLVGGK
        GANLGEMTNAGIPVPPGFC[+57.022]VTAEAYK
        ...

        Or a full file can be read at once into a :py:class:`~psm_utils.psm_list.PSMList`
        object:

        >>> reader = MSMSReader("msms.txt")
        >>> psm_list = reader.read_file()

        Notes
        -----
        MaxQuant modification labels are mapped to PSI-MOD accessions, based on the label and the
        modified residue (see :py:data:`MODIFICATION_NAMES` and :py:data:`PSI_MOD_ACCESSIONS`).
        Other labels are kept as-is, with a warning, and can be replaced with
        :py:meth:`~psm_utils.psm_list.PSMList.rename_modifications`.

        MaxQuant does not write fixed modifications in the modified sequence. Add these with
        :py:meth:`~psm_utils.psm_list.PSMList.add_fixed_modifications` and
        :py:meth:`~psm_utils.psm_list.PSMList.apply_fixed_modifications`.

        """
        super().__init__(filename, *args, **kwargs)
        self._unmapped_labels: set[str] = set()
        self._validate_msms()

    def __iter__(self) -> Iterator[PSM]:
        """Iterate over file and return PSMs one-by-one."""
        logger.info("Mapping MaxQuant modification labels to PSI-MOD accessions.")
        logger.warning(
            "MaxQuant does not write fixed modifications, such as carbamidomethylation of "
            "cysteine, in modified sequences. Add these with `PSMList.add_fixed_modifications` "
            "and `PSMList.apply_fixed_modifications`."
        )
        with open(self.filename) as msms_in:
            reader = csv.DictReader(msms_in, delimiter="\t")
            for psm_dict in reader:
                psm = self._get_peptide_spectrum_match(psm_dict)
                yield psm

    def _validate_msms(self) -> None:
        """Validate that the msms.txt file contains required columns."""
        with open(self.filename) as msms_file:
            msms_reader = csv.DictReader(msms_file, delimiter="\t")
            self._evaluate_columns(msms_reader.fieldnames)

    @staticmethod
    def _evaluate_columns(columns: Sequence[str] | None) -> None:
        """Case insensitive column evaluation for msms file."""
        if columns is None:
            raise MSMSParsingError("MSMS file does not contain any columns.")
        columns = list(map(lambda col: col.lower(), columns))
        column_check = [True if col.lower() in columns else False for col in MSMS_REQUIRED_COLUMNS]
        if not all(column_check):
            raise MSMSParsingError(
                f"Missing columns: {list(compress(MSMS_REQUIRED_COLUMNS, list(~np.array(column_check))))}"
            )

    def _get_peptide_spectrum_match(self, psm_dict: dict[str, str]) -> PSM:
        """Return a PSM object from MaxQuant msms.txt PSM file."""
        psm = PSM(
            peptidoform=self._parse_peptidoform(
                psm_dict["Modified sequence"], int(psm_dict["Charge"])
            ),
            spectrum_id=psm_dict["Scan number"],
            run=psm_dict["Raw file"],
            is_decoy=psm_dict["Reverse"] == "+",
            score=float(psm_dict["Score"]),
            precursor_mz=float(psm_dict["m/z"]),
            retention_time=float(psm_dict["Retention time"]),
            protein_list=psm_dict["Proteins"].split(";") if psm_dict["Proteins"] else None,
            pep=psm_dict["PEP"],
            source="msms",
            provenance_data=({"msms_filename": str(self.filename)}),
            metadata={
                col: str(psm_dict[col])
                for col in psm_dict.keys()
                if col not in MSMS_REQUIRED_COLUMNS
            },
        )
        return psm

    def _parse_peptidoform(self, modified_seq: str, charge: int) -> Peptidoform:
        """Parse modified sequence to Peptidoform."""
        # pattern to match open and closed round brackets
        pattern = re.compile(r"\(((?:[^)(]+|\((?:[^)(]+|\([^)(]*\))*\))*)\)")
        modified_seq = modified_seq.strip("_")

        parts = []
        end = 0
        residue = ""
        for match in pattern.finditer(modified_seq):
            if match.start() > end:
                residue = modified_seq[match.start() - 1]
            parts.append(modified_seq[end : match.start()])
            end = match.end()
            label = match[1]
            if match.start() == 0:
                name = N_TERM_MODIFICATION_NAMES.get((label, modified_seq[end : end + 1]))
                accession = self._get_accession(label, "N-term", name)
                parts.append(f"[{accession or label}]-")
            elif end == len(modified_seq) and (accession := self._get_accession(label, "C-term")):
                parts.append(f"-[{accession}]")
            elif accession := self._get_accession(label, residue):
                parts.append(f"[{accession}]")
            else:
                parts.append(f"-[{label}]" if end == len(modified_seq) else f"[{label}]")
            if not accession:
                self._warn_unmapped(label)
        parts.append(modified_seq[end:])

        return Peptidoform("".join(parts) + f"/{charge}")

    @staticmethod
    def _get_accession(label: str, site: str, name: str | None = None) -> str | None:
        """Get the PSI-MOD accession for a MaxQuant modification label on a site."""
        name = name or MODIFICATION_NAMES.get(label)
        return PSI_MOD_ACCESSIONS.get((name, site)) if name else None

    def _warn_unmapped(self, label: str) -> None:
        """Warn once per reader for a MaxQuant modification label without PSI-MOD mapping."""
        if label not in self._unmapped_labels:
            self._unmapped_labels.add(label)
            logger.warning(
                f"No PSI-MOD mapping for MaxQuant modification label `{label}`; keeping it as-is. "
                "Use `PSMList.rename_modifications` to replace it with a valid ProForma label."
            )


class MSMSParsingError(PSMUtilsException):
    """Error while parsing MaxQuant msms.txt PSM file."""
