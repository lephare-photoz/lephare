"""Python-only additions to the C++-bound :class:`lephare.PhotoZ` class.

This module does not define a new class: ``@continueClass`` (see
:mod:`lephare._utils`) monkey-patches the methods defined below directly
onto the compiled ``lephare._lephare.PhotoZ`` class (exposed as
:class:`lephare.PhotoZ`). The full attribute/method reference for that
class --- ``run_photoz``, ``fit``, ``physical_parameters``,
``read_photoz_sources``, etc. --- is in the C++ API documentation
(``PhotoZ`` in ``src/lib/photoz_lib.h``); this module only adds the
pure-Python convenience method(s) below, which have no C++ equivalent.
"""

import os

import numpy as np
from astropy.table import Column, Table

from ._lephare import ZFLAG_DEFINITION, ZFLAG_NOT_COMPUTED, PhotoZ, readOutKeywords
from ._utils import continueClass

# meta data keys that are too long for a FITS header, and their FITS name
FITS_META_KEYS = {"Z_FLAG_PAR": "ZFLAGPAR", "Z_FLAG_DEF": "ZFLAGDEF"}

__all__ = [
    "PhotoZ",
]


@continueClass
class PhotoZ:  # noqa: F811
    pdfdict = {
        "MASS": 0,
        "SFR": 1,
        "SSFR": 2,
        "LDUST": 3,
        "LIR": 4,
        "AGE": 5,
        "COL1": 6,
        "COL2": 7,
        "MREF": 8,
        "MIN_ZG": 9,
        "MIN_ZQ": 10,
        "BAY_ZG": 11,
        "BAY_ZQ": 12,
    }

    def build_output_tables(self, srclist, para_out=None, filename=None):
        t = Table()
        if len(srclist) == 0:
            return srclist
        # BUILD THE TABLE OF THE OUTPUT PARAMETERS
        d = np.loadtxt(os.path.join(os.environ["LEPHAREDIR"], "alloutputkeys.txt"), dtype="str")
        allkeys = {}
        for count, label in enumerate(d[:, 0]):
            allkeys[label] = (d[count, 1], d[count, 2])
        outkeys = readOutKeywords(self.outpara) if para_out is None else readOutKeywords(para_out)
        outputs = {}
        for key in outkeys:
            # Extract the type and the attribute of src to be extracted
            # for a given keyword (first coloumn)
            typ, attr = allkeys[key]
            is_array = False
            # In case the attribute is an array
            if "[" in attr:
                tmp = attr.split("[")
                attr = tmp[0]
                try:
                    index = int(tmp[1][0])
                except ValueError:
                    index = tmp[1][1:-2]
                is_array = True
            outputs[key] = []
            # Loop over all sources
            for src in srclist:
                # the redshift quality flag is computed by the C++ code when
                # Z_FLAG is in PARA_OUT. If this was not the case (e.g. para_out
                # given here), compute it now with the Z_FLAG_PAR parameters.
                if key == "Z_FLAG":
                    if src.zflag == ZFLAG_NOT_COMPUTED:
                        src.compute_zflag(self.zflag_par)
                    outputs[key].append(src.zflag)
                elif is_array is False:
                    outputs[key].append(getattr(src, attr))
                else:
                    getarr = getattr(src, attr)
                    # Check the value exists at [index] (otherwise put nan)
                    try:
                        outputs[key].append(getarr[index])
                    except (KeyError, IndexError, TypeError):
                        outputs[key].append(np.nan)
            # Add all the valiues to a table
            t.add_column(Column(name=key, dtype=typ, data=outputs[key]))
        if "Z_FLAG" in outputs:
            t.meta["Z_FLAG_PAR"] = self.zflag_par.to_string()
            t.meta["Z_FLAG_DEF"] = ZFLAG_DEFINITION
        # NOW THE PDFS, IN THE SAME TABLE FOR NOW
        for typ in self.pdftype:
            if typ not in self.pdfdict:
                print("Warning: the key ", typ, " is unknwon in PDZ_TYPE")
                continue  # type unknwon
            arr = []
            key = self.pdfdict[typ]
            for src in srclist:
                pdf = src.pdfmap[key]
                arr.append(pdf.vPDF)
            t.add_column(Column(name="PDF_" + typ + "()", dtype=float, data=arr))
            # use the last src object to get the x-axis values
            t.meta[typ] = " ".join(str(e) for e in pdf.xaxis)

        if filename is not None:  # pragma no cover
            self.save_table(t, filename)
        return t

    def save_table(self, table, filename, fmt="fits", overwrite=True):
        if fmt == "fits":
            # FITS keywords are limited to 8 characters, and astropy can neither
            # write nor read back a long string in a HIERARCH card (the value
            # of Z_FLAG_PAR is about 100 characters long): the Z_FLAG meta data
            # are written with 8-character keywords (ZFLAGPAR, ZFLAGDEF).
            table = table.copy(copy_data=False)
            for key, fitskey in FITS_META_KEYS.items():
                if key in table.meta:
                    table.meta[fitskey] = table.meta.pop(key)
            table.write(filename, format="fits", overwrite=overwrite)
