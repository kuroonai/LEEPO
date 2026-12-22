"""Reference data transcribed from Xu, Khan & Burgess, Int. J. Pharm. 423 (2012) 410-418.

Only values printed in the paper are included; nothing here is estimated by
LEEPO.  Use them as starting points and replace them with your own
measurements whenever you have them.
"""

from __future__ import annotations

import pandas as pd

CITATION = (
    "Xu X., Khan M.A., Burgess D.J. Predicting hydrophilic drug encapsulation inside "
    "unilamellar liposomes. Int. J. Pharm. 423 (2012) 410-418. doi:10.1016/j.ijpharm.2011.12.019"
)

# Table 1 - bilayer thickness of common lipids.
_THICKNESS = [
    # lipid, chain carbons, Tm (degC), thickness (nm), +/- (nm), method, condition, source
    ("DSPC", 18, 55.0, 5.1, 0.3, "Refractive index", "21 °C", "Marra & Israelachvili 1985"),
    ("DSPC", 18, 55.0, 5.15, 0.1, "X-ray", "60 °C", "Lewis & Engelman 1983"),
    ("DPPC", 16, 41.0, 4.6, 0.3, "Refractive index", "21 °C", "Marra & Israelachvili 1985"),
    ("DPPC", 16, 41.0, 4.8, 0.1, "X-ray", "44 °C", "Lewis & Engelman 1983"),
    ("DPPC", 16, 41.0, 4.8, None, "X-ray", "20 °C", "Nagle & Tristram-Nagle 2000"),
    ("DPPC", 16, 41.0, 3.9, None, "X-ray", "50 °C", "Nagle & Tristram-Nagle 2000"),
    ("DMPC", 14, 23.0, 3.8, 0.3, "Refractive index", "30 °C", "Marra & Israelachvili 1985"),
    ("DMPC", 14, 23.0, 3.7, None, "X-ray", "30 °C", "Nagle & Tristram-Nagle 2000"),
    ("DMPC", 14, 23.0, 4.2, 0.3, "Refractive index", "16 °C", "Marra & Israelachvili 1985"),
    ("DSPG", 18, 53.6, 5.28, 0.04, "SAXS", "pH 7.4, room temp.", "Pabst et al. 2008"),
    ("DPPG", 16, 40.2, 5.02, 0.04, "SAXS", "pH 7.4, room temp.", "Pabst et al. 2008"),
    ("DMPG", 14, 22.4, 4.84, 0.04, "SAXS", "pH 7.4, room temp.", "Pabst et al. 2008"),
    ("DPPS", 16, None, 5.2, 0.8, "AFM", "", "Zhang et al. 2009"),
    ("DPPS", 16, None, 5.55, 0.01, "X-ray", "pH 3.7", "Fanucci et al. 2001"),
    ("DPTAP", 16, 45.4, 4.0, None, "AFM", "", "McKiernan et al. 2008"),
    ("SOPC", 18, -14.0, 4.9, 0.1, "X-ray", "20 °C", "Lewis & Engelman 1983"),
]

# Table 2 - molecular area from Langmuir isotherms at 25 degC (Angstrom^2 in the paper).
_AREA = [
    # sample, sub-phase, area (A^2), +/- (A^2)
    ("DSPC:cholesterol:DPTAP 6:3:2", "DI water", 36.92, 0.37),
    ("DSPC:cholesterol:DPTAP 6:3:2", "10 mM HEPES pH 7.4", 39.76, 0.56),
    ("DSPC:cholesterol:DPTAP 6:3:2", "10 mM HEPES + 5 mg/mL tenofovir", 39.13, None),
    ("DSPC:cholesterol:DPTAP 6:3:2", "20 mM HEPES", 38.79, 0.62),
    ("DSPC:cholesterol:DPTAP 6:3:2", "5 mM NaCl", 37.81, 0.81),
    ("DSPC:cholesterol:DPTAP 6:3:2", "20 mM NaCl", 37.28, 0.72),
    ("DSPC:cholesterol:DPTAP 6:3:2", "10 mM phosphate", 37.56, 0.35),
    ("DSPC:cholesterol:DPTAP 6:3:2", "50 mM phosphate", 37.64, 0.10),
    ("DSPC:cholesterol:DPTAP 6:3:2", "100 mM phosphate", 37.65, 0.45),
    ("DSPC", "DI water", 50.00, 0.34),
    ("DSPC", "10 mM HEPES", 51.15, 0.16),
    ("DSPC", "10 mM phosphate", 50.09, 0.19),
    ("Cholesterol", "DI water", 37.62, 0.73),
    ("Cholesterol", "10 mM HEPES", 39.85, 0.39),
    ("Cholesterol", "10 mM phosphate", 37.94, 0.09),
    ("DPTAP", "DI water", 56.78, 0.48),
    ("DPTAP", "10 mM HEPES", 57.04, 0.88),
    ("DPTAP", "10 mM phosphate", 53.54, 0.69),
]

# Table 3 - tenofovir liposomes (DSPC:cholesterol:DPTAP 6:3:2), thin-film hydration + extrusion.
_TABLE3 = [
    # drug mg/mL, lipid mM, buffer, mean nm, SD nm, area nm2, thickness nm, paper prediction %, exp %, exp +/-
    (0.5, 30.0, "10 mM HEPES pH 7.4", 147.4, 30.7, 0.3976, 5.1, 8.66, 9.2, 1.4),
    (2.5, 76.45, "10 mM HEPES pH 7.4", 153.6, 25.0, 0.3976, 5.1, 22.02, 24.3, 1.9),
    (1.0, 76.45, "10 mM HEPES pH 7.4", 111.9, 17.5, 0.3976, 5.1, 15.15, 14.9, 1.9),
    (1.0, 76.45, "10 mM HEPES pH 7.4", 157.4, 30.5, 0.3976, 5.1, 23.37, 29.0, 1.8),
    (6.9, 49.04, "10 mM HEPES pH 7.4", 163.5, 32.7, 0.3976, 5.1, 15.76, 14.4, 2.1),
    (1.0, 49.04, "10 mM HEPES pH 7.4", 166.9, 35.6, 0.3976, 5.1, 16.38, 21.7, 1.8),
    (0.5, 95.0, "10 mM HEPES pH 7.4", 131.0, 34.4, 0.3976, 5.1, 25.85, 29.1, 1.3),
    (0.5, 95.0, "10 mM HEPES pH 7.4", 170.6, 36.8, 0.3976, 5.1, 32.61, 35.5, 1.9),
    (1.0, 152.9, "10 mM HEPES pH 7.4", 162.1, 39.3, 0.3976, 5.1, 51.34, 45.7, 1.7),
    (1.0, 120.0, "10 mM HEPES pH 7.4", 169.4, 15.9, 0.3976, 5.1, 36.68, 36.5, 2.0),
    (1.0, 120.0, "10 mM phosphate pH 7.4", 155.8, 19.4, 0.3756, 5.1, 32.13, 32.5, 1.5),
]

# Table 4 - literature data.  Where the source gave no size spread the paper assumed
# SD = 20 % of the mean (size_sd left empty here).  The two iodine formulations of
# Schneider et al. (1995) are omitted because their lipid content is given in mg/g,
# not as a molar concentration.
_TABLE4 = [
    # mean nm, SD nm, area nm2, thickness nm, lipid mM, exp %, paper prediction %, solute, source
    (450.0, None, 0.40, 4.8, 66.0, 64.6, 63.40, "Sucrose", "Szoka & Papahadjopoulos 1978"),
    (200.0, None, 0.40, 4.8, 66.0, 30.1, 26.82, "Sucrose", "Szoka & Papahadjopoulos 1978"),
    (138.6, None, 0.40, 4.2, 30.0, 6.51, 8.25, "Hemoglobin", "Arifin & Palmer 2003"),
    (91.4, None, 0.40, 4.2, 30.0, 5.95, 5.12, "Hemoglobin", "Arifin & Palmer 2003"),
    (71.4, None, 0.40, 4.2, 30.0, 2.33, 3.79, "Hemoglobin", "Arifin & Palmer 2003"),
    (115.0, None, 0.40, 5.1, 150.0, 27.0, 32.39, "Calcein", "Berger et al. 2001"),
    (105.0, None, 0.40, 5.1, 150.0, 28.0, 29.08, "Calcein", "Berger et al. 2001"),
    (229.0, 35.0, 0.40, 4.8, 20.0, 4.5, 8.99, "5,6-CF", "Elorza et al. 1993"),
    (189.0, 5.0, 0.40, 4.8, 20.0, 3.24, 6.84, "5,6-CF", "Elorza et al. 1993"),
    (109.0, 5.0, 0.40, 4.8, 20.0, 2.3, 3.65, "5,6-CF", "Elorza et al. 1993"),
    (110.0, 60.0, 0.40, 4.8, 16.0, 7.0, 6.88, "SOD", "Corvo et al. 1999"),
]


def bilayer_thickness() -> pd.DataFrame:
    """Bilayer thickness of common lipids (Table 1 of the paper)."""
    return pd.DataFrame(_THICKNESS, columns=[
        "lipid", "chain_carbons", "tm_celsius", "thickness_nm", "plus_minus_nm",
        "method", "condition", "source",
    ])


def molecular_area() -> pd.DataFrame:
    """Lipid molecular areas in different media at 25 degC (Table 2 of the paper)."""
    df = pd.DataFrame(_AREA, columns=["sample", "medium", "area_A2", "plus_minus_A2"])
    df.insert(3, "area_nm2", df["area_A2"] / 100.0)
    return df


def tenofovir_dataset() -> pd.DataFrame:
    """Experimental tenofovir liposome data (Table 3 of the paper)."""
    df = pd.DataFrame(_TABLE3, columns=[
        "drug_mg_ml", "lipid_conc", "buffer", "mean_size", "size_sd", "lipid_area",
        "bilayer_thickness", "paper_prediction", "experimental_ee", "experimental_sd",
    ])
    return df


def literature_dataset() -> pd.DataFrame:
    """Literature encapsulation data (Table 4 of the paper)."""
    return pd.DataFrame(_TABLE4, columns=[
        "mean_size", "size_sd", "lipid_area", "bilayer_thickness", "lipid_conc",
        "experimental_ee", "paper_prediction", "solute", "source",
    ])


DATASETS = {
    "Tenofovir liposomes (Xu 2012, Table 3)": tenofovir_dataset,
    "Literature data (Xu 2012, Table 4)": literature_dataset,
}


def ideal_mixing_area(components) -> float:
    """Mole-fraction-weighted mean molecular area of a lipid mixture.

    ``components`` is an iterable of ``(molar_ratio, area)`` pairs.  Real
    mixtures - especially with cholesterol - pack tighter than this (the 6:3:2
    DSPC:cholesterol:DPTAP mixture of the paper measured ~20 % below the ideal
    value), so treat the result as an upper estimate.
    """
    pairs = [(float(r), float(a)) for r, a in components if r and float(r) > 0]
    total = sum(r for r, _ in pairs)
    if total <= 0:
        raise ValueError("At least one component needs a positive molar ratio")
    return sum(r * a for r, a in pairs) / total
