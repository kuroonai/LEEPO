"""Literature library: lipids, bilayer structures, solutes and PEG layers.

Every value in this module was read in the cited source while the library was
compiled; nothing is estimated by LEEPO.  ``basis`` says how each value was
seen:

* ``primary``    - read in a table or the text of the original paper
* ``manuscript`` - read in the accepted-manuscript version of the original paper
* ``abstract``   - read in the abstract of the original paper only
* ``secondary``  - read in a later paper or compilation that quotes the original
* ``vendor``     - read on a supplier's data page (a compilation, not a measurement)
* ``database``   - read in a public chemical database record
* ``derived``    - calculated here from a value read in the source (formula given)

Bilayer areas and thicknesses are for fully hydrated bilayers at the stated
temperature.  The thickness used by the model is the Luzzati thickness
``D_B = 2 V_L / A`` (the thickness of the bilayer if lipid and water were
sharply separated), which is consistent with the area per lipid.

Scattering areas of fluid bilayers (0.60-0.72 nm^2) are much larger than the
Langmuir-trough areas (0.38-0.40 nm^2) with which Xu et al. (2012) validated
the model, and the predicted EE is proportional to the area.  Calibrate against
a measurement of your own system whenever you can.
"""

from __future__ import annotations

import numpy as np
import pandas as pd

SOURCES = {
    "K11": dict(
        citation="Kučerka N., Nieh M.-P., Katsaras J. Fluid phase lipid areas and bilayer "
                 "thicknesses of commonly used phosphatidylcholines as a function of temperature. "
                 "Biochim. Biophys. Acta Biomembr. 1808 (2011) 2761-2771.",
        doi="10.1016/j.bbamem.2011.07.022",
        url="https://nrc-publications.canada.ca/eng/view/accepted/?id=004d8b25-948a-4490-9fc2-127b470c45ad"),
    "K08": dict(
        citation="Kučerka N., Nagle J.F., Sachs J.N., Feller S.E., Pencer J., Jackson A., Katsaras J. "
                 "Lipid bilayer structure determined by the simultaneous analysis of neutron and "
                 "X-ray scattering data. Biophys. J. 95 (2008) 2356-2367.",
        doi="10.1529/biophysj.108.132662",
        url="http://lipid.phys.cmu.edu/papers08/SDP-08.pdf"),
    "NTN00": dict(
        citation="Nagle J.F., Tristram-Nagle S. Structure of lipid bilayers. "
                 "Biochim. Biophys. Acta 1469 (2000) 159-195.",
        doi="10.1016/S0304-4157(00)00016-2",
        url="http://lipid.phys.cmu.edu/bba/bba.pdf"),
    "TN02": dict(
        citation="Tristram-Nagle S., Liu Y., Legleiter J., Nagle J.F. Structure of gel phase DMPC "
                 "determined by X-ray diffraction. Biophys. J. 83 (2002) 3324-3335.",
        doi="10.1016/S0006-3495(02)75333-2", url="http://lipid.phys.cmu.edu/DMPC/dmpcgel02.pdf"),
    "A18": dict(
        citation="Arsov Z., González-Ramírez E.J., Goñi F.M., Tristram-Nagle S., Nagle J.F. "
                 "Phase behavior of palmitoyl and egg sphingomyelin. "
                 "Chem. Phys. Lipids 213 (2018) 102-110.",
        doi="10.1016/j.chemphyslip.2018.03.003",
        url="http://lipid.phys.cmu.edu/papers18/SPMcpl.pdf"),
    "P12": dict(
        citation="Pan J., Heberle F.A., Tristram-Nagle S., Szymanski M., Koepfinger M., Katsaras J., "
                 "Kučerka N. Molecular structures of fluid phase phosphatidylglycerol bilayers as "
                 "determined by small angle neutron and X-ray scattering. "
                 "Biochim. Biophys. Acta Biomembr. 1818 (2012) 2135-2148.",
        doi="10.1016/j.bbamem.2012.05.007",
        url="https://pmc.ncbi.nlm.nih.gov/articles/PMC3673316"),
    "P14": dict(
        citation="Pan J., Cheng X., Monticelli L., Heberle F.A., Kučerka N., Tieleman D.P., Katsaras J. "
                 "The molecular structure of a phosphatidylserine bilayer determined by scattering "
                 "and molecular dynamics simulations. Soft Matter 10 (2014) 3716-3725.",
        doi="10.1039/C4SM00066H", url="https://www.osti.gov/biblio/1133561"),
    "D20": dict(
        citation="Doktorova M., Kučerka N., Kinnun J.J., et al. Molecular structure of sphingomyelin "
                 "in fluid phase bilayers determined by the joint analysis of small-angle neutron "
                 "and X-ray scattering data. J. Phys. Chem. B 124 (2020) 5186-5200.",
        doi="10.1021/acs.jpcb.0c03389",
        url="https://pmc.ncbi.nlm.nih.gov/articles/PMC7458099"),
    "P09": dict(
        citation="Pan J., Tristram-Nagle S., Nagle J.F. Effect of cholesterol on structural and "
                 "mechanical properties of membranes depends on lipid chain saturation. "
                 "Phys. Rev. E 80 (2009) 021931.",
        doi="10.1103/PhysRevE.80.021931",
        url="https://www.cmu.edu/biolphys/jfstn/FinalCholPRE.pdf"),
    "KW95": dict(
        citation="Kenworthy A.K., Hristova K., Needham D., McIntosh T.J. Range and magnitude of the "
                 "steric pressure between bilayers containing phospholipids with covalently "
                 "attached poly(ethylene glycol). Biophys. J. 68 (1995) 1921-1936.",
        doi="10.1016/S0006-3495(95)80369-3",
        url="https://pmc.ncbi.nlm.nih.gov/articles/PMC1282095"),
    "AVANTI": dict(
        citation="Avanti Research (Avanti Polar Lipids) product data pages: formula weight and "
                 "transition temperature of each lipid.",
        doi="", url="https://avantiresearch.com"),
    "AVANTI-TM": dict(
        citation="Avanti Research, 'Phase Transition Temperatures for Glycerophospholipids', which "
                 "cites Silvius J.R., in Lipid-Protein Interactions, Wiley, New York, 1982, and the "
                 "LIPIDAT database (NIST Standard Reference Database 34).",
        doi="", url="https://avantiresearch.com/tech-support/physical-properties/phase-transition-temps"),
    "F23": dict(
        citation="Farzi et al., Molecules (2023), quoting Arsov et al., Chem. Phys. Lipids 213 "
                 "(2018) 102-110 for the transition of egg sphingomyelin.",
        doi="10.3390/molecules29010135", url="https://pmc.ncbi.nlm.nih.gov/articles/PMC10780055"),
    "PUBCHEM": dict(
        citation="PubChem compound records (molecular weight). National Center for "
                 "Biotechnology Information.",
        doi="", url="https://pubchem.ncbi.nlm.nih.gov"),
    "SS61": dict(
        citation="Schultz S.G., Solomon A.K. Determination of the effective hydrodynamic radii of "
                 "small molecules by viscometry. J. Gen. Physiol. 44 (1961) 1189-1199.",
        doi="10.1085/jgp.44.6.1189", url="https://pmc.ncbi.nlm.nih.gov/articles/PMC2195139"),
    "A04": dict(
        citation="Armstrong J.K. et al. The hydrodynamic radii of "
                 "macromolecules and their effect on red blood cell aggregation. "
                 "Biophys. J. 87 (2004) 4259-4270.",
        doi="10.1529/biophysj.104.047746",
        url="https://pmc.ncbi.nlm.nih.gov/articles/PMC1304934"),
    "E09": dict(
        citation="Erickson H.P. Size and shape of protein molecules at the nanometer level "
                 "determined by sedimentation, gel filtration, and electron microscopy. "
                 "Biol. Proced. Online 11 (2009) 32-51.",
        doi="10.1007/s12575-009-9008-x",
        url="https://pmc.ncbi.nlm.nih.gov/articles/PMC3055910"),
    "AH06": dict(
        citation="Aragon S., Hahn D.K. Biophys. J. 91 (2006) 1591-1603 (Table 3: experimental "
                 "translational diffusion coefficients of proteins at 20 °C).",
        doi="10.1529/biophysj.105.078188",
        url="https://pmc.ncbi.nlm.nih.gov/articles/PMC1544285"),
    "S26": dict(
        citation="Strandberg et al., Molecules (2026), quoting Wooten et al., ACS Appl. Mater. "
                 "Interfaces 8 (2016) 21806 for the radius of carboxyfluorescein.",
        doi="10.3390/molecules31234245", url="https://pmc.ncbi.nlm.nih.gov/articles/PMC13860087"),
    "M26": dict(
        citation="Malykhina et al., Cell Death Discov. (2026), quoting Palacios-Ortega et al., "
                 "Biochim. Biophys. Acta Biomembr. 1862 (2020) 183311 for the radius of calcein.",
        doi="10.1038/s41420-026-03133-8", url="https://pmc.ncbi.nlm.nih.gov/articles/PMC13265816"),
    "XU12": dict(
        citation="Xu X., Khan M.A., Burgess D.J. Predicting hydrophilic drug encapsulation inside "
                 "unilamellar liposomes. Int. J. Pharm. 423 (2012) 410-418.",
        doi="10.1016/j.ijpharm.2011.12.019", url="https://doi.org/10.1016/j.ijpharm.2011.12.019"),
}

# abbreviation, name, molecular weight (g/mol), form, Tm (degC), net charge at pH 7.4, Tm source
# MW: Avanti product page "formula weight".  Charge is assigned from the head group.
_LIPIDS = [
    ("DLPC", "1,2-dilauroyl-sn-glycero-3-phosphocholine (12:0 PC)", 621.826, "", -2.0, 0, "AVANTI-TM"),
    ("DMPC", "1,2-dimyristoyl-sn-glycero-3-phosphocholine (14:0 PC)", 677.933, "", 24.0, 0, "AVANTI-TM"),
    ("DPPC", "1,2-dipalmitoyl-sn-glycero-3-phosphocholine (16:0 PC)", 734.039, "", 41.0, 0, "AVANTI-TM"),
    ("DSPC", "1,2-distearoyl-sn-glycero-3-phosphocholine (18:0 PC)", 790.145, "", 55.0, 0, "AVANTI-TM"),
    ("DOPC", "1,2-dioleoyl-sn-glycero-3-phosphocholine (18:1 PC)", 786.113, "", -17.0, 0, "AVANTI-TM"),
    ("POPC", "1-palmitoyl-2-oleoyl-sn-glycero-3-phosphocholine (16:0-18:1 PC)", 760.076, "", -2.0, 0, "AVANTI-TM"),
    ("SOPC", "1-stearoyl-2-oleoyl-sn-glycero-3-phosphocholine (18:0-18:1 PC)", 788.129, "", 6.0, 0, "AVANTI-TM"),
    ("HSPC", "Hydrogenated soy phosphatidylcholine (mixture, mostly 18:0)", 783.774, "average", 53.0, 0, "AVANTI"),
    ("Egg PC", "Egg phosphatidylcholine (natural mixture)", 770.123, "average", None, 0, ""),
    ("Soy PC", "Soy phosphatidylcholine (natural mixture)", 775.037, "average", None, 0, ""),
    ("DMPG", "1,2-dimyristoyl-sn-glycero-3-phospho-(1'-rac-glycerol) (14:0 PG)", 688.845, "sodium salt", 23.0, -1, "AVANTI-TM"),
    ("DPPG", "1,2-dipalmitoyl-sn-glycero-3-phospho-(1'-rac-glycerol) (16:0 PG)", 744.952, "sodium salt", 41.0, -1, "AVANTI-TM"),
    ("DSPG", "1,2-distearoyl-sn-glycero-3-phospho-(1'-rac-glycerol) (18:0 PG)", 801.058, "sodium salt", 55.0, -1, "AVANTI-TM"),
    ("DOPG", "1,2-dioleoyl-sn-glycero-3-phospho-(1'-rac-glycerol) (18:1 PG)", 797.026, "sodium salt", -18.0, -1, "AVANTI-TM"),
    ("POPG", "1-palmitoyl-2-oleoyl-sn-glycero-3-phospho-(1'-rac-glycerol) (16:0-18:1 PG)", 770.989, "sodium salt", -2.0, -1, "AVANTI-TM"),
    ("DPPS", "1,2-dipalmitoyl-sn-glycero-3-phospho-L-serine (16:0 PS)", 757.95, "sodium salt", 54.0, -1, "AVANTI-TM"),
    ("DOPS", "1,2-dioleoyl-sn-glycero-3-phospho-L-serine (18:1 PS)", 810.025, "sodium salt", -11.0, -1, "AVANTI-TM"),
    ("POPS", "1-palmitoyl-2-oleoyl-sn-glycero-3-phospho-L-serine (16:0-18:1 PS)", 783.988, "sodium salt", 14.0, -1, "AVANTI-TM"),
    ("DMPE", "1,2-dimyristoyl-sn-glycero-3-phosphoethanolamine (14:0 PE)", 635.853, "", 50.0, 0, "AVANTI-TM"),
    ("DPPE", "1,2-dipalmitoyl-sn-glycero-3-phosphoethanolamine (16:0 PE)", 691.959, "", 63.0, 0, "AVANTI-TM"),
    ("DSPE", "1,2-distearoyl-sn-glycero-3-phosphoethanolamine (18:0 PE)", 748.065, "", 74.0, 0, "AVANTI-TM"),
    ("DOPE", "1,2-dioleoyl-sn-glycero-3-phosphoethanolamine (18:1 PE)", 744.034, "", -16.0, 0, "AVANTI-TM"),
    ("POPE", "1-palmitoyl-2-oleoyl-sn-glycero-3-phosphoethanolamine (16:0-18:1 PE)", 717.996, "", 25.0, 0, "AVANTI-TM"),
    ("DPPA", "1,2-dipalmitoyl-sn-glycero-3-phosphate (16:0 PA)", 670.873, "sodium salt", 65.0, -1, "AVANTI-TM"),
    ("DOTAP", "1,2-dioleoyl-3-trimethylammonium-propane (18:1 TAP)", 698.542, "chloride salt", None, 1, ""),
    ("DPTAP", "1,2-dipalmitoyl-3-trimethylammonium-propane (16:0 TAP)", 646.467, "chloride salt", 52.8, 1, "AVANTI"),
    ("DOTMA", "1,2-di-O-octadecenyl-3-trimethylammonium propane", 670.575, "chloride salt", None, 1, ""),
    ("DC-Chol", "3β-[N-(N',N'-dimethylaminoethane)-carbamoyl]cholesterol", 537.26, "hydrochloride", None, 1, ""),
    ("Cholesterol", "Cholesterol", 386.654, "", None, 0, ""),
    ("Egg SM", "Egg sphingomyelin (natural mixture, mostly 16:0)", 710.965, "average", 38.5, 0, "F23"),
    ("DSPE-PEG2000", "1,2-distearoyl-sn-glycero-3-phosphoethanolamine-N-[methoxy(polyethylene glycol)-2000]", 2805.5, "ammonium salt, average", None, -1, ""),
    ("DPPE-PEG2000", "1,2-dipalmitoyl-sn-glycero-3-phosphoethanolamine-N-[methoxy(polyethylene glycol)-2000]", 2749.42, "ammonium salt, average", None, -1, ""),
    ("DMPE-PEG2000", "1,2-dimyristoyl-sn-glycero-3-phosphoethanolamine-N-[methoxy(polyethylene glycol)-2000]", 2693.32, "ammonium salt, average", None, -1, ""),
    ("Cardiolipin 18:1", "1',3'-bis[1,2-dioleoyl-sn-glycero-3-phospho]-glycerol", 1501.96, "disodium salt", None, -2, ""),
]

# lipid, temperature (degC), phase, area per lipid (A^2), D_B (A), D_HH (A), 2D_C (A),
# method, source, basis
_SDP = "SANS + SAXS, joint refinement"
_STRUCTURES = [
    ("DLPC", 20, "fluid", 59.6, 33.0, None, 21.9, _SDP, "K11", "manuscript"),
    ("DLPC", 30, "fluid", 60.8, 32.6, None, 21.7, _SDP, "K11", "manuscript"),
    ("DLPC", 50, "fluid", 64.8, 31.0, None, 20.8, _SDP, "K11", "manuscript"),
    ("DLPC", 60, "fluid", 65.9, 30.7, None, 20.6, _SDP, "K11", "manuscript"),
    ("DMPC", 30, "fluid", 59.9, 36.7, None, 25.7, _SDP, "K11", "manuscript"),
    ("DMPC", 50, "fluid", 63.3, 35.2, None, 24.8, _SDP, "K11", "manuscript"),
    ("DMPC", 60, "fluid", 65.7, 34.2, None, 24.1, _SDP, "K11", "manuscript"),
    ("DMPC", 10, "gel", 47.2, 44.2, 40.1, 30.3, "X-ray, oriented multilayers", "TN02", "primary"),
    ("DPPC", 50, "fluid", 63.1, 39.0, None, 28.5, _SDP, "K11", "manuscript"),
    ("DPPC", 60, "fluid", 65.0, 38.1, None, 27.9, _SDP, "K11", "manuscript"),
    ("DPPC", 20, "gel", 47.9, 47.8, 44.2, 34.4, "X-ray, wide and low angle", "NTN00", "primary"),
    ("DSPC", 60, "fluid", 63.8, 42.2, None, 31.9, _SDP, "K11", "manuscript"),
    ("DOPC", 30, "fluid", 67.4, 38.7, 36.7, 28.8, "Neutron + X-ray, joint refinement", "K08", "primary"),
    ("POPC", 20, "fluid", 62.7, 39.8, None, 29.2, _SDP, "K11", "manuscript"),
    ("POPC", 30, "fluid", 64.3, 39.1, None, 28.8, _SDP, "K11", "manuscript"),
    ("POPC", 50, "fluid", 67.3, 37.9, None, 28.1, _SDP, "K11", "manuscript"),
    ("POPC", 60, "fluid", 68.1, 37.7, None, 28.0, _SDP, "K11", "manuscript"),
    ("SOPC", 20, "fluid", 63.8, 40.8, None, 30.4, _SDP, "K11", "manuscript"),
    ("SOPC", 30, "fluid", 65.5, 40.0, None, 29.9, _SDP, "K11", "manuscript"),
    ("SOPC", 50, "fluid", 68.1, 39.0, None, 29.3, _SDP, "K11", "manuscript"),
    ("SOPC", 60, "fluid", 69.4, 38.5, None, 29.0, _SDP, "K11", "manuscript"),
    ("Egg PC", 30, "fluid", 69.4, 36.3, 36.9, 27.1, "X-ray electron density profile", "NTN00", "primary"),
    ("DMPG", 30, "fluid", 65.1, 32.5, None, 23.6, _SDP, "P12", "primary"),
    ("DMPG", 50, "fluid", 68.4, 31.4, None, 22.9, _SDP, "P12", "primary"),
    ("DMPG", 60, "fluid", 69.9, 30.9, None, 22.6, _SDP, "P12", "primary"),
    ("DPPG", 50, "fluid", 67.0, 35.5, None, 26.8, _SDP, "P12", "primary"),
    ("DPPG", 60, "fluid", 69.4, 34.5, None, 26.1, _SDP, "P12", "primary"),
    ("DSPG", 60, "fluid", 68.3, 38.2, None, 29.7, _SDP, "P12", "primary"),
    ("POPG", 20, "fluid", 64.4, 37.3, None, 28.3, _SDP, "P12", "primary"),
    ("POPG", 30, "fluid", 66.1, 36.6, None, 27.8, _SDP, "P12", "primary"),
    ("POPG", 50, "fluid", 69.5, 35.5, None, 27.1, _SDP, "P12", "primary"),
    ("POPG", 60, "fluid", 71.3, 34.9, None, 26.7, _SDP, "P12", "primary"),
    ("DOPG", 20, "fluid", 69.4, 36.3, None, 27.9, _SDP, "P12", "primary"),
    ("DOPG", 30, "fluid", 70.8, 35.7, None, 27.5, _SDP, "P12", "primary"),
    ("DOPG", 50, "fluid", 72.9, 35.1, None, 27.2, _SDP, "P12", "primary"),
    ("DOPG", 60, "fluid", 73.6, 35.0, None, 27.1, _SDP, "P12", "primary"),
    ("POPS", 25, "fluid", 62.7, None, None, None, "SANS + SAXS with MD", "P14", "abstract"),
    ("Egg SM", 45, "fluid", 64.0, 37.1, None, None, "X-ray, scattering density profile", "A18", "primary"),
]

# Extra structures for lipids that are not in the lipid table (no MW / Tm entry).
_EXTRA_STRUCTURES = [
    ("DLPG", 20, "fluid", 63.4, 29.9, None, 20.7, _SDP, "P12", "primary"),
    ("DLPG", 30, "fluid", 65.6, 29.1, None, 20.2, _SDP, "P12", "primary"),
    ("DLPG", 50, "fluid", 69.2, 27.8, None, 19.4, _SDP, "P12", "primary"),
    ("DLPG", 60, "fluid", 71.6, 27.2, None, 19.0, _SDP, "P12", "primary"),
    ("SOPG", 20, "fluid", 65.2, 38.8, None, 29.9, _SDP, "P12", "primary"),
    ("SOPG", 30, "fluid", 66.7, 38.2, None, 29.5, _SDP, "P12", "primary"),
    ("SOPG", 50, "fluid", 69.4, 37.1, None, 28.7, _SDP, "P12", "primary"),
    ("SOPG", 60, "fluid", 70.9, 36.6, None, 28.4, _SDP, "P12", "primary"),
    ("DPhyPC", 20, "fluid", 78.0, 36.3, None, 27.8, _SDP, "K11", "manuscript"),
    ("DPhyPC", 30, "fluid", 80.6, 35.4, None, 27.2, _SDP, "K11", "manuscript"),
    ("DPhyPC", 50, "fluid", 83.6, 34.7, None, 26.7, _SDP, "K11", "manuscript"),
    ("DPhyPC", 60, "fluid", 84.8, 35.2, None, 26.6, _SDP, "K11", "manuscript"),
    ("Palmitoyl SM", 45, "fluid", 60.0, 38.4, 38.9, 29.3, "SAXS + SANS, joint refinement", "D20", "primary"),
    ("Palmitoyl SM", 55, "fluid", 61.9, 37.5, 37.8, 28.7, "SAXS + SANS, joint refinement", "D20", "primary"),
    ("Palmitoyl SM", 3, "gel", 44.5, 49.4, None, None, "X-ray, wide angle", "A18", "primary"),
    ("Stearoyl SM", 55, "fluid", 62.5, 39.3, 40.0, 30.5, "SAXS + SANS, joint refinement", "D20", "primary"),
    ("Stearoyl SM", 65, "fluid", 64.9, 38.1, 39.4, 29.7, "SAXS + SANS, joint refinement", "D20", "primary"),
]

#: Area a cholesterol molecule takes up in a fluid PC bilayer.  Pan et al. (2009) fit
#: "bare" cholesterol areas of 28.9-39.3 A^2 depending on the lipid and recommend ~33 A^2.
CHOLESTEROL_AREA_A2 = 33.0
CHOLESTEROL_SOURCE = "P09"

# name, MW (g/mol), hydrodynamic radius (nm) or None, how the radius was obtained, source, basis
_SOLUTES = [
    ("Glucose", 180.16, 0.36, "Stokes-Einstein, from diffusion (0.42 nm by viscometry)", "SS61", "primary"),
    ("Sucrose", 342.30, 0.46, "Stokes-Einstein, from diffusion (0.52 nm by viscometry)", "SS61", "primary"),
    ("5(6)-Carboxyfluorescein", 376.3, 0.6, "method not stated in the quoting paper", "S26", "secondary"),
    ("Calcein", 622.5, 0.74, "method not stated in the quoting paper", "M26", "secondary"),
    ("Tenofovir", 287.21, None, "", "PUBCHEM", "database"),
    ("Cytarabine", 243.22, None, "", "PUBCHEM", "database"),
    ("Gemcitabine", 263.20, None, "", "PUBCHEM", "database"),
    ("Methotrexate", 454.4, None, "", "PUBCHEM", "database"),
    ("Doxorubicin", 543.5, None, "", "PUBCHEM", "database"),
    ("Vancomycin", 1449.2, None, "", "PUBCHEM", "database"),
    ("Dextran 9.5 kDa", 9500.0, 1.86, "intrinsic viscosity", "A04", "primary"),
    ("Dextran 19.5 kDa", 19500.0, 3.24, "intrinsic viscosity", "A04", "primary"),
    ("Dextran 39.1 kDa", 39100.0, 4.78, "intrinsic viscosity", "A04", "primary"),
    ("Dextran 73 kDa", 73000.0, 6.49, "intrinsic viscosity", "A04", "primary"),
    ("Dextran 110 kDa", 110000.0, 7.82, "intrinsic viscosity", "A04", "primary"),
    ("Dextran 250 kDa", 250000.0, 11.46, "intrinsic viscosity", "A04", "primary"),
    ("Dextran 500 kDa", 500000.0, 15.90, "intrinsic viscosity", "A04", "primary"),
    ("Cytochrome c", 12400.0, 1.85, "Stokes-Einstein from D = 11.1-12.1e-7 cm²/s at 20 °C (1.77-1.93 nm)", "AH06", "derived"),
    ("Ribonuclease A", 14044.0, 1.64, "Stokes radius (gel filtration compilation)", "E09", "secondary"),
    ("Lysozyme", 14300.0, 1.97, "Stokes-Einstein from D = 10.6-11.2e-7 cm²/s at 20 °C (1.91-2.02 nm)", "AH06", "derived"),
    ("Myoglobin", 17200.0, 2.05, "Stokes-Einstein from D = 10.4-10.5e-7 cm²/s at 20 °C", "AH06", "derived"),
    ("Chymotrypsinogen A", 25665.0, 2.09, "Stokes radius (gel filtration compilation)", "E09", "secondary"),
    ("Superoxide dismutase (Cu/Zn, dimer)", 32500.0, 2.59, "Stokes-Einstein from D = 8.27e-7 cm²/s at 20 °C", "AH06", "derived"),
    ("Ovalbumin", 42910.0, 3.05, "Stokes radius (gel filtration compilation)", "E09", "secondary"),
    ("Hemoglobin A", 65000.0, 3.18, "from intrinsic viscosity", "A04", "secondary"),
    ("Human serum albumin", 66000.0, 3.51, "from intrinsic viscosity", "A04", "secondary"),
    ("Bovine serum albumin", 69322.0, 3.55, "Stokes radius (gel filtration compilation)", "E09", "secondary"),
    ("Immunoglobulin G", 150000.0, 5.29, "from intrinsic viscosity", "A04", "secondary"),
    ("Aldolase", 157368.0, 4.81, "Stokes radius (gel filtration compilation)", "E09", "secondary"),
    ("Catalase", 239656.0, 5.2, "Stokes radius (gel filtration compilation)", "E09", "secondary"),
    ("Apoferritin", 489324.0, 6.1, "Stokes radius (gel filtration compilation)", "E09", "secondary"),
    ("Thyroglobulin", 606444.0, 8.5, "Stokes radius (gel filtration compilation)", "E09", "secondary"),
]

# PEG molecular weight, extension of the PEG layer from the bilayer surface (nm), qualifier
_PEG_LAYERS = [
    (750, 3.5, "less than", "KW95", "abstract"),
    (2000, 6.5, "about", "KW95", "abstract"),
    (5000, 11.5, "about", "KW95", "abstract"),
]
PEG_NOTE = ("Extension of the PEG layer at the highest PEG-lipid content studied (X-ray diffraction "
            "of osmotically stressed multilayers); layers are thinner at the few mol% used in "
            "most liposome formulations.")


def _cite(key: str) -> str:
    return SOURCES[key]["citation"] if key else ""


def sources() -> pd.DataFrame:
    rows = [{"key": k, "citation": v["citation"], "doi": v["doi"], "url": v["url"]}
            for k, v in SOURCES.items()]
    return pd.DataFrame(rows)


def lipids() -> pd.DataFrame:
    """Molecular weight, main transition temperature and charge of common lipids."""
    df = pd.DataFrame(_LIPIDS, columns=["lipid", "name", "mw", "form", "tm_celsius", "charge",
                                        "tm_source"])
    df["mw_source"] = "AVANTI"
    return df


def structures(include_extra: bool = True) -> pd.DataFrame:
    """Measured area per lipid and bilayer thickness (nm) at given temperatures."""
    rows = _STRUCTURES + (_EXTRA_STRUCTURES if include_extra else [])
    df = pd.DataFrame(rows, columns=["lipid", "temperature", "phase", "area_A2", "d_b_A",
                                     "d_hh_A", "d_2c_A", "method", "source", "basis"])
    df.insert(4, "area_nm2", df["area_A2"] / 100.0)
    df.insert(6, "thickness_nm", df["d_b_A"] / 10.0)
    return df


def solutes() -> pd.DataFrame:
    return pd.DataFrame(_SOLUTES, columns=["solute", "mw", "radius_nm", "radius_method",
                                           "source", "basis"])


def peg_layers() -> pd.DataFrame:
    return pd.DataFrame(_PEG_LAYERS, columns=["peg_mw", "layer_nm", "qualifier", "source", "basis"])


def structure_at(lipid: str, temperature: float) -> dict | None:
    """Area (nm^2) and thickness (nm) of a lipid bilayer at a temperature.

    Uses measurements of the phase the lipid is in at that temperature (gel
    below its main transition, fluid above), interpolating linearly between
    measured temperatures of one source and never extrapolating: outside the
    measured range the nearest measurement is returned and ``note`` says so.
    Returns ``None`` when the library has no structure for the lipid.
    """
    table = structures()
    rows = table[table["lipid"] == lipid]
    if rows.empty:
        return None
    info = {name: (tm, src) for name, _, _, _, tm, _, src in _LIPIDS}
    tm = info.get(lipid, (None, ""))[0]
    notes = []
    phase = None
    if tm is not None:
        phase = "fluid" if temperature > tm else "gel"
        in_phase = rows[rows["phase"] == phase]
        if in_phase.empty:
            other = "fluid" if phase == "gel" else "gel"
            notes.append(f"{lipid} is in the {phase} phase at {temperature:g} °C (Tm {tm:g} °C) but "
                         f"only {other}-phase measurements are available; they are shown instead")
            in_phase = rows
        rows = in_phase
    best_source = rows["source"].value_counts().idxmax()
    rows = rows[rows["source"] == best_source].sort_values("temperature")
    temps = rows["temperature"].to_numpy(dtype=float)
    lo, hi = temps.min(), temps.max()
    t = float(np.clip(temperature, lo, hi))
    if t != temperature:
        notes.append(f"measured at {t:g} °C, not {temperature:g} °C")
    area = float(np.interp(t, temps, rows["area_nm2"].to_numpy(dtype=float)))
    thick_rows = rows.dropna(subset=["thickness_nm"])
    thickness = (float(np.interp(t, thick_rows["temperature"].to_numpy(dtype=float),
                                 thick_rows["thickness_nm"].to_numpy(dtype=float)))
                 if not thick_rows.empty else None)
    if lo < t < hi and t not in temps:
        notes.append(f"interpolated between measurements at {lo:g}-{hi:g} °C")
    return {"lipid": lipid, "area_nm2": area, "thickness_nm": thickness,
            "phase": rows["phase"].iloc[0], "expected_phase": phase, "source": best_source,
            "citation": _cite(best_source), "note": "; ".join(notes)}


def mixture(components, temperature: float = 25.0) -> dict:
    """Mean properties of a lipid mixture from the library values.

    ``components`` is an iterable of ``(lipid, molar_ratio)``.  Returns the
    mole-fraction-weighted mean molecular weight, mean area per molecule (ideal
    mixing; cholesterol counted at its measured area in a bilayer) and mean
    bilayer thickness of the lipids with a known structure, the net charge per
    molecule, and notes describing every gap or approximation.
    """
    known = {row[0]: row for row in _LIPIDS}
    pairs = [(str(n), float(r)) for n, r in components if n and r and float(r) > 0]
    if not pairs:
        raise ValueError("Enter at least one lipid with a molar ratio above zero")
    unknown = [n for n, _ in pairs if n not in known]
    if unknown:
        raise ValueError(f"Not in the lipid library: {', '.join(unknown)}")
    total = sum(r for _, r in pairs)
    notes, rows = [], []
    mw = charge = 0.0
    area_sum = area_frac = thick_sum = thick_frac = 0.0
    for name, ratio in pairs:
        x = ratio / total
        _, _, m, _, tm, q, _ = known[name]
        mw += x * m
        charge += x * q
        row = {"lipid": name, "mole_fraction": x, "mw": m, "tm_celsius": tm,
               "area_nm2": None, "thickness_nm": None, "phase": "", "source": "", "note": ""}
        if name == "Cholesterol":
            row.update(area_nm2=CHOLESTEROL_AREA_A2 / 100.0, source=CHOLESTEROL_SOURCE,
                       note="area in a fluid PC bilayer; not counted in the thickness")
            area_sum += x * row["area_nm2"]
            area_frac += x
        else:
            s = structure_at(name, temperature)
            if s is None:
                row["note"] = "no measured bilayer structure in the library"
                notes.append(f"{name}: no measured area or thickness in the library; it is left "
                             "out of the mean area and thickness")
            else:
                row.update(area_nm2=s["area_nm2"], thickness_nm=s["thickness_nm"],
                           phase=s["phase"], source=s["source"], note=s["note"])
                area_sum += x * s["area_nm2"]
                area_frac += x
                if s["thickness_nm"] is not None:
                    thick_sum += x * s["thickness_nm"]
                    thick_frac += x
                else:
                    notes.append(f"{name}: no measured thickness; left out of the mean thickness")
                if s["note"]:
                    notes.append(f"{name}: {s['note']}")
        rows.append(row)
    if any(n == "Cholesterol" for n, _ in pairs):
        notes.append(
            "Cholesterol also condenses and thickens the surrounding lipid (the hydrocarbon "
            "region of DOPC and SOPC is 3-4 Å thicker at 30 mol% cholesterol, Pan et al. 2009); "
            "this is not included, so the true mean area is somewhat smaller and the bilayer "
            "somewhat thicker than shown.")
    return {
        "mean_mw": mw,
        "mean_area_nm2": area_sum / area_frac if area_frac > 0 else None,
        "mean_thickness_nm": thick_sum / thick_frac if thick_frac > 0 else None,
        "net_charge": charge,
        "components": pd.DataFrame(rows),
        "notes": notes,
    }
