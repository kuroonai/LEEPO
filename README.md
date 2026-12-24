# LEEPO — Liposome Encapsulation Efficiency Predictor & Optimizer

LEEPO predicts how much of a hydrophilic drug ends up inside liposomes after passive loading,
before you run the experiment. You enter what you already know about a formulation — vesicle
size and spread, lipid concentration, lipid molecular area and bilayer thickness — and it
returns the encapsulation efficiency (EE%), the trapped volume, the number of vesicles and
more. It comes with a graphical interface, a command line and a Python library.

The model is the one published by Xu, Khan & Burgess
([Int. J. Pharm. 423 (2012) 410–418](https://doi.org/10.1016/j.ijpharm.2011.12.019)).
With default settings LEEPO reproduces the paper's worked example, all of its Tables 3 and 4,
and the factorial/ANOVA spreadsheet published with it. On top of that it adds ellipsoidal
vesicles and a set of options the original tools do not have.

## Install and start

```bash
pip install leepo
leepo gui
```

`leepo gui` opens the interface in your browser. It runs entirely on your own computer.

LEEPO needs Python 3.10 or newer and works on Windows, macOS and Linux. The package is on
[PyPI](https://pypi.org/project/leepo/); each version is also listed, with the same files, under
[Releases](https://github.com/kuroonai/LEEPO/releases).

To work on the code instead, install it from a clone:

```bash
git clone https://github.com/kuroonai/LEEPO.git
cd LEEPO
pip install -e .[dev]
pytest
```

## What the interface offers

| Tab | What you can do |
| --- | --- |
| **Prediction** | EE%, a bar showing where the sample volume is (trapped, membrane, outside), trapped volume, vesicle count, entrapment (µL/µmol), lipids per vesicle and vesicle volume fraction; the EE ceiling set by vesicle packing; a chart of which vesicle sizes hold the trapped volume; comparison with the plain published model and with a monodisperse estimate; comparison with a measured EE; drug payload per sample and per vesicle, including the share of vesicles that hold no drug molecule at all. |
| **Compare scenarios** | Save any number of formulations side by side, see their results and exactly which inputs differ, and load any of them back. |
| **Sensitivity** | Which inputs matter most for this formulation (±x % tornado chart and elasticities), a sweep of any one input, and a contour map of any two. |
| **Factorial screening** | The paper's spreadsheet, extended: a simulated full-factorial design over any of nine inputs, EE filter, main-effects plot, multiple linear regression with coefficients, standard errors, t, p-values and an ANOVA table. |
| **Solve & calibrate** | Find the value of one input that gives a target EE — for design ("what size do I need for 50 %?") or calibration ("what molecular area explains my measurement?"). |
| **Uncertainty** | Give each input a standard deviation and get the resulting spread of the EE (median, 95 % interval) by Monte Carlo sampling. |
| **Batch & validation** | Predict a whole CSV table of formulations; if it contains measured EE values you get a parity plot, R², RMSE and bias, and you can fit one shared input (for example the molecular area) to all the measurements at once. The paper's two data sets are built in. |
| **Reference data** | A cited library of measured values: 34 lipids (molecular weight, transition temperature, charge), 55 bilayer structures (area per lipid and thickness by temperature and phase), 32 solutes (molecular weight and, where measured, hydrodynamic radius) and PEG layer thicknesses, plus the tables of Xu et al. A composition builder turns a lipid recipe and a temperature into the mean molecular weight, area and thickness and sends them to the inputs. |

Every table and result can be downloaded as CSV, and a formulation can be saved to and loaded
from a JSON file.

## Model options

All options default to the published model; change only what applies to your sample.

- **Vesicle shape** — sphere, prolate ("rugby ball") or oblate ("disc") ellipsoid, with a fixed
  aspect ratio or a spread of aspect ratios, and any mixture of ellipsoidal and spherical
  vesicles. You choose what the measured size means for an ellipsoid: hydrodynamic diameter
  (DLS/NTA), equal-volume or equal-area sphere, or the longest or shortest dimension.
- **Size distribution** — log-normal in the paper's convention, an exact log-normal, normal,
  bimodal (two populations), monodisperse, or your own measured histogram. The width can be entered as SD, PDI or CV.
- **Size weighting** — the model counts vesicles, so it needs a number-weighted distribution.
  If your sizes are intensity- or volume-weighted (typical DLS output), LEEPO converts them.
- **Multilamellar vesicles** — number of bilayers and the water gap between them.
- **Outer hydration / PEG layer** — a layer that is part of the measured size but not of the
  bilayer.
- **Large solutes** — a solute radius excludes proteins and nucleic acids from the volume next
  to the membrane.
- **EE basis** — trapped volume over the whole sample volume (as in the paper) or over the
  aqueous volume only.
- **Bilayer defects** — an empirical option: a fraction of the vesicles has a thinner bilayer.
- **Dilution after formation** — vesicles that closed in a concentrated dispersion and were
  then diluted with drug-free buffer keep what they trapped.
- **Numerical grid** — automatic, or set the size range and number of points yourself (the
  original spreadsheet used 1–1000 nm in 1 nm steps).

LEEPO also checks the result against physical limits: if the predicted vesicles would occupy
more of the sample than spheres can pack into (about 64 %), it says so.

## Reference library

`leepo.library` holds the measured values behind the *Reference data* tab. Every row names its
source (journal article with DOI, supplier data sheet, or PubChem), and `library.sources()`
lists them all. Nothing is estimated: where no measured value was found the cell is empty, and
bilayer structures are interpolated only between measurements from the same study, never
extrapolated.

One thing to know before using it: areas per lipid measured by scattering on fluid bilayers
(about 0.60–0.72 nm²) are much larger than the Langmuir-trough areas (0.38–0.40 nm²) with which
Xu et al. validated the model, and the predicted EE is proportional to the area. If you have a
measured EE for a similar formulation, calibrate the area against it.

## Command line

```bash
leepo predict --mean-size 155.8 --size-sd 19.4 --lipid-conc 120 --lipid-area 0.3756 \
              --bilayer-thickness 5.1 --volume 3
leepo predict --shape oblate --aspect-ratio 2 --json
leepo solve --target 50 --vary mean_size
leepo validate          # compare with the data published in the paper
leepo predict --help    # all options
```

## Python

```python
from leepo import Formulation, predict
from leepo import analysis

f = Formulation(mean_size=155.8, size_sd=19.4, lipid_conc=120, volume=3,
                lipid_area=0.3756, bilayer_thickness=5.1)
r = predict(f)
print(r.ee, r.internal_volume, r.total_vesicles)     # 32.13 %, 0.964 mL, 5.52e14

ellipsoid = predict(f.with_(shape="prolate", aspect_ratio=2.0))
needed = analysis.solve_for(f, "lipid_conc", target_ee=50)

from leepo import library
mix = library.mixture([("POPC", 70), ("Cholesterol", 30)], temperature=25)
print(mix["mean_mw"], mix["mean_area_nm2"], mix["mean_thickness_nm"])   # 648.0, 0.5435, 3.945
```

## How the model works

A hydrophilic drug that does not interact with the membrane is equally concentrated inside and
outside the vesicles, so its EE is the fraction of the sample volume enclosed by vesicles. The
amount of lipid sets how many vesicles of the measured sizes can be formed:

- lipids in a vesicle of radius *r*: *k* = (*A*<sub>outer</sub> + *A*<sub>inner</sub>) / *a* = 4π[*r*² + (*r* − *d*)²] / *a*
- number of vesicles: *m* = *c*·*V*·*N*<sub>A</sub> / ⟨*k*⟩
- trapped volume: *V*<sub>in</sub> = *m*·⟨(4/3)π(*r* − *d*)³⟩
- EE% = 100·*V*<sub>in</sub> / *V*

*a* is the area per lipid, *d* the bilayer thickness, *c* the lipid concentration, *V* the
sample volume, and ⟨·⟩ the average over the number-weighted size distribution.

For ellipsoids the surface area and hydrodynamic radius are exact, and the inner membrane
surface is the true surface at distance *d* inside the outer one (Steiner formulas), not a
rescaled ellipsoid. For the same lipid, an ellipsoid encloses less volume than a sphere. Whether the predicted EE
goes down or up depends on what the measured size means: it is lower when the size is the
hydrodynamic, equal-volume, equal-area or longest dimension, and higher when it is the
shortest dimension, because the vesicle is then larger than a sphere of that size.

**Assumptions:** closed vesicles with a membrane of constant thickness; a water-soluble drug at
equal concentration inside and outside; no drug–lipid binding or partitioning; all lipid is in
vesicles of the measured size distribution. A measured EE well above the prediction points to
drug–lipid association; one well below it points to multilamellar or non-spherical vesicles,
lipid loss, or sizes that were not number-weighted.

## Validation

`leepo validate` and the *Batch & validation* tab compare the model with the published data.
The automated tests (`pip install .[dev]`, then `pytest`) check, among other things, that LEEPO
reproduces:

- the paper's worked example (32.13 %, 0.964 mL, 5.52 × 10¹⁴ vesicles),
- all 11 tenofovir formulations of Table 3 and 11 literature formulations of Table 4,
- the spreadsheet's calculation (60.04 %) and its 256-run factorial regression and ANOVA.

The two iodine formulations of Table 4 are not included because their lipid content is given in
mg/g rather than as a molar concentration.

## Changes from LEEPO 1

- One installable package with a GUI, replacing the two command-line scripts.
- The lipid, buffer, preparation-method and drug "databases" of the earlier scripts were
  removed: their correction factors had no published source. The reference tab now holds only
  values printed in the paper, and the molecular area is always an explicit input.
- The defect model is kept as an option, with the defect amount defined as a fraction between
  0 and 1 and solved by root-finding instead of an open-ended iteration.
- Vesicles smaller than twice the bilayer thickness no longer contribute negative volume.
- Ellipsoids are sized by a stated definition instead of stretching one axis.

## Releases

Publishing a GitHub Release with a tag such as `v2.0.2` runs the
[release workflow](.github/workflows/release.yml): it runs the tests on Linux, Windows and
macOS, builds the package, uploads it to PyPI and attaches the same files to the GitHub
Release. The tag must match the version in `pyproject.toml`.

## Citation

If you use LEEPO, please cite the model it is built on:

> Xu X., Khan M.A., Burgess D.J. Predicting hydrophilic drug encapsulation inside unilamellar
> liposomes. *Int. J. Pharm.* 423 (2012) 410–418. [https://doi.org/10.1016/j.ijpharm.2011.12.019](https://doi.org/10.1016/j.ijpharm.2011.12.019)

## License

GPL-3.0 — see [LICENSE](LICENSE). LEEPO is a research tool; confirm predictions experimentally
before relying on them.
