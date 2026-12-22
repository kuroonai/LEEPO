"""Command-line interface: ``leepo gui | predict | solve | validate``."""

from __future__ import annotations

import argparse
import json
import subprocess
import sys
from dataclasses import fields
from pathlib import Path

from . import __version__, analysis, data
from .model import Formulation, predict

_SKIP = {"custom_sizes", "custom_freqs"}
_THEME = {"base": "light", "primaryColor": "#257de0", "backgroundColor": "#eef1f5",
          "secondaryBackgroundColor": "#ffffff", "textColor": "#17212e", "baseFontSize": "15"}
_HELP = {
    "lipid_conc": "total lipid concentration, mM",
    "volume": "sample volume, mL",
    "lipid_area": "mean area per lipid molecule, nm^2",
    "bilayer_thickness": "bilayer thickness, nm",
    "mean_size": "mean vesicle diameter, nm",
    "size_sd": "standard deviation of the diameter, nm",
    "distribution": "lognormal-xu | lognormal | normal | bimodal | monodisperse",
    "weighting": "weighting of the size measurement: number | volume | intensity | custom",
    "weighting_exponent": "diameter exponent for --weighting custom",
    "shape": "sphere | prolate | oblate",
    "aspect_ratio": "long axis / short axis (>= 1)",
    "aspect_ratio_sd": "spread (SD) of the aspect ratio",
    "nonspherical_fraction": "fraction of vesicles that are non-spherical (0-1)",
    "size_definition": "meaning of the size for spheroids: hydrodynamic | volume | area | major | minor",
    "lamellarity": "bilayers per vesicle",
    "interlamellar_water": "water gap between lamellae, nm",
    "outer_layer": "hydration/PEG layer included in the measured size, nm",
    "defect_fraction": "fraction of vesicles with a thinned bilayer (0-1)",
    "defect_thickness_ratio": "thinned bilayer thickness / normal thickness",
    "defect_weighting": "uniform | pdf",
    "solute_radius": "hydrodynamic radius of the solute, nm",
    "ee_basis": "total | aqueous",
    "mean_size2": "bimodal: mean diameter of the second population, nm",
    "size_sd2": "bimodal: SD of the second population, nm",
    "fraction2": "bimodal: share of the second population (0-1)",
    "dilution_factor": "final volume / volume in which the vesicles formed (>= 1)",
    "size_min": "lower limit of the size grid, nm (default: automatic)",
    "size_max": "upper limit of the size grid, nm (default: automatic)",
    "grid_points": "number of size grid points",
}


def _add_formulation_args(parser: argparse.ArgumentParser) -> None:
    parser.add_argument("--load", metavar="FILE", help="read the formulation from a JSON file "
                        "(as saved by the GUI); other options override it")
    group = parser.add_argument_group("formulation (defaults: worked example of Xu et al. 2012)")
    for f in fields(Formulation):
        if f.name in _SKIP:
            continue
        kind = str if isinstance(f.default, str) else int if isinstance(f.default, int) else float
        group.add_argument(f"--{f.name.replace('_', '-')}", dest=f.name, type=kind, default=None,
                           help=f"{_HELP[f.name]} [default: {f.default}]")


def _formulation(args) -> Formulation:
    base = {}
    if args.load:
        base = json.loads(Path(args.load).read_text(encoding="utf-8"))
    for f in fields(Formulation):
        value = getattr(args, f.name, None)
        if value is not None:
            base[f.name] = value
    return Formulation.from_dict(base)


def _print_result(result, as_json: bool) -> None:
    summary = result.summary()
    if as_json:
        print(json.dumps({"formulation": result.formulation.to_dict(), "result": summary,
                          "warnings": result.warnings}, indent=2))
        return
    width = max(len(k) for k in summary)
    for key, value in summary.items():
        text = f"{value:.4e}" if abs(value) >= 1e6 else f"{value:.4f}"
        print(f"{key:<{width}}  {text}")
    for w in result.warnings:
        print(f"WARNING: {w}", file=sys.stderr)


def main(argv=None) -> int:
    if hasattr(sys.stdout, "reconfigure"):
        sys.stdout.reconfigure(encoding="utf-8", errors="replace")
    parser = argparse.ArgumentParser(
        prog="leepo", description="Liposome Encapsulation Efficiency Predictor & Optimizer")
    parser.add_argument("--version", action="version", version=f"leepo {__version__}")
    sub = parser.add_subparsers(dest="command")

    sub.add_parser("gui", help="open the graphical interface in your browser (extra options "
                                "are passed to Streamlit, e.g. --server.port 8600)")

    p_predict = sub.add_parser("predict", help="predict the encapsulation efficiency")
    _add_formulation_args(p_predict)
    p_predict.add_argument("--json", action="store_true", help="print JSON")
    p_predict.add_argument("--profile", metavar="CSV", help="write the per-size table to a CSV file")

    p_solve = sub.add_parser("solve", help="find the value of one input that gives a target EE")
    _add_formulation_args(p_solve)
    p_solve.add_argument("--target", type=float, required=True, help="target EE, %%")
    p_solve.add_argument("--vary", required=True, choices=sorted(analysis.VARIABLES),
                         help="input to adjust")
    p_solve.add_argument("--bounds", type=float, nargs=2, metavar=("LOW", "HIGH"),
                         help="search range (default depends on the input)")

    sub.add_parser("validate", help="compare the model with the data published by Xu et al. 2012")

    args, extra = parser.parse_known_args(argv)
    if args.command is None:
        parser.print_help()
        return 0
    if args.command == "gui":
        app = Path(__file__).with_name("app.py")
        options = list(extra)
        if not any(o.startswith("--server.address") for o in options):
            options += ["--server.address", "localhost"]  # this computer only
        if not any(o.startswith("--browser.gatherUsageStats") for o in options):
            options += ["--browser.gatherUsageStats", "false"]
        if not any(o.startswith("--client.toolbarMode") for o in options):
            options += ["--client.toolbarMode", "minimal"]  # no developer menu
        for name, value in _THEME.items():  # the look the interface was designed for
            if not any(o.startswith(f"--theme.{name}") for o in options):
                options += [f"--theme.{name}", value]
        return subprocess.call([sys.executable, "-m", "streamlit", "run", str(app), *options])
    if extra:
        parser.error(f"unrecognized arguments: {' '.join(extra)}")

    try:
        if args.command == "predict":
            result = predict(_formulation(args))
            _print_result(result, args.json)
            if args.profile:
                result.profile().to_csv(args.profile, index=False)
        elif args.command == "solve":
            sol = analysis.solve_for(_formulation(args), args.vary, args.target, args.bounds)
            print(f"{analysis.label(args.vary)} = {sol.value:.6g}  ->  EE = {sol.ee:.4f} %")
        elif args.command == "validate":
            for name, loader in data.DATASETS.items():
                out = analysis.batch_predict(loader(), Formulation())
                stats = analysis.agreement(out["predicted_ee"], out["experimental_ee"])
                print(f"\n{name}")
                print(out[["mean_size", "lipid_conc", "paper_prediction", "predicted_ee",
                           "experimental_ee"]].round(2).to_string(index=False))
                print(f"vs experiment: R2 = {stats['r_squared']:.3f}, RMSE = {stats['rmse']:.2f} "
                      f"points, n = {stats['n']}")
    except (ValueError, OSError) as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
