"""Check which standard deviations are compatible with rounded BRAS room parameters."""
import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path
from statistics import fmean
import xml.etree.ElementTree as ET

from benchmarks.treble import DATA as TREBLE_DATA

COUNT = 10
TOLERANCE = 2e-6
DATA = TREBLE_DATA / "plot_deviations.csv"


def scales(path):
    """Read parameter units per SVG point from the extreme labelled ticks of each panel."""
    parser = ET.XMLParser(target=ET.TreeBuilder(insert_comments=True))
    for axis in ET.parse(path, parser=parser).iter():
        if not axis.get("id", "").startswith("axes_"):
            continue
        ticks = []
        for tick in axis.iter():
            if tick.get("id", "").startswith("ytick_"):
                value = next(x.text for x in tick.iter() if x.tag is ET.Comment)
                line = next(x.get("d") for x in tick.iter() if x.get("d"))
                ticks.append((float(line.split()[2]), float(value.replace("−", "-"))))
        y0, a = min(ticks)
        y1, b = max(ticks)
        yield abs((b-a)/(y1-y0))


def extract(paths):
    """Extract both predictions and measurements without assuming a deviation convention."""
    from benchmarks.bras.rooms.room_curves import FREQ, read_chart
    if len(paths) != 2:
        raise ValueError("Both rooms are required")
    for room, path in zip(("CR2", "CR4"), paths):
        curves = read_chart(path, spread=True, include_d80=room == "CR2")
        units = list(scales(path))
        if len(units) != len(curves):
            raise ValueError("Inconsistent plot axes")
        for (metric, panel), scale in zip(curves.items(), units):
            for source in ("bras", "treble"):
                for hz, mean, sd in zip(FREQ, panel[source], panel[source+"_sd"]):
                    yield room, metric, source, hz, mean, sd, scale


def decimal_step(means):
    """Infer the coarsest common decimal step per position using only the plotted means."""
    if not means:
        raise ValueError("Missing means")
    for exponent in range(3, -7, -1):
        step = 10.**exponent
        if all(abs(round(m*COUNT/step)*step/COUNT-m) <= scale*TOLERANCE for m, scale in means):
            return step
    raise ValueError("Unresolved mean precision")


def distance(mean, sd, step, ddof):
    """Distance to the nearest deviation with an integer sum of squares of the right parity."""
    if (ddof not in (0, 1) or step <= 0 or sd < 0
            or not all(map(math.isfinite, (mean, sd, step)))):
        raise ValueError("Invalid moments or step")
    total = round(COUNT*mean/step)
    base, extra = divmod(total, COUNT)
    # The most even split of the integer sum minimises the sum of squares.
    least = (COUNT-extra)*base**2 + extra*(base+1)**2
    goal = (COUNT-ddof)*(sd/step)**2 + total**2/COUNT
    below = max(least, least+2*math.floor((goal-least)/2))
    # Work in deviation units, where the candidate values need not be equally spaced.
    return min(abs(step*math.sqrt((COUNT*q-total**2)/(COUNT*(COUNT-ddof)))-sd)
               for q in (below, below+2))


def audit(rows):
    """Report residuals in SVG points for each room, metric, source and band."""
    groups = defaultdict(list)
    for room, metric, source, hz, mean, sd, scale in rows:
        key = "Definition" if metric in ("D50", "D80") else metric
        if not math.isfinite(scale) or scale <= 0:
            raise ValueError("Invalid axis scale")
        groups[key].append((room, source, hz, mean, sd, scale))
    for key, group in groups.items():
        step = decimal_step([(m, scale) for _, _, _, m, _, scale in group])
        for room, source, hz, mean, sd, scale in group:
            if step/COUNT <= 2*TOLERANCE*scale:
                raise ValueError("Ambiguous integer sum")
            errors = tuple(distance(mean, sd, step, d)/scale for d in (0, 1))
            yield key, room, source, hz, step, *errors


def read(path):
    """Read the extracted values with no scientific packages or original SVGs required."""
    with path.open(newline="") as stream:
        for r in csv.DictReader(stream):
            yield (r["room"], r["metric"], r["source"], int(r["hz"]),
                   float(r["mean"]), float(r["sd"]), float(r["units_per_point"]))


def uncertainty(data, scores):
    """Bound the change in each error difference due to rounding at individual positions."""
    from benchmarks.bras.grids.offset_summary import room_errors
    steps = {}
    for key, room, source, hz, step, pop, sample in data:
        if pop > TOLERANCE:
            raise ValueError("Population deviation incompatible with assumed precision")
        steps[key] = step
    for room in ("CR2", "CR4"):
        keys = ["EDT", "Ts", "C50"] + (["Definition"] if room == "CR4" else [])
        for reference in ("chart", "sofa"):
            results = dict(room_errors(scores, room, reference, "0"))
            control, = results["treble"]
            values = results["pair-prediction"]
            for i, key in enumerate(keys*2):
                margin = control[i]-fmean(row[i] for row in values)
                bound = steps[key]*(1.5 if reference == "chart" else .5)
                stat = "mean" if i < len(keys) else "spread"
                yield room, reference, key, stat, margin, bound


def report(rows, scores=None):
    """Print counts passing the necessary condition at the nominal and wider tolerances."""
    data = list(audit(rows))
    print("metric step n max_population_points max_sample_points pop sample pop_10x sample_10x")
    for metric in dict.fromkeys(row[0] for row in data):
        group = [r for r in data if r[0] == metric]
        pop, sample = zip(*(r[-2:] for r in group))
        counts = [sum(x <= tol for x in values) for tol in (TOLERANCE, 10*TOLERANCE)
                  for values in (pop, sample)]
        print(metric, group[0][4], len(group), max(pop), max(sample), *counts)
    if scores is not None:
        print("room reference metric statistic margin rounding_bound")
        for room, ref, key, stat, margin, bound in uncertainty(data, scores):
            print(room, ref, key, stat, round(margin, 7), round(bound, 7))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--charts", nargs=2, type=Path, metavar=("CR2", "CR4"))
    parser.add_argument("--export", type=Path)
    args = parser.parse_args()
    if args.export and not args.charts:
        parser.error("--export requires --charts")
    values = list(extract(args.charts) if args.charts else read(DATA))
    if args.export:
        with args.export.open("w", newline="") as stream:
            writer = csv.writer(stream, lineterminator="\n")
            writer.writerow(["room", "metric", "source", "hz", "mean", "sd", "units_per_point"])
            writer.writerows(values)
    if args.charts:
        report(values)
    else:
        from benchmarks.bras.grids.offset_summary import read as read_scores
        report(values, read_scores(DATA.parent))
