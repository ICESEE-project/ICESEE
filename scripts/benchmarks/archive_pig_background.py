"""Join the PACE annual diagnostics, verifying the independent reads of each run."""
import argparse
import csv
import math
from pathlib import Path

EVIDENCE = Path(__file__).resolve().parents[2] / "docs/paper/evidence"
SEEDS = (137, 211)
EXPERIMENTS = ("trend", "shared", "displaced", "stress")
SCORES = (17535113, 17535114, 17535115, 17535116, 17537894, 17537896, 17591343, 17542661)
NODES = (17535485, 17535488, 17535486, 17535489, 17537895, 17537897, 17591344, 17542662)
TIMING = (17535262, 17535263)
FILTERS = ("enkf", "letkf")
FIELDS = ("h", "s", "speed", "melt")


def check(ok, message):
    if not ok:
        raise ValueError(message)


def read(path):
    with path.open() as src:
        return list(csv.DictReader(src))


def match(a, b, label):
    check((a == b == "") or (a and b and math.isclose(float(a), float(b), rel_tol=1e-9, abs_tol=1e-10)),
          f"{label} mismatch {a!r} vs {b!r}")


def paired(records, experiments=EXPERIMENTS, partial=False):
    rows = {}
    for r in records:
        key = r["experiment"], int(r["seed"]), r["arm"], int(r["year"])
        check(key not in rows, f"Duplicate {key}")
        rows[key] = r
    expected = {(ex, seed, arm, y) for ex in experiments for seed in SEEDS
                for arm in (("open", *FILTERS) if ex in ("displaced", "stress") else FILTERS)
                for y in range(66 if ex == "trend" else 0, 83)
                if not (partial and ex == "stress" and seed == 137)}
    check(rows.keys() == expected, f"Unmatched dates {list(expected ^ rows.keys())[:3]}")
    return rows


def verify(scores, nodes, timing, experiments=EXPERIMENTS, partial=False):
    table = paired(scores, experiments, partial)
    spatial = paired(nodes, experiments, partial)
    for k in ("truth", "observations"):
        check(len({r[k] for r in scores}) == 1 and len(scores[0][k]) == 64, f"Mixed {k}")
    for key, r in table.items():
        ex, seed, arm, y = key
        n = spatial[key]
        check(r["manifest"] == n["manifest"] and n["node"] == "41539", f"Unpaired {key}")
        count = 0 if arm == "open" else len(range(15, min(y, 65)+1, 2))
        analysis = arm != "open" and y in range(15, 66, 2)
        check(int(r["updates"]) == count and (r["did_analysis"] == "True") == analysis,
              f"Schedule {key}")
        for f in FIELDS:
            field = f + "_rmse"
            match(r[field], n[field], key)
            if f == "melt" and y == 82:
                check(not r[field], "Unaligned melt")
                continue
            for value in (r[field], n[f+"_area_rmse"], n[f+"_p1_rmse"]):
                check(math.isfinite(float(value)) and float(value) >= 0, f"Invalid score {key}")
            if ex in ("displaced", "stress") and arm != "open":
                baseline = table[ex, seed, "open", y][field]
                match(str(1-float(r[field])/float(baseline)), r[f+"_skill"], key)
                if y < 15:
                    match(r[field], baseline, key)
                if y == 15 and f != "speed":
                    match(r["prior_"+field], baseline, key)
    for old in read(EVIDENCE/"pig-reforecast-annual.csv"):
        if old["policy"] != "trend":
            continue
        key = "trend", int(old["seed"]), old["filter"], int(old["year"])
        check(table[key]["manifest"] == old["manifest"], f"Different forecast {key}")
        field = old["field"].replace("basal_melt_field", "melt")
        match(table[key][field+"_rmse"], old["rmse"], key)
    for old in read(EVIDENCE/"pig-flotation-series.csv"):
        if old["variant"] == "moderate-rtpp":
            key = "shared", int(old["seed"]), old["filter"].lower(), int(old["year"])
            for f in ("h", "s", "basal_melt_field"):
                match(table[key][f.replace("basal_melt_field", "melt")+"_rmse"], old[f], key)
    seen = set()
    for r in timing:
        key = "trend", int(r["seed"]), r["arm"], int(r["year"])
        check(table[key]["manifest"] == r["manifest"], f"Different transition run {key}")
        match(table[key]["h_rmse"], r["h_rmse"], key)
        seen.add((*key, r["region"]))
    expected = {(*k, region) for k in table if k[0] == "trend"
                for region in ("ever_changed", "never_changed", "first_float_76_78")}
    check(seen == expected and len(timing) == len(seen), "Incomplete transition series")


def verify_ring(ring, nodes):
    index = {(int(r["year"]), int(r["node"])): r for r in ring}
    ids = {int(r["node"]) for r in ring}
    check(len(ids) == 6 and len(index) == len(ring) == 83*6 and 41539 in ids, "Invalid ring")
    for year in range(83):
        c = index[year, 41539]
        around = [index[year, i] for i in ids if i != 41539]
        isolated = float(c["margin"]) >= 0 and all(float(a["margin"]) < 0 for a in around)
        check((c["isolated"] == "True") == isolated, "Inconsistent reference isolation")
        for n in (r for r in nodes if int(r["year"]) == year):
            match(c["h"], n["h_ref"], year)
            match(c["margin"], n["ref_margin"], year)
            match(str(sum(float(a["h"]) for a in around)/5), n["ref_h_ring_mean"], year)


def archive(source, *, preview=False, interim=False):
    def collect(ids):
        return [r for i in ids for r in read(source/f"scores-{i}.csv")]

    def select(ids):
        if preview:
            return ids[:4]
        return (*ids[:6], ids[-1]) if interim else ids

    runs = EXPERIMENTS[:2] if preview else EXPERIMENTS
    groups = {"background-physics": collect(select(SCORES)),
              "transition-node": collect(select(NODES)), "transition-timing": collect(TIMING)}
    verify(*groups.values(), experiments=runs, partial=interim)
    ring = collect([17535575])
    verify_ring(ring, groups["transition-node"])
    check({r["truth"] for r in ring} == {groups["background-physics"][0]["truth"]}, "Foreign ring")
    groups["reference-ring"] = ring
    if not preview:
        spin = collect([17544198])
        table = {(r["experiment"], int(r["seed"]), r["arm"], int(r["year"])): r
                 for r in groups["background-physics"]}
        keys = set()
        for row in spin:
            key = row["experiment"], int(row["seed"]), "open", int(row["year"])
            if interim and key not in table:
                check(key[0:2] == ("stress", 137), "Missing main run")
                continue
            check(row["manifest"] == table[key]["manifest"], "Unmatched spin-up")
            match(row["speed_rmse"], table[key]["speed_rmse"], key)
            keys.add(key)
        if interim:
            keys = {(r["experiment"], int(r["seed"]), "open", int(r["year"])) for r in spin}
        check(keys == {(ex, seed, "open", y) for ex in ("displaced", "stress")
                       for seed in SEEDS for y in range(5)} and len(spin) == 20, "Incomplete spin-up")
        groups["initial-speed"] = spin
        first = [r for r in collect([17543977, 17543978, 17591841, 17568710])
                 if int(r["year"]) in (0, 14, 15)]
        early = {(r["experiment"], int(r["seed"]), r["arm"], int(r["year"])): r for r in first}
        check(len(early) == len(first) == 36, "Incomplete first survey")
        for key, r in early.items():
            ex, seed, arm, y = key
            if key in table:
                check(r["manifest"] == table[key]["manifest"], "Changed first survey")
            check(r["truth"] == groups["background-physics"][0]["truth"] and
                  r["observations"] == groups["background-physics"][0]["observations"], "Foreign data")
            baseline = early[ex, seed, "open", y]
            for name in ("h_rmse", "s_rmse", "melt_rmse"):
                if y < 15:
                    match(r[name], baseline[name], key)
                elif arm != "open":
                    match(r["prior_"+name], baseline[name], key)
        groups["first-survey"] = first
    for label, rows in groups.items():
        print(label, len(rows))
        if preview:
            continue
        with (EVIDENCE/f"pig-{label}.csv").open("w", newline="") as out:
            writer = csv.DictWriter(out, fieldnames=list(dict.fromkeys(k for r in rows for k in r)),
                                    lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("--preview", action="store_true", help="Verify prior runs without writing files")
    p.add_argument("--interim", action="store_true", help="Exclude the pending 100 m seed 137 triplet")
    args = p.parse_args()
    archive(args.source, preview=args.preview, interim=args.interim)
