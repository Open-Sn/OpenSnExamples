# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Combine independent OpenMC kappa-fission tallies before normalizing pin power."""
import argparse
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np


ROOT = Path(__file__).resolve().parent / "reference"
BLOCK_HISTORIES = 25_000_000
RUNS = {"mid": [(3476197, 400000, 500, 1500), (3476201, 400000, 500, 1750)],
        "assembly228": [(s, 100000, 800, 2800) for s in (73199429, 73199430, 73199467, 73199489)]
        + [(s, 100000, 800, 4800) for s in (73199509, 73199531, 73199557)]}


def prepare(case):
    for seed, particles, inactive, batches in RUNS[case]:
        tree = ET.parse(ROOT / f"{case}.xml")
        settings = tree.find("settings")
        for name, value in (("seed", seed), ("particles", particles),
                            ("inactive", inactive), ("batches", batches)):
            settings.find(name).text = str(value)
        if case == "assembly228":
            settings.find("state_point/batches").text = " ".join(
                str(i) for i in range(inactive, batches + 1, 250))
        if case == "assembly228" and seed != 73199430:
            source = 73199429 if seed == 73199429 else 73199467
            settings.remove(settings.find("source"))
            settings.append(ET.parse(ROOT / f"source-{source}.xml").getroot())
        directory = Path(str(seed))
        directory.mkdir()
        tree.write(directory / "model.xml", encoding="utf-8", xml_declaration=True)


def midplane(first, second):
    for name in ("xy", "images"):
        np.testing.assert_array_equal(first[name], second[name])
    if not all(np.all(np.isfinite(z[k]) & (z[k] > 0)) for z in (first, second)
               for k in ("power", "std")):
        raise ValueError("Expected finite, positive midplane means and errors")
    histories = [particles * (last - inactive)
                 for _, particles, inactive, last in RUNS["mid"]]
    a, b = np.array(histories) / sum(histories)
    return dict(xy=first["xy"], images=first["images"],
                power=a * first["power"] + b * second["power"],
                std=np.hypot(a * first["std"], b * second["std"]))


def assembly(*datasets):
    """Pool unnormalized H8 tallies, giving each 25-million-history block equal weight."""
    runs = RUNS["assembly228"]
    if len(datasets) != len(runs):
        raise ValueError("Incomplete set of H8 power runs")
    edges = datasets[0]["z"]
    for data, run in zip(datasets, runs, strict=True):
        seed, particles, inactive, batches = run
        count, remainder = divmod(particles * (batches - inactive), BLOCK_HISTORIES)
        np.testing.assert_allclose(data["z"], edges, rtol=0, atol=1.e-10)
        if remainder or data["blocks"].shape != (count, len(edges) - 1, 17, 17):
            raise ValueError(f"Unexpected H8 power blocks for seed {seed}")
        if not np.all(np.isfinite(data["blocks"])) or np.any(data["blocks"] < 0):
            raise ValueError(f"Invalid H8 power blocks for seed {seed}")
        np.testing.assert_allclose(data["blocks"].mean(axis=0), data["power"], rtol=1.e-12)
    blocks = np.concatenate([data["blocks"] for data in datasets])
    counts = [len(d["blocks"]) for d in datasets]
    seeds = np.repeat([r[0] for r in runs], counts).astype(np.int64)
    return dict(z=edges, blocks=blocks, power=blocks.mean(axis=0), block_seed=seeds)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("case", choices=["mid", "assembly228"])
    parser.add_argument("--prepare", action="store_true", help="Write one model per seed")
    args = parser.parse_args()
    if args.prepare:
        prepare(args.case)
    else:
        combine = midplane if args.case == "mid" else assembly
        datasets = []
        for run in RUNS[args.case]:
            path = Path(str(run[0])) / f"{args.case}_power.npz"
            with np.load(path) as data:
                np.testing.assert_array_equal(data["run"], run)
                datasets.append(dict(data))
        combined = combine(*datasets)
        with Path(f"{args.case}_power.npz").open("xb") as output:
            np.savez_compressed(output, **combined)
