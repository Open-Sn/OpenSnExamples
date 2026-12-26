#!/usr/bin/env python3
"""Prints the error norms of chamber cases while the campaign is still running.

usage: chamber_preview.py CASE [CASE ...]     (names of cases in runs/chamber)

A look at results, not a reduction: nothing is written to data/.
"""

import json
import os
import sys

import campaign_io as io
import reduce_campaign

FOLDER = os.path.join(reduce_campaign.RUNS, "chamber")

for name in sys.argv[1:]:
    prefix = os.path.join(FOLDER, name)
    if not os.path.exists(prefix + ".h5"):
        print(name, "has no flux file")
        continue
    result = reduce_campaign.chamber_accuracy(prefix)[0]
    log = io.read_log(prefix + ".log")
    print(json.dumps({
        "case": name, "cells": result["cells"],
        "cells_cut_by_a_beam_edge": result["cells_cut_by_a_beam_edge"],
        "alpha_min": log.get("alpha_min"), "alpha_max": log.get("alpha_max"),
        "peak_memory_gb": log.get("peak_memory_gb"),
        "relative_l2": {region: values["relative_l2"]
                        for region, values in result["regions"].items()},
    }, indent=1), flush=True)
