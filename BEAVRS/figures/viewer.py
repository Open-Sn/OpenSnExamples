# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Write standalone offline viewers with no external scripts or data files."""
import json
from pathlib import Path

import numpy as np

from power import PITCH, WIDTH, core_indices, line_power, load, pin_factor, intervals

HERE = Path(__file__).resolve().parent


def write(template, output, data):
    content = (HERE / template).read_text().replace("__CSS__", (HERE / "viewer.css").read_text())
    (HERE / output).write_text(content.replace("__POWER__", json.dumps(data, allow_nan=False)))


def h8():
    xy, weights, sn, mc = load("assembly228")
    data = {"xy": np.rint(xy / PITCH).astype(int).tolist()}
    for key, (z, values) in zip(["sn", "mc"], [sn, mc]):
        data[key] = {"z": z.tolist(),
                     "p": line_power(z, values, weights).round(6).tolist()}
    write("viewer.html.in", "h8.html", data)


def midplane():
    xy, weights, sn, mc, std = load("mid")
    s, m = pin_factor(sn, weights), pin_factor(mc, weights)
    radius = max(1, int(np.ceil(100 * np.max(abs(s / m - 1)))))
    data = {"ij": core_indices(xy).tolist(), "sn": s.round(7).tolist(),
            "mc": m.round(7).tolist(), "error": (100 * std / mc).round(4).tolist(),
            "radius": radius, "pitch": PITCH, "width": WIDTH}
    write("midplane.html.in", "midplane.html", data)


def errors():
    xy, w, s, m, _ = load("mid")
    core = dict(xy=xy, ij=core_indices(xy), w=w, s=pin_factor(s, w), m=pin_factor(m, w))
    xy, w, sn, mc = load("assembly228")
    h8 = dict(xy=xy, ij=np.rint(xy / PITCH).astype(int), w=w,
              s=pin_factor(sn[1].sum(0), w), m=pin_factor(mc[1].sum(0), w))
    z, s, m = intervals(sn, mc, w)
    data = dict(core=core, h=h8, z=z, ax_s=s, ax_m=m)
    content = (HERE / "errors.html.in").read_text()
    raw = json.dumps(data, default=lambda v: v.tolist(), separators=(",", ":"), allow_nan=False)
    (HERE / "errors.html").write_text(content.replace("__POWER__", raw))


if __name__ == "__main__":
    h8()
    midplane()
    errors()
