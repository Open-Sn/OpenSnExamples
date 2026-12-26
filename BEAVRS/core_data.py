# SPDX-FileCopyrightText: 2026 The OpenSn Authors <https://open-sn.github.io/opensn/>
# SPDX-License-Identifier: MIT

"""Map mesh blocks to reusable 1D data by composition and local environment."""
import json

from geometry import ASSETS

PIN_LIBRARIES = {"1.6%": ("h8_p3.h5", 10), "2.4%": ("g8_p3.h5", 11),
                 "3.1%": ("outer_p3.h5", 12)}


def dataset(name, material, case):
    reflector_water = ("Baffle" in name or "Shield" in name
                       or name in ("Downcomer", "Water between barrel and shield"))
    if "Baffle" in name and material == 2:
        return "baffle_70.h5", "mat2"
    if "Baffle Water Gap" in name and material == 16:
        return "baffle_70.h5", "mat116"
    if reflector_water and material == 16:
        return "baffle_70.h5", "mat216"
    if name.startswith("Fuel rod active region"):
        enrichment = name.split()[5]
        library, fuel_id = PIN_LIBRARIES[enrichment]
        if material not in (fuel_id, 5, 7):
            raise ValueError(f"Unexpected fuel pin material {material} for {name}")
    elif name.startswith("BPRA rod"):
        library = "g8_p3.h5"
    elif name == "RCCA bank D axial 2: Borated Water" and case == "tip":
        library, material = "g8_p3.h5", 2
    elif material in (2, 8) or (material == 16 and reflector_water):
        library = "outer_p3.h5"
    elif material in (7, 16):
        library = "g8_p3.h5"
    else:
        raise ValueError(f"Unknown core region {name}")
    return library, f"mat{material}"


def assignments(case):
    names = json.loads((ASSETS / "blocks.json").read_text())
    materials = json.loads((ASSETS / "core_materials.json").read_text())
    groups = {}
    for i, name in enumerate(names):
        key = dataset(name, materials[name], case)
        groups.setdefault(key, []).append(i)
    return groups
