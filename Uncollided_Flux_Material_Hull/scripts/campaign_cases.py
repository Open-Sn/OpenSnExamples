"""Cases of the paper's run campaign, by set. Used by campaign.py.

A case is a dictionary: name, input (file in inputs/), ranks, threads, timing (whether the
timing rule applies) and args (the --py arguments of the input; `prefix` is the case name).

Strategies: A = bulk sweep with the near-source region traced by the cell walk, B = the same
with the material-hull tracer, C = every cell traced with the material hull, W = every cell
traced with the cell walk (one rank only), U = C without the conservation correction. In the
paper these are SW, SH, TH, TW and TH without correction.
"""

import os

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.dirname(HERE)
# Source tree of OpenSn: its commit is recorded with every case, and the dog-leg meshes of its
# test suite are read from it. OPENSN_SRC names it; campaign.py --opensn overrides it.
OPENSN = os.path.abspath(os.path.expanduser(os.environ.get("OPENSN_SRC", "~/opensn")))
OPENSN_MESHES = os.path.join(OPENSN, "test", "assets", "mesh")
# Meshes written by the generators of meshes/ (HULL_MESHES names another folder).
MESHES = os.path.abspath(os.path.expanduser(
    os.environ.get("HULL_MESHES", os.path.join(REPO, "meshes"))))

# Meshes of the dog-leg. T1, T2, T3 and P are the meshes of the OpenSn test suite; T3 is the
# uniform refinement of T2. T1r, T1rr and T3r are uniform refinements made by refine_mesh.py.
DOG_LEG = {
    "T1": os.path.join(OPENSN_MESHES, "kobayashi", "kobayashi_dog_leg.msh"),
    "T2": os.path.join(OPENSN_MESHES, "kobayashi", "kobayashi_dog_leg_fine.msh"),
    "T3": os.path.join(OPENSN_MESHES, "kobayashi", "kobayashi_dog_leg_xfine.msh"),
    "P": os.path.join(OPENSN_MESHES, "kobayashi", "kobayashi_dog_leg_pmesh"),
    "T1r": os.path.join(MESHES, "dog_leg_T1r.msh"),
    "T1rr": os.path.join(MESHES, "dog_leg_T1rr.msh"),
    "T3r": os.path.join(MESHES, "dog_leg_T3r.msh"),
    "K1": os.path.join(MESHES, "pne_dog_leg_k20.msh"),
    "K2": os.path.join(MESHES, "pne_dog_leg_k10.msh"),
}


CUBE_K = {40: 2862, 20: 17908, 10: 135017}  # cells of the bulk meshes of the PNE paper


def case(name, input_file, ranks=1, threads=1, timing=False, first_pass=True, **args):
    """first_pass is False for a case that only adds a timing to a flux another case gives."""
    args.setdefault("prefix", name)
    return {"name": name, "input": input_file, "ranks": ranks, "threads": threads,
            "timing": timing, "first_pass": first_pass, "args": args}


def dog_leg_case(mesh, strategy, ranks=1, threads=1, timing=True, first_pass=True, **args):
    name = f"dogleg_{mesh}_{strategy}_np{ranks}_nt{threads}"
    return case(name, "kobayashi_dog_leg.py", ranks, threads, timing, first_pass,
                mesh_file=DOG_LEG[mesh], strategy=strategy, **args)


def dogleg():
    """The 20 cases of the first study and the cell walk of every cell, under the timing rule."""
    cases = []
    for mesh in ("T1", "T2", "T3", "P"):
        cases += [dog_leg_case(mesh, "A"), dog_leg_case(mesh, "B"),
                  dog_leg_case(mesh, "W", first_pass=mesh != "T3")]
        cases += [dog_leg_case(mesh, "C", ranks) for ranks in (1, 4, 16)]
        cases.append(dog_leg_case(mesh, "U", 16))
    return cases


def scaling():
    """Strategy C on the 111,272-cell mesh: more ranks, threads, and ranks with threads."""
    cases = [dog_leg_case("T3", "C", ranks, first_pass=False, lineout=0)
             for ranks in (2, 8, 32, 64)]
    cases += [dog_leg_case("T3", "C", 1, threads, first_pass=False, lineout=0)
              for threads in (2, 4, 8, 16, 32)]
    cases += [dog_leg_case("T3", "C", ranks, threads, first_pass=False, lineout=0)
              for ranks, threads in ((2, 16), (4, 8), (8, 4), (16, 2))]
    # The near-source region of strategies A and B is traced by threads too.
    cases += [dog_leg_case("T3", strategy, 1, 16, first_pass=False, lineout=0)
              for strategy in "AB"]
    # Without the conservation correction, which runs on one rank.
    cases += [dog_leg_case("T3", "U", ranks, first_pass=False, lineout=0) for ranks in (1, 32)]
    return cases


def nested():
    """Refined meshes of the dog-leg and the two meshes of the PNE paper."""
    cases = []
    for mesh in ("T1r", "T1rr", "T3r", "K1", "K2"):
        cases += [dog_leg_case(mesh, "A"), dog_leg_case(mesh, "B"), dog_leg_case(mesh, "C", 16),
                  dog_leg_case(mesh, "U", 16)]
    cases += [dog_leg_case("T1r", "W"), dog_leg_case("T1rr", "W", first_pass=False)]
    return cases


def scaling_large():
    """Strategy C on the 890,176-cell mesh: ranks, and threads."""
    cases = [dog_leg_case("T3r", "C", ranks, first_pass=False, lineout=0)
             for ranks in (1, 4, 32, 64)]
    cases += [dog_leg_case("T3r", "C", ranks, threads, first_pass=False, lineout=0)
              for ranks, threads in ((1, 32), (4, 8))]
    cases.append(dog_leg_case("T3r", "U", 32, first_pass=False, lineout=0))
    return cases


def cube():
    """Homogeneous cube of the PNE paper: its meshes, hexahedra and prisms. Accuracy only."""
    def cube_case(mesh, strategy, ranks=1, **args):
        return case(f"cube_{mesh}_{strategy}", "homogeneous_cube.py", ranks, strategy=strategy,
                    **args)

    cases = []
    for k in CUBE_K:
        for strategy in "ABCU":
            cases.append(cube_case(f"pne_k{k}", strategy,
                                   mesh_file=os.path.join(MESHES, f"pne_cube_k{k}.msh")))
    for n in (10, 20, 40, 80):
        for strategy in "AC":
            ranks = 16 if (strategy == "C" and n == 80) else 1
            cases.append(cube_case(f"hex_n{n}", strategy, ranks, mesh_kind="hex", n=n))
            cases.append(cube_case(f"hexg_n{n}", strategy, ranks, mesh_kind="hex", n=n,
                                   grading=2.0))
    for n in (10, 20, 40):
        for strategy in "AC":
            cases.append(cube_case(f"prism_n{n}", strategy, mesh_kind="prism", n=n,
                                   mesh_file=os.path.join(MESHES, f"square_n{n}.obj")))
    return cases


def blocks():
    """Cube of two alternating materials: cost against the size of the material hull."""
    def blocks_case(b, strategy, ranks=1, timing=True, first_pass=True):
        return case(f"blocks_b{b}_{strategy}_np{ranks}", "material_blocks.py", ranks,
                    timing=timing, first_pass=first_pass, strategy=strategy,
                    mesh_file=os.path.join(MESHES, f"blocks_n24_b{b}.msh"))

    cases = []
    for b in (24, 12, 6, 3, 2, 1, 0):
        cases += [blocks_case(b, "C", 1), blocks_case(b, "C", 16, first_pass=False),
                  blocks_case(b, "U", 16)]
        if b in (24, 3, 0):
            cases.append(blocks_case(b, "W", 1))
    cases += [blocks_case(3, "A", timing=False), blocks_case(3, "B", timing=False)]
    return cases


def multigroup():
    """The 111,272-cell dog-leg with 1, 8 and 64 groups."""
    cases = []
    for groups in (1, 8, 64):
        xs = os.path.join(REPO, "inputs", "xs", f"dog_leg_G{groups}")
        for strategy, ranks in (("A", 1), ("C", 16)):
            name = f"multigroup_G{groups}_{strategy}_np{ranks}"
            cases.append(case(name, "kobayashi_dog_leg.py", ranks, timing=True,
                              mesh_file=DOG_LEG["T3"], strategy=strategy, xs_file=xs,
                              num_groups=groups, lineout=0))
    return cases


QUADRATURES = [(4, 8), (8, 16), (16, 32), (24, 96)]


def kobayashi3():
    """Kobayashi problem 3 with scattering on the 111,272-cell mesh, with reflecting planes."""
    def k3_case(name, ranks, threads=1, timing=False, **args):
        return case(f"kobayashi3_{name}", "kobayashi3.py", ranks, threads, timing,
                    mesh_file=DOG_LEG["T3"], **args)

    cases = [k3_case("uncollided_A", 1, 32, True, mode="uncollided", strategy="A"),
             k3_case("uncollided_B", 1, 32, True, mode="uncollided", strategy="B"),
             k3_case("uncollided_C", 32, 1, True, mode="uncollided", strategy="C")]
    for n_polar, n_azimuthal in QUADRATURES:
        tag = f"{n_polar}x{n_azimuthal}"
        cases.append(k3_case(f"sn_{tag}", 32, mode="sn", n_polar=n_polar,
                             n_azimuthal=n_azimuthal))
        for strategy in "AC":
            cases.append(k3_case(f"collided_{strategy}_{tag}", 32, mode="collided",
                                 uncollided_file=f"kobayashi3_uncollided_{strategy}.h5",
                                 n_polar=n_polar, n_azimuthal=n_azimuthal))
    return cases


def chamber_case(h, strategy, ranks=1, threads=1, first_pass=True, timing=True):
    return case(f"chamber_h{h}_{strategy}_np{ranks}_nt{threads}", "target_chamber.py",
                ranks, threads, timing=timing, first_pass=first_pass, strategy=strategy,
                mesh_file=os.path.join(MESHES, f"target_chamber_h{h}.msh"))


def chamber():
    """Target chamber: seven meshes, and ranks on one of them."""

    cases = []
    # Meshes refined around the ports and along the edges of their beams (cell size 5, 3 and
    # 2 cm there; 10 cm in the wall and the shield).
    for h in ("10p5", "10p3", "10p2"):
        cases += [chamber_case(h, "C", 16), chamber_case(h, "A"), chamber_case(h, "U", 16)]
    for h in (10, 7, 5):
        cases += [chamber_case(h, "C", 16), chamber_case(h, "A"), chamber_case(h, "B"),
                  chamber_case(h, "U", 16)]
    cases += [chamber_case(7, "U", ranks, first_pass=False) for ranks in (1, 32)]
    cases += [chamber_case(7, "C", ranks, first_pass=False) for ranks in (1, 4, 32, 64)]
    # Mesh with 5 cm in the wall and the shield, and 2 cm along the beam edges.
    for h in ("5p2",):
        cases += [chamber_case(h, "C", 32), chamber_case(h, "C", 16, first_pass=False),
                  chamber_case(h, "A"), chamber_case(h, "U", 32)]
        # TH on one process, for the comparison with SW at equal resources.
        cases += [chamber_case(h, "C", 1, first_pass=False)]
    return cases


def chamber_walk():
    """Target chamber, every cell traced by the cell walk on the smallest mesh (a long run)."""
    return [chamber_case(10, "W", first_pass=False)]


# ----------------------------------------------------------------------------------------
# Searches of the material hull. Since OpenSn 5d2e05dd4 the default search is
# "source_directions" with 128 bins when every cell is ray traced, so every case of these sets
# names its search. "segment" is the search of the earlier commits and the reference of every
# comparison; "sd128" is the default.

SEARCH_OPENSN = OPENSN
SEARCHES = {
    "segment": {"hull_tracer_search": "segment"},
    "leaf1": {"hull_tracer_search": "segment", "hull_tracer_leaf_size": 1},
    "leaf16": {"hull_tracer_search": "segment", "hull_tracer_leaf_size": 16},
    "shaft": {"hull_tracer_search": "cell_shaft"},
}
for _bins in (64, 128, 256, 512):
    SEARCHES[f"sd{_bins}"] = {"hull_tracer_search": "source_directions",
                              "hull_tracer_direction_bins": _bins}
# Sources strictly inside a cell of the dog-leg: in the source region, in the first leg of
# the duct, and in the shield away from every boundary.
SOURCE_POSITIONS = {"corner": (0.0, 0.0, 0.0), "region": (4.3, 5.7, 3.1),
                    "duct": (5.3, 31.7, 4.1), "shield": (33.3, 71.7, 14.1)}


def search_case(problem, input_file, search, ranks=1, threads=1, **args):
    name = f"search_{problem}_{search}_np{ranks}_nt{threads}"
    return case(name, input_file, ranks, threads, timing=True, **SEARCHES[search], **args)


def search_dog_leg_case(mesh, search, ranks=1, threads=1, strategy="C", position="corner"):
    problem = f"{mesh}_{strategy}" + ("" if position == "corner" else f"_{position}")
    x, y, z = SOURCE_POSITIONS[position]
    args = {} if position == "corner" else {"source_x": x, "source_y": y, "source_z": z}
    return search_case(problem, "kobayashi_dog_leg.py", search, ranks, threads,
                       mesh_file=DOG_LEG[mesh], strategy=strategy, lineout=0, **args)


def search_dogleg():
    """Every cell traced on the meshes of the dog-leg: the two searches, bins, negative rows."""
    cases = []
    for mesh in ("T1", "T2", "T3", "P", "T1r", "T1rr", "T3r"):
        for ranks in (1, 16):
            cases += [search_dog_leg_case(mesh, search, ranks) for search in ("segment", "sd128")]
    for mesh in ("T1", "T2", "T3", "P"):
        cases += [search_dog_leg_case(mesh, search) for search in ("sd64", "sd256", "sd512")]
    cases += [search_dog_leg_case("T3", search) for search in ("shaft", "leaf1", "leaf16")]
    # A small near-source region: strategy B.
    cases += [search_dog_leg_case("T3", search, strategy="B") for search in ("segment", "sd128")]
    return cases


def search_scaling():
    """The two searches on the 111,272-cell mesh with ranks and threads, 32 cores at most."""
    cases = []
    for search in ("segment", "sd128"):
        cases += [search_dog_leg_case("T3", search, ranks) for ranks in (2, 4, 8, 32)]
        cases += [search_dog_leg_case("T3", search, 1, threads) for threads in (2, 4, 8, 16, 32)]
        cases += [search_dog_leg_case("T3", search, ranks, threads)
                  for ranks, threads in ((4, 8), (16, 2))]
    return cases


def search_position():
    """The two searches with the source strictly inside a cell."""
    return [search_dog_leg_case("T3", search, position=position)
            for position in ("region", "duct", "shield") for search in ("segment", "sd128")]


def search_blocks():
    """The two searches on the cube of two materials, whose hull is large."""
    cases = []
    for b in (24, 3, 1, 0):
        mesh = os.path.join(MESHES, f"blocks_n24_b{b}.msh")
        cases += [search_case(f"blocks_b{b}", "material_blocks.py", search, 16, mesh_file=mesh,
                              strategy="C") for search in ("segment", "sd64", "sd128", "sd256")]
        if b in (3, 0):
            cases += [search_case(f"blocks_b{b}", "material_blocks.py", search, 1,
                                  mesh_file=mesh, strategy="C") for search in ("segment", "sd64")]
    return cases


def search_chamber():
    """The two searches on the target chamber."""
    cases = []
    for h in (10, 7):
        mesh = os.path.join(MESHES, f"target_chamber_h{h}.msh")
        cases += [search_case(f"chamber_h{h}", "target_chamber.py", search, 16, mesh_file=mesh,
                              strategy="C") for search in ("segment", "sd64", "sd128", "sd256")]
    return cases


def search_reflecting():
    """Kobayashi problem 3: eight sources and three reflecting planes (image sources)."""
    cases = []
    for search in ("segment", "sd128"):
        cases.append(search_case("k3_C", "kobayashi3.py", search, 32, mesh_file=DOG_LEG["T3"],
                                 mode="uncollided", strategy="C"))
        cases.append(search_case("k3_B", "kobayashi3.py", search, 1, 32, mesh_file=DOG_LEG["T3"],
                                 mode="uncollided", strategy="B"))
    return cases


def followup():
    """Cases added after the campaign for Section 6: TH with and without the correction on
    one process and on 32, on the dog-leg and the chamber."""
    cases = [dog_leg_case(mesh, "U") for mesh in ("P", "T1", "T2")]
    cases.append(dog_leg_case("T3r", "U", first_pass=False, lineout=0))
    cases += [dog_leg_case("T3", "U", ranks, first_pass=False, lineout=0) for ranks in (2, 8)]
    cases.append(dog_leg_case("T3", "U", 4))
    cases += [dog_leg_case(mesh, variant, 32) for mesh in ("T1", "T2", "P") for variant in "UC"]
    cases += [chamber_case("5p2", "U", ranks) for ranks in (1, 16)]
    cases += [chamber_case(h, variant, ranks) for ranks in (1, 32) for h in (10, 5, "10p2")
              for variant in "UC"]
    return cases


def followup_walk():
    """Cases added after the campaign for Section 6: every cell traced by the cell walk on
    larger meshes, one process (long runs: 1.3 to 7 h each with OpenSn 49d968252)."""
    return [dog_leg_case("T3r", "W", first_pass=False, lineout=0),
            chamber_case(7, "W", first_pass=False), chamber_case(5, "W", first_pass=False),
            chamber_case("10p2", "W", first_pass=False)]


SETS = {"dogleg": dogleg, "scaling": scaling, "nested": nested,
        "scaling_large": scaling_large, "cube": cube, "blocks": blocks,
        "multigroup": multigroup, "kobayashi3": kobayashi3, "chamber": chamber,
        "chamber_walk": chamber_walk,
        "search_dogleg": search_dogleg, "search_scaling": search_scaling,
        "search_position": search_position, "search_blocks": search_blocks,
        "search_chamber": search_chamber, "search_reflecting": search_reflecting,
        "followup": followup, "followup_walk": followup_walk}
