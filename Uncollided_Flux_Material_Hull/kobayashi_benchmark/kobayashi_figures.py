#!/usr/bin/env python3
"""Manuscript figures of Kobayashi problem 3 (real benchmark), in the style of the paper
(paper_style.py): vector PDF + PNG preview.

Reference: the integrator of kobayashi_reference.py (reference/fields.npz, case i exact) and
Table 4 of NEA/NSC/DOC(2000)4. OpenSn: the JSON files of kobayashi3_real.py in --runs (by default
$HULL_RUNS/kobayashi_benchmark, or ../runs/kobayashi_benchmark); a figure or a curve whose runs are
missing is skipped with a message.

Figures (in --out, ../figures/kobayashi by default):
  kobayashi3_ref_slices     exact case i flux on z = 5, z = 35, x = 35 (log colour, decade isolines)
  kobayashi3_lines_i        lineouts 3A, 3B, 3C, case i: exact, Table 4, OpenSn --variants (top),
                            relative difference to the exact flux (bottom)
  kobayashi3_centreline_i   the same along the duct centreline, with the exact flux of the point
                            sources (source-quadrature error alone)
  kobayashi3_convergence_n  largest error at the 20 Table 4 points outside the source against n
  kobayashi3_lines_ii       lineouts 3A, 3B, 3C, case ii: GMVP with its FSD, OpenSn total flux
                            for the quadratures of --quads, the uncollided part, and the
                            collided part (total - uncollided) of the last quadrature; discrete
                            ordinates alone (no uncollided flux) for the same quadratures
  kobayashi3_slices_ii      OpenSn case ii total flux on the three planes (same colour scale as
                            kobayashi3_ref_slices), when the run has slices
  kobayashi3_slices_i_diff  relative difference of the OpenSn case i flux (SW and TH) to the
                            exact flux on z = 5 and z = 35, when the runs have slices
  kobayashi3_sn_i           lineouts 3A, 3B, 3C, case i: discrete ordinates alone for the
                            quadratures of --sn-quads against the exact flux, with TH and the
                            volumetric source (quadrature-independent in case i) for contrast;
                            difference on a symmetric-log axis (the ray effects reach 100s of %)
  kobayashi3_sn_slices_i_diff  the same as kobayashi3_slices_i_diff for discrete ordinates alone,
                            quadratures of --sn-slice-quads (the ray effects in the plane)

Usage: python3 kobayashi_figures.py [--runs FOLDER] [--out FOLDER] [--mesh T3] [--n 8]
       [--quads 16x32 24x96] [--variants SW:4 TH:8]
Needs numpy and matplotlib.
"""
import argparse
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
# Reference values that do not depend on OpenSn (README: how each file is made).
REFERENCE = os.path.join(HERE, "reference")
# Raw runs of run_kobayashi3_real.sh.
RUNS = os.path.join(os.path.abspath(os.path.expanduser(os.environ.get(
    "HULL_RUNS", os.path.join(os.path.dirname(HERE), "runs")))), "kobayashi_benchmark")
sys.path.insert(0, HERE)
import paper_style as st  # noqa: E402

st.apply()
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.patches import Rectangle  # noqa: E402

import kobayashi_reference as k  # noqa: E402

TABLE = {p: (a, g, f) for p, a, g, f in k.TABLE4}
LINES = [("line_3A", "ys", 1, "$y$ (cm)", "3A: $x = z = 5$ cm", lambda p: p[0] == 5 and p[2] == 5),
         ("line_3B", "xs", 0, "$x$ (cm)", "3B: $y = 55$, $z = 5$ cm",
          lambda p: p[1] == 55 and p[2] == 5),
         ("line_3C", "xs", 0, "$x$ (cm)", "3C: $y = 95$, $z = 35$ cm",
          lambda p: p[1] == 95 and p[2] == 35)]
ON_CENTRE = {(5, 5, 5): 0, (5, 15, 5): 10, (5, 25, 5): 20, (5, 35, 5): 30, (5, 45, 5): 40,
             (5, 55, 5): 50, (15, 55, 5): 60, (25, 55, 5): 70, (35, 55, 5): 80, (35, 95, 35): 150}
LEGS = np.cumsum([0, 50, 30, 30, 40])
FLUX_LABEL = r"scalar flux (cm$^{-2}$ s$^{-1}$)"


def load_json(path):
    if os.path.exists(path):
        return json.load(open(path))
    print("missing", os.path.relpath(path, HERE))
    return None


def split_spec(spec, default_n):
    """'SW:4' -> ('SW', 4); 'TH' -> ('TH', default_n)."""
    name, _, n = spec.partition(":")
    return name, int(n) if n else default_n


def run_name(mesh, variant, n):
    """Run prefix; TV (TH with the volumetric source) has no point sources and no n."""
    return f"k3r_{mesh}_TV" if variant == "TV" else f"k3r_{mesh}_n{n}_{variant}"


def run_i(args, variant, mesh=None, n=None):
    variant, spec_n = split_spec(variant, args.n)
    mesh, n = mesh or args.mesh, n or spec_n
    return load_json(os.path.join(args.runs, mesh, f"{run_name(mesh, variant, n)}_case_i.json"))


def variant_label(args, spec):
    v, n = split_spec(spec, args.n)
    if v == "TV":
        return v, st.VARIANT[v]["label"]
    return v, f"{st.VARIANT[v]['label']}, $n = {n}$"


def run_ii(args, quad, spec=None):
    v, n = split_spec(spec or args.ii_variant, args.n)
    return load_json(os.path.join(args.runs, args.mesh,
                                  f"{run_name(args.mesh, v, n)}_ii_{quad}_case_ii.json"))


def run_sn(args, case, quad, mesh=None):
    """Discrete ordinates alone (mode "sn" of kobayashi3_real.py, STAGES=sn of the driver)."""
    mesh = mesh or args.mesh
    return load_json(os.path.join(args.runs, mesh, f"k3r_{mesh}_DO_{case}_{quad}_case_{case}.json"))


def table_values(d, axis, on):
    """OpenSn values at the Table 4 points of one line, ordered along the line."""
    values = np.array([d["points"][j] for j, (p, *_) in enumerate(k.TABLE4) if on(p)])
    order = np.argsort([p[axis] for p, *_ in k.TABLE4 if on(p)])
    return values[order]


def outline(ax, plane, value, duct_colour="white"):
    """Duct boxes and the source cube cut by the plane, dashed."""
    axes = {"z": (0, 1, 2), "x": (1, 2, 0)}[plane]
    boxes = [(np.array(lo), np.array(hi), duct_colour) for lo, hi in k.DUCT]
    boxes.append((np.zeros(3), np.full(3, 10.0), st.YELLOW))
    for lo, hi, colour in boxes:
        if lo[axes[2]] <= value <= hi[axes[2]]:
            ax.add_patch(Rectangle((lo[axes[0]], lo[axes[1]]), hi[axes[0]] - lo[axes[0]],
                                   hi[axes[1]] - lo[axes[1]], fill=False, ec=colour, lw=0.7,
                                   ls=(0, (3, 2))))


SLICES = [("slice_z5", "z", 5.0, "xs", "ys", "$x$ (cm)", "$y$ (cm)"),
          ("slice_z35", "z", 35.0, "xs", "ys", "$x$ (cm)", "$y$ (cm)"),
          ("slice_x35", "x", 35.0, "ys", "zs", "$y$ (cm)", "$z$ (cm)")]


def slice_figure(fields, ref, name, title=None, levels=None):
    """Three planes, log colour with decade isolines; fields maps slice names to 2-D arrays."""
    logs = [np.log10(np.clip(fields[s[0]], 1e-30, None)) for s in SLICES]
    if levels is None:
        lo = np.floor(min(np.percentile(l, 0.5) for l in logs))
        hi = np.ceil(max(l.max() for l in logs))
        levels = np.arange(lo, hi + 1e-9, 0.25)
    decades = levels[np.isclose(levels % 1.0, 0.0) | np.isclose(levels % 1.0, 1.0)]
    fig, axs = plt.subplots(1, 3, figsize=(st.DOUBLE, 3.2),
                            gridspec_kw={"width_ratios": [60, 60, 100]}, layout="constrained")
    for ax, (key, plane, value, a, b, la, lb), lg in zip(axs, SLICES, logs):
        A, B = ref[a], ref[b]
        cf = ax.contourf(A, B, np.clip(lg, levels[0], levels[-1]).T, levels=levels,
                         cmap=st.FLUX_CMAP, extend="neither")
        cs = ax.contour(A, B, lg.T, levels=decades, colors=st.INK, linewidths=0.45,
                        negative_linestyles="solid")
        ax.clabel(cs, fmt=lambda v: f"$10^{{{int(round(v))}}}$", fontsize=6, inline_spacing=1.5)
        outline(ax, plane, value)
        ax.set_xlim(0.0, 60.0 if a == "xs" else 100.0)
        ax.set_ylim(0.0, 100.0 if b == "ys" else 60.0)
        ax.set_aspect("equal")
        ax.grid(False)
        ax.set_xlabel(la)
        ax.set_ylabel(lb)
        ax.set_title(f"${plane} = {value:g}$ cm")
    cb = fig.colorbar(cf, ax=axs, shrink=0.85, pad=0.01, aspect=30)
    cb.set_ticks(decades)
    cb.set_ticklabels([f"$10^{{{int(round(v))}}}$" for v in decades])
    cb.set_label(FLUX_LABEL)
    cb.outline.set_linewidth(0.5)
    if title:
        fig.suptitle(title, fontsize=8.5)
    st.save(fig, os.path.join(OUT, name))
    return levels


def lines_figure(args, ref):
    runs = {v: run_i(args, v) for v in args.variants}
    fig, axs = plt.subplots(2, 3, figsize=(st.DOUBLE, 3.9), sharex="col",
                            gridspec_kw={"height_ratios": [2.2, 1]}, layout="constrained")
    for col, (key, coord, axis, la, title, on) in enumerate(LINES):
        x = ref[coord]
        top, bottom = axs[0, col], axs[1, col]
        top.semilogy(x, ref[key], label="exact", **st.REFERENCE)
        pts = sorted((p[axis], TABLE[p][0]) for p in TABLE if on(p))
        top.semilogy(*zip(*pts), label="Table 4", **st.BENCHMARK_POINTS)
        bottom.axhline(0.0, color=st.INK, lw=0.6)
        for spec, d in runs.items():
            if d is None:
                continue
            v, label = variant_label(args, spec)
            s = st.VARIANT[v]
            y = np.array(d[key])
            top.semilogy(x, y, color=s["color"], ls=s["linestyle"], lw=1.0, label=label)
            bottom.plot(x, 100 * (y / ref[key] - 1), color=s["color"], ls=s["linestyle"], lw=0.9)
        top.set_title(title)
        bottom.set_xlabel(la)
        bottom.set_ylim(*args.diff_range)
    axs[0, 0].set_ylabel(FLUX_LABEL)
    axs[1, 0].set_ylabel("difference (%)")
    axs[0, 0].legend(loc="upper right")
    st.save(fig, os.path.join(OUT, "kobayashi3_lines_i"))


def centreline_figure(args, ref, ps):
    runs = {v: run_i(args, v) for v in args.variants}
    fig, (top, bottom) = plt.subplots(2, 1, figsize=(st.ONE_AND_HALF, 3.6), sharex=True,
                                      gridspec_kw={"height_ratios": [2.2, 1]},
                                      layout="constrained")
    s_axis = ref["centre_s"]
    top.semilogy(s_axis, ref["centre"], label="exact", **st.REFERENCE)
    top.semilogy([ON_CENTRE[p] for p in ON_CENTRE], [TABLE[p][0] for p in ON_CENTRE],
                 label="Table 4", **st.BENCHMARK_POINTS)
    bottom.axhline(0.0, color=st.INK, lw=0.6)
    for n_ps in sorted({split_spec(v, args.n)[1] for v in args.variants
                        if split_spec(v, args.n)[0] != "TV"}):
        if not ps or str(n_ps) not in ps:
            continue
        y = np.array([np.nan if v is None else v for v in ps[str(n_ps)]["centre"]])
        bottom.plot(s_axis, 100 * (y / ref["centre"] - 1), color=st.MUTED, ls=(0, (1, 1.2)),
                    lw=0.9, label=f"{n_ps}$^3$ point sources, exact")
    for spec, d in runs.items():
        if d is None:
            continue
        v, label = variant_label(args, spec)
        s = st.VARIANT[v]
        y = np.array(d["centre"])
        top.semilogy(s_axis, y, color=s["color"], ls=s["linestyle"], lw=1.0, label=label)
        bottom.plot(s_axis, 100 * (y / ref["centre"] - 1), color=s["color"], ls=s["linestyle"],
                    lw=0.9)
    for ax in (top, bottom):
        for s in LEGS[1:-1]:
            ax.axvline(s, color=st.AXIS, lw=0.5, ls=":")
    for i, (a, b) in enumerate(zip(LEGS[:-1], LEGS[1:])):
        top.text(0.5 * (a + b), 1.02, f"leg {i + 1}", transform=top.get_xaxis_transform(),
                 ha="center", fontsize=7, color=st.MUTED)
    top.set_ylabel(FLUX_LABEL)
    bottom.set_ylabel("difference (%)")
    bottom.set_xlabel("distance along the duct centreline from (5, 5, 5) (cm)")
    bottom.set_ylim(*args.diff_range)
    top.legend(loc="upper right")
    bottom.legend(loc="lower left", fontsize=6.5)
    st.save(fig, os.path.join(OUT, "kobayashi3_centreline_i"))


def convergence_figure(args, ps):
    analytic = np.array([a for _, a, _, _ in k.TABLE4])
    outside = np.array([not all(c < 10 for c in p) for p, *_ in k.TABLE4])

    def err(values):
        v = np.array([np.nan if x is None else x for x in values])
        return np.nanmax(np.abs(v / analytic - 1)[outside])

    fig, ax = plt.subplots(figsize=(st.SINGLE, 3.4), layout="constrained")
    if ps:
        ns = sorted(int(n) for n in ps)
        ax.semilogy(ns, [100 * err(ps[str(n)]["points"]) for n in ns], color=st.INK,
                    marker="x", ls="-", lw=0.9, label="point sources, exact")
    drawn = False
    for mesh in ("T1", "T2", "T3"):
        for v in sorted({split_spec(spec, args.n)[0] for spec in args.variants}):
            if v == "TV":
                d = run_i(args, "TV", mesh)
                if d:
                    ax.axhline(100 * err(d["points"]), color=st.MESH_COLOR[mesh],
                               ls=st.VARIANT["TV"]["linestyle"], lw=0.9,
                               label=f"volumetric, {mesh}")
                    drawn = True
                continue
            pts = [(n, run_i(args, v, mesh, n)) for n in (2, 3, 4, 6, 8)]
            pts = [(n, 100 * err(d["points"])) for n, d in pts if d]
            if not pts:
                continue
            s = st.VARIANT[v]
            colour = st.MESH_COLOR[mesh] if v == "TH" else s["color"]
            alpha = 1.0 if v == "TH" else {"T1": 0.35, "T2": 0.6, "T3": 1.0}[mesh]
            name = "SW, SH" if v == "SH" else v
            ax.semilogy(*zip(*pts), color=colour, ls=s["linestyle"], marker=s["marker"],
                        mfc="white", alpha=alpha, label=f"{name}, {mesh}")
            drawn = True
    if not drawn and not ps:
        plt.close(fig)
        return
    from matplotlib.ticker import FuncFormatter, NullFormatter
    ax.set_xscale("log")
    ax.set_xlabel("point sources per direction, $n$")
    ax.set_ylabel("largest difference to Table 4 (%)")
    ax.set_xticks([2, 3, 4, 6, 8])
    ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    ax.yaxis.set_minor_formatter(FuncFormatter(lambda v, _: f"{v:g}" if str(v)[0] in "25" else ""))
    fig.legend(*ax.get_legend_handles_labels(), loc="outside lower center", fontsize=6.5, ncol=2)
    st.save(fig, os.path.join(OUT, "kobayashi3_convergence_n"))


def lines_ii_figure(args, ref):
    runs = {q: run_ii(args, q) for q in args.quads}
    unc = run_i(args, args.ii_variant)
    compare = run_ii(args, args.quads[-1], args.ii_compare) if args.ii_compare else None
    sn = {q: run_sn(args, "ii", q) for q in args.quads} if args.ii_sn else {}
    if not any(runs.values()):
        return
    pv, plabel = variant_label(args, args.ii_variant)
    colour = st.VARIANT[pv]["color"]
    # Colour: the uncollided flux (as in the case i figures); line style: the quadrature, solid
    # for the finest.
    styles = {q: "-" if q == args.quads[-1] else (0, (4, 1.5)) for q in args.quads}
    fig, axs = plt.subplots(2, 3, figsize=(st.DOUBLE, 3.9), sharex="col",
                            gridspec_kw={"height_ratios": [2.2, 1]}, layout="constrained")
    for col, (key, coord, axis, la, title, on) in enumerate(LINES):
        x = ref[coord]
        top, bottom = axs[0, col], axs[1, col]
        pts = sorted((p[axis], TABLE[p][1], TABLE[p][1] * TABLE[p][2] / 100)
                     for p in TABLE if on(p))
        px, py, pe = map(np.array, zip(*pts))
        top.errorbar(px, py, yerr=pe, label="GMVP (Table 4)", capsize=1.5, elinewidth=0.6,
                     ecolor=st.INK, zorder=5, **st.BENCHMARK_POINTS)
        bottom.axhline(0.0, color=st.INK, lw=0.6)
        if unc:
            top.semilogy(x, unc[key], color=st.MUTED, ls=(0, (1, 1.2)), lw=0.9,
                         label="uncollided")
        for i, (q, d) in enumerate(runs.items()):
            if d is None:
                continue
            y = np.array(d[key])
            label = f"total, {q.replace('x', chr(215))}, uncollided {plabel}"
            top.semilogy(x, y, color=colour, ls=styles[q], lw=1.0, label=label)
            values = np.array([d["points"][j] for j, (p, *_) in enumerate(k.TABLE4) if on(p)])
            order = np.argsort([p[axis] for p, *_ in k.TABLE4 if on(p)])
            bottom.plot(px, 100 * (values[order] / py - 1), color=colour, ls=styles[q],
                        marker=st.VARIANT[pv]["marker"], mfc="white", ms=3.0, lw=0.9)
        if compare:
            cv, clabel = variant_label(args, args.ii_compare)
            cs = st.VARIANT[cv]
            y = np.array(compare[key])
            top.semilogy(x, y, color=cs["color"], ls="-", lw=0.8,
                         label=(f"total, {args.quads[-1].replace('x', chr(215))}, "
                                f"uncollided {clabel}"))
            values = np.array([compare["points"][j] for j, (p, *_) in enumerate(k.TABLE4) if on(p)])
            order = np.argsort([p[axis] for p, *_ in k.TABLE4 if on(p)])
            bottom.plot(px, 100 * (values[order] / py - 1), color=cs["color"], ls="-",
                        marker=cs["marker"], mfc="white", ms=3.0, lw=0.8)
        ds = st.VARIANT["DO"]
        for q, d in sn.items():
            if d is None:
                continue
            top.semilogy(x, np.array(d[key]), color=ds["color"], ls=styles[q], lw=0.8,
                         label=f"{ds['label']}, {q.replace('x', chr(215))}")
            bottom.plot(px, 100 * (table_values(d, axis, on) / py - 1), color=ds["color"],
                        ls=styles[q], marker=ds["marker"], mfc="white", ms=3.0, lw=0.8)
        last = [d for d in runs.values() if d and "uncollided" in d]
        if last:
            d = last[-1]
            top.semilogy(x, np.array(d[key]) - np.array(d["uncollided"][key]), color=st.MUTED,
                         ls=(0, (5, 1.5, 1, 1.5)), lw=0.9, label="collided, finest quadrature")
        top.set_yscale("log")
        top.set_title(title)
        bottom.set_xlabel(la)
    axs[0, 0].set_ylabel(FLUX_LABEL)
    axs[1, 0].set_ylabel("difference to GMVP (%)")
    if any(sn.values()):
        # Eight curves: the legend goes below the panels.
        fig.legend(*axs[0, 0].get_legend_handles_labels(), loc="outside lower center", ncol=3,
                   fontsize=6.5)
        fig.set_figheight(4.5)
    else:
        axs[0, 0].legend(loc="lower left", fontsize=6.5)
    st.save(fig, os.path.join(OUT, "kobayashi3_lines_ii"))


def diff_slices_figure(args, ref, runs=None, name="kobayashi3_slices_i_diff", half=None):
    """runs: {panel title: run}; by default the case i runs of --variants."""
    if runs is None:
        runs = {variant_label(args, v)[1]: run_i(args, v) for v in args.variants}
    runs = {v: d for v, d in runs.items() if d and "slice_z5" in d}
    half = half or args.slice_diff
    if not runs:
        return
    keys = [("slice_z5", "$z = 5$ cm"), ("slice_z35", "$z = 35$ cm")]
    fig, axs = plt.subplots(1, 2 * len(runs), figsize=(st.DOUBLE, 2.2 + 3.0 / len(runs)),
                            layout="constrained")
    axs = np.atleast_1d(axs)
    levels = np.linspace(-half, half, 21)
    i = 0
    for v, d in runs.items():
        for key, label in keys:
            ax = axs[i]
            i += 1
            diff = 100 * (np.array(d[key]).reshape(ref[key].shape) / ref[key] - 1)
            cf = ax.contourf(ref["xs"], ref["ys"], np.clip(diff, levels[0], levels[-1]).T,
                             levels=levels, cmap="RdBu_r")
            outline(ax, "z", 5.0 if "z5" in key else 35.0, duct_colour=st.MUTED)
            ax.set_xlim(0.0, 60.0)
            ax.set_ylim(0.0, 100.0)
            ax.set_aspect("equal")
            ax.grid(False)
            ax.set_title(f"{v}\n{label}", fontsize=7)
            ax.set_xlabel("$x$ (cm)")
            if i == 1:
                ax.set_ylabel("$y$ (cm)")
    cb = fig.colorbar(cf, ax=axs, shrink=0.85, pad=0.01, aspect=30)
    cb.set_label("difference to the exact flux (%)")
    st.save(fig, os.path.join(OUT, name))


def sn_i_figure(args, ref):
    """Case i: discrete ordinates alone (ray effects) against the exact flux, by quadrature."""
    runs = {q: run_sn(args, "i", q) for q in args.sn_quads}
    runs = {q: d for q, d in runs.items() if d}
    if not runs:
        return
    contrast = {spec: run_i(args, spec) for spec in args.sn_contrast}
    ramp = st.GREEN_RAMP[-len(args.sn_quads):]
    colours = dict(zip(args.sn_quads, ramp))
    fig, axs = plt.subplots(2, 3, figsize=(st.DOUBLE, 3.9), sharex="col",
                            gridspec_kw={"height_ratios": [2.2, 1.3]}, layout="constrained")
    for col, (key, coord, axis, la, title, on) in enumerate(LINES):
        x = ref[coord]
        top, bottom = axs[0, col], axs[1, col]
        top.semilogy(x, ref[key], label="exact", **st.REFERENCE)
        pts = sorted((p[axis], TABLE[p][0]) for p in TABLE if on(p))
        top.semilogy(*zip(*pts), label="Table 4", **st.BENCHMARK_POINTS)
        bottom.axhline(0.0, color=st.INK, lw=0.6)
        for q, d in runs.items():
            y = np.array(d[key])
            # Negative values (the discrete ordinates solution can undershoot) are not drawn on
            # the log axis; the difference panel shows them (below -100 %).
            top.semilogy(x, np.where(y > 0, y, np.nan), color=colours[q], lw=0.9,
                         label=f"{st.VARIANT['DO']['label']}, {q.replace('x', chr(215))}")
            bottom.plot(x, 100 * (y / ref[key] - 1), color=colours[q], lw=0.8)
        for spec, d in contrast.items():
            if d is None:
                continue
            v, label = variant_label(args, spec)
            s = st.VARIANT[v]
            y = np.array(d[key])
            top.semilogy(x, y, color=s["color"], ls=s["linestyle"], lw=1.0, label=label)
            bottom.plot(x, 100 * (y / ref[key] - 1), color=s["color"], ls=s["linestyle"],
                        lw=0.9)
        top.set_title(title)
        bottom.set_xlabel(la)
        bottom.set_yscale("symlog", linthresh=10.0, linscale=0.8)
        bottom.set_ylim(-100.0, args.sn_diff_max)
    from matplotlib.ticker import FuncFormatter
    for ax in axs[1]:
        ax.yaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:g}"))
    axs[0, 0].set_ylabel(FLUX_LABEL)
    axs[1, 0].set_ylabel("difference (%)")
    fig.legend(*axs[0, 0].get_legend_handles_labels(), loc="outside lower center", ncol=4,
               fontsize=6.5)
    st.save(fig, os.path.join(OUT, "kobayashi3_sn_i"))


def main():
    global OUT
    parser = argparse.ArgumentParser()
    parser.add_argument("--runs", default=RUNS)
    parser.add_argument("--out",
                        default=os.path.join(os.path.dirname(HERE), "figures", "kobayashi"))
    parser.add_argument("--ps", default=os.path.join(REFERENCE, "ps_reference.json"),
                        help="exact flux of the point sources (point_source_reference.py)")
    parser.add_argument("--mesh", default="T3")
    parser.add_argument("--n", type=int, default=8)
    parser.add_argument("--quads", nargs="+", default=["16x32", "24x96"])
    parser.add_argument("--variants", nargs="+", default=["SW:8", "TH:8", "TV"],
                        help="case i curves, VARIANT[:n] (n defaults to --n); SH is drawn as "
                             "'SW and SH' (same flux to 1e-15); TV: TH with the volumetric source; "
                             "SW on T3 for n >= 6: the runs of run_sw_T3_large.sh")
    parser.add_argument("--ii-variant", default="TV",
                        help="uncollided flux of the case ii curves and slices, VARIANT[:n]")
    parser.add_argument("--ii-compare", default="TH:8",
                        help="extra case ii curve at the finest quadrature ('' for none)")
    parser.add_argument("--ii-sn", type=int, default=1,
                        help="draw discrete ordinates alone in kobayashi3_lines_ii (0: no)")
    parser.add_argument("--sn-quads", nargs="+", default=["4x8", "8x16", "16x32", "24x96"],
                        help="quadratures of discrete ordinates alone in kobayashi3_sn_i")
    parser.add_argument("--sn-contrast", nargs="+", default=["TH:8", "TV"],
                        help="case i curves with the uncollided flux in kobayashi3_sn_i")
    parser.add_argument("--sn-diff-max", type=float, default=1000.0,
                        help="top of the difference axis of kobayashi3_sn_i (%%)")
    parser.add_argument("--sn-slice-quads", nargs="+", default=["16x32", "24x96"],
                        help="quadratures of kobayashi3_sn_slices_i_diff")
    parser.add_argument("--sn-slice-diff", type=float, default=50.0,
                        help="half range of the colour scale of kobayashi3_sn_slices_i_diff (%%)")
    parser.add_argument("--diff-range", type=float, nargs=2, default=[-30, 30],
                        help="y range of the difference panels (%%)")
    parser.add_argument("--slice-diff", type=float, default=10.0,
                        help="half range of the colour scale of the difference slices (%%)")
    args = parser.parse_args()
    OUT = args.out
    os.makedirs(OUT, exist_ok=True)
    ref = dict(np.load(os.path.join(REFERENCE, "fields.npz")))
    ps = load_json(args.ps)
    levels = slice_figure(ref, ref, "kobayashi3_ref_slices")
    lines_figure(args, ref)
    centreline_figure(args, ref, ps)
    convergence_figure(args, ps)
    lines_ii_figure(args, ref)
    d = None
    for q in reversed(args.quads):
        d = run_ii(args, q)
        if d and "slice_z5" in d:
            break
    if d and "slice_z5" in d:
        fields = {s[0]: np.array(d[s[0]]).reshape(ref[s[0]].shape) for s in SLICES}
        lo = np.floor(min(np.percentile(np.log10(np.clip(f, 1e-30, None)), 0.5)
                          for f in fields.values()))
        top = np.ceil(max(np.log10(f.max()) for f in fields.values()))
        slice_figure(fields, ref, "kobayashi3_slices_ii",
                     levels=np.arange(min(lo, levels[0]), max(top, levels[-1]) + 1e-9, 0.25))
    diff_slices_figure(args, ref)
    sn_i_figure(args, ref)
    label = st.VARIANT["DO"]["label"]
    diff_slices_figure(args, ref, {f"{label}, {q.replace('x', chr(215))}": run_sn(args, "i", q)
                                   for q in args.sn_slice_quads},
                       "kobayashi3_sn_slices_i_diff", args.sn_slice_diff)


OUT = None
if __name__ == "__main__":
    main()
