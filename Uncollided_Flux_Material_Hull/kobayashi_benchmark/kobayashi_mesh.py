"""Meshes of the Kobayashi dog-leg and the point-source representation of the real source.

Reads the gmsh 4.1 ASCII meshes of the OpenSn test suite (tetrahedra; physical volumes 1 source,
2 duct, 3 shield) and:

  check MESH [MESH ...]
      extent of the mesh and of each block (the source block must be the cube [0, 10]^3), where
      the n^3 Gauss-Legendre points of the source cube lie in their cells, and whether the cells
      conform to the 10 cm grid of the benchmark's boxes;

  sources MESH N OUT.json
      the source cube [0, 10]^3 (1 /cm^3/s, 1000 /s in the octant) as N^3 Gauss-Legendre point
      sources, strength 1000 w_i w_j w_k / 8 (w on [-1, 1]), written to OUT.json for
      kobayashi3_real.py. OpenSn rejects a point source inside the domain that lies within
      1e-6 cm of a face shared by two cells (Mesh::CheckPointInsideCellFace). The tensor rule
      puts some points exactly on the planes x = z and x + z = 10 that the source block's faces
      follow; each such point is split into two sources of half strength at p +- delta u,
      where u is the normal of the face (or another direction that clears every face) and delta
      = 1e-2 cm by default. The split keeps the strength and the first moments of the rule, so
      the rule stays exact for linear integrands; the change of the flux is O(delta^2).

Run with the host python (numpy): /opt/local/toolchains/2026.11/python/common-3.13.17/bin/python3
"""
import json
import os
import sys

import numpy as np

SOURCE_TOTAL = 1000.0  # 1 /cm^3/s over the octant cube [0, 10]^3
CLEARANCE = 1.0e-4     # a point closer than this to a face of its cell is split (cm)
DELTA = 1.0e-2         # half distance between the two halves of a split point (cm)


def read_msh(path):
    lines = open(path).read().split("\n")
    i = 0
    nodes, tets, tags = {}, [], []
    entity_tag = {}
    while i < len(lines):
        line = lines[i].strip()
        if line == "$Entities":
            npts, ncur, nsurf, nvol = map(int, lines[i + 1].split())
            j = i + 2 + npts + ncur + nsurf
            for k in range(nvol):
                f = lines[j + k].split()
                entity_tag[int(f[0])] = int(f[8]) if int(f[7]) else 0
            i = j + nvol
        elif line == "$Nodes":
            nblocks = int(lines[i + 1].split()[0])
            j = i + 2
            for _ in range(nblocks):
                n = int(lines[j].split()[3])
                ids = [int(lines[j + 1 + k]) for k in range(n)]
                for k in range(n):
                    nodes[ids[k]] = [float(v) for v in lines[j + 1 + n + k].split()]
                j += 1 + 2 * n
            i = j
        elif line == "$Elements":
            nblocks = int(lines[i + 1].split()[0])
            j = i + 2
            for _ in range(nblocks):
                dim, etag, etype, n = map(int, lines[j].split())
                if dim == 3 and etype == 4:
                    for k in range(n):
                        f = lines[j + 1 + k].split()
                        tets.append([int(v) for v in f[1:5]])
                        tags.append(entity_tag[etag])
                j += 1 + n
            i = j
        else:
            i += 1
    ids = np.array(sorted(nodes))
    index = {nid: k for k, nid in enumerate(ids)}
    xyz = np.array([nodes[nid] for nid in ids])
    tet = np.array([[index[v] for v in t] for t in tets])
    return xyz, tet, np.array(tags)


class Locator:
    """Point location in a tetrahedral mesh with the distance to the faces of the cell."""

    def __init__(self, xyz, tet, tag, block=None):
        sel = np.ones(len(tet), bool) if block is None else tag == block
        self.v = xyz[tet[sel]]
        T = np.stack([self.v[:, 1] - self.v[:, 0], self.v[:, 2] - self.v[:, 0],
                      self.v[:, 3] - self.v[:, 0]], axis=2)
        self.Tinv = np.linalg.inv(T)
        # Height of each vertex over its opposite face: barycentric * height = distance.
        vol6 = np.abs(np.linalg.det(T))
        heights = []
        for j in range(4):
            f = np.delete(self.v, j, axis=1)
            area2 = np.linalg.norm(np.cross(f[:, 1] - f[:, 0], f[:, 2] - f[:, 0]), axis=1)
            heights.append(vol6 / area2)
        self.h = np.stack(heights, axis=1)

    def locate(self, p):
        """Cell holding p, and the distances from p to the four face planes of that cell."""
        lam = np.einsum("nij,nj->ni", self.Tinv, p - self.v[:, 0])
        full = np.concatenate([1.0 - lam.sum(1, keepdims=True), lam], axis=1)
        k = int(np.argmax(full.min(axis=1)))
        return k, full[k] * self.h[k]

    def face_normal(self, k, j):
        f = np.delete(self.v[k], j, axis=0)
        n = np.cross(f[1] - f[0], f[2] - f[0])
        return n / np.linalg.norm(n)


def gauss_rule(n):
    x, w = np.polynomial.legendre.leggauss(n)
    nodes = 5.0 * x + 5.0
    pts = np.array(np.meshgrid(nodes, nodes, nodes, indexing="ij")).reshape(3, -1).T
    wts = np.einsum("i,j,k->ijk", w, w, w).ravel() * SOURCE_TOTAL / 8.0
    return pts, wts


def source_points(path, n, clearance=CLEARANCE, delta=DELTA):
    xyz, tet, tag = read_msh(path)
    loc = Locator(xyz, tet, tag, block=1)
    pts, wts = gauss_rule(n)
    out, split = [], []
    for p, w in zip(pts, wts):
        k, dist = loc.locate(p)
        if dist.min() >= clearance:
            out.append(dict(location=p.tolist(), strength=float(w)))
            continue
        candidates = [loc.face_normal(k, j) for j in np.where(dist < clearance)[0]]
        candidates += [np.eye(3)[a] for a in range(3)]
        candidates.append(np.array([1.0, 2.0, 3.0]) / np.sqrt(14.0))
        for u in candidates:
            halves = [p + delta * u, p - delta * u]
            if all(loc.locate(q)[1].min() >= 0.25 * delta for q in halves):
                break
        else:
            raise RuntimeError(f"cannot split the point {p} clear of the faces")
        for q in halves:
            out.append(dict(location=q.tolist(), strength=float(0.5 * w)))
        split.append(dict(point=p.tolist(), direction=u.tolist(), distance=float(dist.min())))
    total = sum(s["strength"] for s in out)
    assert abs(total - SOURCE_TOTAL) < 1e-9 * SOURCE_TOTAL
    return dict(mesh=os.path.basename(path), n=n, delta=delta, clearance=clearance,
                total_strength=total,
                num_gauss_points=int(n ** 3), num_sources=len(out), split=split, sources=out)


def check(path):
    xyz, tet, tag = read_msh(path)
    v = xyz[tet]
    vol = np.abs(np.einsum("ij,ij->i", v[:, 1] - v[:, 0],
                           np.cross(v[:, 2] - v[:, 0], v[:, 3] - v[:, 0]))) / 6.0
    print(f"{path}: {len(xyz)} nodes, {len(tet)} tets, extent {xyz.min(0)} - {xyz.max(0)}")
    for b in (1, 2, 3):
        sel = tag == b
        p = v[sel].reshape(-1, 3)
        print(f"  block {b}: {sel.sum()} tets, volume {vol[sel].sum():.6f}, "
              f"bbox {p.min(0)} - {p.max(0)}")
    loc = Locator(xyz, tet, tag, block=1)
    for n in (2, 3, 4, 6, 8):
        pts, _ = gauss_rule(n)
        d = [loc.locate(p) for p in pts]
        close = sum(dist.min() < CLEARANCE for _, dist in d)
        print(f"  n={n}: {n ** 3} points in {len(set(k for k, _ in d))} cells, "
              f"{close} within {CLEARANCE:g} cm of a face, smallest distance "
              f"{min(dist.min() for _, dist in d):.2e} cm")
    straddle = np.zeros(len(tet), bool)
    for a in range(3):
        lo, hi = v[:, :, a].min(1), v[:, :, a].max(1)
        for c in np.arange(10.0, 100.0, 10.0):
            straddle |= (lo < c - 1e-9) & (hi > c + 1e-9)
    print(f"  tets straddling a plane of the 10 cm grid: {straddle.sum()} of {len(tet)}")


def main():
    if len(sys.argv) >= 3 and sys.argv[1] == "check":
        for path in sys.argv[2:]:
            check(path)
    elif len(sys.argv) == 5 and sys.argv[1] == "sources":
        data = source_points(sys.argv[2], int(sys.argv[3]))
        json.dump(data, open(sys.argv[4], "w"), indent=1)
        print(f"{sys.argv[4]}: {data['num_sources']} sources ({len(data['split'])} of "
              f"{data['num_gauss_points']} Gauss points split), "
              f"total {data['total_strength']:.12g}")
    else:
        print(__doc__)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
