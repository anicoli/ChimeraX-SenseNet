# ============================================================
# sensenet_chimerax.py — SenseNet / Cytoscape residue networks in ChimeraX
#                         with an interactive, clickable network map
#
# Load once per session (or add to ChimeraX startup, see README):
#     open /path/to/sensenet_chimerax.py
#
# Commands
#   sensenet gui        the SenseNet window (opens automatically): load files, interactive map
#                       in the CELL 2 style, selection, shortest path, save map as SVG
#   sensenet savemap [file.svg]   save the map of the window as SVG
#   sensenet open <edge.csv> [nodes <nodes.csv>] [graphml <file.graphml>] [structure #1]
#                 [minWeight 0] [minRadius 0.05] [maxRadius 0.45] [color gray] [regions true|false]
#       Draws every residue-residue contact as a cylinder between CA atoms
#       (radius ~ sen/weight). nodes = *_nodes_enriched.csv from CELL 2 (UniProt, BW, regions)
#       or the raw SenseNet node table.
#
#   sensenet map [width 900] [height 800]
#       Opens the interactive 2D network map in a ChimeraX panel.
#         click 1 residue   → residue selected, shown as sticks, centred in 3D;
#                             its contacts are highlighted on the map
#         click a 2nd one   → atom-level contacts between the two residues drawn in 3D
#                             (and listed in the Log)
#         "Shortest path"   → path between the two selected residues (map + 3D)
#         "Reset"           → clears the selection; mouse wheel = zoom, drag = pan
#
#   sensenet pick <residue>                        same as clicking one residue on the map
#   sensenet contacts <res1> <res2> [cutoff 5.0]   atom-level contacts between two residues
#   sensenet path <from> <to> [mode strength|hops] [atoms true] [cutoff 5.0] [color red]
#                 [stickColor orange] [radius 0.35] [hideNetwork false] [labels true]
#                 [contacts closest|all] [minWeight 0]
#   sensenet trajectory [file.dcd|.xtc|.trr] [nsPerFrame 1] [startNs 0]   MD trajectory on the structure
#   sensenet timeline <res1> [res2] | path  [cutoff 4.5] [step 1] [save file.csv]
#                 contact distance over the trajectory (pair / residue vs partners / path)
#   sensenet savetimeline [file.csv]               save the last timeline
#   sensenet reset      clears selection, contacts, path and labels (keeps the network)
#   sensenet clear      removes everything drawn by sensenet
#
#   Residues: BW "6.58" | GPCRdb "6.58x58" | UniProt "184"/"F184" (needs the enriched node
#   table) | structure number "s154" | node name "/PHE-154".
#
# Requires UCSF ChimeraX 1.12 or newer; uses only the Python/numpy bundled with ChimeraX.
# ============================================================

import csv
import heapq
import json
import re
import xml.etree.ElementTree as ET

RES_NODE  = re.compile(r"^(?P<ch>[^/]*)/(?P<rn>[A-Za-z0-9]+)-(?P<ri>-?\d+)(?P<ic>[A-Za-z]?)$")
ATOM_NODE = re.compile(r"^(?P<ch>[^/]*)/(?P<rn>[A-Za-z0-9]+)-(?P<ri>-?\d+)(?P<ic>[A-Za-z]?):(?P<at>\S+)$")
BACKBONE  = {"N", "C", "O", "OT1", "OT2", "OXT"}
THREE_TO_ONE = {"ALA": "A", "ARG": "R", "ASN": "N", "ASP": "D", "CYS": "C", "GLU": "E", "GLN": "Q",
                "GLY": "G", "HIS": "H", "ILE": "I", "LEU": "L", "LYS": "K", "MET": "M", "PHE": "F",
                "PRO": "P", "SER": "S", "THR": "T", "TRP": "W", "TYR": "Y", "VAL": "V",
                "HSD": "H", "HSE": "H", "HSP": "H", "HID": "H", "HIE": "H", "HIP": "H"}

# Region colours: map (always) and ribbons (with "regions true"). Edit freely.
REGION_COLORS = {
    "TM1": "#D3D3D3", "TM2": "#D3D3D3", "TM3": "#D3D3D3", "TM4": "#D3D3D3",
    "TM5": "#D3D3D3", "TM6": "#D3D3D3", "TM7": "#D3D3D3",
    "ECL1": "#D3D3D3", "ECL2": "#32c0c4", "ECL3": "#ee383a",
    "ICL1": "#C9ADDB", "ICL2": "#C9ADDB", "ICL3": "#C9ADDB", "H8": "#C9ADDB", "TM8": "#C9ADDB",
    "N-Ter": "#D3D3D3", "C-Ter": "#D3D3D3", "N-term": "#D3D3D3", "C-term": "#D3D3D3",
    "LIG": "#FFD700",
}
RIBBON_REGIONS = {"ECL2", "ECL3"}          # regions recoloured on the ribbon with "regions true"
PATH_RED, STICK_ORANGE = (228, 26, 28, 255), (255, 140, 0, 255)
CONTACT_GREY = (110, 110, 110, 255)

GROUP_NET, GROUP_PATH = "sensenet network", "sensenet path"
GROUP_CONTACTS, GROUP_PAIR = "sensenet path contacts", "sensenet pair contacts"

_STATE = {}   # filled by "sensenet open"
_DRAW = {}    # drawing options while "sensenet open" runs


def _loaded():
    """Structure of the loaded network, or None (nothing loaded / structure closed)."""
    s = _STATE.get("structure")
    return s if s is not None and not s.deleted else None


# ------------------------------------------------------------
# Pure-Python helpers (no ChimeraX needed — unit-testable)
# ------------------------------------------------------------

WEIGHT_COLUMNS = {"weight": "sen/weight", "occupancy": "sen/avg. occurrence"}


def read_edges(path, min_weight=0.0, weight_by="weight"):
    """Edge CSV → (residue edges [(u, v, w)], atom-level edges [(u, v)]).
    weight_by = "weight" (SenseNet sen/weight) or "occupancy" (sen/avg. occurrence, 0-1)."""
    col = WEIGHT_COLUMNS.get(weight_by, weight_by)
    res_edges, atom_edges, seen = [], [], set()
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            u, v = (row.get("sen/source name") or "").strip(), (row.get("sen/target name") or "").strip()
            if ATOM_NODE.match(u) and ATOM_NODE.match(v):
                atom_edges.append((u, v))
                continue
            if not (RES_NODE.match(u) and RES_NODE.match(v)) or u == v:
                continue
            try:
                w = float(row.get(col) or 1.0)
            except ValueError:
                w = 1.0
            key = frozenset((u, v))
            if w >= min_weight and key not in seen:       # drop duplicate u-v / v-u rows
                seen.add(key)
                res_edges.append((u, v, w))
    return res_edges, atom_edges


def read_nodes(path):
    """Node table → {node name: row}; residue-level nodes only (no Group rows, no atoms)."""
    nodes = {}
    if not path:
        return nodes
    with open(path, newline="") as fh:
        for row in csv.DictReader(fh):
            name = (row.get("name") or "").strip()
            if RES_NODE.match(name) and (row.get("type") or "metanode") == "metanode":
                nodes[name] = _normalise_node(row)
    return nodes


_REGION_ALIASES = {"TM8": "H8", "N-term": "N-Ter", "C-term": "C-Ter", "Nterm": "N-Ter", "Cterm": "C-Ter"}


def _normalise_node(row):
    """Fix what spreadsheets / Cytoscape do to the columns: BW numbers read as floats
    ("4.4" is 4.40, "23.5" is 23.50), UniProt number in 'correct numbers' (raw SenseNet table
    edited by hand), region names TM8 / N-term / C-term."""
    row = dict(row)
    bw = (row.get("BW") or "").strip()
    if re.fullmatch(r"\d+\.\d", bw):
        bw += "0"
    if re.fullmatch(r"-?\d+\.\d+x\d+", bw):
        bw = bw.lstrip("-").split("x")[0]
    row["BW"] = bw
    if not (row.get("UNIPROT_ID") or "").strip():
        for alt in ("correct numbers", "correct number", "uniprot", "UniProt"):
            if _to_int(row.get(alt)) is not None:
                row["UNIPROT_ID"] = str(_to_int(row.get(alt)))
                break
    for col in ("CHAIN", "domain"):
        v = (row.get(col) or "").strip()
        if v in _REGION_ALIASES:
            row[col] = _REGION_ALIASES[v]
    return row


def read_graphml_atom_edges(path):
    """Atom-level edges (/RES-n:ATOM — /RES-m:ATOM) from a Cytoscape graphml."""
    if not path:
        return []
    root = ET.parse(path).getroot()
    ns = root.tag.split("}")[0] + "}" if root.tag.startswith("{") else ""
    keys = {k.get("id"): k.get("attr.name") for k in root.iter(f"{ns}key")}
    label = {}
    for n in root.iter(f"{ns}node"):
        attrs = {keys.get(d.get("key")): (d.text or "") for d in n.findall(f"{ns}data")}
        label[n.get("id")] = (attrs.get("name") or attrs.get("shared name") or n.get("id") or "").strip()
    out = []
    for e in root.iter(f"{ns}edge"):
        u, v = label.get(e.get("source"), ""), label.get(e.get("target"), "")
        if ATOM_NODE.match(u) and ATOM_NODE.match(v):
            out.append((u, v))
    return out


def shortest_path(edges, start, end, mode="strength"):
    """Dijkstra. 'strength': step cost 1/weight (strong contacts are short); 'hops': cost 1."""
    adj = {}
    for u, v, w in edges:
        c = 1.0 / max(w, 1e-6) if mode == "strength" else 1.0
        adj.setdefault(u, []).append((v, c))
        adj.setdefault(v, []).append((u, c))
    if start not in adj or end not in adj:
        return None
    if start == end:
        return [start]
    dist, prev, heap = {start: 0.0}, {}, [(0.0, start)]
    while heap:
        d, u = heapq.heappop(heap)
        if u == end:
            break
        if d > dist.get(u, float("inf")):
            continue
        for v, c in adj[u]:
            nd = d + c
            if nd < dist.get(v, float("inf")):
                dist[v], prev[v] = nd, u
                heapq.heappush(heap, (nd, v))
    if end not in dist:
        return None
    path = [end]
    while path[-1] != start:
        path.append(prev[path[-1]])
    return path[::-1]


def contact_stats(dists, cutoff, times):
    """Per-pair summary of a distance time series (one value per frame, Å).
    Returns % of frames in contact, time of first contact, longest contact run, mean distance."""
    n = len(dists)
    on = [d is not None and d <= cutoff for d in dists]
    first = next((times[i] for i, x in enumerate(on) if x), None)
    best = cur = 0
    for x in on:
        cur = cur + 1 if x else 0
        best = max(best, cur)
    dt = (times[1] - times[0]) if n > 1 else 0.0
    vals = [d for d in dists if d is not None]
    return {"pct": 100.0 * sum(on) / n if n else 0.0, "first": first,
            "longest": best * dt, "longest_frames": best,
            "mean": sum(vals) / len(vals) if vals else None, "frames": n}


def frame_times(n, ns_per_frame=1.0, start_ns=0.0, step=1):
    """Time (ns) of the analysed frames: frame k of the trajectory = start + k·dt."""
    return [start_ns + i * step * ns_per_frame for i in range(n)]


def _to_int(x):
    try:
        return int(float(x))
    except (TypeError, ValueError):
        return None


def resolve_token(token, nodes, node_names):
    """BW / GPCRdb / UniProt (F184, 184) / structure number (s154) / node name → node name."""
    t = str(token).strip()
    if t in node_names:
        return t
    for col in ("BW", "GPCRdb"):
        for name in sorted(node_names):
            if (nodes.get(name, {}).get(col) or "").strip() == t:
                return name
    m = re.fullmatch(r"([A-Za-z]?)(\d+\.\d+)(?:x\d+)?", t)      # W6.48, 6.48x48, W6.48x48
    if m:
        aa, bw = m.group(1).upper(), m.group(2)
        for name in sorted(node_names):
            row = nodes.get(name, {})
            bws = {(row.get("BW") or "").strip(), (row.get("GPCRdb") or "").split("x")[0].strip()}
            if bw in bws and (not aa or THREE_TO_ONE.get(RES_NODE.match(name).group("rn").upper()) == aa):
                return name
        return None
    m = re.fullmatch(r"[sS](\d+)", t)
    if m:
        for name in sorted(node_names):
            if int(RES_NODE.match(name).group("ri")) == int(m.group(1)):
                return name
        return None
    m = re.fullmatch(r"([A-Za-z]?)(\d+)", t)
    if m:
        aa, num = m.group(1).upper(), int(m.group(2))
        has_uni = any(_to_int(nodes.get(n, {}).get("UNIPROT_ID")) is not None for n in node_names)
        for name in sorted(node_names):
            mm = RES_NODE.match(name)
            n_here = _to_int(nodes.get(name, {}).get("UNIPROT_ID")) if has_uni else int(mm.group("ri"))
            if n_here == num and (not aa or THREE_TO_ONE.get(mm.group("rn").upper()) == aa):
                return name
    return None


def node_label(name, nodes, with_bw=True):
    """F184 (6.58) style label: one-letter + UniProt number (structure number if unknown)."""
    row = nodes.get(name, {})
    m = RES_NODE.match(name)
    aa = THREE_TO_ONE.get(m.group("rn").upper(), m.group("rn"))
    num = _to_int(row.get("UNIPROT_ID"))
    num = num if num is not None else m.group("ri")
    bw = (row.get("BW") or "").strip()
    return f"{aa}{num}" + (f" ({bw})" if with_bw and bw not in ("", "nan") else "")


def node_region(name, nodes):
    row = nodes.get(name, {})
    return (row.get("CHAIN") or row.get("domain") or "").strip()


def map_layout(names, coords, nodes, iters=300):
    """2D map from 3D CA coordinates: receptor long axis vertical (extracellular up when
    regions are known), main horizontal axis across; then overlapping nodes are pushed apart.
    Returns {name: (x, y)} in [0, 1]^2."""
    import numpy as np
    xyz = np.asarray(coords, dtype=float)
    c = xyz - xyz.mean(0)
    _, _, vt = np.linalg.svd(c, full_matrices=False)
    y = c @ vt[0]                      # long axis (≈ membrane normal for a 7TM receptor)
    x = c @ vt[1]
    regions = [node_region(n, nodes) for n in names]
    up = [yy for yy, r in zip(y, regions) if r.startswith("ECL") or r in ("N-Ter", "N-term")]
    down = [yy for yy, r in zip(y, regions) if r.startswith("ICL") or r in ("H8", "TM8", "C-Ter", "C-term")]
    if up and down and np.mean(up) < np.mean(down):
        y = -y
    xy = np.column_stack([x, y])
    xy = (xy - xy.min(0)) / max(np.ptp(xy, axis=0).max(), 1e-9)
    md = 1.6 / np.sqrt(len(names) or 1)          # minimum spacing on the unit map
    for _ in range(iters):
        d = xy[:, None, :] - xy[None, :, :]
        dist = np.sqrt((d ** 2).sum(-1))
        np.fill_diagonal(dist, 1e9)
        close = dist < md
        if not close.any():
            break
        step = np.where(close, (md - dist) / 2.0 * 0.5, 0.0) / np.maximum(dist, 1e-9)
        xy += (d * step[..., None]).sum(1)
    xy = (xy - xy.min(0)) / max(np.ptp(xy, axis=0).max(), 1e-9)
    return {n: (float(a), float(b)) for n, (a, b) in zip(names, xy)}


def helical_layout(names, nodes, min_dist=0.21):
    """Same layout as CELL 2 (LAYOUT = "helical"): TM1-7 as columns (extracellular on top),
    residues placed by BW number on a helical wheel, loops between helices, H8 below.
    Returns {name: (x, y)} in layout units, or None when too few nodes have a BW number."""
    import numpy as np
    HX = {h: float(h - 1) for h in range(1, 8)}
    DY, R = 0.085, 0.30
    def tm_y(h, n):
        return (-1.0 if h % 2 == 1 else 1.0) * (n - 50) * DY
    pos, loops = {}, []
    for node in names:
        bw = (nodes.get(node, {}).get("BW") or "").strip()
        m = re.fullmatch(r"(\d+)\.(\d{2})(\d?)", bw)          # 2.551 = bulge after 2.55
        if not m:
            continue
        h, n = int(m.group(1)), int(m.group(2)) + (0.5 if m.group(3) else 0)
        if 1 <= h <= 7:
            pos[node] = np.array([HX[h] + R * np.cos(np.deg2rad(100 * n)), tm_y(h, n)])
        else:
            loops.append((node, h, n))
    if len(pos) < 0.3 * max(len(names), 1):
        return None
    ys = [p[1] for p in pos.values()]
    ytop, ybot = max(ys), min(ys)
    for node, h, n in loops:
        if h == 8:
            pos[node] = np.array([HX[7] - (n - 47) * 0.28, ybot - 0.9 + 0.2 * np.cos(np.deg2rad(100 * n))])
        elif h >= 12 and len(str(h)) == 2:
            a, b = int(str(h)[0]), int(str(h)[1])
            if a in HX and b in HX:
                pos[node] = np.array([(HX[a] + HX[b]) / 2 + (n - 50) * 0.14,
                                      (ytop + 0.45) if a in (2, 4, 6) else (ybot - 0.45)])
    uni = {n: _to_int(nodes.get(n, {}).get("UNIPROT_ID")) for n in names}
    if sum(v is not None for v in uni.values()) < 0.5 * max(len(names), 1):   # order along the sequence
        uni = {n: int(RES_NODE.match(n).group("ri")) for n in names}
    numbered = sorted((uni[n], n) for n in pos if uni[n] is not None)
    nums = np.array([u for u, _ in numbered])
    for node in names:
        if node in pos:
            continue
        u = uni[node]
        if u is None or not len(nums):
            pos[node] = np.array([3.0, (ytop + ybot) / 2])
            continue
        i = int(np.searchsorted(nums, u))
        region = node_region(node, nodes)
        if 0 < i < len(nums):
            (u0, n0), (u1, n1) = numbered[i - 1], numbered[i]
            t = (u - u0) / max(u1 - u0, 1)
            p = pos[n0] * (1 - t) + pos[n1] * t
            bulge = 0.7 * np.sin(np.pi * t)
            if "ECL" in region:
                p = p + np.array([0, bulge])
            elif "ICL" in region:
                p = p - np.array([0, bulge])
            pos[node] = p
        elif i == 0:
            k = nums[0] - u
            pos[node] = pos[numbered[0][1]] + np.array([-0.14 * k, 0.10 * k + 0.25 * np.sin(k)])
        else:
            k = u - nums[-1]
            pos[node] = pos[numbered[-1][1]] + np.array([0.12 * k, -0.12 * k + 0.25 * np.sin(k)])
    order = list(pos)
    xy = _relax(np.array([pos[n] for n in order], dtype=float), min_dist)
    return {n: (float(x), float(y)) for n, (x, y) in zip(order, xy)}


def _relax(xy, min_dist, iters=400):
    import numpy as np
    xy = xy.copy()
    for _ in range(iters):
        d = xy[:, None, :] - xy[None, :, :]
        dist = np.sqrt((d ** 2).sum(-1))
        np.fill_diagonal(dist, 1e9)
        close = dist < min_dist
        if not close.any():
            break
        step = np.where(close, (min_dist - dist) / 2.0 * 0.6, 0.0) / np.maximum(dist, 1e-9)
        xy += (d * step[..., None]).sum(1)
    return xy


def network_payload(names, coords, edges, nodes, title="", info=""):
    """Data for the GUI map: helical layout from BW numbers (as CELL 2), otherwise a 2D
    projection of the 3D structure."""
    import numpy as np
    xy = helical_layout(names, nodes)
    if xy is None:
        un = map_layout(names, coords, nodes)
        k = 0.24 * np.sqrt(max(len(names), 1))
        arr = _relax(np.array([[un[n][0] * k, un[n][1] * k] for n in names]), 0.21)
        xy = {n: (float(a), float(b)) for n, (a, b) in zip(names, arr)}
    return {
        "title": title, "info": info,
        "nodes": [dict(id=n, x=x, y=y, label=node_label(n, nodes, with_bw=False),
                       bw=(nodes.get(n, {}).get("BW") or "").strip(),
                       region=node_region(n, nodes),
                       color=REGION_COLORS.get(node_region(n, nodes), "#DDDDDD"))
                  for n, (x, y) in xy.items()],
        "edges": [dict(u=u, v=v, w=round(float(w), 3)) for u, v, w in edges if u in xy and v in xy],
    }


def build_app_html(init, test_mode=False):
    """Self-contained GUI page (files, map, path, selection). Clicks run ChimeraX commands
    through cxcmd: links; Python pushes data back with runJavaScript."""
    return (_APP_HTML.replace("__INIT__", json.dumps(init).replace("</", "<\\/"))
                     .replace("__TEST__", "true" if test_mode else "false"))


_APP_HTML = r"""<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>SenseNet</title>
<style>
:root{--side:318px;--ink:#1d1d1f;--muted:#6e6e73;--line:#e3e3e8;--bg:#f6f6f8;--accent:#E41A1C;--ring:#FF8C00;--teal:#32c0c4}
*{box-sizing:border-box}
html,body{margin:0;height:100%;font-family:"DejaVu Sans","Helvetica Neue",Arial,sans-serif;color:var(--ink);background:#fff;overflow:hidden;font-size:12.5px}
#side{position:absolute;left:0;top:0;bottom:0;width:var(--side);background:var(--bg);border-right:1px solid var(--line);overflow-y:auto;padding:14px 14px 30px}
#main{position:absolute;left:var(--side);right:0;top:0;bottom:0;background:#fff}
.brand{display:flex;align-items:center;gap:10px;margin-bottom:12px}
.logo{width:34px;height:34px;border-radius:9px;background:linear-gradient(135deg,#32c0c4,#C9ADDB 60%,#ee383a);display:grid;place-items:center;color:#fff;font-weight:700;font-size:15px;box-shadow:0 1px 3px rgba(0,0,0,.18)}
.brand h1{font-size:16px;margin:0;letter-spacing:.2px}
.brand p{margin:1px 0 0;color:var(--muted);font-size:11px}
.card{background:#fff;border:1px solid var(--line);border-radius:10px;padding:10px 11px;margin-bottom:10px}
.card h2{font-size:10.5px;text-transform:uppercase;letter-spacing:.9px;color:var(--muted);margin:0 0 8px;display:flex;align-items:center;gap:6px}
.card h2 .n{background:var(--ink);color:#fff;border-radius:50%;width:16px;height:16px;display:inline-grid;place-items:center;font-size:9.5px;letter-spacing:0}
.row{display:flex;gap:6px;align-items:center;margin-bottom:6px}
.row label.k{width:62px;color:var(--muted);font-size:11.5px;flex:none}
.file{flex:1;min-width:0;border:1px solid var(--line);border-radius:6px;padding:5px 7px;font-size:11px;color:var(--muted);background:#fafafa;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
.file.set{color:var(--ink);background:#fff}
select,input[type=text]{flex:1;min-width:0;border:1px solid var(--line);border-radius:6px;padding:5px 7px;font-size:12px;background:#fff;color:var(--ink)}
button{border:1px solid var(--line);background:#fff;border-radius:6px;padding:5px 9px;font-size:12px;cursor:pointer;color:var(--ink)}
button:hover{background:#f0f0f3}
button.primary{background:var(--ink);color:#fff;border-color:var(--ink);width:100%;padding:7px;font-weight:600;margin-top:2px}
button.primary:hover{background:#000}
button.red{background:var(--accent);border-color:var(--accent);color:#fff;font-weight:600}
button.red:hover{background:#c41416}
button:disabled{opacity:.45;cursor:default}
.small{font-size:11px;color:var(--muted)}
.chk{display:flex;align-items:center;gap:6px;margin:4px 0;font-size:12px}
#selcard .empty{color:var(--muted);font-size:11.5px;line-height:1.5}
.resname{font-size:17px;font-weight:700}
.badge{display:inline-block;border-radius:10px;padding:1px 8px;font-size:10.5px;border:1px solid rgba(0,0,0,.15);margin-left:6px;vertical-align:2px}
.clist{margin-top:6px;max-height:230px;overflow-y:auto}
.citem{display:grid;grid-template-columns:72px 1fr 34px;gap:6px;align-items:center;padding:3px 4px;border-radius:5px;cursor:pointer;font-size:11.5px}
.citem:hover{background:#f2f2f5}
.bar{height:6px;border-radius:3px;background:#b9b9bf}
.citem.on .bar{background:var(--ring)}
.w{text-align:right;color:var(--muted);font-variant-numeric:tabular-nums}
.steps{margin-top:6px;max-height:220px;overflow-y:auto;font-size:11.5px}
.step{display:flex;align-items:center;gap:6px;padding:3px 4px;border-radius:5px;cursor:pointer}
.step:hover{background:#f2f2f5}
.dot{width:10px;height:10px;border-radius:50%;border:1px solid #444;flex:none}
.arrow{color:var(--muted);font-size:10px;margin-left:16px}
#svg{width:100%;height:100%;cursor:grab;display:block}
#title{position:absolute;top:10px;left:0;right:0;text-align:center;pointer-events:none}
#title .t{font-size:15px;font-weight:600}
#title .s{font-size:11px;color:var(--muted);margin-top:2px}
.legend{position:absolute;background:rgba(255,255,255,.93);border:1px solid #cfcfd4;border-radius:6px;padding:7px 9px;font-size:11px;pointer-events:none}
#legR{left:10px;top:10px}
#legW{left:10px;bottom:34px}
.legend b{display:block;font-size:11.5px;margin-bottom:4px;font-weight:600}
.li{display:flex;align-items:center;gap:7px;margin:2px 0}
.sw{width:22px;height:11px;border:1px solid #444;border-radius:2px;flex:none}
#zoom{position:absolute;right:12px;top:12px;display:flex;flex-direction:column;gap:4px}
#zoom button{width:30px;height:30px;padding:0;font-size:15px;box-shadow:0 1px 2px rgba(0,0,0,.08)}
#status{position:absolute;left:0;right:0;bottom:0;height:26px;border-top:1px solid var(--line);background:#fafafa;font-size:11.5px;color:var(--muted);padding:5px 12px;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
#status.err{color:#b00020}
#tip{position:absolute;pointer-events:none;background:#1d1d1f;color:#fff;font-size:11px;padding:4px 8px;border-radius:5px;display:none;white-space:nowrap;z-index:5}
#empty{position:absolute;inset:0;display:flex;align-items:center;justify-content:center;flex-direction:column;color:var(--muted);gap:6px}
#empty .big{font-size:15px;color:var(--ink);font-weight:600}
/* MD timeline panel */
#tl{position:absolute;left:0;right:0;bottom:26px;height:258px;background:#fff;border-top:1px solid var(--line);box-shadow:0 -2px 8px rgba(0,0,0,.06);display:none;z-index:4}
#tl .hd{display:flex;align-items:center;gap:8px;padding:6px 12px 0;font-size:12px}
#tl .hd b{font-size:12.5px;white-space:nowrap}
#tl .hd #tls{flex:1;min-width:0;white-space:nowrap;overflow:hidden;text-overflow:ellipsis}
#tl .hd .sp{display:none}
#tl .hd button{padding:3px 8px;font-size:11px}
#tlsvg{width:100%;height:222px;display:block;cursor:crosshair}
#tlsvg text{font-family:inherit}
input[type=number]{width:58px;border:1px solid var(--line);border-radius:6px;padding:4px 5px;font-size:11.5px}
/* map */
.e{stroke:#888;stroke-linecap:round;opacity:.5}
.e.dim{opacity:.06}
.e.hl{stroke:#555;opacity:.9}
.e.pair{stroke:var(--ring);opacity:1}
.e.path{stroke:var(--accent);opacity:1}
.n circle.b{stroke:#333;stroke-width:1}
.n text{font-weight:700;font-size:8.6px;text-anchor:middle;dominant-baseline:central;fill:#111;paint-order:stroke;stroke:#fff;stroke-width:2.2px;stroke-linejoin:round;pointer-events:none}
.n{cursor:pointer}
.n.dim{opacity:.18}
.n circle.r{fill:none;stroke:var(--ring);stroke-width:4;display:none}
.n.sel circle.r,.n.path circle.r{display:block}
.n.sel circle.r{stroke-dasharray:none}
.n:hover circle.b{stroke-width:2.2}
</style></head>
<body>
<div id="side">
  <div class="brand"><div class="logo">S</div><div><h1>SenseNet</h1><p>contact networks on the structure</p></div></div>

  <div class="card">
    <h2><span class="n">1</span>Files</h2>
    <div class="row"><label class="k">Structure</label><select id="model"></select><button id="bpdb" title="Open a PDB file">Open…</button></div>
    <div class="row"><label class="k">Edges</label><div class="file" id="f_edges">edge table (.csv)</div><button data-browse="edges">…</button></div>
    <div class="row"><label class="k">Nodes</label><div class="file" id="f_nodes">nodes_enriched.csv (cell 2)</div><button data-browse="nodes">…</button></div>
    <div class="row"><label class="k">GraphML</label><div class="file" id="f_graphml">optional</div><button data-browse="graphml">…</button></div>
    <div class="row"><label class="k">Edge value</label><select id="wby"><option value="weight">SenseNet weight</option><option value="occupancy">occupancy (avg. occurrence)</option></select></div>
    <button class="primary" id="bload">Load network</button>
  </div>

  <div class="card">
    <h2><span class="n">2</span>Find a residue</h2>
    <div class="row"><input type="text" id="q" placeholder="6.48 · F184 · 184 · /PHE-154"><button id="bq">Show</button></div>
    <div class="small">Click a residue on the map; click a second one for its atom contacts.</div>
  </div>

  <div class="card" id="selcard">
    <h2>Selection</h2>
    <div id="sel"><div class="empty">No residue selected.</div></div>
  </div>

  <div class="card">
    <h2>Hubs <select id="hubby" style="margin-left:auto;flex:none;font-size:11px;padding:2px 4px;text-transform:none;letter-spacing:0"><option value="btw">betweenness</option><option value="deg">degree</option><option value="str">strength (Σ weight)</option></select></h2>
    <div class="clist" id="hubs" style="max-height:190px;margin-top:0"><div class="empty small">Load a network.</div></div>
  </div>

  <div class="card">
    <h2><span class="n">3</span>Shortest path</h2>
    <div class="row"><label class="k">From</label><input type="text" id="pfrom" placeholder="184"></div>
    <div class="row"><label class="k">To</label><input type="text" id="pto" placeholder="6.58"></div>
    <div class="row"><label class="k">Weight</label><select id="mode"><option value="strength">strongest contacts</option><option value="hops">fewest contacts</option></select></div>
    <label class="chk"><input type="checkbox" id="hidenet"> hide the other contacts in 3D</label>
    <div class="row" style="margin-top:6px"><button class="red" id="bpath" style="flex:1">Find path</button></div>
    <div class="steps" id="steps"></div>
  </div>

  <div class="card" id="trajcard">
    <h2><span class="n">4</span>MD trajectory</h2>
    <div class="row"><label class="k">File</label><div class="file" id="f_traj">DCD · XTC · TRR</div><button id="btraj" title="Load a trajectory onto the structure">…</button></div>
    <div class="row"><label class="k">ns/frame</label><input type="number" id="dt" value="1" step="any" min="0"><span class="small">start</span><input type="number" id="t0" value="0" step="any"><span class="small">ns</span></div>
    <div class="row"><label class="k">Contact ≤</label><input type="number" id="cut" value="4.5" step="0.1" min="0"><span class="small">Å · every</span><input type="number" id="tstep" value="1" min="1" step="1"><span class="small">fr.</span></div>
    <div class="small" id="tinfo">No trajectory: the structure has one frame.</div>
    <div class="row" style="margin-top:6px"><button id="bplay" title="play / stop in 3D" disabled>▶</button><input type="range" id="fsl" min="0" max="0" value="0" style="flex:1" disabled><span id="fval" class="small" style="width:98px;text-align:right;white-space:nowrap"></span></div>
    <button class="primary" id="btl" disabled>Contacts over time</button>
    <div class="small" style="margin-top:4px">Timeline of the selection: 1 residue → all its partners · 2 residues → their distance · otherwise the shortest path.</div>
  </div>

  <div class="card">
    <h2>Display</h2>
    <div class="row"><label class="k">Labels</label><select id="lab"><option value="bw">BW (else residue)</option><option value="res">residue (F184)</option></select></div>
    <div class="row"><label class="k">Node size</label><select id="nsize"><option value="">uniform</option><option value="btw">betweenness</option><option value="deg">degree</option></select></div>
    <div class="row"><label class="k">Min weight</label><input type="range" id="minw" min="0" max="100" value="0" style="flex:1"><span id="minwv" class="small" style="width:30px;text-align:right">0</span></div>
    <label class="chk"><input type="checkbox" id="sync" checked> sync with the 3D view</label>
    <div class="small" style="margin-top:4px">Shortcuts: <b>Esc</b> reset · <b>F</b> fit · <b>/</b> find</div>
    <div class="row" style="margin-top:6px"><button id="breset" style="flex:1">Reset</button><button id="bsave" style="flex:1">Save map (SVG)</button></div>
  </div>
</div>

<div id="main">
  <svg id="svg" xmlns="http://www.w3.org/2000/svg"></svg>
  <div id="title"><div class="t" id="tt"></div><div class="s" id="ts"></div></div>
  <div class="legend" id="legR" style="display:none"></div>
  <div class="legend" id="legW" style="display:none"></div>
  <div id="zoom"><button id="zin" title="zoom in">+</button><button id="zout" title="zoom out">−</button><button id="zfit" title="fit">⤢</button></div>
  <div id="empty"><div class="big">No network loaded</div><div>Choose the files on the left and press <b>Load network</b>.</div></div>
  <div id="tip"></div>
  <div id="tl"><div class="hd"><b id="tlt"></b><span class="small" id="tls"></span><span class="sp"></span><button id="tlcsv">Save CSV</button><button id="tlx" title="close">✕</button></div><svg id="tlsvg" xmlns="http://www.w3.org/2000/svg"></svg></div>
  <div id="status">Ready.</div>
</div>

<script>
const TEST = __TEST__;
const INIT = __INIT__;
const SENT = [];
const $ = id => document.getElementById(id);
const NS = 'http://www.w3.org/2000/svg';
const NODE_R = 13, PX = 155;            // node radius (px); layout unit → px
let D = null, byId = {}, adj = {}, sel = [], pathNow = null, files = {edges:'', nodes:'', graphml:''};
let models = [], wmin = 0, wmax = 1, vb = null, drag = null, view0 = null, userZoomed = false;

function send(cmd){ SENT.push(cmd); if(TEST) return;
  if(!$('sync').checked && /^sensenet (pick|contacts|path|reset)/.test(cmd)) return;
  window.location.href = 'cxcmd:' + encodeURIComponent(cmd); }
function status(msg, err){ const s = $('status'); s.textContent = msg; s.className = err ? 'err' : ''; }
function q(p){ return '"' + p.replace(/"/g, '') + '"'; }

// ---------- files / models (called from Python) ----------
function setPath(kind, p){ files[kind] = p || ''; const el = $('f_' + kind);
  el.textContent = p ? p.split(/[\\/]/).pop() : el.dataset.ph; el.title = p || ''; el.classList.toggle('set', !!p); }
function setModels(list, current){ models = list || []; const s = $('model'); s.innerHTML = '';
  if(!models.length){ const o = document.createElement('option'); o.textContent = 'open a structure first'; o.value = ''; s.appendChild(o); }
  models.forEach(m => { const o = document.createElement('option'); o.value = m.id; o.textContent = `${m.id}  ${m.name}`; s.appendChild(o); });
  if(current) s.value = current; }
['edges','nodes','graphml'].forEach(k => $('f_' + k).dataset.ph = $('f_' + k).textContent);
document.querySelectorAll('[data-browse]').forEach(b => b.onclick = () => send('sensenet browse ' + b.dataset.browse));
$('bpdb').onclick = () => send('sensenet browse structure');
$('wby').onchange = () => { if(D && files.edges){ status('Edge value → ' + $('wby').options[$('wby').selectedIndex].text + ': reloading…'); $('bload').click(); } };
$('bload').onclick = () => {
  if(!files.edges){ status('Choose the edge table first.', true); return; }
  let cmd = 'sensenet open ' + q(files.edges);
  if(files.nodes) cmd += ' nodes ' + q(files.nodes);
  if(files.graphml) cmd += ' graphml ' + q(files.graphml);
  if($('model').value) cmd += ' structure ' + $('model').value;
  cmd += ' weightBy ' + $('wby').value;
  status('Loading… (if nothing happens, see the ChimeraX Log)');
  SENT.push(cmd); if(!TEST) window.location.href = 'cxcmd:' + encodeURIComponent(cmd);
};

// ---------- network ----------
function label(n){ return ($('lab').value === 'bw' && n.bw) ? n.bw : n.label; }
function nm(id){ const n = byId[id]; return n.label + (n.bw ? ` (${n.bw})` : ''); }
function scaleW(w){ return 0.7 + 7.5 * (w - wmin) / Math.max(wmax - wmin, 1e-9); }

function loadNetwork(data){
  D = data; byId = {}; adj = {}; sel = []; pathNow = null;
  $('empty').style.display = D && D.nodes.length ? 'none' : 'flex';
  const svg = $('svg'); svg.innerHTML = '';
  if(!D || !D.nodes.length){ D = null; $('legR').style.display = $('legW').style.display = 'none'; $('tt').textContent = ''; $('ts').textContent = ''; renderSel(); renderSteps(); renderHubs(); return; }
  D.nodes.forEach(n => { n.px = n.x * PX; n.py = -n.y * PX; byId[n.id] = n; adj[n.id] = []; });
  const ws = D.edges.map(e => e.w); wmin = Math.min(...ws); wmax = Math.max(...ws);
  $('minw').max = 100; $('minw').value = 0; $('minwv').textContent = '0';
  const root = document.createElementNS(NS, 'g'), gE = document.createElementNS(NS, 'g'), gP = document.createElementNS(NS, 'g'), gN = document.createElementNS(NS, 'g');
  root.appendChild(gE); root.appendChild(gP); root.appendChild(gN); svg.appendChild(root); D.gP = gP;
  D.edges.sort((a, b) => a.w - b.w).forEach(e => {
    const a = byId[e.u], b = byId[e.v]; if(!a || !b) return;
    const l = document.createElementNS(NS, 'line');
    l.setAttribute('x1', a.px); l.setAttribute('y1', a.py); l.setAttribute('x2', b.px); l.setAttribute('y2', b.py);
    l.setAttribute('class', 'e'); l.setAttribute('stroke-width', scaleW(e.w).toFixed(2));
    gE.appendChild(l); e.el = l; adj[e.u].push([e.v, e.w, e]); adj[e.v].push([e.u, e.w, e]);
  });
  D.nodes.forEach(n => {
    const g = document.createElementNS(NS, 'g'); g.setAttribute('class', 'n'); g.setAttribute('transform', `translate(${n.px.toFixed(1)},${n.py.toFixed(1)})`);
    g.setAttribute('data-id', n.id);
    const r = document.createElementNS(NS, 'circle'); r.setAttribute('class', 'r'); r.setAttribute('r', NODE_R + 3.5);
    const c = document.createElementNS(NS, 'circle'); c.setAttribute('class', 'b'); c.setAttribute('r', NODE_R); c.setAttribute('fill', n.color);
    const t = document.createElementNS(NS, 'text'); t.textContent = label(n);
    g.appendChild(r); g.appendChild(c); g.appendChild(t); gN.appendChild(g); n.el = g; n.tx = t;
    g.addEventListener('mousedown', ev => ev.stopPropagation());
    g.addEventListener('click', ev => { ev.stopPropagation(); clickNode(n.id); });
    g.addEventListener('mousemove', ev => tip(ev, `<b>${nm(n.id)}</b> · ${n.region || '—'} · ${adj[n.id].length} contacts`));
    g.addEventListener('mouseleave', () => $('tip').style.display = 'none');
  });
  $('tt').textContent = D.title || 'Contact network';
  $('ts').textContent = 'Edge width = ' + (D.weight_by === 'occupancy' ? 'occupancy' : 'contact weight') + '  |  Label = BW number (else residue)  |  Red = shortest path';
  if(D.weight_by) $('wby').value = D.weight_by;
  centrality(); renderHubs(); nodeSizes();
  legends(); userZoomed = false; fit(); renderSel(); renderSteps();
  status(`${D.nodes.length} residues · ${D.edges.length} contacts · values ${wmin.toFixed(2)}–${wmax.toFixed(2)}` + (D.info ? ' · ' + D.info : ''));
  if(D.warn) status(D.warn, true);
}

// ---------- centrality (unweighted betweenness as in cell 2, degree, strength) ----------
function centrality(){
  const ids = D.nodes.map(n => n.id), btw = {}; ids.forEach(i => btw[i] = 0);
  for(const s0 of ids){                                    // Brandes
    const S = [], P = {}, sig = {}, dist = {}; ids.forEach(i => { P[i] = []; sig[i] = 0; dist[i] = -1; });
    sig[s0] = 1; dist[s0] = 0; const Q = [s0];
    while(Q.length){ const v = Q.shift(); S.push(v);
      for(const [w] of adj[v]){ if(dist[w] < 0){ dist[w] = dist[v] + 1; Q.push(w); }
        if(dist[w] === dist[v] + 1){ sig[w] += sig[v]; P[w].push(v); } } }
    const del = {}; ids.forEach(i => del[i] = 0);
    while(S.length){ const w = S.pop(); for(const v of P[w]) del[v] += sig[v] / sig[w] * (1 + del[w]); if(w !== s0) btw[w] += del[w]; }
  }
  const N = ids.length, norm = N > 2 ? 1 / ((N - 1) * (N - 2)) : 1;
  D.nodes.forEach(n => { n.btw = btw[n.id] * norm; n.deg = adj[n.id].length; n.str = adj[n.id].reduce((a, p) => a + p[1], 0); });
}
function renderHubs(){
  const el = $('hubs'); if(!D){ el.innerHTML = '<div class="empty small">Load a network.</div>'; return; }
  const k = $('hubby').value, top = D.nodes.slice().sort((a, b) => b[k] - a[k]).slice(0, 12), mx = top.length ? top[0][k] : 1;
  el.innerHTML = top.map(n => `<div class="citem" data-m="${n.id}"><span>${nm(n.id)}</span><span class="bar" style="width:${Math.max(4, 100 * n[k] / (mx || 1))}%"></span><span class="w">${k === 'btw' ? n[k].toFixed(3) : n[k].toFixed(k === 'str' ? 1 : 0)}</span></div>`).join('');
  el.querySelectorAll('.citem').forEach(c => c.onclick = () => { sel = []; clickNode(c.dataset.m); centerOn(c.dataset.m); });
}
$('hubby').onchange = renderHubs;
function nodeSizes(){
  if(!D) return; const k = $('nsize').value; let lo = 0, hi = 1;
  if(k){ const v = D.nodes.map(n => n[k]); lo = Math.min(...v); hi = Math.max(...v); }
  D.nodes.forEach(n => { const r = k ? NODE_R * (0.8 + 0.75 * (n[k] - lo) / Math.max(hi - lo, 1e-12)) : NODE_R;
    n.r = r; n.el.querySelector('circle.b').setAttribute('r', r.toFixed(1)); n.el.querySelector('circle.r').setAttribute('r', (r + 3.5).toFixed(1)); });
}
$('nsize').onchange = nodeSizes;

function legends(){
  const groups = {};
  D.nodes.forEach(n => { const k = n.color; (groups[k] = groups[k] || new Set()).add(n.region || 'other'); });
  const order = ['TM1','TM2','TM3','TM4','TM5','TM6','TM7','ECL1','ECL2','ECL3','ICL1','ICL2','ICL3','H8','N-Ter','C-Ter','LIG'];
  const nameOf = s => { const a = [...s].sort((x, y) => (order.indexOf(x) + 99) % 199 - (order.indexOf(y) + 99) % 199);
    const tm = a.filter(x => /^TM[1-7]$/.test(x)); const rest = a.filter(x => !/^TM[1-7]$/.test(x));
    return (tm.length > 2 ? ['TM1–7'] : tm).concat(rest).join(', '); };
  let h = '<b>GPCR region</b>';
  Object.entries(groups).sort((a, b) => b[1].size - a[1].size).forEach(([c, s]) => h += `<div class="li"><span class="sw" style="background:${c}"></span>${nameOf(s)}</div>`);
  h += `<div class="li"><svg width="22" height="11"><line x1="1" y1="5.5" x2="21" y2="5.5" stroke="#E41A1C" stroke-width="4"/></svg>Shortest path</div>`;
  h += `<div class="li"><svg width="22" height="14"><circle cx="11" cy="7" r="5.5" fill="none" stroke="#FF8C00" stroke-width="2.4"/></svg>Path / selected residue</div>`;
  $('legR').innerHTML = h; $('legR').style.display = 'block';
  const mid = (wmin + wmax) / 2;
  $('legW').innerHTML = '<b>' + (D.weight_by === 'occupancy' ? 'Occupancy' : 'Contact weight') + '</b>' + [wmin, mid, wmax].map(w => `<div class="li"><svg width="40" height="12"><line x1="2" y1="6" x2="38" y2="6" stroke="#888" stroke-opacity=".8" stroke-width="${scaleW(w)}" stroke-linecap="round"/></svg>${w.toFixed(wmax <= 1.5 ? 2 : 1)}</div>`).join('');
  $('legW').style.display = 'block';
}

function tip(ev, html){ const t = $('tip'); t.innerHTML = html; t.style.display = 'block';
  const r = $('main').getBoundingClientRect(); t.style.left = (ev.clientX - r.left + 14) + 'px'; t.style.top = (ev.clientY - r.top + 12) + 'px'; }

// ---------- selection ----------
function clearHL(){
  D.nodes.forEach(n => n.el.classList.remove('sel', 'path', 'dim'));
  D.edges.forEach(e => e.el && e.el.classList.remove('hl', 'pair', 'path', 'dim'));
  D.gP.innerHTML = '';
}
function edgeBetween(a, b){ const x = adj[a] && adj[a].find(p => p[0] === b); return x ? x[2] : null; }
function clickNode(id){
  if(sel.length === 1 && sel[0] === id){ resetAll(); return; }
  if(sel.length >= 2) sel = [];
  sel.push(id); pathNow = null; applySel();
  if(sel.length === 1){ send(`sensenet pick ${id}`); $('pfrom').value = label(byId[id]); }
  else { send(`sensenet contacts ${sel[0]} ${sel[1]}`); $('pto').value = label(byId[id]); }
  renderSteps();
}
function applySel(){
  if(!D) return; clearHL();
  if(sel.length === 1){
    const id = sel[0], nb = new Set(adj[id].map(p => p[0])); nb.add(id);
    D.nodes.forEach(n => { if(!nb.has(n.id)) n.el.classList.add('dim'); });
    D.edges.forEach(e => { if(!e.el) return; (e.u === id || e.v === id) ? e.el.classList.add('hl') : e.el.classList.add('dim'); });
    byId[id].el.classList.add('sel');
  } else if(sel.length === 2){
    const [a, b] = sel, e = edgeBetween(a, b);
    D.nodes.forEach(n => { if(!sel.includes(n.id)) n.el.classList.add('dim'); });
    D.edges.forEach(x => x.el && x !== e && x.el.classList.add('dim'));
    sel.forEach(s => byId[s].el.classList.add('sel'));
    if(e) e.el.classList.add('pair');
  }
  renderSel();
}
function renderSel(){
  const el = $('sel');
  if(!D || !sel.length){ el.innerHTML = '<div class="empty">No residue selected.<br>Click a residue on the map or type one above.</div>'; return; }
  if(sel.length === 1){
    const n = byId[sel[0]], nb = adj[n.id].slice().sort((a, b) => b[1] - a[1]);
    let h = `<div><span class="resname">${n.label}</span>${n.bw ? ` <span class="small">${n.bw}</span>` : ''}<span class="badge" style="background:${n.color}">${n.region || '—'}</span></div>`;
    h += `<div class="small" style="margin-top:3px">${nb.length} contacts · node ${n.id} · click one for atom contacts</div><div class="clist">`;
    nb.forEach(([m, w]) => h += `<div class="citem" data-m="${m}"><span>${nm(m)}</span><span class="bar" style="width:${Math.max(4, 100 * w / wmax)}%"></span><span class="w">${w.toFixed(1)}</span></div>`);
    el.innerHTML = h + '</div>';
    el.querySelectorAll('.citem').forEach(c => c.onclick = () => clickNode(c.dataset.m));
  } else {
    const [a, b] = sel, e = edgeBetween(a, b);
    el.innerHTML = `<div class="resname" style="font-size:15px">${nm(a)} – ${nm(b)}</div>
      <div class="small" style="margin-top:4px">${e ? `network weight <b>${e.w.toFixed(2)}</b>` : 'no direct contact in the network'}</div>
      <div class="small" style="margin-top:6px">Atom–atom contacts are drawn in 3D and listed in the Log.</div>
      <div class="row" style="margin-top:8px"><button id="sp2" class="red" style="flex:1">Shortest path between them</button></div>`;
    $('sp2').onclick = () => { $('pfrom').value = label(byId[a]); $('pto').value = label(byId[b]); findPath(); };
  }
}

// ---------- residue lookup (BW, F184, 184, node name) ----------
function resolve(t){
  t = (t || '').trim(); if(!t || !D) return null;
  if(byId[t]) return t;
  const tl = t.toUpperCase().replace(/X\d+$/, '');
  for(const n of D.nodes) if(n.bw && (n.bw === tl || n.bw === tl.replace(/^[A-Z]/, ''))) {
    if(/^[A-Z]/.test(tl) && n.label[0] !== tl[0]) continue; return n.id; }
  for(const n of D.nodes) if(n.label.toUpperCase() === tl) return n.id;
  if(/^\d+$/.test(tl)) for(const n of D.nodes) if(n.label.slice(1) === tl) return n.id;
  return null;
}
$('bq').onclick = () => { const id = resolve($('q').value); if(!id){ status(`Residue "${$('q').value}" not found in the network.`, true); return; }
  sel = []; clickNode(id); centerOn(id); };
$('q').addEventListener('keydown', ev => { if(ev.key === 'Enter') $('bq').click(); });

// ---------- shortest path ----------
function dijkstra(s, t, mode){
  const dist = {}, prev = {}, done = new Set(); dist[s] = 0;
  while(true){
    let u = null, best = Infinity;
    for(const k in dist) if(!done.has(k) && dist[k] < best){ best = dist[k]; u = k; }
    if(u === null || u === t) break; done.add(u);
    for(const [v, w] of adj[u]){ if(w < minW()) continue; const c = mode === 'strength' ? 1 / Math.max(w, 1e-6) : 1;
      if(dist[u] + c < (dist[v] ?? Infinity)){ dist[v] = dist[u] + c; prev[v] = u; } }
  }
  if(!(t in dist)) return null; const p = [t]; while(p[p.length - 1] !== s) p.push(prev[p[p.length - 1]]); return p.reverse();
}
function findPath(){
  if(!D) return;
  const a = resolve($('pfrom').value), b = resolve($('pto').value);
  if(!a || !b){ status('Path: residue not found (' + (!a ? $('pfrom').value : $('pto').value) + ')', true); return; }
  if(a === b){ status('Path: start and end are the same residue.', true); return; }
  const mode = $('mode').value, p = dijkstra(a, b, mode);
  if(!p){ status(`${nm(a)} and ${nm(b)} are not connected.`, true); return; }
  showPath(p);
  send(`sensenet path ${a} ${b} mode ${mode} hideNetwork ${$('hidenet').checked}` + (minW() > 0 ? ` minWeight ${minW().toFixed(3)}` : ''));
}
$('bpath').onclick = findPath;
['pfrom', 'pto'].forEach(i => $(i).addEventListener('keydown', ev => { if(ev.key === 'Enter') findPath(); }));
document.addEventListener('keydown', ev => {
  if(ev.target.tagName === 'INPUT' || ev.target.tagName === 'SELECT') { if(ev.key === 'Escape') ev.target.blur(); return; }
  if(ev.key === 'Escape') resetAll();
  else if(ev.key === 'f' || ev.key === 'F') { if(D){ userZoomed = false; fit(); } }
  else if(ev.key === '/') { ev.preventDefault(); $('q').focus(); }
});
function showPath(p){
  if(!D) return; sel = []; pathNow = p; clearHL();
  D.nodes.forEach(n => n.el.classList.add('dim')); D.edges.forEach(e => e.el && e.el.classList.add('dim'));
  p.forEach(id => { if(byId[id]){ byId[id].el.classList.remove('dim'); byId[id].el.classList.add('path'); } });
  for(let i = 0; i < p.length - 1; i++){ const e = edgeBetween(p[i], p[i + 1]); if(!e) continue;
    const l = e.el.cloneNode(); l.setAttribute('class', 'e path'); l.setAttribute('stroke-width', Math.max(4.5, scaleW(e.w) + 2.5).toFixed(2)); D.gP.appendChild(l); }
  renderSel(); renderSteps();
  let tot = 0; for(let i = 0; i < p.length - 1; i++){ const e = edgeBetween(p[i], p[i + 1]); if(e) tot += e.w; }
  status(`Path ${$('mode').value}: ${p.length - 1} contacts, sum weight ${tot.toFixed(1)} — ` + p.map(nm).join(' → '));
}
function renderSteps(){
  const el = $('steps'); if(!pathNow){ el.innerHTML = ''; return; }
  let h = '';
  pathNow.forEach((id, i) => { const n = byId[id];
    h += `<div class="step" data-i="${i}"><span class="dot" style="background:${n.color}"></span><b>${n.label}</b><span class="small">${n.bw || n.region}</span></div>`;
    if(i < pathNow.length - 1){ const e = edgeBetween(id, pathNow[i + 1]); h += `<div class="arrow">↓ ${e ? e.w.toFixed(1) : ''}</div>`; } });
  el.innerHTML = h;
  el.querySelectorAll('.step').forEach(s => s.onclick = () => { const i = +s.dataset.i; if(i < pathNow.length - 1) send(`sensenet contacts ${pathNow[i]} ${pathNow[i + 1]}`); centerOn(pathNow[i]); });
}
window.sensenetHighlightPath = p => { if(D) showPath(p.filter(id => byId[id])); };

function resetAll(){ sel = []; pathNow = null; if(!D) return; clearHL(); renderSel(); renderSteps(); send('sensenet reset'); status('Reset.'); }
$('breset').onclick = resetAll;

// ---------- display ----------
function minW(){ return D ? +$('minw').value / 100 * wmax : 0; }
$('minw').oninput = () => { const m = minW(); $('minwv').textContent = m.toFixed(wmax <= 1.5 ? 2 : 1);
  if(D) D.edges.forEach(e => e.el && (e.el.style.display = e.w < m ? 'none' : '')); };
$('lab').onchange = () => D && D.nodes.forEach(n => n.tx.textContent = label(n));
$('bsave').onclick = () => send('sensenet savemap');
function exportSVG(){
  if(!D) return '';
  const svg = $('svg').cloneNode(true), L = 230;
  const xs = D.nodes.map(n => n.px), ys = D.nodes.map(n => n.py), m = NODE_R * 3;
  const x0 = Math.min(...xs) - m - L, x1 = Math.max(...xs) + m, y0 = Math.min(...ys) - m - 70, y1 = Math.max(...ys) + m;
  svg.setAttribute('viewBox', `${x0} ${y0} ${x1 - x0} ${y1 - y0}`); svg.setAttribute('width', x1 - x0); svg.setAttribute('height', y1 - y0);
  const css = [...document.styleSheets[0].cssRules].map(r => r.cssText).filter(t => /^\.(e|n)[\s.:{,]/.test(t)).join('\n')
    .replace(/var\(--accent\)/g, '#E41A1C').replace(/var\(--ring\)/g, '#FF8C00');
  const st = document.createElementNS(NS, 'style'); st.textContent = css + '\ntext{font-family:"DejaVu Sans",Arial,sans-serif}';
  svg.insertBefore(st, svg.firstChild);
  const bg = document.createElementNS(NS, 'rect'); bg.setAttribute('x', x0); bg.setAttribute('y', y0); bg.setAttribute('width', x1 - x0); bg.setAttribute('height', y1 - y0); bg.setAttribute('fill', '#fff');
  svg.insertBefore(bg, st.nextSibling);
  const T = (x, y, txt, size, extra) => { const t = document.createElementNS(NS, 'text'); t.setAttribute('x', x); t.setAttribute('y', y);
    t.setAttribute('font-size', size); Object.entries(extra || {}).forEach(([k, v]) => t.setAttribute(k, v)); t.textContent = txt; svg.appendChild(t); return t; };
  const cx = (x0 + L + x1) / 2;
  T(cx, y0 + 26, $('tt').textContent, 18, {'text-anchor': 'middle', 'font-weight': '600'});
  T(cx, y0 + 46, $('ts').textContent, 11, {'text-anchor': 'middle', fill: '#555'});
  // region legend
  let ly = y0 + 80; const lx = x0 + 14;
  T(lx, ly, 'GPCR region', 13, {'font-weight': '600'}); ly += 8;
  $('legR').querySelectorAll('.li').forEach(li => {
    const sw = li.querySelector('.sw'); ly += 18;
    if(sw){ const r = document.createElementNS(NS, 'rect'); r.setAttribute('x', lx); r.setAttribute('y', ly - 10); r.setAttribute('width', 22); r.setAttribute('height', 11);
      r.setAttribute('fill', sw.style.background); r.setAttribute('stroke', '#444'); svg.appendChild(r); }
    else { const g = li.querySelector('svg').cloneNode(true); g.setAttribute('x', lx); g.setAttribute('y', ly - 11); svg.appendChild(g); }
    T(lx + 30, ly, li.textContent.trim(), 11);
  });
  // weight legend
  ly += 34; T(lx, ly, D.weight_by === 'occupancy' ? 'Occupancy' : 'Contact weight', 13, {'font-weight': '600'});
  [wmin, (wmin + wmax) / 2, wmax].forEach(w => { ly += 20; const l = document.createElementNS(NS, 'line');
    l.setAttribute('x1', lx); l.setAttribute('x2', lx + 36); l.setAttribute('y1', ly - 4); l.setAttribute('y2', ly - 4);
    l.setAttribute('stroke', '#888'); l.setAttribute('stroke-opacity', '.8'); l.setAttribute('stroke-width', scaleW(w)); l.setAttribute('stroke-linecap', 'round'); svg.appendChild(l);
    T(lx + 46, ly, w.toFixed(wmax <= 1.5 ? 2 : 1), 11); });
  return '<?xml version="1.0" encoding="UTF-8"?>\n' + new XMLSerializer().serializeToString(svg);
}
window.exportSVG = exportSVG;

// ---------- zoom / pan ----------
function setVB(){ $('svg').setAttribute('viewBox', `${vb.x} ${vb.y} ${vb.w} ${vb.h}`); }
function fit(){
  const xs = D.nodes.map(n => n.px), ys = D.nodes.map(n => n.py), m = NODE_R * 3;
  const x0 = Math.min(...xs) - m, x1 = Math.max(...xs) + m, y0 = Math.min(...ys) - m - 40, y1 = Math.max(...ys) + m;
  const r = $('svg').getBoundingClientRect(), W = Math.max(r.width, 200), H = Math.max(r.height - 26, 200);
  const L = W > 700 ? 150 : 0, Wu = W - L - 40;            // keep clear of the legends (left) and zoom (right)
  const s = Math.max((x1 - x0) / Wu, (y1 - y0) / H);
  const w = W * s, h = H * s; vb = {x: x0 - (L + (Wu - (x1 - x0) / s) / 2) * s, y: (y0 + y1) / 2 - h / 2, w, h}; view0 = {x: x0 - 220, y: y0, w: x1 - x0 + 220, h: y1 - y0}; setVB();
}
function zoomAt(k, cx, cy){ if(!vb) return; userZoomed = true; vb = {x: cx - (cx - vb.x) * k, y: cy - (cy - vb.y) * k, w: vb.w * k, h: vb.h * k}; setVB(); }
function centerOn(id){ const n = byId[id]; if(!n || !vb) return; userZoomed = true; vb.x = n.px - vb.w / 2; vb.y = n.py - vb.h / 2; setVB(); }
$('svg').addEventListener('wheel', ev => { ev.preventDefault(); if(!vb) return; const r = $('svg').getBoundingClientRect();
  zoomAt(ev.deltaY > 0 ? 1.15 : 1 / 1.15, vb.x + (ev.clientX - r.left) / r.width * vb.w, vb.y + (ev.clientY - r.top) / r.height * vb.h); }, {passive: false});
$('svg').addEventListener('mousedown', ev => { if(!vb) return; drag = {x: ev.clientX, y: ev.clientY, vx: vb.x, vy: vb.y}; $('svg').style.cursor = 'grabbing'; });
window.addEventListener('mouseup', () => { drag = null; $('svg').style.cursor = 'grab'; });
window.addEventListener('mousemove', ev => { if(!drag) return; const r = $('svg').getBoundingClientRect();
  vb.x = drag.vx - (ev.clientX - drag.x) / r.width * vb.w; vb.y = drag.vy - (ev.clientY - drag.y) / r.height * vb.h; userZoomed = true; setVB(); });
$('zin').onclick = () => vb && zoomAt(1 / 1.3, vb.x + vb.w / 2, vb.y + vb.h / 2);
$('zout').onclick = () => vb && zoomAt(1.3, vb.x + vb.w / 2, vb.y + vb.h / 2);
$('zfit').onclick = () => { if(D){ userZoomed = false; fit(); } };
window.addEventListener('resize', () => D && !userZoomed && fit());

// ---------- MD trajectory & contact timelines ----------
let TR = null, TL = null, playing = false;
function tTime(i){ return TR ? (+$('t0').value || 0) + i * (+$('dt').value || 1) : 0; }
function setTrajectory(t){
  TR = t && t.n ? t : null;
  const has = !!(TR && TR.n > 1);
  ['bplay', 'fsl', 'btl'].forEach(i => $(i).disabled = !has);
  if(TR){ $('dt').value = TR.dt; $('t0').value = TR.t0; }
  const f = $('f_traj'); f.textContent = TR && TR.file ? TR.file.split(/[\\/]/).pop() : 'DCD · XTC · TRR'; f.classList.toggle('set', !!(TR && TR.file));
  $('tinfo').textContent = !TR ? 'Open a structure first.' : has ? `${TR.model}: ${TR.n} frames · ${tTime(0).toFixed(1)}–${tTime(TR.n - 1).toFixed(1)} ns` : 'No trajectory: the structure has one frame.';
  $('fsl').max = has ? TR.n - 1 : 0;
  if(TR) setFrame(TR.current);
}
function setFrame(cid){
  if(!TR || cid == null) return; TR.current = cid;
  const i = Math.max(0, TR.ids.indexOf(cid)); $('fsl').value = i;
  $('fval').textContent = `fr ${cid} · ${tTime(i).toFixed(1)} ns`;
  if(playing && cid === TR.ids[TR.ids.length - 1]){ playing = false; $('bplay').textContent = '▶'; }
  if(TL) drawCursor();
}
function goFrame(cid){ if(!TR) return; setFrame(cid); send(`coordset ${TR.model} ${cid}`); }
$('btraj').onclick = () => send('sensenet browse trajectory');
['dt', 't0'].forEach(i => $(i).onchange = () => { send(`sensenet trajectory nsPerFrame ${+$('dt').value || 1} startNs ${+$('t0').value || 0}`); });
$('fsl').oninput = () => { const i = +$('fsl').value; $('fval').textContent = `fr ${TR.ids[i]} · ${tTime(i).toFixed(1)} ns`; };
$('fsl').onchange = () => goFrame(TR.ids[+$('fsl').value]);
$('bplay').onclick = () => { if(!TR) return; playing = !playing; $('bplay').textContent = playing ? '■' : '▶';
  send(playing ? `coordset ${TR.model} ${TR.current || TR.ids[0]},${TR.ids[TR.ids.length - 1]}` : `coordset stop ${TR.model}`); };
$('btl').onclick = () => {
  if(!D){ status('Load a network first.', true); return; }
  const o = ` cutoff ${+$('cut').value || 4.5} step ${Math.max(1, +$('tstep').value | 0)}`;
  let cmd;
  if(sel.length === 2) cmd = `sensenet timeline ${sel[0]} ${sel[1]}`;
  else if(sel.length === 1) cmd = `sensenet timeline ${sel[0]}`;
  else if(pathNow) cmd = 'sensenet timeline path';
  else { status('Select one or two residues, or find a path, then press "Contacts over time".', true); return; }
  status('Computing the contact timeline over the trajectory… (see the Log)');
  SENT.push(cmd + o); if(!TEST) window.location.href = 'cxcmd:' + encodeURIComponent(cmd + o);
};
$('tlx').onclick = () => { TL = null; tlLayout(false); };
$('tlcsv').onclick = () => send('sensenet savetimeline');

function heat(d, c){ // colour of a cell: in contact (teal, darker = closer) or apart (grey → white)
  if(d == null) return '#ffffff';
  if(d <= c){ const k = Math.max(0, Math.min(1, d / c)); return `rgb(${Math.round(20 + 40 * k)},${Math.round(120 + 72 * k)},${Math.round(125 + 71 * k)})`; }
  const k = Math.max(0, Math.min(1, (d - c) / (2.5 * c))); const g = Math.round(222 + 31 * k); return `rgb(${g},${g},${g + 2})`;
}
function tlLayout(open){ // the map shrinks above the timeline panel
  $('tl').style.display = open ? 'block' : 'none';
  $('svg').style.height = open ? 'calc(100% - 284px)' : '100%';
  $('legW').style.bottom = open ? '292px' : '34px';
  if(D && !userZoomed) fit();
}
function showTimeline(data){
  TL = data; tlLayout(true);
  $('tlt').textContent = data.title;
  $('tls').textContent = `contact = min heavy-atom distance ≤ ${data.cutoff} Å · ${data.ids.length} frames · click to jump to a frame` + (data.rows.length > 1 ? ' · click a row: atom contacts in 3D' : '');
  drawTimeline(); status(`Timeline: ${data.rows.length} contact${data.rows.length > 1 ? 's' : ''} over ${data.t[0]}–${data.t[data.t.length - 1]} ns.`);
}
function drawTimeline(){
  const svg = $('tlsvg'), W = svg.clientWidth || 900, H = 222, d = TL, n = d.t.length;
  const one = d.rows.length === 1, L = one ? 52 : 118, R = 150, T = 10, B = 34, pw = W - L - R, ph = H - T - B;
  const X = i => L + (n > 1 ? i / (n - 1) : 0) * pw;
  let h = `<rect x="0" y="0" width="${W}" height="${H}" fill="#fff"/>`;
  const ticks = 6; for(let k = 0; k <= ticks; k++){ const i = Math.round(k * (n - 1) / ticks);
    h += `<line x1="${X(i)}" y1="${T + ph}" x2="${X(i)}" y2="${T + ph + 4}" stroke="#999"/><text x="${X(i)}" y="${T + ph + 15}" font-size="10" text-anchor="middle" fill="#555">${d.t[i].toFixed(d.t[n - 1] < 20 ? 1 : 0)}</text>`; }
  h += `<text x="${L + pw / 2}" y="${H - 3}" font-size="10" text-anchor="middle" fill="#777">time (ns)</text>`;
  if(one){
    const r = d.rows[0], vals = r.d.filter(v => v != null), ymax = Math.max(d.cutoff * 1.6, ...vals) * 1.05;
    const Y = v => T + ph - v / ymax * ph;
    h += `<rect x="${L}" y="${Y(d.cutoff)}" width="${pw}" height="${T + ph - Y(d.cutoff)}" fill="#32c0c4" opacity=".12"/>`;
    const yst = ymax > 16 ? 5 : ymax > 8 ? 2 : 1;
    for(let v = 0; v <= ymax + 1e-9; v += yst){ h += `<line x1="${L}" y1="${Y(v)}" x2="${L + pw}" y2="${Y(v)}" stroke="#eee"/><text x="${L - 5}" y="${Y(v) + 3}" font-size="10" text-anchor="end" fill="#555">${v}</text>`; }
    h += `<text x="${L + pw + 6}" y="${Y(d.cutoff) + 3}" font-size="10" fill="#1a9da1">${d.cutoff} Å</text>`;
    h += `<text x="${L + pw + 6}" y="${T + 12}" font-size="10.5" fill="#333"><tspan font-weight="700">${r.pct.toFixed(0)}%</tspan> in contact</text>`;
    h += `<text x="${L + pw + 6}" y="${T + 26}" font-size="10.5" fill="#333">first: ${r.first == null ? 'never' : (+r.first).toFixed(1) + ' ns'}</text>`;
    h += `<text x="${L + pw + 6}" y="${T + 40}" font-size="10.5" fill="#333">longest: ${(+r.longest).toFixed(1)} ns</text>`;
    h += `<text x="${L + pw + 6}" y="${T + 54}" font-size="10.5" fill="#333">mean: ${r.mean == null ? '–' : r.mean.toFixed(2)} Å</text>`;
    h += `<text transform="translate(12,${T + ph / 2}) rotate(-90)" font-size="10" text-anchor="middle" fill="#777">min distance (Å)</text>`;
    h += `<line x1="${L}" y1="${Y(d.cutoff)}" x2="${L + pw}" y2="${Y(d.cutoff)}" stroke="#32c0c4" stroke-dasharray="5 3" stroke-width="1.4"/>`;
    let pts = ''; r.d.forEach((v, i) => { if(v != null) pts += `${X(i).toFixed(1)},${Y(v).toFixed(1)} `; });
    h += `<polyline points="${pts}" fill="none" stroke="#1d1d1f" stroke-width="1.3" stroke-linejoin="round"/>`;
    r.d.forEach((v, i) => { if(v != null && v <= d.cutoff && n <= 400) h += `<circle cx="${X(i).toFixed(1)}" cy="${Y(v).toFixed(1)}" r="1.8" fill="#32c0c4"/>`; });
  } else {
    const rh = Math.min(22, ph / d.rows.length), bins = Math.min(n, Math.max(1, Math.floor(pw / 2))), bw = pw / bins;
    d.rows.forEach((r, k) => { const y = T + k * rh;
      h += `<g class="tlrow" data-k="${k}" style="cursor:pointer"><text x="${L - 6}" y="${y + rh / 2 + 3.5}" font-size="${Math.min(11, rh - 2)}" text-anchor="end" fill="#1d1d1f" font-weight="600">${r.label}</text>`;
      for(let b = 0; b < bins; b++){ const i0 = Math.floor(b * n / bins), i1 = Math.max(i0 + 1, Math.floor((b + 1) * n / bins));
        let s = 0, c = 0; for(let i = i0; i < i1; i++) if(r.d[i] != null){ s += r.d[i]; c++; }
        h += `<rect x="${(L + b * bw).toFixed(2)}" y="${y + 1}" width="${(bw + .4).toFixed(2)}" height="${rh - 2}" fill="${heat(c ? s / c : null, d.cutoff)}"/>`; }
      h += `<text x="${L + pw + 8}" y="${y + rh / 2 + 3.5}" font-size="${Math.min(10.5, rh - 2)}" fill="#333"><tspan font-weight="700">${r.pct.toFixed(0)}%</tspan> · ${r.first == null ? 'never' : 'from ' + (+r.first).toFixed(1) + ' ns'}</text></g>`; });
    h += `<text x="${L + pw + 8}" y="${H - 3}" font-size="9.5" fill="#777">% in contact · first</text>`;
    const ly = T + d.rows.length * rh + 6;
    if(ly + 12 < T + ph) h += `<rect x="${L}" y="${ly}" width="10" height="9" fill="${heat(d.cutoff * .5, d.cutoff)}"/><text x="${L + 14}" y="${ly + 8}" font-size="9.5" fill="#555">in contact</text><rect x="${L + 80}" y="${ly}" width="10" height="9" fill="${heat(d.cutoff * 2, d.cutoff)}" stroke="#ccc"/><text x="${L + 94}" y="${ly + 8}" font-size="9.5" fill="#555">apart</text>`;
  }
  h += `<line id="tlcur" x1="0" y1="${T}" x2="0" y2="${T + ph}" stroke="#E41A1C" stroke-width="1.6" style="display:none"/>`;
  svg.innerHTML = h; TL._X = X; TL._L = L; TL._pw = pw;
  svg.querySelectorAll('.tlrow').forEach(g => g.addEventListener('click', ev => { ev.stopPropagation(); const r = d.rows[+g.dataset.k];
    send(`sensenet contacts ${r.u} ${r.v}`); jumpAt(ev); }));
  drawCursor();
}
function drawCursor(){
  const c = $('tlcur'); if(!c || !TL || !TR) return; const i = TL.ids.indexOf(TR.current);
  if(i < 0){ c.style.display = 'none'; return; } const x = TL._X(i); c.setAttribute('x1', x); c.setAttribute('x2', x); c.style.display = '';
}
function jumpAt(ev){ if(!TL) return; const r = $('tlsvg').getBoundingClientRect(), x = ev.clientX - r.left;
  if(x < TL._L - 2 || x > TL._L + TL._pw + 2) return; const n = TL.ids.length;
  const i = Math.max(0, Math.min(n - 1, Math.round((x - TL._L) / TL._pw * (n - 1)))); goFrame(TL.ids[i]); }
$('tlsvg').addEventListener('click', jumpAt);
$('tlsvg').addEventListener('mousemove', ev => { if(!TL) return; const r = $('tlsvg').getBoundingClientRect(), x = ev.clientX - r.left, n = TL.ids.length;
  if(x < TL._L || x > TL._L + TL._pw){ $('tip').style.display = 'none'; return; }
  const i = Math.round((x - TL._L) / TL._pw * (n - 1)); const row = TL.rows.length === 1 ? TL.rows[0] : null;
  tip(ev, `fr ${TL.ids[i]} · ${TL.t[i]} ns` + (row && row.d[i] != null ? ` · ${row.d[i].toFixed(2)} Å` : '')); });
$('tlsvg').addEventListener('mouseleave', () => $('tip').style.display = 'none');
window.addEventListener('resize', () => TL && drawTimeline());

// ---------- init ----------
setModels(INIT.models, INIT.current);
Object.entries(INIT.files || {}).forEach(([k, v]) => setPath(k, v));
loadNetwork(INIT.network);
setTrajectory(INIT.traj);
window.SENT = SENT; window.clickNode = clickNode; window.DIJKSTRA = dijkstra;
window.setPath = setPath; window.setModels = setModels; window.loadNetwork = loadNetwork; window.setStatus = status;
window.setTrajectory = setTrajectory; window.setFrame = setFrame; window.showTimeline = showTimeline;
</script></body></html>
"""


# ------------------------------------------------------------
# ChimeraX part
# ------------------------------------------------------------

def _residue_index(structure):
    """(chain, number, icode) -> list of residues (a number can occur twice, e.g. receptor 28-36
    and peptide 1-36 in one chain); ("*", number, icode) ignores the chain."""
    idx = {}
    for r in structure.residues:
        ch, ic = (r.chain_id or "").strip(), (r.insertion_code or "").strip()
        idx.setdefault((ch, r.number, ic), []).append(r)
        idx.setdefault(("*", r.number, ic), []).append(r)
    return idx


def _node_residue(name, idx, wildcard=True, number=None):
    """Structure residue of a network node. number = the PDB residue number to use (UniProt number
    when the PDB is UniProt-numbered); default = the number in the node name. The chain-less
    fallback is used only when the node has no chain or the network uses a single chain label
    (e.g. 'A/' vs chain 'R' in the PDB); otherwise a peptide chain 'B/' would land on the receptor.
    Among several residues with that number the one with the same amino acid is taken."""
    m = RES_NODE.match(name)
    ch, ic = m.group("ch").strip(), m.group("ic").strip()
    num = int(m.group("ri")) if number is None else number
    cands = idx.get((ch, num, ic))
    if not cands and (not ch or wildcard):
        cands = idx.get(("*", num, ic))
    if not cands:
        return None
    aa = THREE_TO_ONE.get(m.group("rn").upper())
    same = [r for r in cands if THREE_TO_ONE.get(r.name.upper()) == aa]
    return (same or cands)[0]


def _map_residues(names, idx, wild, node_rows, numbering="auto"):
    """node -> residue with the numbering that fits the structure: 'network' (resid = number in
    the node name) or 'uniprot' (resid = UNIPROT_ID of the node table). Returns (res_of, used, scores)."""
    def ok(n, r):
        return r is not None and THREE_TO_ONE.get(RES_NODE.match(n).group("rn").upper()) == THREE_TO_ONE.get(r.name.upper())
    maps = {"network": {n: _node_residue(n, idx, wild) for n in names}}
    uni = {n: _to_int((node_rows.get(n) or {}).get("UNIPROT_ID")) for n in names}
    if any(v is not None for v in uni.values()):
        maps["uniprot"] = {n: (_node_residue(n, idx, wild, uni[n]) if uni[n] is not None else None) for n in names}
    scores = {k: sum(ok(n, r) for n, r in m.items()) for k, m in maps.items()}
    if numbering == "auto" or numbering not in maps:
        used = max(scores, key=scores.get)
    else:
        used = numbering
    res_of = dict(maps[used])
    if used == "uniprot":                 # fix single wrong numbers (hand-edited 'correct numbers')
        good = sorted((int(RES_NODE.match(n).group("ri")), uni[n] - int(RES_NODE.match(n).group("ri")))
                      for n, r in res_of.items() if ok(n, r) and uni[n] is not None)
        if good:
            import bisect
            keys = [k for k, _ in good]
            for n, r in list(res_of.items()):
                if ok(n, r):
                    continue
                ri = int(RES_NODE.match(n).group("ri"))
                i = bisect.bisect_left(keys, ri)
                offs = []
                for j in (i - 1, i, i - 2, i + 1):
                    if 0 <= j < len(good) and good[j][1] not in offs:
                        offs.append(good[j][1])
                for off in offs:
                    cand = _node_residue(n, idx, wild, ri + off)
                    if ok(n, cand):
                        res_of[n] = cand
                        if node_rows.get(n) is not None:
                            node_rows[n]["UNIPROT_ID"] = str(ri + off)      # label follows the fix
                        break
        scores["uniprot (fixed)"] = sum(ok(n, r) for n, r in res_of.items())
    return res_of, used, scores


def _ca(r):
    a = r.find_atom("CA")
    if a is None and len(r.atoms):
        a = r.atoms[0]
    return a


def _anchor(r):
    """Atom where network cylinders start: CB by default (Gly / missing → CA)."""
    name = _STATE.get("anchor") or _DRAW.get("anchor", "CB")
    a = r.find_atom(name) if name != "CA" else None
    return a if a is not None else _ca(r)


def _group(structure, name, reset=True):
    old = structure.pbg_map.get(name)
    if old is not None and reset:
        structure.session.models.close([old])
    pbg = structure.pseudobond_group(name, create_type="normal")
    pbg.dashes = 0
    return pbg


def _close_groups(structure, names):
    for g in names:
        pbg = structure.pbg_map.get(g)
        if pbg is not None:
            structure.session.models.close([pbg])


def _map_alive(tool):
    return tool is not None and not getattr(tool, "_dead", False)


def _need_state(session):
    from chimerax.core.errors import UserError
    if "structure" not in _STATE:
        raise UserError("sensenet: run 'sensenet open <edge.csv> ...' first")
    s = _STATE["structure"]
    if s.deleted:
        _STATE.clear()
        raise UserError("sensenet: the structure was closed — run 'sensenet open' again")
    return s


def _resolve(session, token):
    names = {n for n, r in _STATE["res_of"].items() if r is not None}
    n = resolve_token(token, _STATE["nodes"], names)
    if n is None:
        from chimerax.core.errors import UserError
        raise UserError(f"sensenet: residue '{token}' not found in the network/structure")
    return n


def _show_sticks(residues, rgba):
    import numpy as np
    from chimerax.atomic import Atom, Residues
    atoms = Residues(list(residues)).atoms
    atoms = atoms[atoms.element_names != "H"]
    side = atoms[np.array([nm not in BACKBONE for nm in atoms.names], dtype=bool)]
    _STATE.setdefault("shown_res", set()).update(residues)
    if len(side):
        side.displays = True
        side.draw_modes = Atom.STICK_STYLE
        side.colors = np.tile(np.array(rgba, dtype=np.uint8), (len(side), 1))
    return side


def _clear_drawn(session, s):
    """One view at a time: remove what the previous pick / contacts / path drew
    (path, atom contacts, labels, side chains shown by sensenet) and show the network again."""
    from chimerax.atomic import Residues
    from chimerax.core.commands import run
    _close_groups(s, (GROUP_PATH, GROUP_CONTACTS, GROUP_PAIR))
    run(session, "label delete residues", log=False)
    shown = [r for r in _STATE.pop("shown_res", set()) if not getattr(r, "deleted", False)]
    if shown:
        Residues(shown).atoms.displays = False
    session.selection.clear()
    net = s.pbg_map.get(GROUP_NET)
    if net is not None:
        net.display = True


def _atom_pairs(ru, rv, cutoff, nearest=False):
    """Atom-atom contacts between two residues: network atom edges first, else distance."""
    import numpy as np
    pairs = []
    for x, y in _STATE.get("atom_edges", []):
        mx, my = ATOM_NODE.match(x), ATOM_NODE.match(y)
        net = _STATE.get("by_net_number", {})
        rx, ry = net.get(int(mx.group("ri"))), net.get(int(my.group("ri")))
        if rx is None or ry is None or rx is ry or {id(rx), id(ry)} != {id(ru), id(rv)}:
            continue
        a1, a2 = rx.find_atom(mx.group("at")), ry.find_atom(my.group("at"))
        if a1 is not None and a2 is not None:
            pairs.append((a1, a2) if rx is ru else (a2, a1))
    source = "network"
    if not pairs:
        source = "distance"
        hu = [a for a in ru.atoms if a.element.name != "H"]
        hv = [a for a in rv.atoms if a.element.name != "H"]
        if hu and hv:
            cu = np.array([a.scene_coord for a in hu], dtype=float)
            cv = np.array([a.scene_coord for a in hv], dtype=float)
            d = np.linalg.norm(cu[:, None] - cv[None], axis=-1)
            pairs = [(hu[i], hv[j]) for i, j in zip(*np.where(d <= cutoff))]
            if not pairs and nearest:            # one frame vs MD average: show the closest pair
                i, j = np.unravel_index(np.argmin(d), d.shape)
                pairs, source = [(hu[i], hv[j])], "nearest"
    return pairs, source


def _label(session, structure, residue_nodes):
    from chimerax.core.commands import run
    for n in residue_nodes:
        r = _STATE["res_of"][n]
        txt = node_label(n, _STATE["nodes"]).replace(" ", "")
        a = _ca(r)
        serial = getattr(a, "serial_number", None) if a is not None else None
        if serial:      # exact residue even when a number occurs twice in one chain
            spec = f"#{structure.id_string}@@serial_number={serial}"
        else:
            ch = f"/{r.chain_id}" if (r.chain_id or "").strip() else ""
            spec = f"#{structure.id_string}{ch}:{r.number}"
        run(session, f'label {spec} residues text "{txt}" height 1.0', log=False)


def _select_and_view(session, residues):
    from chimerax.atomic import Residues
    from chimerax.core.commands import run
    session.selection.clear()
    Residues(list(residues)).atoms.selected = True
    run(session, "view sel", log=False)


def _remove_all_networks(session):
    """Remove every sensenet drawing on every open structure (also ones left by an earlier
    load of the script, which _STATE no longer knows about), plus labels and sticks."""
    from chimerax.atomic import all_atomic_structures
    from chimerax.core.commands import run
    s = _loaded()
    if s is not None:
        _clear_drawn(session, s)          # side chains / labels shown for the old network
    for m in all_atomic_structures(session):
        if not m.deleted:
            _close_groups(m, (GROUP_NET, GROUP_PATH, GROUP_CONTACTS, GROUP_PAIR))
    run(session, "label delete residues", log=False)


def sensenet_open(session, edges, nodes=None, graphml=None, structure=None, min_weight=0.0,
                  min_radius=0.05, max_radius=0.45, color=None, regions=False, numbering="auto",
                  anchor="CB", contact_radius=0.12, weight_by="weight"):
    from chimerax.atomic import all_atomic_structures
    from chimerax.core.errors import UserError
    if structure is None:
        structs = all_atomic_structures(session)
        if not structs:
            raise UserError("sensenet: open the structure first")
        structure = structs[0]
    _remove_all_networks(session)        # one network at a time: new file, weight ↔ occupancy, other model

    edge_list, atom_edges = read_edges(edges, min_weight, weight_by)
    if not edge_list:
        raise UserError(f"sensenet: no residue-residue edges in {edges} "
                        f"(needs columns 'sen/source name', 'sen/target name', 'sen/weight')")
    node_rows = read_nodes(nodes)
    if graphml:
        atom_edges = atom_edges + read_graphml_atom_edges(graphml)
    idx = _residue_index(structure)
    names = {n for u, v, _ in edge_list for n in (u, v)}
    net_chains = {RES_NODE.match(n).group("ch").strip() for n in names}   # "" counts as a label
    wild = len(net_chains) <= 1
    res_of, used, scores = _map_residues(names, idx, wild, node_rows, numbering)
    missing = sorted(n for n, r in res_of.items() if r is None)
    if weight_by == "occupancy" and not any(w != 1.0 for _, _, w in edge_list):
        session.logger.warning("sensenet: no 'sen/avg. occurrence' column with values — check the edge table")
    wrong = sorted(n for n, r in res_of.items() if r is not None and
                   THREE_TO_ONE.get(RES_NODE.match(n).group("rn").upper()) != THREE_TO_ONE.get(r.name.upper()))

    _DRAW["anchor"] = anchor                      # used by _anchor() while drawing
    pbg = _group(structure, GROUP_NET)
    rgba = color.uint8x4() if color is not None else (140, 140, 140, 255)
    ws = [w for _, _, w in edge_list]
    lo, hi = min(ws), max(ws)
    drawn = 0
    for u, v, w in edge_list:
        ru, rv = res_of.get(u), res_of.get(v)
        au = _anchor(ru) if ru is not None else None
        av = _anchor(rv) if rv is not None else None
        if au is None or av is None:
            continue
        pb = pbg.new_pseudobond(au, av)
        pb.color = rgba
        pb.radius = min_radius + (w - lo) / max(hi - lo, 1e-9) * (max_radius - min_radius)
        drawn += 1

    if regions and node_rows:
        import numpy as np
        for n, row in node_rows.items():
            r = res_of.get(n)
            reg = node_region(n, node_rows)
            if r is not None and reg in RIBBON_REGIONS:
                h = REGION_COLORS[reg].lstrip("#")
                r.ribbon_color = np.array([int(h[i:i + 2], 16) for i in (0, 2, 4)] + [255], dtype=np.uint8)

    _STATE.clear()
    _STATE.update(structure=structure, edges=edge_list, nodes=node_rows, atom_edges=atom_edges,
                  res_of=res_of, idx=idx, anchor=anchor, contact_radius=contact_radius, numbering_used=used,
                  weight_by=weight_by,
                  by_net_number={int(RES_NODE.match(n).group("ri")): r for n, r in res_of.items() if r is not None and not RES_NODE.match(n).group("ch").strip()})
    session.logger.info("sensenet: residue numbering — " + ", ".join(f"{k} {v}/{len(names)} match" for k, v in scores.items())
                        + f" → using '{used}'" + ("" if "uniprot" in scores else
                        " (give the enriched node table from CELL 2 to match a UniProt-numbered PDB)"))
    session.logger.info(
        f"sensenet: {drawn} contacts drawn on #{structure.id_string} (weights {lo:.1f}–{hi:.1f}; "
        f"{len(atom_edges)} atom-level edges available)")
    if missing:
        session.logger.warning(f"sensenet: {len(missing)} network residues not in the structure "
                               f"(numbering?): {', '.join(missing[:15])}{' ...' if len(missing) > 15 else ''}")
    if wrong:
        session.logger.warning(f"sensenet: {len(wrong)} residues have a different amino acid in the "
                               f"structure — is this the PDB the network was computed on? "
                               f"e.g. {', '.join(wrong[:8])}")
    _GUI["files"] = {"edges": edges, "nodes": nodes or "", "graphml": graphml or ""}
    tool = _gui_tool()
    if tool is not None:
        tool.push_all()


def sensenet_pick(session, residue):
    s = _need_state(session)
    n = _resolve(session, residue)
    r = _STATE["res_of"][n]
    _clear_drawn(session, s)
    _show_sticks([r], STICK_ORANGE)
    _select_and_view(session, [r])
    _label(session, s, [n])
    nb = sorted({(v if u == n else u, w) for u, v, w in _STATE["edges"] if n in (u, v)}, key=lambda x: -x[1])
    reg = node_region(n, _STATE["nodes"])
    session.logger.info(f"sensenet: {node_label(n, _STATE['nodes'])}{f' [{reg}]' if reg else ''} — "
                        f"{len(nb)} contacts: " +
                        ", ".join(f"{node_label(m, _STATE['nodes'])} {w:.1f}" for m, w in nb))


def sensenet_contacts(session, res1, res2, cutoff=5.0):
    import numpy as np
    from chimerax.core.commands import run
    from chimerax.core.errors import UserError
    s = _need_state(session)
    a, b = _resolve(session, res1), _resolve(session, res2)
    if a == b:
        raise UserError("sensenet: pick two different residues")
    ra, rb = _STATE["res_of"][a], _STATE["res_of"][b]
    _clear_drawn(session, s)
    _show_sticks([ra, rb], STICK_ORANGE)
    pairs, source = _atom_pairs(ra, rb, cutoff, nearest=True)
    g = _group(s, GROUP_PAIR)
    for a1, a2 in pairs:
        pb = g.new_pseudobond(a1, a2)
        pb.color, pb.radius = CONTACT_GREY, _STATE.get("contact_radius", 0.12)
        a1.display = a2.display = True
    _select_and_view(session, [ra, rb])
    _label(session, s, [a, b])
    w = {frozenset((u, v)): ww for u, v, ww in _STATE["edges"]}.get(frozenset((a, b)))
    la, lb = node_label(a, _STATE["nodes"]), node_label(b, _STATE["nodes"])
    head = f"sensenet: {la} – {lb}: " + (f"network weight {w:.1f}" if w is not None else "no direct network contact")
    if not pairs:
        session.logger.info(head + f"; no atom pairs within {cutoff} Å")
        return
    dist = lambda p: float(np.linalg.norm(np.asarray(p[0].scene_coord) - np.asarray(p[1].scene_coord)))
    lines = [f"{a1.name}–{a2.name} {dist((a1, a2)):.2f} Å" for a1, a2 in sorted(pairs, key=dist)]
    if source == "nearest":
        session.logger.info(head + f"; nothing within {cutoff} Å in this structure, closest pair: " + lines[0])
        return
    session.logger.info(head + f"; {len(pairs)} atom contacts ({source}): " + ", ".join(lines))


def sensenet_path(session, start, end, mode="strength", atoms=True, cutoff=5.0, color=None,
                  stick_color=None, radius=0.35, hide_network=False, labels=True, contacts="closest",
                  min_weight=0.0):
    from chimerax.core.errors import UserError
    s = _need_state(session)
    nodes, edges, res_of = _STATE["nodes"], _STATE["edges"], _STATE["res_of"]
    a, b = _resolve(session, start), _resolve(session, end)
    if a == b:
        raise UserError("sensenet: start and end are the same residue")
    usable = [(u, v, w) for u, v, w in edges if res_of.get(u) is not None and res_of.get(v) is not None
              and w >= min_weight]
    path = shortest_path(usable, a, b, mode)
    if path is None:
        raise UserError(f"sensenet: {start} and {end} are not connected in the network")
    weight = {frozenset((u, v)): w for u, v, w in usable}
    steps = list(zip(path[:-1], path[1:]))
    wsum = sum(weight[frozenset(p)] for p in steps)
    session.logger.info(f"sensenet path ({mode}, {len(steps)} contacts, sum weight {wsum:.1f}): "
                        + " → ".join(node_label(n, nodes) for n in path))

    red = color.uint8x4() if color is not None else PATH_RED
    stick = stick_color.uint8x4() if stick_color is not None else STICK_ORANGE
    _clear_drawn(session, s)
    pbg = _group(s, GROUP_PATH)
    for u, v in steps:
        pb = pbg.new_pseudobond(_anchor(res_of[u]), _anchor(res_of[v]))
        pb.color, pb.radius = red, radius
    _show_sticks([res_of[n] for n in path], stick)

    if atoms:
        cg = _group(s, GROUP_CONTACTS)
        n_drawn, sources = 0, set()
        for u, v in steps:
            pairs, src = _atom_pairs(res_of[u], res_of[v], cutoff, nearest=True)
            if contacts == "closest" and len(pairs) > 1:      # one line per step: clean figure
                import numpy as np
                pairs = [min(pairs, key=lambda p: float(np.linalg.norm(np.asarray(p[0].scene_coord) - np.asarray(p[1].scene_coord))))]
            sources.add(src if pairs else "none")
            for a1, a2 in pairs:
                pb = cg.new_pseudobond(a1, a2)
                pb.color, pb.radius = CONTACT_GREY, _STATE.get("contact_radius", 0.12)
                a1.display = a2.display = True
                n_drawn += 1
        session.logger.info(f"sensenet: {n_drawn} atom-atom contacts along the path "
                            f"(source: {', '.join(sorted(sources))})")
    else:
        _close_groups(s, (GROUP_CONTACTS,))

    net = s.pbg_map.get(GROUP_NET)
    if net is not None:
        net.display = not hide_network
    if labels:
        from chimerax.core.commands import run
        run(session, "label delete residues", log=False)
        _label(session, s, [path[0], path[-1]])
    _STATE["last_path"] = path
    tool = _gui_tool()
    if tool is not None:
        tool.highlight_path(path)


def sensenet_reset(session):
    s = _need_state(session)
    _clear_drawn(session, s)


def sensenet_clear(session):
    if "structure" not in _STATE:
        return
    s = _STATE["structure"]
    if not s.deleted:
        _close_groups(s, (GROUP_NET, GROUP_PATH, GROUP_CONTACTS, GROUP_PAIR))
    from chimerax.core.commands import run
    run(session, "label delete residues", log=False)
    _STATE.clear()
    tool = _gui_tool()
    if tool is not None:
        tool.push_all()



# ------------------------------------------------------------
# MD trajectories (DCD / XTC / TRR …): load onto the structure, contact timelines
# ------------------------------------------------------------
# SenseNet tables hold only averages over the run (weight, occurrence): no per-frame data.
# These commands recompute, frame by frame, the minimum heavy-atom distance of the network
# contacts on the trajectory loaded in ChimeraX → when each contact forms / breaks.

_TRAJ = {"ns_per_frame": 1.0, "start_ns": 0.0, "file": "", "last": None}


def _frame_ids(s):
    return [int(i) for i in s.coordset_ids]


def _heavy(r):
    import numpy as np
    at = r.atoms
    return at[np.array([e != "H" for e in at.element_names], dtype=bool)]


def _distance_series(s, pairs, step=1):
    """Min heavy-atom distance (Å) of each residue pair, for every step-th coordinate set.
    pairs = [(Residue, Residue)]. Returns (frame_ids, [[d per frame] per pair])."""
    import numpy as np
    ids = _frame_ids(s)[::max(1, int(step))]
    sets = [(_heavy(ra), _heavy(rb)) for ra, rb in pairs]
    out = [[] for _ in pairs]
    orig = s.active_coordset_id
    s.active_coordset_change_notify = False      # no redraw / triggers while looping
    try:
        for cid in ids:
            s.active_coordset_id = cid
            for k, (aa, bb) in enumerate(sets):
                if not len(aa) or not len(bb):
                    out[k].append(None)
                    continue
                xa, xb = np.asarray(aa.coords), np.asarray(bb.coords)
                d = np.sqrt(((xa[:, None, :] - xb[None, :, :]) ** 2).sum(-1)).min()
                out[k].append(round(float(d), 2))
    finally:
        s.active_coordset_id = orig
        s.active_coordset_change_notify = True
    return ids, out


def _traj_payload(s):
    if s is None:
        return None
    ids = _frame_ids(s)
    return {"model": f"#{s.id_string}", "ids": ids, "n": len(ids), "file": _TRAJ.get("file", ""),
            "dt": _TRAJ["ns_per_frame"], "t0": _TRAJ["start_ns"],
            "current": int(s.active_coordset_id) if ids else None}


def sensenet_trajectory(session, file=None, structure=None, ns_per_frame=None, start_ns=None):
    """Load an MD trajectory (DCD, XTC, TRR, …) onto the network structure
    (= ChimeraX 'open traj structureModel #N'). Without a file: only set the time scale."""
    from chimerax.core.commands import run
    from chimerax.core.errors import UserError
    s = structure or _loaded()
    if s is None:
        from chimerax.atomic import all_atomic_structures
        ms = all_atomic_structures(session)
        if not ms:
            raise UserError("sensenet: open the structure (topology PDB) first")
        s = ms[0]
    if ns_per_frame is not None:
        if ns_per_frame <= 0:
            raise UserError("sensenet: nsPerFrame must be > 0")
        _TRAJ["ns_per_frame"] = float(ns_per_frame)
    if start_ns is not None:
        _TRAJ["start_ns"] = float(start_ns)
    if file:
        n_atoms = len(s.atoms)
        try:
            run(session, f'open "{file}" structureModel #{s.id_string}')
        except Exception as e:
            raise UserError(f"sensenet: could not read {file} onto #{s.id_string} ({e}). The trajectory "
                            f"must have the same atoms, in the same order, as the structure "
                            f"({n_atoms} atoms): use the PDB/PSF written from the same system "
                            f"(e.g. a protein-only PDB for a protein-only DCD).")
        _TRAJ["file"] = file
    ids = _frame_ids(s)
    span = (len(ids) - 1) * _TRAJ["ns_per_frame"]
    session.logger.info(f"sensenet: #{s.id_string} has {len(ids)} frames"
                        + (f" ({_TRAJ['start_ns']:g}–{_TRAJ['start_ns'] + span:g} ns at "
                           f"{_TRAJ['ns_per_frame']:g} ns/frame)" if len(ids) > 1 else
                           " — load a trajectory: sensenet trajectory file.dcd"))
    _watch_frames(session)
    tool = _gui_tool()
    if tool is not None:
        tool.js(f"setTrajectory({json.dumps(_traj_payload(s))})")


def _watch_frames(session):
    """Keep the GUI time cursor on the frame shown in 3D (coordset play, slider, …)."""
    if _GUI.get("frame_handler"):
        return
    try:
        from chimerax.atomic import get_triggers
    except Exception:
        return

    def changed(trig_name, changes):
        try:
            if "active_coordset changed" not in changes.structure_reasons():
                return
        except Exception:
            return
        s, tool = _loaded(), _gui_tool()
        if s is not None and tool is not None:
            tool.js(f"setFrame({int(s.active_coordset_id)})")
    _GUI["frame_handler"] = get_triggers().add_handler("changes", changed)


def sensenet_timeline(session, res1, res2=None, cutoff=4.5, step=1, save=None):
    """Contact timeline on the loaded trajectory.
        sensenet timeline 6.48 3.40   one pair: distance vs time
        sensenet timeline 6.48        the residue against all its network partners
        sensenet timeline path        every step of the last shortest path"""
    from chimerax.core.errors import UserError
    s = _need_state(session)
    nodes, res_of = _STATE["nodes"], _STATE["res_of"]
    weight = {frozenset((u, v)): w for u, v, w in _STATE["edges"]}
    if res1.lower() == "path":
        path = _STATE.get("last_path")
        if not path:
            raise UserError("sensenet: no shortest path yet (sensenet path A B, or Find path in the GUI)")
        pairs = list(zip(path[:-1], path[1:]))
        title = "Shortest path " + " → ".join(node_label(n, nodes, with_bw=False) for n in (path[0], path[-1]))
        kind = "path"
    elif res2:
        a, b = _resolve(session, res1), _resolve(session, res2)
        if a == b:
            raise UserError("sensenet: pick two different residues")
        pairs, kind = [(a, b)], "pair"
        title = f"{node_label(a, nodes)} – {node_label(b, nodes)}"
    else:
        a = _resolve(session, res1)
        nb = sorted({(v if u == a else u) for u, v, _ in _STATE["edges"] if a in (u, v)},
                    key=lambda m: -weight[frozenset((a, m))])
        pairs, kind = [(a, m) for m in nb if res_of.get(m) is not None], "residue"
        title = f"{node_label(a, nodes)} and its {len(pairs)} network partners"
    pairs = [(u, v) for u, v in pairs if res_of.get(u) is not None and res_of.get(v) is not None]
    if not pairs:
        raise UserError("sensenet: no residue pairs to follow")
    if len(_frame_ids(s)) < 2:
        raise UserError(f"sensenet: #{s.id_string} has a single frame — load a trajectory first "
                        f"(sensenet trajectory file.dcd, or the Trajectory card of the GUI)")
    ids, dists = _distance_series(s, [(res_of[u], res_of[v]) for u, v in pairs], step)
    times = frame_times(len(ids), _TRAJ["ns_per_frame"], _TRAJ["start_ns"], step)
    rows = []
    for (u, v), d in zip(pairs, dists):
        st = contact_stats(d, cutoff, times)
        rows.append({"u": u, "v": v, "label": f"{node_label(u, nodes, with_bw=False)}–{node_label(v, nodes, with_bw=False)}",
                     "w": weight.get(frozenset((u, v))), "d": d, **st})
    data = {"title": title, "kind": kind, "cutoff": cutoff, "ids": ids, "t": [round(t, 4) for t in times],
            "model": f"#{s.id_string}", "step": step, "rows": rows}
    _TRAJ["last"] = data
    session.logger.info(f"sensenet timeline — {title}: {len(ids)} frames, contact = min heavy-atom "
                        f"distance ≤ {cutoff:g} Å")
    for r in rows:
        first = f"{r['first']:g} ns" if r["first"] is not None else "never"
        session.logger.info(f"  {r['label']:<22} in contact {r['pct']:5.1f}% · first {first} · "
                            f"longest {r['longest']:g} ns · mean {r['mean']:.2f} Å"
                            + (f" · network {r['w']:.1f}" if r["w"] is not None else ""))
    if save:
        sensenet_savetimeline(session, save)
    tool = _gui_tool()
    if tool is not None:
        tool.js(f"showTimeline({json.dumps(data)})")
    return data


def sensenet_savetimeline(session, file=None):
    """Write the last timeline as CSV: time, frame, one distance column per contact (+ summary file)."""
    from chimerax.core.errors import UserError
    data = _TRAJ.get("last")
    if not data:
        raise UserError("sensenet: no timeline yet (sensenet timeline …)")
    if not file:
        from Qt.QtWidgets import QFileDialog
        parent = getattr(getattr(session, "ui", None), "main_window", None)
        file, _ = QFileDialog.getSaveFileName(parent, "Save contact timeline", "sensenet_timeline.csv", "CSV (*.csv)")
        if not file:
            return
    if not file.lower().endswith(".csv"):
        file += ".csv"
    with open(file, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["time_ns", "frame"] + [r["label"] for r in data["rows"]])
        for i, (t, cid) in enumerate(zip(data["t"], data["ids"])):
            w.writerow([t, cid] + ["" if r["d"][i] is None else r["d"][i] for r in data["rows"]])
    summ = file[:-4] + "_summary.csv"
    with open(summ, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["contact", "node_u", "node_v", "network_weight", f"pct_frames_le_{data['cutoff']:g}A",
                    "first_contact_ns", "longest_contact_ns", "mean_min_dist_A"])
        for r in data["rows"]:
            w.writerow([r["label"], r["u"], r["v"], "" if r["w"] is None else round(r["w"], 3), round(r["pct"], 1),
                        "" if r["first"] is None else r["first"], r["longest"],
                        "" if r["mean"] is None else round(r["mean"], 2)])
    session.logger.info(f"sensenet: timeline saved → {file} (+ {summ.split('/')[-1]})")


# ------------------------------------------------------------
# GUI (sensenet gui / sensenet map)
# ------------------------------------------------------------

_GUI = {"tool": None, "files": {}}


def _gui_tool():
    t = _GUI.get("tool")
    return t if _map_alive(t) else None


def _gui_payload():
    s = _loaded()
    if s is None:
        return None
    names = sorted(n for n, r in _STATE["res_of"].items() if r is not None and _ca(r) is not None)
    coords = [_ca(_STATE["res_of"][n]).scene_coord for n in names]
    wb = _STATE.get("weight_by", "weight")
    info = f"numbering: {_STATE.get('numbering_used', '?')} · edge value: {'occupancy' if wb == 'occupancy' else 'SenseNet weight'}"
    p = network_payload(names, coords, _STATE["edges"], _STATE["nodes"],
                        title=f"{s.name} — contact network", info=info)
    p["weight_by"] = wb
    nodes_ok = sum(1 for n in names if (_STATE["nodes"].get(n, {}).get("BW") or "").strip())
    p["warn"] = "" if nodes_ok else "No BW numbers in the node table: load *_nodes_enriched.csv (cell 2) for the helical map."
    return p


def _gui_models(session):
    from chimerax.atomic import all_atomic_structures
    ms = [m for m in all_atomic_structures(session) if not m.deleted]
    cur = f"#{_loaded().id_string}" if _loaded() is not None else \
          (f"#{ms[0].id_string}" if ms else "")
    return [{"id": f"#{m.id_string}", "name": m.name} for m in ms], cur


def sensenet_gui(session, width=1250, height=860):
    """Open (or raise) the SenseNet window: file loading, interactive map, path, selection."""
    tool = _gui_tool()
    if tool is not None:
        tool.push_all()
        tool.tool_window.shown = True
        return
    _GUI["tool"] = _make_gui_tool(session, width, height)


def sensenet_map(session, width=1250, height=860):
    sensenet_gui(session, width, height)


def sensenet_browse(session, kind):
    """File dialog for the GUI: structure (opens it), edges, nodes, graphml."""
    from Qt.QtWidgets import QFileDialog
    from chimerax.core.commands import run
    filters = {"structure": "Structures (*.pdb *.cif *.mmcif *.ent);;All files (*)",
               "edges": "CSV (*.csv);;All files (*)", "nodes": "CSV (*.csv);;All files (*)",
               "graphml": "GraphML (*.graphml *.xml);;All files (*)",
               "trajectory": "MD trajectories (*.dcd *.xtc *.trr *.nc *.netcdf *.crd);;All files (*)"}
    parent = getattr(getattr(session, "ui", None), "main_window", None)
    path, _ = QFileDialog.getOpenFileName(parent, f"SenseNet — choose {kind}", "", filters[kind])
    if not path:
        return
    tool = _gui_tool()
    if kind == "structure":
        run(session, f'open "{path}"')
        if tool is not None:
            tool.push_models()
        return
    if kind == "trajectory":
        sensenet_trajectory(session, path)
        return
    _GUI.setdefault("files", {})[kind] = path
    if tool is not None:
        tool.js(f"setPath({json.dumps(kind)}, {json.dumps(path)})")


def sensenet_savemap(session, file=None):
    """Save the GUI map as SVG (publication vector file)."""
    from chimerax.core.errors import UserError
    tool = _gui_tool()
    if tool is None:
        raise UserError("sensenet: open the GUI first (sensenet gui)")
    if not file:
        from Qt.QtWidgets import QFileDialog
        parent = getattr(getattr(session, "ui", None), "main_window", None)
        file, _ = QFileDialog.getSaveFileName(parent, "Save SenseNet map", "sensenet_map.svg", "SVG (*.svg)")
        if not file:
            return
    if not file.lower().endswith(".svg"):
        file += ".svg"
    def write(svg):
        if not svg:
            session.logger.warning("sensenet: no map to save (load a network first)")
            return
        with open(file, "w", encoding="utf-8") as fh:
            fh.write(svg)
        session.logger.info(f"sensenet: map saved → {file}")
    tool.view.page().runJavaScript("window.exportSVG ? exportSVG() : ''", write)


def _make_gui_tool(session, width, height):
    from chimerax.core.tools import ToolInstance
    from chimerax.ui import MainToolWindow
    from chimerax.ui.widgets import ChimeraXHtmlView
    from Qt.QtWidgets import QVBoxLayout

    class SenseNetGui(ToolInstance):
        SESSION_ENDURING = False
        SESSION_SAVE = False

        def __init__(self, session):
            super().__init__(session, "SenseNet")
            self.tool_window = MainToolWindow(self)
            parent = self.tool_window.ui_area
            layout = QVBoxLayout()
            layout.setContentsMargins(0, 0, 0, 0)
            self.view = ChimeraXHtmlView(session, parent, size_hint=(width, height))
            layout.addWidget(self.view)
            parent.setLayout(layout)
            models, cur = _gui_models(session)
            init = {"models": models, "current": cur, "files": _GUI.get("files", {}),
                    "network": _gui_payload(), "traj": _traj_payload(_loaded())}
            self.view.setHtml(build_app_html(init))
            self.tool_window.manage(placement=None)        # floating window
            self._handlers = []
            try:                                           # keep the structure menu up to date
                from chimerax.core.models import ADD_MODELS, REMOVE_MODELS
                for t in (ADD_MODELS, REMOVE_MODELS):
                    self._handlers.append(session.triggers.add_handler(t, lambda *a: self.push_models()))
            except Exception:
                pass

        @property
        def tool_info(self):            # script tool: not in the toolshed (context menu needs this)
            return None

        def delete(self):               # also called when the user closes the window
            self._dead = True
            for h in self._handlers:
                try:
                    self.session.triggers.remove_handler(h)
                except Exception:
                    pass
            super().delete()

        def js(self, code):
            if not getattr(self, "_dead", False):
                self.view.page().runJavaScript(code)

        def push_models(self):
            models, cur = _gui_models(self.session)
            self.js(f"setModels({json.dumps(models)}, {json.dumps(cur)})")

        def push_all(self):
            self.push_models()
            for k, v in _GUI.get("files", {}).items():
                self.js(f"setPath({json.dumps(k)}, {json.dumps(v)})")
            self.js(f"loadNetwork({json.dumps(_gui_payload())})")
            self.js(f"setTrajectory({json.dumps(_traj_payload(_loaded()))})")

        def highlight_path(self, path):
            self.js(f"window.sensenetHighlightPath({json.dumps(path)})")

    return SenseNetGui(session)


def register_commands(session):
    from chimerax.core.commands import (CmdDesc, register, OpenFileNameArg, SaveFileNameArg, FloatArg,
                                        BoolArg, IntArg, StringArg, ColorArg, EnumOf)
    from chimerax.atomic import AtomicStructureArg
    log = session.logger
    register("sensenet open", CmdDesc(
        required=[("edges", OpenFileNameArg)],
        keyword=[("nodes", OpenFileNameArg), ("graphml", OpenFileNameArg),
                 ("structure", AtomicStructureArg), ("min_weight", FloatArg),
                 ("min_radius", FloatArg), ("max_radius", FloatArg), ("color", ColorArg),
                 ("regions", BoolArg), ("numbering", EnumOf(("auto", "network", "uniprot"))),
                 ("anchor", EnumOf(("CB", "CA"))), ("contact_radius", FloatArg),
                 ("weight_by", EnumOf(("weight", "occupancy")))],
        synopsis="draw a SenseNet/Cytoscape residue network"), sensenet_open, logger=log)
    register("sensenet map", CmdDesc(
        keyword=[("width", IntArg), ("height", IntArg)],
        synopsis="SenseNet window with the interactive map"), sensenet_map, logger=log)
    register("sensenet gui", CmdDesc(
        keyword=[("width", IntArg), ("height", IntArg)],
        synopsis="SenseNet window: load files, interactive map, shortest path"), sensenet_gui, logger=log)
    register("sensenet browse", CmdDesc(
        required=[("kind", EnumOf(("structure", "edges", "nodes", "graphml", "trajectory")))],
        synopsis="file dialog for the SenseNet window"), sensenet_browse, logger=log)
    register("sensenet savemap", CmdDesc(
        optional=[("file", SaveFileNameArg)], synopsis="save the SenseNet map as SVG"), sensenet_savemap, logger=log)
    register("sensenet pick", CmdDesc(
        required=[("residue", StringArg)], synopsis="show one network residue"), sensenet_pick, logger=log)
    register("sensenet contacts", CmdDesc(
        required=[("res1", StringArg), ("res2", StringArg)], keyword=[("cutoff", FloatArg)],
        synopsis="atom-level contacts between two residues"), sensenet_contacts, logger=log)
    register("sensenet path", CmdDesc(
        required=[("start", StringArg), ("end", StringArg)],
        keyword=[("mode", EnumOf(("strength", "hops"))), ("atoms", BoolArg), ("cutoff", FloatArg),
                 ("color", ColorArg), ("stick_color", ColorArg), ("radius", FloatArg),
                 ("hide_network", BoolArg), ("labels", BoolArg), ("contacts", EnumOf(("closest", "all"))),
                 ("min_weight", FloatArg)],
        synopsis="shortest path between two residues"), sensenet_path, logger=log)
    register("sensenet trajectory", CmdDesc(
        optional=[("file", OpenFileNameArg)],
        keyword=[("structure", AtomicStructureArg), ("ns_per_frame", FloatArg), ("start_ns", FloatArg)],
        synopsis="load an MD trajectory (DCD/XTC/TRR) onto the network structure"), sensenet_trajectory, logger=log)
    register("sensenet timeline", CmdDesc(
        required=[("res1", StringArg)], optional=[("res2", StringArg)],
        keyword=[("cutoff", FloatArg), ("step", IntArg), ("save", SaveFileNameArg)],
        synopsis="contact distance over the trajectory: pair, residue vs partners, or 'path'"),
        sensenet_timeline, logger=log)
    register("sensenet savetimeline", CmdDesc(
        optional=[("file", SaveFileNameArg)], synopsis="save the last contact timeline as CSV"),
        sensenet_savetimeline, logger=log)
    register("sensenet reset", CmdDesc(synopsis="clear selection, contacts and path"),
             sensenet_reset, logger=log)
    register("sensenet clear", CmdDesc(synopsis="remove everything drawn by sensenet"),
             sensenet_clear, logger=log)
    log.info("sensenet commands registered: gui | open | map | pick | contacts | path | trajectory | "
             "timeline | savetimeline | reset | clear  "
             "→ type 'sensenet gui' to open the SenseNet window")


if "session" in globals():          # executed by ChimeraX: open sensenet_chimerax.py
    register_commands(session)       # noqa: F821
    try:
        sensenet_gui(session)        # noqa: F821  open the window right away
    except Exception as _e:          # e.g. no GUI (nogui mode)
        session.logger.info(f"sensenet: GUI not opened ({_e})")   # noqa: F821
