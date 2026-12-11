# 🧬 ChimeraX-SenseNet

> **Interactive SenseNet / Cytoscape residue contact networks inside UCSF ChimeraX.**
> Clickable 2D map linked to the 3D structure • shortest paths • hubs • atom-level contacts • MD contact timelines (DCD / XTC / TRR).

![ChimeraX](https://img.shields.io/badge/ChimeraX-%E2%89%A5%201.12-1f6feb)
![Python](https://img.shields.io/badge/python-bundled%20with%20ChimeraX-3776AB?logo=python&logoColor=white)
![Platforms](https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey)
![License](https://img.shields.io/badge/license-MIT-green)

---

## ✨ Features

- 🖱️ **Interactive 2D map** of the SenseNet network, clickable and linked to the 3D structure
- 🧭 **Shortest paths** (by contact strength or by number of hops), highlighted on map *and* in 3D
- 🏆 **Hub analysis** — top residues by betweenness, degree or strength
- ⚛️ **Atom-level contacts** between any two residues (from graphml or distance cutoff)
- 🎞️ **MD trajectory timelines** — per-frame contact distances, heatmaps, play ▶ in 3D
- 🧬 **GPCR-aware** — built-in Ballesteros–Weinstein (BW) and GPCRdb notation (`6.48`, `6.48x48`, `F6.48`)
- 💾 **Export** the map as SVG (vector), timelines as CSV
- 📦 **Zero dependencies** — single Python file, uses only what ships with ChimeraX

> **v1 note:** BW numbering and the helical TM1–7 column layout kick in automatically when an
> enriched node table (with `bw` column) is provided. Networks from **any protein** are
> fully supported; without BW metadata the map simply falls back to a sequence-order layout.

---

## 📥 Install

1. Download [`sensenet_chimerax.py`](sensenet_chimerax.py) and copy it somewhere permanent, e.g. `~/chimerax/sensenet_chimerax.py`.
2. In ChimeraX:
   ```
   open ~/chimerax/sensenet_chimerax.py
   ```
   The log prints `sensenet commands registered` ✅.
3. **Auto-load at startup** (optional): **Favorites → Settings → Startup**, then add
   ```
   open ~/chimerax/sensenet_chimerax.py
   ```
   to *"Execute these commands at startup"*.

**Requires:** UCSF ChimeraX ≥ 1.12 (Linux, macOS or Windows). No extra Python packages.

---

## 🚀 Quick start — the SenseNet window

```
open ~/chimerax/sensenet_chimerax.py
```
The **SenseNet** window opens by itself (or type `sensenet gui`).

### 1. Load your network
In the **Files** card, pick with the `…` buttons:
- the **structure** (or *Open…* a PDB)
- the **edge table** (CSV exported from Cytoscape / SenseNet)
- an optional **nodes** CSV (`*_nodes_enriched.csv` — BW, hubs, regions)
- an optional **graphml** (atom-level edges)

Press **Load network**.

### 2. Explore the map
The map draws with edge width ∝ contact weight. With a BW-enriched node table, residues are arranged
in **helical columns (TM1–7)**, extracellular side on top.
> 🖱️ Wheel = zoom • Drag = pan • ⤢ = fit

### 3. Click to inspect

| Action | Result |
|---|---|
| Click **one residue** | Selected in 3D (orange sticks, labelled, centred); contacts listed in the panel |
| Click a **second residue** | Atom–atom contacts between the two drawn in 3D, with distances in the log |
| **Shortest path** button | Red path on the map and in 3D |
| **Hubs** card | Top residues by betweenness / degree / strength |
| **Reset** / `Esc` | Clear everything |

### 4. Find a residue
Type in the **Find** box:
- `6.48` — Ballesteros–Weinstein
- `6.48x48` — GPCRdb notation
- `F6.48` — one-letter + BW
- `F184` — residue name + number
- `184` — plain number

### 5. Save figures
**Save map (SVG)** → vector file ready for Inkscape / Illustrator, with title and legends.

> 💡 **Keyboard shortcuts:** `Esc` reset • `F` fit • `/` find

---

## 🎞️ MD trajectory timelines (card 4)

<p align="center">
  <img src="../docs/images/md_residue_timeline.png" width="650" alt="MD timeline example"/>
</p>

SenseNet tables only hold run-averaged weights. The plugin recomputes contacts **frame by frame** on
a trajectory loaded in ChimeraX: contact = minimum heavy-atom distance between two residues ≤ cutoff
(default 4.5 Å).

### Workflow
1. Open the **topology PDB** (same atoms, same order as the DCD/XTC) and load the network.
2. In card **4 MD trajectory**, press `…` → choose `.dcd` / `.xtc` / `.trr`.
3. Set **ns/frame** and **start ns** (e.g. `0.1` and `800` for the last 200 ns of a 1 µs run at 100 ps/frame).
4. Select what to follow, press **Contacts over time**:

   | Selection | Chart |
   |---|---|
   | 1 residue | Heatmap: residue vs all its network partners |
   | 2 residues | Distance vs time + cutoff line + % in contact, first/longest contact |
   | nothing + path shown | Heatmap: every step of the shortest path |

5. 🖱️ **Click the chart** → jump to that frame in 3D. **Click a heatmap row** → draw its atom contacts.
   ▶ plays the trajectory (red cursor follows). **Save CSV** writes the distances per frame plus a `_summary.csv`.

> ⚠️ Adjacent residues (i, i+1) are always "in contact" through the backbone.
> If ChimeraX refuses the trajectory, the atom count differs from the PDB
> (e.g. a protein-only DCD needs a protein-only PDB).

---

## 💻 Everything is also a command

The window is a convenience: every action is a `sensenet …` command, so it can live in a `.cxc` script.

```cxc
open data/structures/my_structure.pdb

sensenet open data/sensenet/my_network_edge.csv \
             nodes   results/my_nodes_enriched.csv \
             graphml data/sensenet/my_network.graphml

sensenet map
sensenet pick 6.48
sensenet contacts 6.48 3.36
sensenet path <resA> <resB> mode strength hideNetwork true stickColor orange
sensenet trajectory traj.dcd nsPerFrame 0.1 startNs 800
sensenet timeline path
sensenet savemap figure.svg
sensenet reset
sensenet clear
```

### 🔤 Numbering

The structure can be numbered **like the network** or **like a reference sequence** (e.g. UniProt).
With an enriched node table the plugin tries both and keeps the one where the amino acids match;
the log reports which:
```
residue numbering — network 14/240 match, uniprot 220/240 match → using 'uniprot'
```
Force it with `numbering uniprot` or `numbering network`.

### ⚙️ `sensenet open` options

| option | default | effect |
|---|---|---|
| `nodes` | – | node table (enriched CSV recommended) |
| `graphml` | – | Cytoscape graphml; supplies atom-level edges for `sensenet path atoms true` |
| `structure` | first model | e.g. `structure #2` |
| `minWeight` | `0` | hide contacts weaker than this |
| `minRadius` / `maxRadius` | `0.05` / `0.45` | cylinder radius for weakest / strongest contact |
| `color` | gray | color of the network cylinders |
| `regions` | `false` | color the ECL2 (teal) and ECL3 (red) ribbons |
| `anchor` | `CB` | cylinders start from CB (Gly → CA) or CA |
| `contactRadius` | `0.12` | thickness of the atom–atom lines (pick / contacts / path) |
| `numbering` | `auto` | `auto`, `uniprot` or `network` |
| `weightBy` | `weight` | `weight` = `sen/weight`, `occupancy` = `sen/avg. occurrence` |

### ⚙️ `sensenet path` options

| option | default | effect |
|---|---|---|
| `mode` | `strength` | `strength` = strongest contacts, `hops` = fewest contacts |
| `atoms` | `true` | draw the atom–atom contacts of each path edge as thin gray lines |
| `cutoff` | `5.0` | Å, used for atom contacts when the graphml has none for that edge |
| `color` | red | path cylinders between CB atoms (Gly → CA) |
| `stickColor` | orange | side chains of the path residues |
| `radius` | `0.35` | path cylinder radius |
| `hideNetwork` | `false` | hide the full network so only the path shows |
| `labels` | `true` | label the first and last residue |
| `contacts` | `closest` | `closest` = one atom-atom line per step, `all` = every pair within the cutoff |
| `minWeight` | `0` | ignore contacts weaker than this (same as the map slider) |

### 🎞️ MD commands

| command | what it does |
|---|---|
| `sensenet trajectory file.dcd [nsPerFrame 0.1] [startNs 800]` | load trajectory on the network structure |
| `sensenet timeline res1 res2 [cutoff 4.5] [step 1] [save t.csv]` | one pair |
| `sensenet timeline res1` | residue vs all its network partners |
| `sensenet timeline path` | each step of the last shortest path |
| `sensenet savetimeline [file.csv]` | save the last timeline |

> 🔁 Loading a network (new file, other structure, or weight ↔ occupancy) removes the previous one
> everywhere: **only one network is drawn at a time**. Changing **Edge value** reloads automatically.

---

## 🖼️ Comparative figure (two states)

Open each state in its own ChimeraX session (or as `#1` and `#2` side by side):

```cxc
cartoon ; hide atoms ; color lightgray target c ; transparency 70 target c
sensenet open <edges.csv> nodes <nodes_enriched.csv> graphml <file.graphml>
sensenet path <resA> <resB> hideNetwork true stickColor orange   # "green" for the second state
set bgColor white ; lighting soft ; graphics silhouettes true
save panel_state1.png width 2000 supersample 3 transparentBackground true
```

---

## 🛠️ Troubleshooting

| Message in the log | Cause / fix |
|---|---|
| `N network residues not in the structure` | PDB numbering (or chain) differs from the network. Chain-labelled nodes like `B/TYR-1` (peptide) are only matched to chain B. |
| `different amino acid in the structure` | Not the PDB the network was computed on. |
| Trajectory refused | Atom count differs between the PDB and the DCD/XTC (e.g. protein-only DCD needs a protein-only PDB). |
| Red error in the log | Copy it and open an issue. |

---

## 📄 License

MIT — see [`LICENSE`](../LICENSE).

## 📣 Citation

If this plugin helps your work, please cite:

- **SenseNet** — Schneider & Antes, *PLOS ONE* (2022). [doi:10.1371/journal.pone.0265194](https://doi.org/10.1371/journal.pone.0265194)
- **UCSF ChimeraX** — Meng et al., *Protein Science* (2023). [doi:10.1002/pro.4792](https://doi.org/10.1002/pro.4792)

---

<sub>Made with 🧪 for structural biologists who want their networks clickable.</sub>
