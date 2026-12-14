# 🧬 ChimeraX-SenseNet

> **A UCSF ChimeraX plugin to visualize SenseNet results.**
> Load the residue contact network you computed with SenseNet (Cytoscape) and explore it
> directly on your protein structure, with a clickable 2D map linked to the 3D view.

![ChimeraX](https://img.shields.io/badge/ChimeraX-%E2%89%A5%201.12-1f6feb)
![SenseNet](https://img.shields.io/badge/SenseNet-1.1.1-orange)
![Platforms](https://img.shields.io/badge/platform-Linux%20%7C%20macOS%20%7C%20Windows-lightgrey)
![License](https://img.shields.io/badge/license-MIT-green)

<p align="center">
  <img src="docs/images/gui_overview.png" width="800" alt="ChimeraX-SenseNet window next to the 3D structure"/>
</p>

---

## 🤔 What is it?

[SenseNet](https://doi.org/10.1371/journal.pone.0265194) is a Cytoscape app that builds
**residue contact networks** from protein structures or MD simulations.
Its results live in Cytoscape as tables and graphs, away from the 3D structure.

**ChimeraX-SenseNet brings those results into ChimeraX**: every SenseNet contact is drawn
on the structure, and a 2D map of the network is linked to the 3D view.
Click a residue on the map and ChimeraX shows it; click two and you see the atoms in contact.

On top of the visualization, the plugin adds a few analysis tools.

### 🎯 Core: visualize SenseNet results
- 🕸️ **Network on the structure**: each contact drawn as a cylinder, thickness = SenseNet weight (or occupancy)
- 🖱️ **Interactive 2D map** linked to the 3D view: click a residue to select it, two residues to see their contacts
- ⚛️ **Atom-level contacts** between any two residues, with distances

### ➕ Extra features
- 🧭 **Shortest path** between two residues (strongest contacts or fewest steps), on the map and in 3D
- 🏆 **Hubs**: top residues by betweenness, degree or strength
- 🎞️ **MD contact timelines**: when each contact forms along a DCD / XTC / TRR trajectory
- 🔢 **GPCR support (v1)**: Ballesteros–Weinstein (`6.48`) and GPCRdb (`6.48x48`) numbering, TM1–7 map layout, region colours
- 💾 **Export**: the map as SVG (vector, for figures), timelines as CSV

📦 Single Python file, no extra packages: it uses only what ships with ChimeraX.

---

## 📋 Requirements

| What | Version | Used for |
|---|---|---|
| [UCSF ChimeraX](https://www.cgl.ucsf.edu/chimerax/) | ≥ 1.12 | runs the plugin |
| [Cytoscape](https://cytoscape.org/) | 3.10 | runs SenseNet |
| [SenseNet](https://apps.cytoscape.org/apps/sensenet) | 1.1.1 | computes the network |

---

## 📥 Install

1. Download [`sensenet_chimerax.py`](sensenet_chimerax.py) and save it somewhere permanent,
   e.g. `~/chimerax/sensenet_chimerax.py`.
2. In the ChimeraX command line:
   ```
   open ~/chimerax/sensenet_chimerax.py
   ```
   The log prints `sensenet commands registered` ✅ and the **SenseNet** window opens.
3. *(Optional)* Load it every time ChimeraX starts: **Favorites → Settings → Startup**, add the same
   `open` line to *"Execute these commands at startup"*.

---

## 📤 Step 0: export your results from SenseNet

After running SenseNet in Cytoscape, export these files:

| File | How to export in Cytoscape | Needed? |
|---|---|---|
| **Edge table** (`.csv`) | Select the edge table → **File → Export → Table to File** | ✅ required |
| **Network** (`.graphml`) | **File → Export → Network to File** → GraphML | ⭐ recommended (atom-level contacts) |
| **Node table** (`.csv`) | Select the node table → **File → Export → Table to File** | optional (numbering, regions, BW) |

You also need the **structure (PDB)** the network was computed on.

The plugin reads these SenseNet columns: `sen/weight`, `sen/avg. occurrence`, `sen/source name`, `sen/target name`.

<details>
<summary><b>Optional node table columns</b> (click to expand)</summary>

Add these columns to the node table to unlock the extra features:

| Column | Example | Unlocks |
|---|---|---|
| `UNIPROT_ID` | `120` | reference-sequence numbering (e.g. `F120`) when the PDB is numbered differently from the network |
| `BW` | `6.48` | Ballesteros–Weinstein labels and the TM1–7 map layout (GPCRs) |
| `GPCRdb` | `6.48x48` | GPCRdb notation in searches |
| `CHAIN` or `domain` | `TM6`, `ECL2`, `ICL3`, `H8` | region colours on the map |

Without them the plugin still works: residues are named as in the network (`/PHE-154`) and the
map is a 2D projection of the 3D structure.
</details>

---

## 🚀 Quick start

### 1️⃣ Load the network
In the **Files** card of the SenseNet window:
- pick the **structure** (or *Open…* a PDB)
- choose the **edge table**, and optionally the **node table** and the **graphml**, with the `…` buttons
- choose the **Edge value**: SenseNet *weight* or *occupancy* (avg. occurrence)

Press **Load network**. The contacts appear on the structure and the map opens.

### 2️⃣ Explore
| Do this | You get |
|---|---|
| 🖱️ Click **one residue** | selected in 3D (sticks, label, centred) + its contacts listed with weights |
| 🖱️ Click a **second residue** | atom–atom contacts between the two, in 3D and in the log |
| 🔍 Type in **Find** | jump to a residue: `F120`, `120`, `/PHE-154`, or `6.48` / `6.48x48` for GPCRs |
| ⌨️ `Esc` / `F` / `/` | reset / fit the map / find |

Mouse wheel = zoom, drag = pan.

### 3️⃣ Shortest path
Click two residues, choose *strongest contacts* or *fewest steps*, press **Shortest path**.
The path is drawn in red on the map and in 3D, with each step and its weight listed.

<p align="center">
  <img src="docs/images/gui_shortest_path.png" width="700" alt="Shortest path on the map and in 3D"/>
</p>

### 4️⃣ Save a figure
**Save map (SVG)** writes the current map view with title and legends, ready for Inkscape or Illustrator.
For the 3D view, use ChimeraX's own `save image.png`.

---

## 🎞️ MD trajectory: when does each contact form?

SenseNet gives **averages** over the whole run. The plugin recomputes the network contacts
**frame by frame** on a trajectory loaded in ChimeraX
(contact = minimum heavy-atom distance ≤ cutoff, default 4.5 Å).

<p align="center">
  <img src="docs/images/md_residue_timeline.png" width="700" alt="Contact timeline heatmap"/>
</p>

1. Open the **topology PDB** of the simulation (same atoms in the same order as the trajectory) and load the network.
2. In card **4 MD trajectory**, press `…` and choose the `.dcd` / `.xtc` / `.trr`.
3. Set **ns/frame** and **start** (e.g. `0.1` and `800` for the last 200 ns of a 1 µs run saved every 100 ps).
4. Select what to follow and press **Contacts over time**:

   | Selection | Chart |
   |---|---|
   | 1 residue | heatmap of the residue vs all its network partners |
   | 2 residues | distance vs time, with % in contact, first and longest contact |
   | nothing, path shown | heatmap of every step of the shortest path |

5. Click the chart to jump to that frame in 3D, ▶ to play. **Save CSV** writes the distances per frame plus a `_summary.csv`.

> ⚠️ Neighbouring residues (i, i+1) are always "in contact" through the backbone.

---

## 💻 Commands (for scripts)

Everything in the window is also a command, so a whole session can go in a `.cxc` script:

```
open my_structure.pdb
sensenet open my_edges.csv nodes my_nodes.csv graphml my_network.graphml
sensenet map
sensenet pick F120
sensenet contacts F120 W250
sensenet path F120 Y300 mode strength hideNetwork true
sensenet savemap my_map.svg
sensenet trajectory my_run.dcd nsPerFrame 0.1 startNs 800
sensenet timeline path
sensenet savetimeline my_timeline.csv
sensenet reset
sensenet clear
```

| Command | What it does |
|---|---|
| `sensenet gui` / `sensenet map` | open the SenseNet window |
| `sensenet open <edges.csv> [nodes …] [graphml …]` | load a SenseNet network on the structure |
| `sensenet pick <res>` | select a residue and list its contacts |
| `sensenet contacts <res1> <res2>` | atom–atom contacts between two residues |
| `sensenet path <res1> <res2>` | shortest path |
| `sensenet savemap [file.svg]` | save the map as SVG |
| `sensenet trajectory <file>` | load an MD trajectory on the network structure |
| `sensenet timeline <res1> [res2] \| path` | contacts over time |
| `sensenet savetimeline [file.csv]` | save the last timeline |
| `sensenet reset` | clear selection, contacts and path |
| `sensenet clear` | remove everything the plugin drew |

<details>
<summary><b>⚙️ All options of <code>sensenet open</code></b></summary>

| Option | Default | Effect |
|---|---|---|
| `nodes` | – | node table CSV |
| `graphml` | – | Cytoscape graphml (atom-level contacts) |
| `structure` | first model | e.g. `structure #2` |
| `weightBy` | `weight` | `weight` = `sen/weight`, `occupancy` = `sen/avg. occurrence` |
| `minWeight` | `0` | hide contacts weaker than this |
| `minRadius` / `maxRadius` | `0.05` / `0.45` | cylinder radius of the weakest / strongest contact |
| `color` | gray | colour of the network cylinders |
| `anchor` | `CB` | cylinders start from CB (Gly → CA) or CA |
| `contactRadius` | `0.12` | thickness of the atom–atom lines |
| `numbering` | `auto` | `auto`, `network` or `uniprot`: how PDB numbers match the nodes |
| `regions` | `false` | colour ECL2 / ECL3 on the ribbon (GPCRs, needs a region column) |

</details>

<details>
<summary><b>⚙️ All options of <code>sensenet path</code></b></summary>

| Option | Default | Effect |
|---|---|---|
| `mode` | `strength` | `strength` = strongest contacts, `hops` = fewest steps |
| `atoms` | `true` | draw the atom–atom contacts of each step |
| `contacts` | `closest` | `closest` = one line per step, `all` = every atom pair within the cutoff |
| `cutoff` | `5.0` | Å, for atom contacts when the graphml has none for that step |
| `color` | red | path cylinders |
| `stickColor` | orange | side chains of the path residues |
| `radius` | `0.35` | path cylinder radius |
| `hideNetwork` | `false` | show only the path |
| `labels` | `true` | label the first and last residue |
| `minWeight` | `0` | ignore contacts weaker than this |

</details>

<details>
<summary><b>⚙️ Options of the MD commands</b></summary>

| Command | Options |
|---|---|
| `sensenet trajectory` | `structure #N`, `nsPerFrame 1.0`, `startNs 0` |
| `sensenet timeline` | `cutoff 4.5` (Å), `step 1` (use every N-th frame), `save file.csv` |

</details>

---

## 🔢 Residue numbering

The PDB can be numbered **like the network** or **like a reference sequence** (e.g. UniProt, via the
`UNIPROT_ID` column). The plugin tries both, keeps the one where the amino acids match, and says so in the log:

```
residue numbering — network 14/240 match, uniprot 220/240 match → using 'uniprot'
```

Force it with `numbering network` or `numbering uniprot`.

---

## 🛠️ Troubleshooting

| Message in the log | Cause and fix |
|---|---|
| `N network residues not in the structure` | The PDB numbering or chain differs from the network. Check `numbering`, or that you opened the right PDB. |
| `different amino acid in the structure` | This is not the PDB the network was computed on. |
| Trajectory refused | The atom count differs between PDB and trajectory (a protein-only DCD needs a protein-only PDB). |
| Two networks visible | Should not happen: loading a network removes the previous one. Run `sensenet clear` and open an issue. |
| Any other red error | Copy it from the log and [open an issue](../../issues). |

---

## 📣 Citation

If you use this plugin, please cite SenseNet and ChimeraX:

- **SenseNet**: Schneider M., Antes I. *SenseNet, a tool for analysis of protein structure networks obtained from molecular dynamics simulations.* PLOS ONE 17(3): e0265194 (2022). [doi:10.1371/journal.pone.0265194](https://doi.org/10.1371/journal.pone.0265194)
- **UCSF ChimeraX**: Meng E.C. et al. *UCSF ChimeraX: Tools for structure building and analysis.* Protein Science 32(11): e4792 (2023). [doi:10.1002/pro.4792](https://doi.org/10.1002/pro.4792)

## 📄 License

MIT, see [`LICENSE`](LICENSE).
