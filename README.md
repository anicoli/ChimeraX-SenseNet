# ChimeraX-SenseNet
Explore SenseNet protein structure networks in UCSF ChimeraX: interactive map, shortest paths, hubs and MD contact timelines.

# sensenet_chimerax — command reference

Part of the [NPY1R SenseNet toolkit](../README.md). **Requires UCSF ChimeraX ≥ 1.12**; no extra Python packages.

# SenseNet / Cytoscape networks in ChimeraX

A single Python file that adds a **SenseNet window** and these commands to ChimeraX: `sensenet gui`, `sensenet open`, `sensenet map`,
`sensenet pick`, `sensenet contacts`, `sensenet path`, `sensenet trajectory`, `sensenet timeline`, `sensenet savetimeline`, `sensenet savemap`, `sensenet reset` and `sensenet clear`. It uses only the Python that ships with ChimeraX, so it works on Linux
(Ubuntu 26.04 included), macOS and Windows.

## Install

1. Copy `sensenet_chimerax.py` somewhere permanent, e.g. `~/chimerax/sensenet_chimerax.py`.
2. Load it in ChimeraX:
   ```
   open ~/chimerax/sensenet_chimerax.py
   ```
   The log prints `sensenet commands registered`.
3. To load it automatically every time ChimeraX starts: **Favorites → Settings → Startup**, then add
   `open ~/chimerax/sensenet_chimerax.py` to "Execute these commands at startup".

## The SenseNet window (GUI) — easiest way

```
open ~/chimerax/sensenet_chimerax.py
```
The **SenseNet** window opens by itself (or type `sensenet gui`).

1. **Files**: pick the structure (or *Open…* a PDB), then choose the edge table, the
   `*_nodes_enriched.csv` from CELL 2 and, optionally, the graphml with the `…` buttons.
   Press **Load network**.
2. The map is drawn in the same style as the CELL 2 figure: TM1–7 as columns by BW number,
   extracellular side on top, ECL2 teal, ECL3 red, ICL/H8 lavender, edge width = contact weight.
   Wheel = zoom, drag = pan, ⤢ = fit.
3. **Click a residue** → selected in 3D (sticks, label, centred); the *Selection* card lists its
   contacts with weights. **Click a second residue** (or a contact in the list) → atom–atom contacts
   between the two in 3D and in the Log.
4. **Find a residue**: type `6.48`, `W6.48`, `6.48x48`, `F184` or `184`.
5. **Shortest path**: From / To (filled by your clicks), strongest or fewest contacts, optionally
   hide the other contacts in 3D → path in red on the map and in 3D; the steps are listed with
   their weights (click a step for its atom contacts).
6. **Hubs**: top residues by betweenness (same as CELL 2), degree or strength — click to select.
7. **Display**: BW or residue labels, node size by betweenness/degree, minimum weight filter
   (also used by the path), sync with 3D on/off, **Reset**, **Save map (SVG)**: the current view
   with title and legends, vector (Inkscape/Illustrator).
8. **Edge value** (Files): SenseNet weight or occupancy (avg. occurrence).
9. One view at a time in 3D: a new pick / contacts / path clears the previous one.
   Shortcuts: Esc = reset, F = fit, / = find.

Everything the window does is also a command (below), so it can go in a `.cxc` script.

## Use

The structure can be numbered **like the network** (`/PHE-154` → residue 154) **or like UniProt**
(F184 → residue 184, e.g. `Y1R_5ZBH_inactive_state.pdb`, `Y1R_7X9A_active_state.pdb`). With the
enriched node table from CELL 2 the plugin tries both and keeps the one where the amino acids match;
the Log says which (`residue numbering — network 14/240 match, uniprot 220/240 match → using 'uniprot'`).
Force it with `numbering uniprot` or `numbering network`.

```
open data/structures/F293_INACTIVE_R2_5ZBH_for_Render.pdb

sensenet open data/sensenet/inactive/Y1R_inactive-state_network_anto_ale_default_edge.csv nodes results/network_plots/Y1R_inactive_nodes_enriched.csv graphml data/sensenet/inactive/Y1R_inactive-state_network_anto_ale.graphml

sensenet map
sensenet path 184 6.58 mode strength hideNetwork true stickColor orange
```

## Interactive map (`sensenet map`)

`sensenet map` (same as `sensenet gui`) opens the SenseNet window with the 2D map of the network
(helical layout by BW number, extracellular side up; without BW numbers it falls back to the sequence
order; nodes colored by region and labeled with BW numbers). Wheel = zoom, drag = pan.

* **Click one residue** → it is selected, shown as orange sticks, labeled and centred in 3D
  (`sensenet pick`); the Log lists all its network contacts with weights. On the map its contacts
  are highlighted.
* **Click a second residue** → atom-level contacts between the two (`sensenet contacts`): both side
  chains as sticks, a thin gray line for each atom pair, and the Log lists the pairs with distances
  (e.g. `CZ–CG2 3.71 Å`). Atom pairs come from the graphml atom edges when available, otherwise
  from a distance cutoff (5 Å; if none, the closest pair is shown).
* **Shortest path** button (after two clicks) → `sensenet path` between the two residues, highlighted
  both on the map and in 3D. The menu chooses `strength` or `hops`.
* **Reset** → clears selection, contacts and path (`sensenet reset`).
* Untick **sync 3D** to explore the map without changing the 3D view.

A path computed from the command line is also highlighted on the open map.

The same actions as commands:
```
sensenet pick 6.48
sensenet contacts 6.48 3.36            # optional: cutoff 5.0
sensenet reset
```

With the enriched node table from CELL 2, residues can be given as BW (`6.58`, `F6.58`), GPCRdb
(`6.58x58`, `F6.58x58`) or UniProt (`184`, `F184`). Without it, use the structure number with an `s` (`s154`) or the node name
(`/PHE-154`).

### `sensenet open` options
| option | default | effect |
|---|---|---|
| `nodes` | – | node table (enriched CSV from CELL 2 recommended) |
| `graphml` | – | Cytoscape graphml; supplies the atom-level edges for `sensenet path atoms true` |
| `structure` | first model | e.g. `structure #2` |
| `minWeight` | 0 | hide contacts weaker than this |
| `minRadius` / `maxRadius` | 0.05 / 0.45 | cylinder radius for the weakest / strongest contact |
| `color` | gray | color of the network cylinders |
| `regions` | false | color the ECL2 (teal) and ECL3 (red) ribbons |
| `anchor` | CB | cylinders start from CB (Gly → CA) or CA |
| `contactRadius` | 0.12 | thickness of the atom–atom lines (pick / contacts / path) |
| `numbering` | auto | `auto`, `uniprot` or `network`: how PDB residue numbers relate to the nodes |
| `weightBy` | weight | `weight` = `sen/weight`, `occupancy` = `sen/avg. occurrence` |

### `sensenet path` options
| option | default | effect |
|---|---|---|
| `mode` | strength | `strength` = strongest contacts, `hops` = fewest contacts (same as the notebook) |
| `atoms` | true | draw the atom-atom contacts of each path edge as thin gray lines |
| `cutoff` | 5.0 | Å, used for atom contacts when the graphml has none for that edge |
| `color` | red | path cylinders between CB atoms (Gly → CA) |
| `stickColor` | orange | side chains of the path residues |
| `radius` | 0.35 | path cylinder radius |
| `hideNetwork` | false | hide the full network so only the path shows |
| `labels` | true | label the first and last residue |
| `contacts` | closest | `closest` = one atom-atom line per step (clean figure), `all` = every pair within the cutoff |
| `minWeight` | 0 | ignore contacts weaker than this (same as the map slider) |

`sensenet clear` removes everything the commands drew and closes the map.

## MD trajectory: when each contact forms (card 4 of the GUI)

![](../docs/images/md_residue_timeline.png)

SenseNet tables only hold averages over the run (weight, avg. occurrence), not per-frame data.
The plugin recomputes the network contacts frame by frame on a trajectory loaded in ChimeraX:
contact = minimum heavy-atom distance between the two residues ≤ cutoff (default 4.5 Å).

1. Open the topology PDB of the simulation (same atoms, same order as the DCD/XTC) and load the network.
2. Card **4 MD trajectory** → `…` → choose the `.dcd` / `.xtc` / `.trr`. Set **ns/frame** and **start** (e.g. 0.1 and 800 for the last 200 ns of a 1 µs run).
3. Select what to follow, then press **Contacts over time**:
   - 1 residue → heatmap of the residue against all its network partners
   - 2 residues → distance vs time (cutoff line, % in contact, first contact, longest contact)
   - nothing selected, path shown → heatmap of every step of the shortest path
4. Click on the chart to jump to that frame in 3D; click a heatmap row to draw its atom contacts.
   ▶ plays the trajectory in 3D (red cursor follows it). **Save CSV** writes the distances per frame plus a `_summary.csv`.

Commands:

| command | what |
|---|---|
| `sensenet trajectory file.dcd [nsPerFrame 0.1] [startNs 800]` | = `open file.dcd structureModel #N` on the network structure |
| `sensenet timeline 6.48 3.40 [cutoff 4.5] [step 1] [save t.csv]` | one pair |
| `sensenet timeline 6.48` | residue vs all its network partners |
| `sensenet timeline path` | each step of the last shortest path |
| `sensenet savetimeline [file.csv]` | save the last timeline |

Notes: adjacent residues (i, i+1) are always "in contact" through the backbone. If ChimeraX refuses the
trajectory, the atom count differs from the PDB (e.g. a protein-only DCD needs a protein-only PDB).
After changing ns/frame press **Contacts over time** again to update the time axis.

Loading a network (new file, other structure, or weight ↔ occupancy) removes the previous one
everywhere: only one network is drawn at a time. Changing **Edge value** reloads automatically.

## If something goes wrong
* *"N network residues not in the structure"* → the PDB numbering (or chain) differs from the
  network. Chain-labelled nodes like `B/TYR-1` (peptide) are only matched to chain B.
* *"different amino acid in the structure"* → it is not the PDB the network was computed on.
* Copy any red error from the Log and send it over.

## Figure like panel b (inactive vs active)

Open each state in its own ChimeraX session (or as #1 and #2 side by side), then:

```
cartoon ; hide atoms ; color lightgray target c ; transparency 70 target c
sensenet open <edges.csv> nodes <nodes_enriched.csv> graphml <file.graphml>
sensenet path 184 6.58 hideNetwork true stickColor orange     # use "green" for active
set bgColor white ; lighting soft ; graphics silhouettes true
save panel_inactive.png width 2000 supersample 3 transparentBackground true
```

The notebook cell `cells/cell3_shortest_path_structures.py` writes the same path as a PDB with CONECT
records plus ready-made `.vmd.tcl` and `.cxc` scenes, if you prefer VMD.
