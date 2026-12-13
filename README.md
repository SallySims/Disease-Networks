---
title: Disease networks
emoji: 🦠
colorFrom: gray
colorTo: yellow
sdk: static
pinned: false
---

# Disease networks

Spinning 3D network views of 49 diseases, drawn like neural networks. Pick a disease, tap a node to open a second network of what is inside it, block a target or one of its parts, and watch the predicted outcome change.

The selector contains 49 entries across infectious diseases, cardiovascular and metabolic conditions, neurological disorders, cancers, and autoimmune/respiratory conditions. It includes 30 newly added provisional network scaffolds.

New additions include drug-resistant TB, sleeping sickness, leishmaniasis, cholera, typhoid, RSV, HPV, hepatitis B, Zika, invasive candidiasis, atherosclerosis, coronary artery disease, ischaemic stroke, obesity, MASLD, type 1 diabetes, peripheral artery disease, Parkinson's disease, multiple sclerosis, epilepsy, ALS, Huntington's disease, lung, colorectal, prostate, pancreatic and liver cancers, lupus, Crohn's disease and COPD.

## Important

This is an illustrative research prototype, not a validated biomedical model. The newly added disease networks are provisional literature-informed scaffolds, but their links and weights are placeholders, not fitted to experimental data. Their sub-network internals are generic drill-down placeholders, not disease-specific molecular decompositions. References and independent biological validation are still required. The percentages show network structure (which targets have backup routes), not measured drug effects. Nothing here says anything about treatment of any patient. The model only represents drugs that block a driver of the disease.

## How it works

Each node has a value from 0 to 1. A node adds up its weighted inputs and switches on when the total passes a threshold. Blocking a node lowers its value, and the drop passes down the links to the result.

## Files

- `index.html` is the whole viewer. Open it in a browser. It loads fonts from Google Fonts but needs nothing else.
- `data/csv/` holds one editable table per disease, plus `network_template.csv` (a blank skeleton).
- `data/json/` holds the same networks as JSON, the format the viewer's "Load network file" button reads.
- `tools/template_to_json.py` turns a table into JSON and prints a quick sanity check. Run `python tools/template_to_json.py my_disease.csv my_disease.json`.
- `tools/build_network.py` and `tools/build_network.ipynb` build a network from a genome-scale metabolic model (SBML) and optional essentiality data. Tested only on a built-in E. coli test model so far.

## Add a disease

1. Copy `data/csv/network_template.csv` and fill it in. The column guide is at the top of `tools/template_to_json.py`.
2. Convert it with `tools/template_to_json.py`.
3. Open the viewer and use **Load network file**.

To make a new disease permanent in the page, add its JSON to the `NETS` object and an entry to the `GROUPS` list in `index.html`.

## Licence

Add a licence of your choice before publishing.


## New disease network status

The 30 additional entries are included in `index.html`, `data/json/` and `data/csv/`. They are intended as editable starting structures only. Do not interpret inhibition rankings or output percentages as efficacy, clinical outcomes, or treatment advice. In particular, the current viewer's inhibition control cannot faithfully represent activating therapies (for example GLP-1 or beta-2 receptor agonists). Such mechanisms need signed/activating edges and a revised model before meaningful simulation.
